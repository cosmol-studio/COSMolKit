//! Lazy detached-block access for generated operation capabilities.

use std::{borrow::Cow, marker::PhantomData, sync::Arc};

use cosmolkit_model::{
    CoordinateBlock, CoordinateDimension, MoleculeProperties, SdfPropertyListTarget, TopologyBlock,
    TopologyMapping,
};

use super::{
    BlockSet, CipStatePolicy, DerivedState, MappingRequirement, MoleculeOpOutput, MoleculeOpSpec,
    OperationError,
};
use crate::Molecule;
use crate::molecule::DerivedCacheBlock;
#[cfg(feature = "op-contracts")]
use crate::strict::OPERATION_CONTRACTS_ENABLED;

enum WorkingBlock<T> {
    Shared,
    CheckedOut,
    Installed(T),
}

impl<T: Clone> WorkingBlock<T> {
    fn staged_mut(&mut self, source: &T) -> &mut T {
        if matches!(self, Self::Shared) {
            *self = Self::Installed(source.clone());
        }
        match self {
            Self::Installed(value) => value,
            _ => unreachable!("scope checked block availability before mutation"),
        }
    }
}

/// Only the operation runtime can construct this authority. Molecule storage
/// helpers require it; generated body capabilities never expose it.
pub(crate) struct RuntimeWritePermit(());

/// Temporarily own a unique detached value without replacing its Arc allocation.
/// Shared values remain borrowed until the domain owner actually writes them.
fn with_cow<T: Clone + Default, R>(
    block: &mut Arc<T>,
    body: impl FnOnce(&mut Cow<'_, T>) -> R,
) -> R {
    use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
    if let Some(value) = Arc::get_mut(block) {
        let mut working = Cow::Owned(std::mem::take(value));
        let result = catch_unwind(AssertUnwindSafe(|| body(&mut working)));
        *value = working.into_owned();
        match result {
            Ok(result) => result,
            Err(payload) => resume_unwind(payload),
        }
    } else {
        let mut working = Cow::Borrowed(block.as_ref());
        let result = catch_unwind(AssertUnwindSafe(|| body(&mut working)));
        let replacement = match working {
            Cow::Borrowed(value) if std::ptr::eq(value, block.as_ref()) => None,
            Cow::Borrowed(value) => Some(value.clone()),
            Cow::Owned(value) => Some(value),
        };
        if let Some(value) = replacement {
            *block = Arc::new(value);
        }
        match result {
            Ok(result) => result,
            Err(payload) => resume_unwind(payload),
        }
    }
}

#[cfg(feature = "op-contracts")]
struct OriginalRows {
    atoms: Vec<cosmolkit_model::AtomId>,
    bonds: Vec<cosmolkit_model::BondId>,
}

#[cfg(feature = "op-contracts")]
fn same_ring_graph(source: &TopologyBlock, candidate: &TopologyBlock) -> bool {
    source.atoms.len() == candidate.atoms.len()
        && source
            .atoms
            .iter()
            .zip(&candidate.atoms)
            .all(|(a, b)| a.id() == b.id())
        && source.bonds.len() == candidate.bonds.len()
        && source.bonds.iter().zip(&candidate.bonds).all(|(a, b)| {
            a.id() == b.id()
                && a.begin() == b.begin()
                && a.end() == b.end()
                && a.order() == b.order()
        })
        && source.adjacency == candidate.adjacency
}

// Preservation is an identity claim, not floating-point numerical equality.
// In particular, an untouched NaN must pass and a changed signed zero must not.
// Shared blocks need no traversal; detached candidates use a borrowed O(N) scan.
#[cfg(feature = "op-contracts")]
fn coordinates_preserved(before: &CoordinateBlock, after: &CoordinateBlock) -> bool {
    if std::ptr::eq(before, after) {
        return true;
    }
    let order_matches = match (
        &before.source_conformer_order,
        &after.source_conformer_order,
    ) {
        (Some(left), Some(right)) => left == right,
        (None, None) => true,
        (Some(order), None) | (None, Some(order)) => {
            if before.conformers_2d.is_empty() {
                order.len() == before.conformers_3d.len()
                    && order.iter().all(|d| *d == CoordinateDimension::ThreeD)
            } else if before.conformers_3d.is_empty() {
                order.len() == before.conformers_2d.len()
                    && order.iter().all(|d| *d == CoordinateDimension::TwoD)
            } else {
                false
            }
        }
    };
    before.source_coordinate_dim == after.source_coordinate_dim
        && order_matches
        && before.conformers_2d.len() == after.conformers_2d.len()
        && before.conformers_3d.len() == after.conformers_3d.len()
        && before
            .conformers_2d
            .iter()
            .zip(&after.conformers_2d)
            .all(|(a, b)| {
                a.id() == b.id()
                    && a.props() == b.props()
                    && a.coordinates().len() == b.coordinates().len()
                    && a.coordinates()
                        .iter()
                        .flatten()
                        .zip(b.coordinates().iter().flatten())
                        .all(|(x, y)| x.to_bits() == y.to_bits())
            })
        && before
            .conformers_3d
            .iter()
            .zip(&after.conformers_3d)
            .all(|(a, b)| {
                a.id() == b.id()
                    && a.is_3d() == b.is_3d()
                    && a.props() == b.props()
                    && a.coordinates().len() == b.coordinates().len()
                    && a.coordinates()
                        .iter()
                        .flatten()
                        .zip(b.coordinates().iter().flatten())
                        .all(|(x, y)| x.to_bits() == y.to_bits())
            })
}

/// Opaque, single-use detached candidate for one registered transaction.
/// No live Molecule, constructors, block accessors, or conversion methods are
/// available to operation bodies. Shared slots are resolved by the wrapper.
pub(crate) struct PendingMolecule<Access> {
    identity: Arc<()>,
    topology: WorkingBlock<TopologyBlock>,
    coordinates: WorkingBlock<CoordinateBlock>,
    properties: WorkingBlock<MoleculeProperties>,
    derived_cache: WorkingBlock<DerivedCacheBlock>,
    access: PhantomData<Access>,
}

/// Implemented by the result derive; the finalizer cannot be created by bodies.
pub(crate) trait PendingResult<Access> {
    type Finished;
    fn resolve_pending(
        self,
        finalizer: &mut ResultFinalizer<'_, Access>,
    ) -> Result<Self::Finished, OperationError>;
}

/// A wrapper-local capability, never passed to an operation body.
pub(crate) struct ResultFinalizer<'a, Access> {
    parts: Option<OpParts<'a, Access>>,
    operation: &'static str,
}

impl<Access> ResultFinalizer<'_, Access> {
    pub(crate) fn resolve(
        &mut self,
        pending: PendingMolecule<Access>,
    ) -> Result<Molecule, OperationError> {
        let mut parts = self.parts.take().ok_or(OperationError::IncompleteCommit {
            operation: self.operation,
            block: "pending molecule already finalized",
        })?;
        if !parts
            .pending_identity
            .as_ref()
            .is_some_and(|id| Arc::ptr_eq(id, &pending.identity))
        {
            return Err(OperationError::IncompleteCommit {
                operation: self.operation,
                block: "foreign pending molecule",
            });
        }
        parts.pending_identity = None;
        parts.topology = pending.topology;
        parts.coordinates = pending.coordinates;
        parts.properties = pending.properties;
        parts.derived_cache = pending.derived_cache;
        parts.finish()
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum PreservationProof {
    UnchangedInput,
    AtomUserProperties,
    CoordinateOnly,
    StableAtomCoordinates,
    StereoCleanup,
    StereoisomerRingFamilies,
    StructureTagAssignment {
        clear_stereochem_done: bool,
    },
    CipLabelAssignment,
    LeafAtomAppend,
    RadicalElectronAssignment,
    #[cfg(feature = "cap-standardization")]
    ChargeSiteAssignment,
    KekulizeBondAssignment,
    #[cfg(feature = "cap-aromaticity")]
    AromaticityAssignment(crate::AromaticityModel),
    #[cfg(feature = "cap-forcefields")]
    MmffPreparedOptimization,
    SanitizeTopologyState,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct EffectTrace {
    updated: DerivedState,
    cleared: DerivedState,
    preserved: DerivedState,
    cip_applied: bool,
    #[cfg(feature = "op-contracts")]
    cip_assignment_checked: bool,
}

impl EffectTrace {
    #[cfg(feature = "op-contracts")]
    fn handled(self) -> DerivedState {
        self.updated.union(self.cleared).union(self.preserved)
    }
}

/// One private transaction whose access type is emitted by `molecule_ops!`.
///
/// Value operations share source blocks; in-place operations temporarily own
/// the receiver. Generated scoped capabilities detach only blocks actually
/// written, and restore complete storage on errors and unwinding.
pub(crate) struct OpParts<'a, Access> {
    spec: &'static MoleculeOpSpec,
    source: Molecule,
    topology: WorkingBlock<TopologyBlock>,
    coordinates: WorkingBlock<CoordinateBlock>,
    properties: WorkingBlock<MoleculeProperties>,
    derived_cache: WorkingBlock<DerivedCacheBlock>,
    topology_mapping: Option<TopologyMapping>,
    // Only the multiple runtime sets this after checking actual input counts
    // against every typed origin. An ordinary operation cannot manufacture it.
    reconstruction_validated: bool,
    remapped_blocks: BlockSet,
    effect_trace: EffectTrace,
    in_place_target: Option<&'a mut Molecule>,
    access: PhantomData<Access>,
    pending_identity: Option<Arc<()>>,
    direct_writes: BlockSet,
    #[cfg(feature = "op-contracts")]
    original_rows: Option<OriginalRows>,
    #[cfg(feature = "op-contracts")]
    original_cache_valid: Option<DerivedState>,
    #[cfg(feature = "op-contracts")]
    original_topology: Option<TopologyBlock>,
    #[cfg(feature = "op-contracts")]
    original_coordinates: Option<CoordinateBlock>,
    #[cfg(feature = "op-contracts")]
    original_properties: Option<MoleculeProperties>,
}

impl<'a, Access> OpParts<'a, Access> {
    pub(super) fn new(
        source: &'a Molecule,
        spec: &'static MoleculeOpSpec,
    ) -> Result<Self, OperationError> {
        Self::from_source(
            source.operation_snapshot_runtime(
                matches!(
                    spec.cip_state,
                    CipStatePolicy::Preserve | CipStatePolicy::Assign
                ),
                spec.method,
            )?,
            None,
            spec,
        )
    }

    pub(super) fn new_in_place(
        target: &'a mut Molecule,
        spec: &'static MoleculeOpSpec,
    ) -> Result<Self, OperationError> {
        // Validate before taking ownership. No snapshot may artificially turn
        // an otherwise unique in-place value into shared storage.
        target.check_operation_queries_runtime(spec.method)?;
        if spec.output != MoleculeOpOutput::Single {
            return Err(OperationError::OutputMismatch {
                operation: spec.method,
                expected: MoleculeOpOutput::Single,
                actual: spec.output,
            });
        }
        Self::validate_semantic_preconditions(spec)?;
        let source = std::mem::replace(target, Molecule::new());
        Self::from_source(source, Some(target), spec)
    }

    fn from_source(
        source: Molecule,
        in_place_target: Option<&'a mut Molecule>,
        spec: &'static MoleculeOpSpec,
    ) -> Result<Self, OperationError> {
        if spec.output != MoleculeOpOutput::Single {
            return Err(OperationError::OutputMismatch {
                operation: spec.method,
                expected: MoleculeOpOutput::Single,
                actual: spec.output,
            });
        }
        Self::validate_semantic_preconditions(spec)?;
        Ok(Self {
            spec,
            source,
            topology: WorkingBlock::Shared,
            coordinates: WorkingBlock::Shared,
            properties: WorkingBlock::Shared,
            derived_cache: WorkingBlock::Shared,
            topology_mapping: None,
            reconstruction_validated: false,
            remapped_blocks: BlockSet::NONE,
            effect_trace: EffectTrace::default(),
            in_place_target,
            access: PhantomData,
            pending_identity: None,
            direct_writes: BlockSet::NONE,
            #[cfg(feature = "op-contracts")]
            original_rows: None,
            #[cfg(feature = "op-contracts")]
            original_cache_valid: None,
            #[cfg(feature = "op-contracts")]
            original_topology: None,
            #[cfg(feature = "op-contracts")]
            original_coordinates: None,
            #[cfg(feature = "op-contracts")]
            original_properties: None,
        })
    }

    pub(super) fn ensure_unsealed_runtime(&self) -> Result<(), OperationError> {
        if self.pending_identity.is_some() {
            return Err(OperationError::IncompleteCommit {
                operation: self.spec.method,
                block: "transaction already sealed as pending molecule",
            });
        }
        Ok(())
    }

    pub(super) fn pending_molecule_runtime(
        &mut self,
    ) -> Result<PendingMolecule<Access>, OperationError> {
        self.ensure_unsealed_runtime()?;
        self.ensure_complete_blocks()?;
        let identity = Arc::new(());
        self.pending_identity = Some(identity.clone());
        Ok(PendingMolecule {
            identity,
            topology: std::mem::replace(&mut self.topology, WorkingBlock::CheckedOut),
            coordinates: std::mem::replace(&mut self.coordinates, WorkingBlock::CheckedOut),
            properties: std::mem::replace(&mut self.properties, WorkingBlock::CheckedOut),
            derived_cache: std::mem::replace(&mut self.derived_cache, WorkingBlock::CheckedOut),
            access: PhantomData,
        })
    }

    pub(super) fn finish_result<R: PendingResult<Access>>(
        self,
        result: R,
    ) -> Result<R::Finished, OperationError> {
        let operation = self.spec.method;
        let mut finalizer = ResultFinalizer {
            parts: Some(self),
            operation,
        };
        let result = result.resolve_pending(&mut finalizer)?;
        if let Some(parts) = finalizer.parts.take() {
            // None still completes the original transaction. A sealed value
            // omitted from the returned result must not bypass finalization.
            parts.ensure_unsealed_runtime()?;
            parts.finish()?;
        }
        Ok(result)
    }

    pub(super) fn validate_semantic_preconditions(
        spec: &'static MoleculeOpSpec,
    ) -> Result<(), OperationError> {
        if spec.semantic_preconditions.is_empty() {
            return Ok(());
        }
        Err(OperationError::SemanticPreconditionContract {
            operation: spec.method,
            missing: spec.semantic_preconditions,
            issue: "the live runtime has no authoritative provenance evidence for this precondition",
        })
    }

    #[cfg(feature = "op-contracts")]
    fn ensure_read_access(
        &self,
        block: BlockSet,
        name: &'static str,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        if !self.spec.access.can_read(block) {
            return Err(OperationError::AccessDenied {
                operation: self.spec.method,
                block: name,
            });
        }
        Ok(())
    }

    #[cfg(feature = "op-contracts")]
    fn ensure_write_access(
        &self,
        block: BlockSet,
        name: &'static str,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        if !self.spec.access.can_write(block) {
            return Err(OperationError::AccessDenied {
                operation: self.spec.method,
                block: name,
            });
        }
        Ok(())
    }

    pub(super) fn read_topology_runtime(&self) -> Result<&TopologyBlock, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_read_access(BlockSet::TOPOLOGY, "topology")?;
        match &self.topology {
            WorkingBlock::Shared => Ok(self.source.topology()),
            WorkingBlock::Installed(topology) => Ok(topology),
            WorkingBlock::CheckedOut => Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "topology",
            }),
        }
    }

    pub(super) fn read_coordinates_runtime(&self) -> Result<&CoordinateBlock, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_read_access(BlockSet::COORDINATES, "coordinates")?;
        match &self.coordinates {
            WorkingBlock::Shared => Ok(self.source.coordinate_block_runtime()),
            WorkingBlock::Installed(coordinates) => Ok(coordinates),
            WorkingBlock::CheckedOut => Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "coordinates",
            }),
        }
    }

    pub(super) fn read_properties_runtime(&self) -> Result<&MoleculeProperties, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_read_access(BlockSet::PROPERTIES, "properties")?;
        match &self.properties {
            WorkingBlock::Shared => Ok(self.source.properties()),
            WorkingBlock::Installed(properties) => Ok(properties),
            WorkingBlock::CheckedOut => Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "properties",
            }),
        }
    }

    pub(super) fn read_derived_cache_runtime(&self) -> Result<&DerivedCacheBlock, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_read_access(BlockSet::DERIVED_CACHE, "derived_cache")?;
        match &self.derived_cache {
            WorkingBlock::Shared => Ok(self.source.derived_cache_runtime()),
            WorkingBlock::Installed(cache) => Ok(cache),
            WorkingBlock::CheckedOut => Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "derived_cache",
            }),
        }
    }

    #[cfg(feature = "op-contracts")]
    fn remember_original_blocks(&mut self, writes: BlockSet) {
        if writes.contains(BlockSet::DERIVED_CACHE) && self.original_cache_valid.is_none() {
            self.original_cache_valid = Some(self.source.derived_cache_runtime().valid_states());
        }
        if self.original_rows.is_none() {
            self.original_rows = Some(OriginalRows {
                atoms: self
                    .source
                    .topology()
                    .atoms
                    .iter()
                    .map(|a| a.id())
                    .collect(),
                bonds: self
                    .source
                    .topology()
                    .bonds
                    .iter()
                    .map(|b| b.id())
                    .collect(),
            });
        }
        // Strict proof facts are detached values, never shared runtime handles.
        // Graph edits that invalidate all derived state need only row identities.
        if !self.spec.derived_effects.preserve.is_empty()
            || matches!(
                self.spec.cip_state,
                CipStatePolicy::Preserve | CipStatePolicy::Assign
            )
        {
            if writes.contains(BlockSet::TOPOLOGY) && self.original_topology.is_none() {
                self.original_topology = Some(self.source.topology().clone());
            }
            if writes.contains(BlockSet::COORDINATES) && self.original_coordinates.is_none() {
                self.original_coordinates = Some(self.source.coordinate_block_runtime().clone());
            }
            if writes.contains(BlockSet::PROPERTIES) && self.original_properties.is_none() {
                self.original_properties = Some(self.source.properties().clone());
            }
        }
    }

    #[cfg(feature = "op-contracts")]
    fn before_topology(&self) -> &TopologyBlock {
        self.original_topology
            .as_ref()
            .unwrap_or_else(|| self.source.topology())
    }

    #[cfg(feature = "op-contracts")]
    fn before_coordinates(&self) -> &CoordinateBlock {
        self.original_coordinates
            .as_ref()
            .unwrap_or_else(|| self.source.coordinate_block_runtime())
    }

    #[cfg(feature = "op-contracts")]
    fn before_properties(&self) -> &MoleculeProperties {
        self.original_properties
            .as_ref()
            .unwrap_or_else(|| self.source.properties())
    }

    #[cfg(feature = "op-contracts")]
    fn original_atom_ids(&self) -> impl ExactSizeIterator<Item = cosmolkit_model::AtomId> + '_ {
        let count = self
            .original_rows
            .as_ref()
            .map_or(self.source.topology().atoms.len(), |r| r.atoms.len());
        (0..count).map(|i| {
            self.original_rows
                .as_ref()
                .map_or_else(|| self.source.topology().atoms[i].id(), |r| r.atoms[i])
        })
    }

    #[cfg(feature = "op-contracts")]
    fn original_bond_ids(&self) -> impl ExactSizeIterator<Item = cosmolkit_model::BondId> + '_ {
        let count = self
            .original_rows
            .as_ref()
            .map_or(self.source.topology().bonds.len(), |r| r.bonds.len());
        (0..count).map(|i| {
            self.original_rows
                .as_ref()
                .map_or_else(|| self.source.topology().bonds[i].id(), |r| r.bonds[i])
        })
    }

    /// Shared staging remains detached. In-place scopes instead own the actual
    /// source storage, so unique buffers survive and untouched blocks stay shared.
    fn edit_blocks_runtime<P, R>(
        &mut self,
        writes: BlockSet,
        prepare: impl FnOnce(
            &TopologyBlock,
            &CoordinateBlock,
            &MoleculeProperties,
        ) -> Result<P, OperationError>,
        body: impl FnOnce(
            &mut Cow<'_, TopologyBlock>,
            &mut Cow<'_, CoordinateBlock>,
            &mut Cow<'_, MoleculeProperties>,
            P,
        ) -> Result<R, OperationError>,
    ) -> Result<R, OperationError> {
        self.ensure_unsealed_runtime()?;
        self.ensure_complete_blocks()?;
        let prepared = prepare(
            self.current_topology_candidate()?,
            self.current_coordinates_candidate()?,
            self.current_properties_candidate()?,
        )?;
        // Indexed replacements and append drop the old assignment. Apply it before
        // the edit: a replacement atom has its own cache fields and appended IDs
        // are not indices into the left operand's assignment.
        let source_cache = (writes.contains(BlockSet::TOPOLOGY) && self.detaches_source_valence())
            .then(|| self.source.derived_cache_arc_runtime());
        let body = |t: &mut Cow<'_, TopologyBlock>,
                    c: &mut Cow<'_, CoordinateBlock>,
                    p: &mut Cow<'_, MoleculeProperties>,
                    prepared| {
            if let Some(cache) = source_cache {
                cache.materialize_atom_valence(t);
            }
            body(t, c, p, prepared)
        };
        if self.in_place_target.is_some()
            && matches!(self.topology, WorkingBlock::Shared)
            && matches!(self.coordinates, WorkingBlock::Shared)
            && matches!(self.properties, WorkingBlock::Shared)
        {
            #[cfg(feature = "op-contracts")]
            self.remember_original_blocks(writes);
            self.direct_writes = self.direct_writes.union(writes);
            self.source
                .with_operation_blocks_runtime(&RuntimeWritePermit(()), |t, c, p, _| {
                    with_cow(t, |t| {
                        with_cow(c, |c| with_cow(p, |p| body(t, c, p, prepared)))
                    })
                })
        } else {
            fn stage<T: Clone, R>(
                slot: &mut WorkingBlock<T>,
                source: &T,
                body: impl FnOnce(&mut Cow<'_, T>) -> R,
            ) -> R {
                let mut value = match std::mem::replace(slot, WorkingBlock::CheckedOut) {
                    WorkingBlock::Shared => Cow::Borrowed(source),
                    WorkingBlock::Installed(value) => Cow::Owned(value),
                    WorkingBlock::CheckedOut => {
                        unreachable!("complete blocks checked before scoped edit")
                    }
                };
                let result =
                    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| body(&mut value)));
                *slot = match value {
                    Cow::Borrowed(value) if std::ptr::eq(value, source) => WorkingBlock::Shared,
                    Cow::Borrowed(value) => WorkingBlock::Installed(value.clone()),
                    Cow::Owned(value) => WorkingBlock::Installed(value),
                };
                match result {
                    Ok(result) => result,
                    Err(payload) => std::panic::resume_unwind(payload),
                }
            }
            stage(&mut self.topology, self.source.topology(), |t| {
                stage(
                    &mut self.coordinates,
                    self.source.coordinate_block_runtime(),
                    |c| {
                        stage(&mut self.properties, self.source.properties(), |p| {
                            body(t, c, p, prepared)
                        })
                    },
                )
            })
        }
    }

    pub(super) fn edit_topology_runtime<P, R>(
        &mut self,
        prepare: impl FnOnce(&TopologyBlock) -> Result<P, OperationError>,
        body: impl FnOnce(&mut Cow<'_, TopologyBlock>, P) -> Result<R, OperationError>,
    ) -> Result<R, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::TOPOLOGY, "topology")?;
        self.edit_blocks_runtime(
            BlockSet::TOPOLOGY,
            |t, _, _| prepare(t),
            |t, _, _, prepared| body(t, prepared),
        )
    }

    pub(super) fn edit_topology_and_cache_runtime<R>(
        &mut self,
        body: impl FnOnce(&mut TopologyBlock, &CoordinateBlock, &mut DerivedCacheBlock) -> R,
    ) -> Result<R, OperationError> {
        self.ensure_unsealed_runtime()?;
        self.ensure_complete_blocks()?;
        #[cfg(feature = "op-contracts")]
        {
            self.ensure_write_access(BlockSet::TOPOLOGY, "topology")?;
            self.ensure_read_access(BlockSet::COORDINATES, "coordinates")?;
            self.ensure_write_access(BlockSet::DERIVED_CACHE, "derived_cache")?;
        }

        if self.detaches_source_valence() {
            let projected = self.checkout_topology_runtime()?;
            self.topology = WorkingBlock::Installed(projected);
        }
        if self.in_place_target.is_some()
            && matches!(self.topology, WorkingBlock::Shared)
            && matches!(self.coordinates, WorkingBlock::Shared)
            && matches!(self.derived_cache, WorkingBlock::Shared)
        {
            let writes = BlockSet::TOPOLOGY.union(BlockSet::DERIVED_CACHE);
            #[cfg(feature = "op-contracts")]
            self.remember_original_blocks(writes);
            self.direct_writes = self.direct_writes.union(writes);
            return Ok(self
                .source
                .with_operation_blocks_runtime(&RuntimeWritePermit(()), |t, c, _, cache| {
                    body(Arc::make_mut(t), c, Arc::make_mut(cache))
                }));
        }

        let coordinates = match &self.coordinates {
            WorkingBlock::Shared => self.source.coordinate_block_runtime(),
            WorkingBlock::Installed(value) => value,
            WorkingBlock::CheckedOut => unreachable!("scope checked coordinate availability"),
        };
        Ok(body(
            self.topology.staged_mut(self.source.topology()),
            coordinates,
            self.derived_cache
                .staged_mut(self.source.derived_cache_runtime()),
        ))
    }

    pub(super) fn edit_mapped_blocks_runtime<P>(
        &mut self,
        prepare: impl FnOnce(
            &TopologyBlock,
            &CoordinateBlock,
            &MoleculeProperties,
        ) -> Result<P, OperationError>,
        body: impl FnOnce(
            &mut Cow<'_, TopologyBlock>,
            &mut Cow<'_, CoordinateBlock>,
            &mut Cow<'_, MoleculeProperties>,
            P,
        ) -> Result<TopologyMapping, OperationError>,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        for (block, name) in [
            (BlockSet::TOPOLOGY, "topology"),
            (BlockSet::COORDINATES, "coordinates"),
            (BlockSet::PROPERTIES, "properties"),
        ] {
            self.ensure_write_access(block, name)?;
        }
        let mapping = self.edit_blocks_runtime(
            BlockSet::TOPOLOGY
                .union(BlockSet::COORDINATES)
                .union(BlockSet::PROPERTIES),
            prepare,
            body,
        )?;
        self.record_topology_mapping_runtime(mapping).map(|_| ())
    }

    fn detaches_source_valence(&self) -> bool {
        let effects = self.spec.derived_effects;
        (self.spec.requires_mapping == MappingRequirement::Required
            || effects.invalidate.contains(DerivedState::VALENCE))
            && self.spec.access.can_read(BlockSet::DERIVED_CACHE)
            && matches!(self.topology, WorkingBlock::Shared)
            && matches!(self.derived_cache, WorkingBlock::Shared)
            && !self.direct_writes.contains(BlockSet::TOPOLOGY)
    }

    pub(super) fn checkout_topology_runtime(&mut self) -> Result<TopologyBlock, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::TOPOLOGY, "topology")?;
        let detach_valence = self.detaches_source_valence();
        match std::mem::replace(&mut self.topology, WorkingBlock::CheckedOut) {
            WorkingBlock::Shared => {
                let mut topology = Cow::Borrowed(self.source.topology());
                if detach_valence {
                    self.source
                        .derived_cache_runtime()
                        .materialize_atom_valence(&mut topology);
                    // The proof's baseline is the input's reached chemistry, including
                    // cache-only assignments, not the older physical topology block.
                    #[cfg(feature = "op-contracts")]
                    if let Cow::Owned(projected) = &topology
                        && !self.spec.derived_effects.preserve.is_empty()
                        && self.original_topology.is_none()
                    {
                        self.original_topology = Some(projected.clone());
                    }
                }
                Ok(topology.into_owned())
            }
            WorkingBlock::Installed(topology) => Ok(topology),
            WorkingBlock::CheckedOut => {
                self.topology = WorkingBlock::CheckedOut;
                Err(OperationError::BlockCheckedOut {
                    operation: self.spec.method,
                    block: "topology",
                })
            }
        }
    }

    /// Scoped detached COW working values for conditional two-block assignments.
    /// Errors leave every slot complete; no-effect results retain source sharing.
    pub(super) fn stage_topology_properties_runtime<R>(
        &mut self,
        evaluate: impl for<'value> FnOnce(
            Cow<'value, TopologyBlock>,
            Cow<'value, MoleculeProperties>,
            &'value DerivedCacheBlock,
        ) -> Result<
            (R, Option<(TopologyBlock, MoleculeProperties)>),
            OperationError,
        >,
    ) -> Result<(R, bool), OperationError> {
        self.stage_topology_properties_cow_runtime(|topology, properties, cache| {
            evaluate(topology, properties, cache).map(|(result, pair)| {
                (
                    result,
                    pair.map(|(topology, properties)| {
                        (Cow::Owned(topology), Cow::Owned(properties))
                    }),
                )
            })
        })
    }

    /// Retain source allocations only for unchanged borrows returned by the
    /// detached owner. Owned candidates use the same validated staging path.
    pub(super) fn stage_topology_properties_cow_runtime<R>(
        &mut self,
        evaluate: impl for<'value> FnOnce(
            Cow<'value, TopologyBlock>,
            Cow<'value, MoleculeProperties>,
            &'value DerivedCacheBlock,
        ) -> Result<
            (
                R,
                Option<(Cow<'value, TopologyBlock>, Cow<'value, MoleculeProperties>)>,
            ),
            OperationError,
        >,
    ) -> Result<(R, bool), OperationError> {
        self.ensure_unsealed_runtime()?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::TOPOLOGY, "topology")?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::PROPERTIES, "properties")?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::DERIVED_CACHE, "derived_cache")?;
        if !matches!(self.topology, WorkingBlock::Shared)
            || !matches!(self.properties, WorkingBlock::Shared)
        {
            return Err(OperationError::IncompleteCommit {
                operation: self.spec.method,
                block: "conditional assignment requires unstaged topology and properties",
            });
        }
        let cache = match &self.derived_cache {
            WorkingBlock::Shared => self.source.derived_cache_runtime(),
            WorkingBlock::Installed(cache) => cache,
            WorkingBlock::CheckedOut => {
                return Err(OperationError::BlockCheckedOut {
                    operation: self.spec.method,
                    block: "derived_cache",
                });
            }
        };
        let (result, pair) = evaluate(
            Cow::Borrowed(self.source.topology()),
            Cow::Borrowed(self.source.properties()),
            cache,
        )?;
        let changed = pair.is_some();
        if let Some((topology, properties)) = pair {
            // Whole-state audits belong to the runtime feature boundary.
            // Borrow ownership is enforced independently below.
            #[cfg(feature = "runtime-invariants")]
            topology
                .validate()
                .map_err(OperationError::InvalidTopology)?;
            // A borrow must be the supplied source block, not an unrelated
            // detached value. Check both before installing either candidate.
            if let Cow::Borrowed(value) = &topology
                && !std::ptr::eq(*value, self.source.topology())
            {
                return Err(OperationError::IncompleteCommit {
                    operation: self.spec.method,
                    block: "foreign borrowed topology candidate",
                });
            }
            if let Cow::Borrowed(value) = &properties
                && !std::ptr::eq(*value, self.source.properties())
            {
                return Err(OperationError::IncompleteCommit {
                    operation: self.spec.method,
                    block: "foreign borrowed properties candidate",
                });
            }
            if let Cow::Owned(topology) = topology {
                self.topology = WorkingBlock::Installed(topology);
            }
            if let Cow::Owned(properties) = properties {
                self.properties = WorkingBlock::Installed(properties);
            }
        }
        Ok((result, changed))
    }

    pub(super) fn checkout_coordinates_runtime(
        &mut self,
    ) -> Result<CoordinateBlock, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::COORDINATES, "coordinates")?;
        match std::mem::replace(&mut self.coordinates, WorkingBlock::CheckedOut) {
            WorkingBlock::Shared => Ok(self.source.coordinate_block_runtime().clone()),
            WorkingBlock::Installed(coordinates) => Ok(coordinates),
            WorkingBlock::CheckedOut => {
                self.coordinates = WorkingBlock::CheckedOut;
                Err(OperationError::BlockCheckedOut {
                    operation: self.spec.method,
                    block: "coordinates",
                })
            }
        }
    }

    pub(super) fn checkout_properties_runtime(
        &mut self,
    ) -> Result<MoleculeProperties, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::PROPERTIES, "properties")?;
        match std::mem::replace(&mut self.properties, WorkingBlock::CheckedOut) {
            WorkingBlock::Shared => Ok(self.source.properties().clone()),
            WorkingBlock::Installed(properties) => Ok(properties),
            WorkingBlock::CheckedOut => {
                self.properties = WorkingBlock::CheckedOut;
                Err(OperationError::BlockCheckedOut {
                    operation: self.spec.method,
                    block: "properties",
                })
            }
        }
    }

    pub(super) fn checkout_derived_cache_runtime(
        &mut self,
    ) -> Result<DerivedCacheBlock, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::DERIVED_CACHE, "derived_cache")?;
        match std::mem::replace(&mut self.derived_cache, WorkingBlock::CheckedOut) {
            WorkingBlock::Shared => Ok(self.source.derived_cache_runtime().clone()),
            WorkingBlock::Installed(cache) => Ok(cache),
            WorkingBlock::CheckedOut => {
                self.derived_cache = WorkingBlock::CheckedOut;
                Err(OperationError::BlockCheckedOut {
                    operation: self.spec.method,
                    block: "derived_cache",
                })
            }
        }
    }

    fn require_checkout<T>(
        spec: &'static MoleculeOpSpec,
        block: &'static str,
        slot: &mut WorkingBlock<T>,
    ) -> Result<(), OperationError> {
        if matches!(slot, WorkingBlock::CheckedOut) {
            Ok(())
        } else {
            Err(OperationError::BlockNotCheckedOut {
                operation: spec.method,
                block,
            })
        }
    }

    /// Restore every write-owned slot before returning an error or unwinding.
    #[cfg(feature = "cap-reaction")]
    pub(super) fn reaction_input_runtime(
        &self,
    ) -> Result<cosmolkit_reaction::ReactionInput<'_>, OperationError> {
        #[cfg(feature = "op-contracts")]
        for (block, name) in [
            (BlockSet::TOPOLOGY, "topology"),
            (BlockSet::COORDINATES, "coordinates"),
            (BlockSet::PROPERTIES, "properties"),
            (BlockSet::DERIVED_CACHE, "derived_cache"),
        ] {
            #[cfg(feature = "op-contracts")]
            self.ensure_read_access(block, name)?;
        }
        let topology = self.current_topology_candidate()?;
        let coordinates = self.current_coordinates_candidate()?;
        let properties = self.current_properties_candidate()?;
        let cache = self.current_cache_candidate()?;
        #[cfg(feature = "runtime-invariants")]
        {
            Self::validate_detached_candidate_invariants(topology, coordinates, properties)?;
            cache.validate_for_topology(topology)?;
        }
        Ok(cosmolkit_reaction::ReactionInput {
            topology,
            coordinates,
            properties,
            rings: cache.valid_ring_info(),
            valence: cache.valence_assignment(),
        })
    }

    pub(super) fn with_candidate_blocks_runtime<R>(
        &mut self,
        body: impl FnOnce(
            &mut TopologyBlock,
            &CoordinateBlock,
            &mut MoleculeProperties,
            &mut DerivedCacheBlock,
        ) -> Result<R, OperationError>,
    ) -> Result<R, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::TOPOLOGY, "topology")?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::PROPERTIES, "properties")?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::DERIVED_CACHE, "derived_cache")?;
        #[cfg(feature = "op-contracts")]
        self.ensure_read_access(BlockSet::COORDINATES, "coordinates")?;
        // The source coordinate block is borrowed; the Arc clone only keeps
        // that one immutable allocation alive across restoration/unwind.
        let coordinates = self.source.coordinates_arc_runtime();
        let mut topology = self.checkout_topology_runtime()?;
        let mut properties = match self.checkout_properties_runtime() {
            Ok(value) => value,
            Err(error) => {
                self.topology = WorkingBlock::Installed(topology);
                return Err(error);
            }
        };
        let mut cache = match self.checkout_derived_cache_runtime() {
            Ok(value) => value,
            Err(error) => {
                self.topology = WorkingBlock::Installed(topology);
                self.properties = WorkingBlock::Installed(properties);
                return Err(error);
            }
        };
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            body(&mut topology, &coordinates, &mut properties, &mut cache)
        }));
        // Restore storage before fallible invariant validation; finish owns
        // acceptance of these complete detached blocks.
        self.topology = WorkingBlock::Installed(topology);
        self.properties = WorkingBlock::Installed(properties);
        self.derived_cache = WorkingBlock::Installed(cache);
        match result {
            Ok(value) => value,
            Err(payload) => std::panic::resume_unwind(payload),
        }
    }

    /// Borrow the current blocks when the domain edit itself constructs a mapped replacement.
    /// Checking out owned copies first would duplicate every conformer and topology row twice.
    pub(super) fn transform_mapped_blocks_runtime(
        &mut self,
        body: impl FnOnce(
            &TopologyBlock,
            &CoordinateBlock,
            &MoleculeProperties,
        ) -> Result<
            (
                TopologyBlock,
                CoordinateBlock,
                MoleculeProperties,
                TopologyMapping,
            ),
            OperationError,
        >,
    ) -> Result<&TopologyMapping, OperationError> {
        self.ensure_unsealed_runtime()?;
        #[cfg(feature = "op-contracts")]
        {
            self.ensure_write_access(BlockSet::TOPOLOGY, "topology")?;
            self.ensure_write_access(BlockSet::COORDINATES, "coordinates")?;
            self.ensure_write_access(BlockSet::PROPERTIES, "properties")?;
        }

        let before = self.current_coordinates_candidate()?;
        let mut input = Cow::Borrowed(self.current_topology_candidate()?);
        if self.detaches_source_valence() {
            self.source
                .derived_cache_runtime()
                .materialize_atom_valence(&mut input);
        }
        let (topology, coordinates, properties, mapping) =
            body(&input, before, self.current_properties_candidate()?)?;
        #[cfg(feature = "runtime-invariants")]
        {
            topology
                .validate()
                .map_err(OperationError::InvalidTopology)?;
            coordinates
                .validate_for_atom_count(topology.atoms.len())
                .map_err(OperationError::InvalidCoordinates)?;
        }
        // Empty conformer collections have no floating-point rows to compare and no rows to grow.
        let retain_coordinates = before.conformers_2d.is_empty()
            && before.conformers_3d.is_empty()
            && before == &coordinates;
        self.topology = WorkingBlock::Installed(topology);
        if !retain_coordinates {
            self.coordinates = WorkingBlock::Installed(coordinates);
        }
        self.properties = WorkingBlock::Installed(properties);
        self.record_topology_mapping_runtime(mapping)
    }

    pub(super) fn with_mutable_candidate_blocks_runtime<R>(
        &mut self,
        body: impl FnOnce(
            &mut TopologyBlock,
            &mut CoordinateBlock,
            &mut MoleculeProperties,
            &mut DerivedCacheBlock,
        ) -> Result<R, OperationError>,
    ) -> Result<R, OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::TOPOLOGY, "topology")?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::PROPERTIES, "properties")?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::DERIVED_CACHE, "derived_cache")?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::COORDINATES, "coordinates")?;
        let mut topology = self.checkout_topology_runtime()?;
        let mut coordinates = match self.checkout_coordinates_runtime() {
            Ok(value) => value,
            Err(error) => {
                self.topology = WorkingBlock::Installed(topology);
                return Err(error);
            }
        };
        let mut properties = match self.checkout_properties_runtime() {
            Ok(value) => value,
            Err(error) => {
                self.topology = WorkingBlock::Installed(topology);
                self.coordinates = WorkingBlock::Installed(coordinates);
                return Err(error);
            }
        };
        let mut cache = match self.checkout_derived_cache_runtime() {
            Ok(value) => value,
            Err(error) => {
                self.topology = WorkingBlock::Installed(topology);
                self.properties = WorkingBlock::Installed(properties);
                self.coordinates = WorkingBlock::Installed(coordinates);
                return Err(error);
            }
        };
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            body(&mut topology, &mut coordinates, &mut properties, &mut cache)
        }));
        // Restore storage before fallible invariant validation; finish owns
        // acceptance of these complete detached blocks.
        self.topology = WorkingBlock::Installed(topology);
        self.coordinates = WorkingBlock::Installed(coordinates);
        self.properties = WorkingBlock::Installed(properties);
        self.derived_cache = WorkingBlock::Installed(cache);
        match result {
            Ok(value) => value,
            Err(payload) => std::panic::resume_unwind(payload),
        }
    }

    pub(super) fn install_topology_runtime(
        &mut self,
        topology: TopologyBlock,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::TOPOLOGY, "topology")?;
        Self::require_checkout(self.spec, "topology", &mut self.topology)?;
        #[cfg(feature = "runtime-invariants")]
        topology
            .validate()
            .map_err(OperationError::InvalidTopology)?;
        self.topology = WorkingBlock::Installed(topology);
        Ok(())
    }

    pub(super) fn install_coordinates_runtime(
        &mut self,
        mut coordinates: CoordinateBlock,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::COORDINATES, "coordinates")?;
        Self::require_checkout(self.spec, "coordinates", &mut self.coordinates)?;
        #[cfg(feature = "runtime-invariants")]
        {
            let local_row_count = coordinates
                .conformers_2d
                .first()
                .map(|conformer| conformer.coordinates().len())
                .or_else(|| {
                    coordinates
                        .conformers_3d
                        .first()
                        .map(|conformer| conformer.coordinates().len())
                })
                .unwrap_or(0);
            coordinates
                .validate_for_atom_count(local_row_count)
                .map_err(OperationError::InvalidCoordinates)?;
        }
        if coordinates.source_coordinate_dim.is_none() {
            coordinates.source_coordinate_dim = if coordinates.conformers_3d.is_empty() {
                (!coordinates.conformers_2d.is_empty()).then_some(CoordinateDimension::TwoD)
            } else {
                Some(CoordinateDimension::ThreeD)
            };
        }
        self.coordinates = WorkingBlock::Installed(coordinates);
        Ok(())
    }

    pub(super) fn install_properties_runtime(
        &mut self,
        properties: MoleculeProperties,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::PROPERTIES, "properties")?;
        Self::require_checkout(self.spec, "properties", &mut self.properties)?;
        self.properties = WorkingBlock::Installed(properties);
        Ok(())
    }

    pub(super) fn install_derived_cache_runtime(
        &mut self,
        cache: DerivedCacheBlock,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::DERIVED_CACHE, "derived_cache")?;
        Self::require_checkout(self.spec, "derived_cache", &mut self.derived_cache)?;
        self.derived_cache = WorkingBlock::Installed(cache);
        Ok(())
    }

    pub(super) fn record_topology_mapping_runtime(
        &mut self,
        mapping: TopologyMapping,
    ) -> Result<&TopologyMapping, OperationError> {
        #[cfg(feature = "op-contracts")]
        if self.topology_mapping.is_some() {
            return Err(OperationError::MappingContract {
                operation: self.spec.method,
                issue: "duplicate mapping record",
                requirement: self.spec.requires_mapping,
            });
        }
        #[cfg(feature = "op-contracts")]
        if self.spec.requires_mapping == MappingRequirement::None {
            return Err(OperationError::MappingContract {
                operation: self.spec.method,
                issue: "mapping was not expected",
                requirement: self.spec.requires_mapping,
            });
        }
        Ok(self.topology_mapping.insert(mapping))
    }

    #[cfg(feature = "runtime-invariants")]
    fn validate_property_lists(
        properties: &MoleculeProperties,
        atom_count: usize,
        bond_count: usize,
    ) -> Result<(), OperationError> {
        for property_list in properties.sdf_property_lists() {
            let (target, expected) = match property_list.target() {
                SdfPropertyListTarget::Atom => ("atom", atom_count),
                SdfPropertyListTarget::Bond => ("bond", bond_count),
            };
            if property_list.values().len() != expected {
                return Err(OperationError::InvalidPropertyList {
                    target,
                    name: property_list.name().to_owned(),
                    values: property_list.values().len(),
                    expected,
                });
            }
        }
        Ok(())
    }

    #[cfg(feature = "op-contracts")]
    fn validate_mapping_obligation(
        spec: &'static MoleculeOpSpec,
        before_atoms: impl ExactSizeIterator<Item = cosmolkit_model::AtomId>,
        before_bonds: impl ExactSizeIterator<Item = cosmolkit_model::BondId>,
        after: &TopologyBlock,
        mapping: Option<&TopologyMapping>,
        reconstruction_validated: bool,
    ) -> Result<(), OperationError> {
        let old_atom_count = before_atoms.len();
        let old_bond_count = before_bonds.len();
        let new_atom_count = after.atoms.len();
        let new_bond_count = after.bonds.len();
        let row_identity_unchanged = old_atom_count == new_atom_count
            && old_bond_count == new_bond_count
            && before_atoms
                .zip(&after.atoms)
                .all(|(id, row)| id == row.id())
            && before_bonds
                .zip(&after.bonds)
                .all(|(id, row)| id == row.id());
        if spec.kind == crate::MoleculeOpKind::Weak && !row_identity_unchanged {
            return Err(OperationError::MappingContract {
                operation: spec.method,
                issue: "weak operation changed atom or bond row identity",
                requirement: spec.requires_mapping,
            });
        }

        match spec.requires_mapping {
            MappingRequirement::Reconstruction => {
                if !reconstruction_validated
                    || mapping.is_some()
                    || spec.kind != crate::MoleculeOpKind::Strong
                    || spec.output != MoleculeOpOutput::Multiple
                {
                    return Err(OperationError::MappingContract {
                        operation: spec.method,
                        issue: "reconstruction requires checked typed row origins",
                        requirement: spec.requires_mapping,
                    });
                }
            }
            MappingRequirement::None => {
                if mapping.is_some() {
                    return Err(OperationError::MappingContract {
                        operation: spec.method,
                        issue: "mapping was not expected",
                        requirement: spec.requires_mapping,
                    });
                }
                if old_atom_count != new_atom_count || old_bond_count != new_bond_count {
                    return Err(OperationError::MappingContract {
                        operation: spec.method,
                        issue: "row counts changed without a mapping",
                        requirement: spec.requires_mapping,
                    });
                }
            }
            MappingRequirement::Identity | MappingRequirement::Required => {
                let mapping = mapping.ok_or(OperationError::MappingContract {
                    operation: spec.method,
                    issue: "required mapping was not recorded",
                    requirement: spec.requires_mapping,
                })?;
                mapping
                    .validate_for_counts(
                        old_atom_count,
                        new_atom_count,
                        old_bond_count,
                        new_bond_count,
                    )
                    .map_err(|source| OperationError::InvalidTopologyMapping {
                        operation: spec.method,
                        source,
                    })?;
                if spec.requires_mapping == MappingRequirement::Identity
                    && *mapping != TopologyMapping::identity(old_atom_count, old_bond_count)
                {
                    return Err(OperationError::MappingContract {
                        operation: spec.method,
                        issue: "mapping is not identity",
                        requirement: spec.requires_mapping,
                    });
                }
            }
        }
        Ok(())
    }

    pub(super) fn apply_runtime_remap_runtime(&mut self) -> Result<(), OperationError> {
        let source_topology = self.source.topology();
        // Source blocks belong to an already constructed immutable Molecule;
        // only strict builds repeat their boundary checks during remapping.
        #[cfg(feature = "runtime-invariants")]
        {
            source_topology
                .validate()
                .map_err(OperationError::InvalidTopology)?;
            self.source
                .coordinate_block_runtime()
                .validate_for_atom_count(source_topology.atoms.len())
                .map_err(OperationError::InvalidCoordinates)?;
            Self::validate_property_lists(
                self.source.properties(),
                source_topology.atoms.len(),
                source_topology.bonds.len(),
            )?;
        }

        let candidate_topology = match &self.topology {
            WorkingBlock::Shared => source_topology,
            WorkingBlock::Installed(topology) => topology,
            WorkingBlock::CheckedOut => {
                return Err(OperationError::BlockCheckedOut {
                    operation: self.spec.method,
                    block: "topology",
                });
            }
        };
        #[cfg(feature = "runtime-invariants")]
        candidate_topology
            .validate()
            .map_err(OperationError::InvalidTopology)?;
        #[cfg(feature = "op-contracts")]
        Self::validate_mapping_obligation(
            self.spec,
            self.original_atom_ids(),
            self.original_bond_ids(),
            candidate_topology,
            self.topology_mapping.as_ref(),
            self.reconstruction_validated,
        )?;

        if self.spec.auto_remap.intersects(BlockSet::TOPOLOGY)
            || self.spec.auto_remap.intersects(BlockSet::DERIVED_CACHE)
        {
            return Err(OperationError::AutoRemapContract {
                operation: self.spec.method,
                block: "non-dependent-state",
                issue: "only coordinates and properties support generic topology remap",
            });
        }

        let mapping = self.topology_mapping.as_ref();
        let new_atom_count = candidate_topology.atoms.len();
        let new_bond_count = candidate_topology.bonds.len();

        // Identity projection leaves both dependent source blocks intact.
        // The actual mapping, topology, coordinates and property-list rows
        // were validated above. Retain the shared allocations, and still
        // reject repeated remap or missing authority before recording effects.
        if mapping.is_some_and(|value| {
            *value == TopologyMapping::identity(new_atom_count, new_bond_count)
        }) && matches!(self.coordinates, WorkingBlock::Shared)
            && matches!(self.properties, WorkingBlock::Shared)
        {
            for (block, name) in [
                (BlockSet::COORDINATES, "coordinates"),
                (BlockSet::PROPERTIES, "properties"),
            ] {
                if self.spec.auto_remap.contains(block) {
                    #[cfg(feature = "op-contracts")]
                    self.ensure_write_access(block, name)?;
                    if self.remapped_blocks.contains(block) {
                        return Err(OperationError::AutoRemapContract {
                            operation: self.spec.method,
                            block: name,
                            issue: "remap was already applied",
                        });
                    }
                }
            }
            self.remapped_blocks = self.remapped_blocks.union(self.spec.auto_remap);
            return Ok(());
        }

        let coordinate_candidate = if self.spec.auto_remap.contains(BlockSet::COORDINATES) {
            #[cfg(feature = "op-contracts")]
            self.ensure_write_access(BlockSet::COORDINATES, "coordinates")?;
            if self.remapped_blocks.contains(BlockSet::COORDINATES) {
                return Err(OperationError::AutoRemapContract {
                    operation: self.spec.method,
                    block: "coordinates",
                    issue: "remap was already applied",
                });
            }
            let mut coordinates = match &self.coordinates {
                WorkingBlock::Shared => self.source.coordinate_block_runtime().clone(),
                WorkingBlock::Installed(coordinates) => {
                    #[cfg(feature = "runtime-invariants")]
                    coordinates
                        .validate_for_atom_count(new_atom_count)
                        .map_err(OperationError::InvalidCoordinates)?;
                    coordinates.clone()
                }
                WorkingBlock::CheckedOut => {
                    return Err(OperationError::BlockCheckedOut {
                        operation: self.spec.method,
                        block: "coordinates",
                    });
                }
            };
            if matches!(&self.coordinates, WorkingBlock::Shared) {
                let mapping = mapping.ok_or(OperationError::MappingContract {
                    operation: self.spec.method,
                    issue: "auto-remap requires a recorded mapping",
                    requirement: self.spec.requires_mapping,
                })?;
                let has_appended_atoms = mapping.atoms().new_to_old().iter().any(Option::is_none);
                let has_conformers =
                    !coordinates.conformers_2d.is_empty() || !coordinates.conformers_3d.is_empty();
                if has_appended_atoms && has_conformers {
                    return Err(OperationError::CoordinateAppendRequiresValues {
                        operation: self.spec.method,
                    });
                }
                coordinates.remap_topology(&mapping.retained_atom_indices());
            }
            #[cfg(feature = "runtime-invariants")]
            coordinates
                .validate_for_atom_count(new_atom_count)
                .map_err(OperationError::InvalidCoordinates)?;
            Some(coordinates)
        } else {
            None
        };

        let property_candidate = if self.spec.auto_remap.contains(BlockSet::PROPERTIES) {
            #[cfg(feature = "op-contracts")]
            self.ensure_write_access(BlockSet::PROPERTIES, "properties")?;
            if self.remapped_blocks.contains(BlockSet::PROPERTIES) {
                return Err(OperationError::AutoRemapContract {
                    operation: self.spec.method,
                    block: "properties",
                    issue: "remap was already applied",
                });
            }
            let mut properties = match &self.properties {
                WorkingBlock::Shared => self.source.properties().clone(),
                WorkingBlock::Installed(properties) => properties.clone(),
                WorkingBlock::CheckedOut => {
                    return Err(OperationError::BlockCheckedOut {
                        operation: self.spec.method,
                        block: "properties",
                    });
                }
            };
            if matches!(&self.properties, WorkingBlock::Shared) {
                let mapping = mapping.ok_or(OperationError::MappingContract {
                    operation: self.spec.method,
                    issue: "auto-remap requires a recorded mapping",
                    requirement: self.spec.requires_mapping,
                })?;
                properties
                    .remap_topology(mapping.atoms().new_to_old(), mapping.bonds().new_to_old());
            }
            #[cfg(feature = "runtime-invariants")]
            Self::validate_property_lists(&properties, new_atom_count, new_bond_count)?;
            Some(properties)
        } else {
            None
        };

        if let Some(coordinates) = coordinate_candidate {
            self.coordinates = WorkingBlock::Installed(coordinates);
            self.remapped_blocks = self.remapped_blocks.union(BlockSet::COORDINATES);
        }
        if let Some(properties) = property_candidate {
            self.properties = WorkingBlock::Installed(properties);
            self.remapped_blocks = self.remapped_blocks.union(BlockSet::PROPERTIES);
        }
        Ok(())
    }

    fn effect_error(
        spec: &'static MoleculeOpSpec,
        action: &'static str,
        states: DerivedState,
        issue: &'static str,
    ) -> OperationError {
        OperationError::DerivedEffectContract {
            operation: spec.method,
            action,
            states,
            issue,
        }
    }

    #[cfg(feature = "op-contracts")]
    pub(super) fn validate_effect_contract(
        spec: &'static MoleculeOpSpec,
    ) -> Result<(), OperationError> {
        let effects = spec.derived_effects;
        let overlap = effects
            .recompute
            .intersection(effects.preserve)
            .union(effects.recompute.intersection(effects.invalidate))
            .union(effects.recompute.intersection(effects.operation_defined))
            .union(effects.preserve.intersection(effects.invalidate))
            .union(effects.preserve.intersection(effects.operation_defined))
            .union(effects.invalidate.intersection(effects.operation_defined));
        if !overlap.is_empty() {
            return Err(Self::effect_error(
                spec,
                "declaration",
                overlap,
                "effect categories overlap",
            ));
        }

        // Effects describe obligations; access describes storage authority.
        // A preservation proof does not modify the cache and therefore does
        // not require its checkout/install capability.
        let mutations = effects
            .recompute
            .union(effects.invalidate)
            .union(effects.operation_defined);
        if !mutations.is_empty()
            && (!spec.access.can_write(BlockSet::DERIVED_CACHE)
                || !spec.may_mutate.contains(BlockSet::DERIVED_CACHE))
        {
            return Err(Self::effect_error(
                spec,
                "declaration",
                mutations,
                "derived effects require derived_cache write and may_mutate authority",
            ));
        }

        // ROOT CK-474bdce: exact existing AddHs source scalar transition only.
        let canonical_add_hs = spec.method == "with_hydrogens_with_params"
            && spec.output == MoleculeOpOutput::Single
            && spec.kind == crate::MoleculeOpKind::Strong
            && spec.requires_mapping == MappingRequirement::Required
            && spec.cip_state == CipStatePolicy::ClearComputed
            && spec.access.read().is_empty()
            && spec.access.write()
                == BlockSet::TOPOLOGY
                    .union(BlockSet::COORDINATES)
                    .union(BlockSet::PROPERTIES)
                    .union(BlockSet::DERIVED_CACHE)
            && effects.operation_defined == DerivedState::VALENCE;
        // USER approval ROOT CK-4b988 repeats the exact generated Weak shapes.
        let canonical_weak_source = spec.kind == crate::MoleculeOpKind::Weak
            && spec.output == MoleculeOpOutput::Single
            && spec.requires_mapping == MappingRequirement::None
            && spec.access.read().is_empty()
            && spec.access.write()
                == BlockSet::TOPOLOGY
                    .union(BlockSet::PROPERTIES)
                    .union(BlockSet::DERIVED_CACHE)
            && effects.operation_defined == DerivedState::VALENCE
            && effects.recompute == DerivedState::RINGS
            && ((spec.method == "with_kekulized_bonds_with_params"
                && spec.cip_state == CipStatePolicy::Preserve
                && effects.preserve
                    == DerivedState::RING_FAMILIES.union(DerivedState::COORDINATES)
                && effects.invalidate
                    == DerivedState::AROMATICITY
                        .union(DerivedState::STEREO)
                        .union(DerivedState::DRAWING)
                        .union(DerivedState::FINGERPRINT))
                || (spec.method == "sanitize_with_params"
                    && spec.cip_state == CipStatePolicy::ClearComputed
                    && effects.preserve == DerivedState::COORDINATES
                    && effects.invalidate
                        == DerivedState::RING_FAMILIES
                            .union(DerivedState::AROMATICITY)
                            .union(DerivedState::STEREO)
                            .union(DerivedState::DRAWING)
                            .union(DerivedState::FINGERPRINT)));
        if !effects.operation_defined.is_empty()
            && !canonical_add_hs
            && !canonical_weak_source
            && (!(matches!(
                spec.method,
                "without_hydrogens" | "without_hydrogens_with_params"
            )) || effects.operation_defined != DerivedState::VALENCE)
        {
            return Err(Self::effect_error(
                spec,
                "operation_defined",
                effects.operation_defined,
                "only approved exact hydrogen and Weak valence source transitions are allow-listed",
            ));
        }

        let writes_cip_blocks = spec.access.can_write(BlockSet::TOPOLOGY)
            && spec.access.can_write(BlockSet::PROPERTIES)
            && spec.may_mutate.contains(BlockSet::TOPOLOGY)
            && spec.may_mutate.contains(BlockSet::PROPERTIES);
        match spec.cip_state {
            CipStatePolicy::Preserve => {}
            CipStatePolicy::FragmentSourceTransition
            | CipStatePolicy::IndexedGraphSourceTransition => {
                let blocks = BlockSet::TOPOLOGY
                    .union(BlockSet::COORDINATES)
                    .union(BlockSet::PROPERTIES)
                    .union(BlockSet::DERIVED_CACHE);
                let allowed = if spec.cip_state == CipStatePolicy::IndexedGraphSourceTransition {
                    spec.output == MoleculeOpOutput::Single
                        && matches!(
                            spec.method,
                            "with_atoms_renumbered"
                                | "with_retained_fragment_atoms"
                                | "without_atom"
                                | "with_atom_replaced"
                                | "with_bond_replaced"
                                | "with_molecule_appended"
                                | "extract_subgraph_with_params"
                        )
                } else {
                    matches!(
                        (spec.method, spec.output),
                        (
                            "fragments" | "fragments_with_atom_mapping_with_params",
                            MoleculeOpOutput::Multiple
                        ) | ("largest_fragment", MoleculeOpOutput::Single)
                    )
                };
                let local_blocks = BlockSet::TOPOLOGY.union(BlockSet::DERIVED_CACHE);
                let local = spec.cip_state == CipStatePolicy::IndexedGraphSourceTransition
                    && spec.kind == crate::MoleculeOpKind::Weak
                    && spec.requires_mapping == MappingRequirement::None
                    && spec.access.write() == local_blocks
                    && spec.may_mutate == local_blocks;
                let mapped = spec.kind == crate::MoleculeOpKind::Strong
                    && spec.requires_mapping == MappingRequirement::Required
                    && spec.access.write() == blocks
                    && spec.may_mutate == blocks;
                if !allowed
                    || !spec.access.read().is_empty()
                    || !spec.auto_remap.is_empty()
                    || !(local || mapped)
                {
                    return Err(OperationError::CipStateContract {
                        operation: spec.method,
                        policy: spec.cip_state,
                        issue: "source transition requires stable-row topology/cache authority or mapped strong graph authority",
                    });
                }
            }
            CipStatePolicy::ScaffoldSourceTransition => {
                let blocks = BlockSet::TOPOLOGY
                    .union(BlockSet::COORDINATES)
                    .union(BlockSet::PROPERTIES)
                    .union(BlockSet::DERIVED_CACHE);
                if !matches!(
                    spec.method,
                    "murcko_scaffold" | "net_scaffold" | "murcko_decompose"
                ) || spec.kind != crate::MoleculeOpKind::Strong
                    || spec.output != MoleculeOpOutput::Single
                    || spec.requires_mapping != MappingRequirement::Required
                    || !spec.access.read().is_empty()
                    || spec.access.write() != blocks
                    || spec.may_mutate != blocks
                    || spec.auto_remap != BlockSet::COORDINATES.union(BlockSet::PROPERTIES)
                {
                    return Err(OperationError::CipStateContract {
                        operation: spec.method,
                        policy: spec.cip_state,
                        issue: "scaffold source transition requires an exact mapped strong scaffold operation and four write-owned blocks",
                    });
                }
            }
            CipStatePolicy::ReactionSourceTransition => {
                let blocks = BlockSet::TOPOLOGY
                    .union(BlockSet::COORDINATES)
                    .union(BlockSet::PROPERTIES)
                    .union(BlockSet::DERIVED_CACHE);
                let product = matches!(
                    spec.method,
                    "reaction_products_with_params" | "reaction_products_from_inputs" | "run"
                ) && spec.output == MoleculeOpOutput::Multiple
                    && spec.requires_mapping == MappingRequirement::Reconstruction
                    && spec.auto_remap.is_empty();
                let apply = spec.method == "apply_reaction_with_params"
                    && spec.output == MoleculeOpOutput::Single
                    && spec.requires_mapping == MappingRequirement::Required
                    && spec.auto_remap == BlockSet::COORDINATES.union(BlockSet::PROPERTIES);
                if !(product || apply)
                    || spec.kind != crate::MoleculeOpKind::Strong
                    || !spec.access.read().is_empty()
                    || spec.access.write() != blocks
                    || spec.may_mutate != blocks
                {
                    return Err(OperationError::CipStateContract {
                        operation: spec.method,
                        policy: spec.cip_state,
                        issue: "reaction source transition requires an exact strong reaction operation with reconstruction or required mapping and four write-owned blocks",
                    });
                }
            }
            CipStatePolicy::ClearComputed if !writes_cip_blocks => {
                return Err(OperationError::CipStateContract {
                    operation: spec.method,
                    policy: spec.cip_state,
                    issue: "clear requires topology and properties write and may_mutate authority",
                });
            }
            CipStatePolicy::Assign
                if !matches!(
                    spec.method,
                    "with_cip_labels_with_options" | "with_atom_pair_atom_code"
                ) || !writes_cip_blocks =>
            {
                return Err(OperationError::CipStateContract {
                    operation: spec.method,
                    policy: spec.cip_state,
                    issue: "assign requires an exact CIP operation with topology and properties write authority",
                });
            }
            CipStatePolicy::StereoisomerSourceTransition
                if !matches!(
                    spec.method,
                    "enumerate_stereoisomers_with_options"
                        | "enumerate_stereoisomers_with_random_bits"
                ) || !writes_cip_blocks
                    || spec.may_mutate
                        != BlockSet::TOPOLOGY
                            .union(BlockSet::COORDINATES)
                            .union(BlockSet::PROPERTIES)
                            .union(BlockSet::DERIVED_CACHE)
                    || spec.output != MoleculeOpOutput::LazyMultiple
                    || spec.kind != crate::MoleculeOpKind::Weak
                    || spec.requires_mapping != MappingRequirement::None
                    || !spec.access.read().is_empty()
                    || spec.access.write()
                        != BlockSet::TOPOLOGY
                            .union(BlockSet::COORDINATES)
                            .union(BlockSet::PROPERTIES)
                            .union(BlockSet::DERIVED_CACHE) =>
            {
                return Err(OperationError::CipStateContract {
                    operation: spec.method,
                    policy: spec.cip_state,
                    issue: "stereoisomer source transition requires the exact lazy enumeration identity and four write-owned blocks",
                });
            }
            CipStatePolicy::TautomerSourceTransition
                if !matches!(
                    (spec.method, spec.output),
                    (
                        "enumerate_tautomers_with_params",
                        MoleculeOpOutput::Multiple
                    ) | ("canonical_tautomer_with_params", MoleculeOpOutput::Single)
                ) || !writes_cip_blocks =>
            {
                return Err(OperationError::CipStateContract {
                    operation: spec.method,
                    policy: spec.cip_state,
                    issue: "tautomer transition requires the exact multiple-output operation and topology/properties write authority",
                });
            }
            _ => {}
        }
        Ok(())
    }

    #[cfg(feature = "op-contracts")]
    fn validate_effect_action(
        &self,
        action: &'static str,
        states: DerivedState,
        allowed: DerivedState,
    ) -> Result<(), OperationError> {
        Self::validate_effect_contract(self.spec)?;
        if states.is_empty() {
            return Err(Self::effect_error(
                self.spec,
                action,
                states,
                "empty action masks cannot satisfy an obligation",
            ));
        }
        let undeclared = states.difference(allowed);
        if !undeclared.is_empty() {
            return Err(Self::effect_error(
                self.spec,
                action,
                undeclared,
                "state is not declared for this action",
            ));
        }
        let duplicate = states.intersection(self.effect_trace.handled());
        if !duplicate.is_empty() {
            return Err(Self::effect_error(
                self.spec,
                action,
                duplicate,
                "state was already handled",
            ));
        }
        Ok(())
    }

    // Internal proof/invariant inspection borrows storage. This is not an
    // operation-body read capability: that is still generated from access.
    fn current_cache_candidate(&self) -> Result<&DerivedCacheBlock, OperationError> {
        match &self.derived_cache {
            WorkingBlock::Shared => Ok(self.source.derived_cache_runtime()),
            WorkingBlock::Installed(cache) => Ok(cache),
            WorkingBlock::CheckedOut => Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "derived_cache",
            }),
        }
    }

    pub(super) fn mark_cache_updated_runtime(
        &mut self,
        states: DerivedState,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        let allowed = self
            .spec
            .derived_effects
            .recompute
            .union(self.spec.derived_effects.operation_defined);
        #[cfg(feature = "op-contracts")]
        self.validate_effect_action("update", states, allowed)?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::DERIVED_CACHE, "derived_cache")?;
        if matches!(self.derived_cache, WorkingBlock::CheckedOut) {
            return Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "derived_cache",
            });
        }
        if matches!(self.derived_cache, WorkingBlock::Shared)
            && self.direct_writes.contains(BlockSet::DERIVED_CACHE)
        {
            self.source
                .with_operation_blocks_runtime(&RuntimeWritePermit(()), |_, _, _, cache| {
                    Arc::make_mut(cache).mark_valid(states);
                });
        } else {
            self.derived_cache
                .staged_mut(self.source.derived_cache_runtime())
                .mark_valid(states);
        }
        self.effect_trace.updated = self.effect_trace.updated.union(states);
        Ok(())
    }

    pub(super) fn clear_cache_runtime(
        &mut self,
        states: DerivedState,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        let allowed = self
            .spec
            .derived_effects
            .recompute
            .union(self.spec.derived_effects.invalidate)
            .union(self.spec.derived_effects.operation_defined);
        #[cfg(feature = "op-contracts")]
        self.validate_effect_action("clear", states, allowed)?;
        #[cfg(feature = "op-contracts")]
        self.ensure_write_access(BlockSet::DERIVED_CACHE, "derived_cache")?;
        if matches!(self.derived_cache, WorkingBlock::CheckedOut) {
            return Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "derived_cache",
            });
        }
        // A live source cache has already passed validity/storage validation.
        // Clearing only absent states changes no stored fact; record the
        // declared clear without detaching its unchanged shared allocation.
        if matches!(self.derived_cache, WorkingBlock::Shared)
            && self
                .source
                .derived_cache_runtime()
                .valid_states()
                .intersection(states)
                .is_empty()
        {
            self.effect_trace.cleared = self.effect_trace.cleared.union(states);
            return Ok(());
        }
        if matches!(self.derived_cache, WorkingBlock::Shared) {
            if self.direct_writes.contains(BlockSet::DERIVED_CACHE) {
                self.source
                    .clear_operation_cache_runtime(&RuntimeWritePermit(()), states);
            } else {
                let candidate = self.source.derived_cache_runtime().clone_clearing(states);
                self.derived_cache = WorkingBlock::Installed(candidate);
            }
        } else if let WorkingBlock::Installed(cache) = &mut self.derived_cache {
            cache.clear(states);
        }
        self.effect_trace.cleared = self.effect_trace.cleared.union(states);
        Ok(())
    }

    fn current_topology_candidate(&self) -> Result<&TopologyBlock, OperationError> {
        match &self.topology {
            WorkingBlock::Shared => Ok(self.source.topology()),
            WorkingBlock::Installed(topology) => Ok(topology),
            WorkingBlock::CheckedOut => Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "topology",
            }),
        }
    }

    fn current_coordinates_candidate(&self) -> Result<&CoordinateBlock, OperationError> {
        match &self.coordinates {
            WorkingBlock::Shared => Ok(self.source.coordinate_block_runtime()),
            WorkingBlock::Installed(coordinates) => Ok(coordinates),
            WorkingBlock::CheckedOut => Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "coordinates",
            }),
        }
    }

    fn current_properties_candidate(&self) -> Result<&MoleculeProperties, OperationError> {
        match &self.properties {
            WorkingBlock::Shared => Ok(self.source.properties()),
            WorkingBlock::Installed(properties) => Ok(properties),
            WorkingBlock::CheckedOut => Err(OperationError::BlockCheckedOut {
                operation: self.spec.method,
                block: "properties",
            }),
        }
    }

    pub(super) fn prove_preserved_runtime(
        &mut self,
        states: DerivedState,
        proof: PreservationProof,
    ) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        self.validate_effect_action("preserve", states, self.spec.derived_effects.preserve)?;
        // Preservation proofs are diagnostics, not chemistry or cache updates.
        // Compile their scans and comparison-only clones out of ordinary builds.
        #[cfg(feature = "op-contracts")]
        self.validate_preservation_proof(states, proof)?;
        // MMFF also uses this boundary to restore unchanged block sharing.
        // That COW behavior is required in both modes and is not a proof check.
        #[cfg(feature = "cap-forcefields")]
        if proof == PreservationProof::MmffPreparedOptimization {
            self.reuse_unchanged_mmff_blocks()?;
        }
        #[cfg(not(any(feature = "op-contracts", feature = "cap-forcefields")))]
        let _ = proof;
        self.effect_trace.preserved = self.effect_trace.preserved.union(states);
        Ok(())
    }

    #[cfg(feature = "op-contracts")]
    fn validate_preservation_proof(
        &self,
        states: DerivedState,
        proof: PreservationProof,
    ) -> Result<(), OperationError> {
        match proof {
            PreservationProof::AtomUserProperties => {
                if OPERATION_CONTRACTS_ENABLED {
                    let source = self.before_topology();
                    let candidate = self.current_topology_candidate()?;
                    let mut valid = source.atoms.len() == candidate.atoms.len()
                        && source.bonds == candidate.bonds
                        && source.adjacency == candidate.adjacency
                        && source.stereo_groups == candidate.stereo_groups
                        && source.substance_groups == candidate.substance_groups;
                    if valid {
                        for (old, new) in source.atoms.iter().zip(&candidate.atoms) {
                            if old == new {
                                continue;
                            }
                            let mut old = old.clone();
                            let mut new = new.clone();
                            for atom in [&mut old, &mut new] {
                                let keys: Vec<_> = atom
                                    .property_records(false, false)
                                    .map_err(OperationError::AtomProperty)?
                                    .filter(|(key, _)| {
                                        cosmolkit_model::is_user_atom_property(key.as_bytes())
                                    })
                                    .map(|(key, _)| key.clone())
                                    .collect();
                                for key in keys {
                                    atom.clear_prop(key).map_err(OperationError::AtomProperty)?;
                                }
                            }
                            valid &= old == new;
                        }
                    }
                    if !valid {
                        return Err(Self::effect_error(
                            self.spec,
                            "preserve",
                            states,
                            "user-property proof changed chemical or reserved state",
                        ));
                    }
                }
            }
            PreservationProof::UnchangedInput => {
                let unchanged = self.current_topology_candidate()? == self.before_topology()
                    && coordinates_preserved(
                        self.before_coordinates(),
                        self.current_coordinates_candidate()?,
                    )
                    && self.current_properties_candidate()? == self.before_properties()
                    && self
                        .current_cache_candidate()?
                        .valid_states()
                        .intersection(states)
                        == self
                            .source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states);
                if !unchanged {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "unchanged-input proof failed",
                    ));
                }
            }
            PreservationProof::StableAtomCoordinates => {
                let source = self.before_topology();
                let candidate = self.current_topology_candidate()?;
                let stable_atoms = source.atoms.len() == candidate.atoms.len()
                    && source
                        .atoms
                        .iter()
                        .zip(&candidate.atoms)
                        .all(|(before, after)| {
                            before.id() == after.id()
                                && before.atomic_number() == after.atomic_number()
                        });
                let unchanged_coordinates = coordinates_preserved(
                    self.before_coordinates(),
                    self.current_coordinates_candidate()?,
                );
                let unchanged_validity = self
                    .current_cache_candidate()?
                    .valid_states()
                    .intersection(states)
                    == self
                        .source
                        .derived_cache_runtime()
                        .valid_states()
                        .intersection(states);
                if !DerivedState::COORDINATES.contains(states)
                    || !stable_atoms
                    || !unchanged_coordinates
                    || !unchanged_validity
                {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "stable-atom coordinate proof failed",
                    ));
                }
            }
            PreservationProof::CoordinateOnly => {
                let non_coordinate_blocks_are_unchanged = self.current_topology_candidate()?
                    == self.before_topology()
                    && self.current_properties_candidate()? == self.before_properties();
                let coordinates_are_valid = self
                    .current_coordinates_candidate()?
                    .validate_for_atom_count(self.source.num_atoms())
                    .is_ok();
                let preserved_cache_state_is_unchanged = self
                    .current_cache_candidate()?
                    .valid_states()
                    .intersection(states)
                    == self
                        .source
                        .derived_cache_runtime()
                        .valid_states()
                        .intersection(states);
                if !non_coordinate_blocks_are_unchanged
                    || !coordinates_are_valid
                    || !preserved_cache_state_is_unchanged
                {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "coordinate-only proof failed",
                    ));
                }
            }
            PreservationProof::StereoisomerRingFamilies => {
                let source = self.before_topology();
                let candidate = self.current_topology_candidate()?;
                if self.spec.cip_state != CipStatePolicy::StereoisomerSourceTransition
                    || states != DerivedState::RING_FAMILIES
                    || !same_ring_graph(source, candidate)
                    || self
                        .current_cache_candidate()?
                        .valid_states()
                        .intersection(states)
                        != self
                            .source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states)
                {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "source stereoisomer ring-family graph proof failed",
                    ));
                }
            }
            PreservationProof::StereoCleanup => {
                let candidate = self.current_topology_candidate()?;
                let source = self.before_topology();
                let mut normalized = candidate.clone();
                let mut expected = std::borrow::Cow::Borrowed(source);
                let stable_shape = normalized.atoms.len() == source.atoms.len()
                    && normalized.bonds.len() == source.bonds.len();
                if stable_shape {
                    for (index, (atom, source_atom)) in
                        normalized.atoms.iter_mut().zip(&source.atoms).enumerate()
                    {
                        atom.set_chiral_tag(source_atom.chiral_tag());
                        atom.set_chiral_permutation(source_atom.chiral_permutation());
                        // FindStereo.cpp runCleanup calls findChiralAtomSpecialCases
                        // with allowPartialGroups=false. Chirality.cpp removes only
                        // invalid cached ring partners; replay that exact deletion
                        // on the source, including computed-name membership/order.
                        // No additions or value changes are authorized by this
                        // cleanup proof; all other topology fields compare exactly.
                        if source_atom.prop("_ringStereoAtoms").is_some()
                            && atom.prop("_ringStereoAtoms").is_none()
                        {
                            expected.to_mut().atoms[index]
                                .clear_prop("_ringStereoAtoms")
                                .map_err(OperationError::AtomProperty)?;
                        }
                    }
                    for (bond, source_bond) in normalized.bonds.iter_mut().zip(&source.bonds) {
                        bond.set_direction(source_bond.direction());
                        bond.set_stereo_atoms(source_bond.stereo_atoms());
                        if bond.set_stereo(source_bond.stereo()).is_err() {
                            return Err(Self::effect_error(
                                self.spec,
                                "preserve",
                                states,
                                "source stereo could not be restored for proof",
                            ));
                        }
                    }
                }
                let only_stereo_changed = stable_shape && normalized == *expected;
                let preserved_blocks_are_unchanged = self.current_coordinates_candidate()?
                    == self.before_coordinates()
                    && self.current_properties_candidate()? == self.before_properties()
                    && self
                        .current_cache_candidate()?
                        .valid_states()
                        .intersection(states)
                        == self
                            .source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states);
                if !only_stereo_changed || !preserved_blocks_are_unchanged {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "stereo-cleanup proof failed",
                    ));
                }
            }
            PreservationProof::StructureTagAssignment {
                clear_stereochem_done,
            } => {
                const ASSIGNMENT_PROPERTIES: [&str; 2] =
                    ["_chiralPermutation", "_NonExplicit3DChirality"];
                let candidate = self.current_topology_candidate()?;
                let source = self.before_topology();
                let mut property_error: Option<OperationError> = None;
                let atoms_only_change_structure_tags = candidate.atoms.len() == source.atoms.len()
                    && candidate.atoms.iter().zip(&source.atoms).all(
                        |(candidate_atom, source_atom)| {
                            let mut expected = source_atom.clone();
                            expected.set_chiral_tag(candidate_atom.chiral_tag());
                            expected.set_chiral_permutation(candidate_atom.chiral_permutation());
                            for key in ASSIGNMENT_PROPERTIES {
                                if let Some(value) = candidate_atom.prop(key) {
                                    if expected.set_prop(key, value).is_err() {
                                        return false;
                                    }
                                } else {
                                    if let Err(error) = expected.clear_prop(key) {
                                        property_error = Some(OperationError::AtomProperty(error));
                                        return false;
                                    }
                                }
                            }
                            expected == *candidate_atom
                        },
                    );
                if let Some(error) = property_error {
                    return Err(error);
                }
                let topology_identity_is_stable = atoms_only_change_structure_tags
                    && candidate.bonds == source.bonds
                    && candidate.substance_groups == source.substance_groups
                    && candidate.stereo_groups == source.stereo_groups
                    && candidate.adjacency == source.adjacency;

                let mut expected_properties = self.before_properties().clone();
                if clear_stereochem_done {
                    expected_properties
                        .clear_prop("_StereochemDone")
                        .map_err(OperationError::InvalidProperty)?;
                }
                let preserved_blocks_are_unchanged = coordinates_preserved(
                    self.before_coordinates(),
                    self.current_coordinates_candidate()?,
                ) && self.current_properties_candidate()?
                    == &expected_properties
                    && self
                        .current_cache_candidate()?
                        .valid_states()
                        .intersection(states)
                        == self
                            .source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states);
                if !topology_identity_is_stable || !preserved_blocks_are_unchanged {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "structure-tag-assignment proof failed",
                    ));
                }
            }
            PreservationProof::CipLabelAssignment => {
                // Strict preservation compares source-shaped computed metadata
                // after replaying only the already owned CIP fields. Every other
                // key, tag, computed membership/order and chemical field remains
                // compared exactly. Replaying metadata adds O(P) strict-check
                // work to the existing cloned comparison; it grants no new key.
                const ATOM_KEYS: [&str; 2] = ["_CIPCode", "_CIPNeighborOrder"];
                const BOND_KEYS: [&str; 2] = ["_CIPCode", "_CIPNeighborOrder"];
                let candidate = self.current_topology_candidate()?;
                let source = self.before_topology();
                let mut property_error: Option<OperationError> = None;
                let atoms_only_change_cip = candidate.atoms.len() == source.atoms.len()
                    && candidate.atoms.iter().zip(&source.atoms).all(
                        |(candidate_atom, source_atom)| {
                            let mut expected = source_atom.clone();
                            let mut actual = candidate_atom.clone();
                            // Compare all unowned state, including property types,
                            // computed flags and relative insertion order. The CIP
                            // owner clears/reinserts its own keys; reconstructing
                            // them in a fixed order invents a constraint absent
                            // from the operation contract.
                            for key in ATOM_KEYS {
                                // Native RDProps setProp(computed=true) creates
                                // computed metadata even when it was absent.
                                // Recreate only this existing owned key's effect
                                // before stripping it from both comparison values.
                                let replay = (|| {
                                    if candidate_atom.is_prop_computed(key).map_err(
                                        cosmolkit_model::AtomPropertyError::ComputedListKind,
                                    )? {
                                        if let Some(value) = candidate_atom.prop(key) {
                                            expected.set_computed_prop(key, value)?;
                                        }
                                    }
                                    Ok::<_, cosmolkit_model::AtomPropertyError>(())
                                })();
                                if let Err(error) = replay {
                                    property_error = Some(OperationError::AtomProperty(error));
                                    return false;
                                }
                                if let Err(error) = expected
                                    .clear_prop(key)
                                    .and_then(|_| actual.clear_prop(key))
                                {
                                    property_error = Some(OperationError::AtomProperty(error));
                                    return false;
                                }
                            }
                            expected == actual
                        },
                    );
                let bonds_only_change_cip = candidate.bonds.len() == source.bonds.len()
                    && candidate.bonds.iter().zip(&source.bonds).all(
                        |(candidate_bond, source_bond)| {
                            let normalized_stereo = match source_bond.stereo() {
                                cosmolkit_model::BondStereo::E => {
                                    candidate_bond.stereo() == cosmolkit_model::BondStereo::E
                                        || candidate_bond.stereo()
                                            == cosmolkit_model::BondStereo::Trans
                                }
                                cosmolkit_model::BondStereo::Z => {
                                    candidate_bond.stereo() == cosmolkit_model::BondStereo::Z
                                        || candidate_bond.stereo()
                                            == cosmolkit_model::BondStereo::Cis
                                }
                                stereo => candidate_bond.stereo() == stereo,
                            };
                            let stereo_atoms_are_allowed = if matches!(
                                source_bond.stereo(),
                                cosmolkit_model::BondStereo::E
                                    | cosmolkit_model::BondStereo::Z
                                    | cosmolkit_model::BondStereo::Cis
                                    | cosmolkit_model::BondStereo::Trans
                            ) {
                                true
                            } else {
                                candidate_bond.stereo_atoms() == source_bond.stereo_atoms()
                            };
                            if !normalized_stereo || !stereo_atoms_are_allowed {
                                return false;
                            }

                            let mut expected = source_bond.clone();
                            let mut actual = candidate_bond.clone();
                            expected.set_stereo_atoms(candidate_bond.stereo_atoms());
                            if expected.set_stereo(candidate_bond.stereo()).is_err() {
                                return false;
                            }
                            for key in BOND_KEYS {
                                // Native RDProps setProp(computed=true) creates
                                // computed metadata even when it was absent.
                                // Recreate only this existing owned key's effect
                                // before stripping it from both comparison values.
                                let replay = (|| {
                                    if candidate_bond.is_prop_computed(key).map_err(
                                        cosmolkit_model::BondValueError::ComputedListKind,
                                    )? {
                                        if let Some(value) = candidate_bond.prop(key) {
                                            expected.set_computed_prop(key, value)?;
                                        }
                                    }
                                    Ok::<_, cosmolkit_model::BondValueError>(())
                                })();
                                if let Err(error) = replay {
                                    property_error = Some(OperationError::BondProperty(error));
                                    return false;
                                }
                                if let Err(error) = expected
                                    .clear_prop(key)
                                    .and_then(|_| actual.clear_prop(key))
                                {
                                    property_error = Some(OperationError::BondProperty(error));
                                    return false;
                                }
                            }
                            expected == actual
                        },
                    );
                if let Some(error) = property_error {
                    return Err(error);
                }
                let topology_identity_is_stable = atoms_only_change_cip
                    && bonds_only_change_cip
                    && candidate.adjacency == source.adjacency
                    && candidate.substance_groups == source.substance_groups
                    && candidate.stereo_groups == source.stereo_groups;

                let mut expected_properties = self.before_properties().clone();
                expected_properties
                    .clear_prop("_CIPComputed")
                    .map_err(OperationError::InvalidProperty)?;
                if let Some(value) = self.current_properties_candidate()?.prop("_CIPComputed") {
                    let result = if self
                        .current_properties_candidate()?
                        .is_prop_computed("_CIPComputed")
                        .map_err(|error| {
                            OperationError::InvalidProperty(
                                cosmolkit_model::MoleculePropertyError::ComputedListKind(error),
                            )
                        })? {
                        expected_properties.set_computed_prop("_CIPComputed", value)
                    } else {
                        expected_properties.set_prop("_CIPComputed", value)
                    };
                    if result.is_err() {
                        return Err(Self::effect_error(
                            self.spec,
                            "preserve",
                            states,
                            "CIP-label property proof could not normalize completion state",
                        ));
                    }
                }
                let preserved_blocks_are_unchanged = self.current_coordinates_candidate()?
                    == self.before_coordinates()
                    && self.current_properties_candidate()? == &expected_properties
                    && self
                        .current_cache_candidate()?
                        .valid_states()
                        .intersection(states)
                        == self
                            .source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states);
                if !topology_identity_is_stable || !preserved_blocks_are_unchanged {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "CIP-label assignment changed state outside its declared fields",
                    ));
                }
            }
            PreservationProof::LeafAtomAppend => {
                let ring_states = DerivedState::RINGS.union(DerivedState::RING_FAMILIES);
                if !states.difference(ring_states).is_empty() {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "leaf-atom-append proof only applies to ring state",
                    ));
                }

                let candidate = self.current_topology_candidate()?;
                let source = self.before_topology();
                let mapping = self.topology_mapping.as_ref().ok_or_else(|| {
                    Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "leaf-atom-append proof requires a recorded topology mapping",
                    )
                })?;
                mapping
                    .validate_for_counts(
                        source.atoms.len(),
                        candidate.atoms.len(),
                        source.bonds.len(),
                        candidate.bonds.len(),
                    )
                    .map_err(|_| {
                        Self::effect_error(
                            self.spec,
                            "preserve",
                            states,
                            "leaf-atom-append mapping is invalid",
                        )
                    })?;

                let atom_prefix_is_identity =
                    source.atoms.iter().enumerate().all(|(index, atom)| {
                        candidate
                            .atoms
                            .get(index)
                            .is_some_and(|candidate| candidate.id() == atom.id())
                            && mapping.atoms().old_to_new()[index] == Some(atom.id())
                            && mapping.atoms().new_to_old()[index] == Some(atom.id())
                    });
                let bond_prefix_is_identity =
                    source.bonds.iter().enumerate().all(|(index, bond)| {
                        candidate.bonds.get(index).is_some_and(|candidate| {
                            candidate.id() == bond.id()
                                && candidate.begin() == bond.begin()
                                && candidate.end() == bond.end()
                        }) && mapping.bonds().old_to_new()[index] == Some(bond.id())
                            && mapping.bonds().new_to_old()[index] == Some(bond.id())
                    });
                let appended_atom_count = candidate.atoms.len().saturating_sub(source.atoms.len());
                let appended_bond_count = candidate.bonds.len().saturating_sub(source.bonds.len());
                let appended_mapping_is_none = mapping
                    .atoms()
                    .new_to_old()
                    .get(source.atoms.len()..)
                    .is_some_and(|rows| rows.iter().all(Option::is_none))
                    && mapping
                        .bonds()
                        .new_to_old()
                        .get(source.bonds.len()..)
                        .is_some_and(|rows| rows.iter().all(Option::is_none));
                let appended_atoms_are_terminal_hydrogens = candidate
                    .atoms
                    .get(source.atoms.len()..)
                    .is_some_and(|atoms| {
                        atoms.iter().all(|atom| {
                            atom.atomic_number() == 1
                                && candidate.adjacency.neighbors_of(atom.id().index()).len() == 1
                        })
                    });
                let appended_bonds_attach_one_new_hydrogen = candidate
                    .bonds
                    .get(source.bonds.len()..)
                    .is_some_and(|bonds| {
                        bonds.iter().all(|bond| {
                            let begin_is_new = bond.begin().index() >= source.atoms.len();
                            let end_is_new = bond.end().index() >= source.atoms.len();
                            begin_is_new != end_is_new
                        })
                    });
                let extended_state_is_unchanged = candidate.substance_groups
                    == source.substance_groups
                    && candidate.stereo_groups == source.stereo_groups;

                let all_states = DerivedState::RINGS
                    .union(DerivedState::RING_FAMILIES)
                    .union(DerivedState::VALENCE)
                    .union(DerivedState::AROMATICITY)
                    .union(DerivedState::STEREO)
                    .union(DerivedState::COORDINATES)
                    .union(DerivedState::DRAWING)
                    .union(DerivedState::FINGERPRINT);
                let mut candidate_cache = self.current_cache_candidate()?.clone();
                let mut source_cache = self.source.derived_cache_runtime().clone();
                let non_preserved = all_states.difference(states);
                candidate_cache.clear(non_preserved);
                source_cache.clear(non_preserved);
                let preserved_cache_is_unchanged = candidate_cache == source_cache;

                if !atom_prefix_is_identity
                    || !bond_prefix_is_identity
                    || candidate.atoms.len() < source.atoms.len()
                    || candidate.bonds.len() < source.bonds.len()
                    || appended_atom_count != appended_bond_count
                    || !appended_mapping_is_none
                    || !appended_atoms_are_terminal_hydrogens
                    || !appended_bonds_attach_one_new_hydrogen
                    || !extended_state_is_unchanged
                    || !preserved_cache_is_unchanged
                {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "leaf-atom-append proof failed",
                    ));
                }
            }
            #[cfg(feature = "cap-standardization")]
            PreservationProof::ChargeSiteAssignment => {
                let before = self.before_topology();
                let after = self.current_topology_candidate()?;
                let ring_states = DerivedState::RINGS.union(DerivedState::RING_FAMILIES);
                if states != ring_states
                    || !same_ring_graph(before, after)
                    || self
                        .original_cache_valid
                        .unwrap_or_else(|| self.source.derived_cache_runtime().valid_states())
                        .intersection(states)
                        != self
                            .current_cache_candidate()?
                            .valid_states()
                            .intersection(states)
                {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "charge edit changed the ring graph or ring-cache validity",
                    ));
                }
            }
            PreservationProof::RadicalElectronAssignment => {
                let candidate = self.current_topology_candidate()?;
                let source = self.before_topology();
                let atoms_only_change_radicals = candidate.atoms.len() == source.atoms.len()
                    && candidate.atoms.iter().zip(&source.atoms).all(
                        |(candidate_atom, source_atom)| {
                            let mut expected = source_atom.clone();
                            expected.set_radical_electrons(candidate_atom.radical_electrons());
                            &expected == candidate_atom
                        },
                    );
                let topology_identity_is_stable = atoms_only_change_radicals
                    && candidate.bonds == source.bonds
                    && candidate.substance_groups == source.substance_groups
                    && candidate.stereo_groups == source.stereo_groups
                    && candidate.adjacency == source.adjacency;
                let preserved_blocks_are_unchanged = self.current_coordinates_candidate()?
                    == self.before_coordinates()
                    && self.current_properties_candidate()? == self.before_properties()
                    && self
                        .current_cache_candidate()?
                        .valid_states()
                        .intersection(states)
                        == self
                            .source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states);
                if !topology_identity_is_stable || !preserved_blocks_are_unchanged {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "radical-electron-assignment proof failed",
                    ));
                }
            }
            PreservationProof::KekulizeBondAssignment => {
                let candidate = self.current_topology_candidate()?;
                let source = self.before_topology();
                let atoms_only_change_kekulize_fields = candidate.atoms.len() == source.atoms.len()
                    && candidate.atoms.iter().zip(&source.atoms).all(
                        |(candidate_atom, source_atom)| {
                            let mut expected = source_atom.clone();
                            expected.set_aromatic(candidate_atom.is_aromatic());
                            expected.set_no_implicit(candidate_atom.no_implicit());
                            expected.set_explicit_hydrogens(candidate_atom.explicit_hydrogens());
                            &expected == candidate_atom
                        },
                    );
                let bonds_only_change_kekulize_fields = candidate.bonds.len() == source.bonds.len()
                    && candidate.bonds.iter().zip(&source.bonds).all(
                        |(candidate_bond, source_bond)| {
                            let mut expected = source_bond.clone();
                            expected.set_order(candidate_bond.order());
                            expected.set_aromatic(candidate_bond.is_aromatic());
                            expected.set_direction(candidate_bond.direction());
                            &expected == candidate_bond
                        },
                    );
                let topology_identity_is_stable = atoms_only_change_kekulize_fields
                    && bonds_only_change_kekulize_fields
                    && candidate.substance_groups == source.substance_groups
                    && candidate.stereo_groups == source.stereo_groups
                    && candidate.adjacency == source.adjacency;
                let preserved_blocks_are_unchanged = self.current_coordinates_candidate()?
                    == self.before_coordinates()
                    && self.current_properties_candidate()? == self.before_properties()
                    && self
                        .current_cache_candidate()?
                        .valid_states()
                        .intersection(states)
                        == self
                            .source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states);
                if !topology_identity_is_stable || !preserved_blocks_are_unchanged {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "kekulize-bond-assignment proof failed",
                    ));
                }
            }
            #[cfg(feature = "cap-aromaticity")]
            PreservationProof::AromaticityAssignment(model) => {
                let candidate = self.current_topology_candidate()?;
                let source = self.before_topology();
                let source_valence = self.source.derived_cache_runtime().valence_assignment();
                let mmff = model == crate::AromaticityModel::Mmff94;
                let kekulizes = mmff && source.atoms.iter().any(cosmolkit_model::Atom::is_aromatic);
                let atoms_only_change_aromaticity_fields = candidate.atoms.len()
                    == source.atoms.len()
                    && candidate.atoms.iter().zip(&source.atoms).all(
                        |(candidate_atom, source_atom)| {
                            let mut expected = source_atom.clone();
                            expected.set_aromatic(candidate_atom.is_aromatic());
                            expected.set_explicit_hydrogens(candidate_atom.explicit_hydrogens());
                            if kekulizes
                                && source_atom.is_aromatic()
                                && matches!(source_atom.atomic_number(), 7 | 15)
                                && source_atom.formal_charge() == 0
                                && source_atom.explicit_hydrogens() == 1
                                && !candidate_atom.no_implicit()
                            {
                                expected.set_no_implicit(false);
                            }
                            // Kekulize writes selected atom valences; setMMFFAromaticity
                            // then refreshes the heteroatoms in the rings it aromatizes.
                            if kekulizes
                                || (mmff
                                    && candidate_atom.is_aromatic()
                                    && candidate_atom.atomic_number() != 6)
                            {
                                expected.set_source_valence_facts(
                                    candidate_atom.source_valence_facts(),
                                );
                            } else if let Some(valence) = source_valence {
                                expected.set_source_valence_facts(
                                    valence.source_atom_facts(source_atom.id()),
                                );
                            }
                            &expected == candidate_atom
                        },
                    );
                let bonds_only_change_aromaticity_fields = candidate.bonds.len()
                    == source.bonds.len()
                    && candidate.bonds.iter().zip(&source.bonds).all(
                        |(candidate_bond, source_bond)| {
                            let mut expected = source_bond.clone();
                            expected.set_order(candidate_bond.order());
                            expected.set_aromatic(candidate_bond.is_aromatic());
                            &expected == candidate_bond
                        },
                    );
                let topology_identity_is_stable = atoms_only_change_aromaticity_fields
                    && bonds_only_change_aromaticity_fields
                    && candidate.substance_groups == source.substance_groups
                    && candidate.stereo_groups == source.stereo_groups
                    && candidate.adjacency == source.adjacency;
                let preserved_blocks_are_unchanged = self.current_coordinates_candidate()?
                    == self.before_coordinates()
                    && self.current_properties_candidate()? == self.before_properties()
                    && self
                        .current_cache_candidate()?
                        .valid_states()
                        .intersection(states)
                        == self
                            .source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states);
                if !topology_identity_is_stable || !preserved_blocks_are_unchanged {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "aromaticity-assignment proof failed",
                    ));
                }
            }
            #[cfg(feature = "cap-forcefields")]
            PreservationProof::MmffPreparedOptimization => {
                // MMFF preparation preserves graph identity and only adjusts
                // aromatic atom/H, bond-order flags and Kekulize direction
                // cleanup; minimization may alter stored 3D positions.
                // Existing proof variants and their checks remain unchanged.
                let allowed = DerivedState::RING_FAMILIES.union(DerivedState::COORDINATES);
                let candidate = self.current_topology_candidate()?;
                let source = self.before_topology();
                // Preparation guard and its source anchors are owned by
                // cosmolkit-forcefields/src/mmff/mol_properties.rs::new_prepared
                // (ForceFieldHelpers/MMFF/AtomTyper.cpp:2354-2366).
                // Structural permission only: the domain owner still selects
                // Kekule bonds; runtime must not replay the chemical algorithm.
                let kekulize_preparation =
                    self.before_properties().prop("_MMFFSanitized").is_none()
                        && source.atoms.iter().any(|atom| atom.is_aromatic());
                let expected_bond = |row: &cosmolkit_model::Bond, old: &cosmolkit_model::Bond| {
                    let mut expected = old.clone();
                    expected.set_order(row.order());
                    expected.set_aromatic(row.is_aromatic());
                    // Direction cleanup and its verbatim source anchors remain
                    // in cosmolkit-core/src/kekulize.rs::kekulize_matching_worker_mut
                    // (Kekulize.cpp:350-391): aromatic or dummy-incident candidate
                    // bonds may lose direction when selected as double bonds.
                    // backTrack may subsequently restore SINGLE without
                    // restoring direction; MMFF also reassigns aromaticity.
                    // Thus final bond order cannot identify every legal cleanup.
                    // Borrowed O(1) eligibility checks retain the original one
                    // comparison clone per bond, with no extra topology copy.
                    if kekulize_preparation
                        && row.direction() == crate::BondDirection::None
                        && (old.is_aromatic()
                            || source.atoms[old.begin().index()].atomic_number() == 0
                            || source.atoms[old.end().index()].atomic_number() == 0)
                    {
                        expected.set_direction(crate::BondDirection::None);
                    }
                    expected
                };
                let atom_rows = candidate.atoms.len() == source.atoms.len()
                    && candidate.atoms.iter().zip(&source.atoms).all(|(row, old)| {
                        let mut expected = old.clone();
                        expected.set_aromatic(row.is_aromatic());
                        expected.set_explicit_hydrogens(row.explicit_hydrogens());
                        if row.is_aromatic() && row.atomic_number() != 6 {
                            expected.set_source_valence_facts(row.source_valence_facts());
                        }
                        &expected == row
                    });
                let bond_rows = candidate.bonds.len() == source.bonds.len()
                    && candidate
                        .bonds
                        .iter()
                        .zip(&source.bonds)
                        .all(|(row, old)| &expected_bond(row, old) == row);
                let graph_identity = atom_rows
                    && bond_rows
                    && candidate.adjacency == source.adjacency
                    && candidate.substance_groups == source.substance_groups
                    && candidate.stereo_groups == source.stereo_groups;
                let coordinates = self.current_coordinates_candidate()?;
                let old_coordinates = self.before_coordinates();
                let coordinate_metadata = coordinates.conformers_2d
                    == old_coordinates.conformers_2d
                    && coordinates.source_coordinate_dim == old_coordinates.source_coordinate_dim
                    && coordinates.source_conformer_order == old_coordinates.source_conformer_order
                    && coordinates.conformers_3d.len() == old_coordinates.conformers_3d.len()
                    && coordinates
                        .conformers_3d
                        .iter()
                        .zip(&old_coordinates.conformers_3d)
                        .all(|(row, old)| {
                            row.id() == old.id()
                                && row.is_3d() == old.is_3d()
                                && row.props() == old.props()
                        })
                    && coordinates
                        .validate_for_atom_count(source.atoms.len())
                        .is_ok();
                let mut expected_properties = self.before_properties().clone();
                // Exact native tag and computed-list lifecycle; every other
                // property and its source insertion order remain checked.
                if expected_properties.prop("_MMFFSanitized").is_none() {
                    expected_properties
                        .set_computed_prop("_MMFFSanitized", 1_i32)
                        .map_err(OperationError::InvalidProperty)?;
                }
                let properties_match = self.current_properties_candidate()? == &expected_properties;
                let cache_match = self
                    .current_cache_candidate()?
                    .valid_states()
                    .intersection(states)
                    == self
                        .source
                        .derived_cache_runtime()
                        .valid_states()
                        .intersection(states);
                #[cfg(any(feature = "cap-rings", feature = "cap-fingerprints"))]
                let cache_match = cache_match
                    && self.current_cache_candidate()?.ring_family_info()
                        == self.source.derived_cache_runtime().ring_family_info();
                if !allowed.contains(states)
                    || !graph_identity
                    || !coordinate_metadata
                    || !properties_match
                    || !cache_match
                {
                    // Diagnose only a rejected candidate. Keep the complete
                    // equality checks above authoritative, including fields not
                    // individually named here. No formatting on the success path.
                    macro_rules! check_preserved {
                        ($field:expr, $expected:expr, $actual:expr) => {{
                            let expected = &$expected;
                            let actual = &$actual;
                            if expected != actual {
                                return Err(OperationError::DerivedPreservationMismatch {
                                    operation: self.spec.method,
                                    states,
                                    field: $field.into(),
                                    expected: format!("{expected:?}"),
                                    actual: format!("{actual:?}"),
                                });
                            }
                        }};
                    }
                    if !allowed.contains(states) {
                        return Err(Self::effect_error(
                            self.spec,
                            "preserve",
                            states,
                            "MMFF proof supports only ring-family and coordinate preservation",
                        ));
                    }
                    check_preserved!(
                        "topology.atoms.len",
                        source.atoms.len(),
                        candidate.atoms.len()
                    );
                    for (index, (old, row)) in source.atoms.iter().zip(&candidate.atoms).enumerate()
                    {
                        let mut expected = old.clone();
                        expected.set_aromatic(row.is_aromatic());
                        expected.set_explicit_hydrogens(row.explicit_hydrogens());
                        if &expected != row {
                            macro_rules! atom_field {
                                ($($getter:ident),+ $(,)?) => {$(
                                    check_preserved!(format!("topology.atoms[{index}].{}", stringify!($getter)), expected.$getter(), row.$getter());
                                )+};
                            }
                            atom_field!(
                                id,
                                element,
                                formal_charge,
                                source_valence_facts,
                                chiral_tag,
                                chiral_permutation,
                                unknown_stereo,
                                mol_parity,
                                mol_inversion_flag,
                                implicit_hydrogen,
                                tracked_isotopic_hydrogens,
                                isotope,
                                atom_map,
                                no_implicit,
                                radical_electrons,
                                hybridization,
                                temporary_flags,
                                pdb_residue_info,
                                template_attachment_order,
                                props
                            );
                            check_preserved!(format!("topology.atoms[{index}]"), &expected, row);
                        }
                    }
                    check_preserved!(
                        "topology.bonds.len",
                        source.bonds.len(),
                        candidate.bonds.len()
                    );
                    for (index, (old, row)) in source.bonds.iter().zip(&candidate.bonds).enumerate()
                    {
                        let expected = expected_bond(row, old);
                        if &expected != row {
                            macro_rules! bond_field {
                                ($($getter:ident),+ $(,)?) => {$(
                                    check_preserved!(format!("topology.bonds[{index}].{}", stringify!($getter)), expected.$getter(), row.$getter());
                                )+};
                            }
                            bond_field!(
                                id,
                                begin,
                                end,
                                is_conjugated,
                                direction,
                                stereo,
                                stereo_atom_references,
                                unknown_stereo,
                                temporary_flags,
                                props,
                                query
                            );
                            check_preserved!(format!("topology.bonds[{index}]"), &expected, row);
                        }
                    }
                    check_preserved!("topology.adjacency", source.adjacency, candidate.adjacency);
                    check_preserved!(
                        "topology.substance_groups",
                        source.substance_groups,
                        candidate.substance_groups
                    );
                    check_preserved!(
                        "topology.stereo_groups",
                        source.stereo_groups,
                        candidate.stereo_groups
                    );
                    check_preserved!(
                        "coordinates.conformers_2d",
                        old_coordinates.conformers_2d,
                        coordinates.conformers_2d
                    );
                    check_preserved!(
                        "coordinates.source_coordinate_dim",
                        old_coordinates.source_coordinate_dim,
                        coordinates.source_coordinate_dim
                    );
                    check_preserved!(
                        "coordinates.source_conformer_order",
                        old_coordinates.source_conformer_order,
                        coordinates.source_conformer_order
                    );
                    check_preserved!(
                        "coordinates.conformers_3d.len",
                        old_coordinates.conformers_3d.len(),
                        coordinates.conformers_3d.len()
                    );
                    for (index, (old, row)) in old_coordinates
                        .conformers_3d
                        .iter()
                        .zip(&coordinates.conformers_3d)
                        .enumerate()
                    {
                        check_preserved!(
                            format!("coordinates.conformers_3d[{index}].id"),
                            old.id(),
                            row.id()
                        );
                        check_preserved!(
                            format!("coordinates.conformers_3d[{index}].is_3d"),
                            old.is_3d(),
                            row.is_3d()
                        );
                        check_preserved!(
                            format!("coordinates.conformers_3d[{index}].props"),
                            old.props(),
                            row.props()
                        );
                    }
                    if let Err(error) = coordinates.validate_for_atom_count(source.atoms.len()) {
                        return Err(OperationError::InvalidCoordinates(error));
                    }
                    let properties = self.current_properties_candidate()?;
                    check_preserved!(
                        "properties.props[_MMFFSanitized]",
                        expected_properties.prop("_MMFFSanitized"),
                        properties.prop("_MMFFSanitized")
                    );
                    check_preserved!(
                        "properties.name",
                        expected_properties.name(),
                        properties.name()
                    );
                    check_preserved!(
                        "properties.sdf_data_fields",
                        expected_properties.sdf_data_fields(),
                        properties.sdf_data_fields()
                    );
                    check_preserved!(
                        "properties.sdf_property_lists",
                        expected_properties.sdf_property_lists(),
                        properties.sdf_property_lists()
                    );
                    for key in expected_properties
                        .props()
                        .keys()
                        .chain(properties.props().keys())
                    {
                        check_preserved!(
                            match std::str::from_utf8(key.as_bytes()) {
                                Ok(text) => format!("properties.props[{text:?}]"),
                                Err(_) => format!("properties.props[bytes {:?}]", key.as_bytes()),
                            },
                            expected_properties.prop(key),
                            properties.prop(key)
                        );
                    }
                    // PropertyStore equality also checks insertion order and
                    // bookkeeping, not just the name/value map.
                    check_preserved!("properties", &expected_properties, properties);
                    check_preserved!(
                        "derived_cache.preserved_valid_states",
                        self.source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states),
                        self.current_cache_candidate()?
                            .valid_states()
                            .intersection(states)
                    );
                    #[cfg(any(feature = "cap-rings", feature = "cap-fingerprints"))]
                    check_preserved!(
                        "derived_cache.ring_family_info",
                        self.source.derived_cache_runtime().ring_family_info(),
                        self.current_cache_candidate()?.ring_family_info()
                    );
                    return Err(OperationError::DerivedPreservationMismatch {
                        operation: self.spec.method,
                        states,
                        field: "MMFF.(graph_identity, coordinate_metadata, properties, cache)"
                            .into(),
                        expected: format!("{:?}", (true, true, true, true)),
                        actual: format!(
                            "{:?}",
                            (
                                graph_identity,
                                coordinate_metadata,
                                properties_match,
                                cache_match
                            )
                        ),
                    });
                }
            }
            PreservationProof::SanitizeTopologyState => {
                let candidate = self.current_topology_candidate()?;
                let source = self.before_topology();
                let atom_identity_is_stable = candidate.atoms.len() == source.atoms.len()
                    && candidate.atoms.iter().zip(&source.atoms).all(
                        |(candidate_atom, source_atom)| candidate_atom.id() == source_atom.id(),
                    );
                let bond_identity_is_stable = candidate.bonds.len() == source.bonds.len()
                    && candidate.bonds.iter().zip(&source.bonds).all(
                        |(candidate_bond, source_bond)| {
                            candidate_bond.id() == source_bond.id()
                                // Coordinate identity depends on the incident
                                // atoms, not the direction of an existing bond.
                                // Chemistry-specific result validation belongs
                                // to the operation body, not this runtime proof.
                                && ((candidate_bond.begin() == source_bond.begin()
                                    && candidate_bond.end() == source_bond.end())
                                    || (candidate_bond.begin() == source_bond.end()
                                        && candidate_bond.end() == source_bond.begin()))
                        },
                    );
                let topology_identity_is_stable = atom_identity_is_stable
                    && bond_identity_is_stable
                    && candidate.adjacency == source.adjacency
                    && candidate.substance_groups == source.substance_groups;
                let preserved_blocks_are_unchanged = self.current_coordinates_candidate()?
                    == self.before_coordinates()
                    && self.current_properties_candidate()? == self.before_properties()
                    && self
                        .current_cache_candidate()?
                        .valid_states()
                        .intersection(states)
                        == self
                            .source
                            .derived_cache_runtime()
                            .valid_states()
                            .intersection(states);
                if !topology_identity_is_stable || !preserved_blocks_are_unchanged {
                    return Err(Self::effect_error(
                        self.spec,
                        "preserve",
                        states,
                        "sanitize topology-identity and coordinate-preservation proof failed",
                    ));
                }
            }
        }
        Ok(())
    }

    #[cfg(feature = "cap-forcefields")]
    fn reuse_unchanged_mmff_blocks(&mut self) -> Result<(), OperationError> {
        // Installers already validate graph/coordinate structure. This borrowed
        // comparison only recovers original Arcs after detached MMFF work; it
        // does not construct expected chemical state or clone comparison rows.
        // Shared slots need no scan. Installed slots cost O(their stored size).
        let same_topology = matches!(self.topology, WorkingBlock::Installed(_))
            && self.current_topology_candidate()? == self.source.topology();
        let same_properties = matches!(self.properties, WorkingBlock::Installed(_))
            && self.current_properties_candidate()? == self.source.properties();
        let same_cache = matches!(self.derived_cache, WorkingBlock::Installed(_))
            && self.current_cache_candidate()? == self.source.derived_cache_runtime();
        let same_coordinates = if let WorkingBlock::Installed(coordinates) = &self.coordinates {
            let old = self.source.coordinate_block_runtime();
            // Exact metadata and float bits: restoring an Arc must not erase
            // signed-zero changes or treat identical NaN payloads as a change.
            coordinates.source_coordinate_dim == old.source_coordinate_dim
                && coordinates.source_conformer_order == old.source_conformer_order
                && coordinates.conformers_2d.len() == old.conformers_2d.len()
                && coordinates.conformers_3d.len() == old.conformers_3d.len()
                && coordinates
                    .conformers_2d
                    .iter()
                    .zip(&old.conformers_2d)
                    .all(|(a, b)| {
                        a.id() == b.id()
                            && a.props() == b.props()
                            && a.coordinates().len() == b.coordinates().len()
                            && a.coordinates()
                                .iter()
                                .flatten()
                                .zip(b.coordinates().iter().flatten())
                                .all(|(x, y)| x.to_bits() == y.to_bits())
                    })
                && coordinates
                    .conformers_3d
                    .iter()
                    .zip(&old.conformers_3d)
                    .all(|(a, b)| {
                        a.id() == b.id()
                            && a.is_3d() == b.is_3d()
                            && a.props() == b.props()
                            && a.coordinates().len() == b.coordinates().len()
                            && a.coordinates()
                                .iter()
                                .flatten()
                                .zip(b.coordinates().iter().flatten())
                                .all(|(x, y)| x.to_bits() == y.to_bits())
                    })
        } else {
            false
        };
        if same_topology {
            self.topology = WorkingBlock::Shared;
        }
        if same_coordinates {
            self.coordinates = WorkingBlock::Shared;
        }
        if same_properties {
            self.properties = WorkingBlock::Shared;
        }
        if same_cache {
            self.derived_cache = WorkingBlock::Shared;
        }
        Ok(())
    }

    #[cfg(feature = "op-contracts")]
    fn cip_properties_equal(&self) -> Result<bool, OperationError> {
        const ATOM_KEYS: [&str; 3] = ["_CIPCode", "_CIPNeighborOrder", "_CIPRank"];
        const BOND_KEYS: [&str; 2] = ["_CIPCode", "_CIPNeighborOrder"];
        let candidate_topology = self.current_topology_candidate()?;
        let candidate_properties = self.current_properties_candidate()?;
        if candidate_topology.atoms.len() != self.before_topology().atoms.len()
            || candidate_topology.bonds.len() != self.before_topology().bonds.len()
        {
            return Ok(false);
        }
        for (candidate, source) in candidate_topology
            .atoms
            .iter()
            .zip(&self.before_topology().atoms)
        {
            for key in ATOM_KEYS {
                if candidate.prop(key) != source.prop(key)
                    || candidate.is_prop_computed(key).map_err(|error| {
                        OperationError::AtomProperty(
                            cosmolkit_model::AtomPropertyError::ComputedListKind(error),
                        )
                    })? != source.is_prop_computed(key).map_err(|error| {
                        OperationError::AtomProperty(
                            cosmolkit_model::AtomPropertyError::ComputedListKind(error),
                        )
                    })?
                {
                    return Ok(false);
                }
            }
        }
        for (candidate, source) in candidate_topology
            .bonds
            .iter()
            .zip(&self.before_topology().bonds)
        {
            for key in BOND_KEYS {
                if candidate.prop(key) != source.prop(key)
                    || candidate.is_prop_computed(key).map_err(|error| {
                        OperationError::BondProperty(
                            cosmolkit_model::BondValueError::ComputedListKind(error),
                        )
                    })? != source.is_prop_computed(key).map_err(|error| {
                        OperationError::BondProperty(
                            cosmolkit_model::BondValueError::ComputedListKind(error),
                        )
                    })?
                {
                    return Ok(false);
                }
            }
        }
        Ok(candidate_properties.prop("_CIPComputed")
            == self.before_properties().prop("_CIPComputed")
            && candidate_properties
                .is_prop_computed("_CIPComputed")
                .map_err(|error| {
                    OperationError::InvalidProperty(
                        cosmolkit_model::MoleculePropertyError::ComputedListKind(error),
                    )
                })?
                == self
                    .source
                    .properties()
                    .is_prop_computed("_CIPComputed")
                    .map_err(|error| {
                        OperationError::InvalidProperty(
                            cosmolkit_model::MoleculePropertyError::ComputedListKind(error),
                        )
                    })?)
    }

    /// Check selection-dependent evidence, never reproduce CIP chemistry here.
    /// This whole method and its masks are absent without operation contracts.
    #[cfg(feature = "op-contracts")]
    pub(super) fn validate_cip_assignment_runtime(
        &mut self,
        atoms: &[cosmolkit_model::AtomId],
        bonds: &[cosmolkit_model::BondId],
        completion: cosmolkit_model::CipAssignmentCompletion,
    ) -> Result<(), OperationError> {
        Self::validate_effect_contract(self.spec)?;
        let error = |issue| OperationError::CipStateContract {
            operation: self.spec.method,
            policy: self.spec.cip_state,
            issue,
        };
        if self.spec.cip_state != CipStatePolicy::Assign {
            return Err(error("selection evidence requires the Assign policy"));
        }
        let before = self.before_topology();
        let after = self.current_topology_candidate()?;
        if before.atoms.len() != after.atoms.len() || before.bonds.len() != after.bonds.len() {
            return Err(error("CIP assignment changed atom or bond counts"));
        }
        let all = atoms.is_empty() && bonds.is_empty();
        let mut atom_mask = vec![all; before.atoms.len()];
        let mut bond_mask = vec![all; before.bonds.len()];
        for atom in atoms {
            *atom_mask
                .get_mut(atom.index())
                .ok_or_else(|| error("CIP atom selection is out of range"))? = true;
        }
        for bond in bonds {
            *bond_mask
                .get_mut(bond.index())
                .ok_or_else(|| error("CIP bond selection is out of range"))? = true;
        }
        for ((before, after), selected) in before.atoms.iter().zip(&after.atoms).zip(&atom_mask) {
            if !selected && before != after {
                return Err(error("CIP assignment changed an unselected atom"));
            }
        }
        for ((before, after), selected) in before.bonds.iter().zip(&after.bonds).zip(&bond_mask) {
            if !selected && before != after {
                return Err(error("CIP assignment changed an unselected bond"));
            }
        }
        let full = atom_mask.iter().all(|selected| *selected)
            && bond_mask.iter().all(|selected| *selected);
        let properties = self.current_properties_candidate()?;
        // The detached labeler clears the global marker for every selection,
        // then installs computed true only after completed full assignment.
        // Source anchors belong in that algorithm, not this runtime boundary.
        // Contract-only O(V+E) borrowed comparisons; no label recomputation.
        if full && completion == cosmolkit_model::CipAssignmentCompletion::Completed {
            Self::validate_full_cip_assignment(self.spec, properties)?;
        } else if properties.prop("_CIPComputed").is_some()
            || properties
                .is_prop_computed("_CIPComputed")
                .map_err(|cause| {
                    OperationError::InvalidProperty(
                        cosmolkit_model::MoleculePropertyError::ComputedListKind(cause),
                    )
                })?
        {
            return Err(error(
                "partial or interrupted assignment retained global _CIPComputed evidence",
            ));
        }
        self.effect_trace.cip_assignment_checked = true;
        Ok(())
    }

    #[cfg(feature = "op-contracts")]
    fn validate_full_cip_assignment(
        spec: &MoleculeOpSpec,
        properties: &MoleculeProperties,
    ) -> Result<(), OperationError> {
        if !properties
            .prop("_CIPComputed")
            .is_some_and(|value| value.as_bool() == Ok(true))
            || !properties
                .is_prop_computed("_CIPComputed")
                .map_err(|cause| {
                    OperationError::InvalidProperty(
                        cosmolkit_model::MoleculePropertyError::ComputedListKind(cause),
                    )
                })?
        {
            return Err(OperationError::CipStateContract {
                operation: spec.method,
                policy: spec.cip_state,
                issue: "assignment did not install computed _CIPComputed evidence",
            });
        }
        Ok(())
    }

    pub(super) fn apply_cip_policy_runtime(&mut self) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        Self::validate_effect_contract(self.spec)?;
        #[cfg(feature = "op-contracts")]
        if self.effect_trace.cip_applied {
            return Err(OperationError::CipStateContract {
                operation: self.spec.method,
                policy: self.spec.cip_state,
                issue: "CIP transition was already applied",
            });
        }
        match self.spec.cip_state {
            CipStatePolicy::Preserve =>
            {
                #[cfg(feature = "op-contracts")]
                if !self.cip_properties_equal()? {
                    return Err(OperationError::CipStateContract {
                        operation: self.spec.method,
                        policy: self.spec.cip_state,
                        issue: "candidate changed CIP-observable state",
                    });
                }
            }
            CipStatePolicy::ClearComputed => {
                #[cfg(feature = "op-contracts")]
                self.ensure_write_access(BlockSet::TOPOLOGY, "topology")?;
                #[cfg(feature = "op-contracts")]
                self.ensure_write_access(BlockSet::PROPERTIES, "properties")?;
                // Move existing installed blocks; shared inputs materialize
                // once through the canonical COW lifecycle. Always return both
                // owned blocks before propagating a checked property failure.
                let mut topology = self.checkout_topology_runtime()?;
                let mut properties = match self.checkout_properties_runtime() {
                    Ok(value) => value,
                    Err(error) => {
                        self.install_topology_runtime(topology)?;
                        return Err(error);
                    }
                };
                let result = (|| -> Result<(), OperationError> {
                    for atom in &mut topology.atoms {
                        atom.clear_computed_props()
                            .map_err(OperationError::AtomProperty)?;
                    }
                    for bond in &mut topology.bonds {
                        bond.clear_computed_props()
                            .map_err(OperationError::BondProperty)?;
                    }
                    properties
                        .clear_computed_props()
                        .map_err(OperationError::InvalidProperty)?;
                    Ok(())
                })();
                self.install_topology_runtime(topology)?;
                self.install_properties_runtime(properties)?;
                result?;
            }
            CipStatePolicy::Assign =>
            {
                #[cfg(feature = "op-contracts")]
                if !self.effect_trace.cip_assignment_checked {
                    let properties = self.current_properties_candidate()?;
                    Self::validate_full_cip_assignment(self.spec, properties)?;
                }
            }
            CipStatePolicy::ScaffoldSourceTransition => {
                // Core reproduces MolHash's force=true clean stereo assignment,
                // or MurckoDecompose's clearComputedProps. No generic CIP clear
                // may erase the former's freshly assigned labels. The exact
                // declaration allow-list above grants no new storage authority.
                #[cfg(feature = "op-contracts")]
                if self.spec.method != "murcko_decompose" {
                    let properties = self.current_properties_candidate()?;
                    if !properties
                        .is_prop_computed("_StereochemDone")
                        .map_err(|e| {
                            OperationError::InvalidProperty(
                                cosmolkit_model::MoleculePropertyError::ComputedListKind(e),
                            )
                        })?
                    {
                        return Err(OperationError::CipStateContract {
                            operation: self.spec.method,
                            policy: self.spec.cip_state,
                            issue: "MolHash scaffold did not complete source stereochemistry assignment",
                        });
                    }
                }
            }
            CipStatePolicy::IndexedGraphSourceTransition => {
                // Each indexed edit installs the source operation's row properties.
            }
            CipStatePolicy::FragmentSourceTransition => {
                // MolOps::getTheFrags copies/remaps atom and bond properties,
                // then sanitizeMol clears molecule computed properties. Core
                // owns those source transitions; a global CIP clear here would
                // erase copied labels. The exact declaration above, mapping,
                // effects and candidate validators still apply independently.
            }
            CipStatePolicy::StereoisomerSourceTransition => {
                // The exact source owner clears _CIPCode during preprocessing,
                // then ClearComputedProps(false) and legacy AssignStereochemistry
                // for enumerated candidates. The no-center yield skips that
                // finalization. Every candidate still uses shared runtime
                // mapping, effect, block-access and invariant validators.
                // This policy grants no commit authority to its owner/body.
            }
            CipStatePolicy::TautomerSourceTransition => {
                // The source-backed tautomer owner produces the complete
                // candidate topology and properties. The generic runtime does
                // not reproduce that chemistry; it only enforces the exact
                // declaration allow-list above and validates the resulting
                // detached candidate before construction.
            }
            CipStatePolicy::ReactionSourceTransition => {
                // Product construction copies/adjusts properties in the reaction
                // owner. Restricted apply uses the source batch-edit kernel:
                // actual removals clear computed properties; no-removal commit
                // does not clear them or assign CIP. These distinct source
                // branches cannot promise generic Preserve/ClearComputed/Assign.
                // The allow-list above restricts this policy to the three exact
                // reaction shapes. Mapping, effects, COW, candidate invariants
                // and atomic publication still use the same runtime validators.
                // No additional chemical algorithm or commit authority lives here.
            }
        }
        self.effect_trace.cip_applied = true;
        Ok(())
    }

    #[cfg(feature = "op-contracts")]
    fn has_staged_state(&self) -> bool {
        !self.direct_writes.is_empty()
            || !matches!(self.topology, WorkingBlock::Shared)
            || !matches!(self.coordinates, WorkingBlock::Shared)
            || !matches!(self.properties, WorkingBlock::Shared)
            || !matches!(self.derived_cache, WorkingBlock::Shared)
            || !self.effect_trace.handled().is_empty()
    }

    #[cfg(feature = "op-contracts")]
    fn validate_effect_completion(&self) -> Result<(), OperationError> {
        Self::validate_effect_contract(self.spec)?;
        if !self.has_staged_state() {
            return Ok(());
        }
        let effects = self.spec.derived_effects;
        let updated_or_cleared = self.effect_trace.updated.union(self.effect_trace.cleared);
        for (action, missing) in [
            (
                "recompute",
                effects.recompute.difference(updated_or_cleared),
            ),
            (
                "preserve",
                effects.preserve.difference(self.effect_trace.preserved),
            ),
            (
                "invalidate",
                effects.invalidate.difference(self.effect_trace.cleared),
            ),
            (
                "operation_defined",
                effects.operation_defined.difference(updated_or_cleared),
            ),
        ] {
            if !missing.is_empty() {
                return Err(Self::effect_error(
                    self.spec,
                    action,
                    missing,
                    "declared effect was not completed",
                ));
            }
        }
        if !self.effect_trace.cip_applied {
            return Err(OperationError::CipStateContract {
                operation: self.spec.method,
                policy: self.spec.cip_state,
                issue: "CIP policy was not applied",
            });
        }
        Ok(())
    }

    #[cfg(feature = "op-contracts")]
    fn validate_operation_contract(&self) -> Result<(), OperationError> {
        Self::validate_operation_spec(self.spec)
    }

    #[cfg(feature = "op-contracts")]
    pub(super) fn validate_operation_spec(
        spec: &'static MoleculeOpSpec,
    ) -> Result<(), OperationError> {
        let read_write_overlap = spec.access.read().intersection(spec.access.write());
        if !read_write_overlap.is_empty() {
            return Err(OperationError::OperationContract {
                operation: spec.method,
                field: "access",
                issue: "read and write sets overlap",
                expected: 0,
                actual: read_write_overlap.bits(),
            });
        }
        if spec.may_mutate != spec.access.write() {
            return Err(OperationError::OperationContract {
                operation: spec.method,
                field: "may_mutate",
                issue: "must equal access.write",
                expected: spec.access.write().bits(),
                actual: spec.may_mutate.bits(),
            });
        }
        let unauthorized_remap = spec.auto_remap.difference(spec.access.write());
        if !unauthorized_remap.is_empty() {
            return Err(OperationError::OperationContract {
                operation: spec.method,
                field: "auto_remap",
                issue: "contains a block without write authority",
                expected: spec.access.write().bits(),
                actual: spec.auto_remap.bits(),
            });
        }
        Ok(())
    }

    fn ensure_complete_blocks(&self) -> Result<(), OperationError> {
        for (block, checked_out) in [
            (
                "topology",
                matches!(self.topology, WorkingBlock::CheckedOut),
            ),
            (
                "coordinates",
                matches!(self.coordinates, WorkingBlock::CheckedOut),
            ),
            (
                "properties",
                matches!(self.properties, WorkingBlock::CheckedOut),
            ),
            (
                "derived_cache",
                matches!(self.derived_cache, WorkingBlock::CheckedOut),
            ),
        ] {
            if checked_out {
                return Err(OperationError::IncompleteCommit {
                    operation: self.spec.method,
                    block,
                });
            }
        }
        Ok(())
    }

    #[cfg(feature = "op-contracts")]
    fn validate_mapping_completion(&self) -> Result<(), OperationError> {
        let candidate_topology = self.current_topology_candidate()?;
        Self::validate_mapping_obligation(
            self.spec,
            self.original_atom_ids(),
            self.original_bond_ids(),
            candidate_topology,
            self.topology_mapping.as_ref(),
            self.reconstruction_validated,
        )?;

        let missing = self.spec.auto_remap.difference(self.remapped_blocks);
        if !missing.is_empty() {
            return Err(OperationError::OperationContract {
                operation: self.spec.method,
                field: "auto_remap",
                issue: "declared remap was not completed",
                expected: self.spec.auto_remap.bits(),
                actual: self.remapped_blocks.bits(),
            });
        }
        let unexpected = self.remapped_blocks.difference(self.spec.auto_remap);
        if !unexpected.is_empty() {
            return Err(OperationError::OperationContract {
                operation: self.spec.method,
                field: "auto_remap",
                issue: "an undeclared remap was recorded",
                expected: self.spec.auto_remap.bits(),
                actual: self.remapped_blocks.bits(),
            });
        }
        Ok(())
    }

    #[cfg(feature = "runtime-invariants")]
    pub(super) fn validate_detached_candidate_invariants(
        topology: &TopologyBlock,
        coordinates: &CoordinateBlock,
        properties: &MoleculeProperties,
    ) -> Result<(), OperationError> {
        topology
            .validate()
            .map_err(OperationError::InvalidTopology)?;
        coordinates
            .validate_for_atom_count(topology.atoms.len())
            .map_err(OperationError::InvalidCoordinates)?;
        Self::validate_property_lists(properties, topology.atoms.len(), topology.bonds.len())
    }

    #[cfg(feature = "runtime-invariants")]
    fn validate_candidate_invariants(&self) -> Result<(), OperationError> {
        Self::validate_detached_candidate_invariants(
            self.current_topology_candidate()?,
            self.current_coordinates_candidate()?,
            self.current_properties_candidate()?,
        )?;
        self.current_cache_candidate()?
            .validate_for_topology(self.current_topology_candidate()?)
    }

    #[cfg(any(feature = "runtime-invariants", feature = "op-contracts"))]
    fn validate_candidate(&self) -> Result<(), OperationError> {
        #[cfg(feature = "op-contracts")]
        {
            self.validate_operation_contract()?;
            self.validate_mapping_completion()?;
            self.validate_effect_completion()?;
        }
        #[cfg(feature = "runtime-invariants")]
        {
            self.validate_candidate_invariants()?;
        }
        Ok(())
    }

    fn materialize<T>(
        slot: WorkingBlock<T>,
        source: Arc<T>,
        operation: &'static str,
        block: &'static str,
    ) -> Result<Arc<T>, OperationError> {
        match slot {
            WorkingBlock::Shared => Ok(source),
            WorkingBlock::Installed(value) => Ok(Arc::new(value)),
            WorkingBlock::CheckedOut => Err(OperationError::IncompleteCommit { operation, block }),
        }
    }

    pub(super) fn finish(self) -> Result<Molecule, OperationError> {
        let mut owned = self;
        owned.finish_value()
    }

    fn finish_value(&mut self) -> Result<Molecule, OperationError> {
        let owned = self;
        let (topology, coordinates, properties, derived_cache) = owned.finish_parts()?;
        #[allow(unused_mut)]
        let mut result =
            Molecule::from_runtime_parts(topology, coordinates, properties, derived_cache)?;
        #[cfg(feature = "cap-descriptors")]
        let memo = matches!(
            owned.spec.cip_state,
            CipStatePolicy::Preserve | CipStatePolicy::Assign
        )
        .then(|| owned.source.take_descriptor_queries_runtime());
        #[cfg(feature = "cap-descriptors")]
        if let Some(mut memo) = memo {
            // Native computed properties can survive Kekulization. Non-property
            // query memo follows the declared chemical-state effects as a group.
            let effects = owned.spec.derived_effects;
            let changed = effects
                .invalidate
                .union(effects.recompute)
                .union(effects.operation_defined);
            if changed.intersects(DerivedState::AROMATICITY.union(DerivedState::VALENCE)) {
                memo.get_mut()
                    .unwrap_or_else(std::sync::PoisonError::into_inner)
                    .clear_query_results();
            }
            result.install_descriptor_queries_runtime(memo);
        }
        Ok(result)
    }

    fn finish_parts(
        &mut self,
    ) -> Result<
        (
            Arc<TopologyBlock>,
            Arc<CoordinateBlock>,
            Arc<MoleculeProperties>,
            Arc<DerivedCacheBlock>,
        ),
        OperationError,
    > {
        self.ensure_complete_blocks()?;
        #[cfg(any(feature = "runtime-invariants", feature = "op-contracts"))]
        self.validate_candidate()?;
        let operation = self.spec.method;
        let topology = Self::materialize(
            std::mem::replace(&mut self.topology, WorkingBlock::Shared),
            self.source.topology_arc_runtime(),
            operation,
            "topology",
        )?;
        let coordinates = Self::materialize(
            std::mem::replace(&mut self.coordinates, WorkingBlock::Shared),
            self.source.coordinates_arc_runtime(),
            operation,
            "coordinates",
        )?;
        let properties = Self::materialize(
            std::mem::replace(&mut self.properties, WorkingBlock::Shared),
            self.source.properties_arc_runtime(),
            operation,
            "properties",
        )?;
        let derived_cache = Self::materialize(
            std::mem::replace(&mut self.derived_cache, WorkingBlock::Shared),
            self.source.derived_cache_arc_runtime(),
            operation,
            "derived_cache",
        )?;
        Ok((topology, coordinates, properties, derived_cache))
    }

    pub(super) fn abort_in_place(&mut self) {
        if self.in_place_target.is_none() {
            return;
        }

        // Staged replacements roll back by dropping their detached values.
        // Scoped in-place writes follow the documented basic guarantee: keep
        // complete storage and invalidate derived state affected by the edit.
        if !self.direct_writes.is_empty() {
            self.source.clear_operation_cache_runtime(
                &RuntimeWritePermit(()),
                self.spec
                    .derived_effects
                    .invalidate
                    .union(self.spec.derived_effects.recompute)
                    .union(self.spec.derived_effects.operation_defined),
            );
            #[cfg(feature = "cap-descriptors")]
            drop(self.source.take_descriptor_queries_runtime());
            self.direct_writes = BlockSet::NONE;
        }
        self.topology = WorkingBlock::Shared;
        self.coordinates = WorkingBlock::Shared;
        self.properties = WorkingBlock::Shared;
        self.derived_cache = WorkingBlock::Shared;
        self.topology_mapping = None;
        self.remapped_blocks = BlockSet::NONE;
        self.effect_trace = EffectTrace::default();
    }

    /// A native charge-edit error can carry an observable, structurally complete
    /// receiver. Validate and publish it exactly like a successful result before
    /// reporting the chemistry error. All other failures follow normal abort.
    pub(super) fn finish_in_place_error(self, error: OperationError) -> OperationError {
        #[cfg(feature = "cap-standardization")]
        if matches!(&error, OperationError::ChargeStandardization(e) if e.has_partial_state())
            && (std::ptr::eq(self.spec, &super::registry::WITH_REIONIZED_SITES_SPEC)
                || std::ptr::eq(self.spec, &super::registry::WITH_UNCHARGED_SITES_SPEC))
        {
            return self.finish_in_place().err().unwrap_or(error);
        }
        error
    }

    pub(super) fn finish_in_place(mut self) -> Result<(), OperationError> {
        let replacement = self.finish_value()?;
        let target = self
            .in_place_target
            .take()
            .ok_or(OperationError::IncompleteCommit {
                operation: self.spec.method,
                block: "in_place_target",
            })?;
        *target = replacement;
        Ok(())
    }
}

impl<Access> Drop for OpParts<'_, Access> {
    fn drop(&mut self) {
        if self.in_place_target.is_some() {
            self.abort_in_place();
            if let Some(target) = self.in_place_target.take() {
                *target = std::mem::replace(&mut self.source, Molecule::new());
            }
        }
    }
}

pub(super) fn validate_multiple_candidate(
    source: &Molecule,
    spec: &'static MoleculeOpSpec,
    topology: TopologyBlock,
    coordinates: Option<CoordinateBlock>,
    properties: MoleculeProperties,
    prepared_cache: Option<super::multiple::PreparedCacheValues>,
    reconstruction_validated: bool,
    mapping_evidence: Option<TopologyMapping>,
) -> Result<
    (
        Arc<TopologyBlock>,
        Arc<CoordinateBlock>,
        Arc<MoleculeProperties>,
        Arc<DerivedCacheBlock>,
    ),
    OperationError,
> {
    #[cfg(feature = "op-contracts")]
    OpParts::<()>::validate_operation_spec(spec)?;
    let coordinate_view = coordinates
        .as_ref()
        .unwrap_or_else(|| source.coordinate_block_runtime());

    let row_counts_unchanged = source.topology().atoms.len() == topology.atoms.len()
        && source.topology().bonds.len() == topology.bonds.len();
    #[cfg(feature = "op-contracts")]
    let row_identity_unchanged = row_counts_unchanged
        && source
            .topology()
            .atoms
            .iter()
            .zip(&topology.atoms)
            .all(|(before, after)| before.id() == after.id())
        && source
            .topology()
            .bonds
            .iter()
            .zip(&topology.bonds)
            .all(|(before, after)| before.id() == after.id());
    #[cfg(not(feature = "op-contracts"))]
    let row_identity_unchanged = row_counts_unchanged;
    let mapping = if let Some(mapping) = mapping_evidence {
        #[cfg(feature = "op-contracts")]
        if spec.requires_mapping != MappingRequirement::Required {
            return Err(OperationError::MappingContract {
                operation: spec.method,
                issue: "mapped candidate requires a required-mapping declaration",
                requirement: spec.requires_mapping,
            });
        }
        #[cfg(feature = "op-contracts")]
        mapping
            .validate_for_counts(
                source.num_atoms(),
                topology.atoms.len(),
                source.num_bonds(),
                topology.bonds.len(),
            )
            .map_err(|source| OperationError::InvalidTopologyMapping {
                operation: spec.method,
                source,
            })?;
        Some(mapping)
    } else {
        match spec.requires_mapping {
            MappingRequirement::Reconstruction => {
                #[cfg(feature = "op-contracts")]
                if !reconstruction_validated {
                    return Err(OperationError::MappingContract {
                        operation: spec.method,
                        issue: "candidate has no checked reconstruction origins",
                        requirement: spec.requires_mapping,
                    });
                }
                None
            }
            MappingRequirement::None => None,
            MappingRequirement::Identity | MappingRequirement::Required
                if row_identity_unchanged =>
            {
                Some(TopologyMapping::identity(
                    topology.atoms.len(),
                    topology.bonds.len(),
                ))
            }
            MappingRequirement::Identity | MappingRequirement::Required => {
                return Err(OperationError::MappingContract {
                    operation: spec.method,
                    issue: "multiple-output tuple has no non-identity mapping evidence",
                    requirement: spec.requires_mapping,
                });
            }
        }
    };

    // A declared identity/required mapping conflict is classified before
    // inspecting the candidate's local row ids because the tuple carries no
    // non-identity mapping evidence. All other malformed detached tuples keep
    // the shared runtime's exact invariant error ahead of write projection.
    #[cfg(feature = "runtime-invariants")]
    {
        OpParts::<()>::validate_detached_candidate_invariants(
            &topology,
            coordinate_view,
            &properties,
        )?;
    }

    #[cfg(feature = "op-contracts")]
    for (changed, block, name) in [
        (
            topology != *source.topology(),
            BlockSet::TOPOLOGY,
            "topology",
        ),
        (
            coordinate_view != source.coordinate_block_runtime(),
            BlockSet::COORDINATES,
            "coordinates",
        ),
        (
            properties != *source.properties(),
            BlockSet::PROPERTIES,
            "properties",
        ),
    ] {
        if changed && !spec.access.can_write(block) {
            return Err(OperationError::AccessDenied {
                operation: spec.method,
                block: name,
            });
        }
    }

    let mut candidate = OpParts::<()> {
        spec,
        source: source.operation_snapshot_runtime(false, spec.method)?,
        topology: if topology == *source.topology() {
            WorkingBlock::Shared
        } else {
            WorkingBlock::Installed(topology)
        },
        coordinates: coordinates
            .filter(|value| value != source.coordinate_block_runtime())
            .map(WorkingBlock::Installed)
            .unwrap_or(WorkingBlock::Shared),
        properties: if properties == *source.properties() {
            WorkingBlock::Shared
        } else {
            WorkingBlock::Installed(properties)
        },
        derived_cache: WorkingBlock::Shared,
        topology_mapping: mapping,
        reconstruction_validated,
        remapped_blocks: spec.auto_remap,
        effect_trace: EffectTrace::default(),
        in_place_target: None,
        access: PhantomData,
        pending_identity: None,
        direct_writes: BlockSet::NONE,
        #[cfg(feature = "op-contracts")]
        original_rows: None,
        #[cfg(feature = "op-contracts")]
        original_cache_valid: None,
        #[cfg(feature = "op-contracts")]
        original_topology: None,
        #[cfg(feature = "op-contracts")]
        original_coordinates: None,
        #[cfg(feature = "op-contracts")]
        original_properties: None,
    };

    #[cfg(feature = "op-contracts")]
    OpParts::<()>::validate_effect_contract(spec)?;
    let mut prepared_states = DerivedState::NONE;
    #[cfg(any(
        feature = "cap-transforms",
        feature = "cap-tautomer",
        feature = "cap-stereoisomers",
        feature = "cap-reaction"
    ))]
    if let Some(values) = &prepared_cache {
        prepared_states = DerivedState::VALENCE;
        if values.rings.is_some() {
            prepared_states = prepared_states.union(DerivedState::RINGS);
        }
    }
    let clear = spec
        .derived_effects
        .recompute
        .union(spec.derived_effects.invalidate)
        .union(spec.derived_effects.operation_defined)
        .difference(prepared_states);
    if !clear.is_empty() {
        candidate.clear_cache_runtime(clear)?;
    }
    #[cfg(any(
        feature = "cap-transforms",
        feature = "cap-tautomer",
        feature = "cap-stereoisomers",
        feature = "cap-reaction"
    ))]
    if let Some(values) = prepared_cache {
        let mut cache = candidate.checkout_derived_cache_runtime()?;
        cache.install_valence_assignment(values.valence);
        if let Some(rings) = values.rings {
            cache.install_ring_info(rings);
        }
        candidate.install_derived_cache_runtime(cache)?;
        candidate.mark_cache_updated_runtime(prepared_states)?;
    }
    candidate.apply_cip_policy_runtime()?;
    if !spec.derived_effects.preserve.is_empty() {
        candidate.prove_preserved_runtime(
            spec.derived_effects.preserve,
            if spec.cip_state == CipStatePolicy::StereoisomerSourceTransition {
                PreservationProof::StereoisomerRingFamilies
            } else if !prepared_states.is_empty() {
                PreservationProof::StableAtomCoordinates
            } else {
                PreservationProof::UnchangedInput
            },
        )?;
    }
    candidate.finish_parts()
}

#[cfg(test)]
#[path = "../../tests/support/run_access_internal.rs"]
mod tests;

#[cfg(all(test, feature = "op-contracts", feature = "runtime-invariants"))]
#[path = "../../tests/support/run_mapping_internal.rs"]
mod mapping_tests;

#[cfg(test)]
#[path = "../../tests/support/run_effects_internal.rs"]
mod effects_tests;

#[cfg(all(test, feature = "cap-fingerprints"))]
#[path = "../../tests/support/run_atom_code_cow_internal.rs"]
mod atom_code_cow_tests;

#[cfg(all(test, feature = "op-contracts-strict"))]
#[path = "../../tests/support/run_commit_internal.rs"]
mod commit_tests;

#[cfg(all(test, feature = "op-contracts-strict"))]
#[path = "../../tests/support/run_failure_internal.rs"]
mod failure_tests;

#[cfg(all(test, feature = "cap-forcefields", feature = "op-contracts-strict"))]
#[path = "../../tests/support/mmff_proof_internal.rs"]
mod mmff_proof_tests;

/// Public native serialization remains inside the existing private runtime
/// semantic boundary. IO receives only detached borrowed canonical blocks;
/// construction restores validated detached values once, without operations
/// acquiring constructor or unrestricted block authority.
#[cfg(feature = "cap-serialization")]
impl Molecule {
    /// Transfer this molecular value to an independently compiled CK module.
    /// Preserves topology, stereo/SGroups, properties and all coordinate sets;
    /// omits runtime caches. This is not the persistent `to_binary` archive.
    #[doc(hidden)]
    pub fn to_transfer_binary(&self) -> Result<Vec<u8>, crate::MoleculeTransferError> {
        cosmolkit_io::encode_molecule_transfer(&cosmolkit_io::BinaryInput {
            topology: &self.detached_topology_arc(),
            coordinates: self.coordinate_block_runtime(),
            properties: self.properties(),
            derived: Default::default(),
        })
    }

    /// Restore an owned molecular value from exactly this CK version.
    /// Never shares sender pointers or recalculates chemistry; derived caches
    /// start empty. Older/newer CK versions and persistent archives are rejected.
    #[doc(hidden)]
    pub fn from_transfer_binary(data: &[u8]) -> Result<Self, crate::MoleculeTransferError> {
        let record = cosmolkit_io::decode_molecule_transfer(data)?;
        Self::from_runtime_parts(
            Arc::new(record.topology),
            Arc::new(record.coordinates),
            Arc::new(record.properties),
            Arc::new(DerivedCacheBlock::default()),
        )
        .map_err(|error| crate::PickleError::InvalidMolecule(error.to_string()).into())
    }
}

#[cfg(all(feature = "cap-serialization", not(target_arch = "wasm32")))]
impl Molecule {
    /// Serializes the complete molecule as a CK-native archive 2.0.
    pub fn to_binary(&self) -> Result<Vec<u8>, crate::PickleError> {
        let topology = self.topology_arc_runtime();
        let cache = self.derived_cache_runtime();
        let states = cache.valid_states();
        cosmolkit_io::encode_molecule_binary(&cosmolkit_io::BinaryInput {
            topology: &topology,
            coordinates: self.coordinate_block_runtime(),
            properties: self.properties(),
            derived: cosmolkit_io::BinaryDerivedView {
                rings: cache.ring_info(),
                ring_families: cache.ring_family_info(),
                valence: cache.valence_assignment(),
                aromaticity_valid: states.contains(DerivedState::AROMATICITY),
                stereo_valid: states.contains(DerivedState::STEREO),
                valid_bits: states.bits(),
            },
        })
    }

    /// Restores archive 2.0, legacy archives 1.0..1.2, or raw versions 1..3.
    /// No sanitation, perception, or reconstruction of historically absent
    /// typed/PDB/coordinate state runs at this constructor boundary.
    pub fn from_binary(data: &[u8]) -> Result<Self, crate::PickleError> {
        let record = cosmolkit_io::decode_molecule_binary(data)?;
        let d = record.derived;
        let bits = d.valid_bits.unwrap_or(
            (if d.rings.is_some() {
                DerivedState::RINGS.bits()
            } else {
                0
            }) | (if d.ring_families.is_some() {
                DerivedState::RING_FAMILIES.bits()
            } else {
                0
            }) | (if d.valence.is_some() {
                DerivedState::VALENCE.bits()
            } else {
                0
            }) | (if d.aromaticity_valid {
                DerivedState::AROMATICITY.bits()
            } else {
                0
            }) | (if d.stereo_valid {
                DerivedState::STEREO.bits()
            } else {
                0
            }),
        );
        let mut cache = DerivedCacheBlock::default();
        if let Some(value) = d.valence {
            cache.install_valence_assignment(value);
        }
        if let Some(value) = d.rings {
            cache.install_ring_info(value);
        }
        if let Some(value) = d.ring_families {
            cache.install_ring_family_info(value);
        }
        for state in [
            DerivedState::RINGS,
            DerivedState::RING_FAMILIES,
            DerivedState::VALENCE,
            DerivedState::AROMATICITY,
            DerivedState::STEREO,
            DerivedState::COORDINATES,
            DerivedState::DRAWING,
            DerivedState::FINGERPRINT,
        ] {
            if bits & state.bits() != 0 {
                cache.mark_valid(state);
            }
        }
        #[cfg(feature = "runtime-invariants")]
        cache
            .validate_for_topology(&record.topology)
            .map_err(|error| crate::PickleError::InvalidMolecule(error.to_string()))?;
        Self::from_runtime_parts(
            Arc::new(record.topology),
            Arc::new(record.coordinates),
            Arc::new(record.properties),
            Arc::new(cache),
        )
        .map_err(|error| crate::PickleError::InvalidMolecule(error.to_string()))
    }
}

#[cfg(all(
    test,
    feature = "cap-serialization",
    feature = "cap-hashing",
    feature = "cap-smiles",
    feature = "cap-fingerprints",
    feature = "cap-depict"
))]
mod original_binary_live_tests {
    use crate::Molecule;
    #[test]
    fn candidate_explicit_ring_families_public_archive_roundtrip() {
        let mol = Molecule::from_smiles("c1ccccc1")
            .expect("parse benzene")
            .with_assigned_ring_families()
            .expect("compute explicit ring families");
        let data = mol.to_binary().expect("encode molecule with families");
        let restored = Molecule::from_binary(&data).expect("public archive roundtrip");
        assert_eq!(
            mol.derived_cache_runtime(),
            restored.derived_cache_runtime()
        );
        assert_eq!(restored.to_binary().unwrap(), data);
    }

    #[test]
    fn test_chembl_binary_roundtrip_preserves_derived_behavior_exactly() {
        // Retained from the ChEMBL 37 binary-roundtrip phase: the old archive
        // discarded valence state, so the restored graph could neither produce
        // its pre-archive molecular hash nor reproduce its Morgan fingerprint.
        let mol = Molecule::from_smiles(
            "CNC(=O)[C@H](CCCNC(=O)OC(C)(C)C)NC(=O)[C@H](CCCc1ccccc1)[C@@](C)(O)C(=O)NO",
        )
        .expect("parse retained ChEMBL binary-roundtrip molecule")
        .with_2d_coordinates()
        .expect("generate the audited pre-archive 2D state");
        let hash_before = mol.molecular_hash().expect("hash before archive");
        let morgan_before = mol
            .fingerprint_morgan_with_params(&crate::MorganFingerprintParams::default(), None)
            .expect("Morgan fingerprint before archive");

        let data = mol.to_binary().expect("encode molecule archive");
        let restored = Molecule::from_binary(&data).expect("decode molecule archive");

        assert_eq!(
            mol.derived_cache_runtime(),
            restored.derived_cache_runtime()
        );
        assert_eq!(mol.coordinates_2d(), restored.coordinates_2d());
        assert_eq!(
            mol.coordinate_block_runtime().conformers_2d.len(),
            restored.coordinate_block_runtime().conformers_2d.len()
        );
        assert_eq!(mol.conformers_3d().len(), restored.conformers_3d().len());
        assert_eq!(
            hash_before,
            restored.molecular_hash().expect("hash after archive")
        );
        assert_eq!(
            morgan_before,
            restored
                .fingerprint_morgan_with_params(&crate::MorganFingerprintParams::default(), None)
                .expect("Morgan fingerprint after archive")
        );
        assert_eq!(
            data,
            restored.to_binary().expect("re-encode restored molecule")
        );
    }
}

// Property-list alignment is a cross-block runtime audit, not a hydrogen
// algorithm precondition. Retain exact short/long cases at its owning boundary.
#[cfg(all(test, feature = "runtime-invariants"))]
mod property_list_audit_tests {
    use super::*;
    use cosmolkit_model::{Atom, AtomId, AtomSpec, Bond, BondId, BondOrder, BondSpec, Element};

    #[test]
    fn short_and_long_atom_and_bond_lists_report_exact_payloads() {
        let topology = TopologyBlock::try_from_parts(
            vec![
                Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::C)),
                Atom::from_spec(AtomId::new(1), AtomSpec::new(Element::C)),
            ],
            vec![Bond::from_spec(
                BondId::new(0),
                BondSpec::new(AtomId::new(0), AtomId::new(1), BondOrder::Single),
            )],
            vec![],
            vec![],
        )
        .unwrap();
        for (target, name, rows, expected) in [
            (SdfPropertyListTarget::Atom, "atom", 1, 2),
            (SdfPropertyListTarget::Atom, "atom", 3, 2),
            (SdfPropertyListTarget::Bond, "bond", 0, 1),
            (SdfPropertyListTarget::Bond, "bond", 2, 1),
        ] {
            let properties = MoleculeProperties::default().with_sdf_property_list(
                cosmolkit_model::SdfPropertyList::new(target, "bad", vec![None; rows]),
            );
            let before = properties.clone();
            assert_eq!(
                OpParts::<()>::validate_detached_candidate_invariants(
                    &topology,
                    &CoordinateBlock::default(),
                    &properties
                ),
                Err(OperationError::InvalidPropertyList {
                    target: name,
                    name: "bad".into(),
                    values: rows,
                    expected,
                })
            );
            assert_eq!(properties, before);
        }
    }
}

#[cfg(test)]
mod scoped_cow_tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[derive(Default)]
    struct Counted(Vec<u8>);
    static CLONES: AtomicUsize = AtomicUsize::new(0);
    impl Clone for Counted {
        fn clone(&self) -> Self {
            CLONES.fetch_add(1, Ordering::Relaxed);
            Self(self.0.clone())
        }
    }

    #[test]
    fn scoped_storage_detaches_only_shared_writes_and_restores_on_unwind() {
        CLONES.store(0, Ordering::Relaxed);
        let mut block = Arc::new(Counted(vec![1, 2]));
        let allocation = Arc::as_ptr(&block);
        let rows = block.0.as_ptr();
        with_cow(&mut block, |value| value.to_mut().0[0] = 3);
        assert_eq!(allocation, Arc::as_ptr(&block));
        assert_eq!(rows, block.0.as_ptr());
        assert_eq!(CLONES.load(Ordering::Relaxed), 0);
        let peer = block.clone();
        with_cow(&mut block, |value| assert_eq!(value.0[0], 3));
        assert!(Arc::ptr_eq(&peer, &block));
        with_cow(&mut block, |value| value.to_mut().0[0] = 4);
        assert_eq!(CLONES.load(Ordering::Relaxed), 1);
        assert_eq!(peer.0, [3, 2]);
        let rows = block.0.as_ptr();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            with_cow(&mut block, |value| {
                value.to_mut().0[1] = 5;
                panic!("scoped failure");
            });
        }));
        assert!(result.is_err());
        assert_eq!(block.0, [4, 5]);
        assert_eq!(rows, block.0.as_ptr());
        assert_eq!(CLONES.load(Ordering::Relaxed), 1);
        static ALTERNATE: std::sync::LazyLock<Counted> =
            std::sync::LazyLock::new(|| Counted(vec![9]));
        let peer = block.clone();
        with_cow(&mut block, |value| *value = Cow::Borrowed(&ALTERNATE));
        assert_eq!(block.0, [9]);
        assert_eq!(peer.0, [4, 5]);
        assert_eq!(CLONES.load(Ordering::Relaxed), 2);
    }

    #[cfg(feature = "cap-transforms")]
    #[test]
    fn in_place_scope_owns_storage_and_prepare_errors_leave_input_untouched() {
        use cosmolkit_model::{Atom, AtomId, AtomSpec, Element};
        let mut molecule = Molecule::from_parts(
            TopologyBlock::try_from_parts(
                vec![Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::C))],
                vec![],
                vec![],
                vec![],
            )
            .unwrap(),
            CoordinateBlock::default(),
            MoleculeProperties::default(),
        )
        .unwrap();
        let rows = molecule.topology().atoms.as_ptr();
        let coordinates = molecule.coordinates_arc_runtime();
        let properties = molecule.properties_arc_runtime();
        let spec = crate::operation_spec("with_atom_replaced").unwrap();
        {
            let mut parts = OpParts::<()>::new_in_place(&mut molecule, spec).unwrap();
            let result = parts.edit_topology_runtime(
                |_| {
                    Err::<(), _>(OperationError::IncompleteCommit {
                        operation: spec.method,
                        block: "test prepare",
                    })
                },
                |_, ()| Ok(()),
            );
            assert!(result.is_err());
        }
        assert_eq!(rows, molecule.topology().atoms.as_ptr());
        {
            let mut parts = OpParts::<()>::new_in_place(&mut molecule, spec).unwrap();
            parts
                .edit_topology_runtime(
                    |_| Ok(()),
                    |t, ()| {
                        t.to_mut().atoms[0] =
                            Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::N));
                        Ok(())
                    },
                )
                .unwrap();
            // Dropping before finalization follows the basic in-place guarantee.
        }
        assert_eq!(rows, molecule.topology().atoms.as_ptr());
        assert_eq!(molecule.topology().atoms[0].atomic_number(), 7);
        assert!(Arc::ptr_eq(
            &coordinates,
            &molecule.coordinates_arc_runtime()
        ));
        assert!(Arc::ptr_eq(&properties, &molecule.properties_arc_runtime()));
        let atom_view = molecule.atom(AtomId::new(0)).unwrap();
        {
            let mut parts = OpParts::<()>::new_in_place(&mut molecule, spec).unwrap();
            parts
                .edit_topology_runtime(
                    |_| Ok(()),
                    |t, ()| {
                        t.to_mut().atoms[0] =
                            Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::O));
                        Ok(())
                    },
                )
                .unwrap();
        }
        assert_eq!(atom_view.atomic_number(), 7);
        assert_eq!(molecule.topology().atoms[0].atomic_number(), 8);
        assert_ne!(rows, molecule.topology().atoms.as_ptr());
    }
    #[cfg(feature = "cap-transforms")]
    #[test]
    fn public_scoped_edits_reuse_unique_buffers_and_share_unwritten_blocks() {
        use cosmolkit_model::{Atom, AtomId, AtomSpec, Conformer3D, Element};
        let mut atoms = Vec::with_capacity(8);
        atoms.push(Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::C)));
        let mut xyz = Vec::with_capacity(8);
        xyz.push([-0.0, 1.0, 2.0]);
        let mut molecule = Molecule::from_parts(
            TopologyBlock::try_from_parts(atoms, vec![], vec![], vec![]).unwrap(),
            CoordinateBlock {
                conformers_3d: vec![Conformer3D::new(4, xyz, true)],
                ..Default::default()
            },
            MoleculeProperties::default()
                .with_prop("tag", "retained")
                .unwrap(),
        )
        .unwrap();
        let invalid = AtomSpec::new(Element::N).with_template_attachment_order(
            cosmolkit_model::TemplateAttachmentOrder::new(vec![
                cosmolkit_model::TemplateAttachment::new(AtomId::new(99), "bad"),
            ])
            .unwrap(),
        );
        let before = molecule.topology().atoms.as_ptr();
        assert!(matches!(
            molecule.replace_atom_(AtomId::new(0), &invalid, false),
            Err(OperationError::IndexedGraph(
                crate::IndexedGraphError::Topology(
                    cosmolkit_model::TopologyValidationError::TemplateAttachmentOrder { .. }
                )
            ))
        ));
        assert_eq!(before, molecule.topology().atoms.as_ptr());
        assert_eq!(molecule.topology().atoms[0].atomic_number(), 6);
        let rows = molecule.topology().atoms.as_ptr();
        let xyz = molecule.coordinate_block_runtime().conformers_3d[0]
            .coordinates()
            .as_ptr();
        let properties = molecule.properties_arc_runtime();
        let coordinates = molecule.coordinates_arc_runtime();
        assert!(
            molecule
                .replace_atom_(AtomId::new(99), &AtomSpec::new(Element::N), false)
                .is_err()
        );
        assert_eq!(rows, molecule.topology().atoms.as_ptr());
        molecule
            .replace_atom_(AtomId::new(0), &AtomSpec::new(Element::N), false)
            .unwrap();
        assert_eq!(rows, molecule.topology().atoms.as_ptr());
        assert!(Arc::ptr_eq(
            &coordinates,
            &molecule.coordinates_arc_runtime()
        ));
        assert!(Arc::ptr_eq(&properties, &molecule.properties_arc_runtime()));
        let value = molecule
            .with_atom_replaced(AtomId::new(0), &AtomSpec::new(Element::O), false)
            .unwrap();
        assert!(Arc::ptr_eq(&coordinates, &value.coordinates_arc_runtime()));
        assert!(Arc::ptr_eq(&properties, &value.properties_arc_runtime()));
        assert_eq!(molecule.topology().atoms[0].atomic_number(), 7);
        drop(value);
        // Drop our observation handle before testing uniquely owned coordinate writes.
        drop(coordinates);
        let right = Molecule::from_parts(
            TopologyBlock::try_from_parts(
                vec![Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::O))],
                vec![],
                vec![],
                vec![],
            )
            .unwrap(),
            CoordinateBlock {
                conformers_3d: vec![Conformer3D::new(4, vec![[3.0, 4.0, 5.0]], true)],
                ..Default::default()
            },
            MoleculeProperties::default(),
        )
        .unwrap();
        molecule.insert_molecule_(&right).unwrap();
        assert_eq!(rows, molecule.topology().atoms.as_ptr());
        assert_eq!(
            xyz,
            molecule.coordinate_block_runtime().conformers_3d[0]
                .coordinates()
                .as_ptr()
        );
        assert!(Arc::ptr_eq(&properties, &molecule.properties_arc_runtime()));
        assert_eq!(molecule.num_atoms(), 2);
        let coord = molecule.coordinate_block_runtime().conformers_3d[0].coordinates();
        assert_eq!(coord[0][0].to_bits(), (-0.0f64).to_bits());
        assert_eq!(coord[1], [3.0, 4.0, 5.0]);
        molecule
            .set_atom_property_(AtomId::new(0), "label", &crate::PropertyValue::from("test"))
            .unwrap();
        assert_eq!(rows, molecule.topology().atoms.as_ptr());
    }
}
