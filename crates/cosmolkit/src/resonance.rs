//! Indexed access to resonance drawings of a molecular snapshot.
use crate::{Molecule, OperationError, ResonanceParams};
use cosmolkit_model::TopologyBlock;
use cosmolkit_resonance::{Error, ResonancePlan};
use std::{fmt, sync::Arc};

/// Search failures yield no supplier. A materialization or runtime failure
/// affects only the indicated slot and leaves every other index unchanged.
#[derive(Clone, Debug)]
pub enum ResonanceError {
    /// The requested flags are not defined for this method.
    InvalidOptions(&'static str),
    /// The input requires a bond type outside the method's domain.
    Unsupported(Arc<Error>),
    /// The search deadline expired before the supplier was ready.
    Timeout,
    /// The search exceeded the intermediate storage budget.
    ResourceLimit(&'static str),
    /// A requested index is outside the supplied range.
    Index { index: usize, len: usize },
    /// Preparing the topology or selecting contributors failed.
    Preparation(Arc<Error>),
    /// A selected assignment could not be realized on the original graph.
    Materialization { index: usize, source: Arc<Error> },
    /// The runtime could not publish the candidate.
    Runtime {
        index: usize,
        source: OperationError,
    },
}

impl ResonanceError {
    /// Candidate index for an access or materialization failure.
    pub fn index(&self) -> Option<usize> {
        match self {
            Self::Index { index, .. }
            | Self::Materialization { index, .. }
            | Self::Runtime { index, .. } => Some(*index),
            _ => None,
        }
    }

    fn preparation(error: Error) -> Self {
        match error {
            Error::InvalidOptions(reason) => Self::InvalidOptions(reason),
            Error::Timeout => Self::Timeout,
            Error::ResourceLimit(reason) => Self::ResourceLimit(reason),
            Error::BondOrder(_) => Self::Unsupported(Arc::new(error)),
            error => Self::Preparation(Arc::new(error)),
        }
    }
}

impl fmt::Display for ResonanceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidOptions(reason) => f.write_str(reason),
            Self::Unsupported(source) => fmt::Display::fmt(source, f),
            Self::Timeout => Error::Timeout.fmt(f),
            Self::ResourceLimit(what) => Error::ResourceLimit(what).fmt(f),
            Self::Index { index, len } => {
                write!(f, "resonance index {index} out of range for {len} slots")
            }
            Self::Preparation(source) => write!(f, "resonance search failed: {source}"),
            Self::Materialization { index, source } => {
                write!(f, "cannot materialize resonance slot {index}: {source}")
            }
            Self::Runtime { index, source } => {
                write!(f, "cannot publish resonance slot {index}: {source}")
            }
        }
    }
}

impl std::error::Error for ResonanceError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Unsupported(source)
            | Self::Preparation(source)
            | Self::Materialization { source, .. } => Some(source.as_ref()),
            Self::Runtime { source, .. } => Some(source),
            _ => None,
        }
    }
}

// An indexed assignment belongs to the topology used for search. Matching
// row counts alone would allow a drawing to overwrite an edited atom.
pub(crate) struct SourcePlan {
    topology: Arc<TopologyBlock>,
    selection: ResonancePlan,
}

impl SourcePlan {
    pub(crate) fn for_topology(
        &self,
        topology: &TopologyBlock,
    ) -> Result<&ResonancePlan, OperationError> {
        if !std::ptr::eq(self.topology.as_ref(), topology) {
            return Err(OperationError::AccessDenied {
                operation: "resonance_structure",
                block: "a resonance plan for another topology",
            });
        }
        Ok(&self.selection)
    }
}

#[derive(Debug)]
pub(crate) enum SlotError {
    // Abort the transaction without publishing a molecule for an empty RDKit slot.
    Empty,
    Materialization(Error),
    Runtime(OperationError),
}

impl From<OperationError> for SlotError {
    fn from(source: OperationError) -> Self {
        Self::Runtime(source)
    }
}

/// A snapshot with stable candidate indices. Search is eager; molecules are
/// constructed only on access. Clones share the plan but have independent cursors.
///
/// The supplier does not reassign bond stereochemistry for each drawing.
/// A double bond that becomes single can retain its original E/Z annotation.
#[derive(Clone)]
pub struct ResonanceSupplier {
    source: Molecule,
    plan: Arc<SourcePlan>,
    cursor: usize,
}

impl fmt::Debug for ResonanceSupplier {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ResonanceSupplier")
            .field("len", &self.len())
            .field("cursor", &self.cursor)
            .field("truncated", &self.truncated())
            .finish_non_exhaustive()
    }
}

impl Molecule {
    /// Enumerate up to 1000 RDKit-compatible resonance slots of a sanitized molecule.
    pub fn enumerate_resonance(&self) -> Result<ResonanceSupplier, ResonanceError> {
        self.enumerate_resonance_with_params(&ResonanceParams::default())
    }

    /// Plan drawings of a sanitized, non-query molecule without changing it.
    /// RDKit-compatible slot order and membership can depend on atom numbering
    /// and the search limit. The native methods limit the selected drawings
    /// after projection. Renumbering atoms can change which drawings fit in
    /// a truncated result. Their order does not rank chemical importance.
    ///
    /// The cooperative timeout covers search, not subsequent indexed reads.
    /// A separate 256 MiB budget counts generated records and estimates the
    /// space for concurrent search tables. It does not bound process memory.
    pub fn enumerate_resonance_with_params(
        &self,
        params: &ResonanceParams,
    ) -> Result<ResonanceSupplier, ResonanceError> {
        let topology = self.topology_arc_runtime();
        let selection = ResonancePlan::prepare(Arc::clone(&topology), params)
            .map_err(ResonanceError::preparation)?;
        Ok(ResonanceSupplier {
            source: self.clone(),
            plan: Arc::new(SourcePlan {
                topology,
                selection,
            }),
            cursor: 0,
        })
    }
}

impl ResonanceSupplier {
    /// Total number of slots, including failed ones, independent of the cursor.
    pub fn len(&self) -> usize {
        self.plan.selection.len()
    }

    /// Whether the supplier has no slots.
    pub fn is_empty(&self) -> bool {
        self.plan.selection.is_empty()
    }

    /// Whether the native output cap omitted drawings. Unknown for RDKit-compatible
    /// search, where the cap can change membership even below the requested length.
    pub fn truncated(&self) -> Option<bool> {
        self.plan.selection.truncated()
    }

    /// Read one slot without moving the cursor. An in-range RDKit supplier
    /// failure is Ok(None). Errors building a native drawing include its index
    /// and leave other slots available. An out-of-range index is an error.
    pub fn get(&self, index: usize) -> Result<Option<Molecule>, ResonanceError> {
        if index >= self.len() {
            return Err(ResonanceError::Index {
                index,
                len: self.len(),
            });
        }
        match self.source.resonance_structure(&self.plan, index) {
            Ok(molecule) => Ok(Some(molecule)),
            Err(SlotError::Empty) => Ok(None),
            Err(SlotError::Materialization(source)) => Err(ResonanceError::Materialization {
                index,
                source: Arc::new(source),
            }),
            Err(SlotError::Runtime(source)) => Err(ResonanceError::Runtime { index, source }),
        }
    }

    /// Return the iterator to its first slot without repeating the search.
    pub fn reset(&mut self) {
        self.cursor = 0;
    }
}

impl Iterator for ResonanceSupplier {
    type Item = Result<Option<Molecule>, ResonanceError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.cursor >= self.len() {
            return None;
        }
        let index = self.cursor;
        self.cursor += 1;
        Some(self.get(index))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.len() - self.cursor;
        (remaining, Some(remaining))
    }
}

#[cfg(all(test, feature = "cap-smiles"))]
mod tests {
    use super::*;
    use crate::ResonanceMethod::{RdkitLike, RmgLike};

    #[test]
    fn native_prefix_is_limited_after_selection_and_projection() {
        let benzene = Molecule::from_smiles("c1ccccc1").unwrap();
        for method in [RdkitLike, RmgLike] {
            for (kekule_all, max_structures, len, truncated) in [
                (false, 0, 0, true),
                (false, 1, 1, false),
                (true, 1, 1, true),
                (true, 2, 2, false),
            ] {
                let supplier = benzene
                    .enumerate_resonance_with_params(&ResonanceParams {
                        method,
                        kekule_all,
                        max_structures,
                        ..Default::default()
                    })
                    .unwrap();
                assert_eq!(
                    (supplier.len(), supplier.truncated()),
                    (len, Some(truncated))
                );
                assert!(matches!(
                    supplier.get(len),
                    Err(ResonanceError::Index { .. })
                ));
                for item in supplier {
                    let drawing = item.unwrap().unwrap();
                    assert!(
                        drawing
                            .bonds()
                            .iter()
                            .all(|b| (b.order() == crate::BondOrder::Aromatic) != kekule_all)
                    );
                }
            }
        }
    }

    #[test]
    fn rdkit_like_relaxes_the_selected_constraints_only() {
        let defaults = ResonanceParams::new(RdkitLike);
        let separated = ResonanceParams {
            allow_charge_separation: Some(true),
            ..defaults
        };
        let cases = [
            ("NC=O", defaults, separated),
            (
                "NN=N",
                separated,
                ResonanceParams {
                    allow_incomplete_octets: Some(true),
                    ..separated
                },
            ),
            (
                "C=CC=O",
                separated,
                ResonanceParams {
                    unconstrained_cations: Some(true),
                    ..defaults
                },
            ),
            (
                "C=CN",
                separated,
                ResonanceParams {
                    unconstrained_anions: Some(true),
                    ..defaults
                },
            ),
        ];
        for (smiles, base, relaxed) in cases {
            let mol = Molecule::from_smiles(smiles).unwrap();
            let before = mol.enumerate_resonance_with_params(&base).unwrap();
            let after = mol.enumerate_resonance_with_params(&relaxed).unwrap();
            assert!(
                after.len() > before.len(),
                "{smiles}: {before:?} -> {after:?}"
            );
            let rmg = ResonanceParams {
                method: RmgLike,
                ..relaxed
            };
            assert!(matches!(
                mol.enumerate_resonance_with_params(&rmg),
                Err(ResonanceError::InvalidOptions(_))
            ));
        }
        let rmg = ResonanceParams {
            method: RmgLike,
            unconstrained_cations: Some(false),
            ..Default::default()
        };
        assert!(matches!(
            Molecule::new().enumerate_resonance_with_params(&rmg),
            Err(ResonanceError::InvalidOptions(_))
        ));
    }

    #[test]
    fn iteration_keeps_native_failures_at_their_own_indices() {
        let mol = Molecule::from_smiles("[Ni][S]=C[O-]").unwrap();
        let mut supplier = mol
            .enumerate_resonance_with_params(&ResonanceParams {
                method: RmgLike,
                ..Default::default()
            })
            .unwrap();
        let mut failed = Vec::new();
        for (index, item) in supplier.by_ref().enumerate() {
            match item {
                Ok(Some(_)) => (),
                Err(ResonanceError::Materialization { index: slot, .. }) if slot == index => {
                    failed.push(index)
                }
                other => panic!("unexpected slot {index}: {other:?}"),
            }
        }
        assert_eq!((supplier.len(), failed.len()), (4, 1));
        assert_eq!(
            supplier.get(failed[0]).unwrap_err().index(),
            Some(failed[0])
        );
        assert!(supplier.next().is_none());
    }

    #[cfg(feature = "cap-transforms")]
    #[test]
    fn indexed_reads_use_the_original_snapshot_and_leave_the_cursor_alone() {
        use crate::{AtomId, PropertyValue};
        let mut mol = Molecule::from_smiles("O=C[O-]").unwrap();
        let id = AtomId::new(0);
        mol = mol
            .set_atom_property_(id, "label", &PropertyValue::Int(1))
            .unwrap();
        let mut supplier = mol.enumerate_resonance().unwrap();
        assert_eq!(supplier.truncated(), None);
        mol = mol
            .set_atom_property_(id, "label", &PropertyValue::Int(2))
            .unwrap();
        assert!(matches!(
            mol.resonance_structure(&supplier.plan, 1),
            Err(SlotError::Runtime(OperationError::AccessDenied { .. }))
        ));
        drop(mol);
        let last = supplier.get(1).unwrap().unwrap();
        assert_eq!(
            last.atom_property(id, "label").unwrap(),
            Some(&PropertyValue::Int(1))
        );
        let first = supplier.next().unwrap().unwrap().unwrap();
        assert_ne!(
            first.atoms()[0].formal_charge(),
            last.atoms()[0].formal_charge()
        );
        supplier.reset();
        assert_eq!(
            supplier.next().unwrap().unwrap().unwrap().topology(),
            first.topology()
        );
    }
}
