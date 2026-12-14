//! Standardization operations and their registered graph edits.
//!
//! Cleanup composes registered operations on one receiver. Each stage publishes
//! its reached state before the next begins.
use std::{borrow::Cow, fmt};

pub(crate) mod cleanup;
pub(crate) mod cleanup_stereo;
pub(crate) mod fragment_product;
mod parents;

#[doc(hidden)]
pub use parents::__configuration_StandardizationParentParams;
pub use parents::StandardizationParentParams;

use cosmolkit_macros::mol_op_body;
use cosmolkit_standardize::{
    FragmentNormalizationError, FragmentRetention, FunctionalGroupEdit,
    FunctionalGroupNormalizationError, MetalDisconnectionError,
};

use crate::{
    AtomId, DerivedState, FragmentPolicyError, FragmentRemover, LargestFragmentChooser, Molecule,
    OperationError, PreservationProof,
};

/// A standardization stage failed, or the runtime rejected the stage's working state.
#[derive(Clone, Debug, PartialEq)]
pub enum MoleculeStandardizationError {
    HydrogenRemoval(cosmolkit_core::HydrogenError),
    MetalDisconnection(MetalDisconnectionError),
    FunctionalGroupNormalization(FunctionalGroupNormalizationError),
    FragmentNormalization(FragmentNormalizationError),
    Reionization(crate::ChargePolicyError),
    Stereochemistry(cosmolkit_core::LegacyStereoError),
    FragmentSelection(FragmentStandardizationError),
    Uncharging(crate::ChargePolicyError),
    Runtime(OperationError),
}

impl fmt::Display for MoleculeStandardizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::HydrogenRemoval(error) => write!(f, "hydrogen removal: {error}"),
            Self::MetalDisconnection(error) => write!(f, "metal disconnection: {error}"),
            Self::FunctionalGroupNormalization(error) => {
                write!(f, "functional group normalization: {error}")
            }
            Self::FragmentNormalization(error) => write!(f, "normalization by fragment: {error}"),
            Self::Reionization(error) => write!(f, "reionization: {error}"),
            Self::Stereochemistry(error) => write!(f, "stereochemistry assignment: {error}"),
            Self::FragmentSelection(error) => write!(f, "fragment selection: {error}"),
            Self::Uncharging(error) => write!(f, "uncharging: {error}"),
            Self::Runtime(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for MoleculeStandardizationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(match self {
            Self::HydrogenRemoval(error) => error,
            Self::MetalDisconnection(error) => error,
            Self::FunctionalGroupNormalization(error) => error,
            Self::FragmentNormalization(error) => error,
            Self::Reionization(error) => error,
            Self::Stereochemistry(error) => error,
            Self::FragmentSelection(error) => error,
            Self::Uncharging(error) => error,
            Self::Runtime(error) => error,
        })
    }
}

impl From<OperationError> for MoleculeStandardizationError {
    fn from(error: OperationError) -> Self {
        Self::Runtime(error)
    }
}

/// Selection failures and failures applying the resulting graph edit or sanitization.
#[derive(Debug, Clone, PartialEq)]
pub enum FragmentStandardizationError {
    Policy(FragmentPolicyError),
    Operation(OperationError),
}

impl fmt::Display for FragmentStandardizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Policy(err) => err.fmt(f),
            Self::Operation(err) => err.fmt(f),
        }
    }
}

impl std::error::Error for FragmentStandardizationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Policy(err) => Some(err),
            Self::Operation(err) => Some(err),
        }
    }
}

impl From<FragmentPolicyError> for FragmentStandardizationError {
    fn from(err: FragmentPolicyError) -> Self {
        Self::Policy(err)
    }
}

impl From<OperationError> for FragmentStandardizationError {
    fn from(err: OperationError) -> Self {
        Self::Operation(err)
    }
}

impl Molecule {
    /// Return a copy after cutting the default metal–ligand bonds and adjusting charges.
    pub fn with_disconnected_metals(&self) -> Result<Molecule, MoleculeStandardizationError> {
        let (molecule, outcome) = self.disconnect_metals_report()?;
        outcome.map_err(MoleculeStandardizationError::MetalDisconnection)?;
        Ok(molecule)
    }

    /// Disconnect metals in place. A chemistry error retains the cuts and charge edits already made.
    pub fn disconnect_metals_(&mut self) -> Result<(), MoleculeStandardizationError> {
        self.disconnect_metals_report_()?
            .map_err(MoleculeStandardizationError::MetalDisconnection)
    }

    /// Normalize functional groups on a copy, retaining atom order and conformer coordinates.
    /// Uses the same whole-molecule procedure as RDKit's `NormalizeInPlace`.
    pub fn with_normalized_functional_groups(
        &self,
    ) -> Result<Molecule, MoleculeStandardizationError> {
        let mut molecule = self.clone();
        molecule.normalize_functional_groups_()?;
        Ok(molecule)
    }

    /// Normalize functional groups without splitting fragments. Edits reached before
    /// a propagated chemistry error remain on the receiver.
    pub fn normalize_functional_groups_(&mut self) -> Result<(), MoleculeStandardizationError> {
        if self.num_atoms() == 0 {
            return Ok(());
        }
        let first = self
            .prepare_normalization_report_()?
            .map_err(MoleculeStandardizationError::FunctionalGroupNormalization)?;
        if let Some(edit) = first {
            self.normalize_functional_groups_report_(edit)?
                .map_err(MoleculeStandardizationError::FunctionalGroupNormalization)?;
        }
        Ok(())
    }

    /// Normalize each fragment with RDKit's standalone `Normalize` procedure.
    /// Reaction products can change atom order, properties and conformer rows.
    pub fn with_functional_groups_normalized_by_fragment(
        &self,
    ) -> Result<Molecule, MoleculeStandardizationError> {
        // RDKit✔️✔️:   if (!mol.getNumAtoms()) {
        // RDKit✔️🔝:     return new ROMol(mol);
        // RDKit✔️✔️:   }
        // The empty copy shares its unchanged blocks.
        if self.num_atoms() == 0 {
            return Ok(self.clone());
        }
        self.with_fragment_normalization_product()
    }

    /// Return the representative fragment, sanitizing the result even for a connected input.
    pub fn with_largest_fragment_chosen(
        &self,
        chooser: &LargestFragmentChooser,
    ) -> Result<Molecule, FragmentStandardizationError> {
        // RDKit✔️✔️:   auto res = new RWMol(mol);
        // RDKit✔️✔️:   chooseInPlace(*res);
        // RDKit✔️✔️:   MolOps::sanitizeMol(*res);
        let mut result = self.clone();
        result.choose_largest_fragment_(chooser)?;
        result.sanitize_()?;
        Ok(result)
    }

    /// Retain the representative fragment in place, without final sanitization.
    pub fn choose_largest_fragment_(
        &mut self,
        chooser: &LargestFragmentChooser,
    ) -> Result<(), FragmentStandardizationError> {
        let retention = self
            .choose_fragment_report_(chooser)
            .map_err(|error| match error {
                OperationError::InvalidProperty(source) => FragmentStandardizationError::Policy(
                    FragmentPolicyError::FragmentSmiles(crate::FragmentWriteInputError::Writer(
                        cosmolkit_smiles::SmilesParseError::MoleculeProperty(source),
                    )),
                ),
                other => FragmentStandardizationError::Operation(other),
            })??;
        if let FragmentRetention::Subset(atoms) = retention {
            self.retain_fragment_atoms_(&atoms)?;
        }
        Ok(())
    }

    /// Remove catalog-matched components from a copy, without final sanitization.
    pub fn without_matched_fragments(
        &self,
        remover: &FragmentRemover,
    ) -> Result<Molecule, FragmentStandardizationError> {
        // RDKit✔️✔️:   auto molcp = new RWMol(mol);
        // RDKit✔️✔️:   removeInPlace(*molcp);
        match select_unmatched_fragments(self, remover)? {
            FragmentRetention::All => Ok(self.clone()),
            FragmentRetention::Subset(atoms) => Ok(self.with_retained_fragment_atoms(&atoms)?),
        }
    }

    /// Remove catalog-matched components in place, without final sanitization.
    pub fn remove_matched_fragments_(
        &mut self,
        remover: &FragmentRemover,
    ) -> Result<(), FragmentStandardizationError> {
        if let FragmentRetention::Subset(atoms) = select_unmatched_fragments(self, remover)? {
            self.retain_fragment_atoms_(&atoms)?;
        }
        Ok(())
    }
}

#[mol_op_body(choose_fragment_report, parts)]
pub(crate) fn choose_fragment_impl(
    chooser: &LargestFragmentChooser,
) -> Result<Result<FragmentRetention, FragmentPolicyError>, OperationError> {
    let mut properties = Cow::Owned(parts.checkout_properties()?);
    let selection = (|| {
        let cache = parts.derived_cache()?;
        Ok::<_, OperationError>(chooser.select_recording_order(
            parts.topology()?,
            parts.coordinates()?,
            &mut properties,
            cache.valid_ring_info(),
            cache.valence_assignment(),
        ))
    })();
    parts.install_properties(properties.into_owned())?;
    let selection = selection?;
    // A failed computed-property write cannot publish an order. Abort before
    // CIP preservation inspects the same malformed computed-property list.
    if let Err(FragmentPolicyError::FragmentSmiles(crate::FragmentWriteInputError::Writer(
        cosmolkit_smiles::SmilesParseError::MoleculeProperty(source),
    ))) = selection
    {
        return Err(OperationError::InvalidProperty(source));
    }
    parts.apply_cip_policy()?;
    Ok(selection)
}

fn select_unmatched_fragments(
    molecule: &Molecule,
    remover: &FragmentRemover,
) -> Result<FragmentRetention, FragmentPolicyError> {
    let cache = molecule.derived_cache_runtime();
    remover.select(
        molecule.topology(),
        molecule.coordinate_block_runtime(),
        molecule.properties(),
        cache.valid_ring_info(),
        cache.valence_assignment(),
    )
}

#[mol_op_body(disconnect_metals_report, parts)]
pub(crate) fn disconnect_metals_impl() -> Result<Result<(), MetalDisconnectionError>, OperationError>
{
    let (outcome, available_rings, has_valence) =
        parts.with_candidate_blocks(|topology, coordinates, properties, cache| {
            let mut valence = cache.take_charge_input_valence();
            let outcome = cosmolkit_standardize::disconnect_metals(
                topology,
                coordinates,
                cache.valid_ring_info(),
                &mut valence,
            );
            if outcome.mapping.bonds.old_to_new.len() != outcome.mapping.bonds.new_to_old.len() {
                properties.remap_topology(
                    &outcome.mapping.atoms.new_to_old,
                    &outcome.mapping.bonds.new_to_old,
                );
            }
            if valence.is_none()
                && outcome.rings_invalidated
                && topology.atoms.iter().any(|atom| {
                    let facts = atom.source_valence_facts();
                    facts.explicit_valence >= 0 || facts.implicit_valence >= 0
                })
            {
                // A prior graph edit can leave source valence only on individual atoms.
                valence = Some(cosmolkit_core::ValenceAssignment::from_stored_fields(
                    &topology.atoms,
                ));
            }
            let has_valence = valence.is_some();
            if let Some(rows) = valence {
                cache.install_valence_assignment(rows);
            }
            Ok((outcome, cache.valid_states(), has_valence))
        })?;
    parts.record_topology_mapping(outcome.mapping)?;
    if has_valence {
        parts.mark_cache_updated(DerivedState::VALENCE)?;
    } else {
        parts.clear_cache(DerivedState::VALENCE)?;
    }
    for state in [DerivedState::RINGS, DerivedState::RING_FAMILIES] {
        if available_rings.contains(state) && !outcome.rings_invalidated {
            parts.mark_cache_updated(state)?;
        } else {
            parts.clear_cache(state)?;
        }
    }
    parts.clear_cache(
        DerivedState::AROMATICITY
            .union(DerivedState::STEREO)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.prove_preserved(
        DerivedState::COORDINATES,
        PreservationProof::StableAtomCoordinates,
    )?;
    parts.apply_cip_policy()?;
    Ok(outcome.result)
}

#[mol_op_body(prepare_normalization_report, parts)]
pub(crate) fn prepare_normalization_impl()
-> Result<Result<Option<FunctionalGroupEdit>, FunctionalGroupNormalizationError>, OperationError> {
    let mut cache = parts.checkout_derived_cache()?;
    let inputs = (|| {
        Ok::<_, OperationError>((parts.topology()?, parts.coordinates()?, parts.properties()?))
    })();
    let (topology, coordinates, properties) = match inputs {
        Ok(inputs) => inputs,
        Err(error) => {
            parts.install_derived_cache(cache)?;
            return Err(error);
        }
    };
    let ring_states = DerivedState::RINGS.union(DerivedState::RING_FAMILIES);
    let mut available = cache.valid_states().intersection(ring_states);
    let prepared = if cache
        .valid_ring_info()
        .is_some_and(cosmolkit_core::RingInfo::is_symm_sssr)
    {
        Ok(())
    } else {
        let mut rings = cache.take_standardization_rings();
        let result = cosmolkit_standardize::prepare_normalization_rings(topology, &mut rings);
        available = DerivedState::NONE;
        if let Some(rings) = rings.filter(|rings| rings.is_initialized()) {
            cache.install_ring_info(rings);
            available = DerivedState::RINGS;
            cache.mark_valid(available);
        }
        result
    };
    let result = prepared.and_then(|_| {
        FunctionalGroupEdit::first(
            topology,
            coordinates,
            properties,
            cache.valid_ring_info(),
            cache.valence_assignment(),
        )
    });
    parts.install_derived_cache(cache)?;
    if !available.is_empty() {
        parts.mark_cache_updated(available)?;
    }
    parts.clear_cache(ring_states.difference(available))?;
    parts.prove_preserved(
        DerivedState::VALENCE
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
        PreservationProof::UnchangedInput,
    )?;
    parts.apply_cip_policy()?;
    Ok(result)
}

#[mol_op_body(normalize_functional_groups_report, parts)]
pub(crate) fn normalize_functional_groups_impl(
    edit: FunctionalGroupEdit,
) -> Result<Result<(), FunctionalGroupNormalizationError>, OperationError> {
    let (result, initialized) =
        parts.with_candidate_blocks(|topology, coordinates, properties, cache| {
            // The first successful edit immediately enters sanitize, which resets ring info
            // and updates valence. Keep the rows it actually reaches, also on error.
            let (mut rings, mut valence) = (None, None);
            let result = edit.finish(topology, coordinates, properties, &mut rings, &mut valence);
            let mut initialized = DerivedState::NONE;
            if let Some(rings) = rings.filter(|rings| rings.is_initialized()) {
                cache.install_ring_info(rings);
                initialized = initialized.union(DerivedState::RINGS);
            }
            if let Some(valence) = valence {
                cache.install_valence_assignment(valence);
                initialized = initialized.union(DerivedState::VALENCE);
            }
            Ok((result, initialized))
        })?;

    let missing = DerivedState::VALENCE
        .union(DerivedState::RINGS)
        .difference(initialized);
    if !initialized.is_empty() {
        parts.mark_cache_updated(initialized)?;
    }
    parts.clear_cache(
        missing
            .union(DerivedState::RING_FAMILIES)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.prove_preserved(
        DerivedState::COORDINATES,
        PreservationProof::StableAtomCoordinates,
    )?;
    parts.apply_cip_policy()?;
    Ok(result)
}

#[mol_op_body(with_retained_fragment_atoms, parts)]
pub(crate) fn with_retained_fragment_atoms_impl(atoms: &[AtomId]) -> Result<(), OperationError> {
    let mapping = parts.transform_mapped_blocks(|topology, coordinates, properties| {
        cosmolkit_core::retain_fragment_atoms(topology, coordinates, properties, atoms)
            .map_err(OperationError::FragmentRetention)
    })?;
    let retained = mapping.retained_atom_indices();
    parts.clear_cache(
        DerivedState::RINGS
            .union(DerivedState::RING_FAMILIES)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;

    // RDKit's batch removal leaves the scalar valence fields on surviving atoms intact:
    // deleting whole components does not remove a bond incident on any survivor.
    let mut cache = parts.checkout_derived_cache()?;
    if let Some(source) = cache.valence_assignment() {
        let (explicit_valence, implicit_hydrogens) = retained
            .into_iter()
            .map(|old| (source.explicit_valence[old], source.implicit_hydrogens[old]))
            .unzip();
        cache.install_valence_assignment(cosmolkit_core::ValenceAssignment {
            explicit_valence,
            implicit_hydrogens,
        });
        parts.install_derived_cache(cache)?;
        parts.mark_cache_updated(DerivedState::VALENCE)?;
    } else {
        parts.install_derived_cache(cache)?;
        parts.clear_cache(DerivedState::VALENCE)?;
    }
    parts.apply_cip_policy()
}

#[cfg(all(test, feature = "cap-smiles"))]
mod tests {
    use super::*;

    #[test]
    fn standalone_publishes_the_selected_fragments_ring_state() {
        for (smiles, families) in [
            ("CC", Some(false)),
            ("CS(=O)C", Some(true)),
            ("CS(=O)C.CC", None),
        ] {
            let source = Molecule::from_smiles_with_params(
                smiles,
                &crate::SmilesParseParams {
                    sanitize: false,
                    remove_hs: false,
                    ..Default::default()
                },
            )
            .unwrap();
            let product = source
                .with_functional_groups_normalized_by_fragment()
                .unwrap();
            assert_eq!(
                product
                    .derived_cache_runtime()
                    .valid_ring_info()
                    .map(|info| (info.num_rings(), info.are_ring_families_initialized())),
                families.map(|initialized| (0, initialized)),
                "{smiles}",
            );
            assert!(source.derived_cache_runtime().valid_ring_info().is_none());
        }
    }

    #[test]
    fn normalization_match_failure_publishes_ring_preparation_only_in_place() {
        let mut molecule = Molecule::from_smiles_with_params(
            "c1ccccc1CS(=O)C",
            &crate::SmilesParseParams {
                sanitize: false,
                remove_hs: false,
                ..Default::default()
            },
        )
        .unwrap();
        let source = molecule.clone();
        let error = source.with_normalized_functional_groups().unwrap_err();
        assert!(matches!(
            error,
            MoleculeStandardizationError::FunctionalGroupNormalization(
                FunctionalGroupNormalizationError::Apply { .. }
            )
        ));
        assert_eq!(molecule.normalize_functional_groups_().unwrap_err(), error);
        assert!(source.derived_cache_runtime().valid_ring_info().is_none());
        assert_eq!(
            molecule
                .derived_cache_runtime()
                .valid_ring_info()
                .unwrap()
                .num_rings(),
            1
        );
        assert_eq!(molecule.topology(), source.topology());
        assert_eq!(molecule.properties(), source.properties());
    }

    #[test]
    fn cut_invalidates_rings_without_erasing_a_retained_stereocenter() {
        let source = Molecule::from_smiles("C[C@H](F)CO[Na]").unwrap();
        let result = source.with_disconnected_metals().unwrap();
        assert_eq!(result.num_bonds(), 4);
        assert_eq!(source.num_bonds(), 5);
        assert!(source.derived_cache_runtime().valid_ring_info().is_some());
        assert!(result.derived_cache_runtime().valid_ring_info().is_none());
        assert_eq!(
            result.atoms()[1].cip_descriptor().unwrap(),
            Some(crate::CipDescriptor::S)
        );
        assert_eq!(
            result.properties().prop("_StereochemDone"),
            source.properties().prop("_StereochemDone")
        );

        let grignard = Molecule::from_smiles("C1CC1[Mg]Br").unwrap();
        assert_eq!(
            grignard
                .with_disconnected_metals()
                .unwrap()
                .derived_cache_runtime()
                .valid_ring_info()
                .unwrap()
                .num_rings(),
            1
        );
    }
}
