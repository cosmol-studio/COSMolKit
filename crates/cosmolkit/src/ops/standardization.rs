//! Molecule operations for selecting one component or removing matched components.
use std::fmt;

use cosmolkit_macros::mol_op_body;
use cosmolkit_standardize::FragmentRetention;

use crate::{
    AtomId, DerivedState, FragmentPolicyError, FragmentRemover, LargestFragmentChooser, Molecule,
    OperationError,
};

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

pub(crate) fn select_largest_fragment(
    molecule: &Molecule,
    chooser: &LargestFragmentChooser,
) -> Result<FragmentRetention, FragmentPolicyError> {
    let cache = molecule.derived_cache_runtime();
    chooser.select(
        molecule.topology(),
        molecule.coordinate_block_runtime(),
        molecule.properties(),
        cache.valid_ring_info(),
        cache.valence_assignment(),
    )
}

pub(crate) fn select_unmatched_fragments(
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
