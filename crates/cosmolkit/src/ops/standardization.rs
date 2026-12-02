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

impl Molecule {
    /// Return the representative fragment, sanitizing the result even for a connected input.
    pub fn with_largest_fragment_chosen(
        &self,
        chooser: &LargestFragmentChooser,
    ) -> Result<Self, FragmentStandardizationError> {
        // RDKit✔️✔️:   auto res = new RWMol(mol);
        // RDKit✔️✔️:   chooseInPlace(*res);
        // RDKit✔️✔️:   MolOps::sanitizeMol(*res);
        let mut result = self.with_fragment_retention(self.chosen_fragment(chooser)?)?;
        result.sanitize_()?;
        Ok(result)
    }

    /// Retain the representative fragment in place, without final sanitization.
    pub fn choose_largest_fragment_(
        &mut self,
        chooser: &LargestFragmentChooser,
    ) -> Result<(), FragmentStandardizationError> {
        let retention = self.chosen_fragment(chooser)?;
        Ok(self.apply_fragment_retention_(retention)?)
    }

    /// Remove catalog-matched components from a copy, without final sanitization.
    pub fn without_matched_fragments(
        &self,
        remover: &FragmentRemover,
    ) -> Result<Self, FragmentStandardizationError> {
        // RDKit✔️✔️:   auto molcp = new RWMol(mol);
        // RDKit✔️✔️:   removeInPlace(*molcp);
        Ok(self.with_fragment_retention(self.unmatched_fragments(remover)?)?)
    }

    /// Remove catalog-matched components in place, without final sanitization.
    pub fn remove_matched_fragments_(
        &mut self,
        remover: &FragmentRemover,
    ) -> Result<(), FragmentStandardizationError> {
        let retention = self.unmatched_fragments(remover)?;
        Ok(self.apply_fragment_retention_(retention)?)
    }

    fn chosen_fragment(
        &self,
        chooser: &LargestFragmentChooser,
    ) -> Result<FragmentRetention, FragmentPolicyError> {
        let cache = self.derived_cache_runtime();
        chooser.select(
            self.topology(),
            self.coordinate_block_runtime(),
            self.properties(),
            cache.valid_ring_info(),
            cache.valence_assignment(),
        )
    }

    fn unmatched_fragments(
        &self,
        remover: &FragmentRemover,
    ) -> Result<FragmentRetention, FragmentPolicyError> {
        let cache = self.derived_cache_runtime();
        remover.select(
            self.topology(),
            self.coordinate_block_runtime(),
            self.properties(),
            cache.valid_ring_info(),
            cache.valence_assignment(),
        )
    }

    fn with_fragment_retention(
        &self,
        retention: FragmentRetention,
    ) -> Result<Self, OperationError> {
        match retention {
            FragmentRetention::All => Ok(self.clone()),
            FragmentRetention::Subset(atoms) => self.with_retained_fragment_atoms(&atoms),
        }
    }

    fn apply_fragment_retention_(
        &mut self,
        retention: FragmentRetention,
    ) -> Result<(), OperationError> {
        match retention {
            FragmentRetention::All => Ok(()),
            FragmentRetention::Subset(atoms) => self.retain_fragment_atoms_(&atoms),
        }
    }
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
