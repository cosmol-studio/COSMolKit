//! Fragment policy facade and its registered mapped deletion operation.
//!
//! Selection is read-only. Public methods compose existing registered deletion
//! and sanitization calls; they never obtain mutation or commit authority.
//! Binding entries use `operation: none`, as other typed facade compositions do,
//! rather than describing a multi-step call as one primitive transaction.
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
    ) -> Result<Molecule, FragmentStandardizationError> {
        // RDKit✔️✔️:   auto res = new RWMol(mol);
        // RDKit✔️✔️:   chooseInPlace(*res);
        // RDKit✔️✔️:   MolOps::sanitizeMol(*res);
        let mut result = match select_largest_fragment(self, chooser)? {
            FragmentRetention::All => self.clone(),
            FragmentRetention::Subset(atoms) => self.with_retained_fragment_atoms(&atoms)?,
        };
        result.sanitize_()?;
        Ok(result)
    }

    /// Retain the representative fragment in place, without final sanitization.
    pub fn choose_largest_fragment_(
        &mut self,
        chooser: &LargestFragmentChooser,
    ) -> Result<(), FragmentStandardizationError> {
        if let FragmentRetention::Subset(atoms) = select_largest_fragment(self, chooser)? {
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

fn select_largest_fragment(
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
