//! RDKit cleanup stages and publication of the graph reached by hydrogen removal.
use cosmolkit_core::{HydrogenError, RemoveHsParams};
use cosmolkit_macros::mol_op_body;

use crate::{DerivedState, Molecule, MoleculeStandardizationError, OperationError};

impl Molecule {
    /// Clean a copy using the default RDKit standardization sequence.
    pub fn with_cleaned_structure(&self) -> Result<Molecule, MoleculeStandardizationError> {
        // BEGIN RDKIT CPP FUNCTION MolStandardize::cleanup
        // RDKit✔️✔️: RWMol *cleanup(const RWMol *mol, const CleanupParameters &params) {
        // RDKit✔️🔝:   auto nmol = new RWMol(*mol);
        // RDKit✔️✔️:   cleanupInPlace(*nmol, params);
        // RDKit✔️✔️:   return nmol;
        // RDKit✔️✔️: }
        // END RDKIT CPP FUNCTION MolStandardize::cleanup
        let mut molecule = self.clone();
        molecule.clean_structure_()?;
        Ok(molecule)
    }

    /// Remove hydrogens, disconnect metals, normalize functional groups, reionize
    /// and assign legacy stereochemistry. A chemistry error retains the reached state.
    pub fn clean_structure_(&mut self) -> Result<(), MoleculeStandardizationError> {
        // BEGIN RDKIT CPP FUNCTION MolStandardize::cleanupInPlace
        // RDKit✔️✔️: void cleanupInPlace(RWMol &mol, const CleanupParameters &params) {
        // RDKit✔️❌:   MolOps::removeHs(mol);
        // RDKit✔️🔝:   MolStandardize::MetalDisconnector md;
        // RDKit✔️❌:   md.disconnectInPlace(mol);
        // RDKit✔️❌:   MolStandardize::normalizeInPlace(mol, params);
        // RDKit✔️❌:   MolStandardize::reionizeInPlace(mol, params);
        // RDKit✔️✔️:   bool cleanIt = true;
        // RDKit✔️✔️:   bool force = true;
        // RDKit✔️❌:   MolOps::assignStereochemistry(mol, cleanIt, force);
        // RDKit✔️✔️: }
        // END RDKIT CPP FUNCTION MolStandardize::cleanupInPlace
        // The default metal queries are compiled once. The registered edits publish
        // detached blocks and can copy graph or cache rows at each stage.
        self.remove_cleanup_hydrogens_report_()?
            .map_err(MoleculeStandardizationError::HydrogenRemoval)?;
        self.disconnect_metals_()?;
        self.normalize_functional_groups_()?;
        self.reionize_report_()?
            .map_err(MoleculeStandardizationError::Reionization)?;
        self.assign_cleanup_stereochemistry_report_()?
            .map_err(MoleculeStandardizationError::Stereochemistry)
    }
}

#[mol_op_body(remove_cleanup_hydrogens_report, parts)]
pub(crate) fn remove_cleanup_hydrogens_impl() -> Result<Result<(), HydrogenError>, OperationError> {
    let (edit, _) = parts.stage_topology_properties(|mut topology, properties, cache| {
        let counts = (topology.atoms.len(), topology.bonds.len());
        cache.materialize_atom_valence(&mut topology);
        // A structural error has no complete replacement. A domain failure
        // carries a valid graph and must reach finish_in_place before reporting.
        Ok(
            match cosmolkit_core::remove_hydrogens_graph(
                topology.into_owned(),
                properties.into_owned(),
                &RemoveHsParams::default(),
                None,
                None,
            ) {
                Ok((topology, properties, edit)) => (Ok(edit), Some((topology, properties))),
                Err(error) => (Err((error, counts)), None),
            },
        )
    })?;
    let edit = match edit {
        Ok(edit) => edit,
        Err((error, (atoms, bonds))) => {
            parts.record_topology_mapping(cosmolkit_model::TopologyMapping::identity(
                atoms, bonds,
            ))?;
            return Ok(Err(error));
        }
    };
    let (result, preserves_input_rings) = match edit.failure {
        Some((error, preserve)) => (Err(error), preserve),
        None => (Ok(()), false),
    };
    parts.edit_mapped_blocks(
        |_, _, _| Ok(edit.mapping),
        |_, coordinates, _, mapping| {
            cosmolkit_model::CoordinateBlock::remap_retained_rows(coordinates, &mapping);
            Ok(mapping)
        },
    )?;

    let mut cache = parts.checkout_derived_cache()?;
    let ring_states = DerivedState::RINGS.union(DerivedState::RING_FAMILIES);
    let mut available = DerivedState::NONE;
    if preserves_input_rings {
        available = cache.valid_states().intersection(ring_states);
    } else if let Some(rings) = edit.rings.filter(cosmolkit_core::RingInfo::is_initialized) {
        cache.install_ring_info(rings);
        available = DerivedState::RINGS;
    }
    cache.install_valence_assignment(edit.valence);
    available = available.union(DerivedState::VALENCE);
    parts.install_derived_cache(cache)?;
    parts.mark_cache_updated(available)?;
    parts.clear_cache(
        ring_states
            .union(DerivedState::VALENCE)
            .difference(available)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.apply_cip_policy()?;
    Ok(result)
}

#[cfg(all(test, feature = "cap-rings", feature = "cap-smiles"))]
mod tests {
    use super::*;
    use crate::{CoordinateBlock, MoleculeProperties, SmilesParseParams};

    #[cfg(feature = "cap-sanitize")]
    #[test]
    fn failed_metal_ranking_retains_fast_rings_for_the_compacted_graph() {
        use crate::{SanitizeOperations, SanitizeParams};
        use cosmolkit_core::{CanonicalRankError, CleanupError, SanitizeError};

        for (suffix, before, after) in [("", 0, 0), (".C12C3C4C1C5C2C3C45", 6, 5)] {
            let mut source = Molecule::from_smiles_with_params(
                &format!("[H]CN(C)(C)[Fe]{suffix} |atomProp:1.molAtomMapNumber.not-a-number|"),
                &SmilesParseParams {
                    sanitize: false,
                    remove_hs: false,
                    ..Default::default()
                },
            )
            .unwrap();
            source
                .sanitize_with_params_(&SanitizeParams {
                    operations: SanitizeOperations::SYMM_RINGS,
                })
                .unwrap();

            let mut receiver = source.clone();
            assert!(matches!(
                receiver.clean_structure_(),
                Err(MoleculeStandardizationError::HydrogenRemoval(
                    HydrogenError::Sanitize(SanitizeError::Cleanup {
                        source: CleanupError::CanonicalRank(
                            CanonicalRankError::InvalidPropertyKind { atom_index: 0, .. }
                        ),
                        ..
                    })
                ))
            ));
            assert_eq!(receiver.num_atoms(), source.num_atoms() - 1);
            let original = source.derived_cache_runtime().valid_ring_info().unwrap();
            assert_eq!(original.num_rings(), before);
            let reached = receiver.derived_cache_runtime().valid_ring_info().unwrap();
            assert_eq!(reached.num_rings(), after);
            assert_eq!(
                *reached,
                cosmolkit_core::fast_find_rings(receiver.topology()).unwrap()
            );
        }
    }

    #[test]
    fn an_early_remove_hs_failure_only_resets_ring_families_after_a_bond_deletion() {
        for (smiles, kept) in [("C[H].C1CC1", true), ("C[H].C1CC1[H]", false)] {
            let parsed = Molecule::from_smiles_with_params(
                smiles,
                &SmilesParseParams {
                    sanitize: false,
                    remove_hs: false,
                    ..Default::default()
                },
            )
            .unwrap();
            let mut topology = parsed.topology().clone();
            topology.atoms[0].set_explicit_hydrogens(127);
            let source = Molecule::from_parts(
                topology,
                CoordinateBlock::default(),
                MoleculeProperties::default(),
            )
            .unwrap()
            .with_assigned_ring_families()
            .unwrap();
            let mut receiver = source.clone();
            assert!(matches!(receiver.clean_structure_(),
                Err(MoleculeStandardizationError::HydrogenRemoval(HydrogenError::Valence(
                    cosmolkit_core::ValenceError::ExplicitValenceCacheNotInitialized { atom }
                ))) if atom.index() == 0));
            assert_eq!((receiver.num_atoms(), receiver.num_bonds()), (5, 4));
            for (molecule, available) in [(&source, true), (&receiver, kept)] {
                assert_eq!(
                    molecule
                        .derived_cache_runtime()
                        .ring_family_info()
                        .is_some(),
                    available
                );
                assert_eq!(
                    molecule
                        .derived_cache_runtime()
                        .valid_states()
                        .contains(DerivedState::RING_FAMILIES),
                    available
                );
            }
        }
    }
}
