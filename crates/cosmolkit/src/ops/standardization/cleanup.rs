//! RDKit cleanup stages in source order.
use cosmolkit_core::RemoveHsParams;
use cosmolkit_macros::mol_op_body;

use crate::{DerivedState, Molecule, MoleculeStandardizationError};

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
        self.clone().clean_structure_()
    }

    /// Remove hydrogens, disconnect metals, normalize functional groups, reionize
    /// and assign legacy stereochemistry.
    pub fn clean_structure_(self) -> Result<Self, MoleculeStandardizationError> {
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
        let mol = self.remove_cleanup_hydrogens_report_()?;
        let mol = mol.disconnect_metals_()?.normalize_functional_groups_()?;
        let (mol, reionized) = mol.reionize_report_()?;
        reionized.map_err(MoleculeStandardizationError::Reionization)?;
        let (mol, assigned) = mol.assign_cleanup_stereochemistry_report_()?;
        assigned.map_err(MoleculeStandardizationError::Stereochemistry)?;
        Ok(mol)
    }
}

#[mol_op_body(remove_cleanup_hydrogens_report, parts)]
pub(crate) fn remove_cleanup_hydrogens_impl() -> Result<(), MoleculeStandardizationError> {
    let mut blocks = parts.blocks()?;
    let topology = std::mem::take(blocks.topology.write());
    let properties = std::mem::take(blocks.properties.write());
    let (topology, properties, edit) = cosmolkit_core::remove_hydrogens_graph(
        topology,
        properties,
        &RemoveHsParams::default(),
        None,
        None,
    )
    .map_err(MoleculeStandardizationError::HydrogenRemoval)?;
    blocks.topology.replace(topology);
    blocks.properties.replace(properties);
    if let Some((error, _)) = edit.failure {
        return Err(MoleculeStandardizationError::HydrogenRemoval(error));
    }
    if let Some(projected) = blocks
        .coordinates
        .read()
        .project_retained_rows(&edit.mapping)
    {
        blocks.coordinates.replace(projected);
    }
    parts.record_topology_mapping(edit.mapping)?;
    let mut blocks = parts.blocks()?;
    let cache = blocks.derived_cache.write();
    let ring_states = DerivedState::RINGS.union(DerivedState::RING_FAMILIES);
    let mut available = DerivedState::NONE;
    if let Some(rings) = edit.rings.filter(cosmolkit_core::RingInfo::is_initialized) {
        cache.install_ring_info(rings);
        available = DerivedState::RINGS;
    }
    cache.install_valence_assignment(edit.valence);
    available = available.union(DerivedState::VALENCE);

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
    Ok(())
}

#[cfg(all(test, feature = "cap-rings", feature = "cap-smiles"))]
mod tests {
    use super::*;
    use crate::{CoordinateBlock, MoleculeProperties, SmilesParseParams};
    use cosmolkit_core::HydrogenError;

    #[cfg(feature = "cap-sanitize")]
    #[test]
    fn failed_metal_ranking_keeps_the_shared_source_rings() {
        use crate::{SanitizeOperations, SanitizeParams};
        use cosmolkit_core::{CanonicalRankError, CleanupError, SanitizeError};

        for (suffix, before) in [("", 0), (".C12C3C4C1C5C2C3C45", 6)] {
            let mut source = Molecule::from_smiles_with_params(
                &format!("[H]CN(C)(C)[Fe]{suffix} |atomProp:1.molAtomMapNumber.not-a-number|"),
                &SmilesParseParams {
                    sanitize: false,
                    remove_hs: false,
                    ..Default::default()
                },
            )
            .unwrap();
            source = source
                .sanitize_with_params_(&SanitizeParams {
                    operations: SanitizeOperations::SYMM_RINGS,
                })
                .unwrap();

            let receiver = source.clone();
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
            assert_eq!(
                source
                    .derived_cache_runtime()
                    .valid_ring_info()
                    .unwrap()
                    .num_rings(),
                before
            );
        }
    }

    #[test]
    fn failed_remove_hs_preserves_the_other_owners_ring_families() {
        for smiles in ["C[H].C1CC1", "C[H].C1CC1[H]"] {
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
            let receiver = source.clone();
            assert!(matches!(receiver.clean_structure_(),
                Err(MoleculeStandardizationError::HydrogenRemoval(HydrogenError::Valence(
                    cosmolkit_core::ValenceError::ExplicitValenceCacheNotInitialized { atom }
                ))) if atom.index() == 0));
            assert!(source.derived_cache_runtime().ring_family_info().is_some());
            assert!(
                source
                    .derived_cache_runtime()
                    .valid_states()
                    .contains(DerivedState::RING_FAMILIES)
            );
        }
    }
}
