//! Forced legacy stereochemistry assignment for the final cleanup stage.

use cosmolkit_macros::mol_op_body;

use cosmolkit_core::{LegacyStereoError, RingFindType, RingInfo, ValenceAssignment};

use crate::{DerivedState, OperationError, PreservationProof};

#[mol_op_body(assign_cleanup_stereochemistry_report, parts)]
pub(crate) fn assign_cleanup_stereochemistry_impl()
-> Result<Result<(), LegacyStereoError>, OperationError> {
    let (outcome, valid_ring_states) =
        parts.with_candidate_blocks(|topology, coordinates, properties, cache| {
            let conformer = coordinates
                .first_source_conformer()
                .map_err(OperationError::InvalidCoordinates)?
                .map(cosmolkit_core::AtropisomerConformer::from);

            if let Some(rows) = cache.take_charge_input_valence() {
                rows.store_on_atoms(&mut topology.atoms);
            }
            let mut valid_rings = cache
                .valid_states()
                .intersection(DerivedState::RING_FAMILIES);
            let rings = cache.take_standardization_rings().unwrap_or_else(|| {
                RingInfo::new(
                    RingFindType::OtherOrUnknown,
                    topology.atoms.len(),
                    topology.bonds.len(),
                )
            });
            let mut ring_update = None;

            // RDKit✔️✔️:   if (mol.needsUpdatePropertyCache()) {
            // RDKit✔️✔️:     mol.updatePropertyCache(false);
            // RDKit✔️✔️:   }
            let result = cosmolkit_core::update_source_property_cache_if_needed(topology)
                .map_err(LegacyStereoError::Valence)
                .and_then(|()| {
                    // RDKit✔️❌:     Chirality::legacyStereoPerception(mol, cleanIt, flagPossibleStereoCenters);
                    let valence = ValenceAssignment::from_source_atoms(&topology.atoms);
                    cosmolkit_core::assign_legacy_stereochemistry_source_with_conformer(
                        topology,
                        &valence,
                        &rings,
                        None,
                        conformer,
                        true,
                        false,
                        &mut ring_update,
                        &mut Vec::new(),
                    )
                });
            // Legacy perception writes raw valences on atoms, even before an error.
            // The getter view above hides the stored implicit field on NoImplicit atoms.
            cache
                .install_valence_assignment(ValenceAssignment::from_stored_fields(&topology.atoms));
            let reached_rings = match ring_update {
                Some(updated) => {
                    valid_rings = DerivedState::NONE;
                    updated
                }
                None => rings,
            };
            if reached_rings.is_initialized() {
                cache.install_ring_info(reached_rings);
                valid_rings = valid_rings.union(DerivedState::RINGS);
            }
            if result.is_ok() {
                // RDKit✔️✔️:   mol.setProp(common_properties::_StereochemDone, 1, true);
                properties
                    .set_computed_prop("_StereochemDone", 1_i32)
                    .map_err(OperationError::InvalidProperty)?;
            }
            Ok((result, valid_rings))
        })?;
    parts.mark_cache_updated(DerivedState::VALENCE.union(valid_ring_states))?;
    parts.clear_cache(
        DerivedState::RINGS
            .union(DerivedState::RING_FAMILIES)
            .difference(valid_ring_states)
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
    Ok(outcome)
}

#[cfg(all(test, feature = "cap-smiles"))]
mod tests {
    use super::*;
    use crate::Molecule;
    use cosmolkit_model::PropertyValue;

    #[test]
    fn forced_assignment_replaces_stale_legacy_cip_and_sets_completion() {
        let source = Molecule::from_smiles("C[C@H](F)Cl").unwrap();
        let mut topology = source.topology().clone();
        topology.atoms[1]
            .set_computed_prop("_CIPCode", "S")
            .unwrap();
        topology.atoms[1]
            .set_computed_prop("_ChiralityPossible", true)
            .unwrap();
        topology.bonds[0]
            .set_computed_prop("_CIPCode", "E")
            .unwrap();
        let mut properties = source.properties().clone();
        properties
            .set_computed_prop("_StereochemDone", 0_i32)
            .unwrap();
        let mut molecule = Molecule::from_parts(
            topology,
            source.coordinate_block_runtime().clone(),
            properties,
        )
        .unwrap();

        molecule
            .assign_cleanup_stereochemistry_report_()
            .unwrap()
            .unwrap();

        assert_eq!(
            molecule.topology().atoms[1]
                .prop("_CIPCode")
                .unwrap()
                .as_string()
                .unwrap()
                .as_str()
                .unwrap(),
            "R"
        );
        assert!(
            molecule.topology().atoms[1]
                .prop("_ChiralityPossible")
                .is_none()
        );
        assert!(molecule.topology().bonds[0].prop("_CIPCode").is_none());
        assert_eq!(
            molecule
                .properties()
                .prop("_StereochemDone")
                .unwrap()
                .as_int(),
            Ok(1)
        );
        assert!(
            molecule
                .properties()
                .is_prop_computed("_StereochemDone")
                .unwrap()
        );
    }

    #[test]
    fn forced_stereo_keeps_stored_values_hidden_by_no_implicit_hydrogens() {
        use cosmolkit_core::ValenceAssignment;
        let source = Molecule::from_smiles("[Na+]").unwrap();
        let stored = ValenceAssignment {
            explicit_valence: vec![0],
            implicit_hydrogens: vec![-1],
        };
        let mut molecule = Molecule::from_parsed_parts_with_derived_state(
            source.topology().clone(),
            source.coordinate_block_runtime().clone(),
            source.properties().clone(),
            Some(stored.clone()),
            None,
        )
        .unwrap();
        molecule
            .assign_cleanup_stereochemistry_report_()
            .unwrap()
            .unwrap();
        assert_eq!(
            molecule.derived_cache_runtime().valence_assignment(),
            Some(&stored)
        );
        assert_eq!(
            molecule.topology().atoms[0].source_valence_facts(),
            stored.source_atom_facts(crate::AtomId::new(0))
        );
    }

    #[cfg(feature = "cap-rings")]
    #[test]
    fn forced_stereo_reuses_initialized_ring_families() {
        let mut molecule = Molecule::from_smiles("C1CC1")
            .unwrap()
            .with_assigned_ring_families()
            .unwrap();
        let before = molecule
            .derived_cache_runtime()
            .ring_family_info()
            .unwrap()
            .clone();
        molecule
            .assign_cleanup_stereochemistry_report_()
            .unwrap()
            .unwrap();
        assert_eq!(
            molecule.derived_cache_runtime().ring_family_info(),
            Some(&before)
        );
    }

    #[test]
    fn failed_assignment_publishes_reached_cip_valence_and_ring_state() {
        let source = Molecule::from_smiles_with_params(
            "CC",
            &cosmolkit_smiles::SmilesParseParams {
                sanitize: false,
                remove_hs: false,
                ..Default::default()
            },
        )
        .unwrap();
        let mut topology = source.topology().clone();
        topology.atoms[0]
            .set_computed_prop("_CIPCode", "old")
            .unwrap();
        topology.atoms[1]
            .set_prop("__computedProps", PropertyValue::Bool(false))
            .unwrap();
        let mut properties = source.properties().clone();
        properties.clear_prop("_StereochemDone").unwrap();
        let mut molecule = Molecule::from_parts(
            topology,
            source.coordinate_block_runtime().clone(),
            properties,
        )
        .unwrap();

        let outcome = molecule.assign_cleanup_stereochemistry_report_().unwrap();

        assert!(matches!(outcome, Err(LegacyStereoError::AtomProperty(_))));
        assert!(molecule.topology().atoms[0].prop("_CIPCode").is_none());
        assert!(molecule.properties().prop("_StereochemDone").is_none());
        let cache = molecule.derived_cache_runtime();
        let valence = cache.valence_assignment().unwrap();
        assert_eq!(valence.explicit_valence, [1, 1]);
        assert_eq!(valence.implicit_hydrogens, [3, 3]);
        assert_eq!(
            cache.valid_ring_info().unwrap().find_type(),
            cosmolkit_core::RingFindType::Fast
        );
    }
}
