#![cfg(all(
    feature = "cap-standardization",
    feature = "cap-smiles",
    feature = "cap-valence"
))]

use cosmolkit::{
    AtomId, ChargePolicyError, CipDescriptor, Conformer2D, CoordinateBlock, Molecule,
    OperationError, SmilesParseParams, ValenceError,
};

fn raw(smiles: &str) -> Molecule {
    Molecule::from_smiles_with_params(
        smiles,
        &SmilesParseParams {
            sanitize: false,
            remove_hs: false,
            ..Default::default()
        },
    )
    .unwrap()
}

fn valence(mol: &Molecule, i: usize) -> (i32, i32) {
    let atom = mol.atom(AtomId::new(i)).unwrap();
    (
        atom.explicit_valence().unwrap(),
        atom.implicit_hydrogens().unwrap(),
    )
}

#[test]
fn successful_edits_project_both_edited_and_preserved_valence_rows() {
    for (reionize, smiles, expected_oxygen) in [
        (
            true,
            "CC.[Na].CC(=O)O |(0,0,1;1,0,1;2,0,1;3,0,1;4,0,1;5,0,1;6,0,1)|",
            (1, 0),
        ),
        (
            false,
            "CC.CC(=O)[O-] |(0,0,1;1,0,1;2,0,1;3,0,1;4,0,1;5,0,1)|",
            (2, 0),
        ),
    ] {
        let mut builder = raw(smiles).to_builder();
        assert!(
            builder
                .remove_bond_between_atoms(AtomId::new(0), AtomId::new(1))
                .unwrap()
        );
        let mut source = builder.build().unwrap();
        let oxygen = source.num_atoms() - 1;
        let old_oxygen = source.atom(AtomId::new(oxygen)).unwrap();

        let value = if reionize {
            source.with_reionized_sites()
        } else {
            source.with_uncharged_sites()
        }
        .unwrap();
        if reionize {
            source.reionize_()
        } else {
            source.uncharge_()
        }
        .unwrap();

        assert_eq!(value, source);
        assert_eq!(valence(&value, 0), (1, 3));
        assert_eq!(valence(&value, oxygen), expected_oxygen);
        assert_ne!(
            value.atom(AtomId::new(oxygen)).unwrap().formal_charge(),
            old_oxygen.formal_charge()
        );
    }
}

#[test]
fn charge_policies_after_deletion_use_the_last_sanitized_valence() {
    let ester = Molecule::from_smiles("CC(=O)OC.[Na]").unwrap();
    let mut builder = ester.to_builder();
    assert!(
        builder
            .remove_bond_between_atoms(AtomId::new(3), AtomId::new(4))
            .unwrap()
    );
    let mut without_methyl = ester.clone();
    without_methyl.remove_atom_(AtomId::new(4)).unwrap();

    for mut edited in [builder.build().unwrap(), without_methyl] {
        let uncharged = edited.with_uncharged_sites().unwrap();
        assert_eq!(valence(&uncharged, 3), (2, 0));

        let value = edited.with_reionized_sites().unwrap();
        edited.reionize_().unwrap();
        assert_eq!(edited, value);
        assert_eq!(edited.atom(AtomId::new(0)).unwrap().formal_charge(), -1);
        assert_eq!(edited.atom(AtomId::new(3)).unwrap().formal_charge(), 0);
        assert_eq!(valence(&edited, 3), (2, 0));
    }
}

#[test]
fn graph_edits_keep_the_last_assignment_without_marking_it_valid() {
    fn cut_bond(mol: &Molecule) -> Molecule {
        let mut builder = mol.to_builder();
        builder
            .remove_bond_between_atoms(AtomId::new(3), AtomId::new(4))
            .unwrap();
        builder.build().unwrap()
    }
    let initial = raw("CC(=O)OC.[Na]");
    let assigned = initial.with_assigned_valence().unwrap();
    assert!(std::ptr::eq(initial.topology(), assigned.topology()));
    let cut = cut_bond(&assigned);
    assert!(
        cut.atom(AtomId::new(3))
            .unwrap()
            .explicit_valence()
            .is_err()
    );
    #[cfg(feature = "cap-kekulize")]
    assert_eq!(valence(&cut.with_kekulized_bonds().unwrap(), 3), (2, 0));
    assert_eq!(
        cut.with_reionized_sites().unwrap().atoms()[0].formal_charge(),
        -1
    );

    let refreshed = cut.with_assigned_valence().unwrap();
    // A second edit compacts the refreshed O row from index 3 to 2.
    let shifted = refreshed.without_atom(AtomId::new(0)).unwrap();
    assert_eq!(valence(&shifted.with_uncharged_sites().unwrap(), 2), (1, 1));
    for detached in [
        refreshed.to_builder().build().unwrap(),
        #[cfg(feature = "cap-serialization")]
        Molecule::from_transfer_binary(&refreshed.to_transfer_binary().unwrap()).unwrap(),
        refreshed.without_atom(AtomId::new(4)).unwrap(),
    ] {
        assert!(
            detached
                .atom(AtomId::new(3))
                .unwrap()
                .explicit_valence()
                .is_err()
        );
        let charged = detached.with_reionized_sites().unwrap();
        assert_eq!(charged.atoms()[3].formal_charge(), -1);
        assert_eq!(charged.atoms()[0].formal_charge(), 0);
    }
}

#[cfg(all(feature = "cap-hydrogens", feature = "cap-serialization"))]
#[test]
fn selected_add_hs_keeps_untouched_history_across_detach() {
    let mut builder = Molecule::from_smiles("CC").unwrap().to_builder();
    builder
        .remove_bond_between_atoms(0.into(), 1.into())
        .unwrap();
    let mol = builder
        .build()
        .unwrap()
        .with_uncharged_sites()
        .unwrap()
        .with_hydrogens_with_params(&cosmolkit::AddHsParams {
            only_on_atoms: Some(vec![0.into()]),
            ..Default::default()
        })
        .unwrap();
    for output in [
        Molecule::from_transfer_binary(&mol.to_transfer_binary().unwrap()).unwrap(),
        mol.to_builder().build().unwrap(),
        mol,
    ] {
        let charged = output.with_uncharged_sites().unwrap();
        assert_eq!(valence(&charged, 0), (3, 1));
        assert_eq!(valence(&charged, 1), (1, 3));
        assert_eq!(valence(&charged, 2), (1, 0));
    }
}

#[test]
fn neutral_no_implicit_getter_does_not_initialize_the_raw_field() {
    let mut topology = raw("[C]").topology().clone();
    topology.atoms[0].set_source_valence_facts(cosmolkit_model::SourceAtomValenceFacts {
        explicit_valence: 0,
        implicit_valence: -1,
    });
    let mol = Molecule::from_parts(topology, Default::default(), Default::default()).unwrap();
    let once = mol.with_uncharged_sites().unwrap();
    let twice = once.with_uncharged_sites().unwrap();
    for (m, expected_implicit, enabled_h) in [
        (once, -1, 4),
        (twice, -1, 4),
        (
            mol.with_assigned_valence()
                .unwrap()
                .with_uncharged_sites()
                .unwrap(),
            0,
            0,
        ),
    ] {
        assert_eq!(valence(&m, 0), (0, 0));
        let mut topology = m.topology().clone();
        assert_eq!(
            topology.atoms[0].source_valence_facts().implicit_valence,
            expected_implicit
        );
        topology.atoms[0].set_no_implicit(false);
        let enabled = Molecule::from_parts(topology, Default::default(), Default::default())
            .unwrap()
            .with_uncharged_sites()
            .unwrap();
        assert_eq!(valence(&enabled, 0), (0, enabled_h));
    }
}

fn assert_oxygen_error(error: OperationError) {
    assert!(
        matches!(error, OperationError::ChargeStandardization(
        ChargePolicyError::PartialValence(ValenceError::InvalidValence {atom, ..})
    ) if atom == AtomId::new(3)),
        "{error:?}"
    );
}

#[test]
fn failing_reionization_only_exposes_partial_edits_on_the_in_place_receiver() {
    for shared in [false, true] {
        let mut receiver = raw("[Na].C(=O)[OH](C)C");
        let peer = shared.then(|| receiver.clone());

        assert_oxygen_error(receiver.with_reionized_sites().unwrap_err());
        assert_eq!(receiver.atom(AtomId::new(0)).unwrap().formal_charge(), 0);
        assert!(
            receiver
                .atom(AtomId::new(3))
                .unwrap()
                .explicit_valence()
                .is_err()
        );

        assert_oxygen_error(receiver.reionize_().unwrap_err());
        assert_eq!(receiver.atom(AtomId::new(0)).unwrap().formal_charge(), 1);
        let oxygen = receiver.atom(AtomId::new(3)).unwrap();
        assert_eq!(
            (oxygen.formal_charge(), oxygen.explicit_hydrogens()),
            (-1, 0)
        );
        let reached = (0..receiver.num_atoms())
            .map(|i| valence(&receiver, i))
            .collect::<Vec<_>>();
        assert_eq!(reached, [(0, 0), (3, 1), (2, 0), (4, 0), (1, 3), (1, 3)]);

        if let Some(peer) = peer {
            let oxygen = peer.atom(AtomId::new(3)).unwrap();
            assert_eq!(peer.atom(AtomId::new(0)).unwrap().formal_charge(), 0);
            assert_eq!(
                (oxygen.formal_charge(), oxygen.explicit_hydrogens()),
                (0, 1)
            );
            assert!(oxygen.explicit_valence().is_err());
        }
    }
}

#[test]
fn valence_getter_failures_retain_the_prepared_rows_and_completed_edits() {
    for (smiles, reionize) in [("[CH128].[Na].C", true), ("[CH128-].[Na].C", false)] {
        let mut topology = raw(smiles).topology().clone();
        topology.atoms[0].set_no_implicit(false);
        let mut receiver =
            Molecule::from_parts(topology, Default::default(), Default::default()).unwrap();
        let source = receiver.clone();

        let (value_error, in_place_error) = if reionize {
            (
                source.with_reionized_sites().unwrap_err(),
                receiver.reionize_().unwrap_err(),
            )
        } else {
            (
                source.with_uncharged_sites().unwrap_err(),
                receiver.uncharge_().unwrap_err(),
            )
        };
        assert_eq!(in_place_error, value_error);
        match in_place_error {
            OperationError::ChargeStandardization(ChargePolicyError::MatchRule {
                source:
                    cosmolkit_search::SubstructMatchError::QueryContext(
                        cosmolkit_search::QueryMatchContextError::ValencePrecondition {
                            atom: 0,
                            ..
                        },
                    ),
                ..
            }) if reionize => {}
            OperationError::ChargeStandardization(ChargePolicyError::Valence(
                ValenceError::ImplicitValenceCacheNotInitialized { atom },
            )) if !reionize && atom == AtomId::new(0) => {}
            error => panic!("unexpected error for {smiles}: {error:?}"),
        }

        assert!(receiver.atoms()[0].implicit_hydrogens().is_err());
        assert_eq!(valence(&receiver, 2), (0, 4));
        assert_eq!(receiver.atoms()[1].formal_charge(), i8::from(reionize));
        assert_eq!(source.atoms()[1].formal_charge(), 0);
        assert!(source.atoms()[2].explicit_valence().is_err());
    }
}

#[test]
fn rank_failure_keeps_prepared_valence_only_on_the_in_place_receiver() {
    let mut topology = raw("[CH128].[Na+].[Cl-]").topology().clone();
    topology.atoms[0].set_no_implicit(false);
    let mut receiver =
        Molecule::from_parts(topology, Default::default(), Default::default()).unwrap();
    let peer = receiver.clone();

    let error = OperationError::ChargeStandardization(ChargePolicyError::CanonicalRank(
        cosmolkit::CanonicalRankError::PreparedValenceInvalid { atom_index: 0 },
    ));
    assert_eq!(receiver.with_uncharged_sites().unwrap_err(), error);
    assert!(
        receiver
            .atom(AtomId::new(1))
            .unwrap()
            .explicit_valence()
            .is_err()
    );
    assert_eq!(receiver.uncharge_().unwrap_err(), error);

    assert!(
        receiver
            .atom(AtomId::new(0))
            .unwrap()
            .implicit_hydrogens()
            .is_err()
    );
    for index in [1, 2] {
        assert_eq!(valence(&receiver, index), (0, 0));
        assert!(
            peer.atom(AtomId::new(index))
                .unwrap()
                .explicit_valence()
                .is_err()
        );
    }
}

#[cfg(feature = "cap-search")]
#[test]
fn charge_edits_leave_prepared_rings_available_and_raw_rings_unprepared() {
    let smiles = "C1CCC1.CC(=O)[O-].[Na+]";
    let probe = cosmolkit::parse_smarts("[r4]").unwrap();
    for (source, prepared) in [
        (raw(smiles), false),
        (Molecule::from_smiles(smiles).unwrap(), true),
    ] {
        let reference = source.has_substruct_match(&probe);
        if prepared {
            assert_eq!(reference, Ok(true));
        } else {
            assert!(matches!(
                reference,
                Err(cosmolkit::SubstructMatchError::QueryContext(
                    cosmolkit::QueryMatchContextError::RingPrecondition { .. }
                ))
            ));
        }
        for product in [
            source.with_reionized_sites().unwrap(),
            source.with_uncharged_sites().unwrap(),
        ] {
            assert_eq!(product.has_substruct_match(&probe), reference);
        }
    }
}

#[test]
fn uncharging_retains_existing_stereo_labels_and_coordinate_bits() {
    let parsed = Molecule::from_smiles("[O-]C[C@H](O)CO").unwrap();
    let point = [f64::from_bits(0x7ff8_0000_0000_0037), -0.0];
    let mut source = Molecule::from_parts(
        parsed.topology().clone(),
        CoordinateBlock {
            conformers_2d: vec![Conformer2D::new(7, vec![point; parsed.num_atoms()])],
            ..Default::default()
        },
        parsed.properties().clone(),
    )
    .unwrap();
    assert_eq!(
        source
            .atom(AtomId::new(2))
            .unwrap()
            .cip_descriptor()
            .unwrap(),
        Some(CipDescriptor::S)
    );
    source.uncharge_().unwrap();
    assert_eq!(source.atom(AtomId::new(0)).unwrap().formal_charge(), 0);
    assert_eq!(
        source
            .atom(AtomId::new(2))
            .unwrap()
            .cip_descriptor()
            .unwrap(),
        Some(CipDescriptor::S)
    );
    let coords = source.coordinates_2d().unwrap();
    assert!(
        coords
            .iter()
            .all(|xy| xy.map(f64::to_bits) == point.map(f64::to_bits))
    );
}
