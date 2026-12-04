use super::*;
use cosmolkit_core::{ValenceError, cached_explicit_valence, implicit_hydrogen_count_from_cache};
use cosmolkit_model::AtomId;
use cosmolkit_smiles::{SmilesParseParams, SmilesRecord, parse_smiles_complete_source};

fn raw(smiles: &str) -> SmilesRecord {
    parse_smiles_complete_source(
        smiles,
        &SmilesParseParams {
            sanitize: false,
            remove_hs: false,
            ..Default::default()
        },
    )
    .unwrap()
}

fn charges(record: &SmilesRecord) -> Vec<i8> {
    record
        .topology
        .atoms
        .iter()
        .map(|a| a.formal_charge())
        .collect()
}

fn reionize_raw(mut record: SmilesRecord) -> SmilesRecord {
    reionize(&mut record.topology, &record.coordinates, None, &mut None).unwrap();
    record
}

fn uncharge_raw(mut record: SmilesRecord, params: UnchargerParams) -> SmilesRecord {
    uncharge(
        &mut record.topology,
        &record.coordinates,
        None,
        &mut None,
        &params,
    )
    .unwrap();
    record
}

#[test]
fn reionizer_recomputes_competing_matches_on_the_whole_graph() {
    // Two acetate acceptors and two sulfonic donors: a single initial match
    // snapshot would not find the second transfer.
    let products = reionize_raw(raw("CS(=O)(=O)O.CS(=O)(=O)O.CC(=O)[O-].CC(=O)[O-]"));
    assert_eq!(
        charges(&products),
        [0, 0, 0, 0, -1, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0]
    );
    assert_eq!(products.topology.atoms[13].explicit_hydrogens(), 1);
    assert_eq!(products.topology.atoms[17].explicit_hydrogens(), 1);
}

#[test]
fn reionizer_breaks_acid_ties_in_source_match_order() {
    let first_acetate = reionize_raw(raw("[Na].CC(=O)O.CCC(=O)O"));
    let first_propionate = reionize_raw(raw("[Na].CCC(=O)O.CC(=O)O"));
    assert_eq!(charges(&first_acetate), [1, 0, 0, 0, -1, 0, 0, 0, 0, 0]);
    assert_eq!(charges(&first_propionate), [1, 0, 0, 0, 0, -1, 0, 0, 0, 0]);
}

#[test]
fn cache_refresh_preserves_source_values_on_unedited_atoms() {
    let mut record = raw("CC.CC(=O)[O-]");
    // The isolated source carbon retains its cached single bond and 3 Hs.
    let mut valence = None;
    let mut edit = record.topology.begin_batch_edit().unwrap();
    edit.remove_bond(cosmolkit_model::BondId::new(0)).unwrap();
    record.topology = edit.finish().unwrap().0;
    for (atom, (explicit, implicit)) in
        record
            .topology
            .atoms
            .iter_mut()
            .zip([(1, 3), (1, 3), (1, 3), (4, 0), (2, 0), (1, 0)])
    {
        atom.set_source_valence_facts(cosmolkit_model::SourceAtomValenceFacts {
            explicit_valence: explicit,
            implicit_valence: implicit,
        });
    }

    uncharge(
        &mut record.topology,
        &record.coordinates,
        None,
        &mut valence,
        &UnchargerParams::default(),
    )
    .unwrap();
    let valence = valence.unwrap();
    assert_eq!(valence.explicit_valence[0], 1);
    assert_eq!(valence.implicit_hydrogens[0], 3);
    assert_eq!(valence.explicit_valence[5], 2);
    assert_eq!(record.topology.atoms[5].formal_charge(), 0);
}

#[test]
fn strict_donor_error_leaves_the_reached_detached_state() {
    let mut record = raw("[Na].C(=O)[OH](C)C");
    let mut valence = None;
    let error = reionize(
        &mut record.topology,
        &record.coordinates,
        None,
        &mut valence,
    )
    .unwrap_err();
    assert!(
        matches!(error, ChargePolicyError::PartialValence(ValenceError::InvalidValence { atom, .. }) if atom == AtomId::new(3))
    );
    assert!(error.has_partial_state());
    assert_eq!(charges(&record), [1, 0, 0, -1, 0, 0]);
    let donor = &record.topology.atoms[3];
    assert_eq!(donor.explicit_hydrogens(), 0);
    assert_eq!(cached_explicit_valence(donor, valence.as_ref()), Ok(4));
}

#[test]
fn strict_acceptor_error_keeps_the_completed_donor_edit_and_reached_acceptor() {
    let mut record = raw("CS(=O)(=O)O.C(=O)[O-](C)C");
    let mut valence = None;
    let error = reionize(
        &mut record.topology,
        &record.coordinates,
        None,
        &mut valence,
    )
    .unwrap_err();
    assert!(
        matches!(error, ChargePolicyError::PartialValence(ValenceError::InvalidValence { atom, .. }) if atom == AtomId::new(7))
    );
    assert!(error.has_partial_state());
    let donor = &record.topology.atoms[4];
    let acceptor = &record.topology.atoms[7];
    assert_eq!((donor.formal_charge(), acceptor.formal_charge()), (-1, 0));
    assert_eq!(
        (donor.explicit_hydrogens(), acceptor.explicit_hydrogens()),
        (0, 1)
    );
    assert_eq!(cached_explicit_valence(donor, valence.as_ref()), Ok(1));
    assert_eq!(cached_explicit_valence(acceptor, valence.as_ref()), Ok(3));
}

#[test]
fn invalid_topology_during_preparation_has_no_partial_valence() {
    let mut record = raw("CC");
    record.topology.atoms[1] = record.topology.atoms[1].clone().with_id(AtomId::new(2));
    let mut valence = None;
    let error = reionize(
        &mut record.topology,
        &record.coordinates,
        None,
        &mut valence,
    )
    .unwrap_err();
    assert!(matches!(
        error,
        ChargePolicyError::Valence(ValenceError::AtomOutOfRange { .. })
    ));
    assert!(!error.has_partial_state());
    assert!(valence.is_none());
}

#[test]
fn reionizer_uses_the_bond_contribution_at_each_carbon() {
    use cosmolkit_types::BondOrder::*;

    for (order, expected) in [
        (Single, [1, -1, 0]),
        (Other, [1, 0, 0]),
        (ThreeCenter, [1, 0, 0]),
        (DativeLeft, [1, -1, 0]),
        (DativeRight, [1, -1, 0]),
        (Dative, [1, 0, -1]),
        (DativeOne, [1, 0, -1]),
    ] {
        let mut record = raw("[Na].CC");
        record.topology.bonds[0].set_order(order);
        assert_eq!(charges(&reionize_raw(record)), expected, "{order:?}");
    }
}

#[test]
fn uncharger_rank_uses_hydrogen_counts_even_when_explicit_valence_overflows() {
    for h in [127, 128] {
        for canonical_order in [false, true] {
            let mut product = raw(&format!("[CH{h}].[Na+].[Cl-]"));
            let mut valence = None;
            uncharge(
                &mut product.topology,
                &product.coordinates,
                None,
                &mut valence,
                &UnchargerParams {
                    canonical_order,
                    ..Default::default()
                },
            )
            .unwrap();

            let carbon = &product.topology.atoms[0];
            assert_eq!(charges(&product), [0, 1, -1]);
            assert_eq!(carbon.explicit_hydrogens(), h);
            assert_eq!(
                implicit_hydrogen_count_from_cache(carbon, valence.as_ref()),
                Ok(0)
            );
            assert_eq!(
                cached_explicit_valence(carbon, valence.as_ref()),
                if h == 127 {
                    Ok(127)
                } else {
                    Err(ValenceError::ExplicitValenceCacheNotInitialized { atom: carbon.id() })
                }
            );
        }
    }
}

#[test]
fn uncharger_rank_reports_unreadable_implicit_hydrogens() {
    let mut record = raw("[CH128].[Na+].[Cl-]");
    record.topology.atoms[0].set_no_implicit(false);
    assert_eq!(
        charges(&uncharge_raw(
            record.clone(),
            UnchargerParams {
                canonical_order: false,
                ..Default::default()
            }
        )),
        [0, 1, -1],
    );

    let mut valence = None;
    let error = uncharge(
        &mut record.topology,
        &record.coordinates,
        None,
        &mut valence,
        &UnchargerParams::default(),
    )
    .unwrap_err();
    assert!(matches!(
        error,
        ChargePolicyError::CanonicalRank(
            cosmolkit_core::CanonicalRankError::PreparedValenceInvalid { atom_index: 0 }
        )
    ));
    assert_eq!(charges(&record), [0, 1, -1]);
    let valence = valence.as_ref();
    let carbon = &record.topology.atoms[0];
    assert_eq!(
        implicit_hydrogen_count_from_cache(carbon, valence),
        Err(ValenceError::ImplicitValenceCacheNotInitialized { atom: carbon.id() })
    );
    for atom in &record.topology.atoms[1..] {
        assert_eq!(cached_explicit_valence(atom, valence), Ok(0));
    }
}

#[test]
fn uncharger_uses_canonical_order_for_anions_and_match_order_for_cations() {
    let s = "[Na+].CCC(=O)[O-].CC(=O)[O-]";
    let canonical = uncharge_raw(raw(s), UnchargerParams::default());
    let input_order = uncharge_raw(
        raw(s),
        UnchargerParams {
            canonical_order: false,
            ..Default::default()
        },
    );
    assert_eq!((charges(&canonical)[5], charges(&canonical)[9]), (-1, 0));
    assert_eq!(
        (charges(&input_order)[5], charges(&input_order)[9]),
        (0, -1)
    );

    let s = "[NH3+]CC.[NH3+]CCC.F[B-](F)(F)F";
    let cations = uncharge_raw(raw(s), UnchargerParams::default());
    assert_eq!((charges(&cations)[0], charges(&cations)[3]), (0, 1));
}

#[test]
fn uncharger_preserves_its_signed_budget_and_protonation_constraint() {
    let s = "C[N+](C)(C)C.C[N+](C)(C)C.CC(=O)[O-]";
    let products = uncharge_raw(raw(s), UnchargerParams::default());
    assert_eq!(
        charges(&products).into_iter().map(i32::from).sum::<i32>(),
        2
    );

    let s = "[CH3+].[2H][N+](C)(C)C";
    let with_hydride = uncharge_raw(raw(s), UnchargerParams::default());
    assert_eq!(with_hydride.topology.atoms[0].explicit_hydrogens(), 4);
    let protons_only = uncharge_raw(
        raw(s),
        UnchargerParams {
            protonation_only: true,
            ..Default::default()
        },
    );
    assert_eq!(
        with_hydride.topology.atoms.len(),
        protons_only.topology.atoms.len()
    );
    assert_eq!(charges(&with_hydride)[0..3], [0, 0, 1]);
    assert_eq!(charges(&protons_only)[0..3], [1, 0, 1]);
}

#[test]
fn proton_transfer_moves_counted_hydrogen_from_the_donor() {
    let product = reionize_raw(raw("CS(=O)(=O)[OH].CC(=O)[O-]"));
    assert_eq!(charges(&product), [0, 0, 0, 0, -1, 0, 0, 0, 0]);
    assert_eq!(product.topology.atoms[4].explicit_hydrogens(), 0);
    assert_eq!(product.topology.atoms[8].explicit_hydrogens(), 1);
}

#[test]
fn forcing_nitrate_to_neutrality_keeps_its_internal_charge_separation() {
    for force in [false, true] {
        let params = UnchargerParams {
            force,
            ..Default::default()
        };
        let product = uncharge_raw(raw("[O-][N+](=O)[O-]"), params);
        assert_eq!(charges(&product), [-1, 1, 0, 0]);
        assert_eq!(product.topology.atoms[0].explicit_hydrogens(), 0);
        assert_eq!(product.topology.atoms[3].explicit_hydrogens(), 1);
    }
}

#[test]
fn builtin_correction_and_anion_matching_use_the_reference_match_limit() {
    let salt = std::iter::repeat_n("[Na]", 1001)
        .collect::<Vec<_>>()
        .join(".");
    let reionized = reionize_raw(raw(&salt));
    assert!(
        reionized.topology.atoms[..1000]
            .iter()
            .all(|a| a.formal_charge() == 1)
    );
    assert_eq!(reionized.topology.atoms[1000].formal_charge(), 0);

    let salt = std::iter::repeat_n("[Cl-]", 1001)
        .collect::<Vec<_>>()
        .join(".");
    let uncharged = uncharge_raw(raw(&salt), UnchargerParams::default());
    assert!(
        uncharged.topology.atoms[..1000]
            .iter()
            .all(|a| a.formal_charge() == 0)
    );
    assert_eq!(uncharged.topology.atoms[1000].formal_charge(), -1);
}
