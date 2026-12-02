use super::*;
use cosmolkit_core::{
    RingInfo, ValenceAssignment, ValenceModel, assign_valence_with_options_for_topology,
    fast_find_rings,
};
use cosmolkit_smiles::{SmilesParseParams, SmilesRecord, parse_smiles_complete_source};

fn input(s: &str) -> (SmilesRecord, RingInfo, ValenceAssignment) {
    let record = parse_smiles_complete_source(
        s,
        &SmilesParseParams {
            remove_hs: false,
            ..Default::default()
        },
    )
    .unwrap();
    let valence =
        assign_valence_with_options_for_topology(&record.topology, ValenceModel::RdkitLike, false)
            .unwrap();
    let rings = fast_find_rings(&record.topology).unwrap();
    (record, rings, valence)
}

fn subset(indices: &[usize]) -> FragmentRetention {
    FragmentRetention::Subset(indices.iter().map(|&i| AtomId::new(i)).collect())
}

fn choose(policy: LargestFragmentChooser, s: &str) -> FragmentRetention {
    let (m, r, v) = input(s);
    policy
        .select(
            &m.topology,
            &m.coordinates,
            &m.properties,
            Some(&r),
            Some(&v),
        )
        .unwrap()
}

#[test]
fn chooses_by_count_carbon_weight_and_canonical_ties() {
    let default = LargestFragmentChooser::default();
    let heavy = LargestFragmentChooser {
        count_heavy_atoms_only: true,
        ..default
    };
    let weight = LargestFragmentChooser {
        use_atom_count: false,
        ..default
    };
    assert_eq!(choose(default, "C[NH3+].CC(=O)[O-]"), subset(&[0, 1]));
    assert_eq!(choose(heavy, "C[NH3+].CC(=O)[O-]"), subset(&[2, 3, 4, 5]));
    assert_eq!(
        choose(heavy, "[H]C([H])([H])[H].CO"),
        subset(&[0, 1, 2, 3, 4])
    );
    assert_eq!(choose(weight, "C.[I-]"), subset(&[1]));
    assert_eq!(
        choose(
            LargestFragmentChooser {
                prefer_organic: true,
                ..weight
            },
            "[I-].C"
        ),
        subset(&[1])
    );
    assert_eq!(choose(default, "[13CH4].[12CH4]"), subset(&[0]));
    assert_eq!(choose(default, "COC.CCO"), subset(&[3, 4, 5]));
    assert_eq!(choose(default, "C1.CC.C1"), subset(&[1, 2]));
}

#[test]
fn chooser_leaves_single_component_without_accessing_hydrogen_counts() {
    let raw = |smiles| {
        parse_smiles_complete_source(
            smiles,
            &SmilesParseParams {
                sanitize: false,
                remove_hs: false,
                ..Default::default()
            },
        )
        .unwrap()
    };
    for s in ["", "C"] {
        let m = raw(s);
        assert_eq!(
            LargestFragmentChooser::default()
                .select(&m.topology, &m.coordinates, &m.properties, None, None)
                .unwrap(),
            FragmentRetention::All
        );
    }
    let m = raw("C.C");
    assert!(matches!(
        LargestFragmentChooser::default().select(
            &m.topology,
            &m.coordinates,
            &m.properties,
            None,
            None
        ),
        Err(FragmentPolicyError::HydrogenCount(
            cosmolkit_core::ValenceError::ImplicitValenceCacheNotInitialized { .. }
        ))
    ));
}

fn rules(
    rows: &[(&str, &str)],
    leave_last: bool,
    skip: bool,
) -> Result<FragmentRemover, FragmentPolicyError> {
    FragmentRemover::from_rules(
        &rows
            .iter()
            .map(|(n, q)| (n.to_string(), q.to_string()))
            .collect::<Vec<_>>(),
        leave_last,
        skip,
        false,
    )
}

fn remove(remover: &FragmentRemover, s: &str) -> Result<FragmentRetention, FragmentPolicyError> {
    let (m, r, v) = input(s);
    remover.select(
        &m.topology,
        &m.coordinates,
        &m.properties,
        Some(&r),
        Some(&v),
    )
}

#[test]
fn removes_whole_matches_in_catalog_order() {
    let ions = [("sodium", "[Na+]"), ("chloride", "[Cl-]")];
    let s = "[Na+].[Cl-].[Cl-]";
    for (leave, skip, expected) in [
        (true, false, subset(&[1, 2])),
        (false, false, subset(&[])),
        (true, true, FragmentRetention::All),
        (false, true, FragmentRetention::All),
    ] {
        let rm = rules(&ions, leave, skip).unwrap();
        assert_eq!(remove(&rm, s).unwrap(), expected);
        assert_eq!(remove(&rm, "[Na+].CC.[Cl-]").unwrap(), subset(&[1, 2]));
    }
    let reversed = rules(&[ions[1], ions[0]], true, false).unwrap();
    assert_eq!(remove(&reversed, s).unwrap(), subset(&[0]));
    let custom = rules(&[("propane", "CCC")], false, false).unwrap();
    assert_eq!(
        remove(&custom, "C1CC1.CCC.CCCC").unwrap(),
        subset(&[0, 1, 2, 6, 7, 8, 9])
    );
}

#[test]
fn matches_with_unsanitized_component_facts() {
    let ring_rule = rules(&[("cyclic", "[R]1[R][R]1")], false, false).unwrap();
    assert_eq!(remove(&ring_rule, "C1CC1").unwrap(), subset(&[]));
    assert!(matches!(
        remove(&ring_rule, "C1CC1.CCC"),
        Err(FragmentPolicyError::MatchRule { index: 0, .. })
    ));
    let h_rule = rules(&[("ethane", "[CH3][CH3]")], false, false).unwrap();
    assert_eq!(remove(&h_rule, "CC.CN").unwrap(), subset(&[2, 3]));
}

#[test]
fn custom_ring_preparation_respects_late_match_errors_and_ring_size() {
    use cosmolkit_search::{QueryMatchContextError, SubstructMatchError};

    for (molecule, smarts, remaining) in [
        ("CN.O", "[#6,R]~*", 2),
        ("C1CCCCC1.O", "[r6]1~*~*~*~*~*~1", 6),
    ] {
        let rows = [("ring rule".to_owned(), smarts.to_owned())];
        let ordinary = FragmentRemover::from_rules(&rows, true, false, false).unwrap();
        let prepared = FragmentRemover::from_rules(&rows, true, false, true).unwrap();
        assert!(matches!(
            remove(&ordinary, molecule),
            Err(FragmentPolicyError::MatchRule {
                index: 0,
                name,
                source: SubstructMatchError::QueryContext(QueryMatchContextError::RingPrecondition { .. })
            }) if name == "ring rule"
        ));
        assert_eq!(remove(&prepared, molecule).unwrap(), subset(&[remaining]));
    }
}

#[test]
fn ring_preparation_leaves_other_chemistry_unprepared() {
    use cosmolkit_search::{QueryMatchContextError, SubstructMatchError};

    let raw = |s| {
        parse_smiles_complete_source(
            s,
            &SmilesParseParams {
                sanitize: false,
                remove_hs: false,
                ..Default::default()
            },
        )
        .unwrap()
    };
    let evaluate = |m: &SmilesRecord, smarts: &str| {
        FragmentRemover::from_rules(&[("ring-aware".into(), smarts.into())], true, false, true)
            .unwrap()
            .select(&m.topology, &m.coordinates, &m.properties, None, None)
    };

    let mixture = raw("C1CCCCC1.C(F)(F)(F)(F)F");
    assert_eq!(
        evaluate(&mixture, "[r6]1~*~*~*~*~*~1").unwrap(),
        subset(&[6, 7, 8, 9, 10, 11]),
    );
    assert!(matches!(
        evaluate(&raw("CN.O"), "[CH3]~*"),
        Err(FragmentPolicyError::MatchRule {
            source: SubstructMatchError::QueryContext(
                QueryMatchContextError::ValencePrecondition { .. }
            ),
            ..
        })
    ));
}

#[test]
fn builtin_and_empty_catalog_have_different_removal_behavior() {
    let std = FragmentRemover::try_default().unwrap();
    assert_eq!(remove(&std, "[Na+].[Cl-].[Cl-]").unwrap(), subset(&[0]));
    assert_eq!(
        remove(&std, "CCOC(=O)c1ccccc1.CCOc1ccccc1.[Cl-]").unwrap(),
        subset(&(0..20).collect::<Vec<_>>())
    );
    assert_eq!(remove(&std, "").unwrap(), FragmentRetention::All);
    let empty = rules(&[], true, false).unwrap();
    assert_eq!(
        remove(&empty, "[Na+].[Cl-]").unwrap(),
        FragmentRetention::All
    );

    let invalid = rules(&[("valid", "[Na+]"), ("bad", "[")], true, false).unwrap_err();
    assert!(matches!(invalid, FragmentPolicyError::ParseRule {index:1,name,..} if name=="bad"));
}
