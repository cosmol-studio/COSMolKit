//! Small behavior regressions. The supplier examples use RDKit 2026.09.3
//! (x86-64, Boost 1.85); fixed-H expectations follow local conservation rules.

use crate::fixed_h::Policy::{RdkitLike, RmgLike};
use crate::{Error, ResonanceMethod, ResonanceParams, ResonancePlan, fixed_h, rdkit};
use BondOrder::{Double, Single};
use cosmolkit_core as ck;
use cosmolkit_model::{BondOrder, TopologyBlock};

fn molecule(smiles: &str) -> TopologyBlock {
    cosmolkit_smiles::parse_smiles_complete_source(smiles, &Default::default())
        .unwrap()
        .topology
}

fn charges(graph: &TopologyBlock) -> Vec<i8> {
    graph.atoms.iter().map(|a| a.formal_charge()).collect()
}

fn orders(graph: &TopologyBlock) -> Vec<BondOrder> {
    graph.bonds.iter().map(|b| b.order()).collect()
}

fn all_placements(policy: fixed_h::Policy) -> fixed_h::Options {
    fixed_h::Options {
        policy,
        kekule_all: true,
    }
}

fn capped(max_structures: u32) -> ResonanceParams {
    ResonanceParams {
        max_structures,
        ..Default::default()
    }
}

#[test]
fn benzene_witness_identity_depends_on_the_enumerator() {
    let input = molecule("c1ccccc1");
    let canonical = rdkit::enumerate(&input, Default::default()).unwrap();
    let all = rdkit::enumerate(
        &input,
        ResonanceParams {
            kekule_all: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(canonical.len(), 1);
    assert_eq!(all.len(), 2);
    assert_eq!(
        orders(&all.get(0).unwrap()),
        [Double, Single, Double, Single, Double, Single]
    );
    let second = all.get(1).unwrap();
    assert_eq!(
        orders(&second),
        [Single, Double, Single, Double, Single, Double]
    );
    assert_eq!(canonical.get(0).unwrap(), second);
    assert!(second.bonds.iter().all(|b| b.is_aromatic()));
    assert!(second.atoms.iter().all(|a| a.explicit_hydrogens() == 1));
    for policy in [RdkitLike, RmgLike] {
        let default = fixed_h::enumerate(&input, policy).unwrap();
        assert_eq!(default.formal_count(), 1);
        assert_eq!(orders(&default.get(0).unwrap()), [BondOrder::Aromatic; 6]);
        assert!(matches!(default.get(1), Err(Error::Index(1))));

        let fixed = fixed_h::enumerate(&input, all_placements(policy)).unwrap();
        assert_eq!(fixed.formal_count(), 2);
        let drawings = [fixed.get(0).unwrap(), fixed.get(1).unwrap()];
        for drawing in &drawings {
            assert!(drawing.bonds.iter().all(|b| b.is_aromatic()));
            let projected = fixed_h::enumerate(drawing, policy).unwrap();
            assert_eq!(projected.formal_count(), 1);
            assert_eq!(orders(&projected.get(0).unwrap()), orders(&input));
        }
        assert_ne!(orders(&drawings[0]), orders(&drawings[1]));
        assert!(drawings.iter().any(|g| orders(g) == orders(&second)));
        assert!(
            drawings
                .iter()
                .any(|g| orders(g) == orders(&all.get(0).unwrap()))
        );
    }
    assert_eq!(orders(&input), [BondOrder::Aromatic; 6]);
}

#[test]
fn projection_uses_candidate_aromaticity_and_preserves_localized_orders() {
    use std::collections::HashSet;

    // Cyclobutadiene has two nonaromatic placements at equal atom states.
    // The last two systems gain and lose aromatic bonds, respectively.
    for (smiles, policy, count) in [
        ("C1=CC=C1", RdkitLike, 2),
        ("C1=CC=C1", RmgLike, 2),
        ("[CH2]c1ccccc1", RmgLike, 4),
        ("O=[N+]([O-])c1ccc(C=C2C=CN(CCO)C=C2)cc1", RdkitLike, 3),
        ("NN=c1c2ccccc2c2ccc3c4ccccc4c(=NN)c3c12", RmgLike, 5),
    ] {
        let input = molecule(smiles);
        let full = fixed_h::enumerate(&input, all_placements(policy)).unwrap();
        let default = fixed_h::enumerate(&input, policy).unwrap();
        let drawing = |g: TopologyBlock, project: bool| {
            let atoms = g
                .atoms
                .iter()
                .map(|a| (a.formal_charge(), a.radical_electrons()))
                .collect::<Vec<_>>();
            let bonds = g
                .bonds
                .iter()
                .map(|b| {
                    if project && b.is_aromatic() && matches!(b.order(), Single | Double) {
                        BondOrder::Aromatic
                    } else {
                        b.order()
                    }
                })
                .collect::<Vec<_>>();
            (atoms, bonds)
        };
        let expected = (0..full.formal_count())
            .map(|i| drawing(full.get(i).unwrap(), true))
            .collect::<HashSet<_>>();
        assert_eq!(expected.len(), count, "{smiles}");
        assert_eq!(default.formal_count(), count, "{smiles}");
        let actual = (0..count)
            .map(|i| drawing(default.get(i).unwrap(), false))
            .collect::<HashSet<_>>();
        assert_eq!(actual, expected, "{smiles}");
    }
}

#[test]
fn shared_ring_placements_collapse_before_the_product_can_overflow() {
    // Selenium separates the mobile regions but the macrocycle connects
    // their ring systems. Only the phenoxide end changes donor states.
    let n = usize::BITS as usize;
    let input = molecule(&format!("[Se]1c2cc([O-])ccc2{}1", "[Se]c2ccccc2".repeat(n)));
    let family = fixed_h::enumerate(&input, RmgLike).unwrap();
    assert_eq!(family.formal_count(), 4);
    let mut states = (0..family.formal_count())
        .map(|i| charges(&family.get(i).unwrap()))
        .collect::<Vec<_>>();
    states.sort();
    states.dedup();
    assert_eq!(states.len(), 4);
    assert!(matches!(
        fixed_h::enumerate(&input, all_placements(RmgLike)),
        Err(Error::Range(_))
    ));
    let plan = ResonancePlan::prepare(
        input.into(),
        &ResonanceParams {
            method: ResonanceMethod::RmgLike,
            kekule_all: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!((plan.len(), plan.truncated()), (1000, Some(true)));
    assert!(plan.get(999).unwrap().is_some());
}

#[test]
fn equivalent_ring_matchings_do_not_merge_distinct_nitro_charges() {
    let input = molecule("[O-][N+](=O)c1ccc([N+](=O)[O-])cc1");
    let default = rdkit::enumerate(&input, Default::default()).unwrap();
    let all = rdkit::enumerate(
        &input,
        ResonanceParams {
            kekule_all: true,
            ..Default::default()
        },
    )
    .unwrap();
    let fixed = fixed_h::enumerate(&input, all_placements(RdkitLike)).unwrap();
    assert_eq!(default.len(), 4);
    assert_eq!(all.len(), 8);
    assert_eq!(fixed.formal_count(), 8);

    let mut expected = Vec::new();
    for (i, [left, right]) in [[0, 8], [0, 9], [2, 8], [2, 9]].into_iter().enumerate() {
        let mut q = vec![0; 12];
        q[1] = 1;
        q[7] = 1;
        q[left] = -1;
        q[right] = -1;
        assert_eq!(charges(&default.get(i).unwrap()), q);
        let first = all.get(2 * i).unwrap();
        let second = all.get(2 * i + 1).unwrap();
        assert_eq!(charges(&first), q);
        assert_eq!(charges(&second), q);
        assert_ne!(first.bonds[3].order(), second.bonds[3].order());
        expected.extend([q.clone(), q]);
    }
    let mut actual: Vec<_> = (0..fixed.formal_count())
        .map(|i| charges(&fixed.get(i).unwrap()))
        .collect();
    actual.sort();
    expected.sort();
    assert_eq!(actual, expected);
    expected.dedup();
    for policy in [RdkitLike, RmgLike] {
        let projected = fixed_h::enumerate(&input, policy).unwrap();
        let mut actual: Vec<_> = (0..projected.formal_count())
            .map(|i| charges(&projected.get(i).unwrap()))
            .collect();
        actual.sort();
        assert_eq!(actual, expected);
    }
}

#[test]
fn amidine_linked_rings_keep_every_neutral_kekule_placement() {
    let input = molecule(&format!("CN=C(N){}C", "c1ccc(cc1)N=C(N)".repeat(6)));
    let supplier = rdkit::enumerate(
        &input,
        ResonanceParams {
            kekule_all: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(supplier.len(), 64);

    // The first C-C bond in each ring distinguishes its two placements.
    let markers = [4, 13, 22, 31, 40, 49].map(|start| {
        input
            .bonds
            .iter()
            .position(|b| b.begin().index() == start && b.end().index() == start + 1)
            .unwrap()
    });
    let mut seen = std::collections::HashSet::new();
    for i in 0..supplier.len() {
        let form = supplier.get(i).unwrap();
        assert!(form.atoms.iter().all(|a| a.formal_charge() == 0));
        let placement = markers.map(|j| form.bonds[j].order());
        assert!(placement.iter().all(|b| matches!(b, Single | Double)));
        assert!(seen.insert(placement));
        if i == 0 {
            assert_eq!(placement, [Double; 6]);
        } else if i == supplier.len() - 1 {
            assert_eq!(placement, [Single; 6]);
        }
    }
}

#[test]
fn shared_branches_keep_every_combination_of_four_nitro_groups() {
    let input = molecule(&format!(
        "[O-][N+](=O){}",
        "c1ccc([N+]([O-])=O)cc1".repeat(3)
    ));
    let mut expected = vec![charges(&input)];
    for [left, right] in [[0, 2], [8, 9], [17, 18], [26, 27]] {
        for i in 0..expected.len() {
            let mut alternate = expected[i].clone();
            alternate.swap(left, right);
            expected.push(alternate);
        }
    }
    expected.sort_unstable();

    let supplier = rdkit::enumerate(&input, Default::default()).unwrap();
    let fixed = fixed_h::enumerate(&input, all_placements(RdkitLike)).unwrap();
    let mut compatible = (0..supplier.len())
        .map(|i| charges(&supplier.get(i).unwrap()))
        .collect::<Vec<_>>();
    compatible.sort_unstable();
    assert_eq!(compatible, expected);
    // Three rings independently admit two Kekulé placements each.
    let mut native = (0..fixed.formal_count())
        .map(|i| charges(&fixed.get(i).unwrap()))
        .collect::<Vec<_>>();
    native.sort_unstable();
    assert_eq!(
        native,
        expected
            .into_iter()
            .flat_map(|q| std::iter::repeat_n(q, 8))
            .collect::<Vec<_>>()
    );
}

#[test]
fn stopping_before_the_supplier_purge_is_not_prefix_truncation() {
    let input = molecule("O=CO");
    let full = rdkit::enumerate(&input, Default::default()).unwrap();
    let limited = rdkit::enumerate(&input, capped(2)).unwrap();

    assert_eq!(full.len(), 1);
    assert_eq!(limited.len(), 2);
    assert_eq!(full.get(0).unwrap(), limited.get(0).unwrap());
    let second = limited.get(1).unwrap();
    assert_eq!(charges(&second), [-1, 0, 1]);
    assert_eq!(orders(&second), [Single, Double]);
}

#[test]
fn unconstrained_cations_enable_separated_amide_charges() {
    let input = molecule("CC(=O)NC");
    let options = ResonanceParams {
        unconstrained_cations: Some(true),
        ..Default::default()
    };
    let forms = rdkit::enumerate(&input, options).unwrap();
    assert_eq!(forms.len(), 2);
    assert_eq!(charges(&forms.get(0).unwrap()), [0; 5]);
    let second = forms.get(1).unwrap();
    assert_eq!(charges(&second), [0, 0, -1, 1, 0]);
    assert_eq!(orders(&second), [Single, Single, Double, Single]);
}

#[test]
fn tied_groups_rank_by_width_and_trim_mid_layer() {
    let input = molecule("[O-]C(=O)C.[O-]C(=O)C");
    let forms = rdkit::enumerate(&input, Default::default()).unwrap();
    assert_eq!(forms.len(), 4);
    for (i, [a, b]) in [[0, 4], [0, 6], [2, 4], [2, 6]].into_iter().enumerate() {
        let mut expected = [0; 8];
        expected[a] = -1;
        expected[b] = -1;
        assert_eq!(charges(&forms.get(i).unwrap()), expected);
    }

    let limited = rdkit::enumerate(&input, capped(2)).unwrap();
    assert_eq!(limited.len(), 2);
    assert!(matches!(limited.get(0), Err(Error::EmptyDepth)));
    assert!(matches!(limited.get(1), Err(Error::EmptyDepth)));
    assert!(matches!(limited.get(2), Err(Error::Index(2))));
    assert!(rdkit::enumerate(&input, capped(0)).unwrap().is_empty());
    assert!(
        rdkit::enumerate(&molecule("CC"), capped(1))
            .unwrap()
            .get(0)
            .is_ok()
    );
}

#[test]
fn computed_atom_properties_are_cleared_only_on_materialized_copies() {
    let mut input = molecule("[O-]C=O");
    input.atoms[0].set_prop("note", 17i32).unwrap();
    input.atoms[0].set_computed_prop("cached", 23i32).unwrap();
    let fixed = fixed_h::enumerate(&input, RdkitLike).unwrap();
    let compatible = rdkit::enumerate(&input, Default::default()).unwrap();
    assert_eq!((fixed.formal_count(), compatible.len()), (2, 2));
    let seed = (0..2).find(|&i| fixed.get(i).unwrap() == input).unwrap();
    for drawing in [fixed.get(1 - seed), compatible.get(0), compatible.get(1)] {
        let copy = drawing.unwrap();
        assert_eq!(copy.atoms[0].prop("note"), input.atoms[0].prop("note"));
        assert!(copy.atoms[0].prop("cached").is_none());
    }
    assert!(input.atoms[0].prop("cached").is_some());

    let mut bad_bond = input.clone();
    bad_bond.bonds[0].set_prop("__computedProps", 1i32).unwrap();
    let plan = ResonancePlan::prepare(bad_bond.into(), &Default::default()).unwrap();
    assert!(matches!(
        plan.get(0),
        Err(Error::Sanitize(ck::SanitizeError::BondProperty(_)))
    ));

    input.atoms[1].set_prop("__computedProps", 1i32).unwrap();
    let fixed = fixed_h::enumerate(&input, RdkitLike).unwrap();
    assert!(matches!(
        fixed.get(1 - seed),
        Err(Error::Sanitize(ck::SanitizeError::AtomProperty(_)))
    ));
    assert_eq!(fixed.get(seed).unwrap(), input);
    let compatible = rdkit::enumerate(&input, Default::default()).unwrap();
    assert!(matches!(compatible.get(0), Err(Error::Properties(_))));
}

#[test]
fn invalid_valence_is_a_slot_error_not_a_family_error() {
    let input = molecule("CCOC(=O)CNC1=[NH+]N=[S@](=O)(c2c1cccc2)O");
    let forms = rdkit::enumerate(&input, Default::default()).unwrap();
    assert_eq!(forms.len(), 2);
    assert!(matches!(forms.get(1), Err(Error::Valence(_))));
    assert_eq!(charges(&forms.get(0).unwrap()), charges(&input));
}

#[test]
fn fixed_h_does_not_cancel_opposite_charges_between_regions() {
    let input = molecule("[O-]C=O.[CH2+]C=C");
    let supplier = rdkit::enumerate(&input, Default::default()).unwrap();
    assert_eq!(supplier.len(), 2);
    for policy in [RdkitLike, RmgLike] {
        let fixed = fixed_h::enumerate(&input, policy).unwrap();
        assert_eq!(fixed.formal_count(), 4);
        let mut placements = Vec::new();
        for i in 0..fixed.formal_count() {
            let q = charges(&fixed.get(i).unwrap());
            assert_eq!(q[..3].iter().sum::<i8>(), -1);
            assert_eq!(q[3..].iter().sum::<i8>(), 1);
            placements.push(q);
        }
        placements.sort();
        placements.dedup();
        assert_eq!(placements.len(), 4);
    }
}

#[test]
fn rdkit_like_applies_the_same_constraints_to_the_input_and_its_alternatives() {
    for smiles in ["NC=O", "[NH2+]=C[O-]"] {
        let input = molecule(smiles);
        let family = fixed_h::enumerate(&input, RdkitLike).unwrap();
        assert_eq!(family.formal_count(), 1);
        let only = family.get(0).unwrap();
        assert_eq!(charges(&only), [0; 3]);
        assert_eq!(orders(&only), [Single, Double]);
        assert!(matches!(family.get(1), Err(Error::Index(1))));
    }
}

#[test]
fn fixed_radicals_and_nonconjugated_expanded_shells_do_not_move() {
    for smiles in ["[CH2]C=C", "O=S(=O)(O)O", "CP(C)=[SH][Ni]"] {
        let input = molecule(smiles);
        let family = fixed_h::enumerate(&input, RdkitLike).unwrap();
        assert_eq!(family.formal_count(), 1);
        assert_eq!(family.get(0).unwrap(), input);
    }
}

#[test]
fn an_incomplete_nitrogen_octet_can_fail_materialization_after_search() {
    let input = molecule("[CH2+]C=N");
    let family = fixed_h::enumerate(&input, RdkitLike).unwrap();
    assert_eq!(family.formal_count(), 1);
    assert!(matches!(family.get(0), Err(Error::Drift(_))));
}

#[test]
fn unmodeled_aromatic_sites_do_not_pin_an_arbitrary_kekule_witness() {
    for (smiles, policy) in [
        ("c1cc*cc1.O=C[O-]", RdkitLike),
        ("*1*ccc1.O=C[O-]", RmgLike),
        ("[se+]1ccccc1.O=C[O-]", RmgLike),
    ] {
        let input = molecule(smiles);
        let reversed: Vec<_> = input.atoms.iter().rev().map(|a| a.id()).collect();
        let (other, _) = input.reordered_atoms(&reversed).unwrap();
        for g in [&input, &other] {
            let family = fixed_h::enumerate(g, policy).unwrap();
            assert_eq!(family.formal_count(), 2);
            let mut drawings = Vec::new();
            for i in 0..2 {
                let drawing = family.get(i).unwrap();
                for (original, assigned) in g.bonds.iter().zip(&drawing.bonds) {
                    if original.is_aromatic() {
                        assert_eq!(assigned.order(), BondOrder::Aromatic);
                    }
                }
                drawings.push(orders(&drawing));
            }
            assert_ne!(drawings[0], drawings[1]);
        }
    }
}

#[test]
fn every_enolate_placement_survives_atom_renumbering() {
    let input = molecule("O=CC=C[O-]");
    let mut permutation = [0, 1, 2, 3, 4];
    loop {
        let ids = permutation.map(|i| input.atoms[i].id());
        let (permuted, _) = input.reordered_atoms(&ids).unwrap();
        for policy in [RdkitLike, RmgLike] {
            let family = fixed_h::enumerate(&permuted, policy).unwrap();
            let mut actual = Vec::new();
            for i in 0..family.formal_count() {
                let g = family.get(i).unwrap();
                let mut q = [0; 5];
                for (new, old) in permutation.iter().enumerate() {
                    q[*old] = g.atoms[new].formal_charge();
                }
                actual.push((q, orders(&g)));
            }
            actual.sort_by_key(|(q, _)| *q);
            assert_eq!(
                actual,
                [
                    ([-1, 0, 0, 0, 0], vec![Single, Double, Single, Double]),
                    ([0, 0, -1, 0, 0], vec![Double, Single, Single, Double]),
                    ([0, 0, 0, 0, -1], vec![Double, Single, Double, Single])
                ]
            );
        }
        let Some(i) = (0..4).rfind(|&i| permutation[i] < permutation[i + 1]) else {
            break;
        };
        let j = (i + 1..5)
            .rfind(|&j| permutation[i] < permutation[j])
            .unwrap();
        permutation.swap(i, j);
        permutation[i + 1..].reverse();
    }
}

#[test]
fn conjugated_chain_keeps_every_charge_position_after_backtracking() {
    let input = molecule(&format!("[CH2+]{}", "C=C".repeat(32)));
    let supplier = rdkit::enumerate(&input, Default::default()).unwrap();
    let fixed = fixed_h::enumerate(&input, RdkitLike).unwrap();
    assert_eq!(supplier.len(), 33);
    assert_eq!(fixed.formal_count(), 33);
    let mut actual = Vec::new();
    let mut expected = Vec::new();
    for i in 0..33 {
        let mut state = vec![0; 65];
        state[2 * i] = 1;
        assert_eq!(charges(&supplier.get(i).unwrap()), state);
        expected.push(state);
        actual.push(charges(&fixed.get(i).unwrap()));
    }
    actual.sort();
    expected.sort();
    assert_eq!(actual, expected);
}

#[test]
fn nitrogen_cations_displace_oxonium_forms_independently_across_fused_rings() {
    let input = molecule("Nc1ccc2nc3c(cc(Nc4ccccc4Nc5ccc6nc7ccc(N)cc7[o+]c6c5)c4ccccc43)[o+]c2c1");
    let family = fixed_h::enumerate(&input, all_placements(RdkitLike)).unwrap();

    // Both ends can avoid the ring oxygen. Each amine pair has
    // several Kekulé placements, all of which must survive.
    let mut expected = Vec::new();
    for left in [0, 10] {
        for right in [17, 27] {
            let mut q = vec![0; input.atoms.len()];
            q[left] = 1;
            q[right] = 1;
            expected.extend(std::iter::repeat_n(q, if left == 0 { 12 } else { 16 }));
        }
    }
    let mut actual = (0..family.formal_count())
        .map(|i| charges(&family.get(i).unwrap()))
        .collect::<Vec<_>>();
    expected.sort();
    actual.sort();
    assert_eq!(actual, expected);
}

#[test]
fn allyl_radical_moves_without_moving_hydrogens() {
    let input = molecule("[CH2]C=C");
    let fixed = fixed_h::enumerate(&input, RmgLike).unwrap();
    assert_eq!(
        rdkit::enumerate(&input, Default::default()).unwrap().len(),
        1
    );
    assert_eq!(fixed.formal_count(), 2);
    let mut positions = Vec::new();
    for i in 0..fixed.formal_count() {
        let g = fixed.get(i).unwrap();
        let valence = ck::ValenceAssignment::from_source_atoms(&g.atoms);
        let hydrogens: Vec<_> = g
            .atoms
            .iter()
            .map(|a| {
                u32::from(a.explicit_hydrogens())
                    + ck::implicit_hydrogen_count_from_cache(a, Some(&valence)).unwrap()
            })
            .collect();
        assert_eq!(hydrogens, [2, 1, 2]);
        let radicals: Vec<_> = g.atoms.iter().map(|a| a.radical_electrons()).collect();
        assert_eq!(radicals.iter().sum::<u8>(), 1);
        let radical = radicals.iter().position(|&n| n == 1).unwrap();
        positions.push((radical, orders(&g)));
    }
    positions.sort_by_key(|(radical, _)| *radical);
    assert_eq!(
        positions,
        [(0, vec![Single, Double]), (2, vec![Double, Single])]
    );
}

#[test]
fn new_multiple_bonds_are_evaluated_per_region() {
    let input = molecule("NC=O.[NH2+]=C[O-]");
    let family = fixed_h::enumerate(&input, RmgLike).unwrap();
    let mut actual = Vec::new();
    for i in 0..family.formal_count() {
        let g = family.get(i).unwrap();
        let q = charges(&g);
        for (group, &bonds) in q
            .as_chunks::<3>()
            .0
            .iter()
            .zip(orders(&g).as_chunks::<2>().0)
        {
            match group {
                [0, 0, 0] => assert_eq!(bonds, [Single, Double]),
                [1, 0, -1] => assert_eq!(bonds, [Double, Single]),
                _ => panic!("unexpected amide charge pattern: {group:?}"),
            }
        }
        actual.push((q[0], q[3]));
    }
    actual.sort();
    assert_eq!(actual, [(0, 0), (0, 1), (1, 0), (1, 1)]);
}

#[test]
fn extra_charge_requires_a_site_absent_from_every_minimum_span_drawing() {
    // NCO already has both terminal radicals and both multiple bond sites.
    // In CH2NO a charged drawing introduces a radical on nitrogen.
    for (smiles, expected) in [
        ("[N]=C=O", vec![(0, vec![0; 3]), (2, vec![0; 3])]),
        (
            "[CH2]N=O",
            vec![(0, vec![0; 3]), (1, vec![0, 1, -1]), (2, vec![0; 3])],
        ),
    ] {
        let input = molecule(smiles);
        let family = fixed_h::enumerate(&input, RmgLike).unwrap();
        let mut actual = Vec::new();
        for i in 0..family.formal_count() {
            let g = family.get(i).unwrap();
            let radical = g
                .atoms
                .iter()
                .position(|a| a.radical_electrons() == 1)
                .unwrap();
            actual.push((radical, charges(&g)));
        }
        actual.sort();
        assert_eq!(actual, expected);
    }
}

#[test]
fn electronegativity_and_proximity_select_amide_donors() {
    // A remote iminium/enolate pair is retained in isolation. When the
    // same donor can reach the nearer oxygen, both local ties survive.
    for (smiles, expected) in [
        ("NC=CC=O", vec![vec![0; 5], vec![1, 0, 0, 0, -1]]),
        (
            "NC(=O)NC=CC=O",
            vec![
                vec![0, 0, -1, 1, 0, 0, 0, 0],
                vec![0; 8],
                vec![1, 0, -1, 0, 0, 0, 0, 0],
            ],
        ),
    ] {
        let input = molecule(smiles);
        let family = fixed_h::enumerate(&input, RmgLike).unwrap();
        let mut actual = (0..family.formal_count())
            .map(|i| charges(&family.get(i).unwrap()))
            .collect::<Vec<_>>();
        actual.sort();
        assert_eq!(actual, expected);
    }
    // N+ on aniline would leave C negative. Both neutral Kekulé
    // placements survive instead.
    let input = molecule("Nc1ccccc1");
    let family = fixed_h::enumerate(&input, all_placements(RmgLike)).unwrap();
    assert_eq!(family.formal_count(), 2);
    for i in 0..2 {
        assert_eq!(charges(&family.get(i).unwrap()), [0; 7]);
    }
}

#[test]
fn polarizing_an_isolated_carbonyl_does_not_improve_the_octet() {
    for smiles in ["C=O", "C=CC=O", "O=S(=O)(O)O", "CS(=O)SC", "[C-]#[O+]"] {
        let input = molecule(smiles);
        let family = fixed_h::enumerate(&input, RmgLike).unwrap();
        assert_eq!(family.formal_count(), 1, "{smiles}");
        assert_eq!(family.get(0).unwrap(), input);
    }
}

#[test]
fn drift_in_one_metal_bound_drawing_does_not_poison_the_family() {
    // An independent benzene must not double the error or the valid slots.
    for smiles in ["[Ni][S]=C[O-]", "[Ni][S]=C[O-].c1ccccc1"] {
        let input = molecule(smiles);
        let family = fixed_h::enumerate(&input, RmgLike).unwrap();
        let mut valid = Vec::new();
        let mut failed = Vec::new();
        for i in 0..family.formal_count() {
            match family.get(i) {
                Err(Error::Drift(_)) => failed.push(i),
                Ok(g) => valid.push((i, g)),
                Err(e) => panic!("{e}"),
            }
        }
        assert_eq!(failed.len(), 1);
        assert_eq!(valid.len(), 3);
        assert!(matches!(family.get(failed[0]), Err(Error::Drift(_))));
        for (i, g) in valid {
            assert_eq!(g.bonds[0].order(), Single);
            assert_eq!(family.get(i).unwrap(), g);
        }
        assert!(matches!(
            family.get(family.formal_count()),
            Err(Error::Index(_))
        ));
    }
}
