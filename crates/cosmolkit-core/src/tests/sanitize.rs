use crate::{
    AtropisomerError, ChemistryProblemError, KekulizeError, KekulizeParams, RingFindType, RingInfo,
    RingSearchParams, SanitizeError, SanitizeOperations, SanitizeParams, SanitizeStage,
    StereoError, ValenceAssignment, ValenceError, ValenceModel, ValencePhase,
    assign_valence_with_options_for_topology,
    atropisomer::cleanup_invalid_atropisomers,
    detect_chemistry_problems, find_sssr,
    hcount::{AdjustHsError, adjust_hs},
    hybridization::HybridizationAssignment,
    kekulize, sanitize_in_place_with_source_state, sanitize_topology,
    structure_tags::cleanup_chirality,
};
use cosmolkit_model::{
    AdjacencyList, Atom, AtomId, AtomSpec, Bond, BondId, BondSpec, PropertyValue, StereoGroup,
    StereoGroupKind, TopologyBlock,
};
use cosmolkit_types::{BondOrder, BondStereo, ChiralTag, Element, Hybridization};

fn carbon(id: usize) -> Atom {
    Atom::from_spec(AtomId::new(id), AtomSpec::new(Element::C))
}

fn bond(id: usize, begin: usize, end: usize, stereo: BondStereo) -> Bond {
    Bond::from_spec(
        BondId::new(id),
        BondSpec::new(AtomId::new(begin), AtomId::new(end), BondOrder::Single).with_stereo(stereo),
    )
}

fn topology(atom_count: usize, bonds: Vec<Bond>, groups: Vec<StereoGroup>) -> TopologyBlock {
    TopologyBlock::try_from_parts(
        (0..atom_count).map(carbon).collect(),
        bonds,
        Vec::new(),
        groups,
    )
    .unwrap()
}

fn topology_from_specs(atom_specs: Vec<AtomSpec>, bond_specs: Vec<BondSpec>) -> TopologyBlock {
    let atoms = atom_specs
        .into_iter()
        .enumerate()
        .map(|(index, spec)| Atom::from_spec(AtomId::new(index), spec))
        .collect();
    let bonds = bond_specs
        .into_iter()
        .enumerate()
        .map(|(index, spec)| Bond::from_spec(BondId::new(index), spec))
        .collect();
    TopologyBlock::try_from_parts(atoms, bonds, Vec::new(), Vec::new()).unwrap()
}

fn atom_spec(atomic_number: u8) -> AtomSpec {
    AtomSpec::new(Element::from_atomic_number(atomic_number).unwrap())
}

fn bond_spec(begin: usize, end: usize, order: BondOrder) -> BondSpec {
    BondSpec::new(AtomId::new(begin), AtomId::new(end), order)
}

fn alternating_cycle(atom_specs: Vec<AtomSpec>) -> TopologyBlock {
    let count = atom_specs.len();
    topology_from_specs(
        atom_specs,
        (0..count)
            .map(|index| {
                bond_spec(
                    index,
                    (index + 1) % count,
                    if index % 2 == 0 {
                        BondOrder::Double
                    } else {
                        BondOrder::Single
                    },
                )
            })
            .collect(),
    )
}

#[test]
fn reached_sanitizer_preserves_stores_before_a_strict_valence_failure() {
    use cosmolkit_model::{MoleculeProperties, SourceAtomValenceFacts};

    let mut input = topology_from_specs(
        vec![
            atom_spec(6),
            atom_spec(6)
                .with_explicit_hydrogens(4)
                .with_radical_electrons(1),
            atom_spec(8),
        ],
        vec![],
    );
    for atom in &mut input.atoms {
        atom.set_source_valence_facts(SourceAtomValenceFacts::UNINITIALIZED);
    }
    let mut properties = MoleculeProperties::default();
    let mut rings = None;
    let error = sanitize_in_place_with_source_state(
        &mut input,
        &mut properties,
        &mut rings,
        &SanitizeParams {
            operations: SanitizeOperations::PROPERTIES,
        },
        None,
    )
    .unwrap_err();

    assert!(matches!(
        error,
        SanitizeError::Properties {
            source: crate::PropertyCacheError::Valence(ValenceError::InvalidValence {
                phase: ValencePhase::Implicit,
                ..
            }),
            ..
        }
    ));
    let cache = crate::ValenceAssignment::from_stored_fields(&input.atoms);
    assert_eq!(cache.explicit_valence, [0, 4, -1]);
    assert_eq!(cache.implicit_hydrogens, [4, -1, -1]);
}

#[test]
fn reached_sanitizer_retains_kekulization_edits_without_recalculating_valence() {
    // The charge-separated reaction product of c1cccc1CS(=O)C, before sanitization.
    let mut atoms = vec![atom_spec(6).with_aromatic(true); 5];
    atoms.extend([
        atom_spec(6),
        atom_spec(16).with_formal_charge(1),
        atom_spec(8).with_formal_charge(-1),
        atom_spec(6),
    ]);
    let mut bonds: Vec<_> = (0..5)
        .map(|i| bond_spec(i, (i + 1) % 5, BondOrder::Aromatic).with_aromatic(true))
        .collect();
    bonds.extend([(4, 5), (5, 6), (6, 7), (6, 8)].map(|(a, b)| bond_spec(a, b, BondOrder::Single)));
    let mut input = topology_from_specs(atoms, bonds);
    let mut properties = cosmolkit_model::MoleculeProperties::default();
    properties.set_computed_prop("drop", 1_i32).unwrap();
    properties.set_prop("keep", 2_i32).unwrap();
    let mut rings = None;
    let ops = SanitizeOperations::KEKULIZE
        | SanitizeOperations::SYMM_RINGS
        | SanitizeOperations::FIND_RADICALS
        | SanitizeOperations::SET_AROMATICITY
        | SanitizeOperations::SET_CONJUGATION
        | SanitizeOperations::SET_HYBRIDIZATION
        | SanitizeOperations::CLEANUP_ATROPISOMERS
        | SanitizeOperations::CLEANUP_CHIRALITY
        | SanitizeOperations::ADJUST_HS
        | SanitizeOperations::CLEANUP_ORGANOMETALLICS;
    let error = sanitize_in_place_with_source_state(
        &mut input,
        &mut properties,
        &mut rings,
        &SanitizeParams { operations: ops },
        None,
    )
    .unwrap_err();

    assert!(matches!(
        error,
        SanitizeError::Kekulize {
            source: KekulizeError::NotKekulizable { .. },
            ..
        }
    ));
    assert!(properties.prop("drop").is_none() && properties.prop("keep").is_some());
    assert_eq!(rings.unwrap().num_rings(), 1);
    assert!(
        input.bonds[..5]
            .iter()
            .all(|b| b.order() == BondOrder::Single && b.is_aromatic())
    );
    assert_eq!(
        (
            input.atoms[6].formal_charge(),
            input.atoms[7].formal_charge()
        ),
        (1, -1)
    );
    let cache = crate::ValenceAssignment::from_stored_fields(&input.atoms);
    assert_eq!(cache.explicit_valence[..5], [3, 3, 3, 3, 4]);
    assert_eq!(cache.implicit_hydrogens[..5], [1, 1, 1, 1, 0]);
}

fn aromatic_cycle(size: usize) -> TopologyBlock {
    topology_from_specs(
        (0..size)
            .map(|_| AtomSpec::new(Element::C).with_aromatic(true))
            .collect(),
        (0..size)
            .map(|index| {
                BondSpec::new(
                    AtomId::new(index),
                    AtomId::new((index + 1) % size),
                    BondOrder::Aromatic,
                )
                .with_aromatic(true)
            })
            .collect(),
    )
}

fn hybridization(
    atom_count: usize,
    overrides: &[(usize, Hybridization)],
) -> HybridizationAssignment {
    let mut values = vec![Hybridization::Sp2; atom_count];
    for &(atom, value) in overrides {
        values[atom] = value;
    }
    HybridizationAssignment { values }
}

fn rings(topology: &TopologyBlock) -> RingInfo {
    find_sssr(topology, &RingSearchParams::default()).unwrap()
}

fn cycle(size: usize, stereo: BondStereo) -> TopologyBlock {
    let bonds = (0..size)
        .map(|id| {
            bond(
                id,
                id,
                (id + 1) % size,
                if id == 0 { stereo } else { BondStereo::None },
            )
        })
        .collect();
    topology(size, bonds, Vec::new())
}

fn chiral_atom(
    id: usize,
    tag: ChiralTag,
    hybridization: Hybridization,
    permutation: Option<u32>,
) -> Atom {
    let mut spec = AtomSpec::new(Element::C)
        .with_chiral_tag(tag)
        .with_hybridization(hybridization);
    if let Some(permutation) = permutation {
        spec = spec
            .with_chiral_permutation(permutation)
            .with_prop("_chiralPermutation", permutation.to_string())
            .unwrap();
    }
    Atom::from_spec(AtomId::new(id), spec)
}

fn star(
    tag: ChiralTag,
    hybridization: Hybridization,
    permutation: Option<u32>,
    neighbor_count: usize,
    implicit_hydrogens: i32,
) -> (TopologyBlock, ValenceAssignment) {
    let mut atoms = vec![chiral_atom(0, tag, hybridization, permutation)];
    atoms.extend((1..=neighbor_count).map(carbon));
    let bonds = (0..neighbor_count)
        .map(|id| bond(id, 0, id + 1, BondStereo::None))
        .collect::<Vec<_>>();
    let topology = TopologyBlock::try_from_parts(atoms, bonds, Vec::new(), Vec::new()).unwrap();
    let mut implicit = vec![0; topology.atoms.len()];
    implicit[0] = implicit_hydrogens;
    (
        topology,
        ValenceAssignment {
            explicit_valence: vec![0; neighbor_count + 1],
            implicit_hydrogens: implicit,
        },
    )
}

#[test]
fn invalid_atropisomer_cleanup_preserves_acyclic_sp2_bonds_in_both_directions() {
    for stereo in [BondStereo::AtropCw, BondStereo::AtropCcw] {
        let input = topology(2, vec![bond(0, 0, 1, stereo)], Vec::new());
        let output =
            cleanup_invalid_atropisomers(&input, &hybridization(2, &[]), &rings(&input)).unwrap();
        assert_eq!(output, input);
    }
}

#[test]
fn invalid_atropisomer_cleanup_clears_each_non_sp2_endpoint_and_both_directions() {
    for stereo in [BondStereo::AtropCw, BondStereo::AtropCcw] {
        for endpoint in [0, 1] {
            let input = topology(2, vec![bond(0, 0, 1, stereo)], Vec::new());
            let output = cleanup_invalid_atropisomers(
                &input,
                &hybridization(2, &[(endpoint, Hybridization::Sp3)]),
                &rings(&input),
            )
            .unwrap();
            assert_eq!(output.bonds[0].stereo(), BondStereo::None);
            assert_eq!(input.bonds[0].stereo(), stereo);
        }
    }
}

#[test]
fn invalid_atropisomer_cleanup_clears_small_ring_but_preserves_eight_member_macrocycle() {
    let seven = cycle(7, BondStereo::AtropCw);
    let seven_output =
        cleanup_invalid_atropisomers(&seven, &hybridization(7, &[]), &rings(&seven)).unwrap();
    assert_eq!(seven_output.bonds[0].stereo(), BondStereo::None);

    let eight = cycle(8, BondStereo::AtropCcw);
    let eight_output =
        cleanup_invalid_atropisomers(&eight, &hybridization(8, &[]), &rings(&eight)).unwrap();
    assert_eq!(eight_output.bonds[0].stereo(), BondStereo::AtropCcw);
}

#[test]
fn invalid_atropisomer_cleanup_updates_only_affected_group_content_and_preserves_order() {
    let affected = StereoGroup::new(
        StereoGroupKind::Or,
        vec![AtomId::new(0), AtomId::new(2)],
        Vec::new(),
    )
    .expect("valid distinct stereo members")
    .with_id(17);
    let unaffected = StereoGroup::new(StereoGroupKind::And, vec![AtomId::new(1)], Vec::new())
        .expect("valid distinct stereo members")
        .with_id(19);
    let input = topology(
        4,
        vec![
            bond(0, 0, 1, BondStereo::AtropCw),
            bond(1, 2, 3, BondStereo::AtropCcw),
        ],
        vec![affected, unaffected.clone()],
    );
    let snapshot = input.clone();
    let output = cleanup_invalid_atropisomers(
        &input,
        &hybridization(4, &[(0, Hybridization::Sp3)]),
        &rings(&input),
    )
    .unwrap();

    assert_eq!(input, snapshot);
    assert_eq!(output.atoms, input.atoms);
    assert_eq!(output.adjacency, input.adjacency);
    assert_eq!(
        output.bonds.iter().map(Bond::id).collect::<Vec<_>>(),
        vec![BondId::new(0), BondId::new(1)]
    );
    assert_eq!(output.bonds[0].stereo(), BondStereo::None);
    assert_eq!(output.bonds[1].stereo(), BondStereo::AtropCcw);
    // cleanupAtropisomerStereoGroups constructs an affected replacement with
    // the three-argument StereoGroup constructor, so its source read id is not
    // retained; the untouched group retains its id below.
    assert_eq!(output.stereo_groups[0].id(), None);
    assert_eq!(output.stereo_groups[0].atoms(), &[AtomId::new(0)]);
    assert_eq!(output.stereo_groups[0].bonds(), &[BondId::new(1)]);
    assert_eq!(output.stereo_groups[1], unaffected);
}

#[test]
fn invalid_atropisomer_cleanup_rejects_mismatched_assignments_before_mutation() {
    let input = topology(2, vec![bond(0, 0, 1, BondStereo::AtropCw)], Vec::new());
    assert_eq!(
        cleanup_invalid_atropisomers(
            &input,
            &HybridizationAssignment {
                values: vec![Hybridization::Sp2],
            },
            &rings(&input),
        ),
        Err(AtropisomerError::HybridizationAssignmentLength {
            actual: 1,
            expected: 2,
        })
    );
    assert_eq!(input.bonds[0].stereo(), BondStereo::AtropCw);

    assert_eq!(
        cleanup_invalid_atropisomers(
            &input,
            &hybridization(2, &[]),
            &RingInfo::new(RingFindType::Fast, 2, 1),
        ),
        Err(AtropisomerError::RingInfoNotSssr)
    );
    // Source getters allow omitted non-ring suffixes. Reject genuinely
    // oversized assignments, retaining the detached boundary error coverage.
    assert_eq!(
        cleanup_invalid_atropisomers(
            &input,
            &hybridization(2, &[]),
            &RingInfo::new(RingFindType::Sssr, 3, 1),
        ),
        Err(AtropisomerError::RingAtomRowCount {
            actual: 3,
            expected: 2,
        })
    );
    assert_eq!(
        cleanup_invalid_atropisomers(
            &input,
            &hybridization(2, &[]),
            &RingInfo::new(RingFindType::Sssr, 2, 2),
        ),
        Err(AtropisomerError::RingBondRowCount {
            actual: 2,
            expected: 1,
        })
    );

    let invalid = TopologyBlock {
        adjacency: AdjacencyList::from_topology(0, &[]),
        ..input.clone()
    };
    // Whole-state corruption is rejected by the explicit model/runtime
    // audit, not by the chemistry algorithm being exercised above.
    assert_eq!(
        invalid.validate(),
        Err(cosmolkit_model::TopologyValidationError::AdjacencyMismatch),
    );
}

#[test]
fn chirality_cleanup_applies_tetrahedral_hybridization_and_permutation_rules() {
    for tag in [
        ChiralTag::TetrahedralCw,
        ChiralTag::TetrahedralCcw,
        ChiralTag::Tetrahedral,
    ] {
        let (valid, valence) = star(tag, Hybridization::Sp3, Some(2), 1, 0);
        let output = cleanup_chirality(&valid, &valence).unwrap();
        assert_eq!(output.atoms[0].chiral_tag(), tag);
        assert_eq!(output.atoms[0].chiral_permutation(), Some(2));

        let (invalid, valence) = star(tag, Hybridization::Sp2, Some(2), 1, 0);
        let snapshot = invalid.clone();
        let output = cleanup_chirality(&invalid, &valence).unwrap();
        assert_eq!(output.atoms[0].chiral_tag(), ChiralTag::Unspecified);
        assert_eq!(output.atoms[0].chiral_permutation(), Some(2));
        assert_eq!(invalid, snapshot);
    }

    let (too_large, valence) = star(ChiralTag::Tetrahedral, Hybridization::Sp3, Some(3), 1, 0);
    let output = cleanup_chirality(&too_large, &valence).unwrap();
    assert_eq!(output.atoms[0].chiral_tag(), ChiralTag::Tetrahedral);
    assert_eq!(output.atoms[0].chiral_permutation(), Some(0));
    assert_eq!(
        output.atoms[0].prop("_chiralPermutation"),
        Some(&PropertyValue::String("0".to_owned().into()))
    );
}

#[test]
fn chirality_cleanup_enforces_non_tetrahedral_degree_and_exact_permutation_limits() {
    for (tag, maximum_degree, maximum_permutation) in [
        (ChiralTag::SquarePlanar, 4, 3),
        (ChiralTag::TrigonalBipyramidal, 5, 20),
        (ChiralTag::Octahedral, 6, 30),
    ] {
        let (at_lower_degree, valence) = star(
            tag,
            Hybridization::Unspecified,
            Some(maximum_permutation),
            1,
            1,
        );
        let output = cleanup_chirality(&at_lower_degree, &valence).unwrap();
        assert_eq!(output.atoms[0].chiral_tag(), tag);
        assert_eq!(
            output.atoms[0].chiral_permutation(),
            Some(maximum_permutation)
        );
        assert_eq!(
            output.atoms[0].prop("_chiralPermutation"),
            Some(&PropertyValue::String(
                maximum_permutation.to_string().into()
            ))
        );

        let (too_small, valence) = star(
            tag,
            Hybridization::Unspecified,
            Some(maximum_permutation),
            1,
            0,
        );
        let output = cleanup_chirality(&too_small, &valence).unwrap();
        assert_eq!(output.atoms[0].chiral_tag(), ChiralTag::Unspecified);
        assert_eq!(
            output.atoms[0].chiral_permutation(),
            Some(maximum_permutation)
        );

        let (too_large_degree, valence) = star(
            tag,
            Hybridization::Unspecified,
            Some(maximum_permutation),
            maximum_degree + 1,
            0,
        );
        let output = cleanup_chirality(&too_large_degree, &valence).unwrap();
        assert_eq!(output.atoms[0].chiral_tag(), ChiralTag::Unspecified);
        assert_eq!(
            output.atoms[0].chiral_permutation(),
            Some(maximum_permutation)
        );

        let (too_large_permutation, valence) = star(
            tag,
            Hybridization::Unspecified,
            Some(maximum_permutation + 1),
            2,
            0,
        );
        let output = cleanup_chirality(&too_large_permutation, &valence).unwrap();
        assert_eq!(output.atoms[0].chiral_tag(), tag);
        assert_eq!(output.atoms[0].chiral_permutation(), Some(0));
        assert_eq!(
            output.atoms[0].prop("_chiralPermutation"),
            Some(&PropertyValue::String("0".to_owned().into()))
        );
    }
}

#[test]
fn chirality_cleanup_selectively_rebuilds_enhanced_stereo_groups_in_source_order() {
    let affected = StereoGroup::new(
        StereoGroupKind::Or,
        vec![AtomId::new(0), AtomId::new(1)],
        vec![BondId::new(0), BondId::new(1)],
    )
    .expect("valid distinct stereo members")
    .with_id(7);
    let dropped = StereoGroup::new(
        StereoGroupKind::And,
        vec![AtomId::new(0)],
        vec![BondId::new(1)],
    )
    .expect("valid distinct stereo members")
    .with_id(8);
    let unaffected = StereoGroup::new(
        StereoGroupKind::Absolute,
        vec![AtomId::new(1)],
        vec![BondId::new(0)],
    )
    .expect("valid distinct stereo members")
    .with_id(9);
    let atoms = vec![
        chiral_atom(0, ChiralTag::TetrahedralCw, Hybridization::Sp2, None),
        chiral_atom(1, ChiralTag::TetrahedralCcw, Hybridization::Sp3, None),
        carbon(2),
    ];
    let bonds = vec![
        bond(0, 1, 2, BondStereo::AtropCw),
        bond(1, 0, 2, BondStereo::None),
    ];
    let input = TopologyBlock::try_from_parts(
        atoms,
        bonds,
        Vec::new(),
        vec![affected, dropped, unaffected.clone()],
    )
    .unwrap();
    let snapshot = input.clone();
    let valence = ValenceAssignment {
        explicit_valence: vec![0; 3],
        implicit_hydrogens: vec![0; 3],
    };
    let output = cleanup_chirality(&input, &valence).unwrap();

    assert_eq!(input, snapshot);
    assert_eq!(
        output.atoms.iter().map(Atom::id).collect::<Vec<_>>(),
        vec![AtomId::new(0), AtomId::new(1), AtomId::new(2)]
    );
    assert_eq!(
        output.bonds.iter().map(Bond::id).collect::<Vec<_>>(),
        vec![BondId::new(0), BondId::new(1)]
    );
    assert_eq!(output.stereo_groups.len(), 2);
    assert_eq!(output.stereo_groups[0].id(), Some(7));
    assert_eq!(output.stereo_groups[0].atoms(), &[AtomId::new(1)]);
    assert_eq!(output.stereo_groups[0].bonds(), &[BondId::new(0)]);
    assert_eq!(output.stereo_groups[1], unaffected);
}

#[test]
fn chirality_cleanup_rejects_invalid_topology_and_valence_rows() {
    let (input, valence) = star(
        ChiralTag::SquarePlanar,
        Hybridization::Unspecified,
        Some(3),
        2,
        0,
    );
    assert_eq!(
        cleanup_chirality(
            &input,
            &ValenceAssignment {
                explicit_valence: vec![0],
                implicit_hydrogens: vec![0; 3],
            },
        ),
        Err(StereoError::InvalidValence {
            field: "explicit_valence",
            actual: 1,
            atom_count: 3,
        })
    );
    assert_eq!(
        cleanup_chirality(
            &input,
            &ValenceAssignment {
                explicit_valence: vec![0; 3],
                implicit_hydrogens: vec![-1, 0, 0],
            },
        ),
        Err(StereoError::InvalidValenceValue {
            field: "implicit_hydrogens",
            atom: AtomId::new(0),
            value: -1,
        })
    );

    let invalid = TopologyBlock {
        adjacency: AdjacencyList::from_topology(0, &[]),
        ..input
    };
    // Whole-state corruption is rejected by the explicit model/runtime
    // audit, not by the chemistry algorithm being exercised above.
    assert_eq!(
        invalid.validate(),
        Err(cosmolkit_model::TopologyValidationError::AdjacencyMismatch),
    );
}

#[test]
fn adjust_hs_transfers_only_implicit_decreases_and_accumulates_explicit_hydrogens_in_atom_order() {
    let atoms = vec![
        Atom::from_spec(
            AtomId::new(0),
            AtomSpec::new(Element::C).with_explicit_hydrogens(1),
        ),
        carbon(1),
        carbon(2),
    ];
    let input = TopologyBlock::try_from_parts(atoms, Vec::new(), Vec::new(), Vec::new()).unwrap();
    let snapshot = input.clone();
    let current =
        assign_valence_with_options_for_topology(&input, ValenceModel::RdkitLike, false).unwrap();
    assert_eq!(current.implicit_hydrogens, vec![3, 4, 4]);

    let original = ValenceAssignment {
        explicit_valence: current.explicit_valence.clone(),
        // decrease, equality, and increase relative to the recalculated rows
        implicit_hydrogens: vec![5, 4, 3],
    };
    let output = adjust_hs(&input, &original).unwrap();

    assert_eq!(input, snapshot);
    assert_eq!(
        output
            .topology
            .atoms
            .iter()
            .map(Atom::explicit_hydrogens)
            .collect::<Vec<_>>(),
        vec![3, 0, 0]
    );
    assert_eq!(output.valence.implicit_hydrogens, vec![3, 4, 4]);
    assert_eq!(output.valence.explicit_valence, vec![3, 0, 0]);
    assert_eq!(
        output
            .topology
            .atoms
            .iter()
            .map(Atom::id)
            .collect::<Vec<_>>(),
        vec![AtomId::new(0), AtomId::new(1), AtomId::new(2)]
    );
}

#[test]
fn adjust_hs_preserves_aromatic_post_state_and_all_non_atom_references() {
    let atoms = vec![
        Atom::from_spec(
            AtomId::new(0),
            AtomSpec::new(Element::N).with_aromatic(true),
        ),
        Atom::from_spec(
            AtomId::new(1),
            AtomSpec::new(Element::C).with_aromatic(true),
        ),
        Atom::from_spec(
            AtomId::new(2),
            AtomSpec::new(Element::C).with_aromatic(true),
        ),
    ];
    let bonds = (0..3)
        .map(|id| {
            Bond::from_spec(
                BondId::new(id),
                BondSpec::new(
                    AtomId::new(id),
                    AtomId::new((id + 1) % 3),
                    BondOrder::Aromatic,
                )
                .with_aromatic(true),
            )
        })
        .collect::<Vec<_>>();
    let group = StereoGroup::new(
        StereoGroupKind::Or,
        vec![AtomId::new(0)],
        vec![BondId::new(0)],
    )
    .expect("valid distinct stereo members")
    .with_id(23);
    let input = TopologyBlock::try_from_parts(atoms, bonds, Vec::new(), vec![group]).unwrap();
    let snapshot = input.clone();
    let mut original =
        assign_valence_with_options_for_topology(&input, ValenceModel::RdkitLike, false).unwrap();
    assert_eq!(original.implicit_hydrogens[0], 0);
    original.implicit_hydrogens[0] = 1;

    let output = adjust_hs(&input, &original).unwrap();

    assert_eq!(input, snapshot);
    assert_eq!(output.topology.atoms[0].explicit_hydrogens(), 1);
    assert!(output.topology.atoms[0].is_aromatic());
    assert_eq!(output.topology.bonds, input.bonds);
    assert_eq!(output.topology.adjacency, input.adjacency);
    assert_eq!(output.topology.stereo_groups, input.stereo_groups);
    assert_eq!(output.topology.substance_groups, input.substance_groups);
}

#[test]
fn adjust_hs_leaves_no_implicit_dummy_and_charged_atoms_unchanged() {
    let atoms = vec![
        Atom::from_spec(
            AtomId::new(0),
            AtomSpec::new(Element::C).with_no_implicit(true),
        ),
        Atom::from_spec(AtomId::new(1), AtomSpec::new(Element::DUMMY)),
        Atom::from_spec(
            AtomId::new(2),
            AtomSpec::new(Element::H).with_formal_charge(1),
        ),
    ];
    let input = TopologyBlock::try_from_parts(atoms, Vec::new(), Vec::new(), Vec::new()).unwrap();
    let original =
        assign_valence_with_options_for_topology(&input, ValenceModel::RdkitLike, false).unwrap();
    assert_eq!(original.implicit_hydrogens, vec![0, 0, 0]);

    let output = adjust_hs(&input, &original).unwrap();

    assert_eq!(output.topology, input);
    assert_eq!(output.valence, original);
}

#[test]
fn adjust_hs_reports_exact_overflow_and_assignment_errors_without_partial_output() {
    let overflow_input = TopologyBlock::try_from_parts(
        vec![Atom::from_spec(
            AtomId::new(0),
            AtomSpec::new(Element::C).with_explicit_hydrogens(u8::MAX),
        )],
        Vec::new(),
        Vec::new(),
        Vec::new(),
    )
    .unwrap();
    assert_eq!(
        adjust_hs(
            &overflow_input,
            &ValenceAssignment {
                explicit_valence: vec![i32::from(u8::MAX)],
                implicit_hydrogens: vec![1],
            },
        ),
        // The original 255 explicit-H input remains. Source int8 E stores -1;
        // calculateImplicitValence keeps that stored field while calculating
        // its local fallback, yielding 5. No decreasing-I transfer executes.
        Ok(crate::hcount::AdjustHsAssignment {
            topology: overflow_input.clone(),
            valence: ValenceAssignment {
                explicit_valence: vec![-1],
                implicit_hydrogens: vec![5],
            },
        })
    );
    assert_eq!(overflow_input.atoms[0].explicit_hydrogens(), u8::MAX);

    let input = topology(2, Vec::new(), Vec::new());
    assert_eq!(
        adjust_hs(
            &input,
            &ValenceAssignment {
                explicit_valence: vec![0],
                implicit_hydrogens: vec![4, 4],
            },
        ),
        Err(AdjustHsError::ValenceAssignmentLength {
            field: "explicit_valence",
            actual: 1,
            expected: 2,
        })
    );
    assert_eq!(
        adjust_hs(
            &input,
            &ValenceAssignment {
                explicit_valence: vec![0, 0],
                implicit_hydrogens: vec![4, -1],
            },
        ),
        Err(AdjustHsError::Valence(
            ValenceError::ImplicitValenceCacheNotInitialized {
                atom: AtomId::new(1)
            }
        ))
    );

    let invalid = TopologyBlock {
        adjacency: AdjacencyList::from_topology(0, &[]),
        ..input
    };
    // Whole-state corruption is rejected by the explicit model/runtime
    // audit, not by the chemistry algorithm being exercised above.
    assert_eq!(
        invalid.validate(),
        Err(cosmolkit_model::TopologyValidationError::AdjacencyMismatch),
    );
}

#[test]
fn sanitize_pipeline_flag_vocabulary_default_unknown_bits_and_empty_stage_matrix_are_exact() {
    let cases = [
        (SanitizeOperations::NONE, SanitizeStage::None, 0x000),
        (SanitizeOperations::CLEANUP, SanitizeStage::Cleanup, 0x001),
        (
            SanitizeOperations::PROPERTIES,
            SanitizeStage::Properties,
            0x002,
        ),
        (
            SanitizeOperations::SYMM_RINGS,
            SanitizeStage::SymmRings,
            0x004,
        ),
        (SanitizeOperations::KEKULIZE, SanitizeStage::Kekulize, 0x008),
        (
            SanitizeOperations::FIND_RADICALS,
            SanitizeStage::FindRadicals,
            0x010,
        ),
        (
            SanitizeOperations::SET_AROMATICITY,
            SanitizeStage::SetAromaticity,
            0x020,
        ),
        (
            SanitizeOperations::SET_CONJUGATION,
            SanitizeStage::SetConjugation,
            0x040,
        ),
        (
            SanitizeOperations::SET_HYBRIDIZATION,
            SanitizeStage::SetHybridization,
            0x080,
        ),
        (
            SanitizeOperations::CLEANUP_CHIRALITY,
            SanitizeStage::CleanupChirality,
            0x100,
        ),
        (
            SanitizeOperations::ADJUST_HS,
            SanitizeStage::AdjustHs,
            0x200,
        ),
        (
            SanitizeOperations::CLEANUP_ORGANOMETALLICS,
            SanitizeStage::CleanupOrganometallics,
            0x400,
        ),
        (
            SanitizeOperations::CLEANUP_ATROPISOMERS,
            SanitizeStage::CleanupAtropisomers,
            0x800,
        ),
    ];
    for (operation, stage, bits) in cases {
        assert_eq!(operation.bits(), bits);
        assert_eq!(stage as u32, bits);
        assert_eq!(SanitizeOperations::from_bits(bits).unwrap(), operation);
    }
    assert_eq!(SanitizeOperations::ALL.bits(), 0x0fff_ffff);
    assert_eq!(SanitizeOperations::default(), SanitizeOperations::ALL);
    assert_eq!(
        SanitizeParams::default().operations,
        SanitizeOperations::ALL
    );
    assert!(SanitizeOperations::NONE.is_empty());
    assert!(SanitizeOperations::ALL.contains(SanitizeOperations::CLEANUP_ATROPISOMERS));
    let selected = SanitizeOperations::CLEANUP | SanitizeOperations::KEKULIZE;
    assert_eq!(selected.bits(), 0x009);
    assert!(selected.contains(SanitizeOperations::CLEANUP));
    assert!(!selected.contains(SanitizeOperations::PROPERTIES));
    assert!(matches!(
        SanitizeOperations::from_bits(0x1000),
        Err(SanitizeError::InvalidOperations {
            bits: 0x1000,
            unknown_bits: 0x1000,
        })
    ));
    assert!(matches!(
        SanitizeOperations::from_bits(0x1000_0001),
        Err(SanitizeError::InvalidOperations {
            bits: 0x1000_0001,
            unknown_bits: 0x1000_0000,
        })
    ));
    assert_eq!(
        SanitizeOperations::from_bits(0x0fff_ffff).unwrap(),
        SanitizeOperations::ALL
    );

    let empty = TopologyBlock::default();
    for operations in cases
        .into_iter()
        .map(|(operation, _, _)| operation)
        .chain([SanitizeOperations::ALL])
    {
        assert_eq!(
            sanitize_topology(&empty, &SanitizeParams { operations })
                .unwrap()
                .topology,
            empty,
            "isolated operation bits 0x{:x}",
            operations.bits()
        );
    }
}

#[test]
fn sanitize_pipeline_clears_only_computed_properties_and_reports_property_before_kekulize() {
    let atom = AtomSpec::new(Element::C)
        .with_prop("user_atom", "keep")
        .unwrap()
        .with_computed_prop("computed_atom", "drop")
        .unwrap();
    let other = AtomSpec::new(Element::C);
    let bond = BondSpec::new(AtomId::new(0), AtomId::new(1), BondOrder::Single)
        .with_prop("user_bond", "keep")
        .unwrap()
        .with_computed_prop("computed_bond", "drop")
        .unwrap();
    let input = topology_from_specs(vec![atom, other], vec![bond]);
    let snapshot = input.clone();
    let output = sanitize_topology(
        &input,
        &SanitizeParams {
            operations: SanitizeOperations::NONE,
        },
    )
    .unwrap()
    .topology;
    assert_eq!(input, snapshot);
    assert_eq!(
        output.atoms[0].prop("user_atom"),
        Some(&PropertyValue::String("keep".to_owned().into()))
    );
    assert_eq!(output.atoms[0].prop("computed_atom"), None);
    assert_eq!(
        output.bonds[0].prop("user_bond"),
        Some(&PropertyValue::String("keep".to_owned().into()))
    );
    assert_eq!(output.bonds[0].prop("computed_bond"), None);

    let mut overvalent_specs = vec![AtomSpec::new(Element::C)];
    overvalent_specs.extend((0..5).map(|_| AtomSpec::new(Element::H)));
    overvalent_specs.push(
        AtomSpec::new(Element::C)
            .with_aromatic(true)
            .with_no_implicit(true),
    );
    let overvalent = topology_from_specs(
        overvalent_specs,
        (1..=5)
            .map(|neighbor| bond_spec(0, neighbor, BondOrder::Single))
            .collect(),
    );
    let before = overvalent.clone();

    assert!(
        sanitize_topology(
            &overvalent,
            &SanitizeParams {
                operations: SanitizeOperations::NONE,
            },
        )
        .is_ok()
    );
    assert!(matches!(
        sanitize_topology(
            &overvalent,
            &SanitizeParams {
                operations: SanitizeOperations::PROPERTIES | SanitizeOperations::KEKULIZE,
            },
        ),
        Err(SanitizeError::Properties {
            stage: SanitizeStage::Properties,
            ..
        })
    ));
    assert_eq!(overvalent, before);

    let aromatic_not_in_ring = topology_from_specs(
        vec![
            AtomSpec::new(Element::C)
                .with_aromatic(true)
                .with_no_implicit(true),
        ],
        Vec::new(),
    );
    assert!(matches!(
        sanitize_topology(
            &aromatic_not_in_ring,
            &SanitizeParams {
                operations: SanitizeOperations::KEKULIZE,
            },
        ),
        Err(SanitizeError::Kekulize {
            stage: SanitizeStage::Kekulize,
            ..
        })
    ));

    let invalid = TopologyBlock {
        adjacency: AdjacencyList::from_topology(0, &[]),
        ..input
    };
    // Whole-state corruption is rejected by the explicit model/runtime
    // audit, not by the chemistry algorithm being exercised above.
    assert_eq!(
        invalid.validate(),
        Err(cosmolkit_model::TopologyValidationError::AdjacencyMismatch),
    );
}

#[test]
fn sanitize_pipeline_cleanup_stages_are_independent_and_precede_strict_properties() {
    let combined = topology_from_specs(
        vec![
            atom_spec(6),
            atom_spec(7),
            atom_spec(8),
            atom_spec(8),
            atom_spec(7),
            atom_spec(6),
            atom_spec(6),
            atom_spec(6),
            atom_spec(26),
        ],
        vec![
            bond_spec(0, 1, BondOrder::Single),
            bond_spec(1, 2, BondOrder::Double),
            bond_spec(1, 3, BondOrder::Double),
            bond_spec(4, 5, BondOrder::Single),
            bond_spec(4, 6, BondOrder::Single),
            bond_spec(4, 7, BondOrder::Single),
            bond_spec(4, 8, BondOrder::Single),
        ],
    );
    let snapshot = combined.clone();

    let charge_only = sanitize_topology(
        &combined,
        &SanitizeParams {
            operations: SanitizeOperations::CLEANUP,
        },
    )
    .unwrap()
    .topology;
    assert_eq!(charge_only.atoms[1].formal_charge(), 1);
    assert_eq!(charge_only.bonds[1].order(), BondOrder::Single);
    assert_eq!(charge_only.bonds[6].order(), BondOrder::Single);

    let organometallic_only = sanitize_topology(
        &combined,
        &SanitizeParams {
            operations: SanitizeOperations::CLEANUP_ORGANOMETALLICS,
        },
    )
    .unwrap();
    assert!(organometallic_only.final_rings.is_none());
    let organometallic_only = organometallic_only.topology;
    assert_eq!(organometallic_only.atoms[1].formal_charge(), 0);
    assert_eq!(organometallic_only.bonds[1].order(), BondOrder::Double);
    assert_eq!(organometallic_only.bonds[6].order(), BondOrder::Dative);

    let both_with_strict = sanitize_topology(
        &combined,
        &SanitizeParams {
            operations: SanitizeOperations::CLEANUP
                | SanitizeOperations::CLEANUP_ORGANOMETALLICS
                | SanitizeOperations::PROPERTIES,
        },
    )
    .unwrap()
    .topology;
    assert_eq!(both_with_strict.atoms[1].formal_charge(), 1);
    assert_eq!(both_with_strict.bonds[1].order(), BondOrder::Single);
    assert_eq!(both_with_strict.bonds[6].order(), BondOrder::Dative);
    assert_eq!(combined, snapshot);
}

#[test]
fn sanitize_pipeline_materializes_each_perception_and_cleanup_stage_in_stable_order() {
    let aromatic_input = aromatic_cycle(6);
    let cache_only = sanitize_topology(
        &aromatic_input,
        &SanitizeParams {
            operations: SanitizeOperations::NONE,
        },
    )
    .unwrap();
    let direct_kekulize = kekulize(
        &cache_only.topology,
        &KekulizeParams {
            mark_atoms_bonds: true,
            canonical: false,
            max_backtracks: KekulizeParams::default().max_backtracks,
        },
    )
    .unwrap()
    .topology;
    let sanitized_kekulize = sanitize_topology(
        &aromatic_input,
        &SanitizeParams {
            operations: SanitizeOperations::KEKULIZE,
        },
    )
    .unwrap()
    .topology;
    assert_eq!(sanitized_kekulize, direct_kekulize);
    assert!(
        sanitized_kekulize
            .atoms
            .iter()
            .all(|atom| !atom.is_aromatic())
    );
    assert!(
        sanitized_kekulize
            .bonds
            .iter()
            .all(|bond| !bond.is_aromatic())
    );

    let radical_input = topology_from_specs(
        vec![
            AtomSpec::new(Element::C)
                .with_no_implicit(true)
                .with_explicit_hydrogens(3),
        ],
        Vec::new(),
    );
    let radical_output = sanitize_topology(
        &radical_input,
        &SanitizeParams {
            operations: SanitizeOperations::FIND_RADICALS,
        },
    )
    .unwrap()
    .topology;
    assert_eq!(radical_output.atoms[0].radical_electrons(), 1);

    let benzene = alternating_cycle((0..6).map(|_| AtomSpec::new(Element::C)).collect());
    let aromatic_output = sanitize_topology(
        &benzene,
        &SanitizeParams {
            operations: SanitizeOperations::SET_AROMATICITY,
        },
    )
    .unwrap()
    .topology;
    assert!(aromatic_output.atoms.iter().all(Atom::is_aromatic));
    assert!(aromatic_output.bonds.iter().all(Bond::is_aromatic));

    let conjugated_output = sanitize_topology(
        &benzene,
        &SanitizeParams {
            operations: SanitizeOperations::SET_CONJUGATION,
        },
    )
    .unwrap()
    .topology;
    assert!(conjugated_output.bonds.iter().all(Bond::is_conjugated));

    let ethene = topology_from_specs(
        vec![AtomSpec::new(Element::C), AtomSpec::new(Element::C)],
        vec![bond_spec(0, 1, BondOrder::Double)],
    );
    let hybridized_output = sanitize_topology(
        &ethene,
        &SanitizeParams {
            operations: SanitizeOperations::SET_HYBRIDIZATION,
        },
    )
    .unwrap()
    .topology;
    assert_eq!(
        hybridized_output.atoms[0].hybridization(),
        Hybridization::Sp2
    );
    assert_eq!(
        hybridized_output.atoms[1].hybridization(),
        Hybridization::Sp2
    );

    let atrop_input = topology_from_specs(
        vec![
            AtomSpec::new(Element::C).with_hybridization(Hybridization::Sp3),
            AtomSpec::new(Element::C).with_hybridization(Hybridization::Sp2),
        ],
        vec![
            BondSpec::new(AtomId::new(0), AtomId::new(1), BondOrder::Single)
                .with_stereo(BondStereo::AtropCw),
        ],
    );
    let atrop_output = sanitize_topology(
        &atrop_input,
        &SanitizeParams {
            operations: SanitizeOperations::CLEANUP_ATROPISOMERS,
        },
    )
    .unwrap()
    .topology;
    assert_eq!(atrop_output.bonds[0].stereo(), BondStereo::None);

    let chirality_input = topology_from_specs(
        vec![
            AtomSpec::new(Element::C)
                .with_chiral_tag(ChiralTag::TetrahedralCw)
                .with_hybridization(Hybridization::Sp2),
        ],
        Vec::new(),
    );
    let chirality_output = sanitize_topology(
        &chirality_input,
        &SanitizeParams {
            operations: SanitizeOperations::CLEANUP_CHIRALITY,
        },
    )
    .unwrap()
    .topology;
    assert_eq!(
        chirality_output.atoms[0].chiral_tag(),
        ChiralTag::Unspecified
    );

    let pyrrole = topology_from_specs(
        std::iter::once(AtomSpec::new(Element::N))
            .chain((0..4).map(|_| AtomSpec::new(Element::C)))
            .collect(),
        vec![
            bond_spec(0, 1, BondOrder::Single),
            bond_spec(1, 2, BondOrder::Double),
            bond_spec(2, 3, BondOrder::Single),
            bond_spec(3, 4, BondOrder::Double),
            bond_spec(4, 0, BondOrder::Single),
        ],
    );
    let adjusted = sanitize_topology(
        &pyrrole,
        &SanitizeParams {
            operations: SanitizeOperations::SET_AROMATICITY | SanitizeOperations::ADJUST_HS,
        },
    )
    .unwrap()
    .topology;
    assert!(adjusted.atoms[0].is_aromatic());
    assert_eq!(adjusted.atoms[0].explicit_hydrogens(), 1);
}

#[test]
fn sanitize_final_valence_kekulize_early_return_has_no_refreshed_rows() {
    let empty = topology_from_specs(Vec::new(), Vec::new());
    let nonaromatic = topology_from_specs(vec![AtomSpec::new(Element::C)], Vec::new());
    let aromatic = aromatic_cycle(6);
    let mut calls = 0;
    for mark_atoms_bonds in [false, true] {
        for canonical in [false, true] {
            let params = KekulizeParams {
                mark_atoms_bonds,
                canonical,
                ..Default::default()
            };
            for input in [&empty, &nonaromatic] {
                let result = kekulize(input, &params).unwrap();
                calls += 1;
                assert_eq!(result.topology, *input);
                // The empty atoms-none return precedes preparation; selected
                // carbon writes E=0/I=4 before the nonaromatic early return.
                if input.atoms.is_empty() {
                    assert_eq!(result.final_valence, None);
                } else {
                    assert_eq!(
                        result.final_valence,
                        Some(ValenceAssignment {
                            explicit_valence: vec![0],
                            implicit_hydrogens: vec![4],
                        })
                    );
                }
                assert!(result.refreshed_valence_atoms.is_empty());
            }
            let result =
                crate::kekulize_selected_fragment(&aromatic, &[false; 6], &[true; 6], &params)
                    .unwrap();
            calls += 1;
            assert_eq!(result.topology, aromatic);
            assert_eq!(result.final_valence, None);
            assert!(result.refreshed_valence_atoms.is_empty());
        }
    }
    assert_eq!(calls, 12);
}

#[test]
fn sanitize_final_valence_aromatic_n_p_h_stage_product_preserves_source_hydrogens() {
    // Fixed reference rows: pinned RDKit MolOps::sanitizeMol, Kekulize.cpp
    // lines 772-779, and adjustHs; [nH]/[pH] at both source indices 0 and 3.
    // The KEKULIZE x SET_AROMATICITY x ADJUST_HS x PROPERTIES product is
    // complete, supplemented by NONE/PROPERTIES/ALL named profiles.
    let mut calls = 0;
    for element in [Element::N, Element::P] {
        for hetero_index in [0, 3] {
            let input = topology_from_specs(
                (0..5)
                    .map(|index| {
                        if index == hetero_index {
                            AtomSpec::new(element)
                                .with_aromatic(true)
                                .with_explicit_hydrogens(1)
                                .with_no_implicit(true)
                        } else {
                            AtomSpec::new(Element::C).with_aromatic(true)
                        }
                    })
                    .collect(),
                (0..5)
                    .map(|index| {
                        bond_spec(index, (index + 1) % 5, BondOrder::Aromatic).with_aromatic(true)
                    })
                    .collect(),
            );
            let snapshot = input.clone();
            let mut profiles = vec![
                SanitizeOperations::ALL,
                SanitizeOperations::PROPERTIES,
                SanitizeOperations::NONE,
                SanitizeOperations::KEKULIZE,
                SanitizeOperations::from_bits(0x0fff & !SanitizeOperations::PROPERTIES.bits())
                    .unwrap(),
            ];
            for kekulize_stage in [SanitizeOperations::NONE, SanitizeOperations::KEKULIZE] {
                for aromaticity_stage in [
                    SanitizeOperations::NONE,
                    SanitizeOperations::SET_AROMATICITY,
                ] {
                    for adjust_stage in [SanitizeOperations::NONE, SanitizeOperations::ADJUST_HS] {
                        for properties_stage in
                            [SanitizeOperations::NONE, SanitizeOperations::PROPERTIES]
                        {
                            profiles.push(
                                kekulize_stage
                                    | aromaticity_stage
                                    | adjust_stage
                                    | properties_stage,
                            );
                        }
                    }
                }
            }
            for operations in profiles {
                let output = sanitize_topology(&input, &SanitizeParams { operations }).unwrap();
                calls += 1;
                let hetero = &output.topology.atoms[hetero_index];
                let kekulized = operations.contains(SanitizeOperations::KEKULIZE);
                let rearomatized = operations.contains(SanitizeOperations::SET_AROMATICITY);
                let adjusted = operations.contains(SanitizeOperations::ADJUST_HS);
                let expected_explicit_h = u8::from(!kekulized || rearomatized && adjusted);
                assert_eq!(
                    hetero.explicit_hydrogens(),
                    expected_explicit_h,
                    "{element:?} index={hetero_index} {operations:?}"
                );
                assert_eq!(hetero.no_implicit(), !kekulized);
                assert_eq!(hetero.is_aromatic(), !kekulized || rearomatized);
                if operations.contains(SanitizeOperations::PROPERTIES) {
                    let valence = output.final_valence.unwrap();
                    assert_eq!(
                        valence.explicit_valence[hetero_index],
                        if kekulized && !rearomatized { 2 } else { 3 }
                    );
                    assert_eq!(
                        valence.implicit_hydrogens[hetero_index],
                        i32::from(kekulized && !rearomatized)
                    );
                    let total_h = output
                        .topology
                        .atoms
                        .iter()
                        .enumerate()
                        .map(|(index, atom)| {
                            i32::from(atom.explicit_hydrogens()) + valence.implicit_hydrogens[index]
                        })
                        .sum::<i32>();
                    // Without adjustHs after rearomatization, the source
                    // intentionally loses H; never claim that partial profile
                    // has the same formula as the complete ALL pipeline.
                    assert_eq!(
                        total_h,
                        if kekulized && rearomatized && !adjusted {
                            4
                        } else {
                            5
                        }
                    );
                } else {
                    assert_eq!(output.final_valence, None);
                }
                output.topology.validate().unwrap();
                assert_eq!(input, snapshot);
            }
            for mark_atoms_bonds in [false, true] {
                let result = kekulize(
                    &input,
                    &KekulizeParams {
                        mark_atoms_bonds,
                        canonical: false,
                        ..Default::default()
                    },
                )
                .unwrap();
                assert!(result.final_valence.is_some());
                assert_eq!(
                    result.refreshed_valence_atoms,
                    if mark_atoms_bonds {
                        vec![AtomId::new(hetero_index)]
                    } else {
                        vec![]
                    }
                );
                if mark_atoms_bonds {
                    let valence = result.final_valence.unwrap();
                    assert_eq!(valence.explicit_valence[hetero_index], 2);
                    assert_eq!(valence.implicit_hydrogens[hetero_index], 1);
                }
                assert_eq!(input, snapshot);
            }
        }
    }
    assert_eq!(calls, 84);
}

#[test]
fn sanitize_final_valence_stage_product_matches_only_the_returned_topology() {
    let ethanol = topology_from_specs(
        vec![atom_spec(6), atom_spec(6), atom_spec(8)],
        vec![
            bond_spec(0, 1, BondOrder::Single),
            bond_spec(1, 2, BondOrder::Single),
        ],
    );
    let benzene = aromatic_cycle(6);
    let pyrrole = topology_from_specs(
        std::iter::once(AtomSpec::new(Element::N))
            .chain((0..4).map(|_| AtomSpec::new(Element::C)))
            .collect(),
        vec![
            bond_spec(0, 1, BondOrder::Single),
            bond_spec(1, 2, BondOrder::Double),
            bond_spec(2, 3, BondOrder::Single),
            bond_spec(3, 4, BondOrder::Double),
            bond_spec(4, 0, BondOrder::Single),
        ],
    );
    let stages = [
        SanitizeOperations::ALL,
        SanitizeOperations::PROPERTIES,
        SanitizeOperations::NONE,
        SanitizeOperations::KEKULIZE,
    ];
    let mut calls = 0;
    for input in [&ethanol, &benzene, &pyrrole] {
        let snapshot = input.clone();
        for operations in stages {
            let output = sanitize_topology(input, &SanitizeParams { operations }).unwrap();
            calls += 1;
            if operations.contains(SanitizeOperations::PROPERTIES) {
                let expected = assign_valence_with_options_for_topology(
                    &output.topology,
                    ValenceModel::RdkitLike,
                    true,
                )
                .unwrap();
                assert_eq!(output.final_valence, Some(expected), "{operations:?}");
            } else {
                assert_eq!(output.final_valence, None, "{operations:?}");
            }
            output.topology.validate().unwrap();
            assert_eq!(input, &snapshot);
        }
    }
    assert_eq!(calls, 12);
    let adjusted = sanitize_topology(&pyrrole, &SanitizeParams::default()).unwrap();
    assert_eq!(adjusted.topology.atoms[0].explicit_hydrogens(), 1);
    assert_eq!(adjusted.final_valence.unwrap().implicit_hydrogens[0], 0);
}

#[test]
fn sanitize_pipeline_all_matches_all_named_stages_and_is_deterministic_and_atomic() {
    let benzene = alternating_cycle((0..6).map(|_| AtomSpec::new(Element::C)).collect());
    let snapshot = benzene.clone();
    let named = SanitizeOperations::CLEANUP
        | SanitizeOperations::PROPERTIES
        | SanitizeOperations::SYMM_RINGS
        | SanitizeOperations::KEKULIZE
        | SanitizeOperations::FIND_RADICALS
        | SanitizeOperations::SET_AROMATICITY
        | SanitizeOperations::SET_CONJUGATION
        | SanitizeOperations::SET_HYBRIDIZATION
        | SanitizeOperations::CLEANUP_CHIRALITY
        | SanitizeOperations::ADJUST_HS
        | SanitizeOperations::CLEANUP_ORGANOMETALLICS
        | SanitizeOperations::CLEANUP_ATROPISOMERS;
    assert_eq!(named.bits(), 0x0fff);

    let first = sanitize_topology(
        &benzene,
        &SanitizeParams {
            operations: SanitizeOperations::ALL,
        },
    )
    .unwrap()
    .topology;
    let second = sanitize_topology(
        &benzene,
        &SanitizeParams {
            operations: SanitizeOperations::ALL,
        },
    )
    .unwrap()
    .topology;
    let named_output = sanitize_topology(&benzene, &SanitizeParams { operations: named })
        .unwrap()
        .topology;
    assert_eq!(first, second);
    assert_eq!(first, named_output);
    assert_eq!(benzene, snapshot);
    assert_eq!(
        first.atoms.iter().map(Atom::id).collect::<Vec<_>>(),
        (0..6).map(AtomId::new).collect::<Vec<_>>()
    );
    assert_eq!(
        first.bonds.iter().map(Bond::id).collect::<Vec<_>>(),
        (0..6).map(BondId::new).collect::<Vec<_>>()
    );
    assert_eq!(first.adjacency, benzene.adjacency);
    first.validate().unwrap();
}

#[test]
fn chemistry_problem_detection_returns_zero_for_valid_benzene_and_preserves_input() {
    let input = aromatic_cycle(6);
    let snapshot = input.clone();

    let first = detect_chemistry_problems(&input, &SanitizeParams::default()).unwrap();
    let second = detect_chemistry_problems(&input, &SanitizeParams::default()).unwrap();

    assert!(first.problems.is_empty());
    assert!(second.problems.is_empty());
    assert_eq!(input, snapshot);
}

#[test]
fn chemistry_problem_detection_collects_source_rows_then_kekulize_in_exact_order() {
    // Unsanitized source case: CO(C)CFCc1cc1. Atom 1 is overvalent O, atom 4
    // is overvalent F, and atoms 6/7/8 form the non-kekulizable aromatic ring.
    let input = topology_from_specs(
        vec![
            atom_spec(6),
            atom_spec(8),
            atom_spec(6),
            atom_spec(6),
            atom_spec(9),
            atom_spec(6),
            AtomSpec::new(Element::C).with_aromatic(true),
            AtomSpec::new(Element::C).with_aromatic(true),
            AtomSpec::new(Element::C).with_aromatic(true),
        ],
        vec![
            bond_spec(0, 1, BondOrder::Single),
            bond_spec(1, 2, BondOrder::Single),
            bond_spec(1, 3, BondOrder::Single),
            bond_spec(3, 4, BondOrder::Single),
            bond_spec(4, 5, BondOrder::Single),
            bond_spec(5, 6, BondOrder::Single),
            BondSpec::new(AtomId::new(6), AtomId::new(7), BondOrder::Aromatic).with_aromatic(true),
            BondSpec::new(AtomId::new(7), AtomId::new(8), BondOrder::Aromatic).with_aromatic(true),
            BondSpec::new(AtomId::new(8), AtomId::new(6), BondOrder::Aromatic).with_aromatic(true),
        ],
    );
    let snapshot = input.clone();

    let report = detect_chemistry_problems(&input, &SanitizeParams::default()).unwrap();
    assert_eq!(report.problems.len(), 3);
    assert_eq!(report.problems[0].operation, SanitizeStage::Properties);
    assert!(matches!(
        &report.problems[0].error,
        ChemistryProblemError::Valence(ValenceError::InvalidValence {
            atom,
            atomic_number: 8,
            formal_charge: 0,
            phase: ValencePhase::Explicit,
            calculated: Some(3),
            ..
        }) if *atom == AtomId::new(1)
    ));
    assert_eq!(report.problems[1].operation, SanitizeStage::Properties);
    assert!(matches!(
        &report.problems[1].error,
        ChemistryProblemError::Valence(ValenceError::InvalidValence {
            atom,
            atomic_number: 9,
            formal_charge: 0,
            phase: ValencePhase::Explicit,
            calculated: Some(2),
            ..
        }) if *atom == AtomId::new(4)
    ));
    assert_eq!(report.problems[2].operation, SanitizeStage::Kekulize);
    assert!(matches!(
        &report.problems[2].error,
        ChemistryProblemError::Kekulize(KekulizeError::NotKekulizable {
            problem_atoms,
        }) if problem_atoms == &vec![AtomId::new(6), AtomId::new(7), AtomId::new(8)]
    ));

    let repeated = detect_chemistry_problems(&input, &SanitizeParams::default()).unwrap();
    assert_eq!(format!("{report:?}"), format!("{repeated:?}"));
    assert_eq!(input, snapshot);
}

#[test]
fn chemistry_problem_detection_reports_non_ring_aromatic_atom_as_typed_kekulize_problem() {
    let input = topology_from_specs(
        vec![
            AtomSpec::new(Element::C)
                .with_aromatic(true)
                .with_no_implicit(true),
        ],
        Vec::new(),
    );
    let snapshot = input.clone();
    let report = detect_chemistry_problems(
        &input,
        &SanitizeParams {
            operations: SanitizeOperations::KEKULIZE,
        },
    )
    .unwrap();

    assert_eq!(report.problems.len(), 1);
    assert_eq!(report.problems[0].operation, SanitizeStage::Kekulize);
    assert!(matches!(
        &report.problems[0].error,
        ChemistryProblemError::Kekulize(KekulizeError::AromaticAtomOutsideRing { atom })
            if *atom == AtomId::new(0)
    ));
    assert_eq!(input, snapshot);
}

#[test]
fn chemistry_problem_detection_accepts_other_bonds_but_rejects_invalid_topology_at_audit() {
    let other_bond = topology_from_specs(
        vec![atom_spec(7), atom_spec(6)],
        vec![bond_spec(0, 1, BondOrder::Other)],
    );
    let report = detect_chemistry_problems(
        &other_bond,
        &SanitizeParams {
            operations: SanitizeOperations::CLEANUP,
        },
    )
    .unwrap();
    assert!(report.problems.is_empty());

    let valid = topology_from_specs(vec![atom_spec(6)], Vec::new());
    let invalid = TopologyBlock {
        adjacency: AdjacencyList::from_topology(0, &[]),
        ..valid
    };
    // Whole-state corruption is rejected by the explicit model/runtime
    // audit, not by the chemistry algorithm being exercised above.
    assert_eq!(
        invalid.validate(),
        Err(cosmolkit_model::TopologyValidationError::AdjacencyMismatch),
    );
}

#[test]
fn chemistry_problem_detection_honors_flag_independence_and_non_strict_fallback() {
    let organometallic_candidate = topology_from_specs(
        vec![
            atom_spec(7),
            atom_spec(6),
            atom_spec(6),
            atom_spec(6),
            atom_spec(26),
        ],
        vec![
            bond_spec(0, 1, BondOrder::Single),
            bond_spec(0, 2, BondOrder::Single),
            bond_spec(0, 3, BondOrder::Single),
            bond_spec(0, 4, BondOrder::Single),
        ],
    );
    let report = detect_chemistry_problems(
        &organometallic_candidate,
        &SanitizeParams {
            operations: SanitizeOperations::CLEANUP_ORGANOMETALLICS
                | SanitizeOperations::PROPERTIES,
        },
    )
    .unwrap();
    assert_eq!(report.problems.len(), 1);
    assert!(matches!(
        &report.problems[0].error,
        ChemistryProblemError::Valence(ValenceError::InvalidValence { atom, .. })
            if *atom == AtomId::new(0)
    ));

    let mut atoms = vec![atom_spec(6)];
    atoms.extend((0..5).map(|_| atom_spec(1)));
    let overvalent = topology_from_specs(
        atoms,
        (1..=5)
            .map(|neighbor| bond_spec(0, neighbor, BondOrder::Single))
            .collect(),
    );
    let ignored_stages = SanitizeOperations::SYMM_RINGS
        | SanitizeOperations::FIND_RADICALS
        | SanitizeOperations::SET_AROMATICITY
        | SanitizeOperations::SET_CONJUGATION
        | SanitizeOperations::SET_HYBRIDIZATION
        | SanitizeOperations::CLEANUP_CHIRALITY
        | SanitizeOperations::ADJUST_HS
        | SanitizeOperations::CLEANUP_ATROPISOMERS;
    let report = detect_chemistry_problems(
        &overvalent,
        &SanitizeParams {
            operations: ignored_stages,
        },
    )
    .unwrap();
    assert!(report.problems.is_empty());
}

// RDKit 2026.09.3, MolOps.cpp 609–719. The retry caller observes a
// different state from the ordinary detached API on failure.
#[test]
fn ccd_sanitize_failed_strict_check_keeps_nonmetal_cache_and_skips_copper() {
    let mut topology = topology_from_specs(
        [9, 6, 9, 9, 9, 9, 29]
            .map(|z| atom_spec(z).with_no_implicit(true))
            .into(),
        [0, 2, 3, 4, 5]
            .map(|i| bond_spec(1, i, BondOrder::Single))
            .into(),
    );
    let mut properties = cosmolkit_model::MoleculeProperties::default()
        .with_computed_prop("discard", 1_i32)
        .unwrap()
        .with_prop("retain", 2_i32)
        .unwrap();
    let mut rings = Some(crate::fast_find_rings(&topology).unwrap());
    let error = crate::source_sanitize_attempt(
        &mut topology,
        &mut properties,
        &mut rings,
        SanitizeOperations::ALL,
    )
    .unwrap_err();
    assert!(error.is_source_chemistry_failure());
    assert!(matches!(
        error,
        SanitizeError::Properties {
            stage: SanitizeStage::Properties,
            ..
        }
    ));
    let cache = ValenceAssignment::from_stored_fields(&topology.atoms);
    assert_eq!(cache.explicit_valence, [1, 5, 1, 1, 1, 1, -1]);
    assert_eq!(cache.implicit_hydrogens, [0, 0, 0, 0, 0, 0, -1]);
    assert_eq!(properties.prop("retain"), Some(&PropertyValue::Int(2)));
    assert_eq!(properties.prop("discard"), None);
    assert_eq!(properties.prop("numArom"), None);
    assert!(rings.is_none());
    let report = detect_chemistry_problems(&topology, &SanitizeParams::default()).unwrap();
    assert_eq!(report.problems.len(), 1);
    assert_eq!(
        report.problems[0].source_exception_type(),
        "AtomValenceException"
    );
    assert_eq!(
        ValenceAssignment::from_stored_fields(&topology.atoms),
        cache
    );
}

#[test]
fn ccd_sanitize_failed_kekulization_retains_orders_and_prior_valence_until_retry() {
    let mut topology = aromatic_cycle(5);
    let mut properties = cosmolkit_model::MoleculeProperties::default();
    let mut rings = None;
    let error = crate::source_sanitize_attempt(
        &mut topology,
        &mut properties,
        &mut rings,
        SanitizeOperations::ALL,
    )
    .unwrap_err();
    assert!(matches!(
        error,
        SanitizeError::Kekulize {
            source: KekulizeError::NotKekulizable { .. },
            ..
        }
    ));
    assert!(
        topology
            .bonds
            .iter()
            .all(|b| b.order() == BondOrder::Single && b.is_aromatic())
    );
    assert_eq!(rings.as_ref().unwrap().num_rings(), 1);
    let cache = ValenceAssignment::from_stored_fields(&topology.atoms);
    assert_eq!(cache.explicit_valence, [3; 5]);
    assert_eq!(cache.implicit_hydrogens, [1; 5]);
    assert!(
        detect_chemistry_problems(&topology, &SanitizeParams::default())
            .unwrap()
            .problems
            .is_empty()
    );
    crate::source_update_property_cache(&mut topology, false).unwrap();
    let cache = ValenceAssignment::from_stored_fields(&topology.atoms);
    assert_eq!(cache.explicit_valence, [2; 5]);
    assert_eq!(cache.implicit_hydrogens, [2; 5]);
    crate::source_sanitize_attempt(
        &mut topology,
        &mut properties,
        &mut rings,
        SanitizeOperations::ALL_EXCEPT_PROPERTIES,
    )
    .unwrap();
    assert!(topology.bonds.iter().all(|b| !b.is_aromatic()));
    assert_eq!(properties.prop("numArom"), Some(&PropertyValue::Int(0)));
}

#[test]
fn ccd_sanitize_success_reuses_graph_buffers_and_matches_the_owned_result() {
    let mut graph = alternating_cycle(vec![atom_spec(6); 6]);
    let owned = graph.clone();
    let buffers = |t: &TopologyBlock| {
        (
            t.atoms.as_ptr(),
            t.bonds.as_ptr(),
            t.adjacency.neighbors_of(0).as_ptr(),
        )
    };
    let original = buffers(&owned);
    let result = crate::sanitize_owned_topology(owned, &SanitizeParams::default()).unwrap();
    assert_eq!(buffers(&result.topology), original);
    let mut properties = cosmolkit_model::MoleculeProperties::default();
    let mut rings = None;
    let original = buffers(&graph);
    crate::source_sanitize_attempt(
        &mut graph,
        &mut properties,
        &mut rings,
        SanitizeOperations::ALL,
    )
    .unwrap();
    assert_eq!(buffers(&graph), original);
    assert_eq!(graph, result.topology);
    assert_eq!(rings, result.final_rings);
    assert_eq!(properties.prop("numArom"), Some(&PropertyValue::Int(1)));
    assert!(properties.is_prop_computed("numArom").unwrap());
    crate::source_kekulize_preserving_aromatic_flags(&mut graph, &mut rings).unwrap();
    assert_eq!(buffers(&graph), original);
    assert!(graph.bonds.iter().all(|b| b.is_aromatic()));
    assert!(graph.atoms.iter().all(|a| a.is_aromatic()));
    use BondOrder::{Double, Single};
    assert_eq!(
        graph.bonds.iter().map(Bond::order).collect::<Vec<_>>(),
        [Single, Double, Single, Double, Single, Double]
    );
}

#[test]
fn ccd_sanitize_unsupported_internal_state_is_not_a_source_exception() {
    let error = SanitizeError::Rings {
        stage: SanitizeStage::SymmRings,
        source: crate::RingFindingError::UnsupportedBranch {
            reason: "unavailable algorithm",
        },
    };
    assert!(!error.is_source_chemistry_failure());
    let error = SanitizeError::Cleanup {
        stage: SanitizeStage::CleanupOrganometallics,
        source: crate::CleanupError::Valence(ValenceError::PeriodicTableLookup {
            atomic_number: 6,
            field: "valences",
        }),
    };
    assert!(!error.is_source_chemistry_failure());
}
