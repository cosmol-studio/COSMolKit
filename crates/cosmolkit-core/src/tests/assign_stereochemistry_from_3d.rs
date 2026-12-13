//! Fixed RDKit 2026.09.3 AssignStereochemistryFrom3D observations with
//! default legacy perception, insertion order, and deliberately unsorted IDs.

use crate::{
    StereoFrom3DError, StructureTagParams, ValenceAssignment, assign_stereochemistry_from_3d,
};
use cosmolkit_model::{
    Atom, AtomId, AtomSpec, Bond, BondId, BondSpec, Conformer3D, MoleculeProperties, PropertyValue,
    TopologyBlock,
};
use cosmolkit_types::{BondDirection, BondOrder, BondStereo, ChiralTag, Element};

fn graph(elements: &[Element], edges: &[(usize, usize, BondOrder)]) -> TopologyBlock {
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &element)| Atom::from_spec(AtomId::new(i), AtomSpec::new(element)))
        .collect();
    let bonds = edges
        .iter()
        .enumerate()
        .map(|(i, &(a, b, order))| {
            Bond::from_spec(
                BondId::new(i),
                BondSpec::new(AtomId::new(a), AtomId::new(b), order),
            )
        })
        .collect();
    TopologyBlock::try_from_parts(atoms, bonds, vec![], vec![]).unwrap()
}

fn tetrahedron() -> TopologyBlock {
    graph(
        &[Element::C, Element::F, Element::CL, Element::BR, Element::I],
        &[
            (0, 1, BondOrder::Single),
            (0, 2, BondOrder::Single),
            (0, 3, BondOrder::Single),
            (0, 4, BondOrder::Single),
        ],
    )
}

fn tetra_conformer(id: usize, z: f64) -> Conformer3D {
    Conformer3D::new(
        id,
        vec![
            [0.; 3],
            [1., 1., z],
            [-1., -1., z],
            [-1., 1., -z],
            [1., -1., -z],
        ],
        z != 0.,
    )
}

#[test]
fn no_conformer_and_flat_selection_return_before_cache_or_property_changes() {
    let topology = tetrahedron();
    let flat_first = [tetra_conformer(7, 0.), tetra_conformer(3, -1.)];
    let before = MoleculeProperties::default()
        .with_prop("_needsDetectBondStereo", 1_i32)
        .unwrap();
    let mut properties = before.clone();
    let mut rings = None;
    for (confs, id) in [(&[][..], 99), (&flat_first[..], -1), (&flat_first[..], 7)] {
        let result = assign_stereochemistry_from_3d(
            topology.clone(),
            confs,
            &mut properties,
            &mut rings,
            &StructureTagParams {
                conformer_id: id,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(result, topology);
        assert!(
            result
                .atoms
                .iter()
                .all(crate::valence::source_atom_needs_cache_update)
        );
    }
    let error = assign_stereochemistry_from_3d(
        topology,
        &flat_first,
        &mut properties,
        &mut rings,
        &StructureTagParams {
            conformer_id: 0,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(matches!(
        error,
        StereoFrom3DError::ConformerNotFound { requested: 0 }
    ));
    assert_eq!(error.to_string(), "Bad Conformer Id");
    assert!(rings.is_none());
    assert_eq!(properties, before);
}

#[test]
fn selected_geometry_produces_tags_possible_centers_and_final_legacy_labels() {
    let confs = [tetra_conformer(7, 1.), tetra_conformer(3, -1.)];
    for (id, tag, label) in [
        (-2, ChiralTag::TetrahedralCw, "R"),
        (3, ChiralTag::TetrahedralCcw, "S"),
    ] {
        let mut properties = MoleculeProperties::default()
            .with_prop("_needsDetectBondStereo", 1_i32)
            .unwrap();
        let mut rings = None;
        let result = assign_stereochemistry_from_3d(
            tetrahedron(),
            &confs,
            &mut properties,
            &mut rings,
            &StructureTagParams {
                conformer_id: id,
                ..Default::default()
            },
        )
        .unwrap();
        let center = &result.atoms[0];
        assert_eq!(center.chiral_tag(), tag);
        assert_eq!(center.prop("_CIPCode"), Some(&PropertyValue::from(label)));
        for key in ["_ChiralityPossible", "_NonExplicit3DChirality"] {
            assert_eq!(center.prop(key), Some(&PropertyValue::Int(1)));
        }
        assert_eq!(
            properties.prop("_StereochemDone"),
            Some(&PropertyValue::Int(1))
        );
        assert!(properties.is_prop_computed("_StereochemDone").unwrap());
        assert_eq!(properties.prop("_needsDetectBondStereo"), None);
        assert!(rings.unwrap().is_symm_sssr());
    }
}

#[test]
fn replace_controls_both_explicit_tags_and_cleaning_even_when_already_done() {
    for replace in [false, true] {
        let mut topology = tetrahedron();
        topology.atoms[0].set_chiral_tag(ChiralTag::TetrahedralCw);
        topology.atoms[0].set_prop("_CIPCode", "sentinel").unwrap();
        let mut properties = MoleculeProperties::default()
            .with_computed_prop("_StereochemDone", 1_i32)
            .unwrap();
        let result = assign_stereochemistry_from_3d(
            topology,
            &[tetra_conformer(3, -1.)],
            &mut properties,
            &mut None,
            &StructureTagParams {
                replace_existing_tags: replace,
                ..Default::default()
            },
        )
        .unwrap();
        let center = &result.atoms[0];
        assert_eq!(
            center.chiral_tag(),
            if replace {
                ChiralTag::TetrahedralCcw
            } else {
                ChiralTag::TetrahedralCw
            }
        );
        assert_eq!(
            center.prop("_CIPCode"),
            Some(&PropertyValue::from(if replace { "S" } else { "sentinel" }))
        );
        assert_eq!(center.prop("_ChiralityPossible").is_some(), replace);
        assert_eq!(center.prop("_NonExplicit3DChirality"), None);
        assert_eq!(center.prop("_CIPRank"), Some(&PropertyValue::UInt(0)));
    }
}

#[test]
fn alkene_directions_precede_final_ez_assignment_and_nonreplacement_preserves_e() {
    use BondDirection::{EndDownRight, EndUpRight};
    use BondOrder::{Double, Single};
    let conf = |id, y| {
        Conformer3D::new(
            id,
            vec![[-1., 1., 0.], [0.; 3], [1., 0., 0.], [2., y, 0.]],
            true,
        )
    };
    let conformers = [conf(7, 1.), conf(3, -1.)];
    let refs = [AtomId::new(0), AtomId::new(3)];
    for (id, seed, replace, expected, last) in [
        (-1, false, true, BondStereo::Z, EndDownRight),
        (3, false, true, BondStereo::E, EndUpRight),
        (7, true, true, BondStereo::Z, EndDownRight),
        (7, true, false, BondStereo::E, EndDownRight),
    ] {
        let mut topology = graph(
            &[Element::F, Element::C, Element::C, Element::F],
            &[(0, 1, Single), (1, 2, Double), (2, 3, Single)],
        );
        if seed {
            topology.bonds[1].set_stereo_atoms(Some(refs));
            topology.bonds[1].set_stereo(BondStereo::E).unwrap();
        }
        let result = assign_stereochemistry_from_3d(
            topology,
            &conformers,
            &mut MoleculeProperties::default(),
            &mut None,
            &StructureTagParams {
                conformer_id: id,
                replace_existing_tags: replace,
            },
        )
        .unwrap();
        assert_eq!(result.bonds[0].direction(), EndUpRight);
        assert_eq!(result.bonds[1].direction(), BondDirection::None);
        assert_eq!(result.bonds[2].direction(), last);
        assert_eq!(result.bonds[1].stereo(), expected);
        assert_eq!(result.bonds[1].stereo_atoms(), Some(refs));
        let cache = ValenceAssignment::from_stored_fields(&result.atoms);
        assert_eq!(cache.explicit_valence, [1, 3, 3, 1]);
        assert_eq!(cache.implicit_hydrogens, [0, 1, 1, 0]);
        for (atom, rank) in result.atoms.iter().zip([1, 0, 0, 1]) {
            assert_eq!(
                atom.prop("_CIPRank"),
                replace.then_some(PropertyValue::UInt(rank)).as_ref()
            );
        }
    }
}

#[test]
fn atropisomer_postprocessing_reads_first_conformer_even_when_second_was_selected() {
    use BondOrder::{Double, Single};
    let mut topology = graph(
        &[
            Element::C,
            Element::C,
            Element::C,
            Element::C,
            Element::F,
            Element::F,
        ],
        &[
            (0, 1, Single),
            (0, 2, Double),
            (1, 3, Double),
            (0, 4, Single),
            (1, 5, Single),
        ],
    );
    topology.bonds[0].set_stereo(BondStereo::AtropCw).unwrap();
    let conf = |id, s: f64| {
        Conformer3D::new(
            id,
            vec![
                [0.; 3],
                [1., 0., 0.],
                [-1., 1., 0.],
                [2., 0., s],
                [-1., -1., 0.],
                [2., 0., -s],
            ],
            true,
        )
    };
    // The selected conformer gives ATROPCCW at assignChiralTypesFrom3D.
    // Chirality.cpp 2265–2268 recomputes that axis using the first one.
    let result = assign_stereochemistry_from_3d(
        topology,
        &[conf(0, 1.), conf(1, -1.)],
        &mut MoleculeProperties::default(),
        &mut None,
        &StructureTagParams {
            conformer_id: 1,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(result.bonds[0].stereo(), BondStereo::AtropCw);
}
