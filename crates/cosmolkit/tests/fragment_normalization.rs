#![cfg(all(
    feature = "cap-standardization",
    feature = "cap-smiles",
    feature = "cap-valence"
))]
use cosmolkit::{
    AtomId, Conformer2D, Conformer3D, CoordinateBlock, CoordinateDimension, Molecule,
    MoleculeStandardizationError, PropertyValue, SmilesParseParams,
};

fn source_with_conformers(smiles: &str) -> Molecule {
    let parsed = if smiles.is_empty() {
        Molecule::new()
    } else {
        Molecule::from_smiles(smiles).unwrap()
    };
    let xs = (1..=parsed.num_atoms()).map(|row| row as f64);
    let coordinates = CoordinateBlock {
        conformers_2d: vec![Conformer2D::new(0, xs.clone().map(|x| [x, -x]).collect())],
        conformers_3d: vec![Conformer3D::new(
            1,
            xs.map(|x| [2. * x, -2. * x, 6. * x]).collect(),
            true,
        )],
        source_conformer_order: Some(vec![CoordinateDimension::TwoD, CoordinateDimension::ThreeD]),
        ..Default::default()
    };
    Molecule::from_parts(
        parsed.topology().clone(),
        coordinates,
        parsed
            .properties()
            .clone()
            .with_prop("ordinary", "keep")
            .unwrap(),
    )
    .unwrap()
}

fn positions(molecule: &Molecule, id: usize) -> Option<(bool, Vec<[f64; 3]>)> {
    if let Some(xy) = molecule.conformer_2d(id) {
        return Some((
            false,
            xy.coordinates().iter().map(|&[x, y]| [x, y, 0.]).collect(),
        ));
    }
    let xyz = molecule.conformers_3d().iter().find(|c| c.id() == id)?;
    Some((xyz.is_3d(), xyz.coordinates().to_vec()))
}

#[test]
fn standalone_uses_the_last_fragment_as_seed_and_returns_an_empty_copy() {
    for (smiles, expected, retains_property) in [
        ("CC.O.N", &[7, 6, 6, 8][..], false),
        ("O.N.CC", &[6, 6, 8, 7][..], true),
        ("", &[], true),
    ] {
        let molecule = source_with_conformers(smiles);
        let original = molecule.clone();
        let out = molecule
            .with_functional_groups_normalized_by_fragment()
            .unwrap();
        assert_eq!(
            out.atoms()
                .iter()
                .map(|a| a.atomic_number())
                .collect::<Vec<_>>(),
            expected
        );
        assert_eq!(out.property("ordinary").is_some(), retains_property);
        assert_eq!(molecule, original);
        if smiles.is_empty() {
            assert_eq!(out, original);
        }
    }
}

#[test]
fn recombination_copies_matching_conformers_and_leaves_missing_rows_as_reached() {
    for (smiles, row_order, xyz_rows) in [
        ("CS(=O)C.CC", [5, 6, 4, 2, 3, 1], Some([5, 6, 0, 0, 0, 0])),
        ("CC.CS(=O)C", [6, 4, 5, 3, 1, 2], None),
    ] {
        let source = source_with_conformers(smiles);
        let original = source.clone();
        let result = source
            .with_functional_groups_normalized_by_fragment()
            .unwrap();
        let xy = row_order.map(|n| {
            let x = f64::from(n);
            [x, -x, 0.]
        });
        assert_eq!(
            positions(&result, 0),
            Some((false, xy.to_vec())),
            "{smiles}"
        );
        let xyz = xyz_rows.map(|rows| {
            (
                true,
                rows.map(|n| {
                    let x = f64::from(2 * n);
                    [x, -x, 3. * x]
                })
                .to_vec(),
            )
        });
        assert_eq!(positions(&result, 1), xyz, "{smiles}");
        for prop in ["_smilesAtomOutputOrder", "_smilesBondOutputOrder"] {
            assert!(result.property(prop).is_none(), "{smiles}: {prop}");
        }
        assert_eq!(source, original);
    }
}

#[test]
fn connected_product_keeps_indexed_provenance_and_a_key_error_leaves_the_input_untouched() {
    let source = source_with_conformers("C[S:3](C)=[O:4]");
    let product = source
        .with_functional_groups_normalized_by_fragment()
        .unwrap();
    for (atom, (element, charge, explicit, implicit_h, original_row, map)) in
        product.atoms().iter().zip([
            (6, 0, 1, 3, 2, 1),
            (16, 1, 3, 0, 1, 2),
            (8, -1, 1, 0, 3, 3),
            (6, 0, 1, 3, 0, 4),
        ])
    {
        assert_eq!(atom.atomic_number(), element);
        assert_eq!(atom.formal_charge(), charge);
        assert_eq!(atom.explicit_valence().unwrap(), explicit);
        assert_eq!(atom.implicit_hydrogens().unwrap(), implicit_h);
        assert_eq!(atom.atom_map(), None);
        assert_eq!(
            atom.prop("react_atom_idx"),
            Some(&PropertyValue::UInt(original_row))
        );
        assert_eq!(atom.prop("old_mapno"), Some(&PropertyValue::Int(map)));
    }
    assert_eq!(product.num_atoms(), 4);
    assert_eq!(
        product
            .bonds()
            .iter()
            .map(|b| (b.begin().index(), b.end().index(), b.order()))
            .collect::<Vec<_>>(),
        [(0, 1), (1, 2), (1, 3)].map(|(a, b)| (a, b, cosmolkit::BondOrder::Single))
    );
    assert!(product.property("ordinary").is_none());
    assert_eq!(source.atoms()[1].atom_map(), Some(3));

    let raw = Molecule::from_smiles_with_params(
        "CS(=O)C.CCN(=O)=O |atomProp:4.molAtomMapNumber.not-a-number|",
        &SmilesParseParams {
            sanitize: false,
            remove_hs: false,
            ..Default::default()
        },
    )
    .unwrap();
    let original = raw.clone();
    let before = raw.atom(AtomId::new(0)).unwrap().explicit_valence();
    assert!(matches!(
        raw.with_functional_groups_normalized_by_fragment(),
        Err(MoleculeStandardizationError::FragmentNormalization(
            cosmolkit::FragmentNormalizationError::CanonicalSmiles { rule: 1, .. }
        ))
    ));
    assert_eq!(raw, original);
    assert_eq!(raw.atom(AtomId::new(0)).unwrap().explicit_valence(), before);
}
