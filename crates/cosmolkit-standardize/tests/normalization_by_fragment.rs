#[path = "support/normalization.rs"]
mod support;

use cosmolkit_model::TopologyBlock;
use cosmolkit_standardize::{
    FragmentNormalizationError, NormalizationFragment, normalize_fragments,
};
use support::{indexed_rows, prepared_rows, raw};

fn normalized_one(smiles: &str) -> NormalizationFragment {
    let input = raw(smiles);
    let [product] =
        normalize_fragments(&input.topology, &input.coordinates, &input.properties, None)
            .unwrap()
            .try_into()
            .expect("one input component");
    product
}

fn fragment_smiles(fragment: &NormalizationFragment) -> String {
    let smiles = cosmolkit_smiles::write_smiles(cosmolkit_smiles::SmilesRecordView {
        topology: &fragment.topology,
        coordinates: &fragment.coordinates,
        properties: &fragment.properties,
        rings: fragment.rings.as_ref(),
    })
    .unwrap();
    smiles.into_string().unwrap()
}

fn reaction_property_rows(topology: &TopologyBlock, key: &str) -> String {
    use cosmolkit_model::PropertyValue;

    topology
        .atoms
        .iter()
        .map(|atom| match (key, atom.prop(key)) {
            (_, None) => "_".to_owned(),
            ("react_atom_idx", Some(PropertyValue::UInt(n))) => n.to_string(),
            ("old_mapno", Some(PropertyValue::Int(n))) => n.to_string(),
            (_, other) => panic!("unexpected type for {key}: {other:?}"),
        })
        .collect::<Vec<_>>()
        .join(",")
}

#[test]
fn standalone_catalog_selects_rdkit_products_with_their_indexed_provenance() {
    let reference = include_str!("../../../testdata/standardization/normalize_by_fragment.tsv");
    let mut differences = Vec::new();
    for line in reference
        .lines()
        .filter(|line| !line.starts_with('#'))
        .skip(1)
    {
        let columns: [&str; 7] = line.split('\t').collect::<Vec<_>>().try_into().unwrap();
        let [
            rule,
            smiles,
            key,
            atoms,
            bonds,
            reactant_rows,
            template_maps,
        ] = columns;
        let mut input = raw(smiles);
        prepared_rows(&input.topology).store_on_atoms(&mut input.topology.atoms);
        let rings = cosmolkit_core::symmetrized_sssr(&input.topology, &Default::default()).unwrap();
        let product = match normalize_fragments(
            &input.topology,
            &input.coordinates,
            &input.properties,
            Some(&rings),
        ) {
            Ok(mut products) => {
                assert_eq!(products.len(), 1, "{smiles}");
                products.pop().unwrap()
            }
            Err(error) => {
                differences.push(format!("rule {rule} ({smiles}): {error}"));
                continue;
            }
        };
        let (found_atoms, found_bonds) = indexed_rows(&product.topology);
        for (field, found, expected) in [
            ("SMILES", fragment_smiles(&product), key),
            ("atoms", found_atoms, atoms),
            ("bonds", found_bonds, bonds),
            (
                "react_atom_idx",
                reaction_property_rows(&product.topology, "react_atom_idx"),
                reactant_rows,
            ),
            (
                "old_mapno",
                reaction_property_rows(&product.topology, "old_mapno"),
                template_maps,
            ),
        ] {
            if found != expected {
                differences.push(format!(
                    "rule {rule} ({smiles}) {field}: {found} != {expected}"
                ));
            }
        }
    }
    assert!(differences.is_empty(), "{}", differences.join("\n"));
}

#[test]
fn standalone_selects_the_smallest_key_at_each_nitro_site_and_composes_origins() {
    // Sorting only the eight terminal products instead gives O=[N+]([S-])C(F)C[N+]([O-])=S.
    let product = normalized_one("S=N(=O)C(F)CN(=O)=S");
    assert_eq!(fragment_smiles(&product), "O=[N+]([S-])CC(F)[N+](=O)[S-]");
    assert_eq!(
        reaction_property_rows(&product.topology, "react_atom_idx"),
        "5,7,8,4,3,6,0,1,2"
    );
    // RDKit coordinate rows, labeled by the input atom index in a single conformer.
    assert_eq!(
        product.atom_origins,
        [1, 0, 2, 3, 5, 4, 6, 8, 7].map(|row| Some(cosmolkit_model::AtomId::new(row)))
    );
}

#[test]
fn standalone_returns_the_original_fragment_when_every_candidate_fails_kekulization() {
    let input = raw("c1cccc1CS(=O)C");
    let expected = indexed_rows(&input.topology);
    let product = normalized_one("c1cccc1CS(=O)C");
    assert_eq!(indexed_rows(&product.topology), expected);
    assert!(
        product
            .topology
            .atoms
            .iter()
            .all(|atom| atom.prop("react_atom_idx").is_none())
    );
}

#[test]
fn only_a_selected_reaction_product_gets_computed_smiles_output_order() {
    let product = normalized_one("CS(C)=O");
    let unchanged = normalized_one("CC");
    for (key, expected) in [
        ("_smilesAtomOutputOrder", &[0_u32, 1, 3, 2][..]),
        ("_smilesBondOutputOrder", &[0_u32, 2, 1][..]),
    ] {
        assert_eq!(
            product
                .properties
                .prop_required(key)
                .unwrap()
                .as_uint_vector()
                .unwrap(),
            expected
        );
        assert!(product.properties.is_prop_computed(key).unwrap());
        assert!(unchanged.properties.prop(key).is_none());
    }
}

#[test]
fn selected_product_retains_the_inherited_cx_map() {
    let product = normalized_one("CCN(=O)=O |atomProp:0.molAtomMapNumber.7|");
    assert_eq!(fragment_smiles(&product), "O=[N+]([O-])C[CH3:7]");
}

#[test]
fn a_bad_atom_map_while_writing_a_key_propagates_without_changing_the_source() {
    let input = raw("CS(=O)C.CCN(=O)=O |atomProp:4.molAtomMapNumber.not-a-number|");
    let original = input.clone();
    let result = normalize_fragments(&input.topology, &input.coordinates, &input.properties, None);
    assert!(
        matches!(
            result,
            Err(FragmentNormalizationError::CanonicalSmiles { rule: 1, .. })
        ),
        "{result:?}"
    );
    assert_eq!(input, original);
}

#[test]
fn empty_input_has_no_fragments_to_prepare_or_normalize() {
    let input = raw("");
    assert!(
        normalize_fragments(&input.topology, &input.coordinates, &input.properties, None)
            .unwrap()
            .is_empty()
    );
}
