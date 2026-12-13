#![cfg(all(
    feature = "cap-standardization",
    feature = "cap-smiles",
    feature = "cap-valence"
))]

use cosmolkit::{Molecule, PropertyValue, SmilesParseParams, StandardizationParentParams};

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

#[test]
fn fragment_and_charge_parents_compose_cleanup_with_the_skip_option() {
    let source = Molecule::from_smiles("CO[Na]").unwrap();

    for (skip, fragment_smiles, charge_smiles) in
        [(false, "C[O-]", "CO"), (true, "C[O][Na]", "C[O-].[Na+]")]
    {
        let params = StandardizationParentParams::new(skip);
        let fragment = source.with_fragment_parent_with_params(&params).unwrap();
        let charge = source.with_charge_parent_with_params(&params).unwrap();
        assert_eq!(
            fragment.to_smiles().unwrap().as_bytes(),
            fragment_smiles.as_bytes()
        );
        assert_eq!(
            charge.to_smiles().unwrap().as_bytes(),
            charge_smiles.as_bytes()
        );

        let mut receiver = source.clone();
        receiver.fragment_parent_with_params_(&params).unwrap();
        assert_eq!(receiver, fragment);
        let mut receiver = source.clone();
        receiver.charge_parent_with_params_(&params).unwrap();
        assert_eq!(receiver, charge);
    }

    assert_eq!(source.to_smiles().unwrap().as_bytes(), b"C[O][Na]");
}

#[test]
fn skipping_preparation_preserves_the_choosers_missing_valence_cause() {
    use cosmolkit::{AtomId, FragmentPolicyError, FragmentStandardizationError, ValenceError};
    use std::error::Error;

    let params = StandardizationParentParams::new(true);
    for (smiles, failed_atom, atoms, bonds) in [
        ("C.O", 0, &[0][..], &[][..]),
        ("[Na+].CO", 1, &[1, 2], &[0]),
    ] {
        let source = raw(smiles);
        let mut fragment = source.clone();
        let mut charge = source.clone();
        let error = source
            .with_fragment_parent_with_params(&params)
            .unwrap_err();
        assert_eq!(
            source.with_charge_parent_with_params(&params).unwrap_err(),
            error
        );
        assert_eq!(
            fragment.fragment_parent_with_params_(&params).unwrap_err(),
            error
        );
        assert_eq!(
            charge.charge_parent_with_params_(&params).unwrap_err(),
            error
        );

        let selection = error
            .source()
            .unwrap()
            .downcast_ref::<FragmentStandardizationError>()
            .unwrap();
        let policy = selection
            .source()
            .unwrap()
            .downcast_ref::<FragmentPolicyError>()
            .unwrap();
        assert_eq!(
            policy.source().unwrap().downcast_ref::<ValenceError>(),
            Some(&ValenceError::ImplicitValenceCacheNotInitialized {
                atom: AtomId::new(failed_atom)
            }),
        );

        assert_eq!(source.property("_smilesAtomOutputOrder"), None);
        assert_eq!(source.property("_smilesBondOutputOrder"), None);
        for receiver in [&fragment, &charge] {
            assert_eq!(receiver.topology(), source.topology());
            assert_output_orders(receiver, atoms, bonds);
        }
    }
}

fn assert_output_orders(molecule: &Molecule, atoms: &[u32], bonds: &[u32]) {
    for (key, expected) in [
        ("_smilesAtomOutputOrder", atoms),
        ("_smilesBondOutputOrder", bonds),
    ] {
        assert_eq!(
            molecule.property(key),
            Some(&PropertyValue::UIntVector(expected.to_vec())),
            "{key}"
        );
        assert_eq!(
            molecule.properties().is_prop_computed(key),
            Ok(true),
            "{key}"
        );
    }
}

fn with_seeded_output_orders(molecule: Molecule) -> Molecule {
    let props = molecule
        .properties()
        .clone()
        .with_computed_prop("_smilesAtomOutputOrder", vec![42_u32])
        .unwrap()
        .with_computed_prop("_smilesBondOutputOrder", vec![43_u32])
        .unwrap();
    molecule
        .to_builder()
        .with_properties(props)
        .build()
        .unwrap()
}

#[test]
fn chooser_early_return_preserves_orders_and_deletion_clears_them() {
    let params = StandardizationParentParams::new(true);
    for smiles in ["", "CO"] {
        let source = with_seeded_output_orders(Molecule::from_smiles(smiles).unwrap());
        let value = source.with_fragment_parent_with_params(&params).unwrap();
        let mut receiver = source.clone();
        receiver.fragment_parent_with_params_(&params).unwrap();
        for molecule in [&source, &value, &receiver] {
            assert_output_orders(molecule, &[42], &[43]);
        }
    }
    let source = with_seeded_output_orders(Molecule::from_smiles("CO.[Na+]").unwrap());
    let value = source.with_fragment_parent_with_params(&params).unwrap();
    let mut receiver = source.clone();
    receiver.fragment_parent_with_params_(&params).unwrap();
    assert_output_orders(&source, &[42], &[43]);
    for molecule in [&value, &receiver] {
        assert_eq!(molecule.num_atoms(), 2);
        assert_eq!(molecule.property("_smilesAtomOutputOrder"), None);
        assert_eq!(molecule.property("_smilesBondOutputOrder"), None);
    }
}

#[test]
fn charge_parent_selects_the_protonated_organic_fragment_before_uncharging() {
    let source = Molecule::from_smiles("C[NH3+].CC(=O)[O-]").unwrap();

    let fragment = source.with_fragment_parent().unwrap();
    assert_eq!(fragment.to_smiles().unwrap().as_bytes(), b"C[NH3+]");
    let mut fragment_in_place = source.clone();
    fragment_in_place.fragment_parent_().unwrap();
    assert_eq!(
        fragment_in_place.to_smiles().unwrap().as_bytes(),
        b"C[NH3+]"
    );

    let charge = source.with_charge_parent().unwrap();
    assert_eq!(charge.to_smiles().unwrap().as_bytes(), b"CN");
    let mut charge_in_place = source.clone();
    charge_in_place.charge_parent_().unwrap();
    assert_eq!(charge_in_place.to_smiles().unwrap().as_bytes(), b"CN");
}

#[test]
fn charge_parent_final_cleanup_removes_stereo_invalidated_by_uncharging() {
    use cosmolkit::{ChiralTag, CipDescriptor};

    let source = Molecule::from_smiles("[O-]C[C@H](O)CO").unwrap();
    let center = source.atom(2.into()).unwrap();
    assert_eq!(center.chiral_tag(), ChiralTag::TetrahedralCcw);
    assert_eq!(center.cip_descriptor().unwrap(), Some(CipDescriptor::S));

    let value = source.with_charge_parent().unwrap();
    let mut in_place = source.clone();
    in_place.charge_parent_().unwrap();
    for result in [&value, &in_place] {
        let center = result.atom(2.into()).unwrap();
        assert_eq!(center.chiral_tag(), ChiralTag::Unspecified);
        assert_eq!(center.cip_descriptor().unwrap(), None);
    }
    assert_eq!(
        source.atom(2.into()).unwrap().chiral_tag(),
        ChiralTag::TetrahedralCcw
    );
    assert_eq!(
        source.atom(2.into()).unwrap().cip_descriptor().unwrap(),
        Some(CipDescriptor::S)
    );
}

#[test]
fn failed_final_cleanup_keeps_earlier_uncharging_only_on_the_in_place_receiver() {
    use cosmolkit::{HydrogenError, KekulizeError, MoleculeStandardizationError, SanitizeError};

    let source = raw("c1cccc1C[NH3+]");
    let skip = StandardizationParentParams {
        skip_standardize: true,
    };
    let value_error = source.with_charge_parent_with_params(&skip).unwrap_err();
    let mut in_place = source.clone();
    let in_place_error = in_place.charge_parent_with_params_(&skip).unwrap_err();

    assert_eq!(in_place_error, value_error);
    assert!(matches!(
        &value_error,
        MoleculeStandardizationError::HydrogenRemoval(HydrogenError::Sanitize(
            SanitizeError::Kekulize {
                source: KekulizeError::NotKekulizable { .. },
                ..
            }
        ))
    ));

    let source_nitrogen = source.atom(6.into()).unwrap();
    assert_eq!(source_nitrogen.formal_charge(), 1);
    assert_eq!(source_nitrogen.explicit_hydrogens(), 3);

    let reached_nitrogen = in_place.atom(6.into()).unwrap();
    assert_eq!(reached_nitrogen.formal_charge(), 0);
    assert_eq!(reached_nitrogen.explicit_hydrogens(), 2);
    assert!(reached_nitrogen.no_implicit());
}

#[test]
fn empty_charge_parent_sets_stereo_completion_with_either_option_and_form() {
    let source = Molecule::from_smiles("").unwrap();
    for skip_standardize in [false, true] {
        let params = StandardizationParentParams { skip_standardize };
        let value = source.with_charge_parent_with_params(&params).unwrap();
        let mut in_place = source.clone();
        in_place.charge_parent_with_params_(&params).unwrap();

        for result in [&value, &in_place] {
            assert_eq!(result.num_atoms(), 0);
            assert_eq!(
                result.property("_StereochemDone"),
                Some(&PropertyValue::Int(1))
            );
            assert!(
                result
                    .properties()
                    .is_prop_computed("_StereochemDone")
                    .unwrap()
            );
        }
    }
}
