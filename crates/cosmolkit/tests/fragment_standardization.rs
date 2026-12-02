#![cfg(all(
    feature = "cap-standardization",
    feature = "cap-smiles",
    feature = "cap-valence"
))]

use cosmolkit::{
    AtomId, Conformer2D, CoordinateBlock, FragmentPolicyError, FragmentRemover,
    FragmentStandardizationError, LargestFragmentChooser, Molecule, MoleculeProperties,
    OperationError, PropertyValue, SmilesParseParams, ValenceParams,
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

fn remover(smarts: &str, prepare_ring_info: bool) -> FragmentRemover {
    FragmentRemover::from_rules(
        &[("remove".into(), smarts.into())],
        false,
        false,
        prepare_ring_info,
    )
    .unwrap()
}

#[test]
fn only_value_choice_runs_final_sanitization() {
    let chooser = LargestFragmentChooser::default();
    let mut source = raw("CN(=O)=O.C")
        .with_assigned_valence_with_params(&ValenceParams {
            strict: false,
            ..Default::default()
        })
        .unwrap();
    let charged = source.with_largest_fragment_chosen(&chooser).unwrap();
    let charges = |m: &Molecule| {
        m.topology()
            .atoms
            .iter()
            .map(|a| a.formal_charge())
            .collect::<Vec<_>>()
    };
    assert_eq!(charges(&charged), [0, 1, -1, 0]);
    assert_eq!(charges(&source), [0; 5]);

    source.choose_largest_fragment_(&chooser).unwrap();
    assert_eq!(charges(&source), [0; 4]);
    // An already-connected graph must still pass through the value-form sanitizer.
    let mut invalid = raw("C(F)(F)(F)(F)F");
    let before = invalid.clone();
    assert!(matches!(
        invalid.with_largest_fragment_chosen(&chooser),
        Err(FragmentStandardizationError::Operation(
            OperationError::Sanitize(_)
        ))
    ));
    invalid.choose_largest_fragment_(&chooser).unwrap();
    assert_eq!(invalid, before);
}

#[test]
fn tied_components_retain_the_expected_source_rows() {
    let graph = Molecule::from_smiles("C1.CC.C1")
        .unwrap()
        .topology()
        .clone();
    let mut original = Molecule::from_parts(
        graph,
        CoordinateBlock {
            conformers_2d: vec![Conformer2D::new(
                7,
                (0..4).map(|i| [i as f64 + 0.25, -0.5]).collect(),
            )],
            ..Default::default()
        },
        MoleculeProperties::default()
            .with_prop("sample", PropertyValue::Int(21))
            .unwrap(),
    )
    .unwrap();
    for i in 0..4 {
        original
            .set_atom_property_int_(AtomId::new(i), "source", i as i32)
            .unwrap();
    }
    original.assign_valence_().unwrap();

    let result = original
        .with_largest_fragment_chosen(&LargestFragmentChooser::default())
        .unwrap();
    assert_eq!(original.num_atoms(), 4);
    assert_eq!(
        result.coordinates_2d().unwrap(),
        &[[1.25, -0.5], [2.25, -0.5]]
    );
    assert_eq!(result.property("sample"), Some(&PropertyValue::Int(21)));
    for i in 0..2 {
        assert_eq!(
            result.atom_property_int(AtomId::new(i), "source").unwrap(),
            Some(i as i32 + 1)
        );
    }
}

#[test]
fn removal_can_keep_several_components_or_none() {
    let source = Molecule::from_smiles("[Cl-].CC.[Cl-].CO").unwrap();
    let chloride = remover("[Cl-]", false);
    let mut copied = source.clone();
    copied.remove_matched_fragments_(&chloride).unwrap();
    let kept = source.without_matched_fragments(&chloride).unwrap();
    assert_eq!(copied, kept);
    assert_eq!(kept.to_smiles().unwrap(), "CC.CO".into());
    assert_eq!(source.num_atoms(), 6);

    let mut ions = Molecule::from_smiles("[Cl-].[Cl-]").unwrap();
    ions.remove_matched_fragments_(&chloride).unwrap();
    assert_eq!(ions.num_atoms(), 0);
    assert_eq!(
        ions.with_largest_fragment_chosen(&Default::default())
            .unwrap()
            .num_atoms(),
        0
    );
    assert_eq!(ions.without_matched_fragments(&chloride).unwrap(), ions);
}

#[test]
fn removal_retains_only_existing_valence_on_survivors() {
    let chloride = remover("[Cl-]", false);
    for prepared in [true, false] {
        let smiles = "[Cl-].CC.[Cl-].CO";
        let source = if prepared {
            Molecule::from_smiles(smiles).unwrap()
        } else {
            raw(smiles)
        };
        let pure = source.without_matched_fragments(&chloride).unwrap();
        let mut edited = source.clone();
        edited.remove_matched_fragments_(&chloride).unwrap();

        for output in [pure, edited] {
            let choice = output.with_largest_fragment_chosen(&Default::default());
            if prepared {
                let hydrogens: Vec<_> = (0..4)
                    .map(|i| {
                        output
                            .atom(AtomId::new(i))
                            .unwrap()
                            .implicit_hydrogens()
                            .unwrap()
                    })
                    .collect();
                assert_eq!(hydrogens, [3, 3, 3, 1]);
                assert_eq!(choice.unwrap().to_smiles().unwrap(), "CC".into());
            } else {
                assert!(matches!(
                    choice,
                    Err(FragmentStandardizationError::Policy(
                        FragmentPolicyError::HydrogenCount(_)
                    ))
                ));
            }
        }
        assert_eq!(source.num_atoms(), 6);
    }
}

#[test]
fn keeping_every_atom_preserves_ring_information_for_later_matching() {
    let mut ring = Molecule::from_smiles("C1CCCCC1").unwrap();
    ring.choose_largest_fragment_(&Default::default()).unwrap();
    let chloride = remover("[Cl-]", false);
    ring.remove_matched_fragments_(&chloride).unwrap();
    let kept = ring.without_matched_fragments(&chloride).unwrap();

    let ring_match = remover("[r6]1~*~*~*~*~*~1", false);
    assert_eq!(
        kept.without_matched_fragments(&ring_match)
            .unwrap()
            .num_atoms(),
        0
    );
}

#[test]
fn ring_preparation_only_changes_matching_not_the_survivor() {
    let source = raw("C1CCCCC1.CN(=O)=O");
    let pattern = "[r6]1~*~*~*~*~*~1";
    assert!(matches!(
        source.without_matched_fragments(&remover(pattern, false)),
        Err(FragmentStandardizationError::Policy(
            FragmentPolicyError::MatchRule { index: 0, .. }
        ))
    ));
    let prepared = remover(pattern, true);
    let kept = source.without_matched_fragments(&prepared).unwrap();
    let mut edited = source.clone();
    edited.remove_matched_fragments_(&prepared).unwrap();
    assert_eq!(kept, edited);
    assert_eq!(kept.num_atoms(), 4);
    assert!(kept.topology().atoms.iter().all(|a| a.formal_charge() == 0));
    assert_eq!(source.num_atoms(), 10);
}
