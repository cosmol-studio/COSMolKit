#![cfg(all(
    feature = "cap-standardization",
    feature = "cap-smiles",
    feature = "cap-valence"
))]

use cosmolkit::{
    AtomId, AtomSpec, BINDING_CONTRACT, BondId, Conformer2D, CoordinateBlock, Element,
    FragmentPolicyError, FragmentRemover, FragmentStandardizationError, LargestFragmentChooser,
    Molecule, MoleculeBuilder, MoleculeOpRecipeForm, MoleculeProperties, OperationError,
    PropertyValue, SGroupBondRole, SmilesParseParams, SubstanceGroup, SubstanceGroupId,
    SubstanceGroupKind, ValenceError, ValenceParams, operation_recipe_spec, operation_spec,
};

#[cfg(feature = "cap-io")]
use cosmolkit::{MolBlockWriteParams, SdfFormat, SdfReadParams};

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

fn assert_choice_sources(mut source: Molecule, chooser: &LargestFragmentChooser, expected: &[i32]) {
    for index in 0..source.num_atoms() {
        source
            .set_atom_property_int_(AtomId::new(index), "source", index as i32)
            .unwrap();
    }
    let source_rows = |mol: &Molecule| {
        (0..mol.num_atoms())
            .map(|index| {
                mol.atom_property_int(AtomId::new(index), "source")
                    .unwrap()
                    .unwrap()
            })
            .collect::<Vec<_>>()
    };
    let before = source_rows(&source);
    let chosen = source.with_largest_fragment_chosen(chooser).unwrap();
    assert_eq!(source_rows(&chosen), expected);
    assert_eq!(source_rows(&source), before);

    source.choose_largest_fragment_(chooser).unwrap();
    assert_eq!(source_rows(&source), expected);
}

#[test]
fn chooser_ranks_source_hydrogens_without_a_runtime_assignment() {
    let chooser = LargestFragmentChooser::default();
    let mut arom = Molecule::from_smiles("CC.C").unwrap();
    arom.assign_aromaticity_().unwrap();
    assert_choice_sources(arom, &chooser, &[0, 1]);
    assert_choice_sources(raw("C.C |(0,0,1;2,0,0)|"), &chooser, &[1]);
}

#[test]
fn uninitialized_source_hydrogens_remain_a_selection_error() {
    let mut source = raw("C.C");
    let before = source.clone();
    for use_atom_count in [true, false] {
        let chooser = LargestFragmentChooser {
            use_atom_count,
            ..Default::default()
        };
        let expected = FragmentStandardizationError::Policy(FragmentPolicyError::HydrogenCount(
            ValenceError::ImplicitValenceCacheNotInitialized {
                atom: AtomId::new(0),
            },
        ));
        assert_eq!(
            source.with_largest_fragment_chosen(&chooser),
            Err(expected.clone())
        );
        assert_eq!(source.choose_largest_fragment_(&chooser), Err(expected));
        assert_eq!(source, before);
    }

    // The fragment writer may prepare its own copy even when the source has
    // no valence. Heavy-only ranking does not read source hydrogen counts.
    let heavy_only = LargestFragmentChooser {
        count_heavy_atoms_only: true,
        ..Default::default()
    };
    assert_choice_sources(source, &heavy_only, &[1]);
}

fn edited_carbons(smiles: &str, begin: usize, end: usize) -> Molecule {
    let mut builder = raw(smiles).to_builder();
    assert!(
        builder
            .remove_bond_between_atoms(AtomId::new(begin), AtomId::new(end))
            .unwrap()
    );
    for index in 0..3 {
        builder
            .set_atom_formal_charge(AtomId::new(index), 1)
            .unwrap();
    }
    builder.build().unwrap()
}

#[test]
fn chooser_uses_preserved_valence_for_smiles_ties_and_hydrogen_ranks() {
    // RDKit 2026.09.2 keeps the CX parse's cached H counts after these edits.
    // The SMILES comparison uses [CH3+] for rows 0/1 and [CH4+] for row 2.
    let source = edited_carbons("CC.C |(0,0,1;1,0,1;2,0,1)|", 0, 1);
    let heavy_only = LargestFragmentChooser {
        count_heavy_atoms_only: true,
        ..Default::default()
    };
    assert_choice_sources(source.clone(), &heavy_only, &[1]);

    // One unprepared atom causes the writer to refresh the whole temporary
    // copy. The three tied carbons now all write as [CH3+].
    let mut mixed = MoleculeBuilder::from_parts(
        source.topology().clone(),
        CoordinateBlock::default(),
        source.properties().clone(),
    );
    mixed.add_atom(AtomSpec::new(Element::HE));
    assert_choice_sources(mixed.build().unwrap(), &heavy_only, &[2]);

    // Reversing the components puts the preserved four-H count first.
    // Recalculating every H count would instead make the last row win.
    let source = edited_carbons("C.CC |(0,0,1;1,0,1;2,0,1)|", 1, 2);
    for use_atom_count in [true, false] {
        let chooser = LargestFragmentChooser {
            use_atom_count,
            ..Default::default()
        };
        assert_choice_sources(source.clone(), &chooser, &[0]);
    }
}

fn with_substance_group(smiles: &str, group: SubstanceGroup) -> Molecule {
    let mut topology = raw(smiles).topology().clone();
    topology.substance_groups.push(group);
    Molecule::from_parts(
        topology,
        CoordinateBlock::default(),
        MoleculeProperties::default(),
    )
    .unwrap()
}

#[cfg(feature = "cap-hydrogens")]
#[test]
fn fragment_edits_remap_sgroup_bond_roles_for_subsequent_hydrogen_removal() {
    let source = with_substance_group(
        "CC.CC[H]",
        SubstanceGroup::new(SubstanceGroupId::new(0), SubstanceGroupKind::Superatom)
            .with_atoms(vec![AtomId::new(2), AtomId::new(3)])
            .with_bonds(vec![BondId::new(2), BondId::new(1)])
            .with_bond_role(BondId::new(1), SGroupBondRole::Contained)
            .with_label("Q"),
    );
    let chooser = LargestFragmentChooser {
        count_heavy_atoms_only: true,
        ..Default::default()
    };
    let remover =
        FragmentRemover::from_rules(&[("ethane".into(), "CC".into())], true, false, false).unwrap();

    for choose in [true, false] {
        for in_place in [true, false] {
            let mut input = source.clone();
            let retained = match (choose, in_place) {
                (true, true) => {
                    input.choose_largest_fragment_(&chooser).unwrap();
                    input
                }
                (true, false) => input.with_largest_fragment_chosen(&chooser).unwrap(),
                (false, true) => {
                    input.remove_matched_fragments_(&remover).unwrap();
                    input
                }
                (false, false) => input.without_matched_fragments(&remover).unwrap(),
            };

            assert_eq!(retained.num_atoms(), 3);
            let group = &retained.topology().substance_groups[0];
            assert_eq!(group.bonds(), [BondId::new(1), BondId::new(0)]);
            assert_eq!(group.bond_role(BondId::new(0)), SGroupBondRole::Contained);
            assert_eq!(group.bond_role(BondId::new(1)), SGroupBondRole::Crossing);

            #[cfg(feature = "cap-io")]
            {
                let text = retained
                    .to_mol_with_params(&MolBlockWriteParams {
                        format: SdfFormat::V3000,
                        include_coordinates: false,
                        ..Default::default()
                    })
                    .unwrap();
                assert!(text.contains("XBONDS=(1 2)"));
                assert!(text.contains("CBONDS=(1 1)"));
            }

            let mut after_hydrogen_removal = retained;
            after_hydrogen_removal.remove_hydrogens_().unwrap();
            assert_eq!(after_hydrogen_removal.num_atoms(), 3);
        }
    }
}

#[cfg(feature = "cap-io")]
#[test]
fn fragment_edits_remap_typed_sgroup_crossing_references_for_v3000_output() {
    let source = with_substance_group(
        "CC.CCC",
        SubstanceGroup::new(
            SubstanceGroupId::new(0),
            SubstanceGroupKind::StructuralRepeatUnit,
        )
        .with_atoms(vec![AtomId::new(2), AtomId::new(3)])
        .with_bonds(vec![BondId::new(2), BondId::new(1)])
        .with_head_crossing_bonds(vec![BondId::new(2)])
        .with_crossing_bond_correspondence(vec![BondId::new(0)])
        .with_label("Q"),
    );
    let chooser = LargestFragmentChooser {
        count_heavy_atoms_only: true,
        ..Default::default()
    };

    for in_place in [true, false] {
        let mut input = source.clone();
        let retained = if in_place {
            input.choose_largest_fragment_(&chooser).unwrap();
            input
        } else {
            input.with_largest_fragment_chosen(&chooser).unwrap()
        };

        assert_eq!(retained.num_atoms(), 3);
        let group = &retained.topology().substance_groups[0];
        assert_eq!(group.head_crossing_bonds(), [BondId::new(1)]);
        assert!(group.crossing_bond_correspondence().is_empty());
        assert!(
            group
                .head_crossing_bonds()
                .iter()
                .chain(group.crossing_bond_correspondence())
                .all(|bond| bond.index() < retained.num_bonds())
        );

        let text = retained
            .to_mol_with_params(&MolBlockWriteParams {
                format: SdfFormat::V3000,
                include_coordinates: false,
                ..Default::default()
            })
            .unwrap();
        assert!(text.contains("XBHEAD=(1 2)"));
        assert!(!text.contains("XBHEAD=(1 3)"));
        assert!(!text.contains("XBCORR="));

        let roundtrip = Molecule::from_mol_with_params(
            &text,
            &SdfReadParams {
                remove_hs: false,
                ..Default::default()
            },
        )
        .unwrap();
        let roundtrip_group = &roundtrip.topology().substance_groups[0];
        assert_eq!(roundtrip_group.head_crossing_bonds(), [BondId::new(1)]);
        assert!(roundtrip_group.crossing_bond_correspondence().is_empty());
    }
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
    let all_ions = Molecule::from_smiles("[Cl-].[Cl-]").unwrap();
    let removed_value = all_ions.without_matched_fragments(&chloride).unwrap();
    assert_eq!(removed_value.num_atoms(), 0);
    assert_eq!(all_ions.num_atoms(), 2);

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
fn recipe_metadata_resolves_binding_callables_to_registered_primitives() {
    let expected = [
        (
            "Molecule.with_largest_fragment_chosen",
            "Molecule.choose_largest_fragment_",
            "with_retained_fragment_atoms",
            MoleculeOpRecipeForm::ValueReturning,
            Some("sanitize_"),
        ),
        (
            "Molecule.choose_largest_fragment_",
            "Molecule.with_largest_fragment_chosen",
            "retain_fragment_atoms_",
            MoleculeOpRecipeForm::InPlace,
            None,
        ),
        (
            "Molecule.without_matched_fragments",
            "Molecule.remove_matched_fragments_",
            "with_retained_fragment_atoms",
            MoleculeOpRecipeForm::ValueReturning,
            None,
        ),
        (
            "Molecule.remove_matched_fragments_",
            "Molecule.without_matched_fragments",
            "retain_fragment_atoms_",
            MoleculeOpRecipeForm::InPlace,
            None,
        ),
    ];
    let mapped_edit = operation_spec("with_retained_fragment_atoms").unwrap();
    let sanitizer = operation_spec("sanitize_with_params").unwrap();
    for (semantic_id, paired_id, edit_method, form, finalizer_method) in expected {
        let callable = BINDING_CONTRACT
            .iter()
            .find(|entry| entry.semantic_id == semantic_id)
            .and_then(|entry| entry.callable)
            .unwrap();
        let recipe = operation_recipe_spec(callable.operation_semantic_id.unwrap()).unwrap();
        assert_eq!(recipe.semantic_id, semantic_id);
        assert_eq!(recipe.paired_semantic_id, paired_id);
        assert_eq!(recipe.form, form);
        assert_eq!(recipe.subset_edit.operation, mapped_edit);
        assert_eq!(recipe.subset_edit.method, edit_method);
        assert_eq!(
            recipe
                .value_finalizer
                .map(|call| (call.method, call.operation)),
            finalizer_method.map(|method| (method, sanitizer)),
        );
        assert_eq!(operation_spec(recipe.method), None);
    }

    assert!(operation_recipe_spec("Molecule.not_a_fragment_recipe").is_none());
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
