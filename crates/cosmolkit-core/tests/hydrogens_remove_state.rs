use cosmolkit_core::{
    HydrogenError, HydrogenWarning, RemoveHsParams, remove_hydrogens_impl,
    remove_hydrogens_with_params,
};
use cosmolkit_model::{
    Atom, AtomId, AtomSpec, Bond, BondDirection, BondId, BondSpec, ChiralTag, Conformer2D,
    Conformer3D, CoordinateBlock, CoordinateDimension, CoordinateValidationError,
    MoleculeProperties, PropertyValue, SdfPropertyList, SdfPropertyListTarget, StereoGroup,
    StereoGroupKind, SubstanceGroup, SubstanceGroupId, SubstanceGroupKind, TopologyBlock,
};
use cosmolkit_types::{BondOrder, Element};

fn atom(index: usize) -> AtomId {
    AtomId::new(index)
}

fn bond_id(index: usize) -> BondId {
    BondId::new(index)
}

fn single(begin: usize, end: usize) -> BondSpec {
    BondSpec::new(atom(begin), atom(end), BondOrder::Single)
}

fn topology_with_state(
    atom_specs: Vec<AtomSpec>,
    bond_specs: Vec<BondSpec>,
    substance_groups: Vec<SubstanceGroup>,
    stereo_groups: Vec<StereoGroup>,
) -> TopologyBlock {
    let atoms = atom_specs
        .into_iter()
        .enumerate()
        .map(|(index, spec)| Atom::from_spec(atom(index), spec))
        .collect();
    let bonds = bond_specs
        .into_iter()
        .enumerate()
        .map(|(index, spec)| Bond::from_spec(bond_id(index), spec))
        .collect();
    TopologyBlock::try_from_parts(atoms, bonds, substance_groups, stereo_groups).unwrap()
}

fn topology(atom_specs: Vec<AtomSpec>, bond_specs: Vec<BondSpec>) -> TopologyBlock {
    topology_with_state(atom_specs, bond_specs, Vec::new(), Vec::new())
}

fn no_sanitize() -> RemoveHsParams {
    RemoveHsParams {
        sanitize: false,
        ..Default::default()
    }
}

#[test]
fn nonempty_source_mask_sanitizes_even_without_removable_hydrogens() {
    // RDKit AddHs.cpp sizes atomsToRemove to mol.getNumAtoms(); empty()
    // does not ask whether any removal bit was set.
    let source = topology(
        vec![AtomSpec::new(Element::C); 6],
        (0..6)
            .map(|i| {
                BondSpec::new(
                    atom(i),
                    atom((i + 1) % 6),
                    if i % 2 == 0 {
                        BondOrder::Double
                    } else {
                        BondOrder::Single
                    },
                )
            })
            .collect(),
    );
    let mut with_hydrogen = source.clone().begin_batch_edit().unwrap();
    let hydrogen = with_hydrogen.add_atom(AtomSpec::new(Element::H));
    with_hydrogen
        .add_bond(BondSpec::new(atom(0), hydrogen, BondOrder::Single))
        .unwrap();
    let with_hydrogen = with_hydrogen.finish().unwrap().0;
    for input in [topology(vec![], vec![]), source, with_hydrogen] {
        for sanitize in [false, true] {
            for remove_nonimplicit in [false, true] {
                for remove_and_track_isotopes in [false, true] {
                    let result = remove_hydrogens_with_params(
                        input.clone(),
                        CoordinateBlock::default(),
                        MoleculeProperties::default(),
                        &RemoveHsParams {
                            sanitize,
                            remove_nonimplicit,
                            remove_and_track_isotopes,
                            ..Default::default()
                        },
                    )
                    .unwrap();
                    let expected_count = if input.atoms.len() == 7 && remove_nonimplicit {
                        6
                    } else {
                        input.atoms.len()
                    };
                    assert_eq!(result.topology.atoms.len(), expected_count);
                    assert!(
                        result
                            .topology
                            .atoms
                            .iter()
                            .take(6)
                            .all(|a| a.is_aromatic() == (sanitize && remove_nonimplicit))
                    );
                    assert!(
                        result
                            .topology
                            .bonds
                            .iter()
                            .take(6)
                            .all(|b| b.is_aromatic() == (sanitize && remove_nonimplicit))
                    );
                }
            }
        }
    }
}

#[test]
fn nonempty_source_mask_normalizes_chiral_h_count_without_removal() {
    // All nine modeled tags, both noImplicit values and every valid carbon
    // explicit-H count cross all three postprocessing/selection switches.
    use ChiralTag::*;
    for tag in [
        Unspecified,
        TetrahedralCw,
        TetrahedralCcw,
        Other,
        Tetrahedral,
        Allene,
        SquarePlanar,
        TrigonalBipyramidal,
        Octahedral,
    ] {
        for no_implicit in [false, true] {
            for hydrogen_count in 0..=4 {
                for remove_nonimplicit in [false, true] {
                    for remove_and_track_isotopes in [false, true] {
                        for sanitize in [false, true] {
                            let source = topology(
                                vec![
                                    AtomSpec::new(Element::C)
                                        .with_explicit_hydrogens(hydrogen_count)
                                        .with_chiral_tag(tag)
                                        .with_no_implicit(no_implicit),
                                ],
                                vec![],
                            );
                            let result = remove_hydrogens_with_params(
                                source,
                                CoordinateBlock::default(),
                                MoleculeProperties::default(),
                                &RemoveHsParams {
                                    sanitize,
                                    remove_nonimplicit,
                                    remove_and_track_isotopes,
                                    ..Default::default()
                                },
                            )
                            .unwrap();
                            let expected =
                                if !no_implicit && tag != Unspecified && hydrogen_count > 1 {
                                    0
                                } else {
                                    hydrogen_count
                                };
                            assert_eq!(
                                result.topology.atoms[0].explicit_hydrogens(),
                                expected,
                                "tag={tag:?}, no_implicit={no_implicit}, H={hydrogen_count}, remove_nonimplicit={remove_nonimplicit}, track={remove_and_track_isotopes}"
                            );
                            // Pinned Chirality.cpp::cleanupChirality removes
                            // non-tetrahedral tags below degree two. Here the
                            // isolated atom's total degree is its H count when
                            // noImplicit is set, otherwise carbon has degree four.
                            let expected_tag = if sanitize
                                && remove_nonimplicit
                                && no_implicit
                                && hydrogen_count < 2
                                && matches!(tag, SquarePlanar | TrigonalBipyramidal | Octahedral)
                            {
                                Unspecified
                            } else {
                                tag
                            };
                            assert_eq!(result.topology.atoms[0].chiral_tag(), expected_tag);
                        }
                    }
                }
            }
        }
    }
}

fn carbon_hydrogen(hydrogen: AtomSpec) -> TopologyBlock {
    topology(
        vec![AtomSpec::new(Element::C), hydrogen],
        vec![single(0, 1)],
    )
}

fn overvalent_carbon(hydrogen: AtomSpec) -> TopologyBlock {
    topology(
        vec![
            AtomSpec::new(Element::C),
            hydrogen,
            AtomSpec::new(Element::F),
            AtomSpec::new(Element::F),
            AtomSpec::new(Element::F),
            AtomSpec::new(Element::F),
            AtomSpec::new(Element::F),
        ],
        vec![
            single(0, 1),
            single(0, 2),
            single(0, 3),
            single(0, 4),
            single(0, 5),
            single(0, 6),
        ],
    )
}

#[test]
fn canonical_defaults_and_remove_all_source_vector_are_complete() {
    let defaults = RemoveHsParams::default();
    assert!(!defaults.remove_degree_zero);
    assert!(!defaults.remove_higher_degrees);
    assert!(!defaults.remove_only_h_neighbors);
    assert!(!defaults.remove_isotopes);
    assert!(!defaults.remove_and_track_isotopes);
    assert!(!defaults.remove_dummy_neighbors);
    assert!(!defaults.remove_defining_bond_stereo);
    assert!(defaults.remove_with_wedged_bond);
    assert!(!defaults.remove_with_query);
    assert!(defaults.remove_mapped);
    assert!(defaults.remove_in_sgroups);
    assert!(defaults.show_warnings);
    assert!(defaults.remove_nonimplicit);
    assert!(!defaults.update_explicit_count);
    assert!(!defaults.remove_hydrides);
    assert!(!defaults.remove_nontetrahedral_neighbors);
    assert!(defaults.sanitize);

    let remove_all = RemoveHsParams {
        remove_degree_zero: true,
        remove_higher_degrees: true,
        remove_only_h_neighbors: true,
        remove_isotopes: true,
        remove_and_track_isotopes: false,
        remove_dummy_neighbors: true,
        remove_defining_bond_stereo: true,
        remove_with_wedged_bond: true,
        remove_with_query: true,
        remove_mapped: true,
        remove_in_sgroups: true,
        show_warnings: false,
        remove_nonimplicit: true,
        update_explicit_count: false,
        remove_hydrides: true,
        remove_nontetrahedral_neighbors: true,
        sanitize: false,
    };
    let protected = AtomSpec::new(Element::H)
        .with_isotope(2)
        .with_atom_map(7)
        .with_formal_charge(-1)
        .with_prop("_MolFileAtomQuery", "1")
        .unwrap();
    let output = remove_hydrogens_with_params(
        topology(vec![protected], Vec::new()),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &remove_all,
    )
    .unwrap();
    assert!(output.topology.atoms.is_empty());
    assert!(output.topology.bonds.is_empty());
    output.mapping.validate_for_counts(1, 0, 0, 0).unwrap();
    assert!(output.warnings.is_empty());
}

#[test]
fn default_and_parameterized_entrypoints_are_equivalent_and_atomic() {
    let source = carbon_hydrogen(AtomSpec::new(Element::H));
    let snapshot = source.clone();
    let short = remove_hydrogens_impl(
        source.clone(),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
    )
    .unwrap();
    let explicit = remove_hydrogens_with_params(
        source.clone(),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &RemoveHsParams::default(),
    )
    .unwrap();
    assert_eq!(short, explicit);
    assert_eq!(source, snapshot);
    assert_eq!(short.topology.atoms.len(), 1);
    assert!(short.topology.bonds.is_empty());
    assert_eq!(short.mapping.atoms().old_to_new(), &[Some(atom(0)), None]);
    assert_eq!(short.mapping.atoms().new_to_old(), &[Some(atom(0))]);
    assert_eq!(short.mapping.bonds().old_to_new(), &[None]);
    assert!(short.mapping.bonds().new_to_old().is_empty());
    let final_valence = short.final_valence.as_ref().unwrap();
    assert_eq!(final_valence.explicit_valence.len(), 1);
    assert_eq!(final_valence.implicit_hydrogens.len(), 1);
}

#[test]
fn empty_candidate_uses_identity_but_clears_only_computed_properties() {
    let source = topology(
        vec![
            AtomSpec::new(Element::C)
                .with_prop("atom-user", "keep")
                .unwrap()
                .with_computed_prop("atom-cache", "drop")
                .unwrap(),
        ],
        Vec::new(),
    );
    let properties = MoleculeProperties::default()
        .with_name("named")
        .with_prop("user", "keep")
        .unwrap()
        .with_computed_prop("cache", "drop")
        .unwrap();
    let output = remove_hydrogens_with_params(
        source,
        CoordinateBlock::default(),
        properties,
        &no_sanitize(),
    )
    .unwrap();
    assert_eq!(
        output.mapping,
        cosmolkit_model::TopologyMapping::identity(1, 0)
    );
    assert_eq!(
        output.topology.atoms[0].prop("atom-user"),
        Some(&PropertyValue::String("keep".to_owned().into()))
    );
    assert_eq!(output.topology.atoms[0].prop("atom-cache"), None);
    assert_eq!(
        output.properties.name().map(|value| value.as_bytes()),
        Some(b"named".as_slice())
    );
    assert_eq!(
        output.properties.prop("user"),
        Some(&PropertyValue::String("keep".into()))
    );
    assert_eq!(output.properties.prop("cache"), None);
}

#[test]
fn implicit_only_and_isotope_permissions_keep_their_source_polarity() {
    let source = topology(
        vec![
            AtomSpec::new(Element::C),
            AtomSpec::new(Element::H),
            AtomSpec::new(Element::H).with_implicit_hydrogen(true),
            AtomSpec::new(Element::H).with_isotope(2),
        ],
        vec![single(0, 1), single(0, 2), single(0, 3)],
    );
    let implicit_only = RemoveHsParams {
        remove_nonimplicit: false,
        sanitize: false,
        ..Default::default()
    };
    let output = remove_hydrogens_with_params(
        source.clone(),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &implicit_only,
    )
    .unwrap();
    assert_eq!(
        output
            .topology
            .atoms
            .iter()
            .map(|atom| (
                atom.atomic_number(),
                atom.isotope(),
                atom.implicit_hydrogen()
            ))
            .collect::<Vec<_>>(),
        vec![(6, None, false), (1, None, false), (1, Some(2), false)]
    );

    let output = remove_hydrogens_with_params(
        source,
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &RemoveHsParams {
            remove_isotopes: true,
            sanitize: false,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(output.topology.atoms.len(), 1);
    assert!(output.topology.bonds.is_empty());
}

#[test]
fn two_pass_tracking_composes_original_atom_and_bond_spaces() {
    let source = topology(
        vec![
            AtomSpec::new(Element::C),
            AtomSpec::new(Element::H),
            AtomSpec::new(Element::H).with_isotope(2),
            AtomSpec::new(Element::O),
        ],
        vec![single(0, 1), single(0, 2), single(0, 3)],
    );
    let output = remove_hydrogens_with_params(
        source,
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &RemoveHsParams {
            remove_and_track_isotopes: true,
            sanitize: false,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(output.topology.atoms.len(), 2);
    assert_eq!(output.topology.bonds.len(), 1);
    assert_eq!(output.topology.atoms[0].tracked_isotopic_hydrogens(), &[2]);
    assert_eq!(
        output.mapping.atoms().old_to_new(),
        &[Some(atom(0)), None, None, Some(atom(1))]
    );
    assert_eq!(
        output.mapping.atoms().new_to_old(),
        &[Some(atom(0)), Some(atom(3))]
    );
    assert_eq!(
        output.mapping.bonds().old_to_new(),
        &[None, None, Some(bond_id(0))]
    );
    assert_eq!(output.mapping.bonds().new_to_old(), &[Some(bond_id(2))]);
    output.mapping.validate_for_counts(4, 2, 3, 1).unwrap();
}

#[test]
fn coordinates_property_lists_and_row_properties_follow_one_final_mapping() {
    let source = topology(
        vec![
            AtomSpec::new(Element::C)
                .with_prop("atom-user", "c")
                .unwrap()
                .with_computed_prop("atom-cache", "drop")
                .unwrap(),
            AtomSpec::new(Element::H),
            AtomSpec::new(Element::O)
                .with_prop("atom-user", "o")
                .unwrap(),
            AtomSpec::new(Element::H),
        ],
        vec![
            single(0, 1),
            single(0, 2)
                .with_prop("bond-user", "co")
                .unwrap()
                .with_computed_prop("bond-cache", "drop")
                .unwrap(),
            single(2, 3),
        ],
    );
    let coordinates = CoordinateBlock {
        conformers_2d: vec![
            Conformer2D::new(7, vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]])
                .with_prop("dim", "two"),
        ],
        conformers_3d: vec![
            Conformer3D::new(
                9,
                vec![
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [2.0, 0.0, 0.0],
                    [3.0, 0.0, 0.0],
                ],
                true,
            )
            .with_prop("dim", "three"),
        ],
        source_coordinate_dim: Some(CoordinateDimension::ThreeD),
        source_conformer_order: None,
    };
    let properties = MoleculeProperties::default()
        .with_name("named")
        .with_sdf_data_field("raw", "preserve")
        .with_prop("user", "keep")
        .unwrap()
        .with_computed_prop("cache", "drop")
        .unwrap()
        .with_sdf_property_list(SdfPropertyList::new(
            SdfPropertyListTarget::Atom,
            "atoms",
            vec![
                Some("c".into()),
                Some("h1".into()),
                Some("o".into()),
                Some("h2".into()),
            ],
        ))
        .with_sdf_property_list(SdfPropertyList::new(
            SdfPropertyListTarget::Bond,
            "bonds",
            vec![Some("ch".into()), Some("co".into()), Some("oh".into())],
        ));
    let output =
        remove_hydrogens_with_params(source, coordinates, properties, &no_sanitize()).unwrap();

    assert_eq!(output.coordinates.conformers_2d[0].id(), 7);
    assert_eq!(output.coordinates.conformers_3d[0].id(), 9);
    assert_eq!(
        output.coordinates.conformers_2d[0]
            .props()
            .get(b"dim".as_slice())
            .map(|value| value.as_bytes()),
        Some(b"two".as_slice())
    );
    assert_eq!(
        output.coordinates.conformers_2d[0].coordinates(),
        &[[0.0, 0.0], [2.0, 0.0]]
    );
    assert_eq!(
        output.coordinates.conformers_3d[0].coordinates(),
        &[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
    );
    assert_eq!(
        output.coordinates.source_coordinate_dim,
        Some(CoordinateDimension::ThreeD)
    );
    assert_eq!(
        output.properties.name().map(|value| value.as_bytes()),
        Some(b"named".as_slice())
    );
    assert_eq!(
        output.properties.prop("user"),
        Some(&PropertyValue::String("keep".into()))
    );
    assert_eq!(output.properties.prop("cache"), None);
    assert_eq!(
        output.properties.sdf_data_fields(),
        &[("raw".into(), "preserve".into())]
    );
    assert_eq!(
        output.properties.sdf_property_lists()[0].values(),
        &[Some("c".into()), Some("o".into())]
    );
    assert_eq!(
        output.properties.sdf_property_lists()[1].values(),
        &[Some("co".into())]
    );
    assert_eq!(
        output.topology.atoms[0].prop("atom-user"),
        Some(&PropertyValue::String("c".to_owned().into()))
    );
    assert_eq!(output.topology.atoms[0].prop("atom-cache"), None);
    assert_eq!(
        output.topology.atoms[1].prop("atom-user"),
        Some(&PropertyValue::String("o".to_owned().into()))
    );
    assert_eq!(
        output.topology.bonds[0].prop("bond-user"),
        Some(&PropertyValue::String("co".to_owned().into()))
    );
    assert_eq!(output.topology.bonds[0].prop("bond-cache"), None);
}

#[test]
fn higher_degree_removal_remaps_sgroups_and_enhanced_stereo_without_stale_ids() {
    let groups = vec![
        SubstanceGroup::new(SubstanceGroupId::new(0), SubstanceGroupKind::Data)
            .with_atoms(vec![atom(0), atom(2)]),
    ];
    let stereo = vec![
        StereoGroup::new(StereoGroupKind::Or, vec![atom(0), atom(2)], Vec::new())
            .expect("valid distinct stereo members")
            .with_id(17),
    ];
    let source = topology_with_state(
        vec![
            AtomSpec::new(Element::C),
            AtomSpec::new(Element::H),
            AtomSpec::new(Element::O),
        ],
        vec![single(0, 1), single(1, 2)],
        groups,
        stereo,
    );
    let output = remove_hydrogens_with_params(
        source,
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &RemoveHsParams {
            remove_higher_degrees: true,
            sanitize: false,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(output.topology.atoms.len(), 2);
    assert!(output.topology.bonds.is_empty());
    assert_eq!(
        output.topology.substance_groups[0].atoms(),
        &[atom(0), atom(1)]
    );
    assert_eq!(
        output.topology.stereo_groups[0].atoms(),
        &[atom(0), atom(1)]
    );
    assert_eq!(output.topology.stereo_groups[0].id(), Some(17));
    output.topology.validate().unwrap();
}

#[test]
fn sanitize_respects_options_and_runs_after_preliminary_isotope_removal() {
    let unsanitized = remove_hydrogens_with_params(
        overvalent_carbon(AtomSpec::new(Element::H)),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &no_sanitize(),
    )
    .unwrap();
    assert_eq!(unsanitized.topology.atoms.len(), 6);

    let sanitized = remove_hydrogens_with_params(
        overvalent_carbon(AtomSpec::new(Element::H)),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &RemoveHsParams::default(),
    );
    assert!(matches!(sanitized, Err(HydrogenError::Sanitize(_))));

    let implicit_only = remove_hydrogens_with_params(
        overvalent_carbon(AtomSpec::new(Element::H).with_implicit_hydrogen(true)),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &RemoveHsParams {
            remove_nonimplicit: false,
            sanitize: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(implicit_only.topology.atoms.len(), 6);

    // AddHs.cpp's outer bitset still has six rows after the preliminary
    // pass removes H. No set bits does not suppress outer sanitizeMol.
    let preliminary_only = remove_hydrogens_with_params(
        overvalent_carbon(AtomSpec::new(Element::H)),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &RemoveHsParams {
            remove_and_track_isotopes: true,
            sanitize: true,
            ..Default::default()
        },
    );
    assert!(matches!(preliminary_only, Err(HydrogenError::Sanitize(_))));
}

#[test]
fn post_removal_chiral_explicit_h_normalization_respects_no_implicit() {
    for (no_implicit, expected) in [(false, 0), (true, 3)] {
        let center = AtomSpec::new(Element::C)
            .with_chiral_tag(ChiralTag::TetrahedralCw)
            .with_explicit_hydrogens(1)
            .with_no_implicit(no_implicit);
        let output = remove_hydrogens_with_params(
            topology(
                vec![center, AtomSpec::new(Element::H), AtomSpec::new(Element::H)],
                vec![single(0, 1), single(0, 2)],
            ),
            CoordinateBlock::default(),
            MoleculeProperties::default(),
            &no_sanitize(),
        )
        .unwrap();
        assert_eq!(output.topology.atoms[0].explicit_hydrogens(), expected);
        // Source AddHs.cpp refreshes only the normalized noImplicit=false
        // atom; noImplicit=true retains its pre-removal cached scalar pair.
        let valence = output.final_valence.as_ref().unwrap();
        assert_eq!(valence.explicit_valence, [if no_implicit { 3 } else { 0 }]);
        assert_eq!(
            valence.implicit_hydrogens,
            [if no_implicit { 0 } else { 4 }]
        );
        assert_eq!(
            output.topology.atoms[0].source_valence_facts(),
            valence.source_atom_facts(atom(0))
        );
    }
}

#[test]
fn source_warning_sites_are_typed_ordered_and_quietable() {
    let cases = [
        (
            topology(vec![AtomSpec::new(Element::H)], Vec::new()),
            RemoveHsParams {
                sanitize: false,
                ..Default::default()
            },
            HydrogenWarning::IsolatedHydrogen { hydrogen: atom(0) },
        ),
        (
            topology(
                vec![AtomSpec::new(Element::DUMMY), AtomSpec::new(Element::H)],
                vec![single(0, 1)],
            ),
            no_sanitize(),
            HydrogenWarning::DummyAtomNeighbor {
                hydrogen: atom(1),
                neighbor: atom(0),
            },
        ),
        (
            topology(
                vec![
                    AtomSpec::new(Element::PT).with_chiral_tag(ChiralTag::SquarePlanar),
                    AtomSpec::new(Element::H),
                ],
                vec![single(0, 1)],
            ),
            no_sanitize(),
            HydrogenWarning::NonTetrahedralStereoNeighbor {
                hydrogen: atom(1),
                neighbor: atom(0),
            },
        ),
        (
            topology(
                vec![AtomSpec::new(Element::C), AtomSpec::new(Element::H)],
                vec![single(0, 1).with_direction(BondDirection::BeginWedge)],
            ),
            RemoveHsParams {
                remove_with_wedged_bond: false,
                sanitize: false,
                ..Default::default()
            },
            HydrogenWarning::WedgedBond {
                hydrogen: atom(1),
                bond: bond_id(0),
            },
        ),
    ];
    for (mut source, params, expected) in cases {
        let cache = cosmolkit_core::assign_valence_with_options_for_topology(
            &source,
            cosmolkit_core::ValenceModel::RdkitLike,
            false,
        )
        .unwrap();
        cache.store_on_atoms(&mut source.atoms);
        let output = remove_hydrogens_with_params(
            source.clone(),
            CoordinateBlock::default(),
            MoleculeProperties::default(),
            &params,
        )
        .unwrap();
        assert_eq!(output.topology, source);
        assert_eq!(output.warnings, vec![expected]);

        let mut quiet = params;
        quiet.show_warnings = false;
        let quiet_output = remove_hydrogens_with_params(
            source,
            CoordinateBlock::default(),
            MoleculeProperties::default(),
            &quiet,
        )
        .unwrap();
        assert!(quiet_output.warnings.is_empty());
    }
}

#[test]
fn malformed_coordinate_and_property_rows_are_exact_and_atomic() {
    let source = carbon_hydrogen(AtomSpec::new(Element::H));
    let source_snapshot = source.clone();
    let coordinates = CoordinateBlock {
        conformers_2d: vec![Conformer2D::new(4, vec![[0.0, 0.0]])],
        ..Default::default()
    };
    let coordinates_snapshot = coordinates.clone();
    assert_eq!(
        coordinates
            .validate_for_atom_count(source.atoms.len())
            .map_err(HydrogenError::InvalidCoordinates),
        Err(HydrogenError::InvalidCoordinates(
            CoordinateValidationError::RowCount {
                dimension: "2D",
                conformer: 4,
                rows: 1,
                atom_count: 2,
            }
        ))
    );
    assert_eq!(source, source_snapshot);
    assert_eq!(coordinates, coordinates_snapshot);
}

#[test]
fn stereo_overflow_and_sanitize_errors_propagate_without_partial_output() {
    let overflow_source = topology(
        vec![
            AtomSpec::new(Element::C)
                .with_no_implicit(true)
                .with_explicit_hydrogens(u8::MAX),
            AtomSpec::new(Element::H),
        ],
        vec![single(0, 1)],
    );
    let snapshot = overflow_source.clone();
    // Pinned AddHs.cpp molRemoveH + Atom.h uint8 setter: 255 + 1 wraps to 0.
    // Retain the original input and identity; only the nonsource overflow
    // expectation is withdrawn. The source peer remains unchanged.
    let result = remove_hydrogens_with_params(
        overflow_source.clone(),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
        &no_sanitize(),
    )
    .unwrap();
    assert_eq!(result.topology.atoms.len(), 1);
    assert!(result.topology.bonds.is_empty());
    assert_eq!(result.topology.atoms[0].explicit_hydrogens(), 0);
    assert!(result.topology.atoms[0].no_implicit());
    assert_eq!(
        result.final_valence.as_ref().unwrap().explicit_valence,
        vec![0]
    );
    assert_eq!(
        result.final_valence.as_ref().unwrap().implicit_hydrogens,
        vec![0]
    );
    assert_eq!(overflow_source, snapshot);

    let sanitize_source = overvalent_carbon(AtomSpec::new(Element::H));
    let sanitize_snapshot = sanitize_source.clone();
    assert!(matches!(
        remove_hydrogens_impl(
            sanitize_source.clone(),
            CoordinateBlock::default(),
            MoleculeProperties::default(),
        ),
        Err(HydrogenError::Sanitize(_))
    ));
    assert_eq!(sanitize_source, sanitize_snapshot);
}

#[test]
fn strict_failure_preserves_h_deletion_and_the_sanitizer_state() {
    use cosmolkit_core::{PropertyCacheError, SanitizeError, ValenceAssignment, ValenceError};

    // Raw [H]C(C)(C)(C)(C)C and its zero-H counterpart. Atom and
    // bond indices below are the source rows, including the leading H.
    for has_leading_h in [true, false] {
        let center = usize::from(has_leading_h);
        let mut atoms = vec![AtomSpec::new(Element::H); center];
        atoms.extend(vec![AtomSpec::new(Element::C); 6]);
        let mut bonds: Vec<_> = (0..center).map(|h| single(h, center)).collect();
        bonds.extend((1..=5).map(|i| single(center, center + i)));
        let coords: Vec<_> = (0..atoms.len()).map(|i| [i as f64, 0.0, 0.0]).collect();
        let coordinates = CoordinateBlock {
            conformers_3d: vec![Conformer3D::new(7, coords.clone(), true)],
            ..Default::default()
        };
        let properties = MoleculeProperties::default()
            .with_prop("user", "keep")
            .unwrap()
            .with_computed_prop("cache", "drop")
            .unwrap();

        let cosmolkit_core::RemoveHydrogensOutcome::DomainFailure {
            reached,
            source: error,
            preserves_input_rings: false,
        } = cosmolkit_core::remove_hydrogens_for_cleanup(
            topology(atoms, bonds),
            coordinates,
            properties,
            None,
            None,
        )
        .unwrap()
        else {
            panic!("strict sanitization must fail")
        };
        assert!(
            matches!(error, HydrogenError::Sanitize(SanitizeError::Properties {
            source: PropertyCacheError::Valence(ValenceError::InvalidValence { atom: invalid, .. }), ..
        }) if invalid == atom(0))
        );

        assert!(
            reached
                .topology
                .atoms
                .iter()
                .all(|a| a.atomic_number() == 6)
        );
        let expected_atoms: Vec<_> = (center..center + 6).map(|i| Some(atom(i))).collect();
        let expected_bonds: Vec<_> = (center..center + 5).map(|i| Some(bond_id(i))).collect();
        assert_eq!(reached.mapping.atoms().new_to_old(), expected_atoms);
        assert_eq!(reached.mapping.bonds().new_to_old(), expected_bonds);
        let conformer = &reached.coordinates.conformers_3d[0];
        assert_eq!(conformer.id(), 7);
        assert_eq!(conformer.coordinates(), &coords[center..]);

        let stored = ValenceAssignment::from_stored_fields(&reached.topology.atoms);
        assert_eq!(stored.explicit_valence, [5, 1, 1, 1, 1, 1]);
        assert_eq!(stored.implicit_hydrogens, [0, 3, 3, 3, 3, 3]);
        assert_eq!(reached.final_valence.as_ref(), Some(&stored));
        assert!(reached.final_rings.is_none());
        assert!(reached.properties.prop("cache").is_none());
        assert_eq!(
            reached.properties.prop("user"),
            Some(&PropertyValue::String("keep".into()))
        );
    }
}

#[test]
fn failed_h_removal_publishes_only_already_deleted_bonds() {
    use cosmolkit_core::{ValenceError, symmetrized_sssr};

    // Source order is C[H].C1CC1, optionally followed by an explicit H
    // on the final ring atom. Hydrogen deletion runs in reverse index order.
    for remove_before_failure in [false, true] {
        let mut atoms = vec![
            AtomSpec::new(Element::C)
                .with_explicit_hydrogens(127)
                .with_computed_prop("atom-cache", "keep")
                .unwrap(),
            AtomSpec::new(Element::H),
            AtomSpec::new(Element::C),
            AtomSpec::new(Element::C),
            AtomSpec::new(Element::C),
        ];
        let mut bonds = vec![
            single(0, 1)
                .with_computed_prop("bond-cache", "keep")
                .unwrap(),
            single(2, 3),
            single(3, 4),
            single(4, 2),
        ];
        if remove_before_failure {
            atoms.push(AtomSpec::new(Element::H));
            bonds.push(single(4, 5));
        }
        let input = topology(atoms, bonds);
        let rings = symmetrized_sssr(&input, &Default::default()).unwrap();
        let properties = MoleculeProperties::default()
            .with_computed_prop("cache", "keep")
            .unwrap();

        let cosmolkit_core::RemoveHydrogensOutcome::DomainFailure {
            reached,
            source: error,
            preserves_input_rings,
        } = cosmolkit_core::remove_hydrogens_for_cleanup(
            input,
            CoordinateBlock::default(),
            properties,
            Some(rings),
            None,
        )
        .unwrap()
        else {
            panic!("removal must fail on the unreadable heavy-atom valence")
        };
        assert_eq!(preserves_input_rings, !remove_before_failure);
        assert!(
            matches!(error, HydrogenError::Valence(ValenceError::ExplicitValenceCacheNotInitialized { atom: bad }) if bad == atom(0))
        );
        assert_eq!(reached.mapping.retained_atom_indices(), [0, 1, 2, 3, 4]);
        assert_eq!(reached.topology.bonds.len(), 4);
        assert_eq!(reached.topology.atoms[1].atomic_number(), 1);
        assert!(reached.topology.atoms[0].prop("atom-cache").is_some());
        assert!(reached.topology.bonds[0].prop("bond-cache").is_some());
        assert_eq!(
            reached.properties.prop("cache"),
            Some(&PropertyValue::String("keep".into()))
        );
        assert_eq!(
            reached.final_rings.as_ref().map(|r| r.num_rings()),
            (!remove_before_failure).then_some(1)
        );
    }
}

#[test]
fn sanitize_cache_precondition_retains_removed_hydrogen_and_cleared_properties() {
    use cosmolkit_core::{CleanupError, RemoveHydrogensOutcome, SanitizeError, ValenceError};

    let input = topology(
        vec![
            AtomSpec::new(Element::C)
                .with_explicit_hydrogens(128)
                .with_no_implicit(true),
            AtomSpec::new(Element::C),
            AtomSpec::new(Element::H),
        ],
        vec![single(1, 2)],
    );
    let properties = MoleculeProperties::default()
        .with_computed_prop("cache", "drop")
        .unwrap();
    let RemoveHydrogensOutcome::DomainFailure {
        reached,
        source,
        preserves_input_rings: false,
    } = cosmolkit_core::remove_hydrogens_for_cleanup(
        input,
        CoordinateBlock::default(),
        properties,
        None,
        None,
    )
    .unwrap()
    else {
        panic!("expected the organometallic cleanup cache precondition")
    };

    assert!(
        matches!(source, HydrogenError::Sanitize(SanitizeError::Cleanup {
        source: CleanupError::Valence(ValenceError::ExplicitValenceCacheNotInitialized { atom: bad }), ..
    }) if bad == atom(0))
    );
    assert_eq!(reached.mapping.retained_atom_indices(), [0, 1]);
    assert!(reached.topology.bonds.is_empty());
    assert!(reached.properties.prop("cache").is_none());
}

#[test]
fn empty_h_removal_clears_computed_properties_without_sanitizing() {
    let properties = MoleculeProperties::default()
        .with_computed_prop("cache", "drop")
        .unwrap()
        .with_prop("user", "keep")
        .unwrap();

    let cosmolkit_core::RemoveHydrogensOutcome::Complete(reached) =
        cosmolkit_core::remove_hydrogens_for_cleanup(
            topology(vec![], vec![]),
            CoordinateBlock::default(),
            properties,
            None,
            None,
        )
        .unwrap()
    else {
        panic!("empty removal must succeed")
    };

    assert!(reached.topology.atoms.is_empty());
    assert!(reached.final_rings.is_none());
    assert!(reached.properties.prop("cache").is_none());
    assert!(reached.properties.prop("numArom").is_none());
    assert_eq!(
        reached.properties.prop("user"),
        Some(&PropertyValue::String("keep".into()))
    );
}
