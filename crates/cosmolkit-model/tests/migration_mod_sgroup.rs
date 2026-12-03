use cosmolkit_model::{
    AtomId, BondId, SGroupAttachPoint, SGroupBondRole, SGroupBracket, SGroupBracketStyle,
    SGroupCState, SGroupConnection, SGroupData, SGroupDisplay, StereoGroup, StereoGroupKind,
    SubstanceGroup, SubstanceGroupId, SubstanceGroupKind,
};

// Decode only the unchanged known UTF-8 expected fixtures at this test boundary.
fn fixture_text(value: &cosmolkit_model::PropertyText) -> &str {
    std::str::from_utf8(value.as_bytes()).expect("unchanged UTF-8 fixture bytes")
}
fn fixture_value(value: &cosmolkit_model::PropertyValue) -> &str {
    fixture_text(value.as_string().expect("original string fixture kind"))
}

fn atom(index: usize) -> AtomId {
    AtomId::new(index)
}

fn bond(index: usize) -> BondId {
    BondId::new(index)
}

fn sgroup(index: usize) -> SubstanceGroupId {
    SubstanceGroupId::new(index)
}

#[test]
fn value_vocabularies_cover_every_frozen_branch() {
    let kinds = [
        SubstanceGroupKind::Data,
        SubstanceGroupKind::Superatom,
        SubstanceGroupKind::MultipleGroup,
        SubstanceGroupKind::StructuralRepeatUnit,
        SubstanceGroupKind::Monomer,
        SubstanceGroupKind::Copolymer,
        SubstanceGroupKind::Crosslink,
        SubstanceGroupKind::Graft,
        SubstanceGroupKind::Modification,
        SubstanceGroupKind::Mer,
        SubstanceGroupKind::AnyPolymer,
        SubstanceGroupKind::MixtureComponent,
        SubstanceGroupKind::Mixture,
        SubstanceGroupKind::Formulation,
        SubstanceGroupKind::Generic("VENDOR".into()),
    ];
    assert_eq!(kinds.len(), 15);
    assert_eq!(kinds[14], SubstanceGroupKind::Generic("VENDOR".into()));

    assert_eq!(
        [SGroupBondRole::Crossing, SGroupBondRole::Contained],
        [SGroupBondRole::Crossing, SGroupBondRole::Contained]
    );
    assert_eq!(
        [
            SGroupConnection::HeadToHead,
            SGroupConnection::HeadToTail,
            SGroupConnection::Either,
            SGroupConnection::Unknown("vendor".into()),
        ]
        .len(),
        4
    );
    assert_eq!(
        [
            SGroupBracketStyle::Bracket,
            SGroupBracketStyle::Parenthesis,
            SGroupBracketStyle::None,
            SGroupBracketStyle::Unknown("vendor".into()),
        ]
        .len(),
        4
    );
    assert_eq!(
        [
            StereoGroupKind::Absolute,
            StereoGroupKind::Or,
            StereoGroupKind::And,
        ],
        [
            StereoGroupKind::Absolute,
            StereoGroupKind::Or,
            StereoGroupKind::And,
        ]
    );
}

#[test]
fn substance_group_defaults_and_builders_preserve_all_typed_state() {
    let empty = SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data);
    assert_eq!(empty.id(), sgroup(0));
    assert_eq!(empty.kind(), &SubstanceGroupKind::Data);
    assert_eq!(empty.rdkit_sequence_id(), None);
    assert_eq!(empty.external_id(), None);
    assert!(empty.atoms().is_empty());
    assert!(empty.bonds().is_empty());
    assert!(empty.head_crossing_bonds().is_empty());
    assert!(empty.crossing_bond_correspondence().is_empty());
    assert!(empty.parent_atoms().is_empty());
    assert_eq!(empty.parent(), None);
    assert_eq!(empty.label(), None);
    assert_eq!(empty.connection(), None);
    assert_eq!(empty.subtype(), None);
    assert_eq!(empty.bracket_style(), None);
    assert_eq!(empty.expansion_state(), None);
    assert_eq!(empty.class(), None);
    assert_eq!(empty.component_number(), None);
    assert_eq!(empty.display(), None);
    assert_eq!(empty.data(), None);
    assert!(empty.attach_points().is_empty());
    assert!(empty.cstates().is_empty());
    assert!(empty.props().is_empty());
    assert!(empty.data_fields().is_empty());

    let display = SGroupDisplay {
        brackets: vec![SGroupBracket {
            points: [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]],
        }],
        field_position: Some([5.0, 6.0]),
        display_tag: Some("DA".into()),
    };
    let data = SGroupData {
        field_name: Some("FIELD".into()),
        field_type: Some("TYPE".into()),
        field_info: Some("INFO".into()),
        field_display: Some("DISPLAY".into()),
        units: Some("UNIT".into()),
        query_type: Some("QT".into()),
        query_op: Some("QO".into()),
        values: vec!["first".into(), "second".into()],
    };
    let attach_point = SGroupAttachPoint {
        atom: atom(2),
        leaving_atom: Some(atom(3)),
        label: Some("AP".into()),
        order: Some(7),
    };
    let cstate = SGroupCState {
        bond: bond(4),
        vector: [8.0, 9.0, 10.0],
    };
    let group = SubstanceGroup::new(sgroup(1), SubstanceGroupKind::Generic("X".into()))
        .with_rdkit_sequence_id(101)
        .with_external_id(202)
        .with_atoms(vec![atom(2), atom(1)])
        .with_bonds(vec![bond(4), bond(3)])
        .with_bond_role(bond(4), SGroupBondRole::Contained)
        .with_head_crossing_bonds(vec![bond(3), bond(4), bond(3)])
        .with_crossing_bond_correspondence(vec![bond(4), bond(3)])
        .with_parent_atoms(vec![atom(1)])
        .with_parent(sgroup(0))
        .with_label("label")
        .with_connection(SGroupConnection::Unknown("CX".into()))
        .with_subtype("ALT")
        .with_bracket_style(SGroupBracketStyle::Unknown("BX".into()))
        .with_expansion_state("expanded")
        .with_class("CHEM")
        .with_component_number(3)
        .with_display(display.clone())
        .with_data(data.clone())
        .with_attach_points(vec![attach_point.clone()])
        .with_cstates(vec![cstate])
        .with_prop("vendor", "kept")
        .expect("valid original property fixture")
        .with_data_field("raw-1")
        .with_data_field("raw-2");

    assert_eq!(group.id(), sgroup(1));
    assert_eq!(group.rdkit_sequence_id(), Some(101));
    assert_eq!(group.external_id(), Some(202));
    assert_eq!(group.kind(), &SubstanceGroupKind::Generic("X".into()));
    assert_eq!(group.atoms(), &[atom(2), atom(1)]);
    assert_eq!(group.bonds(), &[bond(4), bond(3)]);
    assert_eq!(group.head_crossing_bonds(), &[bond(3), bond(4), bond(3)]);
    assert_eq!(group.crossing_bond_correspondence(), &[bond(4), bond(3)]);
    assert_eq!(group.bond_role(bond(4)), SGroupBondRole::Contained);
    assert_eq!(group.bond_role(bond(3)), SGroupBondRole::Crossing);
    assert_eq!(group.parent_atoms(), &[atom(1)]);
    assert_eq!(group.parent(), Some(sgroup(0)));
    assert_eq!(group.label().map(fixture_text), Some("label"));
    assert_eq!(
        group.connection(),
        Some(&SGroupConnection::Unknown("CX".into()))
    );
    assert_eq!(group.subtype().map(fixture_text), Some("ALT"));
    assert_eq!(
        group.bracket_style(),
        Some(&SGroupBracketStyle::Unknown("BX".into()))
    );
    assert_eq!(group.expansion_state().map(fixture_text), Some("expanded"));
    assert_eq!(group.class().map(fixture_text), Some("CHEM"));
    assert_eq!(group.component_number(), Some(3));
    assert_eq!(group.display(), Some(&display));
    assert_eq!(group.data(), Some(&data));
    assert_eq!(group.attach_points(), &[attach_point]);
    assert_eq!(group.cstates(), &[cstate]);
    assert_eq!(group.clone(), group);
    assert_eq!(
        group.props().get("vendor".as_bytes()).map(fixture_value),
        Some("kept")
    );
    assert_eq!(
        group
            .data_fields()
            .iter()
            .map(fixture_text)
            .collect::<Vec<_>>(),
        &["raw-1", "raw-2"]
    );
}

#[test]
fn canonical_sgroup_value_capacity_preserves_complete_xyz_and_ordered_bond_references() {
    let bracket = SGroupBracket {
        points: [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]],
    };
    let cstate = SGroupCState {
        bond: bond(2),
        vector: [-1.0, 0.0, 3.5],
    };
    let group = SubstanceGroup::new(sgroup(0), SubstanceGroupKind::StructuralRepeatUnit)
        .with_bonds(vec![bond(0), bond(1), bond(2)])
        .with_head_crossing_bonds(vec![bond(2), bond(0), bond(2)])
        .with_crossing_bond_correspondence(vec![bond(1), bond(1), bond(0)])
        .with_display(SGroupDisplay {
            brackets: vec![bracket],
            ..SGroupDisplay::default()
        })
        .with_cstates(vec![cstate]);

    assert_eq!(group.display().expect("display").brackets, vec![bracket]);
    assert_eq!(group.cstates(), &[cstate]);
    assert_eq!(group.head_crossing_bonds(), &[bond(2), bond(0), bond(2)]);
    assert_eq!(
        group.crossing_bond_correspondence(),
        &[bond(1), bond(1), bond(0)]
    );
    assert!(group.includes_bond(bond(0)));
    assert!(group.includes_bond(bond(1)));
    assert!(group.includes_bond(bond(2)));
    assert_eq!(group.clone(), group);
}

#[test]
fn substance_group_mutators_preserve_order_and_remove_only_first_match() {
    let mut group = SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Superatom);
    group.set_id(sgroup(4));
    group.set_rdkit_sequence_id(11);
    group.set_external_id(12);
    group.set_parent(sgroup(3));
    group.set_label("SUP");
    group.set_connection(SGroupConnection::HeadToTail);
    group.set_subtype("RAN");
    group.set_bracket_style(SGroupBracketStyle::Parenthesis);
    group.set_expansion_state("contracted");
    group.set_class("AA");
    group.set_component_number(8);
    group.push_atom(atom(1));
    group.push_atom(atom(2));
    group.push_atom(atom(1));
    group.push_parent_atom(atom(1));
    group.push_parent_atom(atom(2));
    group.push_parent_atom(atom(1));
    group.push_bond_with_role(bond(1), SGroupBondRole::Contained);
    group.push_bond(bond(2));
    group.push_bond(bond(1));
    group.push_head_crossing_bond(bond(2));
    group.push_head_crossing_bond(bond(2));
    group.push_crossing_bond_correspondence(bond(1));
    group.push_data_field("a");
    group.push_data_field("b");
    group.push_attach_point(SGroupAttachPoint {
        atom: atom(1),
        leaving_atom: Some(atom(9)),
        label: None,
        order: None,
    });
    group.push_attach_point(SGroupAttachPoint {
        atom: atom(2),
        leaving_atom: Some(atom(9)),
        label: Some("two".into()),
        order: Some(2),
    });
    group.push_cstate(SGroupCState {
        bond: bond(2),
        vector: [2.0, 3.0, 4.0],
    });
    group.display_mut().display_tag = Some("tag".into());
    group.data_mut().values.push("value".into());
    group
        .set_prop("keep", "yes")
        .expect("valid original property fixture");
    group
        .set_prop("clear", "me")
        .expect("valid original property fixture");
    group
        .clear_prop("clear")
        .expect("valid original property fixture");

    group.remove_atom(atom(1));
    group.remove_parent_atom(atom(1));
    group.remove_bond(bond(1));
    assert_eq!(group.atoms(), &[atom(2), atom(1)]);
    assert_eq!(group.parent_atoms(), &[atom(2), atom(1)]);
    assert_eq!(group.bonds(), &[bond(2), bond(1)]);
    assert_eq!(group.head_crossing_bonds(), &[bond(2), bond(2)]);
    assert_eq!(group.crossing_bond_correspondence(), &[bond(1)]);
    assert_eq!(group.bond_role(bond(1)), SGroupBondRole::Contained);

    group.remove_bond(bond(1));
    assert_eq!(group.bonds(), &[bond(2)]);
    assert_eq!(group.bond_role(bond(1)), SGroupBondRole::Crossing);
    let unchanged = group
        .clone()
        .with_bond_role(bond(99), SGroupBondRole::Contained);
    assert_eq!(unchanged.bond_role(bond(99)), SGroupBondRole::Crossing);

    group.clear_attach_point_leaving_atom(atom(9));
    assert!(
        group
            .attach_points()
            .iter()
            .all(|point| point.leaving_atom.is_none())
    );
    assert_eq!(group.id(), sgroup(4));
    assert_eq!(group.rdkit_sequence_id(), Some(11));
    assert_eq!(group.external_id(), Some(12));
    assert_eq!(group.parent(), Some(sgroup(3)));
    assert_eq!(group.label().map(fixture_text), Some("SUP"));
    assert_eq!(group.connection(), Some(&SGroupConnection::HeadToTail));
    assert_eq!(group.subtype().map(fixture_text), Some("RAN"));
    assert_eq!(
        group.bracket_style(),
        Some(&SGroupBracketStyle::Parenthesis)
    );
    assert_eq!(
        group.expansion_state().map(fixture_text),
        Some("contracted")
    );
    assert_eq!(group.class().map(fixture_text), Some("AA"));
    assert_eq!(group.component_number(), Some(8));
    assert_eq!(
        group
            .data_fields()
            .iter()
            .map(fixture_text)
            .collect::<Vec<_>>(),
        &["a", "b"]
    );
    assert_eq!(
        group
            .display()
            .and_then(|value| value.display_tag.as_ref().map(fixture_text)),
        Some("tag")
    );
    assert_eq!(
        group
            .data()
            .expect("data")
            .values
            .iter()
            .map(fixture_text)
            .collect::<Vec<_>>(),
        &["value"]
    );
    assert_eq!(
        group.props().get("keep".as_bytes()).map(fixture_value),
        Some("yes")
    );
    assert!(!group.props().contains_key("clear".as_bytes()));
}

#[test]
fn membership_predicates_include_every_reference_category() {
    let group = SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data)
        .with_atoms(vec![atom(1)])
        .with_parent_atoms(vec![atom(2)])
        .with_bonds(vec![bond(3)])
        .with_head_crossing_bonds(vec![bond(7), bond(7)])
        .with_crossing_bond_correspondence(vec![bond(8)])
        .with_attach_points(vec![SGroupAttachPoint {
            atom: atom(4),
            leaving_atom: Some(atom(5)),
            label: None,
            order: None,
        }])
        .with_cstates(vec![SGroupCState {
            bond: bond(6),
            vector: [0.0, 0.0, 0.0],
        }]);

    for referenced in [atom(1), atom(2), atom(4), atom(5)] {
        assert!(group.includes_atom(referenced));
    }
    assert!(!group.includes_atom(atom(0)));
    assert!(group.includes_bond(bond(3)));
    assert!(group.includes_bond(bond(6)));
    // SubstanceGroup.cpp::includesBond reads d_bonds and d_cstates only.
    // XBHEAD/XBCORR properties are not membership rows in RDKit.
    assert!(!group.includes_bond(bond(7)));
    assert!(!group.includes_bond(bond(8)));
    assert!(!group.includes_bond(bond(0)));
}

#[test]
fn source_bond_deletion_removes_complete_crossing_correspondence_pairs() {
    // CXSmilesOps.cpp stores alternating head/tail IDs. Losing either end
    // removes the correspondence, without joining ends of different pairs.
    for (input, removed, expected) in [
        (&[1, 3, 5, 7, 1, 3][..], 1, &[4, 6][..]),
        (&[1, 3, 5, 7, 1, 3][..], 3, &[4, 6][..]),
        (&[1, 3, 5, 7, 1, 3][..], 5, &[1, 3, 1, 3][..]),
        (&[1, 3, 5, 7, 1, 3][..], 7, &[1, 3, 1, 3][..]),
        (&[1, 3, 5, 7][..], 0, &[0, 2, 4, 6][..]),
        (&[1, 3, 5, 7][..], 9, &[1, 3, 5, 7][..]),
        (&[3, 3][..], 3, &[][..]),
        (&[][..], 3, &[][..]),
    ] {
        let mut groups = vec![
            SubstanceGroup::new(sgroup(0), SubstanceGroupKind::StructuralRepeatUnit)
                .with_bonds(vec![bond(8)])
                .with_head_crossing_bonds(vec![bond(1), bond(3), bond(5), bond(7)])
                .with_crossing_bond_correspondence(input.iter().copied().map(bond).collect()),
        ];
        cosmolkit_model::remove_source_groups_referencing_bond::<cosmolkit_model::TopologyEditError>(
            &mut groups,
            bond(removed),
            &mut |_| panic!("fixture has no parent/index properties"),
        )
        .expect("nonmember bond deletion retains the group");
        assert_eq!(groups.len(), 1);
        let actual: Vec<_> = groups[0]
            .crossing_bond_correspondence()
            .iter()
            .map(|id| id.index())
            .collect();
        assert_eq!(actual, expected, "input {input:?}, removed {removed}");
        let expected_heads: Vec<_> = [1, 3, 5, 7]
            .into_iter()
            .filter(|id| *id != removed)
            .map(|id| bond(if id > removed { id - 1 } else { id }))
            .collect();
        assert_eq!(groups[0].head_crossing_bonds(), expected_heads);
    }
}

fn fully_populated_group() -> SubstanceGroup {
    SubstanceGroup::new(sgroup(0), SubstanceGroupKind::MultipleGroup)
        .with_rdkit_sequence_id(31)
        .with_external_id(32)
        .with_atoms(vec![atom(0), atom(2)])
        .with_bonds(vec![bond(0), bond(2)])
        .with_bond_role(bond(2), SGroupBondRole::Contained)
        .with_parent_atoms(vec![atom(1)])
        .with_parent(sgroup(1))
        .with_label("MUL")
        .with_connection(SGroupConnection::Either)
        .with_subtype("ALT")
        .with_bracket_style(SGroupBracketStyle::Bracket)
        .with_expansion_state("expanded")
        .with_class("CHEM")
        .with_component_number(2)
        .with_display(SGroupDisplay {
            brackets: vec![SGroupBracket {
                points: [[1.0, 1.5, 1.75], [2.0, 2.5, 2.75], [3.0, 3.5, 3.75]],
            }],
            field_position: Some([3.0, 3.5]),
            display_tag: Some("tag".into()),
        })
        .with_data(SGroupData {
            field_name: Some("name".into()),
            field_type: Some("type".into()),
            field_info: Some("info".into()),
            field_display: Some("display".into()),
            units: Some("units".into()),
            query_type: Some("query-type".into()),
            query_op: Some("query-op".into()),
            values: vec!["one".into(), "two".into()],
        })
        .with_attach_points(vec![SGroupAttachPoint {
            atom: atom(2),
            leaving_atom: Some(atom(3)),
            label: Some("AP".into()),
            order: Some(4),
        }])
        .with_cstates(vec![SGroupCState {
            bond: bond(0),
            vector: [4.0, 5.0, 6.0],
        }])
        .with_prop("vendor", "property")
        .expect("valid original property fixture")
        .with_data_field("raw")
}

#[test]
fn substance_group_remap_maps_every_reference_and_preserves_other_state() {
    let group = fully_populated_group();
    let atom_map = [
        Some(atom(10)),
        Some(atom(11)),
        Some(atom(12)),
        Some(atom(13)),
    ];
    let bond_map = [Some(bond(20)), Some(bond(21)), Some(bond(22))];
    let sgroup_map = [Some(sgroup(4)), Some(sgroup(5))];
    assert!(group.can_remap_without_parent(&atom_map, &bond_map));

    let remapped = group
        .remapped(sgroup(9), &atom_map, &bond_map, &sgroup_map)
        .expect("all references are mapped");
    let expected = SubstanceGroup::new(sgroup(9), SubstanceGroupKind::MultipleGroup)
        .with_rdkit_sequence_id(31)
        .with_external_id(32)
        .with_atoms(vec![atom(10), atom(12)])
        .with_bonds(vec![bond(20), bond(22)])
        .with_bond_role(bond(22), SGroupBondRole::Contained)
        .with_parent_atoms(vec![atom(11)])
        .with_parent(sgroup(5))
        .with_label("MUL")
        .with_connection(SGroupConnection::Either)
        .with_subtype("ALT")
        .with_bracket_style(SGroupBracketStyle::Bracket)
        .with_expansion_state("expanded")
        .with_class("CHEM")
        .with_component_number(2)
        .with_display(group.display().expect("display").clone())
        .with_data(group.data().expect("data").clone())
        .with_attach_points(vec![SGroupAttachPoint {
            atom: atom(12),
            leaving_atom: Some(atom(13)),
            label: Some("AP".into()),
            order: Some(4),
        }])
        .with_cstates(vec![SGroupCState {
            bond: bond(20),
            vector: [4.0, 5.0, 6.0],
        }])
        .with_prop("vendor", "property")
        .expect("valid original property fixture")
        .with_data_field("raw");
    assert_eq!(remapped, expected);
}

#[test]
fn substance_group_remap_rejects_each_missing_reference_category() {
    let atom_map = [
        Some(atom(10)),
        Some(atom(11)),
        Some(atom(12)),
        Some(atom(13)),
    ];
    let bond_map = [Some(bond(20)), Some(bond(21)), Some(bond(22))];
    let sgroup_map = [Some(sgroup(4)), Some(sgroup(5))];

    let cases = [
        SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data).with_atoms(vec![atom(4)]),
        SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data).with_parent_atoms(vec![atom(4)]),
        SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data).with_attach_points(vec![
            SGroupAttachPoint {
                atom: atom(4),
                leaving_atom: None,
                label: None,
                order: None,
            },
        ]),
        SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data).with_attach_points(vec![
            SGroupAttachPoint {
                atom: atom(0),
                leaving_atom: Some(atom(4)),
                label: None,
                order: None,
            },
        ]),
        SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data).with_bonds(vec![bond(3)]),
        SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data)
            .with_bonds(vec![bond(3)])
            .with_bond_role(bond(3), SGroupBondRole::Contained),
        SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data).with_cstates(vec![SGroupCState {
            bond: bond(3),
            vector: [0.0, 0.0, 0.0],
        }]),
    ];
    for (case_index, group) in cases.into_iter().enumerate() {
        assert!(
            !group.can_remap_without_parent(&atom_map, &bond_map),
            "case {case_index} must fail the local precheck"
        );
        assert_eq!(
            group.remapped(sgroup(9), &atom_map, &bond_map, &sgroup_map),
            None,
            "case {case_index} must fail all-or-none remapping"
        );
    }

    let missing_parent =
        SubstanceGroup::new(sgroup(0), SubstanceGroupKind::Data).with_parent(sgroup(2));
    assert!(missing_parent.can_remap_without_parent(&atom_map, &bond_map));
    assert_eq!(
        missing_parent.remapped(sgroup(9), &atom_map, &bond_map, &sgroup_map),
        None
    );
}

#[test]
fn stereo_group_mutation_and_remap_are_ordered_and_all_or_none() {
    let mut group = StereoGroup::new(
        StereoGroupKind::Or,
        vec![atom(0), atom(1)],
        vec![bond(0), bond(1)],
    )
    .expect("valid distinct stereo members")
    .with_id(17);
    group.push_atom(atom(2)).unwrap();
    group.push_bond(bond(2)).unwrap();
    group.remove_atom(atom(0));
    group.remove_bond(bond(0));
    assert_eq!(group.id(), Some(17));
    assert_eq!(group.kind(), StereoGroupKind::Or);
    assert_eq!(group.atoms(), &[atom(1), atom(2)]);
    assert_eq!(group.bonds(), &[bond(1), bond(2)]);
    assert!(!group.is_empty());
    assert!(
        StereoGroup::new(StereoGroupKind::Absolute, vec![], vec![])
            .expect("valid distinct stereo members")
            .is_empty()
    );

    let atom_map = [Some(atom(10)), Some(atom(11)), Some(atom(12))];
    let bond_map = [Some(bond(20)), Some(bond(21)), Some(bond(22))];
    assert_eq!(
        group.remapped(&atom_map, &bond_map).unwrap(),
        Some(
            StereoGroup::new(
                StereoGroupKind::Or,
                vec![atom(11), atom(12)],
                vec![bond(21), bond(22)],
            )
            .expect("valid distinct stereo members")
            .with_id(17)
        )
    );
    assert_eq!(group.remapped(&atom_map[..2], &bond_map).unwrap(), None);
    assert_eq!(group.remapped(&atom_map, &bond_map[..2]).unwrap(), None);
}
