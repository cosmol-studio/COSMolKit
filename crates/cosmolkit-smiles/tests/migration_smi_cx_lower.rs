use cosmolkit_model::{
    AtomId, BondDirection, BondId, BondOrder, BondStereo, CoordinateDimension, PropertyValue,
    SGroupBondRole, SGroupConnection, StereoGroupKind, SubstanceGroupKind,
};
use cosmolkit_smiles::{SmilesParseError, SmilesParseParams, parse_smiles, write_cx_smiles};

fn parse(input: &str) -> cosmolkit_smiles::SmilesRecord {
    parse_smiles(input, &SmilesParseParams::default()).unwrap_or_else(|error| {
        panic!("failed to parse {input:?}: {error}");
    })
}

fn fixture_property_text(text: &cosmolkit_model::PropertyText) -> &str {
    std::str::from_utf8(text.as_bytes()).expect("original property fixture UTF-8 bytes")
}

fn string_property(value: Option<&PropertyValue>) -> Option<&str> {
    value.map(|value| {
        fixture_property_text(value.as_string().expect("original String property kind"))
    })
}

// These original fixtures compare UTF-8 source strings. Decode only at the
// test observation boundary: invalid bytes fail instead of being substituted.
fn fixture_writer_text(text: cosmolkit_model::PropertyText) -> String {
    String::from_utf8(text.into_bytes()).expect("original writer fixture UTF-8 bytes")
}

#[test]
fn coordinates_lower_into_dimension_specific_typed_conformers() {
    let record = parse("CCC |(0,0;1,2,0.001;3,4)(5,6,0.0011)|");
    // Pinned parse_coords always allocates Point3D; set3D(false) retains z.
    assert_eq!(record.coordinates.conformers_2d.len(), 0);
    assert_eq!(record.coordinates.conformers_3d.len(), 2);
    assert_eq!(
        record.coordinates.source_coordinate_dim,
        Some(CoordinateDimension::ThreeD)
    );
    assert_eq!(record.coordinates.conformers_3d[0].id(), 0);
    assert!(!record.coordinates.conformers_3d[0].is_3d());
    assert_eq!(
        record.coordinates.conformers_3d[0].coordinates(),
        &[[0.0, 0.0, 0.0], [1.0, 2.0, 0.001], [3.0, 4.0, 0.0]]
    );
    assert_eq!(record.coordinates.conformers_3d[1].id(), 1);
    assert!(record.coordinates.conformers_3d[1].is_3d());
    assert_eq!(
        record.coordinates.conformers_3d[1].coordinates(),
        &[[5.0, 6.0, 0.0011], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    );

    let truncated = parse("CC |(1,2;3,4;5,6)|");
    assert_eq!(truncated.coordinates.conformers_2d.len(), 0);
    assert!(!truncated.coordinates.conformers_3d[0].is_3d());
    assert_eq!(
        truncated.coordinates.conformers_3d[0].coordinates(),
        &[[1.0, 2.0, 0.0], [3.0, 4.0, 0.0]]
    );
    assert_eq!(
        truncated.coordinates.source_coordinate_dim,
        Some(CoordinateDimension::ThreeD)
    );
    assert_eq!(truncated.coordinates.conformers_2d.len(), 0);
    assert_eq!(truncated.coordinates.conformers_3d.len(), 1);
    assert!(!truncated.coordinates.conformers_3d[0].is_3d());

    // Candidate std::atof retains overflow as infinity in source Point3D storage.
    let overflow = parse("C |(1e309,0)|");
    assert_eq!(overflow.coordinates.conformers_3d.len(), 1);
    assert!(overflow.coordinates.conformers_2d.is_empty());
    assert!(!overflow.coordinates.conformers_3d[0].is_3d());
    assert_eq!(
        overflow.coordinates.conformers_3d[0].coordinates(),
        &[[f64::INFINITY, 0.0, 0.0]]
    );
}

#[test]
fn coordinates_preserve_explicit_source_infinity_and_nan_tokens() {
    let record = parse("C |(inf,-nan)|");
    // CX uses source Point3D storage even when the conformer is marked 2D.
    assert!(record.coordinates.conformers_2d.is_empty());
    assert_eq!(record.coordinates.conformers_3d.len(), 1);
    assert!(!record.coordinates.conformers_3d[0].is_3d());
    let point = record.coordinates.conformers_3d[0].coordinates()[0];
    assert_eq!(point[0], f64::INFINITY);
    assert!(point[1].is_nan());
    assert!(point[1].is_sign_negative());
    assert_eq!(point[2].to_bits(), 0.0_f64.to_bits());
}

#[test]
fn labels_values_and_properties_preserve_source_order_and_special_label_policy() {
    let record = parse(concat!(
        "[*][*]C |$Pol_p;Mod_p;ordinary;ignored$,$_AV:first;;third;ignored$,",
        "atomProp:0.key.old:0.key.new:2.kind.value:9.skip.value|"
    ));
    assert_eq!(record.topology.atoms[0].prop("atomLabel"), None);
    assert_eq!(
        string_property(record.topology.atoms[0].prop("dummyLabel")),
        Some("Pol")
    );
    assert_eq!(record.topology.atoms[1].prop("atomLabel"), None);
    assert_eq!(
        string_property(record.topology.atoms[1].prop("dummyLabel")),
        Some("Mod")
    );
    assert_eq!(
        string_property(record.topology.atoms[2].prop("atomLabel")),
        Some("ordinary")
    );
    assert_eq!(
        string_property(record.topology.atoms[0].prop("molFileValue")),
        Some("first")
    );
    assert_eq!(record.topology.atoms[1].prop("molFileValue"), None);
    assert_eq!(
        string_property(record.topology.atoms[2].prop("molFileValue")),
        Some("third")
    );
    assert_eq!(
        string_property(record.topology.atoms[0].prop("key")),
        Some("new")
    );
    assert_eq!(
        string_property(record.topology.atoms[2].prop("kind")),
        Some("value")
    );

    for label in [
        "star_e", "Q_e", "QH_p", "AH_p", "X_p", "XH_p", "M_p", "MH_p",
    ] {
        let input = format!("* |${label}$|");
        let error = parse_smiles(&input, &Default::default()).unwrap_err();
        assert!(
            matches!(error, SmilesParseError::UnsupportedCx(_)),
            "{label}: {error:?}"
        );
    }
}

#[test]
fn coordinate_hydrogen_and_zero_bonds_validate_ranges_and_orientation() {
    let record = parse("NOC |C:1.0,H:2.1,Z:9,0|");
    assert_eq!(record.topology.bonds[0].order(), BondOrder::Zero);
    assert_eq!(record.topology.bonds[1].order(), BondOrder::Hydrogen);
    assert_eq!(record.topology.bonds[1].begin(), AtomId::new(2));
    assert_eq!(record.topology.bonds[1].end(), AtomId::new(1));

    let ignored = parse("CC |C:8.0,C:0.8,Z:8|");
    assert_eq!(ignored.topology.bonds[0].order(), BondOrder::Single);

    let error = parse_smiles("CCC |C:2.0|", &Default::default()).unwrap_err();
    assert!(matches!(error, SmilesParseError::Cx(_)));
}

#[test]
fn enhanced_stereo_merges_repeated_groups_and_filters_invalid_atoms_in_lax_mode() {
    let input = "CCCC |a:0,9,o:1,o:2,9,&7:3,&8:9|";
    assert!(matches!(
        parse_smiles(input, &Default::default()),
        Err(SmilesParseError::Cx(message)) if message.contains("atom index 9")
    ));
    let record = parse_smiles(
        input,
        &SmilesParseParams {
            strict_cxsmiles: false,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(record.topology.stereo_groups.len(), 3);
    assert_eq!(
        record.topology.stereo_groups[0].kind(),
        StereoGroupKind::Absolute
    );
    assert_eq!(record.topology.stereo_groups[0].id(), Some(0));
    assert_eq!(record.topology.stereo_groups[0].atoms(), &[AtomId::new(0)]);
    assert_eq!(record.topology.stereo_groups[1].kind(), StereoGroupKind::Or);
    assert_eq!(record.topology.stereo_groups[1].id(), Some(0));
    assert_eq!(
        record.topology.stereo_groups[1].atoms(),
        &[AtomId::new(1), AtomId::new(2)]
    );
    assert_eq!(
        record.topology.stereo_groups[2].kind(),
        StereoGroupKind::And
    );
    assert_eq!(record.topology.stereo_groups[2].id(), Some(7));
    assert_eq!(record.topology.stereo_groups[2].atoms(), &[AtomId::new(3)]);
}

#[test]
fn wedges_cover_all_directions_duplicate_rejection_and_cleanup() {
    for (record_text, direction, cfg) in [
        ("w:1.0", BondDirection::Unknown, "2"),
        ("wU:1.0", BondDirection::BeginWedge, "1"),
        ("wD:1.0", BondDirection::BeginDash, "3"),
    ] {
        let input = format!("CC |{record_text}|");
        let record = parse(&input);
        assert_eq!(record.topology.bonds[0].begin(), AtomId::new(1));
        assert_eq!(record.topology.bonds[0].direction(), direction);
        assert_eq!(
            record.topology.bonds[0].prop("_MolFileBondCfg"),
            Some(&PropertyValue::UInt(cfg.parse().unwrap()))
        );
        assert_eq!(record.properties.prop("_needsDetectAtomStereo"), None);
    }

    let error = parse_smiles("CC |wU:0.0,wD:0.0|", &Default::default()).unwrap_err();
    assert!(matches!(error, SmilesParseError::Cx(_)));

    let terminal = parse("C=C |wU:0.0|");
    assert_eq!(terminal.topology.bonds[0].order(), BondOrder::Double);
    assert_eq!(
        terminal.topology.bonds[0].prop("_MolFileBondCfg"),
        Some(&PropertyValue::UInt(1))
    );
    assert_eq!(terminal.properties.prop("_needsDetectAtomStereo"), None);
}

#[test]
fn double_bond_stereo_uses_source_control_order_and_terminal_noop() {
    for (marker, expected) in [
        ("ctu", BondStereo::Any),
        ("c", BondStereo::Cis),
        ("t", BondStereo::Trans),
    ] {
        let input = format!("CC=CC |{marker}:1|");
        let record = parse(&input);
        assert_eq!(record.topology.bonds[1].stereo(), expected);
        assert_eq!(
            record.topology.bonds[1].stereo_atoms(),
            Some([AtomId::new(0), AtomId::new(3)])
        );
    }

    let terminal = parse("C=C |c:0|");
    assert_eq!(terminal.topology.bonds[0].stereo(), BondStereo::None);
    assert_eq!(terminal.topology.bonds[0].stereo_atoms(), None);
    let ignored = parse("CC=CC |t:9|");
    assert_eq!(ignored.topology.bonds[1].stereo(), BondStereo::None);
}

#[test]
fn radicals_link_nodes_and_variable_attachments_preserve_order_and_errors() {
    let radicals = parse("CCCCCCC |^1:0,^2:1,^3:2,^4:3,^5:4,^6:5,^7:6,^7:9|");
    assert_eq!(
        radicals
            .topology
            .atoms
            .iter()
            .map(|atom| atom.radical_electrons())
            .collect::<Vec<_>>(),
        vec![1, 2, 2, 2, 3, 3, 3]
    );

    let link = parse("C1CC1.CCC |LN:1:1.3,4:2.5.3.5|");
    assert_eq!(
        string_property(link.properties.prop("_molLinkNodes")),
        Some("1 3 2 2 1 2 3|2 5 2 5 4 5 6")
    );
    assert!(matches!(
        parse_smiles("CC |LN:0:1.2|", &Default::default()),
        Err(SmilesParseError::Cx(_))
    ));

    let attachment = parse("CO*.C1=CC=NC=C1 |m:2:3.99.5.4,m:99:0|");
    assert_eq!(
        string_property(attachment.topology.bonds[1].prop("_MolFileBondEndPts")),
        Some("(3 4 6 5)")
    );
    assert_eq!(
        string_property(attachment.topology.bonds[1].prop("_MolFileBondAttach")),
        Some("ANY")
    );
    assert!(matches!(
        parse_smiles("CCC |m:1:0.2|", &Default::default()),
        Err(SmilesParseError::Cx(_))
    ));
}

#[test]
fn data_polymer_and_hierarchy_records_install_typed_sgroups() {
    let data = parse("CCC |SgD:2,9,1:FIELD:value:like:unit:tag:(1.,2.)|");
    let group = &data.topology.substance_groups[0];
    assert_eq!(group.kind(), &SubstanceGroupKind::Data);
    assert_eq!(group.atoms(), &[AtomId::new(2), AtomId::new(1)]);
    assert_eq!(
        group
            .data()
            .unwrap()
            .field_name
            .as_ref()
            .map(fixture_property_text),
        Some("FIELD")
    );
    assert_eq!(
        group
            .data()
            .unwrap()
            .field_info
            .as_ref()
            .map(fixture_property_text),
        Some("unit")
    );
    assert_eq!(
        group
            .data()
            .unwrap()
            .query_op
            .as_ref()
            .map(fixture_property_text),
        Some("like")
    );
    assert_eq!(
        group.data().unwrap().values,
        [cosmolkit_model::PropertyText::from("value")]
    );
    assert_eq!(
        group.data_fields(),
        &[cosmolkit_model::PropertyText::from("value")]
    );

    let expected_kinds = [
        ("n", SubstanceGroupKind::StructuralRepeatUnit),
        ("mon", SubstanceGroupKind::Monomer),
        ("mer", SubstanceGroupKind::Mer),
        ("co", SubstanceGroupKind::Copolymer),
        ("xl", SubstanceGroupKind::Crosslink),
        ("mod", SubstanceGroupKind::Modification),
        ("mix", SubstanceGroupKind::MixtureComponent),
        ("f", SubstanceGroupKind::Formulation),
        ("any", SubstanceGroupKind::AnyPolymer),
        ("gen", SubstanceGroupKind::Generic("GEN".into())),
        ("c", SubstanceGroupKind::Generic("COM".into())),
        ("grf", SubstanceGroupKind::Graft),
        ("alt", SubstanceGroupKind::Copolymer),
        ("ran", SubstanceGroupKind::Copolymer),
        ("blk", SubstanceGroupKind::Copolymer),
    ];
    for (code, expected) in expected_kinds {
        let input = format!("CC |Sg:{code}:0,1:label:ht|");
        let record = parse(&input);
        let group = &record.topology.substance_groups[0];
        assert_eq!(group.kind(), &expected, "{code}");
        assert_eq!(
            group.label().map(fixture_property_text),
            Some("label"),
            "{code}"
        );
        assert_eq!(
            group.connection(),
            Some(&SGroupConnection::HeadToTail),
            "{code}"
        );
        match code {
            "alt" => assert_eq!(group.subtype().map(fixture_property_text), Some("ALT")),
            "ran" => assert_eq!(group.subtype().map(fixture_property_text), Some("RAN")),
            "blk" => assert_eq!(group.subtype().map(fixture_property_text), Some("BLO")),
            _ => {}
        }
    }

    let hierarchy = parse(concat!(
        "CC |SgD:0:PARENT:p::::,SgD:1:CHILD:c::::,SgH:0:1,9:1|"
    ));
    assert_eq!(
        hierarchy.topology.substance_groups[1]
            .parent()
            .unwrap()
            .index(),
        0
    );
    assert_eq!(
        hierarchy.topology.substance_groups[1]
            .props()
            .get("PARENT".as_bytes()),
        Some(&PropertyValue::UInt(1))
    );
    assert!(
        hierarchy
            .topology
            .substance_groups
            .iter()
            .enumerate()
            .all(
                |(index, group)| group.props().get("_cxsmilesindex".as_bytes())
                    == Some(&PropertyValue::UInt(index as u32))
            )
    );

    let missing_child = parse("CC |SgD:9:SKIP:x::::,SgD:0:PARENT:p::::,SgH:1:0|");
    assert_eq!(missing_child.topology.substance_groups.len(), 1);
    assert_eq!(missing_child.topology.substance_groups[0].parent(), None);

    assert!(matches!(
        parse_smiles(
            "CC |SgD:0:PARENT:p::::,SgD:1:CHILD:c::::,SgH:0:9|",
            &Default::default()
        ),
        Err(SmilesParseError::Cx(message))
            if message == "child id references non-existent SGroup"
    ));
}

#[test]
fn polymer_crossings_are_typed_and_invalid_explicit_crossings_drop_the_group() {
    let inferred = parse("CCCC |Sg:n:1,2::ht|");
    let group = &inferred.topology.substance_groups[0];
    assert_eq!(group.bonds(), &[BondId::new(0), BondId::new(2)]);
    assert_eq!(group.bond_role(BondId::new(0)), SGroupBondRole::Crossing);
    assert_eq!(group.bond_role(BondId::new(2)), SGroupBondRole::Crossing);

    let single_atom = parse("CCC |Sg:n:1::eu|");
    assert_eq!(
        single_atom.topology.substance_groups[0].bonds(),
        &[BondId::new(0), BondId::new(1)]
    );
    assert_eq!(
        single_atom.topology.substance_groups[0].connection(),
        Some(&SGroupConnection::Either)
    );

    let dropped = parse("CCC |Sg:n:1::ht:9:|");
    assert!(dropped.topology.substance_groups.is_empty());
}

#[test]
fn cx_polymer_crossings_lower_and_write_as_ordered_typed_references() {
    let record = parse(concat!(
        "CCCCC |atomProp:4.keep.value,",
        "Sg:n:1,2,3:repeat:ht:0,0,3:3,3,0:|"
    ));
    let group = &record.topology.substance_groups[0];
    assert_eq!(
        group.head_crossing_bonds(),
        &[BondId::new(0), BondId::new(0), BondId::new(3)]
    );
    assert_eq!(
        group.crossing_bond_correspondence(),
        &[
            BondId::new(0),
            BondId::new(3),
            BondId::new(0),
            BondId::new(3),
            BondId::new(3),
            BondId::new(0),
        ]
    );
    assert_eq!(group.props().get("XBHEAD".as_bytes()), None);
    assert_eq!(group.props().get("XBCORR".as_bytes()), None);
    assert_eq!(group.props().get("_headCrossings".as_bytes()), None);
    assert_eq!(group.props().get("_tailCrossings".as_bytes()), None);
    assert_eq!(
        group
            .props()
            .get("LABEL".as_bytes())
            .map(|value| fixture_property_text(value.as_string().expect("source String metadata"))),
        Some("repeat")
    );
    assert_eq!(
        group
            .props()
            .get("CONNECT".as_bytes())
            .map(|value| fixture_property_text(value.as_string().expect("source String metadata"))),
        Some("HT")
    );
    assert_eq!(
        string_property(record.topology.atoms[4].prop("keep")),
        Some("value")
    );

    let output = write_cx_smiles(&record)
        .map(fixture_writer_text)
        .expect("typed crossings write through CXSMILES");
    assert!(
        output
            .as_bytes()
            .windows(b"Sg:n:1,2,3:repeat:ht:0,0,3:3,3,0:".len())
            .any(|bytes| bytes == b"Sg:n:1,2,3:repeat:ht:0,0,3:3,3,0:"),
        "{output:?}"
    );
    assert!(
        output
            .as_bytes()
            .windows(b"atomProp:4.keep.value".len())
            .any(|bytes| bytes == b"atomProp:4.keep.value"),
        "{output:?}"
    );
}

#[test]
fn cx_polymer_crossings_follow_batch_bond_remap_and_fail_structurally_if_stale() {
    let mut record = parse("CCCCCC |Sg:n:2,3::ht:1,4:4,1:|");
    let mut edit = record
        .topology
        .begin_batch_edit()
        .expect("parsed topology is valid");
    edit.remove_bond(BondId::new(0))
        .expect("unrelated bond removal is valid");
    let (remapped, _) = edit.finish().expect("typed crossings remap atomically");
    let group = &remapped.substance_groups[0];
    assert_eq!(
        group.head_crossing_bonds(),
        &[BondId::new(0), BondId::new(3)]
    );
    assert_eq!(
        group.crossing_bond_correspondence(),
        &[
            BondId::new(0),
            BondId::new(3),
            BondId::new(3),
            BondId::new(0),
        ]
    );
    record.topology = remapped;
    let output = write_cx_smiles(&record)
        .map(fixture_writer_text)
        .expect("remapped crossings remain writable");
    assert!(output.contains("Sg:n:"), "{output}");

    record.topology.substance_groups[0].push_head_crossing_bond(BondId::new(99));
    let error = record
        .topology
        .validate()
        .map_err(|error| SmilesParseError::Model(error.to_string()))
        .expect_err("explicit model audit rejects stale typed references");
    assert!(
        matches!(error, SmilesParseError::Model(ref message)
            if message == "substance group SubstanceGroupId(0) references bond 99, out of range for 4 bonds"),
        "{error:?}"
    );
}

#[test]
fn query_only_and_late_lowering_failures_are_atomic_in_both_parser_modes() {
    for query in ["u:0", "rb:0:0", "s:0:*"] {
        let input = format!("CC |$first;second$,{query}| named");
        assert!(matches!(
            parse_smiles(&input, &Default::default()),
            Err(SmilesParseError::UnsupportedCx(_))
        ));
        let recovered = parse_smiles(
            &input,
            &SmilesParseParams {
                strict_cxsmiles: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(recovered.topology.atoms[0].prop("atomLabel"), None);
        assert_eq!(recovered.topology.atoms[1].prop("atomLabel"), None);
        assert_eq!(
            recovered.properties.prop("_CXSMILES_Data"),
            Some(&PropertyValue::from(""))
        );
        assert_eq!(recovered.properties.name(), None);
    }

    let late = "CCC |$first;second;third$,C:2.0| named";
    assert!(matches!(
        parse_smiles(late, &Default::default()),
        Err(SmilesParseError::Cx(_))
    ));
    let recovered = parse_smiles(
        late,
        &SmilesParseParams {
            strict_cxsmiles: false,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(
        recovered
            .topology
            .atoms
            .iter()
            .all(|atom| atom.prop("atomLabel").is_none())
    );
    assert_eq!(recovered.topology.bonds[0].order(), BondOrder::Single);
    assert_eq!(
        recovered.properties.prop("_CXSMILES_Data"),
        Some(&PropertyValue::from(""))
    );
}

#[test]
fn unknown_records_are_ignored_and_parser_only_indices_are_removed() {
    // CXSmilesOps.cpp parser::parse_it skips unknown bytes individually,
    // not comma-delimited opaque records. The 'o' in "opaque" dispatches
    // parse_enhanced_stereo and must fail without its required colon.
    // Pinned RDKit 2026.03.1 rejects this former positive fixture.
    assert!(matches!(
        parse_smiles("CC |vendor:opaque,Sg:n:0::ht|", &Default::default()),
        Err(SmilesParseError::Cx(_))
    ));
    // None of these unknown bytes dispatches a recognized CX parser.
    let record = parse("CC |xyz:zzz,Sg:n:0::ht|");
    assert_eq!(record.topology.substance_groups.len(), 1);
    assert!(
        record
            .topology
            .bonds
            .iter()
            .all(|bond| bond.prop("_cxsmilesBondIdx").is_none())
    );
    assert!(
        record
            .topology
            .substance_groups
            .iter()
            .enumerate()
            .all(
                |(index, group)| group.props().get("_cxsmilesindex".as_bytes())
                    == Some(&PropertyValue::UInt(index as u32))
            )
    );
}
