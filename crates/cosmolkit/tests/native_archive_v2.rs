use cosmolkit::{
    Atom, AtomId, AtomSpec, Conformer3D, CoordinateBlock, Element, Molecule, MoleculeProperties,
    PropertyValue, TopologyBlock,
};

#[test]
fn wrong_kind_computed_list_is_rejected_like_rdkit_without_mutation() {
    // RDKit 2026.03.1: SetProp("__computedProps", "opaque") followed by
    // Mol.SetIntProp("rank", 12, true) throws bad_any_cast. A native archive
    // roundtrip fixture must not manufacture that invalid computed operation.
    let mut properties = MoleculeProperties::default()
        .with_prop("__computedProps", "opaque")
        .unwrap();
    let before = properties.clone();
    assert!(matches!(
        properties.set_computed_prop("rank", PropertyValue::Int(12)),
        Err(cosmolkit::MoleculePropertyError::ComputedListKind(_))
    ));
    assert_eq!(properties, before);
    let atom = AtomSpec::new(Element::C)
        .with_prop("__computedProps", "opaque")
        .unwrap();
    assert!(matches!(
        atom.with_computed_prop("rank", PropertyValue::Int(12)),
        Err(cosmolkit::AtomPropertyError::ComputedListKind(_))
    ));
}

#[test]
fn public_archive20_roundtrip_preserves_state_and_does_not_detach_input() {
    let topology = TopologyBlock::try_from_parts(
        vec![Atom::from_spec(
            AtomId::new(0),
            AtomSpec::new(Element::C)
                .with_prop("opaque", "kept\0exact")
                .unwrap()
                .with_computed_prop("rank", PropertyValue::Int(12))
                .unwrap(),
        )],
        vec![],
        vec![],
        vec![],
    )
    .unwrap();
    let coordinates = CoordinateBlock {
        conformers_3d: vec![
            Conformer3D::new(17, vec![[-0.0, 1.25, -2.5]], false).with_prop("note", "kept\0exact"),
        ],
        ..Default::default()
    };
    let properties = MoleculeProperties::default()
        .with_prop("opaque", "opaque\0value")
        .unwrap()
        .with_computed_prop("mass", "12")
        .unwrap()
        .with_sdf_data_field("repeat", "first")
        .with_sdf_data_field("repeat", "second");
    let molecule = Molecule::from_parts(topology, coordinates, properties).unwrap();
    let peer = molecule.clone();
    let topology_before = molecule.topology() as *const _;
    let properties_before = molecule.properties() as *const _;
    let bytes = molecule.to_binary().unwrap();
    assert_eq!(&bytes[..12], b"COSMOL\0\0\x02\0\0\0");
    // The first block's codec byte: new writes use ck-wire-v1, not storage.
    assert_eq!(bytes[19], 3);
    let restored = Molecule::from_binary(&bytes).unwrap();
    assert_eq!(restored.topology(), molecule.topology());
    assert_eq!(restored.properties(), molecule.properties());
    assert_eq!(restored.conformers_3d(), molecule.conformers_3d());
    assert_eq!(
        restored.conformers_3d()[0].coordinates()[0][0].to_bits(),
        (-0.0_f64).to_bits()
    );
    assert_eq!(restored.to_binary().unwrap(), bytes);
    assert_eq!(peer.to_binary().unwrap(), bytes);
    assert_eq!(topology_before, molecule.topology() as *const _);
    assert_eq!(properties_before, molecule.properties() as *const _);
    assert!(std::ptr::eq(molecule.topology(), peer.topology()));
    assert!(std::ptr::eq(molecule.properties(), peer.properties()));
}

#[test]
fn public_archive20_reads_storage_from_050_and_writes_wire() {
    // Fixed codec-2/schema-1 empty molecule, producer 0.5.0. The public reader
    // must dispatch from the file, without a caller-supplied format option.
    let bytes = [
        b"COSMOL\0\0\x02\0\0\0\x03\0".as_slice(),
        b"\x01\0\x01\0\x01\x02\x1b\0\0\0",
        b"\x04\0\x050.5.0\x01\x0dck-storage-v1\x02\x01\x03\x01",
        b"\x02\0\x01\0\x01\x02\x19\0\0\0",
        &[
            12, 0, 0, 1, 0, 2, 0, 3, 0, 4, 0, 5, 0, 6, 0, 7, 0, 8, 0, 9, 0, 10, 0, 11, 0,
        ],
        b"\x03\0\x01\0\x01\x02\x09\0\0\0",
        &[4, 0, 0, 1, 0, 2, 0, 3, 0],
    ]
    .concat();
    let molecule = Molecule::from_binary(&bytes).unwrap();
    assert_eq!(molecule, Molecule::new());
    let rewritten = molecule.to_binary().unwrap();
    assert_eq!(rewritten[19], 3);
    assert_eq!(Molecule::from_binary(&rewritten).unwrap(), molecule);
}

#[test]
fn public_archive20_rejects_corruption_without_changing_an_existing_molecule() {
    let molecule = Molecule::new();
    let baseline = molecule.to_binary().unwrap();
    for end in 0..baseline.len() {
        assert!(
            Molecule::from_binary(&baseline[..end]).is_err(),
            "cut {end}"
        );
    }
    let mut future = baseline.clone();
    future[8] = 99;
    assert!(Molecule::from_binary(&future).is_err());
    // Structurally valid archive payload, but claims a valid ring cache without
    // its payload. IO decoding is not a substitute for runtime cache validation.
    let mut inconsistent_cache = baseline.clone();
    let mut offset = 14;
    let mut checked = false;
    for _ in 0..u16::from_le_bytes([baseline[12], baseline[13]]) {
        let id = u16::from_le_bytes([baseline[offset], baseline[offset + 1]]);
        let length =
            u32::from_le_bytes(baseline[offset + 6..offset + 10].try_into().unwrap()) as usize;
        let payload = offset + 10;
        if id == 3 {
            // Wire derived schema 1: eight map items, field 0, validity bits 0.
            assert_eq!(&baseline[payload..payload + 3], &[0x88, 0xc0, 0xc0]);
            inconsistent_cache[payload + 2] = 0xc1;
            checked = true;
            break;
        }
        offset = payload + length;
    }
    assert!(checked);
    assert!(Molecule::from_binary(&inconsistent_cache).is_err());
    assert_eq!(molecule.to_binary().unwrap(), baseline);
}

#[cfg(all(feature = "cap-standardization", feature = "cap-valence"))]
#[test]
fn schema1_no_implicit_zero_does_not_initialize_raw_valence_after_import() {
    // 0.6.5 writer: one builder carbon with noImplicit, then assign_valence_.
    // Schema 1 stores the valid getter row (0, 0), but no independent atom pair.
    let bytes = [
        0x43, 0x4f, 0x53, 0x4d, 0x4f, 0x4c, 0x00, 0x00, 0x02, 0x00, 0x00, 0x00, 0x03, 0x00, 0x01,
        0x00, 0x01, 0x00, 0x01, 0x03, 0x18, 0x00, 0x00, 0x00, 0x88, 0xc0, 0x45, 0x30, 0x2e, 0x36,
        0x2e, 0x35, 0xc1, 0x4a, 0x63, 0x6b, 0x2d, 0x77, 0x69, 0x72, 0x65, 0x2d, 0x76, 0x31, 0xc2,
        0xc1, 0xc3, 0xc1, 0x02, 0x00, 0x01, 0x00, 0x01, 0x03, 0x42, 0x00, 0x00, 0x00, 0x98, 0xc0,
        0x81, 0xa8, 0xc0, 0xc6, 0xc1, 0xc0, 0xc2, 0x80, 0xc3, 0xc0, 0xc4, 0x80, 0xc5, 0xc0, 0xc6,
        0x80, 0xc7, 0x80, 0xc8, 0xc0, 0xc9, 0xc0, 0xca, 0xc0, 0xcb, 0x80, 0xcc, 0xc1, 0xcd, 0xc0,
        0xce, 0xc0, 0xcf, 0x80, 0xd0, 0x80, 0xd1, 0xc0, 0xd2, 0x80, 0xd3, 0x80, 0xc1, 0x80, 0xc2,
        0x80, 0xc3, 0x80, 0xc4, 0x80, 0xc5, 0x80, 0xc6, 0x80, 0xc7, 0x80, 0xc8, 0x80, 0xc9, 0x80,
        0xca, 0x80, 0xcb, 0x80, 0x03, 0x00, 0x01, 0x00, 0x01, 0x03, 0x10, 0x00, 0x00, 0x00, 0x88,
        0xc0, 0xc4, 0xc1, 0x80, 0xc2, 0x80, 0xc3, 0x81, 0x84, 0xc0, 0x81, 0xc0, 0xc1, 0x81, 0xc0,
    ];
    let imported = Molecule::from_binary(&bytes).unwrap();
    let id = AtomId::new(0);
    assert_eq!(imported.atom(id).unwrap().implicit_hydrogens().unwrap(), 0);
    let prepared = imported.with_uncharged_sites().unwrap();
    let mut topology = prepared.topology().clone();
    topology.atoms[0].set_no_implicit(false);
    let allowed = Molecule::from_parts(topology, Default::default(), Default::default()).unwrap();
    let result = allowed.with_uncharged_sites().unwrap();
    assert_eq!(result.atom(id).unwrap().implicit_hydrogens().unwrap(), 4);
}
