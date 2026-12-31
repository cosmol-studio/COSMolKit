#![cfg(all(feature = "cap-layout", feature = "cap-smiles"))]

use cosmolkit::{Conformer2D, Conformer3D, Coordinate2DParams, CoordinateBlock, Molecule};

#[cfg(all(feature = "cap-search", feature = "cap-stereo"))]
#[test]
fn query_layout_and_wedging_preserve_query_data_and_select_existing_2d_ids() {
    use cosmolkit::{QueryGraphDepiction, WedgeError};
    let mut query = cosmolkit::parse_smarts("C[C@H](O)F")
        .unwrap()
        .with_name("query layout");
    query
        .add_conformer_3d(Conformer3D::new(19, vec![[1.0, -0.0, 3.0]; 4], true))
        .unwrap();
    let before = query.clone();
    assert!(matches!(
        query.with_wedged_bonds(Some(19)),
        Err(WedgeError::Missing2DConformer {
            conformer_id: Some(19)
        })
    ));
    let laid_out = query.with_2d_coordinates(&Default::default()).unwrap();
    assert_eq!(query, before);
    assert_eq!(laid_out.atoms(), query.atoms());
    assert_eq!(laid_out.bonds(), query.bonds());
    assert_eq!(laid_out.conformers_3d(), query.conformers_3d());
    assert_eq!(laid_out.name().unwrap(), query.name().unwrap());
    assert!(laid_out.conformer_2d(0).is_some());
    assert!(laid_out.conformer_2d(19).is_none());
    let multiple = laid_out
        .with_2d_coordinates(&Coordinate2DParams {
            clear_existing_2d: false,
            ..Default::default()
        })
        .unwrap();
    assert!(matches!(
        multiple.with_wedged_bonds(None),
        Err(WedgeError::Ambiguous2DConformers { count: 2 })
    ));
    let wedged = multiple.with_wedged_bonds(Some(1)).unwrap();
    assert_eq!(wedged.conformers_2d(), multiple.conformers_2d());
    assert_eq!(wedged.conformers_3d(), multiple.conformers_3d());
    assert!(wedged.bonds().iter().any(|b| matches!(
        b.direction(),
        cosmolkit::BondDirection::BeginWedge | cosmolkit::BondDirection::BeginDash
    )));
    for (after, before) in wedged.bonds().iter().zip(multiple.bonds()) {
        assert_eq!(after.predicate(), before.predicate());
    }
    let query = cosmolkit::parse_smarts("C1-,=;@CC1").unwrap();
    let laid_out = query.with_2d_coordinates(&Default::default()).unwrap();
    let wedged = laid_out.with_wedged_bonds(None).unwrap();
    assert_eq!(wedged.bonds()[0].predicate(), query.bonds()[0].predicate());
    assert_eq!(
        wedged.bond_to_smarts(cosmolkit::BondId::new(0)).unwrap(),
        query.bond_to_smarts(cosmolkit::BondId::new(0)).unwrap()
    );
}

#[test]
fn draw_complete_value_inplace_and_presence_preserve_peer_and_3d() {
    let parsed = Molecule::from_smiles("CCO").unwrap();
    let coordinates = CoordinateBlock {
        conformers_3d: vec![Conformer3D::new(
            29,
            vec![[0.0, -0.0, 0.0], [1.0, 0.5, 0.25], [2.0, 1.0, 1.25]],
            true,
        )],
        ..CoordinateBlock::default()
    };
    let mut source = Molecule::from_parts(
        parsed.topology().clone(),
        coordinates,
        parsed.properties().clone(),
    )
    .unwrap();
    let peer = source.clone();
    let three_d = source.conformers_3d().to_vec();
    let peer_before = peer.to_builder().coordinates().clone();
    assert!(!source.has_2d_coordinates());
    let value = source.with_2d_coordinates().unwrap();
    assert!(value.has_2d_coordinates());
    assert!(!source.has_2d_coordinates());
    source = source.add_2d_coordinates_().unwrap();
    assert_eq!(source.coordinates_2d(), value.coordinates_2d());
    assert_eq!(source.conformers_3d(), three_d);
    assert_eq!(peer.to_builder().coordinates(), &peer_before);
    let topology = source.topology().clone();
    let params = Coordinate2DParams {
        clear_existing_2d: false,
        ..Coordinate2DParams::default()
    };
    source = source.add_2d_coordinates_with_params_(&params).unwrap();
    assert_eq!(source.to_builder().coordinates().conformers_2d.len(), 2);
    assert_eq!(source.topology(), &topology);
    assert_eq!(source.conformers_3d(), three_d);
    let absent = Molecule::new();
    assert!(!absent.has_2d_coordinates());
    let stored_empty = Molecule::from_parts(
        absent.topology().clone(),
        CoordinateBlock {
            conformers_2d: vec![Conformer2D::new(17, vec![])],
            ..CoordinateBlock::default()
        },
        absent.properties().clone(),
    )
    .unwrap();
    assert!(stored_empty.has_2d_coordinates());
    assert_eq!(stored_empty.coordinates_2d(), Some([].as_slice()));
}

#[cfg(feature = "cap-depict")]
#[test]
fn draw_complete_files_equal_serialization_and_render_error_preserves_destination() {
    use cosmolkit::DrawingWriteError;
    let mol = Molecule::from_smiles("CCO").unwrap();
    let dir = std::env::temp_dir().join(format!(
        "cosmolkit-p5-drawing-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    std::fs::create_dir(&dir).unwrap();
    let svg = dir.join("drawing.svg");
    let png = dir.join("drawing.png");
    mol.write_svg(&svg, 120, 80).unwrap();
    mol.write_png(&png, 120, 80).unwrap();
    assert_eq!(
        std::fs::read(&svg).unwrap(),
        mol.to_svg(120, 80).unwrap().as_bytes()
    );
    assert_eq!(std::fs::read(&png).unwrap(), mol.to_png(120, 80).unwrap());
    for (path, png_output) in [(&svg, false), (&png, true)] {
        let before = std::fs::read(path).unwrap();
        let error = if png_output {
            mol.write_png(path, 0, 80)
        } else {
            mol.write_svg(path, 0, 80)
        }
        .unwrap_err();
        assert!(matches!(
            error,
            DrawingWriteError::Drawing(cosmolkit::DrawingError::InvalidDimensions {
                width: 0,
                height: 80
            })
        ));
        assert_eq!(std::fs::read(path).unwrap(), before);
    }
    let missing = dir.join("absent/drawing.svg");
    let error = mol.write_svg(&missing, 120, 80).unwrap_err();
    match error {
        DrawingWriteError::Io { path, source } => {
            assert_eq!(path, missing);
            assert_eq!(source.kind(), std::io::ErrorKind::NotFound);
        }
        other => panic!("expected filesystem failure, got {other}"),
    }
    assert!(!mol.has_2d_coordinates());
    std::fs::remove_file(svg).unwrap();
    std::fs::remove_file(png).unwrap();
    std::fs::remove_dir(dir).unwrap();
}
