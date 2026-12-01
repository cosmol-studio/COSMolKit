use std::fs;
use std::path::PathBuf;

use cosmolkit::{Coordinate2DBackend, Coordinate2DParams, Molecule};

// Usage:
//   cargo run -p cosmolkit --example draw_coordgen
//   cargo run -p cosmolkit --example draw_coordgen -- "C1CCCCCCCCCCC1" tmp/coordgen
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let smiles = args.next().unwrap_or_else(|| "C1CCCCCCCCCCC1".to_string());
    let output = args
        .next()
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("tmp/coordgen"));
    fs::create_dir_all(&output)?;

    let molecule = Molecule::from_smiles(&smiles)?;
    for (backend, name) in [
        (Coordinate2DBackend::Rdkit, "rdkit"),
        (Coordinate2DBackend::CoordGen, "coordgen"),
    ] {
        let params = Coordinate2DParams {
            backend,
            ..Default::default()
        };
        let positioned = molecule.with_2d_coordinates_with_params(&params)?;
        let png = output.join(format!("{name}.png"));
        let svg = output.join(format!("{name}.svg"));
        fs::write(&png, positioned.to_png(800, 600)?)?;
        fs::write(&svg, positioned.to_svg(800, 600)?)?;
        println!("wrote {} and {}", png.display(), svg.display());
    }
    Ok(())
}
