//! cargo run -p cosmolkit --example ccd_stereo
//! cargo run -p cosmolkit --example ccd_stereo -- ATP.cif ATP
use cosmolkit::{CcdDictionary, CcdMoleculeParams, CcdStereoSource};
use std::{env, fs};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1);
    match (args.next(), args.next(), args.next()) {
        (None, None, None) => {
            show(CCD, "FX")?;
            show(ALANINE, "ALA")
        }
        (Some(path), Some(code), None) => show(
            &fs::read_to_string(path)?,
            code.to_str().ok_or("invalid component ID")?,
        ),
        _ => Err("usage: ccd_stereo [FILE.cif COMPONENT_ID]".into()),
    }
}

fn show(text: &str, code: &str) -> Result<(), Box<dyn std::error::Error>> {
    let dictionary = CcdDictionary::from_cif(text)?;
    let entry = dictionary
        .get(code)
        .ok_or_else(|| format!("missing component {code}"))?;
    println!("Component {code}");

    // The default reader needs coordinates. The built-in FX entry declares R
    // but its Ideal coordinates describe S. Alanine has no coordinates at all.
    let mut coordinates = None;
    if entry
        .raw_column("_chem_comp_atom.pdbx_model_Cartn_x_ideal")
        .is_some()
    {
        // Same molecule as entry.to_molecule(), with R/S conflicts in warnings.
        match entry.to_molecule_with_params(&CcdMoleculeParams {
            stereo_source: CcdStereoSource::CoordinatesChecked,
            ..Default::default()
        }) {
            Ok(result) => {
                println!(
                    "CoordinatesChecked: {} ({} conformers), warnings={:?}, errors={:?}",
                    result.molecule().to_smiles()?.as_str()?,
                    result.molecule().conformers_3d().len(),
                    result.warnings(),
                    result.errors()
                );
                coordinates = Some(result.into_molecule());
            }
            Err(error) => println!("Coordinates unavailable: {error}"),
        }
    }

    let result = entry.to_molecule_with_params(&CcdMoleculeParams {
        stereo_source: CcdStereoSource::Declared,
        ..Default::default()
    })?;
    // Sanitization can succeed even if a declaration could not be recovered.
    if !result.errors().is_empty() || !result.sanitized() {
        return Err(format!("conversion failed: {:?}", result.errors()).into());
    }
    let mol = result.into_molecule();
    println!(
        "Declared: {} ({} conformers)",
        mol.to_smiles()?.as_str()?,
        mol.conformers_3d().len()
    );
    let names = entry
        .column("_chem_comp_atom.atom_id")
        .ok_or("missing atom names")?;
    let labels = entry
        .column("_chem_comp_atom.pdbx_stereo_config")
        .ok_or("missing declarations")?;
    for ((name, label), atom) in names.iter().zip(&labels).zip(mol.atoms()) {
        if let Some(cip) = atom.cip_descriptor()? {
            let from_geometry = coordinates
                .as_ref()
                .and_then(|m| m.atom(atom.id()))
                .map(|a| a.cip_descriptor())
                .transpose()?
                .flatten();
            println!(
                "{}: CCD={}, Coordinates={}, Declared={}",
                name.as_deref().unwrap_or("?"),
                label.as_deref().unwrap_or("?"),
                from_geometry.map_or("-", |c| c.as_str()),
                cip.as_str()
            );
        }
    }
    Ok(())
}

// Model and Ideal are mirror images. The default reader prefers Ideal.
const CCD: &str = "data_FX
_chem_comp.id FX
_chem_comp.name 'Bromochlorofluoromethane'
_chem_comp.type NON-POLYMER
_chem_comp.formula 'C H Br Cl F'
_chem_comp.mon_nstd_parent_comp_id ?
_chem_comp.pdbx_modified_date ?
_chem_comp.pdbx_release_status REL
_chem_comp.formula_weight .
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.alt_atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_leaving_atom_flag
_chem_comp_atom.pdbx_stereo_config
_chem_comp_atom.model_Cartn_x
_chem_comp_atom.model_Cartn_y
_chem_comp_atom.model_Cartn_z
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
FX C  C  C  0 N R   0  0  0    0  0  0
FX F  F  F  0 N N        -1  1  1    1 1 1
FX Cl Cl CL 0 N N         1 -1  1   -1 -1  1
FX Br Br BR 0 N N         1  1 -1   -1  1 -1
FX H  H  H  0 N N        -1 -1 -1    1 -1 -1
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
FX C F  SING N
FX C Cl SING N
FX C Br SING N
FX C H  SING N
#
";

// Simplified alanine with explicit hydrogens and no coordinate columns.
const ALANINE: &str = "data_ALA
_chem_comp.id ALA
_chem_comp.name 'L-alanine'
_chem_comp.type NON-POLYMER
_chem_comp.formula 'C3 H7 N O2'
_chem_comp.mon_nstd_parent_comp_id ?
_chem_comp.pdbx_modified_date ?
_chem_comp.pdbx_release_status REL
_chem_comp.formula_weight .
loop_
_chem_comp_atom.atom_id
_chem_comp_atom.alt_atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_leaving_atom_flag
_chem_comp_atom.pdbx_stereo_config
N   N   N 0 N N
CA  CA  C 0 N S
CB  CB  C 0 N N
C   C   C 0 N N
O   O   O 0 N N
OXT OXT O 0 N N
H1  H1  H 0 N N
H2  H2  H 0 N N
HA  HA  H 0 N N
HB1 HB1 H 0 N N
HB2 HB2 H 0 N N
HB3 HB3 H 0 N N
HXT HXT H 0 N N
loop_
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
N CA SING
CA CB SING
CA C SING
C O DOUB
C OXT SING
N H1 SING
N H2 SING
CA HA SING
CB HB1 SING
CB HB2 SING
CB HB3 SING
OXT HXT SING
";
