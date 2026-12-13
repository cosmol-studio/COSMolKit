//! P5 public conversion proposals; independent p1 review/ROOT ruling pending.
#![cfg(all(feature = "cap-bio", feature = "cap-io"))]
use cosmolkit::{AtomId, BioMoleculeError, BioMoleculeParams, BioStructure, Protein};

const PDB: &str = "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00 20.00           C  \nHETATM    2  C2  LIG A   1       1.400   0.000   0.000  1.00 20.00           C  \nHETATM    3  H1  LIG A   1      -1.000   0.000   0.000  1.00 20.00           H  \nCONECT    1    2    3\nEND\n";

fn conect_dimer_text() -> &'static str {
    "REMARK 350 BIOMOLECULE: 1
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
REMARK 350   BIOMT1   2  1.000000  0.000000  0.000000       20.00000
REMARK 350   BIOMT2   2  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   2  0.000000  0.000000  1.000000        0.00000
ATOM      2  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C
ATOM      3  CB  ALA A   1       2.500   2.000   3.000  1.00 20.00           C
CONECT    2    3
END"
}

fn from_records(pdb: &str) -> BioStructure {
    let padded: String = pdb.lines().map(|line| format!("{line:<80}\n")).collect();
    BioStructure::from_pdb(&padded).unwrap()
}

fn explicit_links(s: &BioStructure) -> Vec<(usize, usize)> {
    let mol = s
        .to_molecule_with_params(&BioMoleculeParams {
            sanitize: false,
            remove_hs: false,
            proximity_bonding: false,
            ..Default::default()
        })
        .unwrap();
    mol.bonds()
        .iter()
        .map(|b| (b.begin().index(), b.end().index()))
        .collect()
}

#[test]
fn assembly_rebases_conect_per_copy_before_structure_and_protein_conversion() {
    let s = from_records(conect_dimer_text());
    let a = s.with_assembly("1").unwrap();
    assert_eq!(s.source_state().conect_map[&2], [3]);
    assert_eq!(a.source_state().conect_map[&1], [2]);
    assert_eq!(a.source_state().conect_map[&3], [4]);
    let expected = [(0, 1), (2, 3)];
    assert_eq!(explicit_links(&a), expected);
    assert_eq!(
        explicit_links(a.protein().unwrap().as_bio_structure()),
        expected
    );
    assert_eq!(a.to_molecule().unwrap().num_bonds(), 2);
}

#[test]
fn assembly_redirects_merged_endpoints_without_multiplying_bond_order() {
    let mut parts = from_records(conect_dimer_text()).into_parts();
    parts.source_state.conect_map.insert(2, vec![3, 3]);
    parts.assemblies[0].generators[0].operators[1].transform = cosmolkit::BioTransform::identity();
    let merged = BioStructure::from_parts(parts.clone())
        .unwrap()
        .with_assembly("1")
        .unwrap();
    assert_eq!(merged.num_atoms(), 2);
    assert_eq!(merged.source_state().conect_map[&1], [2, 2]);
    assert_eq!(explicit_links(&merged), [(0, 1)]);
    assert_eq!(
        merged.to_molecule().unwrap().bonds()[0].order(),
        cosmolkit::BondOrder::Double
    );
    // Reflect across x=1. Only the CA lies on the symmetry plane.
    parts.assemblies[0].generators[0].operators[1].transform =
        cosmolkit::BioTransform::new([[-1., 0., 0.], [0., 1., 0.], [0., 0., 1.]], [2., 0., 0.]);
    let shared = BioStructure::from_parts(parts)
        .unwrap()
        .with_assembly("1")
        .unwrap();
    assert_eq!(shared.num_atoms(), 3);
    assert_eq!(shared.source_state().conect_map[&1], [2, 2, 3, 3]);
    assert_eq!(explicit_links(&shared), [(0, 1), (0, 2)]);
}

#[test]
fn assembly_never_guesses_between_repeated_source_serials() {
    let text = conect_dimer_text().replace(
        "CONECT",
        "ATOM      2  N   ALA A   1       0.000   1.000   3.000  1.00 20.00           N\nCONECT",
    );
    let ambiguous = from_records(&text);
    assert!(matches!(
        ambiguous.with_assembly("1"),
        Err(cosmolkit::BioOperationError::Assembly(
            cosmolkit::BioAssemblyError::AmbiguousConect
        ))
    ));
}

#[test]
fn assembly_resolves_serials_within_models_and_refuses_conflicting_tables() {
    let (header, rest) = conect_dimer_text().split_once("ATOM").unwrap();
    let (atoms, connect) = rest.split_once("CONECT").unwrap();
    let pdb = format!(
        "{header}MODEL        1\nATOM{atoms}ENDMDL\nMODEL        2\nATOM{atoms}ENDMDL\nCONECT{connect}"
    );
    let s = from_records(&pdb);
    let expanded = s.with_assembly("1").unwrap();
    assert_eq!(expanded.num_models(), 2);
    assert_eq!(explicit_links(&expanded), [(0, 1), (2, 3), (4, 5), (6, 7)]);

    let mut parts = s.into_parts();
    // The second model now merges both copies into one. The shared PDB
    // table cannot describe both that model and the first two-copy model.
    parts.assemblies[0].generators[0].operators[1].transform =
        cosmolkit::BioTransform::new([[-1., 0., 0.], [0., 1., 0.], [0., 0., 1.]], [0., 0., 0.]);
    for pos in &mut parts.coordinates.positions_mut()[2..] {
        pos[0] = 0.;
    }
    let inconsistent = BioStructure::from_parts(parts).unwrap();
    assert!(matches!(
        inconsistent.with_assembly("1"),
        Err(cosmolkit::BioOperationError::Assembly(
            cosmolkit::BioAssemblyError::InconsistentModelConect
        ))
    ));
}

#[test]
fn pipeline_parameter_product_uses_one_checked_molecule_boundary() {
    let source = BioStructure::from_pdb(PDB).unwrap();
    let before = source.clone();
    for sanitize in [false, true] {
        for remove_hs in [false, true] {
            for proximity_bonding in [false, true] {
                let molecule = source
                    .to_molecule_with_params(&BioMoleculeParams {
                        sanitize,
                        remove_hs,
                        proximity_bonding,
                        flavor: cosmolkit::PdbReadFlags::NONE,
                    })
                    .unwrap();
                assert_eq!(
                    molecule.num_atoms(),
                    if sanitize && remove_hs { 2 } else { 3 }
                );
                assert_eq!(
                    molecule.num_bonds(),
                    if sanitize && remove_hs { 1 } else { 2 }
                );
                let first = molecule.atom(AtomId::new(0)).unwrap();
                assert_eq!(first.pdb_residue_info().unwrap().serial_number(), 1);
                assert_eq!(source, before);
            }
        }
    }
    assert_eq!(source.to_molecule().unwrap().num_atoms(), 2);
}

#[test]
fn empty_hierarchy_and_protein_projection_convert_without_mutating_sources() {
    let empty = BioStructure::from_pdb("END\n").unwrap();
    assert_eq!(empty.to_molecule().unwrap().num_atoms(), 0);
    let protein = Protein::from_pdb(
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C  \nEND\n",
    )
    .unwrap();
    assert_eq!(protein.to_molecule().unwrap().num_atoms(), 1);
    assert_eq!(protein.num_atoms(), 1);
}

#[test]
fn all_bio_models_and_typed_failure_stay_at_the_value_boundary() {
    let source=BioStructure::from_pdb("MODEL        1\nHETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00 20.00           C  \nENDMDL\nMODEL        2\nHETATM    2  C2  LIG A   1      10.000   0.000   0.000  1.00 20.00           C  \nENDMDL\nEND\n").unwrap();
    let params = BioMoleculeParams {
        sanitize: false,
        remove_hs: false,
        proximity_bonding: false,
        flavor: cosmolkit::PdbReadFlags::NONE,
    };
    assert_eq!(source.num_models(), 2);
    assert_eq!(
        source.to_molecule_with_params(&params).unwrap().num_atoms(),
        2
    );
    let _: fn(&BioStructure, &BioMoleculeParams) -> Result<cosmolkit::Molecule, BioMoleculeError> =
        BioStructure::to_molecule_with_params;
}
