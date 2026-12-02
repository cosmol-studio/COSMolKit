#![cfg(feature = "descriptors")]

use std::error::Error;

use cosmolkit::{
    DescriptorError, DescriptorReadError, Molecule, MorganDensityReadError, SaScoreError,
    SaScoreReadError, SpacialScoreError,
};

#[test]
fn score_queries_expose_the_missing_valence_cause() {
    let molecule = Molecule::from_smiles("CN")
        .unwrap()
        .to_builder()
        .build()
        .unwrap();
    let density = molecule.fp_density_morgan_2().unwrap_err();
    let legacy = molecule.sa_score_legacy().unwrap_err();
    let core = molecule.sa_score_core().unwrap_err();

    assert!(matches!(density, MorganDensityReadError::Preparation(_)));
    assert!(matches!(legacy, SaScoreReadError::Preparation(_)));
    assert!(matches!(core, SaScoreReadError::Preparation(_)));
    for error in [&density as &dyn Error, &legacy, &core] {
        let cause = error.source().unwrap();
        assert!(matches!(
            cause.downcast_ref::<DescriptorReadError>(),
            Some(DescriptorReadError::MissingPreparedValence)
        ));
        assert!(error.to_string().contains(&cause.to_string()));
    }
}

#[test]
fn morgan_density_counts_distinct_sparse_ids() {
    let benzene = Molecule::from_smiles("c1ccccc1").unwrap();
    assert_eq!(benzene.fp_density_morgan_1().unwrap(), 2.0 / 6.0);
    assert_eq!(benzene.fp_density_morgan_2().unwrap(), 3.0 / 6.0);
    assert_eq!(benzene.fp_density_morgan_3().unwrap(), 4.0 / 6.0);

    for smiles in ["", "[H][H]"] {
        let molecule = Molecule::from_smiles(smiles).unwrap();
        assert_eq!(molecule.fp_density_morgan_1().unwrap(), 0.0);
        assert_eq!(molecule.fp_density_morgan_2().unwrap(), 0.0);
        assert_eq!(molecule.fp_density_morgan_3().unwrap(), 0.0);
    }
}

#[test]
fn count_valence_and_radical_electrons() {
    for (smiles, valence, radical) in [
        ("", 0, 0),
        ("[H][H]", 2, 0),
        ("CC(=O)[O-]", 24, 0),
        ("[CH3]", 7, 1),
    ] {
        let molecule = Molecule::from_smiles(smiles).unwrap();
        assert_eq!(molecule.num_valence_electrons().unwrap(), valence);
        assert_eq!(molecule.num_radical_electrons().unwrap(), radical);
    }
    let methane = Molecule::from_smiles("C").unwrap();
    assert_eq!(methane.num_valence_electrons().unwrap(), 8);
    assert_eq!(
        methane
            .with_hydrogens()
            .unwrap()
            .num_valence_electrons()
            .unwrap(),
        8
    );
}

#[test]
fn spacial_score_uses_the_supplied_graph_and_source_stereo_steps() {
    let ethane = Molecule::from_smiles("CC").unwrap();
    let explicit = ethane.with_hydrogens().unwrap();
    assert_eq!(ethane.absolute_spacial_score().unwrap(), 6);
    assert_eq!(explicit.absolute_spacial_score().unwrap(), 120);
    assert_eq!(explicit.spacial_score().unwrap(), 60.0);

    // The potential-stereo list alone would promote the two alkene atoms in
    // the large ring. SPS marks unspecified acyclic double bonds instead.
    for (smiles, expected) in [
        ("CC=CC", 38),
        ("CC1=CCCCCCC1", 199),
        ("C1CC(C)C(C)C(C)C1", 405),
        ("OP(=O)(ON=[N+]=[N-])ON=[N+]=[N-]", 145),
    ] {
        assert_eq!(
            Molecule::from_smiles(smiles)
                .unwrap()
                .absolute_spacial_score()
                .unwrap(),
            expected
        );
    }
    for (smiles, expected) in [("", 0), ("[H][H]", 8)] {
        let molecule = Molecule::from_smiles(smiles).unwrap();
        assert_eq!(molecule.absolute_spacial_score().unwrap(), expected);
        assert!(matches!(
            molecule.spacial_score(),
            Err(DescriptorReadError::Algorithm {
                source: DescriptorError::SpacialScore {
                    source: SpacialScoreError::NoHeavyAtoms
                }
            })
        ));
    }
}

#[test]
fn sa_variants_preserve_stereo_table_precision_tail_and_empty_distinctions() {
    // Legacy: RDKit 2026.09.2 CPython 3.13.12 with legacy stereo explicitly
    // enabled. Core: GCC-built RDKit 9fe653b8 on the same Linux x86-64 host.
    for (smiles, legacy, core) in [
        (
            "C1CC(C)C(C)C(C)C1",
            0x4006_de2a_05fa_6a8c,
            0x4008_4073_b8d0_c36a,
        ),
        ("C", 0x401d_504c_1f61_b492, 0x401d_504c_1d89_d89e),
        ("[He]", 0x4020_f58a_9a4f_8898, 0x4021_ec3e_15a1_e069),
        ("[H][H]", 0x401c_1c54_0f09_a2a7, 0x4020_a43c_efed_0ccf),
        (
            "C1C2CC3CC1CC(C2)C3",
            0x4008_77f0_5f15_1aa0,
            0x4010_1b00_5d17_4bdf,
        ),
        (
            "OP(=O)(ON=[N+]=[N-])ON=[N+]=[N-]",
            0x4014_aed9_e801_2706,
            0x4016_59aa_5920_f735,
        ),
    ] {
        let molecule = Molecule::from_smiles(smiles).unwrap();
        assert_eq!(
            molecule.sa_score_legacy().unwrap().unwrap().to_bits(),
            legacy,
            "{smiles}: legacy"
        );
        assert_eq!(
            molecule.sa_score_core().unwrap().to_bits(),
            core,
            "{smiles}: core"
        );
    }

    let empty = Molecule::from_smiles("").unwrap();
    assert_eq!(empty.sa_score_legacy().unwrap(), None);
    let error = empty.sa_score_core().unwrap_err();
    assert!(matches!(
        error,
        SaScoreReadError::Calculation(SaScoreError::EmptyGraph)
    ));
    let cause = error.source().unwrap();
    assert!(matches!(
        cause.downcast_ref::<SaScoreError>(),
        Some(SaScoreError::EmptyGraph)
    ));
    assert_eq!(error.to_string(), cause.to_string());
}

#[test]
fn core_sa_score_uses_smallest_rings_after_fast_ring_assignment() {
    // The fast ring search sees cycles larger than eight atoms in this
    // fused graph. Its smallest rings all have six atoms.
    let molecule = Molecule::from_smiles("C1CCC2CC3CC4CCCCC4CC3CC2C1").unwrap();
    let fast_rings = molecule.with_assigned_rings().unwrap();
    assert_eq!(
        fast_rings.sa_score_core().unwrap().to_bits(),
        molecule.sa_score_core().unwrap().to_bits()
    );
}
