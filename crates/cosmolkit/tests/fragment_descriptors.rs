#![cfg(all(feature = "cap-descriptors", feature = "cap-smiles"))]
use cosmolkit::{
    DescriptorError, DescriptorReadError, DescriptorSearchCause, Molecule, SmilesParseParams,
};

#[test]
fn counts_respect_symmetry_and_the_matchers_default_limit() {
    for (rings, expected) in [(1, (1, 12)), (100, (100, 1000))] {
        let smiles = std::iter::repeat_n("c1ccccc1", rings)
            .collect::<Vec<_>>()
            .join(".");
        let mol = Molecule::from_smiles(&smiles).unwrap();
        let unique = mol.fr_benzene().unwrap();
        let all = mol.fr_benzene_with_params(false).unwrap();
        assert_eq!((unique, all), expected, "{rings} benzene rings");
    }

    let salts = std::iter::repeat_n("[Cl-]", 1001)
        .collect::<Vec<_>>()
        .join(".");
    let chlorides = Molecule::from_smiles(&salts).unwrap();
    for unique in [true, false] {
        assert_eq!(chlorides.fr_halogen_with_params(unique).unwrap(), 1000);
    }
}

#[test]
fn unsanitized_counts_only_require_chemistry_reached_by_the_pattern() {
    let params = SmilesParseParams {
        sanitize: false,
        remove_hs: false,
        ..Default::default()
    };
    let chlorine = Molecule::from_smiles_with_params("Cl", &params).unwrap();
    assert_eq!(chlorine.fr_nh2().unwrap(), 0);

    let raw = Molecule::from_smiles_with_params("N.Cl", &params).unwrap();
    assert_eq!(raw.fr_halogen().unwrap(), 1);
    assert!(matches!(
        raw.fr_nh2(),
        Err(DescriptorReadError::Algorithm {
            source: DescriptorError::Search {
                function: "fr_nh2",
                source: DescriptorSearchCause::Match(_),
            }
        })
    ));
}

#[cfg(all(
    feature = "cap-aromaticity",
    feature = "cap-rings",
    feature = "cap-valence"
))]
#[test]
fn aromaticity_assignment_retains_initialized_hydrogens_for_fragment_counts() {
    let raw = Molecule::from_smiles_with_params(
        "CN",
        &SmilesParseParams {
            sanitize: false,
            remove_hs: false,
            ..Default::default()
        },
    )
    .unwrap();

    for mol in [
        raw.with_assigned_rings().unwrap(),
        raw.with_assigned_aromaticity().unwrap(),
    ] {
        assert!(matches!(
            mol.fr_nh2(),
            Err(DescriptorReadError::Algorithm {
                source: DescriptorError::Search {
                    function: "fr_nh2",
                    source: DescriptorSearchCause::Match(_),
                }
            })
        ));
    }

    for mut mol in [
        Molecule::from_smiles("CN").unwrap(),
        Molecule::from_smiles("Nc1ccccc1").unwrap(),
        raw.with_assigned_valence().unwrap(),
    ] {
        assert_eq!(mol.fr_nh2().unwrap(), 1);
        let assigned = mol.with_assigned_aromaticity().unwrap();
        assert_eq!(assigned.fr_nh2().unwrap(), 1);
        mol = mol.assign_aromaticity_().unwrap();
        assert_eq!(mol.fr_nh2_with_params(false).unwrap(), 1);
    }
}

#[cfg(all(feature = "cap-aromaticity", feature = "cap-valence"))]
#[test]
fn mmff94_fragment_counts_read_the_valence_written_by_kekulization() {
    let pyrrole = Molecule::from_smiles_with_params(
        "c1cc[nH]c1",
        &SmilesParseParams {
            sanitize: false,
            remove_hs: false,
            ..Default::default()
        },
    )
    .unwrap()
    .with_assigned_valence()
    .unwrap();
    let assigned = pyrrole
        .with_assigned_aromaticity_with_params(&cosmolkit::AromaticityParams {
            model: cosmolkit::AromaticityModel::Mmff94,
        })
        .unwrap();

    assert_eq!(assigned.fr_nh1().unwrap(), 1);
    assert_eq!(assigned.fr_nh0().unwrap(), 0);
}
