#![cfg(feature = "descriptors")]

use cosmolkit::{BertzMethod, GraphComplexityError, Molecule};

#[test]
fn bertz_uses_fresh_unweighted_distances_without_force() {
    let ethylbenzene = Molecule::from_smiles("c1ccccc1CC").unwrap();
    let fresh = ethylbenzene
        .bertz_ct_with_params(100, None, false, BertzMethod::default())
        .unwrap();
    assert_eq!(fresh, 141.38429890473827);

    assert_eq!(ethylbenzene.balaban_j().unwrap(), 2.8320858350070903);
    assert_eq!(
        ethylbenzene
            .bertz_ct_with_params(100, None, false, BertzMethod::default())
            .unwrap(),
        fresh
    );

    let enone = Molecule::from_smiles("CC(=O)C=CC").unwrap();
    assert_eq!(enone.bertz_ct().unwrap(), 72.00763013991067);
    assert_eq!(
        enone
            .bertz_ct_with_params(100, None, false, BertzMethod::default())
            .unwrap(),
        69.2527426377472
    );
}

#[test]
fn bertz_preserves_reference_entropy_rounding() {
    let nitrogen = Molecule::from_smiles("N#N").unwrap();
    assert_eq!(
        nitrogen.bertz_ct().unwrap().to_bits(),
        0x4013_0501_3ab7_ce0f
    );
}

#[test]
fn force_uses_computed_distances_instead_of_an_override() {
    let ethanol = Molecule::from_smiles("CCO").unwrap();
    // Asymmetric on purpose: BalabanJ follows Python sum(matrix), i.e. column sums.
    let distances = [
        vec![0.0, 1.5, 2.4],
        vec![1.0, 0.0, 1.0],
        vec![2.0, 2.0, 0.0],
    ];
    assert_eq!(
        ethanol
            .balaban_j_with_params(Some(&distances), false)
            .unwrap(),
        1.1969844355008161
    );
    assert_eq!(
        ethanol
            .balaban_j_with_params(Some(&distances), true)
            .unwrap(),
        ethanol.balaban_j().unwrap()
    );

    let pentane = Molecule::from_smiles("CCCCC").unwrap();
    let mut all_equal = vec![vec![1.0; 5]; 5];
    for (index, row) in all_equal.iter_mut().enumerate() {
        row[index] = 0.0;
    }
    assert_eq!(
        pentane
            .bertz_ct_with_params(100, Some(&all_equal), false, BertzMethod::default())
            .unwrap(),
        4.754887502163469
    );
    assert_eq!(
        pentane
            .bertz_ct_with_params(100, Some(&all_equal), true, BertzMethod::default())
            .unwrap(),
        pentane.bertz_ct().unwrap()
    );
}

#[test]
fn bertz_override_ignores_the_sign_of_exact_zero() {
    let butane = Molecule::from_smiles("CCCC").unwrap();
    let zeros = vec![vec![0.0; 4]; 4];
    let mut signed_zeros = zeros.clone();
    signed_zeros[0][1] = -0.0;
    signed_zeros[1][0] = -0.0;
    let mut small_distances = zeros.clone();
    small_distances[0][1] = -0.00001;
    small_distances[1][0] = -0.00001;

    // RDKit 2026.09.2 on Haswell returns 2 for positive zeros and 4 for
    // either negative input. Only the sign of exact zero is ignored here.
    for cutoff in [1, 100] {
        for matrix in [&zeros, &signed_zeros] {
            assert_eq!(
                butane
                    .bertz_ct_with_params(cutoff, Some(matrix), false, BertzMethod::default())
                    .unwrap(),
                2.0
            );
        }
        assert_eq!(
            butane
                .bertz_ct_with_params(
                    cutoff,
                    Some(&signed_zeros),
                    false,
                    BertzMethod::RdkitCompatible
                )
                .unwrap(),
            4.0,
        );
        assert_eq!(
            butane
                .bertz_ct_with_params(
                    cutoff,
                    Some(&small_distances),
                    false,
                    BertzMethod::default()
                )
                .unwrap(),
            4.0,
        );
    }
}

#[test]
fn bertz_sorts_nan_distances_after_numbers_before_applying_the_cutoff() {
    let butane = Molecule::from_smiles("CCCC").unwrap();
    let nan = f64::NAN;
    let matrix = [
        vec![nan, nan, 1.0, 2.0],
        vec![1.0, nan, 2.0, nan],
        vec![nan, 1.0, 2.0, 3.0],
        vec![3.0, 1.0, nan, 2.0],
    ];

    // RDKit 2026.09.2: the first sorted column ties all four atoms,
    // but adding the third column separates the middle atoms.
    for (cutoff, expected) in [(1, 2.0), (3, 4.0)] {
        assert_eq!(
            butane
                .bertz_ct_with_params(cutoff, Some(&matrix), false, BertzMethod::default())
                .unwrap(),
            expected
        );
    }
}

#[test]
fn bertz_rejects_a_graph_whose_connections_all_have_zero_weight() {
    let molecule = Molecule::from_smiles("C~C~C").unwrap();
    assert!(matches!(
        molecule.bertz_ct(),
        Err(GraphComplexityError::ZeroBertzConnections)
    ));
}

#[test]
fn matrix_dimensions_are_checked_only_for_unforced_overrides() {
    let ethanol = Molecule::from_smiles("CCO").unwrap();
    let smaller = vec![vec![0.0; 2]; 2];
    let larger = vec![vec![0.0; 4]; 4];
    let narrow = vec![vec![0.0; 2]; 3];
    let ragged = vec![vec![0.0; 3], vec![0.0; 2], vec![0.0; 3]];
    let forced_balaban = ethanol.balaban_j_with_params(None, true).unwrap();
    let forced_bertz = ethanol
        .bertz_ct_with_params(100, None, true, BertzMethod::default())
        .unwrap();
    for (matrix, row, actual) in [
        (&smaller, None, 2),
        (&larger, None, 4),
        (&narrow, Some(0), 2),
        (&ragged, Some(1), 2),
    ] {
        for score in [
            ethanol.balaban_j_with_params(Some(matrix), false),
            ethanol.bertz_ct_with_params(100, Some(matrix), false, BertzMethod::default()),
        ] {
            assert!(matches!(
                score, Err(GraphComplexityError::InvalidDistanceMatrixShape {
                    row: bad_row, actual: got, expected: 3,
                }) if (bad_row, got) == (row, actual)
            ));
        }
        assert_eq!(
            ethanol.balaban_j_with_params(Some(matrix), true).unwrap(),
            forced_balaban
        );
        assert_eq!(
            ethanol
                .bertz_ct_with_params(100, Some(matrix), true, BertzMethod::default())
                .unwrap(),
            forced_bertz
        );
    }

    let carbon = Molecule::from_smiles("C").unwrap();
    assert!(matches!(
        carbon.bertz_ct_with_params(100, Some(&smaller), false, BertzMethod::default()),
        Err(GraphComplexityError::InvalidDistanceMatrixShape { expected: 1, .. })
    ));
    assert_eq!(
        carbon
            .bertz_ct_with_params(100, Some(&smaller), true, BertzMethod::default())
            .unwrap(),
        0.0
    );
}

#[test]
fn bertz_cutoff_is_a_slice_stop_not_an_atom_limit() {
    let mol = Molecule::from_smiles("CC(=O)C=CC").unwrap();
    for (cutoff, expected) in [
        (2, 49.47830512692986),
        (0, 49.47830512692986),
        (-1, 69.2527426377472),
        (-100, 49.47830512692986),
        (100, 69.2527426377472),
    ] {
        assert_eq!(
            mol.bertz_ct_with_params(cutoff, None, false, BertzMethod::default())
                .unwrap(),
            expected
        );
    }
}

#[test]
fn zeros_remain_numeric_and_aromatic_bonds_are_fractional() {
    let empty = Molecule::from_smiles("").unwrap();
    assert_eq!(empty.bertz_ct().unwrap(), 0.0);
    assert!(matches!(
        empty.balaban_j(),
        Err(GraphComplexityError::EmptyBalabanGraph)
    ));
    assert_eq!(
        Molecule::from_smiles("C.C").unwrap().balaban_j().unwrap(),
        0.0
    );
    assert_eq!(
        Molecule::from_smiles("C.C.C")
            .unwrap()
            .balaban_j()
            .unwrap()
            .to_bits(),
        (-0.0f64).to_bits()
    );
    let benzene = Molecule::from_smiles("c1ccccc1").unwrap();
    assert_eq!(
        benzene.balaban_j().unwrap().to_bits(),
        0x4008_0000_0000_0002
    );
    assert_eq!(benzene.bertz_ct().unwrap().to_bits(), 0x4051_fd81_1b5b_a162);
}
