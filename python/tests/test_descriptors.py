import math
import struct
from concurrent.futures import ThreadPoolExecutor

import cosmolkit
import pytest


def f64_bits(value: float) -> str:
    return struct.pack(">d", value).hex()


def ordered_f64_sum(values: list[float]) -> float:
    result = 0.0
    for value in values:
        result += value
    return result


def test_graph_score_options_match_the_rust_descriptor_contract() -> None:
    mol = cosmolkit.Molecule.from_smiles("CC(=O)C=CC")
    assert mol.bertz_ct() == 72.00763013991067
    assert mol.bertz_ct(cutoff=0, force=False) == 49.47830512692986
    assert mol.bertz_ct_with_params(cutoff=0, force=False) == mol.bertz_ct(cutoff=0, force=False)
    assert mol.balaban_j_with_params(force=True) == mol.balaban_j(force=True)

    wrong_size = [[0.0, 1.0], [1.0, 0.0]]
    for score in (mol.balaban_j, mol.bertz_ct):
        with pytest.raises(cosmolkit.GraphComplexityError) as caught:
            score(distance_matrix=wrong_size, force=False)
        assert caught.value.variant == cosmolkit.GraphComplexityErrorKind.InvalidDistanceMatrixShape
        assert caught.value.actual == 2
        assert caught.value.expected == 6
        assert score(distance_matrix=wrong_size, force=True) == score(force=True)


def test_default_panel_and_sa_score_projections() -> None:
    benzene = cosmolkit.Molecule.from_smiles("c1ccccc1")
    assert benzene.balaban_j() == float.fromhex("0x1.8000000000002p+1")
    assert benzene.bertz_ct() == float.fromhex("0x1.1fd811b5ba162p+6")
    assert benzene.fp_density_morgan_1() == 2 / 6
    assert benzene.fp_density_morgan_2() == 3 / 6
    assert benzene.fp_density_morgan_3() == 4 / 6
    assert benzene.spacial_score() == 8.0
    assert benzene.absolute_spacial_score() == 48
    assert benzene.num_valence_electrons() == 30
    assert benzene.num_radical_electrons() == 0

    helium = cosmolkit.Molecule.from_smiles("[He]")
    assert f64_bits(helium.sa_score_legacy()) == "4020f58a9a4f8898"
    assert f64_bits(helium.sa_score_core()) == "4021ec3e15a1e069"
    empty = cosmolkit.Molecule.from_smiles("")
    assert empty.sa_score_legacy() is None
    with pytest.raises(cosmolkit.SaScoreReadError, match="empty molecule") as core_error:
        empty.sa_score_core()
    cause = core_error.value.__cause__
    assert isinstance(cause, cosmolkit.SaScoreError)
    assert cause.variant == cosmolkit.SaScoreErrorKind.EmptyGraph

    hydrogen = cosmolkit.Molecule.from_smiles("[H][H]")
    with pytest.raises(cosmolkit.DescriptorReadError) as sps_error:
        hydrogen.spacial_score()
    descriptor = sps_error.value.__cause__
    assert isinstance(descriptor, cosmolkit.DescriptorError)
    cause = descriptor.__cause__
    assert isinstance(cause, cosmolkit.SpacialScoreError)
    assert cause.variant == cosmolkit.SpacialScoreErrorKind.NoHeavyAtoms

    aromaticity_only = cosmolkit.Molecule.from_smiles("CN").with_assigned_aromaticity()
    with pytest.raises(cosmolkit.MorganDensityReadError) as density_error:
        aromaticity_only.fp_density_morgan_1()
    assert density_error.value.variant == cosmolkit.MorganDensityReadErrorKind.Preparation
    cause = density_error.value.__cause__
    assert isinstance(cause, cosmolkit.DescriptorReadError)
    assert cause.variant == cosmolkit.DescriptorReadErrorKind.MissingPreparedValence


def test_qed_ads_overflow_preserves_properties_and_component_name() -> None:
    molecule = cosmolkit.Molecule.from_smiles(".".join(["NC(=[NH2+])N"] * 150))
    properties = molecule.qed_properties()
    assert properties.alogp < -440.0

    with pytest.raises(cosmolkit.DescriptorReadError) as molecule_error:
        molecule.qed()
    source = molecule_error.value.__cause__
    assert isinstance(source, cosmolkit.DescriptorError)
    assert source.variant == cosmolkit.DescriptorErrorKind.MathOverflow
    assert (source.function, source.field) == ("qed", "ALOGP")

    with pytest.raises(cosmolkit.QedScoreError) as component_error:
        properties.desirabilities()
    assert component_error.value.variant == cosmolkit.QedScoreErrorKind.Overflow
    assert component_error.value.field == "ALOGP"
    with pytest.raises(cosmolkit.QedScoreError) as score_error:
        properties.score(cosmolkit.QedWeights.mean())
    assert score_error.value.variant == cosmolkit.QedScoreErrorKind.Overflow
    assert score_error.value.field == "ALOGP"


def test_qed_components_and_weights_are_independent_of_molecule_edits() -> None:
    aspirin = cosmolkit.Molecule.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    props = aspirin.qed_properties()
    assert props.alerts == aspirin.qed_structural_alert_count() == 2
    assert props.score(cosmolkit.QedWeights.mean()) == aspirin.qed()
    assert f64_bits(props.desirabilities().arom) == "3fea799241b85826"

    aspirin.remove_atom_(0)
    assert f64_bits(props.score(cosmolkit.QedWeights.mean())) == "3fe19a9906b3be6f"
    assert f64_bits(props.score(cosmolkit.QedWeights.max())) == "3fdf7420cd54b5e0"
    assert f64_bits(props.score(cosmolkit.QedWeights.unit())) == "3fe58c84479b4720"

    acid = cosmolkit.Molecule.from_smiles("CC(=O)O")
    assert acid.qed_hba() == acid.qed_properties().hba == 2
    azulene = cosmolkit.Molecule.from_smiles("c1ccc2cccc-2cc1")
    assert azulene.qed_aromatic_ring_count() == azulene.qed_properties().arom == 2


def test_qed_custom_weights_distinguish_cancellation_and_overflow() -> None:
    props = cosmolkit.Molecule.from_smiles("CCO").qed_properties()
    cancelling = cosmolkit.QedWeights(
        mw=-1.0, alogp=1.0, hba=0.0, hbd=0.0, psa=0.0, rotb=0.0, arom=0.0, alerts=0.0,
    )
    with pytest.raises(cosmolkit.QedScoreError) as zero_weight_sum:
        props.score(cancelling)
    assert zero_weight_sum.value.variant == cosmolkit.QedScoreErrorKind.ZeroWeightSum
    assert zero_weight_sum.value.field is None

    large_exponent = cosmolkit.QedWeights(
        mw=-0.99999, alogp=1.0, hba=0.0, hbd=0.0, psa=0.0, rotb=0.0, arom=0.0, alerts=0.0,
    )
    with pytest.raises(cosmolkit.QedScoreError) as score_overflow:
        props.score(large_exponent)
    assert score_overflow.value.variant == cosmolkit.QedScoreErrorKind.Overflow
    assert score_overflow.value.field == "QED"

    nan_weight = cosmolkit.QedWeights(
        mw=float("nan"), alogp=1.0, hba=1.0, hbd=1.0, psa=1.0, rotb=1.0, arom=1.0, alerts=1.0,
    )
    assert math.isnan(props.score(nan_weight))


def test_descriptor_bindings_preserve_exact_core_values_and_input():
    molecule = cosmolkit.Molecule.from_smiles("C=C")
    before = molecule.to_smiles()

    assert f64_bits(molecule.molecular_weight()) == "403c0dd2f1a9fbe6"
    assert f64_bits(molecule.exact_molecular_weight()) == "403c080349021ee0"
    assert molecule.molecular_formula() == "C2H4"
    assert molecule.num_hbd() == 0
    assert molecule.num_hba() == 0
    assert f64_bits(molecule.fraction_csp3()) == "0000000000000000"

    totals = molecule.crippen_descriptors()
    logp, molar_refractivity = totals.logp, totals.molar_refractivity
    assert f64_bits(logp) == "3fe9ab9f559b3d08"
    assert f64_bits(molar_refractivity) == "4026820c49ba5e36"
    assert f64_bits(molecule.tpsa()) == "0000000000000000"
    assert molecule.num_aromatic_rings() == 0

    for mode in (
        cosmolkit.RotatableBondsOptions.Default,
        cosmolkit.RotatableBondsOptions.NonStrict,
        cosmolkit.RotatableBondsOptions.Strict,
        cosmolkit.RotatableBondsOptions.StrictLinkages,
    ):
        assert molecule.num_rotatable_bonds_with_params(mode) == 0

    assert f64_bits(molecule.qed()) == "3fd60c3c2ca10e0d"
    assert molecule.to_smiles() == before


def test_descriptor_binding_options_and_errors_are_explicit():
    ethene_smiles = "C=C"
    ethene = cosmolkit.Molecule.from_smiles(ethene_smiles)
    assert f64_bits(ethene.molecular_weight_with_params(True)) == (
        "403805a1cac08312"
    )
    assert f64_bits(ethene.exact_molecular_weight_with_params(True)) == (
        "4038000000000000"
    )

    expected_crippen = {
        False: ("3fd3da5119ce075f", "401c1a9fbe76c8b4"),
        True: ("3fe9ab9f559b3d08", "4026820c49ba5e36"),
    }
    for include_hs in (False, True):
        for force in (False, True):
            # The option matrix measures each branch from the same fresh input.
            # Cache-order behavior is covered separately by the core parity tests.
            branch_molecule = cosmolkit.Molecule.from_smiles(ethene_smiles)
            totals = branch_molecule.crippen_descriptors_with_params(include_hs, force)
            logp, molar_refractivity = totals.logp, totals.molar_refractivity
            assert (f64_bits(logp), f64_bits(molar_refractivity)) == (
                expected_crippen[include_hs]
            )

    sulfur = cosmolkit.Molecule.from_smiles("F[C@@H]1O[C@H](Cl)S1")
    for force in (False, True):
        for include_sandp, expected_bits in (
            (False, "402275c28f5c28f6"),
            (True, "404143d70a3d70a4"),
        ):
            assert f64_bits(
                sulfur.tpsa_with_params(include_sandp, force)
            ) == expected_bits

    deuterated_water = cosmolkit.Molecule.from_smiles("[2H]O")
    assert deuterated_water.molecular_formula_with_params(True, True) == "HDO"
    assert deuterated_water.molecular_formula_with_params(True, False) == "H[2H]O"

    assert deuterated_water.num_rotatable_bonds_with_params(cosmolkit.RotatableBondsOptions.Strict) == 0
    with pytest.raises(TypeError, match="RotatableBondsOptions"):
        _ = deuterated_water.num_rotatable_bonds_with_params(
            "unknown",
        )


def _high_feasibility_descriptor_snapshot(
    molecule: cosmolkit.Molecule,
) -> tuple[object, ...]:
    return (
        f64_bits(molecule.chi_0()),
        f64_bits(molecule.chi_1()),
        f64_bits(molecule.chi_3_v()),
        f64_bits(molecule.kappa_2()),
        molecule.lipinski_hba(),
        molecule.num_heteroatoms(),
        tuple(molecule.mqns()),
        f64_bits(molecule.labute_asa()),
        tuple(f64_bits(value) for value in molecule.slogp_vsa()),
        tuple(f64_bits(value) for value in molecule.smr_vsa()),
    )


def test_high_feasibility_descriptor_bindings_compose_without_mutating_input():
    molecule = cosmolkit.Molecule.from_smiles("CC(O)c1ccncc1")
    before = molecule.to_smiles()
    expected = _high_feasibility_descriptor_snapshot(molecule)

    slogp_vsa = molecule.slogp_vsa()
    smr_vsa = molecule.smr_vsa()
    assert len(slogp_vsa) == 12
    assert len(smr_vsa) == 10
    assert f64_bits(molecule.slogp_vsa_1()) == f64_bits(slogp_vsa[0])
    assert f64_bits(molecule.slogp_vsa_12()) == f64_bits(
        slogp_vsa[11]
    )
    assert f64_bits(molecule.smr_vsa_1()) == f64_bits(smr_vsa[0])
    assert f64_bits(molecule.smr_vsa_10()) == f64_bits(smr_vsa[9])

    bins = [-0.2, 0.0, 0.25, 0.25, 0.8]
    assert len(molecule.slogp_vsa_with_params(bins, True)) == 6
    assert len(molecule.smr_vsa_with_params(bins, True)) == 6

    alpha, alpha_contributions = (
        molecule.hall_kier_alpha_with_contributions()
    )
    assert len(alpha_contributions) == molecule.num_atoms
    assert f64_bits(ordered_f64_sum(alpha_contributions)) == f64_bits(alpha)

    contributions = molecule.labute_asa_contributions_with_params(True, True)
    asa, atom_contributions, hydrogen_contribution = (
        contributions.asa, contributions.atom_contributions, contributions.hydrogen_contribution
    )
    assert len(atom_contributions) == molecule.num_atoms
    assert f64_bits(
        ordered_f64_sum(atom_contributions) + hydrogen_contribution
    ) == f64_bits(asa)

    clone = molecule.sanitize()
    _ = clone.chi_n_v_with_params(5, True)
    _ = clone.smr_vsa_with_params(None, True)
    assert _high_feasibility_descriptor_snapshot(clone) == expected
    assert _high_feasibility_descriptor_snapshot(molecule) == expected
    assert molecule.to_smiles() == before


def test_high_feasibility_descriptor_bindings_are_parallel_read_deterministic():
    molecule = cosmolkit.Molecule.from_smiles("CC(O)c1ccncc1")
    expected = _high_feasibility_descriptor_snapshot(molecule)
    with ThreadPoolExecutor(max_workers=8) as executor:
        actual = list(
            executor.map(
                _high_feasibility_descriptor_snapshot,
                [molecule] * 32,
            )
        )
    assert actual == [expected] * 32
