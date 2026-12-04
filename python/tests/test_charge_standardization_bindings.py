import cosmolkit as ck
import pytest


def test_charge_error_exposes_the_native_valence_cause() -> None:
    molecule = ck.Molecule.from_smiles(
        "[Na].C(=O)[OH](C)C", sanitize=False, remove_hs=False
    )
    with pytest.raises(ck.OperationError) as raised:
        molecule.with_reionized_sites()

    policy = raised.value.__cause__
    assert isinstance(policy, ck.ChargePolicyError)
    assert policy.variant.name == "PartialValence"
    assert isinstance(policy.__cause__, ck.ValenceError)
    assert policy.__cause__.variant.name == "InvalidValence"
