"""Representative component ownership and exception-conversion checks."""

import cosmolkit as ck
import pytest


def test_fragment_bindings_order_tie_and_nonmutation():
    mol = ck.Molecule.from_smiles("CC.OO.[Na+]")
    before = mol.to_binary()
    assert [f.to_smiles() for f in mol.fragments()] == ["CC", "OO", "[Na+]"]
    assert mol.largest_fragment().to_smiles() == "OO"
    assert mol.to_binary() == before
    assert ck.Molecule.from_smiles("").fragments() == []
    with pytest.raises(ck.OperationError) as caught:
        ck.Molecule.from_smiles("").largest_fragment()
    assert caught.value.variant.name == "EmptyFragments"


def test_fragment_policy_arguments_and_return_values() -> None:
    mixture = ck.Molecule.from_smiles("CN.O")
    chooser = ck.LargestFragmentChooser(prefer_organic=True)
    assert mixture.with_largest_fragment_chosen(chooser).to_smiles() == "CN"

    ring_rule = [("carbon or ring", "[#6,R]~*")]
    default = ck.FragmentRemover.from_rules(ring_rule)
    with pytest.raises(ck.FragmentStandardizationError) as caught:
        mixture.without_matched_fragments(default)

    policy_error = caught.value.__cause__
    assert isinstance(policy_error, ck.FragmentPolicyError)
    assert policy_error.variant == ck.FragmentPolicyErrorKind.MatchRule
    assert (policy_error.rule_index, policy_error.rule_name) == (0, "carbon or ring")
    match_error = policy_error.__cause__
    assert isinstance(match_error, ck.SubstructMatchError)
    assert match_error.query_context.variant == ck.QueryMatchContextErrorKind.RingPrecondition

    prepared = ck.FragmentRemover.from_rules(ring_rule, prepare_ring_info=True)
    assert mixture.without_matched_fragments(prepared).to_smiles() == "O"
    assert mixture.remove_matched_fragments_(prepared) is None
    assert mixture.to_smiles() == "O"


def test_invalid_fragment_rule_reports_its_row() -> None:
    with pytest.raises(ck.FragmentPolicyError) as caught:
        ck.FragmentRemover.from_rules([("sodium", "[Na+]"), ("broken", "[")])
    assert (caught.value.rule_index, caught.value.rule_name) == (1, "broken")
    assert isinstance(caught.value.__cause__, ck.SmartsParseError)
