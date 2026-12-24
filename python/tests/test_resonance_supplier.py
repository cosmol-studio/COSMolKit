import cosmolkit as ck
import pytest


def test_resonance_configuration_forms():
    molecule = ck.Molecule.from_smiles("NC=O")
    # Dropping the method, the cap or the charge flag changes truncated.
    options = {"max_structures": 1, "allow_charge_separation": True}
    params = ck.ResonanceParams(method="rdkit_like", **options)
    assert molecule.enumerate_resonance().truncated is None
    assert molecule.enumerate_resonance(params).truncated is True
    assert molecule.enumerate_resonance(method=params.method, **options).truncated is True

    with pytest.raises(TypeError):
        molecule.enumerate_resonance(params, allow_incomplete_octets=None)
    with pytest.raises(ck.ResonanceError):
        molecule.enumerate_resonance(method="rmg_like", allow_incomplete_octets=False)


def test_resonance_supplier_missing_slots_are_not_exhaustion():
    # Capping two tied groups mid-layer leaves two missing RDKit supplier slots.
    molecule = ck.Molecule.from_smiles("[O-]C(=O)C.[O-]C(=O)C")
    supplier = molecule.enumerate_resonance(max_structures=2)

    assert len(supplier) == 2
    assert supplier[-1] is None
    assert supplier.get(-2) is None
    with pytest.raises(IndexError):
        supplier.get(len(supplier))
    with pytest.raises(IndexError):
        supplier[-len(supplier) - 1]

    assert next(supplier) is None
    assert list(supplier) == [None, None]
    with pytest.raises(StopIteration):
        next(supplier)

    supplier.reset()
    assert next(supplier) is None
