from pathlib import Path
import pickle
import struct

import cosmolkit
import numpy as np
import pytest


def test_enum_pickle_uses_canonical_name():
    for member in (cosmolkit.Coordinate2DErrorKind.InvalidTopology, cosmolkit.CipDescriptor.r):
        assert member.__reduce__() == (getattr, (type(member), member.name))
        assert pickle.loads(pickle.dumps(member)) == member


def assert_coordinate_rows_match_atoms(mol: cosmolkit.Molecule) -> None:
    atom_count = mol.num_atoms
    if mol.has_2d_coordinates:
        assert np.asarray(mol.coordinates_2d).shape == (atom_count, 2)
    for conformer_index in range(mol.num_3d_conformers):
        assert np.asarray(mol.coordinates_3d(conformer_index)).shape == (atom_count, 3)


def require_valid_molecules(batch: cosmolkit.MoleculeBatch) -> list[cosmolkit.Molecule]:
    molecules = list(batch)
    assert all(mol is not None for mol in molecules)
    return [mol for mol in molecules if mol is not None]


def test_element_enum_lookup_metadata_and_atom_surface_are_consistent():
    elements = [cosmolkit.Element.from_atomic_number(number) for number in range(119)]
    assert all(element is not None for element in elements)
    assert [element.atomic_number for element in elements] == list(range(119))
    assert cosmolkit.Element.DUMMY.atomic_number == 0
    assert cosmolkit.Element.H.atomic_number == 1
    assert cosmolkit.Element.OG.atomic_number == 118
    assert cosmolkit.Element.from_symbol("Cl") == cosmolkit.Element.CL
    assert cosmolkit.Element.from_symbol("Uut") == cosmolkit.Element.NH
    assert cosmolkit.Element.from_symbol("*") == cosmolkit.Element.DUMMY
    assert cosmolkit.Element.from_symbol("Og") == cosmolkit.Element.OG

    carbon = cosmolkit.element_info(cosmolkit.Element.C)
    assert carbon.element == cosmolkit.Element.C
    assert carbon.symbol == "C"
    assert carbon.atomic_number == 6
    assert carbon.period == 2
    assert carbon.outer_electrons == 4
    assert carbon.valences == [4]
    assert carbon.atomic_weight == pytest.approx(12.011)

    atoms = cosmolkit.Molecule.from_smiles("CCl").atoms
    assert [atom.element for atom in atoms] == [
        cosmolkit.Element.C,
        cosmolkit.Element.CL,
    ]

    assert cosmolkit.Element.from_symbol("cl") is None
    assert cosmolkit.Element.from_atomic_number(119) is None
    with pytest.raises(TypeError):
        cosmolkit.element_info(119)


def test_with_2d_coordinates_returns_new_molecule_without_mutating_input():
    mol = cosmolkit.Molecule.from_smiles("CCO")

    assert not hasattr(mol, "with_2d_coords")
    assert not hasattr(mol, "has_2d_coords")
    assert not hasattr(mol, "coords_2d")
    assert not hasattr(mol, "coords_3d")
    mol_2d = mol.with_2d_coordinates()

    assert mol is not mol_2d
    assert mol.num_3d_conformers == 0
    assert not mol.has_2d_coordinates
    assert mol_2d.num_3d_conformers == 0
    assert mol_2d.has_2d_coordinates


def test_setting_2d_coordinates_is_value_style_and_validates_input():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    coords = np.array([[0.0, 0.0], [1.5, 0.0], [3.0, 0.0]], dtype=np.float32)

    with_coords = mol.with_2d_coordinate_block(coords)

    assert with_coords is not mol
    assert not mol.has_2d_coordinates
    assert with_coords.has_2d_coordinates
    np.testing.assert_array_equal(with_coords.coordinates_2d, coords)

    with pytest.raises(ValueError, match="row count mismatch"):
        mol.with_2d_coordinate_block([[0.0, 0.0]])

    with pytest.raises(ValueError, match="non-finite"):
        mol.with_2d_coordinate_block([[0.0, 0.0], [1.0, np.nan], [2.0, 0.0]])


def test_setting_2d_coordinates_z_policy_and_in_place_update():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    coords3 = [[0.0, 0.0, 0.0], [1.0, 0.1, 0.0], [2.0, 0.2, 0.0]]

    strict = mol.with_2d_coordinate_block(coords3, z_policy=cosmolkit.CoordinateZPolicy.RequireZero)
    np.testing.assert_array_equal(strict.coordinates_2d, np.asarray(coords3)[:, :2])

    with pytest.raises(ValueError, match="z_policy='error'"):
        mol.with_2d_coordinate_block(coords3, z_policy=cosmolkit.CoordinateZPolicy.from_name("error"))

    with pytest.raises(ValueError, match="require zero z"):
        mol.with_2d_coordinate_block(
            [[0.0, 0.0, 0.0], [1.0, 0.1, 0.25], [2.0, 0.2, 0.0]],
            z_policy=cosmolkit.CoordinateZPolicy.RequireZero,
        )

    assert mol.set_2d_coordinates_(coords3) is None
    assert mol.has_2d_coordinates
    np.testing.assert_array_equal(mol.coordinates_2d, np.asarray(coords3)[:, :2])


def test_adding_and_replacing_3d_coordinates_preserves_value_semantics():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    first = np.array([[0.0, 0.0, 0.0], [1.4, 0.0, 0.0], [2.0, 1.0, 0.0]])
    second = first + np.array([0.0, 0.0, 1.0])
    replacement = first + np.array([0.25, 0.5, 0.75])

    one_conf = mol.with_added_3d_conformer(first)

    assert one_conf is not mol
    assert mol.num_3d_conformers == 0
    assert one_conf.num_3d_conformers == 1
    assert np.allclose(one_conf.coordinates_3d(), first)

    two_confs = one_conf.with_added_3d_conformer(second.astype(np.float32))
    replaced = two_confs.with_3d_coordinates(replacement, conformer_id=0)

    assert two_confs.num_3d_conformers == 2
    assert replaced.num_3d_conformers == 2
    assert np.allclose(two_confs.coordinates_3d(0), first)
    assert np.allclose(replaced.coordinates_3d(0), replacement)
    assert np.allclose(replaced.coordinates_3d(1), second)


def test_3d_coordinate_in_place_api_returns_conformer_ids_and_validates_input():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    first = [[0.0, 0.0, 0.0], [1.4, 0.0, 0.0], [2.0, 1.0, 0.0]]
    replacement = [[0.1, 0.2, 0.3], [1.5, 0.2, 0.3], [2.1, 1.2, 0.3]]

    assert mol.add_3d_conformer_(first) == 0
    assert mol.num_3d_conformers == 1
    assert mol.set_3d_coordinates_(replacement) is None
    assert np.allclose(mol.coordinates_3d(), replacement)

    with pytest.raises(ValueError, match="ConformerRowCount|row count mismatch"):
        mol.copy().add_3d_conformer_([[0.0, 0.0, 0.0]])

    with pytest.raises(cosmolkit.OperationError) as caught:
        mol.copy().set_3d_coordinates_(replacement, conformer_id=7)
    assert caught.value.variant.name == "CoordinateInput"
    assert isinstance(caught.value.__cause__, cosmolkit.CoordinateInputError)
    assert caught.value.__cause__.variant.name == "ConformerNotFound"
    assert caught.value.__cause__.conformer_id == 7
    assert caught.value.__cause__.count == 1

    with pytest.raises(ValueError, match="shape"):
        mol.with_added_3d_conformer([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]])

    with pytest.raises(ValueError, match="non-finite"):
        mol.with_added_3d_conformer([[0.0, 0.0, 0.0], [1.0, float("inf"), 0.0], [2.0, 0.0, 0.0]])


def test_coordinate_ingress_rejects_oversized_broadcast_views_before_copying():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    oversized_3d = np.broadcast_to(
        np.zeros((1, 3), dtype=np.int8), (1_000_000, 3)
    )
    oversized_2d = np.broadcast_to(
        np.zeros((1, 2), dtype=np.int8), (1_000_000, 2)
    )

    with pytest.raises(
        ValueError,
        match=r"^3D coordinates row count mismatch: expected 3, got 1000000$",
    ):
        mol.with_only_3d_conformer(oversized_3d)

    with pytest.raises(
        ValueError,
        match=r"^coordinate input error: 2D coordinates row count mismatch: expected 3, got 1000000$",
    ):
        mol.with_2d_coordinate_block(oversized_2d)


def test_3d_conformer_clear_and_single_conformer_assignment_use_value_semantics():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    first = np.array([[0.0, 0.0, 0.0], [1.4, 0.0, 0.0], [2.0, 1.0, 0.0]])
    second = first + np.array([0.0, 0.0, 1.0])
    replacement = first + np.array([0.25, 0.5, 0.75])

    multi = mol.with_added_3d_conformer(first).with_added_3d_conformer(second)
    cleared = multi.with_cleared_3d_conformers()
    single = multi.with_only_3d_conformer(replacement)

    assert multi.num_3d_conformers == 2
    assert cleared.num_3d_conformers == 0
    assert single.num_3d_conformers == 1
    assert np.allclose(single.coordinates_3d(), replacement)

    with pytest.raises(ValueError, match="no 3D conformer"):
        cleared.coordinates_3d()


def test_3d_conformer_clear_and_single_conformer_assignment_in_place():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    first = [[0.0, 0.0, 0.0], [1.4, 0.0, 0.0], [2.0, 1.0, 0.0]]
    second = [[0.0, 0.0, 1.0], [1.4, 0.0, 1.0], [2.0, 1.0, 1.0]]

    mol.add_3d_conformer_(first)
    mol.add_3d_conformer_(second)
    assert mol.num_3d_conformers == 2

    assert mol.clear_3d_conformers_() is None
    assert mol.num_3d_conformers == 0

    assert mol.set_only_3d_conformer_(second) == 0
    assert mol.num_3d_conformers == 1
    assert np.allclose(mol.coordinates_3d(), second)

    with pytest.raises(ValueError, match="row count mismatch"):
        mol.set_only_3d_conformer_([[0.0, 0.0, 0.0]])


def test_from_smiles_sanitize_flag_and_molecule_sanitize_are_value_style():
    raw = cosmolkit.Molecule.from_smiles("CN(=O)=O", sanitize=False)

    sanitized = raw.sanitize()

    assert [atom.formal_charge for atom in raw.atoms] == [0, 0, 0, 0]
    assert [atom.formal_charge for atom in sanitized.atoms] == [0, 1, -1, 0]
    assert raw is not sanitized


def test_failed_native_edit_invalidates_only_the_consumed_wrapper():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    peer = mol.copy()
    read = mol.to_smiles
    with pytest.raises(TypeError):
        mol.remove_atom_(1.5)
    assert mol.num_atoms == 3
    with pytest.raises(cosmolkit.OperationError):
        mol.remove_atom_(8)
    with pytest.raises(ReferenceError):
        read()
    with pytest.raises(ReferenceError):
        peer.insert_molecule_(mol)
    assert peer.num_atoms == 3


def test_in_place_molecule_methods_mutate_receiver_and_return_none():
    mol = cosmolkit.Molecule.from_smiles("CCO")

    result = mol.add_hydrogens_()

    assert result is None
    assert mol.num_atoms == 9
    assert mol.num_bonds == 8

    assert mol.add_2d_coordinates_() is None
    assert mol.has_2d_coordinates

    assert mol.remove_hydrogens_(sanitize=False) is None
    assert mol.num_atoms == 3
    assert mol.num_bonds == 2


def test_in_place_molecule_methods_preserve_shared_python_values():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    shared = mol.with_2d_coordinates()

    mol.add_hydrogens_()

    assert shared.num_atoms == 3
    assert shared.num_bonds == 2
    assert mol.num_atoms == 9
    assert mol.num_bonds == 8


def test_remove_hydrogens_without_sanitize_retains_rdkit_atom_cache_state():
    source = cosmolkit.Molecule.from_smiles("CCO").with_hydrogens()
    source_before = source.to_binary()
    value = source.without_hydrogens(sanitize=False)
    in_place = cosmolkit.Molecule.from_smiles("CCO").with_hydrogens()

    assert in_place.remove_hydrogens_(sanitize=False) is None
    assert source.to_binary() == source_before
    for molecule in (value, in_place):
        # atoms() recalculates metadata; this regression observes the retained
        # source cache explicitly, without recalculation or cache installation.
        atoms = molecule.atom_metadata(recalculate=False)
        assert [atom.explicit_valence for atom in atoms] == [4, 4, 2]
        assert [atom.implicit_hydrogens for atom in atoms] == [0, 0, 0]
        assert [atom.total_hydrogens for atom in atoms] == [0, 0, 0]
        assert [atom.total_valence for atom in atoms] == [4, 4, 2]


def test_in_place_sanitize_and_kekulize_methods_match_value_methods():
    raw = cosmolkit.Molecule.from_smiles("CN(=O)=O", sanitize=False)
    expected = raw.sanitize()

    raw.sanitize_()

    assert raw.to_smiles() == expected.to_smiles()

    benzene = cosmolkit.Molecule.from_smiles("c1ccccc1")
    # RDKit Wrap/MolOps.cpp passes clearAromaticFlags to Kekulize's
    # markAtomsBonds argument; the canonical parameter uses that owner name.
    params = cosmolkit.KekulizeParams(mark_atoms_bonds=False)
    expected_kekule = benzene.with_kekulized_bonds_with_params(params)

    benzene.kekulize_bonds_with_params_(params)

    assert benzene.to_smiles(kekule=True) == expected_kekule.to_smiles(kekule=True)


def test_sdf_sanitize_false_is_supported_and_not_silently_sanitized():
    sdf = """ethane
     COSMolKit      2D

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
$$$$
"""
    mol = cosmolkit.Molecule.from_sdf(sdf, sanitize=False)

    assert mol.num_atoms == 2
    assert mol.num_bonds == 1


def test_sanitize_rejects_unknown_strict_keyword():
    mol = cosmolkit.Molecule.from_smiles("CCO")

    with pytest.raises(TypeError):
        mol.sanitize(strict=False)


def test_molecule_batch_sanitize_flag_and_transform_are_not_noops():
    batch = cosmolkit.MoleculeBatch.from_smiles_list(
        ["CN(=O)=O"],
        sanitize=False,
        errors="raise",
        n_jobs=1,
    )

    unsanitized = batch.to_smiles(canonical=False)

    sanitized = batch.sanitize(errors="raise", n_jobs=1).to_smiles()

    assert unsanitized == ["CN(=O)=O"]
    assert sanitized == ["C[N+](=O)[O-]"]


def test_structural_array_access_returns_owned_numpy_arrays():
    mol = cosmolkit.Molecule.from_smiles("CCO").with_2d_coordinates()

    coords = mol.coordinates_2d
    bounds = mol.dg_bounds_matrix()

    assert isinstance(coords, np.ndarray)
    assert coords.shape == (3, 2)
    assert isinstance(bounds, np.ndarray)
    assert bounds.shape == (3, 3)
    coords[0][0] = -999.0
    bounds[0][0] = -999.0
    assert mol.coordinates_2d[0][0] != -999.0
    assert mol.dg_bounds_matrix()[0][0] == 0.0


def test_sdf_string_export_is_explicit_about_2d_or_3d_coordinates():
    mol = cosmolkit.Molecule.from_smiles("CCO")

    sdf_text = mol.to_sdf_2d(format=cosmolkit.SdfFormat.V2000)
    assert "2D" in sdf_text.splitlines()[1]
    assert not mol.has_2d_coordinates
    assert "V2000" in mol.to_sdf_2d(format=cosmolkit.SdfFormat.V2000, include_stereo=False)
    aromatic_sdf = cosmolkit.Molecule.from_smiles("c1ccccc1").to_sdf_2d(
        format=cosmolkit.SdfFormat.V2000, kekulize=False
    )
    assert "  4  0" in aromatic_sdf

    with pytest.raises(cosmolkit.MolecularIoError) as caught:
        mol.to_sdf_3d(format=cosmolkit.SdfFormat.V2000)
    assert caught.value.variant.name == "MolWrite"
    cause = caught.value.__cause__
    assert isinstance(cause, cosmolkit.MolWriteError)
    assert cause.variant.name == "MissingCoordinate"
    assert cause.dimension == cosmolkit.CoordinateDimension.ThreeD
    assert cause.id == 0

    methane_3d = """methane_3d
  COSMolKit      3D

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6291    0.6291    0.6291 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6291   -0.6291    0.6291 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6291    0.6291   -0.6291 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.6291   -0.6291   -0.6291 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  1  4  1  0
  1  5  1  0
M  END
$$$$
"""
    mol_3d = cosmolkit.Molecule.from_sdf(methane_3d, coordinate_mode=cosmolkit.SdfCoordinateMode.Require3D)
    assert "3D" in mol_3d.to_sdf_3d(format=cosmolkit.SdfFormat.V2000).splitlines()[1]
    assert "2D" in mol_3d.to_sdf_2d(format=cosmolkit.SdfFormat.V2000).splitlines()[1]
    assert mol_3d.num_3d_conformers == 1
    assert not mol_3d.has_2d_coordinates


def test_molfile_read_matches_single_record_without_sdf_separator(tmp_path: Path):
    mol = cosmolkit.Molecule.from_smiles("CCO").with_2d_coordinates()
    mol_text = mol.to_sdf_2d(format=cosmolkit.SdfFormat.V2000).replace("$$$$\n", "")

    parsed = cosmolkit.Molecule.from_mol(mol_text, coordinate_mode=cosmolkit.SdfCoordinateMode.Require2D)
    assert parsed.to_smiles() == "CCO"
    assert parsed.has_2d_coordinates

    path = tmp_path / "ethanol.mol"
    path.write_text(mol_text, encoding="utf-8")
    from_file = cosmolkit.Molecule.read_mol(str(path), coordinate_mode=cosmolkit.SdfCoordinateMode.Require2D)
    assert from_file.to_smiles() == "CCO"
    assert from_file.has_2d_coordinates


def test_structural_array_access_supports_numpy_operations():
    mol = cosmolkit.Molecule.from_smiles("CCO").with_2d_coordinates()

    coords = np.asarray(mol.coordinates_2d)
    bounds = np.asarray(mol.dg_bounds_matrix())

    centered = coords - coords.mean(axis=0)
    assert centered.shape == coords.shape
    assert np.allclose(centered.mean(axis=0), np.zeros(2))
    assert np.asarray(coords) is coords
    assert np.asarray(bounds) is bounds
    assert np.isclose(bounds[0, 1], bounds[0][1])
    assert np.all(np.diag(bounds) == 0.0)


def test_structural_array_access_can_bridge_to_torch_if_installed():
    torch = pytest.importorskip("torch")
    mol = cosmolkit.Molecule.from_smiles("CCO").with_2d_coordinates()

    tensor = torch.from_numpy(np.asarray(mol.coordinates_2d))

    assert tuple(tensor.shape) == (3, 2)
    assert str(tensor.dtype) == "torch.float64"


def test_write_png_auto_prepares_drawing_without_mutating_input(tmp_path: Path):
    mol = cosmolkit.Molecule.from_smiles("CCO")
    output = tmp_path / "ethanol.png"

    mol.write_png(str(output), width=300, height=300)


    assert output.exists()
    assert output.stat().st_size > 0
    assert mol.num_3d_conformers == 0


def test_read_sdf_from_str_helpers_return_molecules():
    sdf = """ethane
     COSMolKit      2D

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
$$$$
"""
    one = cosmolkit.Molecule.from_sdf(sdf)
    many = cosmolkit.MoleculeBatch.from_sdf_records(sdf)

    assert one.num_atoms == 2
    assert len(many) == 1
    first_many = many[0]
    assert first_many is not None
    assert first_many.num_atoms == 2


def test_read_sdf_coordinate_mode_can_be_forced():
    sdf = """flat
     COSMolKit      2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
"""
    mol_2d = cosmolkit.Molecule.from_sdf(sdf, coordinate_mode=cosmolkit.SdfCoordinateMode.Require2D)
    mol_3d = cosmolkit.Molecule.from_sdf(sdf, coordinate_mode=cosmolkit.SdfCoordinateMode.Require3D)

    assert np.asarray(mol_2d.coordinates_2d).shape == (1, 2)
    assert np.allclose(mol_3d.coordinates_3d(), np.array([[0.0, 0.0, 0.0]]))


def test_sdf_coordinate_mode_is_applied_to_file_dataset_reader_and_batch(tmp_path: Path):
    sdf = """flat
     COSMolKit      2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
"""
    path = tmp_path / "flat.sdf"
    path.write_text(sdf)

    single = cosmolkit.Molecule.read_sdf(str(path), coordinate_mode=cosmolkit.SdfCoordinateMode.Require3D)
    from_file = cosmolkit.MoleculeBatch.read_sdf(
        str(path), errors="raise", n_jobs=1, coordinate_mode="require_3d"
    )[0]
    from_file_progress = cosmolkit.MoleculeBatch.read_sdf(
        str(path), errors="raise", progress_bar=True, coordinate_mode="require_3d"
    )[0]
    from_text_batch = cosmolkit.MoleculeBatch.from_sdf_records(
        sdf, errors="raise", n_jobs=1, coordinate_mode="require_3d"
    )[0]
    dataset = cosmolkit.SdfDataset.open(str(path), coordinate_mode="require_3d")
    from_dataset_index = dataset[0].molecule
    from_dataset_iter = next(iter(dataset)).molecule
    from_dataset_batch = next(dataset.batches(size=1, errors="raise"))[0]
    from_reader_batch = next(
        cosmolkit.SdfReader.open(str(path), coordinate_mode="require_3d").batches(
            size=1, errors="raise"
        )
    )[0]

    molecules = [
        single,
        from_file,
        from_file_progress,
        from_text_batch,
        from_dataset_index,
        from_dataset_iter,
        from_dataset_batch,
        from_reader_batch,
    ]
    for mol in molecules:
        assert mol is not None
        assert mol.num_3d_conformers == 1
        assert np.allclose(mol.coordinates_3d(), np.array([[0.0, 0.0, 0.0]]))


def test_molecule_batch_read_sdf_reads_file_records(tmp_path: Path):
    sdf = """ethane
     COSMolKit      2D

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
$$$$
oxygen
     COSMolKit      2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
"""
    path = tmp_path / "mols.sdf"
    path.write_text(sdf)

    batch = cosmolkit.MoleculeBatch.read_sdf(str(path), errors="raise", n_jobs=1)

    assert len(batch) == 2
    assert batch.valid_mask == [True, True]
    first = batch[0]
    second = batch[1]
    assert first is not None
    assert second is not None
    assert first.num_atoms == 2
    assert second.num_atoms == 1


def test_molecule_batch_read_sdf_progress_bar_reads_file_records(tmp_path: Path):
    sdf = """carbon
     COSMolKit      2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
oxygen
     COSMolKit      2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
"""
    path = tmp_path / "progress.sdf"
    path.write_text(sdf)

    batch = cosmolkit.MoleculeBatch.read_sdf(
        str(path), errors="raise", progress_bar=True
    )

    assert len(batch) == 2
    assert batch.valid_mask == [True, True]


def test_sdf_dataset_supports_indexing_iteration_and_batches(tmp_path: Path):
    sdf = """carbon
     COSMolKit      2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
>  <supplier_id>
D008

$$$$
oxygen
     COSMolKit      2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
nitrogen
     COSMolKit      2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
"""
    path = tmp_path / "indexed.sdf"
    path.write_text(sdf)

    ds = cosmolkit.SdfDataset.open(str(path))

    assert len(ds) == 3
    assert ds.metadata(0).title == "carbon"
    assert ds[1].title == "oxygen"
    assert ds[-1].title == "nitrogen"
    assert ds[0].data_field("supplier_id") == "D008"
    head = ds[:2]
    assert len(head) == 2
    assert head.valid_mask == [True, True]
    masked = ds[[True, False, True]]
    assert len(masked) == 2
    assert [mol.to_smiles() for mol in require_valid_molecules(masked)] == ["C", "N"]
    selected = ds[[2, 0]]
    assert [mol.to_smiles() for mol in require_valid_molecules(selected)] == ["N", "C"]
    with pytest.raises(TypeError, match="boolean is not an integer index"):
        ds[True]
    with pytest.raises(TypeError, match="boolean is not an integer index"):
        ds[[True, 1]]
    with pytest.raises(ValueError, match="boolean mask length"):
        ds[[True, False]]
    assert [record.title for record in ds] == ["carbon", "oxygen", "nitrogen"]

    batches = list(ds.batches(size=2, errors="raise"))
    assert [len(batch) for batch in batches] == [2, 1]
    assert batches[0].valid_mask == [True, True]
    assert batches[1].valid_mask == [True]

    reader_batches = list(cosmolkit.SdfReader.open(str(path)).batches(size=2))
    assert [len(batch) for batch in reader_batches] == [2, 1]


def test_protein_from_pdb_str_projects_protein_chains():
    pdb = """\
ATOM      1  N   ALA A   1      11.104  13.207   9.900  1.00 20.00           N
ATOM      2  CA  ALA A   1      12.210  13.912  10.555  1.00 20.00           C
ATOM      3  C   ALA A   1      13.470  13.079  10.413  1.00 20.00           C
HETATM    4  O   HOH A   2      18.000  10.000   8.000  1.00 10.00           O
HETATM    5  C1  LIG B   1      18.500  11.000   8.500  1.00 10.00           C
"""
    protein = cosmolkit.Protein.from_pdb(pdb)

    assert protein.num_chains == 1
    assert protein.num_residues == 1
    assert protein.num_atoms == 3
    chain = protein[0]
    assert chain.kind == cosmolkit.ChainKind.Protein
    assert [residue.name for residue in chain.residues] == ["ALA"]
    assert [residue.kind for residue in chain.residues] == [cosmolkit.ResidueKind.AminoAcid]
    residue = chain.residues[0]
    assert residue.code == cosmolkit.ResidueCode.ALA
    assert residue.info.kind == cosmolkit.ResidueInfoKind.AA
    assert residue.info.is_amino_acid
    assert residue.one_letter_code == "A"
    assert residue.fasta_code == "A"
    assert [atom.element for atom in residue.atoms] == [
        cosmolkit.Element.N,
        cosmolkit.Element.C,
        cosmolkit.Element.C,
    ]
    assert [atom.element.symbol for atom in residue.atoms] == ["N", "C", "C"]
    assert [atom.element.atomic_number for atom in residue.atoms] == [7, 6, 6]
    assert cosmolkit.residue_code("TRY") == cosmolkit.ResidueCode.TRP
    assert cosmolkit.find_residue_info_index("h2o") == 154
    assert cosmolkit.residue_info(154).code == cosmolkit.ResidueCode.HOH
    mse = cosmolkit.find_residue_info("MSE")
    assert mse.fasta_code == "X"
    assert mse.canonical_one_letter_code == "M"
    assert mse.parent_standard_code == cosmolkit.ResidueCode.MET
    assert mse.is_modified_amino_acid
    assert not cosmolkit.find_residue_info("MET").is_modified_amino_acid
    assert cosmolkit.find_residue_info("HYP").parent_standard_code == (
        cosmolkit.ResidueCode.PRO
    )
    assert cosmolkit.find_residue_info("SEP").parent_standard_code == (
        cosmolkit.ResidueCode.SER
    )
    assert cosmolkit.expand_one_letter("m", cosmolkit.ResidueInfoKind.AA) == "MET"
    assert cosmolkit.expand_one_letter_sequence(
        "ACD(MSE)", cosmolkit.ResidueInfoKind.AA
    ) == ["ALA", "CYS", "ASP", "MSE"]
    assert cosmolkit.expand_one_letter_sequence(
        "m", cosmolkit.ResidueInfoKind.AA
    ) == ["MET"]


def test_biostructure_keeps_complete_hierarchy_before_explicit_projection():
    pdb = """\
ATOM      1  N   ALA A   1      11.104  13.207   9.900  1.00 20.00           N
ATOM      2  CA  ALA A   1      12.210  13.912  10.555  1.00 20.00           C
ATOM      3  C   ALA A   1      13.470  13.079  10.413  1.00 20.00           C
HETATM    4  O   HOH A   2      18.000  10.000   8.000  1.00 10.00           O
HETATM    5  C1  LIG B   1      18.500  11.000   8.500  1.00 10.00           C
"""
    structure = cosmolkit.BioStructure.from_pdb(pdb)

    assert len(structure) == 1
    assert structure.input_format == cosmolkit.BioCoordinateFormat.Pdb
    assert structure.num_models == 1
    assert structure.num_chains == 2
    assert structure.num_residues == 3
    assert structure.num_atoms == 5
    assert structure.num_entities == 0
    assert len(structure[0].chains) == 2
    assert [residue.name for residue in structure.residues] == [
        "ALA",
        "HOH",
        "LIG",
    ]
    assert [atom.name.as_str().strip() for atom in structure.atoms] == ["N", "CA", "C", "O", "C1"]
    assert cosmolkit.residue_code(structure.residues[0].name) == cosmolkit.ResidueCode.ALA
    assert cosmolkit.residue_code(structure.residues[1].name) == cosmolkit.ResidueCode.HOH
    assert structure.atoms[0].element == cosmolkit.Element.N
    assert structure.atoms[0].residue_id == 0
    assert structure.chains[0].source.auth_chain_id == "A"

    protein = structure.protein()
    assert protein.num_chains == 1
    assert protein.num_residues == 1
    assert protein.num_atoms == 3

    molecule = structure.to_molecule(
        sanitize=False,
        remove_hs=False,
        proximity_bonding=False,
    )
    assert molecule.num_atoms == 5


def test_protein_from_pdb_str_does_not_fail_on_supported_metal_hetatm():
    pdb = """\
ATOM      1  N   ALA A   1      11.104  13.207   9.900  1.00 20.00           N
HETATM    2 HG    HG     2      -2.213  10.563  24.265  1.00 32.73          HG
HETATM    3 CD    CD     3      -3.467  18.396  77.649  0.50 39.48          CD
"""
    protein = cosmolkit.Protein.from_pdb(pdb)

    assert protein.num_atoms == 1


def test_molecule_batch_read_sdf_file_error_modes(tmp_path: Path):
    sdf = """ok
     COSMolKit      2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
M  END
$$$$
bad
     COSMolKit      2D

bad counts
M  END
$$$$
"""
    path = tmp_path / "with_error.sdf"
    path.write_text(sdf)

    kept = cosmolkit.MoleculeBatch.read_sdf(str(path), errors="keep", n_jobs=1)
    assert len(kept) == 2
    assert kept.valid_mask == [True, False]
    assert kept.errors[0].index == 1
    assert kept.errors[0].operation == "read_sdf"

    skipped = cosmolkit.MoleculeBatch.read_sdf(str(path), errors="keep", n_jobs=1).with_valid_records()
    assert len(skipped) == 1
    assert skipped.valid_mask == [True]

    with pytest.raises(cosmolkit.BatchValidationError):
        cosmolkit.MoleculeBatch.read_sdf(str(path), errors="raise", n_jobs=1)


def test_without_hydrogens_filters_coordinate_rows_for_removed_atoms():
    sdf = """interleaved_h
  COSMolKit  3D

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    3.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  3  4  1  0
M  END
$$$$
"""
    mol_3d = cosmolkit.Molecule.from_sdf(sdf, coordinate_mode=cosmolkit.SdfCoordinateMode.Require3D)
    removed_3d = mol_3d.without_hydrogens(sanitize=False)

    assert removed_3d.num_atoms == 2
    assert np.asarray(removed_3d.coordinates_3d()).shape == (2, 3)
    assert np.allclose(removed_3d.coordinates_3d(), np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]))

    mol_2d = cosmolkit.Molecule.from_sdf(sdf, coordinate_mode=cosmolkit.SdfCoordinateMode.Require2D)
    removed_2d = mol_2d.without_hydrogens(sanitize=False)

    assert removed_2d.num_atoms == 2
    assert np.asarray(removed_2d.coordinates_2d).shape == (2, 2)
    np.testing.assert_array_equal(removed_2d.coordinates_2d, [[0.0, 0.0], [2.0, 0.0]])

    both = mol_3d.with_2d_coordinates().without_hydrogens(sanitize=False)
    assert both.num_atoms == 2
    assert np.asarray(both.coordinates_2d).shape == (2, 2)
    assert np.asarray(both.coordinates_3d()).shape == (2, 3)


def test_public_transforms_keep_coordinate_rows_aligned_with_atoms():
    base_2d = cosmolkit.Molecule.from_smiles("CCO").with_2d_coordinates()
    assert_coordinate_rows_match_atoms(base_2d)
    assert_coordinate_rows_match_atoms(base_2d.with_hydrogens())
    assert_coordinate_rows_match_atoms(base_2d.sanitize())

    benzene = cosmolkit.Molecule.from_smiles("c1ccccc1").with_2d_coordinates()
    assert_coordinate_rows_match_atoms(benzene.with_kekulized_bonds_with_params(cosmolkit.KekulizeParams(mark_atoms_bonds=False)))

    sdf = """interleaved_h
  COSMolKit  3D

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    3.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  3  4  1  0
M  END
$$$$
"""
    base_3d = cosmolkit.Molecule.from_sdf(sdf, coordinate_mode=cosmolkit.SdfCoordinateMode.Require3D)
    assert_coordinate_rows_match_atoms(base_3d)
    assert_coordinate_rows_match_atoms(base_3d.without_hydrogens(sanitize=False))

    base_both = base_3d.with_2d_coordinates()
    assert_coordinate_rows_match_atoms(base_both)
    assert_coordinate_rows_match_atoms(base_both.without_hydrogens(sanitize=False))

    batch = cosmolkit.MoleculeBatch.from_sdf_records(
        sdf, coordinate_mode="require_3d", errors="raise", n_jobs=2
    )
    batch_removed = batch.without_hydrogens(errors="raise", n_jobs=2)
    first_removed = batch_removed[0]
    assert first_removed is not None
    assert_coordinate_rows_match_atoms(first_removed)


def test_molecule_batch_processes_in_order_and_preserves_single_molecule_inputs():
    mol = cosmolkit.Molecule.from_smiles("CCO")
    batch = cosmolkit.MoleculeBatch.from_smiles_list(
        ["CCO", "c1ccccc1", "CC(=O)O"], errors="keep", n_jobs=2
    )

    prepared = batch.with_hydrogens(errors="keep", n_jobs=2).with_2d_coordinates(
        errors="keep", n_jobs=2
    )

    assert len(batch) == 3
    assert batch.valid_mask == [True, True, True]
    assert prepared.to_smiles() == ["[H]OC([H])([H])C([H])([H])[H]", "[H]c1c([H])c([H])c([H])c([H])c1[H]", "[H]OC(=O)C([H])([H])[H]"]
    assert mol.to_smiles() == "CCO"


def test_molecule_to_smiles_exposes_writer_options():
    benzene = cosmolkit.Molecule.from_smiles("c1ccccc1")
    ethanol = cosmolkit.Molecule.from_smiles("CCO")
    mapped = cosmolkit.Molecule.from_smiles("[CH3:7][OH:2]")

    assert benzene.to_smiles(kekule=True) == "C1=CC=CC=C1"
    assert ethanol.to_smiles(all_bonds_explicit=True) == "C-C-O"
    assert ethanol.to_smiles(all_hydrogens_explicit=True) == "[CH3][CH2][OH]"
    assert ethanol.to_smiles(canonical=False, rooted_at_atom=2) == "OCC"
    assert mapped.to_smiles(canonical=False) == "[CH3:7][OH:2]"
    assert mapped.to_smiles(canonical=False, ignore_atom_map_numbers=True) == "[CH3:7][OH:2]"
    assert mapped.to_smiles(ignore_atom_map_numbers=True) == "[CH3:7][OH:2]"


def test_molecule_batch_parallel_jobs_are_value_style_and_inherited():
    batch = cosmolkit.MoleculeBatch.from_smiles_list(["CCO", "CC"], errors="keep")

    configured = batch.with_parallel_jobs(2)
    prepared = configured.with_hydrogens(errors="keep").with_2d_coordinates(errors="keep")

    assert batch.parallel_jobs is None
    assert configured.parallel_jobs == 2
    assert prepared.parallel_jobs == 2
    first_smiles = prepared.to_smiles(n_jobs=1)[0]
    assert first_smiles is not None
    assert first_smiles.startswith("[H]O")
    assert configured.with_parallel_jobs(None).parallel_jobs is None
    with pytest.raises(ValueError, match="n_jobs must be >= 1"):
        batch.with_parallel_jobs(0)


def test_molecule_batch_progress_bar_is_value_style_and_overridable():
    batch = cosmolkit.MoleculeBatch.from_smiles_list(["CCO", "CC"], errors="keep")

    configured = batch.with_progress_bar(True)
    prepared = configured.with_2d_coordinates(errors="keep", progress_bar=False)

    assert batch.progress_bar is None
    assert configured.progress_bar is True
    assert prepared.progress_bar is True
    assert configured.with_progress_bar(None).progress_bar is None
    assert prepared.to_smiles(progress_bar=False) == ["CCO", "CC"]


def test_resonance_iterator_distinguishes_missing_slots_from_exhaustion():
    molecule = cosmolkit.Molecule.from_smiles("[O-]C(=O)C.[O-]C(=O)C")
    supplier = molecule.enumerate_resonance(max_structures=2)
    assert next(supplier) is None
    assert list(supplier) == [None, None]  # iter() rewinds the RDKit-style cursor.
    with pytest.raises(StopIteration):
        next(supplier)


def test_molecule_batch_to_list_indexing_and_iteration_return_molecules_or_none():
    batch = cosmolkit.MoleculeBatch.from_smiles_list(["CCO", "C1CC", "CC"], errors="keep")

    values = batch.to_list()

    assert [value.to_smiles() if value is not None else None for value in values] == [
        "CCO",
        None,
        "CC",
    ]
    first_batch = batch[0]
    assert first_batch is not None
    assert first_batch.to_smiles() == "CCO"
    last_batch = batch[-1]
    assert last_batch is not None
    assert last_batch.to_smiles() == "CC"
    assert batch[1] is None
    assert [value.to_smiles() if value is not None else None for value in batch] == [
        "CCO",
        None,
        "CC",
    ]
    with pytest.raises(IndexError):
        _ = batch[3]


def test_molecule_batch_getitem_supports_slices_masks_and_index_lists():
    batch = cosmolkit.MoleculeBatch.from_smiles_list(
        ["CCO", "C1CC", "CC", "N"],
        errors="keep",
    ).with_parallel_jobs(2)

    tail = batch[2:]
    assert isinstance(tail, cosmolkit.MoleculeBatch)
    assert tail.parallel_jobs == 2
    assert tail.to_smiles() == ["CC", "N"]

    reversed_batch = batch[::-1]
    assert [mol.to_smiles() if mol is not None else None for mol in reversed_batch] == ["N", "CC", None, "CCO"]
    with pytest.raises(cosmolkit.BatchValidationError, match="query not started") as caught:
        reversed_batch.to_smiles()
    # Native select() clones the retained error unchanged, including its source index.
    assert [error.index for error in caught.value.record_errors] == [1]
    assert reversed_batch.valid_mask == [True, True, False, True]
    assert reversed_batch.with_valid_records().to_smiles() == ["N", "CC", "CCO"]

    valid = batch[batch.valid_mask]
    assert valid.to_smiles() == ["CCO", "CC", "N"]

    selected = batch[[3, 0, -2]]
    assert selected.to_smiles() == ["N", "CCO", "CC"]

    assert len(batch[[]]) == 0
    with pytest.raises(ValueError, match="boolean mask length"):
        _ = batch[[True, False]]
    with pytest.raises(IndexError):
        _ = batch[[99]]
    with pytest.raises(TypeError):
        _ = batch[True]


def test_molecule_batch_dg_bounds_matrix_requires_filtering_and_preserves_values():
    batch = cosmolkit.MoleculeBatch.from_smiles_list(["CCO", "C1CC", "CC"], errors="keep")

    with pytest.raises(cosmolkit.BatchValidationError, match="query not started") as caught:
        batch.dg_bounds_matrix(n_jobs=2)
    assert [error.index for error in caught.value.record_errors] == [1]
    matrices = batch.with_valid_records().dg_bounds_matrix(n_jobs=2)

    assert type(matrices) is list and len(matrices) == 2
    assert batch.valid_mask == [True, False, True]
    for index, smiles, size in [(0, "CCO", 3), (1, "CC", 2)]:
        matrix = matrices[index]
        assert type(matrix) is list and len(matrix) == size
        assert all(type(row) is list and len(row) == size for row in matrix)
        assert all(type(value) is float for row in matrix for value in row)
        expected = cosmolkit.Molecule.from_smiles(smiles).dg_bounds_matrix()
        assert isinstance(expected, np.ndarray)
        assert expected.shape == (size, size) and expected.dtype == np.float64
        assert b"".join(struct.pack("=d", value) for row in matrix for value in row) == expected.tobytes()


def test_molecule_batch_keeps_errors_and_filters_valid_records(tmp_path: Path):
    batch = cosmolkit.MoleculeBatch.from_smiles_list(["CCO", "C1CC"], errors="keep", n_jobs=2)

    assert len(batch) == 2
    assert batch.valid_mask == [True, False]
    assert batch.invalid_mask == [False, True]
    assert batch.valid_count == 1
    assert batch.invalid_count == 1
    assert batch.errors[0].index == 1
    assert batch.with_valid_records().to_smiles() == ["CCO"]

    report = batch.with_2d_coordinates(errors="keep", n_jobs=2).write_sdf(
        str(tmp_path / "valid.sdf"), errors="keep", n_jobs=2
    )
    assert report.success == 1
    assert report.failed == 1
    assert len(report.errors) == 1
    assert report.errors[0].index == 1
    assert (tmp_path / "valid.sdf").exists()


def test_molecule_batch_exports_use_custom_filenames(tmp_path: Path):
    batch = (
        cosmolkit.MoleculeBatch.from_smiles_list(["CCO", "C1CC", "CC"], errors="keep")
        .with_parallel_jobs(2)
        .with_2d_coordinates(errors="keep")
    )

    image_report = batch.write_images(
        str(tmp_path / "images"),
        format="svg",
        errors="keep",
        n_jobs=2,
        progress_bar=False,
        filenames=["ethanol", "bad.svg", None],
    )
    assert image_report.success == 2
    assert (tmp_path / "images" / "ethanol.svg").exists()
    assert (tmp_path / "images" / "mol_2.svg").exists()

    sdf_report = batch.write_sdf_files(
        str(tmp_path / "sdf"),
        format="v2000",
        errors="keep",
        filenames=["ethanol", "bad.sdf", None],
    )
    assert sdf_report.success == 2
    assert (tmp_path / "sdf" / "ethanol.sdf").exists()
    assert (tmp_path / "sdf" / "mol_2.sdf").exists()

    with pytest.raises(cosmolkit.BatchValidationError, match="invalid filename"):
        batch.write_images(str(tmp_path / "bad"), format="svg", filenames=["../x", None, None])


def test_molecule_batch_parallel_smiles_writer_options():
    batch = cosmolkit.MoleculeBatch.from_smiles_list(
        ["[*:1]C", "[13CH3:7][C@H](F)Cl"],
        errors="keep",
        n_jobs=2,
    )

    assert batch.to_smiles(n_jobs=2) == ["C[*:1]", "F[C@H](Cl)[13CH3:7]"]
    assert batch.to_smiles(canonical=False, n_jobs=2) == [
        "[*:1]C",
        "[13CH3:7][C@H](F)Cl",
    ]
    assert batch.to_smiles(
        canonical=False, ignore_atom_map_numbers=True, n_jobs=2
    ) == [
        "[*:1]C",
        "[13CH3:7][C@H](F)Cl",
    ]
    assert batch.to_smiles(ignore_atom_map_numbers=True, n_jobs=2) == [
        "[*:1]C",
        "[13CH3:7][C@H](F)Cl",
    ]
    assert batch.to_smiles(all_bonds_explicit=True, n_jobs=2)[0] == "C-[*:1]"
    assert batch.to_smiles(rooted_at_atom=0, n_jobs=2) == [
        "[*:1]C",
        "[13CH3:7][C@H](F)Cl",
    ]
    first_valid = batch.with_valid_records()[0]
    assert first_valid is not None
    assert first_valid.to_smiles(rooted_at_atom=0) == "[*:1]C"


def test_molecule_batch_raise_aggregates_errors():
    with pytest.raises(cosmolkit.BatchValidationError) as excinfo:
        cosmolkit.MoleculeBatch.from_smiles_list(["C1CC", "N1"], errors="raise", n_jobs=2)

    assert "batch validation failed" in str(excinfo.value)
    errors = excinfo.value.record_errors
    assert [error.operation for error in errors] == [
        "batch.from_smiles_list",
        "batch.from_smiles_list",
    ]
    assert all(error.message for error in errors)


def test_batch_errors_expose_intenum_types_and_mode_enum_is_accepted():
    batch = cosmolkit.MoleculeBatch.from_smiles_list(
        ["CCO", "C1CC"],
        errors=cosmolkit.BatchErrorMode.KEEP,
        n_jobs=2,
    )

    errors = batch.errors
    assert len(errors) == 1
    assert errors[0].operation == "batch.from_smiles_list"
    assert errors[0].message == "SMILES parsing failed: unclosed ring index 1"
    assert {"index": errors[0].index, "operation": errors[0].operation, "message": errors[0].message} == {
        "index": 1,
        "operation": "batch.from_smiles_list",
        "message": errors[0].message,
    }
    assert cosmolkit.BatchErrorMode.names["KEEP"] == cosmolkit.BatchErrorMode.KEEP

    filtered = batch.with_valid_records().with_2d_coordinates(errors=cosmolkit.BatchErrorMode.KEEP)
    assert len(filtered) == 1
