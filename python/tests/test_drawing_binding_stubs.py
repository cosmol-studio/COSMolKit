"""Inspect actual generated selected declarations and native signatures."""

import ast
import inspect
from pathlib import Path
from typing import cast

import cosmolkit


STUB = Path(__file__).resolve().parents[1] / "artifacts/smoke/package/cosmolkit/__init__.pyi"


def declarations() -> dict[str, ast.ClassDef]:
    return {node.name: node for node in ast.parse(STUB.read_text()).body if isinstance(node, ast.ClassDef)}


def required_expression(node: ast.expr | None) -> ast.expr:
    assert node is not None
    return node


def declared_fields(cls: ast.ClassDef) -> dict[str, str]:
    fields: dict[str, str] = {}
    for node in cls.body:
        if isinstance(node, ast.AnnAssign):
            assert isinstance(node.target, ast.Name)
            fields[node.target.id] = ast.unparse(node.annotation)
        elif isinstance(node, ast.FunctionDef) and any(ast.unparse(d) == "builtins.property" for d in node.decorator_list):
            fields[node.name] = ast.unparse(required_expression(node.returns))
    return fields


def test_selected_stub_classes_and_methods():
    classes = declarations()
    expected_classes = {"Molecule", "Coordinate2DParams", "DrawingError", "DrawingWriteError", "OperationError", "SmilesParseParams", "SmilesWriteParams", "SmilesError", "SmilesWriteError", "MorganReadError", "FingerprintError", "Fingerprint", "SparseBitFingerprint", "SparseCountFingerprint", "SparseCountFingerprint32", "MorganGeneratorParams", "FingerprintAdditionalOutput", "Element", "ElementInfo", "DescriptorReadError", "DescriptorError"}
    # This focused regression does not forbid other registered domains.
    # The generator checks the complete enabled registry against the stub.
    assert expected_classes <= classes.keys()
    methods = {}
    for node in classes["Molecule"].body:
        if isinstance(node, ast.FunctionDef):
            methods.setdefault(node.name, node)
    expected = {"from_smiles": "Molecule", "num_atoms": "int", "num_bonds": "int",
                "to_smiles": "str", "coordinates_2d": "numpy.ndarray[tuple[int, int], numpy.dtype[numpy.float64]] | None",
                "has_2d_coordinates": "bool", "add_2d_coordinates_": "None",
                "add_2d_coordinates_with_params_": "None", "with_2d_coordinates": "Molecule", "with_2d_coordinates_with_params": "Molecule",
                "to_svg": "str", "to_png": "bytes", "write_svg": "None", "write_png": "None"}
    expected.update({"new": "Molecule", "from_smiles_with_params": "Molecule", "to_smiles_with_params": "str",
        "fingerprint_morgan": "Fingerprint", "fingerprint_morgan_sparse": "SparseBitFingerprint",
        "fingerprint_morgan_count": "SparseCountFingerprint32", "fingerprint_morgan_sparse_count": "SparseCountFingerprint"})
    expected.update({'hall_kier_alpha': 'float', 'hall_kier_alpha_with_contributions': 'tuple[float, list[float]]', 'kappa_1': 'float', 'kappa_2': 'float', 'kappa_3': 'float', 'phi': 'float', 'mqns': 'list[int]', 'chi_0_v': 'float', 'chi_1_v': 'float', 'chi_2_v': 'float', 'chi_3_v': 'float', 'chi_4_v': 'float', 'chi_n_v': 'float', 'chi_0_n': 'float', 'chi_1_n': 'float', 'chi_2_n': 'float', 'chi_3_n': 'float', 'chi_4_n': 'float', 'chi_n_n': 'float'})
    assert expected.keys() <= methods.keys()
    for name, result in expected.items():
        assert ast.unparse(required_expression(methods[name].returns)) == result
    for name in ("to_svg", "to_png", "write_svg", "write_png"):
        args = methods[name].args
        assert [ast.literal_eval(value) for value in args.defaults] == [300, 300]
        assert not args.kw_defaults
        names = [a.arg for a in args.posonlyargs + args.args]
        assert names == (["self", "path", "width", "height"] if name.startswith("write_") else ["self", "width", "height"])
        assert [ast.unparse(required_expression(a.annotation)) for a in args.args[-2:]] == ["SupportsIndex", "SupportsIndex"]
        # Inspect the actual native descriptor, erasing only reflection's Any
        # result to object; assertions still compare the observed signature.
        descriptor = cast(object, getattr(cosmolkit.Molecule, name))
        assert callable(descriptor)
        runtime = inspect.signature(descriptor)
        assert list(runtime.parameters) == names
        assert runtime.parameters["width"].default == 300
        assert runtime.parameters["height"].default == 300
        assert runtime.parameters["self"].default is inspect.Parameter.empty
        if name.startswith("write_"):
            assert runtime.parameters["path"].default is inspect.Parameter.empty
    assert "builtins.property" in [ast.unparse(d) for d in methods["has_2d_coordinates"].decorator_list]
    inspect.signature(cosmolkit.Molecule.add_2d_coordinates_).bind(object())
    inplace = methods["add_2d_coordinates_with_params_"]
    assert [a.arg for a in inplace.args.posonlyargs + inplace.args.args] == ["self", "params"]
    assert ast.unparse(required_expression(inplace.args.args[0].annotation)) == "Coordinate2DParams"
    configured = methods["with_2d_coordinates_with_params"]
    assert [a.arg for a in configured.args.posonlyargs + configured.args.args] == ["self", "params"]
    assert ast.unparse(required_expression(configured.args.args[0].annotation)) == "Coordinate2DParams"


# Configuration fields, constructors and writable stub properties are checked
# against the canonical schema by registry_check.py; no second field inventory.


def test_generated_exception_and_profile_declarations():
    classes = declarations()
    for name in ("DrawingError", "OperationError"):
        assert [ast.unparse(base) for base in classes[name].bases] == ["ValueError"]
        fields = declared_fields(classes[name])
        assert fields["domain"] == "str"
        assert fields["variant"] == name + "Kind"
    assert [ast.unparse(base) for base in classes["DrawingWriteError"].bases] == ["ValueError"]
    fields = set(declared_fields(classes["DrawingError"]))
    assert {"domain", "variant", "width", "height", "field", "actual", "expected", "row", "reason"} <= fields
    assert issubclass(cosmolkit.DrawingError, ValueError)
    assert issubclass(cosmolkit.OperationError, ValueError)


def test_generated_drawing_write_error_projection():
    cls = declarations()["DrawingWriteError"]
    assert [ast.unparse(base) for base in cls.bases] == ["ValueError"]
    fields = declared_fields(cls)
    assert fields["domain"] == "str"
    assert fields["variant"] == "DrawingWriteErrorKind"
    assert fields["path"] == "Path | None"
    assert fields["source"] == "DrawingError | IoError | None"
    assert issubclass(cosmolkit.DrawingWriteError, ValueError)
