"""Bounded native preparation. Rust owns task/profile selection and cache keys."""
import concurrent.futures as futures
from collections import deque
from collections.abc import Iterable, Iterator, Mapping, Sequence
import ctypes
import hashlib
import itertools
import json
import multiprocessing
import os
from pathlib import Path
import struct
import sys
import tempfile
import time
from typing import TypeAlias
import zlib

# One reference identity owns the backend selection; set it before NumPy loads.
REFERENCE_MANIFEST = json.loads(
    (Path(__file__).resolve().parents[2] / "testdata/reference/rdkit.json").read_text()
)
NUMERICAL_BACKEND = REFERENCE_MANIFEST["numerical_backend"]
os.environ["OPENBLAS_CORETYPE"] = NUMERICAL_BACKEND["core"]
os.environ["NPY_DISABLE_CPU_FEATURES"] = ",".join(NUMERICAL_BACKEND["numpy_dispatch"]["disabled"])
# Prevent native numerical libraries from multiplying the chosen process count.
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = str(NUMERICAL_BACKEND["threads"])
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdCIPLabeler
from rdkit.Chem import inchi, rdinchi
from fingerprints import UInt, morgan, pair_fingerprint, path_fingerprint
from isolate import isolated
from descriptors import descriptor
from chemistry import TASKS as CHEMISTRY_TASKS, StandardizationAtomFailure, parse as parse_chemistry, chemistry
from search_tautomer import search,tautomer
from geometry import TASKS as GEOMETRY_TASKS, geometry
import bio
import special

RDLogger.DisableLog("rdApp.*")
MAX_FRAME = 128 * 1024 * 1024
JsonValue: TypeAlias = str | int | float | bool | None | list["JsonValue"] | dict[str, "JsonValue"]
Profile: TypeAlias = Mapping[str, JsonValue]
MAX_RECORD = MAX_FRAME - 4


def verify_numerical_backend():
    """Reject a different loaded backend, including NumPy imported too early."""
    import numpy

    features = numpy._core._multiarray_umath.__cpu_features__
    if not features.get("AVX2") or not features.get("FMA3"):
        raise RuntimeError("Haswell reference generation requires AVX2 and FMA")
    libraries = list((Path(numpy.__file__).parent.parent / "numpy.libs").glob("*openblas*"))
    if len(libraries) != 1:
        raise RuntimeError("need the locked NumPy wheel with one bundled OpenBLAS library")
    library = ctypes.CDLL(str(libraries[0]))
    def read(name, result_type):
        function = getattr(library, f"scipy_openblas_get_{name}64_")
        function.restype = result_type
        return function()
    actual = {
        "numpy": numpy.__version__,
        "numpy_dispatch": {
            "baseline": numpy._core._multiarray_umath.__cpu_baseline__,
            "enabled": [name for name in numpy._core._multiarray_umath.__cpu_dispatch__ if features[name]],
            "disabled": [name for name in numpy._core._multiarray_umath.__cpu_dispatch__ if not features[name]],
        },
        "openblas": read("config", ctypes.c_char_p).decode().split()[1],
        "core": read("corename", ctypes.c_char_p).decode(),
        "threads": read("num_threads", ctypes.c_int),
        "library_sha256": hashlib.sha256(libraries[0].read_bytes()).hexdigest(),
    }
    if actual != NUMERICAL_BACKEND:
        raise RuntimeError(f"reference numerical backend mismatch: expected {NUMERICAL_BACKEND}, loaded {actual}")
    return actual


def encode(value):
    if value is None:
        return b"\0"
    if isinstance(value, bool):
        return bytes((1, int(value)))
    if isinstance(value, UInt):
        return b"\3" + struct.pack("<Q", value)
    if isinstance(value, int):
        return b"\2" + struct.pack("<q", value)
    if isinstance(value, float):
        return b"\4" + struct.pack("<d", value)
    if isinstance(value, str):
        raw = value.encode("utf-8")
        return b"\5" + struct.pack("<I", len(raw)) + raw
    if isinstance(value, bytes):
        return b"\6" + struct.pack("<I", len(value)) + value
    if isinstance(value, (list, tuple)):
        return b"\7" + struct.pack("<I", len(value)) + b"".join(encode(item) for item in value)
    raise TypeError(f"unregistered reference output type {type(value)}")


class InchiGenerationRejected(Exception):
    def __init__(self, code):
        self.code = code
        super().__init__(f"InChI generation rejected with engine status {code}")


def inchi_identifier(mol, options=""):
    identifier = inchi.MolToInchi(mol, options=options)
    if not identifier:
        # inchi.py::MolToInchi appends /AuxNone before MolToInchiAndAuxInfo.
        # Its default treatWarningAsError=False logs errors but returns empty text.
        native_options = options
        if "AuxNone" not in native_options:
            native_options += " /AuxNone" if native_options else "/AuxNone"
        raw, code, _message, _log, _aux = rdinchi.MolToInchi(mol, native_options)
        # inchi_api.h: inchi_Ret_ERROR=2, inchi_Ret_FATAL=3.
        if not raw and code in (2, 3):
            raise InchiGenerationRejected(code)
        raise ValueError("empty InChI without a confirmed engine rejection")
    return identifier


def native(mol, task, profile):
    if task == "inchi_write":
        return inchi_identifier(mol, profile["options"])
    if task == "inchi_key":
        identifier = inchi_identifier(mol, profile["options"])
        return [inchi.MolToInchiKey(mol, options=profile["options"]),
                inchi.InchiToInchiKey(identifier)]
    if task == "inchi_roundtrip":
        from chemistry import state
        identifier = inchi_identifier(mol)
        parsed = inchi.MolFromInchi(identifier, sanitize=profile["read_sanitize"],
                                    removeHs=profile["read_remove_hs"])
        if parsed is None:
            raise ValueError("MolFromInchi returned no molecule")
        return [identifier, state(parsed)]
    if task in GEOMETRY_TASKS: return geometry(mol,task,profile)
    if task=="substructure": return search(mol,profile)
    if task=="tautomer": return tautomer(mol,profile)
    if task in CHEMISTRY_TASKS:
        return chemistry(mol,task,profile)
    if task == "fingerprint_morgan":
        return morgan(mol, profile)
    if task in ("fingerprint_atom_pair", "fingerprint_torsion"):
        return pair_fingerprint(mol, task, profile)
    if task.startswith("fingerprint_"):
        return path_fingerprint(mol, task, profile)
    if task == "smiles_write":
        params = Chem.SmilesWriteParams()
        for public, native in (
            ("isomeric_smiles", "doIsomericSmiles"), ("kekule", "doKekule"),
            ("canonical", "canonical"), ("clean_stereo", "cleanStereo"),
            ("all_bonds_explicit", "allBondsExplicit"), ("all_hydrogens_explicit", "allHsExplicit"),
            ("include_dative_bonds", "includeDativeBonds"), ("ignore_atom_map_numbers", "ignoreAtomMapNumbers"),
        ):
            setattr(params, native, profile[public])
        params.rootedAtAtom = {"default": -1, "first": 0, "last": max(0, mol.GetNumAtoms() - 1)}[profile["root"]]
        return Chem.MolToSmiles(mol, params).encode("utf-8")
    if task == "valence":
        if profile["recalculate"]:
            mol.UpdatePropertyCache(strict=True)
        return [[atom.GetDegree(), atom.GetValence(Chem.ValenceType.EXPLICIT),
                 atom.GetNumImplicitHs(), atom.GetTotalNumHs(), atom.GetTotalValence()]
                for atom in mol.GetAtoms()]
    if task == "cip":
        labeled = Chem.Mol(mol)
        selection = profile["selection"]
        atoms = None if selection == "all" else []
        bonds = None if selection == "all" else []
        if selection == "first_tagged_atom":
            atoms = [a.GetIdx() for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED][:1]
        if selection == "first_stereo_bond":
            bonds = [b.GetIdx() for b in mol.GetBonds() if b.GetStereo() not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)][:1]
        rdCIPLabeler.AssignCIPLabels(labeled, atoms, bonds, profile["max_recursive_iterations"])
        return [[item.GetProp("_CIPCode") if item.HasProp("_CIPCode") else None
                 for item in items] for items in (labeled.GetAtoms(), labeled.GetBonds())]
    return descriptor(mol,task,profile)


def iter_outcomes(
    task: str, profiles: Sequence[Profile], smiles: Iterable[str]
) -> Iterator[list[bytes]]:
    if task != "sa_score_legacy":
        yield from _iter_outcomes(task, profiles, smiles)
        return

    # The same executor can prepare other tasks after this profile.
    original = Chem.GetUseLegacyStereoPerception()
    Chem.SetUseLegacyStereoPerception(True)
    try:
        yield from _iter_outcomes(task, profiles, smiles)
    finally:
        Chem.SetUseLegacyStereoPerception(original)


def _iter_outcomes(
    task: str, profiles: Sequence[Profile], smiles: Iterable[str]
) -> Iterator[list[bytes]]:
    for text in smiles:
        if task == "ccd_cases" or task in bio.CCD_TASKS:
            case = json.loads(text)
            projection = case["case"] if task == "ccd_cases" else task
            outcomes = []
            for profile in profiles:
                status, data = bio.ccd_observe(projection, case, profile)
                outcomes.append(bytes((status,)) + encode(data))
            yield outcomes
            continue
        if task in special.TASKS:
            try:
                result = special.observe(task, text)
                # A complete MCS timeout is observable but not a successful comparison.
                status = 3 if task.startswith("mcs_") and result == [False] else 0
                if task == "tetrahedral_geometry" and result[0] == "embedding_failed":
                    status = 2  # No reference geometry: undefined, never a match.
                value = b"\1" + encode("parse_rejected") if result is None else bytes((status,)) + encode(result)
            except special.ChargeValenceFailure as error:
                value = b"\1" + encode(error.outcome)
            except Exception as error:
                value = b"\5" + encode(f"{type(error).__name__}: {error}")
            yield [value for _ in profiles]
            continue
        if task == "bio_pdb_output":
            structure = bio.parse(text)
            yield [b"\0" + encode(bio.pdb(structure, profile)) for profile in profiles]
            continue
        mol = None if task in CHEMISTRY_TASKS else Chem.MolFromSmiles(text)
        retained = None
        if task not in CHEMISTRY_TASKS and any(p.get("remove_hs") is False for p in profiles):
            params=Chem.SmilesParserParams()
            params.removeHs=False
            retained=Chem.MolFromSmiles(text,params)
        row = []
        for profile in profiles:
            if task in CHEMISTRY_TASKS:
                mol = parse_chemistry(text,task,profile)
            selected=retained if task not in CHEMISTRY_TASKS and profile.get("remove_hs") is False else mol
            if task in ("coordinates_2d", "wedged_bonds") and profile["graph"] == "query":
                selected = Chem.MolFromSmarts(text)
            if selected is None:
                output = b"\1" + encode("parse_rejected")
            else:
                try:
                    output = b"\0" + encode(native(selected, task, profile))
                except StandardizationAtomFailure as error:
                    output = b"\1" + encode(error.outcome)
                except InchiGenerationRejected as error:
                    output = b"\1" + encode(["InchiGenerationRejected", error.code])
                except Exception as error:
                    # Never classify arbitrary exceptions as matching chemistry errors.
                    output = b"\5" + encode(f"{type(error).__name__}: {error}")
            row.append(output)
        yield row


def evaluate_rows(task, profiles, smiles):
    return list(iter_outcomes(task, profiles, smiles))


def compress_frame(raw, count):
    compressed = zlib.compress(raw, 1)
    if len(compressed) > MAX_FRAME:
        raise RuntimeError("compressed reference exceeds frame budget")
    return (struct.pack("<III", len(compressed), len(raw), count)
            + hashlib.sha256(compressed).digest() + compressed)


def calculate(job: tuple[str, list[dict], list[str], str]) -> tuple[int, str]:
    task, profiles, smiles, folder = job
    if task in ("ccd_cases", "ccd_molecule", "ccd_molecule_sanitized"):
        # Import once per worker before forking isolated reader calls.
        from pdbeccdutils.core import ccd_reader  # noqa: F401
    if task in ("fingerprint_layered", "inchi_write", "inchi_key", "inchi_roundtrip",
                "decompose_r_brics", "decompose_brics", "ccd_cases",
                "ccd_molecule", "ccd_molecule_sanitized"):
        outcomes = isolated(evaluate_rows, task, profiles, smiles)
    else:
        outcomes = iter_outcomes(task, profiles, smiles)
    raw = bytearray()
    frames, count = 0, 0
    # Keep pending results on disk, not in IPC queues or parent RAM. Each
    # worker retains only its current record/frame regardless of job length.
    with tempfile.NamedTemporaryFile(dir=folder, prefix="worker-", delete=False) as output:
        for index, values in enumerate(outcomes):
            row = bytearray(struct.pack("<I", len(profiles)))
            for value in values:
                row.extend(struct.pack("<I", len(value)))
                row.extend(value)
            if len(row) > MAX_RECORD:
                raise RuntimeError(f"{task} input {index}: reference row {len(row)} bytes exceeds {MAX_RECORD}; input={smiles[index]!r}")
            if len(raw) + len(row) + 4 > MAX_FRAME:
                output.write(compress_frame(raw,count))
                frames += 1
                raw.clear()
                count = 0
            raw.extend(struct.pack("<I", len(row)))
            raw.extend(row)
            count += 1
        if count:
            output.write(compress_frame(raw,count))
            frames += 1
    return frames, output.name


def inputs(request, structured):
    with Path(request["corpus"]).open(encoding="utf-8") as stream:
        rows = (line.strip() for line in stream)
        rows = ((line if structured else line.split()[0]) for line in rows if line and not line.startswith("#"))
        end = None if request["limit"] is None else request["offset"] + request["limit"]
        yield from itertools.islice(rows, request["offset"], end)


def generate(pool, request, task):
    request = dict(request, **{key:task[key] for key in ("corpus", "offset", "limit")})
    identity, folder = task["identity"], Path(task["folder"])
    name, profiles = identity["task"], identity["profiles"]
    if name == "ccd_cases" or name in bio.CCD_TASKS:
        for profile in profiles:
            bio.verify_ccd_profile(profile)
    if identity["rdkit"] != request["rdkit"]:
        raise ValueError("reference identity does not match the pinned RDKit Python version")
    numerical_contract = "numerical:" + json.dumps(NUMERICAL_BACKEND, sort_keys=True, separators=(",", ":"))
    if not (identity.get("reference_contract") or "").endswith(numerical_contract):
        raise ValueError("reference identity does not include the pinned numerical backend")
    input_format = task["input_format"]
    if input_format not in ("smiles_token", "jsonl"):
        raise ValueError(f"unknown corpus format: {input_format}")
    structured = input_format == "jsonl"
    folder.mkdir(parents=True, exist_ok=True)
    rows = iter(inputs(request, structured))
    pending = deque()
    # Small selections still feed every worker; large selections amortize IPC.
    chunk = min(64, max(1, (identity["records"] + request["threads"] * 4 - 1)
                           // (request["threads"] * 4)))
    input_digest = hashlib.sha256(struct.pack("<Q", request["offset"]))
    # Results are bounded by jobs in flight, not by corpus length.
    def submit():
        batch = list(itertools.islice(rows, chunk))
        if batch:
            for text in batch:
                encoded = text.encode("utf-8")
                input_digest.update(struct.pack("<Q", len(encoded)))
                input_digest.update(encoded)
            if (structured and name not in special.TASKS and name != "bio_pdb_output"
                    and name not in bio.CCD_TASKS):
                decoded = [json.loads(line) for line in batch]
                if any(not isinstance(row, dict) or set(row) != {"smiles"}
                       or not isinstance(row["smiles"], str) for row in decoded):
                    raise ValueError('molecular JSONL input requires one "smiles" string')
                batch = [row["smiles"] for row in decoded]
            pending.append((len(batch), pool.submit(calculate, (name, profiles, batch, str(folder)))))
    for _ in range(request["threads"] * 2):
        submit()
    started, updated = time.monotonic(), 0.0
    frames, count, byte_count = 0, 0, 8
    digest = hashlib.sha256(b"CKREF001")
    temporary = tempfile.NamedTemporaryFile(dir=folder, prefix="incomplete-", delete=False)
    try:
        with temporary as output:
            output.write(b"CKREF001")
            while pending:
                size, future = pending.popleft()
                frame_count, worker_file = future.result()
                with open(worker_file, "rb") as stream:
                    while frame := stream.read(1024 * 1024):
                        output.write(frame)
                        digest.update(frame)
                        byte_count += len(frame)
                os.unlink(worker_file)
                frames += frame_count
                count += size
                submit()
                now = time.monotonic()
                if now - updated >= 0.2 or count == identity["records"]:
                    width = 24
                    bars = width * count // identity["records"]
                    print(f"\r{name} [{'=' * bars}{' ' * (width - bars)}] {count}/{identity['records']} ({now - started:.1f}s)", end="", file=sys.stderr, flush=True)
                    updated = now
            output.flush()
            os.fsync(output.fileno())
        print(file=sys.stderr)
        if count != identity["records"] or input_digest.hexdigest() != identity["input_sha256"]:
            raise RuntimeError("corpus changed during preparation")
        # Publish data first; a manifest only exists for a complete generation.
        os.replace(temporary.name, folder / "reference.bin")
        manifest = {"format": 1, "identity": identity, "frames": frames,
                    "bytes": byte_count, "sha256": digest.hexdigest()}
        with tempfile.NamedTemporaryFile(mode="w", dir=folder, prefix="manifest-", delete=False) as output:
            json.dump(manifest, output, separators=(",", ":"), ensure_ascii=False)
            output.flush()
            os.fsync(output.fileno())
        os.replace(output.name, folder / "manifest.json")
    except BaseException:
        # Leave the partial file as evidence; it cannot be mistaken for a cache hit.
        print(f"\nIncomplete reference retained: {temporary.name}", file=sys.stderr)
        raise


def main():
    request = json.load(sys.stdin)
    if rdBase.rdkitVersion != request["rdkit"]:
        raise RuntimeError(f"need RDKit {request['rdkit']}, found {rdBase.rdkitVersion}")
    if request.get("numerical_backend") != NUMERICAL_BACKEND:
        raise RuntimeError("preparation request does not match the pinned numerical backend")
    actual = verify_numerical_backend()
    print(f"Reference numerical backend: {json.dumps(actual, sort_keys=True)}", file=sys.stderr, flush=True)
    context = multiprocessing.get_context("fork" if sys.platform.startswith("linux") else "spawn")
    with futures.ProcessPoolExecutor(max_workers=request["threads"], mp_context=context,
                                    initializer=verify_numerical_backend) as pool:
        for index, task in enumerate(request["tasks"], 1):
            print(f"Task {index}/{len(request['tasks'])}: {task['identity']['task']} ({request['threads']} processes)", file=sys.stderr, flush=True)
            generate(pool, request, task)


if __name__ == "__main__":
    main()
