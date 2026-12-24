"""Fixed input adapters call native public APIs directly; no old runner imports."""
import json
import tempfile
from collections.abc import Sequence
from pathlib import Path
from typing import Literal, NotRequired, TypeAlias, TypedDict
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS
from rdkit.Chem.MolStandardize import rdMolStandardize as standardize
import bio
import search_tautomer
from chemistry import JsonValue, charge_state, state

TASKS = {"coordgen_upstream", "pains_upstream", "tetrahedral_geometry", "structure_tags", "tautomer_focused", "tautomer_long_conjugated", "mmff_builtin",
         "fragment_policy_cases", "ccd_cases", "bio_assembly",
         "charge_policy_cases", "resonance_supplier",
         "forcefield_properties", "mcs_upstream", "mcs_jnk1", "bio_mmcif_switches", "conformer_fixed19", "conformer_library", "molalign_focused", "forcefield_optimizers"}

ReferenceValue: TypeAlias = (
    str | int | float | bool | None | bytes | list["ReferenceValue"] | dict[str, "ReferenceValue"]
)


class _FragmentPolicyMoleculeInput(TypedDict):
    format: Literal["smiles", "mol"]
    text: str
    sanitize: bool
    remove_hs: bool


class _ChargePolicyBase(_FragmentPolicyMoleculeInput):
    case: str
    in_place: bool


class _ReionizerInput(_ChargePolicyBase):
    method: Literal["reionize"]


class _UnchargerInput(_ChargePolicyBase):
    method: Literal["uncharge"]
    canonical_order: bool
    force: bool
    protonation_only: bool


_ChargePolicyInput: TypeAlias = _ReionizerInput | _UnchargerInput


def structure_tags(row):
    import struct
    from geometry import conformers

    def set_property(obj, key, value):
        if isinstance(value, bool): obj.SetBoolProp(key, value)
        elif isinstance(value, str): obj.SetProp(key, value)
        elif key == "_chiralPermutation": obj.SetUnsignedProp(key, value)
        elif isinstance(value, int): obj.SetIntProp(key, value)
        else: obj.SetDoubleProp(key, value)

    def properties(obj):
        return [[k.encode(), v] for k, v in sorted(obj.GetPropsAsDict(includePrivate=True, includeComputed=False, autoConvertStrings=False).items())]

    def snapshot(m):
        atoms = [[a.GetAtomicNum(), a.GetFormalCharge(), a.GetNumExplicitHs(), a.GetNumImplicitHs(),
                  int(a.GetChiralTag()), properties(a)] for a in m.GetAtoms()]
        bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondType()), int(b.GetBondDir()),
                  properties(b)] for b in m.GetBonds()]
        return [atoms, bonds, conformers(m), properties(m)]

    m = Chem.RWMol()
    for r in row["atoms"]:
        a = Chem.Atom(r["atomic_number"])
        a.SetFormalCharge(r.get("formal_charge", 0))
        a.SetNumExplicitHs(r.get("explicit_hydrogens", 0))
        a.SetChiralTag(getattr(Chem.ChiralType, r.get("chiral_tag", "CHI_UNSPECIFIED")))
        if r.get("chiral_permutation") is not None: a.SetUnsignedProp("_chiralPermutation", r["chiral_permutation"])
        for k, v in r.get("props", {}).items(): set_property(a, k, v)
        m.AddAtom(a)
    for r in row["bonds"]:
        m.AddBond(r["begin"], r["end"], getattr(Chem.BondType, r.get("type", "SINGLE")))
        b = m.GetBondWithIdx(m.GetNumBonds()-1)
        b.SetBondDir(getattr(Chem.BondDir, r.get("direction", "NONE")))
        if r.get("unknown_stereo") is not None: b.SetIntProp("_UnknownStereo", r["unknown_stereo"])
        for k, v in r.get("props", {}).items(): set_property(b, k, v)
    for r in row["conformers"]:
        c = Chem.Conformer(m.GetNumAtoms())
        c.SetId(r["id"])
        c.Set3D(r["is_3d"])
        for i, bits in enumerate(r["coordinate_bits"]):
            c.SetAtomPosition(i, [struct.unpack("<d", struct.pack("<Q", v))[0] for v in bits])
        m.AddConformer(c, assignId=False)
    for k, v in row["molecule_props"].items(): set_property(m, k, v)
    m.UpdatePropertyCache(strict=False)
    before = snapshot(m)
    previous = Chem.GetAllowNontetrahedralChirality()
    environment = row["environment"]
    Chem.SetAllowNontetrahedralChirality(environment["mode"] == "unset" or environment["value"] != "0")
    try:
        try:
            Chem.AssignAtomChiralTagsFromStructure(m, confId=row["conf_id"], replaceExistingTags=row["replace_existing_tags"])
            status = True
        except ValueError as e:
            if str(e) != "Bad Conformer Id": raise
            status = ["conformer_not_found", row["conf_id"]]
            return [status, before, None]
        except RuntimeError as e:
            if str(e) != "Cannot normalize a zero length vector": raise
            return [["zero_length_vector"], before, None]
        return [status, before, snapshot(m)]
    finally:
        Chem.SetAllowNontetrahedralChirality(previous)


def optimizer(row):
    from geometry import conformers
    m = Chem.MolFromSmiles(row["single_cxsmiles"])
    mmff = row["case"]["forcefield"] == "mmff"
    def field(mol):
        if mmff:
            return AllChem.MMFFGetMoleculeForceField(mol, AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94"), nonBondedThresh=100.0, confId=0, ignoreInterfragInteractions=True)
        return AllChem.UFFGetMoleculeForceField(mol, vdwThresh=100.0, confId=0, ignoreInterfragInteractions=True)
    initial_m = Chem.Mol(m)
    f = field(initial_m)
    f.Initialize()
    f.Minimize(maxIts=0)
    initial = [float(f.CalcEnergy()), list(f.CalcGrad()), conformers(m)]
    single_m = Chem.Mol(m)
    f = field(single_m)
    f.Initialize()
    status = f.Minimize(maxIts=2)
    single = [status, float(f.CalcEnergy()), conformers(single_m)]
    multi = Chem.Mol(m)
    multi.RemoveAllConformers()
    for id, is3d, xyz in row["multi_conformers"]:
        c = Chem.Conformer(m.GetNumAtoms())
        c.SetId(id)
        c.Set3D(is3d)
        for i,p in enumerate(xyz): c.SetAtomPosition(i,p)
        multi.AddConformer(c,assignId=False)
    before = conformers(multi)
    if mmff:
        result = AllChem.MMFFOptimizeMoleculeConfs(multi,numThreads=1,maxIters=2,mmffVariant="MMFF94",nonBondedThresh=100.0,ignoreInterfragInteractions=True)
        available = AllChem.MMFFHasAllMoleculeParams(Chem.Mol(m))
    else:
        result = AllChem.UFFOptimizeMoleculeConfs(multi,numThreads=1,maxIters=2,vdwThresh=100.0,ignoreInterfragInteractions=True)
        available = AllChem.UFFHasAllMoleculeParams(Chem.Mol(m))
    return [available,initial,single,before,[[list(r) for r in result],conformers(multi)],conformers(m)]


def alignment_molecule(row):
    m = Chem.MolFromSmiles(row["smiles"])
    m.RemoveAllConformers()
    for r in row["conformers"]:
        c = Chem.Conformer(m.GetNumAtoms())
        c.SetId(r["id"])
        c.Set3D(True)
        for i, xyz in enumerate(r["coordinates"]): c.SetAtomPosition(i, xyz)
        m.AddConformer(c, assignId=False)
    return m


def alignment(case):
    from rdkit.Chem import rdMolAlign as A
    from geometry import conformers
    source = alignment_molecule(case.get("probe", case.get("molecule")))
    reference = alignment_molecule(case["reference"]) if "reference" in case else None
    before, before_ref = conformers(source), None if reference is None else conformers(reference)
    out = []
    for p in case["calls"]:
        probe, after = Chem.Mol(source), before
        ids = dict(prbCid=p.get("probe_conformer_id", -1), refCid=p.get("reference_conformer_id", -1))
        weights = p.get("weights", [])
        basic = dict(weights=weights, reflect=p.get("reflect", False), maxIters=p.get("max_iterations", 50))
        best = dict(map=p.get("atom_maps", []), maxMatches=p.get("max_matches", 1_000_000),
                    symmetrizeConjugatedTerminalGroups=p.get("symmetrize_conjugated_terminal_groups", True), weights=weights)
        operation = p["operation"]
        try:
            if operation == "alignment_transform":
                rms, matrix = A.GetAlignmentTransform(probe, reference, atomMap=p.get("atom_map", []), **ids, **basic)
                mapping = p.get("atom_map") or list(enumerate(probe.GetSubstructMatch(reference)))
                result = [rms, matrix.tolist(), [list(pair) for pair in mapping]]
            elif operation == "best_alignment":
                rms, matrix, mapping = A.GetBestAlignmentTransform(probe, reference, reflect=basic["reflect"], maxIters=basic["maxIters"], numThreads=p.get("num_threads", 1), **ids, **best)
                result = [rms, matrix.tolist(), [list(pair) for pair in mapping]]
            elif operation == "coordinate_rmsd":
                result = A.CalcRMS(probe, reference, prbId=ids["prbCid"], refId=ids["refCid"], **best)
            elif operation == "all_conformer_best_rms":
                rms = A.GetAllConformerBestRMS(probe, numThreads=p.get("num_threads", 1), **best)
                confs = list(probe.GetConformers())
                pairs = [(confs[i].GetId(), confs[j].GetId()) for i in range(len(confs)) for j in range(i)]
                result = [[i,j,v] for (i,j),v in zip(pairs,rms)]
            elif operation == "align_conformers":
                result = []
                args = dict(atomIds=p.get("atom_indices", []), confIds=p.get("conformer_ids", []), RMSlist=result, **basic)
                A.AlignMolConformers(probe, **args)
                after = conformers(probe)
            else:
                raise ValueError("unknown alignment operation")
            result = [True, result]
        except Exception as e:
            message = str(e)
            if isinstance(e, ValueError) and message == "Bad Conformer Id":
                present = {c.GetId() for c in probe.GetConformers()}
                requested = ids["prbCid"] if ids["prbCid"] >= 0 and ids["prbCid"] not in present else ids["refCid"]
                result = [False, ["conformer_not_found", requested]]
            elif "Incorrect number of weights specified" in message:
                result = [False, ["weight_count_mismatch", len(p["atom_map"]), len(weights)]]
            elif message == "No sub-structure match found between the reference and probe mol":
                result = [False, ["no_substructure_match"]]
            else:
                raise
        out.append([result, after, before, before_ref])
    return out


def embedding(task, row):
    from rdkit.Chem import rdDistGeom as D
    from rdkit.Geometry import Point3D
    from geometry import conformers
    c = row["case"] if task == "conformer_fixed19" else {"source":row["case"], "source_kind":"smiles_with_hydrogens", "preset_name":"ETKDGv3", "attrs":{"maxIterations":3,"randomSeed":61453,"numThreads":1,"timeout":0}, "mode":"single"}
    if c["source_kind"] == "fixture_mol":
        m = Chem.MolFromMolBlock(c["mol_block"], sanitize=True, removeHs=False)
    else:
        m = Chem.MolFromSmiles(c["source"])
        if m is not None and c["source_kind"] == "smiles_with_hydrogens":
            m = Chem.AddHs(m)
    if m is None:
        return None
    p = D.EmbedParameters() if c["preset_name"] == "DG" else getattr(D, c["preset_name"])()
    for k,v in c["attrs"].items(): setattr(p,k,v)
    if "coord_map" in c:
        p.SetCoordMap({int(k):Point3D(*v) for k,v in c["coord_map"].items()})
    if "cpci" in c:
        p.SetCPCI({tuple(map(int,k.split("-"))):v for k,v in c["cpci"].items()})
    status = int(D.EmbedMolecule(m,p)) if c["mode"] == "single" else list(D.EmbedMultipleConfs(m,c["num_confs"],p))
    return [status, conformers(m), list(p.GetFailureCounts()) if p.trackFailures else None]


def mmff(mol, variant):
    available = AllChem.MMFFHasAllMoleculeParams(Chem.Mol(mol))
    props = AllChem.MMFFGetMoleculeProperties(Chem.Mol(mol), mmffVariant=variant)
    atoms = None if props is None else [[props.GetMMFFAtomType(i), props.GetMMFFFormalCharge(i),
                                       props.GetMMFFPartialCharge(i)] for i in range(mol.GetNumAtoms())]
    return [mol.GetNumAtoms(), available, props is not None, atoms]


def mcs(row):
    mols = []
    for recipe in row["molecules"]:
        if recipe["format"] == "smiles":
            p = Chem.SmilesParserParams()
            p.sanitize, p.removeHs = recipe["sanitize"], recipe["remove_hs"]
            m = Chem.MolFromSmiles(recipe["text"], p)
        else:
            m = Chem.MolFromMolBlock(recipe["text"], sanitize=recipe["sanitize"], removeHs=recipe["remove_hs"])
        if m is None:
            raise ValueError("native rejected fixed MCS input")
        mols.append(m)
    params = rdFMCS.MCSParameters()
    fields = {"store_all":"StoreAll", "maximize_bonds":"MaximizeBonds", "threshold":"Threshold",
              "timeout":"Timeout", "verbose":"Verbose", "initial_seed":"InitialSeed"}
    atom = {"match_valences":"MatchValences", "match_chiral_tag":"MatchChiralTag", "match_formal_charge":"MatchFormalCharge",
            "ring_matches_ring_only":"RingMatchesRingOnly", "complete_rings_only":"CompleteRingsOnly", "match_isotope":"MatchIsotope", "max_distance":"MaxDistance"}
    bond = {"ring_matches_ring_only":"RingMatchesRingOnly", "complete_rings_only":"CompleteRingsOnly", "match_fused_rings":"MatchFusedRings",
            "match_fused_rings_strict":"MatchFusedRingsStrict", "match_stereo":"MatchStereo"}
    for k, v in row["case"]["parameters"].items():
        if k in fields:
            setattr(params, fields[k], v)
        elif k == "atom_comparator":
            params.AtomTyper = {"any":rdFMCS.AtomCompare.CompareAny,"elements":rdFMCS.AtomCompare.CompareElements,
                               "isotopes":rdFMCS.AtomCompare.CompareIsotopes,"any_heavy_atom":rdFMCS.AtomCompare.CompareAnyHeavyAtom}[v]
        elif k == "bond_comparator":
            params.BondTyper = {"any":rdFMCS.BondCompare.CompareAny,"order":rdFMCS.BondCompare.CompareOrder,"order_exact":rdFMCS.BondCompare.CompareOrderExact}[v]
        else:
            target, names = (params.AtomCompareParameters, atom) if k == "atom_compare_parameters" else (params.BondCompareParameters, bond)
            for name, value in v.items():
                setattr(target, names[name], value)
    r = rdFMCS.FindMCS(mols, params)
    if r.canceled:
        return [False]
    q = r.queryMol
    query = None if q is None else [q.GetNumAtoms(), q.GetNumBonds(), Chem.MolToSmarts(q).encode(), [m.HasSubstructMatch(q) for m in mols]]
    return [True, r.numAtoms, r.numBonds, r.smartsString.encode(), [s.encode() for s in sorted(r.degenerateSmartsQueryMolDict)], query]


def cif(row):
    import gemmi
    if gemmi.__version__ != bio.GEMMI:
        raise RuntimeError("unexpected Gemmi version")
    flags = ("atoms block_name entry database_status author cell symmetry entity entity_poly struct_ref chem_comp exptl diffrn reflns refine title_keywords ncs struct_asym origx struct_conf struct_sheet struct_biol assembly conn cis scale atom_type entity_poly_seq tls software group_pdb auth_all").split()
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / Path(row["case"]["input"]).name
        path.write_text(row["text"])
        structure = gemmi.read_structure(str(path), merge_chain_parts=False)
    values = []
    for all_groups in (False, True):
        for flag in flags:
            groups = gemmi.MmcifOutputGroups(all_groups)
            setattr(groups, flag, True if flag == "auth_all" else not all_groups)
            values.append(structure.make_mmcif_document(groups).as_string().encode())
    return values


def coordgen(row):
    from geometry import coordgen_apply,coordgen_value
    from rdkit.Chem import rdCoordGen
    def read(r):
        if r["format"]=="mol":
            return Chem.MolFromMolBlock(r["text"],sanitize=r["sanitize"],removeHs=r["remove_hs"])
        p=Chem.SmilesParserParams();p.sanitize=r["sanitize"];p.removeHs=r["remove_hs"]
        return Chem.MolFromSmiles(r["text"],p)
    c=row["case"];mol=read(c["input"])
    if mol is None: raise ValueError("CoordGen fixed input rejected")
    core=read(c["core"]) if c.get("core") is not None else None
    if core is not None: rdCoordGen.AddCoords(core)
    values=[]
    for call in c["calls"]:
        template=core if call.get("use_core",False) else None
        if call.get("copy_template",False): template=Chem.Mol(template)
        if call.get("query_template") is not None: template=Chem.MolFromSmarts(call["query_template"])
        coordinate_map={int(i):xy for i,xy in call["map"]} if "map" in call else None
        if call.get("map_from_core",False):
            match=mol.GetSubstructMatch(core)
            if not match: raise ValueError("upstream core has no match")
            coordinate_map={target:tuple(core.GetConformer().GetAtomPosition(q))[:2] for q,target in enumerate(match)}
        coordgen_apply(mol,call["params"],template,coordinate_map)
        values.append(coordgen_value(mol))
    return [coordgen_value(core) if core is not None else None,values]

def _fragment_policy_molecule(row: _FragmentPolicyMoleculeInput) -> Chem.Mol | None:
    if row["format"] == "smiles":
        options = Chem.SmilesParserParams()
        options.sanitize, options.removeHs = row["sanitize"], row["remove_hs"]
        return Chem.MolFromSmiles(row["text"], options)
    if row["format"] == "mol":
        return Chem.MolFromMolBlock(
            row["text"], sanitize=row["sanitize"], removeHs=row["remove_hs"]
        )
    raise ValueError(f"unknown fragment-policy input format: {row['format']}")


def _fragment_rule_pairs(rules: JsonValue) -> list[tuple[str, str]]:
    if not isinstance(rules, list):
        raise TypeError("custom fragment rules must be an ordered list of pairs")

    pairs = []
    for index, pair in enumerate(rules):
        if (not isinstance(pair, (list, tuple)) or len(pair) != 2
                or not isinstance(pair[0], str) or not isinstance(pair[1], str)):
            raise TypeError(f"custom fragment rule {index} must contain two strings")
        name, smarts = pair
        if not smarts:
            raise ValueError(f"the pinned RDKit adapter cannot represent empty SMARTS at rule {index}")
        pairs.append((name, smarts))
    return pairs


def _fragment_rules_stream_data(pairs: Sequence[tuple[str, str]]) -> str:
    rows = []
    for index, (_, smarts) in enumerate(pairs):
        if (not smarts.isascii()
                or any(ord(character) < 0x21 or ord(character) == 0x7F for character in smarts)):
            raise ValueError(
                "custom fragment SMARTS cannot be preserved by RDKit's stream parser"
            )

        row = f"rule_{index}\t{smarts}"
        if len(row.encode("utf-8")) >= 512:
            raise ValueError(
                "custom fragment SMARTS exceeds RDKit's 511-byte stream record limit"
            )
        rows.append(row)

    return "" if not rows else "\n".join(rows) + "\n"


def _remove_custom_fragments(
    mol: Chem.Mol,
    rules: JsonValue,
    leave_last: bool,
    skip_if_all_match: bool,
    in_place: bool,
) -> Chem.Mol:
    if rules is None:
        remover = standardize.FragmentRemover("", leave_last, skip_if_all_match)
    else:
        pairs = _fragment_rule_pairs(rules)
        if not pairs:
            remover = standardize.FragmentRemoverFromData(
                "", leave_last, skip_if_all_match
            )
        elif leave_last and not skip_if_all_match:
            # The pinned Python API exposes vector fragmentData through JSON,
            # while RemoveFragments supplies the native default flags.
            params = standardize.CleanupParameters()
            data = json.dumps({
                "fragmentData": [
                    # The JSON reader skips unnamed rules; names only label removal logs.
                    {"name": name or "unnamed", "smarts": smarts} for name, smarts in pairs
                ]
            })
            standardize.UpdateParamsFromJSON(params, data)
            if in_place:
                standardize.RemoveFragmentsInPlace(mol, params)
                return mol
            return standardize.RemoveFragments(mol, params)
        else:
            # Custom flags are absent from the vector-based Python API. Names
            # are metadata only in RDKit's remover, so use safe ordinal labels;
            # reject patterns the pinned stream parser would rewrite or split.
            data = _fragment_rules_stream_data(pairs)
            remover = standardize.FragmentRemoverFromData(
                data, leave_last, skip_if_all_match
            )

    if in_place:
        remover.removeInPlace(mol)
        return mol
    return remover.remove(mol)


def _fragment_policy_case(row):
    mol = _fragment_policy_molecule(row)
    if mol is None:
        return None
    if row.get("update_property_cache", False):
        mol.UpdatePropertyCache(strict=False)
    for atom in mol.GetAtoms():
        atom.SetIntProp("sourceIndex", atom.GetIdx())

    policy = row["policy"]
    if policy["method"] == "choose":
        params = standardize.CleanupParameters()
        params.preferOrganic = policy["prefer_organic"]
        params.largestFragmentChooserUseAtomCount = policy["use_atom_count"]
        params.largestFragmentChooserCountHeavyAtomsOnly = policy["count_heavy_atoms_only"]
        chooser = standardize.LargestFragmentChooser(params)
        if row["in_place"]:
            chooser.chooseInPlace(mol)
        else:
            mol = chooser.choose(mol)
    elif policy["method"] == "remove":
        flags = policy["leave_last"], policy["skip_if_all_match"]
        mol = _remove_custom_fragments(
            mol, policy["rules"], *flags, row["in_place"]
        )
    else:
        raise ValueError(f"unknown fragment policy {policy['method']}")

    return [state(mol), [atom.GetIntProp("sourceIndex") for atom in mol.GetAtoms()]]


class ChargeValenceFailure(Exception):
    def __init__(
        self, error: Chem.AtomValenceException, before: list[JsonValue], receiver: Chem.Mol
    ) -> None:
        super().__init__(str(error))
        self.outcome: list[JsonValue] = [
            type(error).__name__, str(error), before, charge_state(receiver)
        ]


def _charge_policy_case(row: _ChargePolicyInput) -> list[JsonValue] | None:
    mol = _fragment_policy_molecule(row)
    if mol is None:
        return None

    before = state(mol)
    original = Chem.Mol(mol)
    method = row["method"]
    in_place = row["in_place"]
    if method == "reionize":
        operation = standardize.Reionizer()
        try:
            if in_place:
                operation.reionizeInPlace(mol)
                product = mol
            else:
                product = operation.reionize(mol)
        except Chem.AtomValenceException as error:
            raise ChargeValenceFailure(error, before, original) from error
    elif method == "uncharge":
        operation = standardize.Uncharger(
            row["canonical_order"], row["force"], row["protonation_only"]
        )
        if in_place:
            operation.unchargeInPlace(mol)
            product = mol
        else:
            product = operation.uncharge(mol)
    else:
        raise ValueError(f"unknown charge-policy method: {method}")

    return [before, state(mol), charge_state(product)]


class _ResonanceCaseParams(TypedDict, total=False):
    kekule_all: bool
    max_structures: int
    allow_incomplete_octets: bool
    allow_charge_separation: bool
    unconstrained_cations: bool
    unconstrained_anions: bool


class _ResonanceCase(TypedDict):
    case: str
    smiles: str
    atom_order: NotRequired[list[int]]
    params: NotRequired[_ResonanceCaseParams]


def _resonance_supplier(row: _ResonanceCase) -> ReferenceValue:
    mol = Chem.MolFromSmiles(row["smiles"])
    if mol is None:
        return None
    if "atom_order" in row:
        mol = Chem.RenumberAtoms(mol, row["atom_order"])

    if "params" in row:
        params = row["params"]
        flags = 0
        if params.get("kekule_all"):
            flags |= int(Chem.ResonanceFlags.KEKULE_ALL)
        if params.get("allow_incomplete_octets"):
            flags |= int(Chem.ResonanceFlags.ALLOW_INCOMPLETE_OCTETS)
        if params.get("allow_charge_separation"):
            flags |= int(Chem.ResonanceFlags.ALLOW_CHARGE_SEPARATION)
        if params.get("unconstrained_cations"):
            flags |= int(Chem.ResonanceFlags.UNCONSTRAINED_CATIONS)
        if params.get("unconstrained_anions"):
            flags |= int(Chem.ResonanceFlags.UNCONSTRAINED_ANIONS)
        if "max_structures" in params:
            supplier = Chem.ResonanceMolSupplier(mol, flags, params["max_structures"])
        else:
            supplier = Chem.ResonanceMolSupplier(mol, flags)
    else:
        supplier = Chem.ResonanceMolSupplier(mol)

    # Indexed reads retain failed slots even if native iteration stops at a null molecule.
    slots: list[ReferenceValue] = []
    for index in range(len(supplier)):
        form = supplier[index]
        slots.append(None if form is None else state(form))
    return slots


def observe(task: str, text: str) -> ReferenceValue:
    row = json.loads(text)
    if task == "resonance_supplier":
        return _resonance_supplier(row)
    if task == "fragment_policy_cases": return _fragment_policy_case(row)
    if task == "charge_policy_cases": return _charge_policy_case(row)
    if task == "coordgen_upstream": return coordgen(row)
    if task == "pains_upstream":
        from chemistry import pains
        options = Chem.SmilesParserParams()
        options.sanitize = row["sanitize"]
        options.removeHs = row["remove_hs"]
        mol = Chem.MolFromSmiles(row["text"], options)
        if mol is None:
            return None
        return pains(mol, row["params"])
    if task == "tetrahedral_geometry":
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            raise ValueError("geometry input rejected")
        if row.get("add_hs", False):
            mol = Chem.AddHs(mol)
        centers = [a.GetIdx() for a in mol.GetAtoms() if a.GetChiralTag() in
                   (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)]
        params = AllChem.ETKDGv3()
        params.randomSeed = row["seed"]
        embedding_status = AllChem.EmbedMolecule(mol, params)
        if embedding_status != 0:
            return ["embedding_failed", embedding_status]
        positions = mol.GetConformer().GetPositions().tolist()
        # Coordinates are an independent witness, not a CK-generated expectation.
        return [positions, [[center, True] for center in centers],
                [[center, True] for center in centers]]
    if task == "structure_tags":
        return structure_tags(row)
    if task == "forcefield_optimizers":
        return optimizer(row)
    if task == "molalign_focused":
        return alignment(row["case"])
    if task in ("conformer_fixed19", "conformer_library"):
        return embedding(task,row)
    c = row["case"]
    if task in ("mcs_upstream", "mcs_jnk1"):
        return mcs(row)
    if task == "bio_mmcif_switches":
        return cif(row)
    if task == "bio_assembly":
        return bio.assembly(row)
    smiles = c if isinstance(c, str) else c["smiles"]
    p = Chem.SmilesParserParams()
    if task.startswith("tautomer_"):
        p.sanitize, p.removeHs = c["sanitize"], c["remove_hs"]
    m = Chem.MolFromSmiles(smiles, p)
    if m is None:
        return None
    if task.startswith("tautomer_"):
        return [search_tautomer.tautomer(m, {k:v for k,v in branch.items() if k != "name"}) for branch in row["branches"]]
    if task == "mmff_builtin":
        return mmff(m, c["variant"])
    if task == "forcefield_properties":
        return [[AllChem.UFFHasAllMoleculeParams(Chem.Mol(x)), mmff(x, "MMFF94")] for x in (m, Chem.AddHs(m))]
    raise ValueError(f"unknown special task {task}")
