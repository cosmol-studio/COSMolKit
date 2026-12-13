"""Core public results in original atom/bond order, without private serializers."""
from collections.abc import Callable
from functools import lru_cache
from typing import TypeAlias

from rdkit import Chem
from rdkit.Chem import rdMolHash
from rdkit.Chem.MolStandardize import rdMolStandardize

TASKS = {"pains","smiles_read","sanitize","kekulize","add_hs","remove_hs","potential_stereo",
         "distance_matrix","with_bonds_cut","fragments","fragments_with_atom_mapping","largest_fragment","murcko_scaffold","net_scaffold","murcko_decompose",
         "find_brics_bonds","brics_fragment_occurrences","decompose_brics","decompose_recap","find_r_brics_bonds","decompose_r_brics","r_brics_cut_graph",
         "choose_largest_fragment", "remove_matched_fragments", "reionize", "uncharge",
         "disconnect_metals", "normalize_functional_groups", "normalize_by_fragment",
         "cleanup", "fragment_parent", "charge_parent"}

JsonValue: TypeAlias = str | int | float | bool | None | list["JsonValue"] | dict[str, "JsonValue"]


@lru_cache(maxsize=1)
def _default_remover() -> rdMolStandardize.FragmentRemover:
    return rdMolStandardize.FragmentRemover()


# Keep the native catalog alive beside its entry wrappers in each worker.
@lru_cache(maxsize=None)
def _pains_entries(families):
    from rdkit.Chem import FilterCatalog
    options = FilterCatalog.FilterCatalogParams()
    for family in families:
        options.AddCatalog(getattr(FilterCatalog.FilterCatalogParams.FilterCatalogs, "PAINS_" + family))
    catalog = FilterCatalog.FilterCatalog(options)
    return catalog, tuple(catalog.GetEntryWithIdx(index) for index in range(catalog.GetNumEntries()))

def pains(mol, profile):
    if profile["add_hs"]:
        mol = Chem.AddHs(mol)
    _, entries = _pains_entries(tuple(profile["families"]))
    result = []
    for entry in entries:
        found = entry.GetFilterMatches(mol)
        if not found:
            continue
        if len(found) != 1:
            raise ValueError("PAINS entry must return its first mapping only")
        mapping = [None] * len(found[0].atomPairs)
        for query, target in found[0].atomPairs:
            mapping[query] = target
        if any(atom is None for atom in mapping):
            raise ValueError("incomplete PAINS query-to-target mapping")
        result.append([entry.GetProp("FilterSet").removeprefix("PAINS_"), entry.GetDescription(), mapping])
    return result

def state(mol):
    return [[[a.GetAtomicNum(),a.GetFormalCharge(),a.GetIsotope(),a.GetNumExplicitHs(),
              a.GetNoImplicit(),a.GetIsAromatic(),int(a.GetChiralTag()),int(a.GetHybridization()),
              a.GetNumRadicalElectrons(),a.GetAtomMapNum(),
              a.GetIntProp("_chiralPermutation") if a.HasProp("_chiralPermutation") else 0]
             for a in mol.GetAtoms()],
            [[b.GetBeginAtomIdx(),b.GetEndAtomIdx(),int(b.GetBondType()),b.GetIsAromatic(),
              b.GetIsConjugated(),int(b.GetBondDir()),int(b.GetStereo()),list(b.GetStereoAtoms())]
             for b in mol.GetBonds()]]


def charge_state(mol: Chem.Mol) -> list[JsonValue]:
    def cached(read: Callable[[], int]) -> int | None:
        try:
            return read()
        except RuntimeError as error:
            message = str(error)
            if "without call to calc" in message or "without preceding call to calc" in message:
                return None
            raise

    return [
        state(mol),
        [[atom.GetIdx(),
          cached(lambda: atom.GetValence(Chem.ValenceType.EXPLICIT)),
          cached(lambda: atom.GetValence(Chem.ValenceType.IMPLICIT)),
          cached(atom.GetTotalNumHs),
          cached(atom.GetTotalValence),
          atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else None]
         for atom in mol.GetAtoms()],
    ]

def parse(text,task,p):
    options=Chem.SmilesParserParams()
    options.sanitize=p["sanitize"] if task=="smiles_read" else task!="sanitize"
    options.removeHs=p["remove_hs"] if task=="smiles_read" else task not in ("sanitize","remove_hs")
    return Chem.MolFromSmiles(text,options)


def _standardization_failure_state(molecule: Chem.Mol) -> list[JsonValue]:
    try:
        rings = molecule.GetRingInfo().NumRings()
    except RuntimeError as error:
        if not str(error).startswith("Pre-condition Violation\n\tRingInfo not initialized\n"):
            raise
        rings = None

    state: list[JsonValue] = [charge_state(molecule), rings]
    props = molecule.GetPropsAsDict(includePrivate=True, includeComputed=True, autoConvertStrings=False)
    ordinary = molecule.GetPropNames(includePrivate=True, includeComputed=False)
    for key in ("_StereochemDone", "_smilesAtomOutputOrder", "_smilesBondOutputOrder"):
        if key in props:
            value = props[key] if key == "_StereochemDone" else list(props[key])
            state.append([value, key not in ordinary])
        else:
            state.append(None)
    return state


_INDEXED_ERRORS = (Chem.AtomValenceException, Chem.AtomKekulizeException)


def _atom_diagnostic(error: Chem.AtomValenceException | Chem.AtomKekulizeException) -> tuple[str, int, str]:
    return type(error).__name__, error.cause.GetAtomIdx(), str(error)


class StandardizationAtomFailure(Exception):
    """Matched value and in-place diagnostics, with each receiver's post-failure state."""

    def __init__(self, diagnostic: tuple[str, int, str], source: Chem.Mol, receiver: Chem.Mol) -> None:
        super().__init__(diagnostic[2])
        self.outcome: list[JsonValue] = [
            *diagnostic, _standardization_failure_state(source), _standardization_failure_state(receiver),
        ]


def _paired_standardization(
    molecule: Chem.Mol,
    value_call: Callable[[Chem.Mol], Chem.Mol],
    in_place_call: Callable[[Chem.Mol], None],
) -> list[JsonValue]:
    source = Chem.Mol(molecule)
    receiver = Chem.Mol(molecule)

    try:
        product = value_call(source)
    except _INDEXED_ERRORS as error:
        value_diagnostic = _atom_diagnostic(error)
    else:
        in_place_call(receiver)
        return [charge_state(product), charge_state(receiver)]

    try:
        in_place_call(receiver)
    except _INDEXED_ERRORS as error:
        in_place_diagnostic = _atom_diagnostic(error)
        if value_diagnostic != in_place_diagnostic:
            raise ValueError(
                f"value and in-place diagnostics differ: {value_diagnostic}, {in_place_diagnostic}"
            ) from error
        raise StandardizationAtomFailure(value_diagnostic, source, receiver) from error
    raise ValueError(f"only the value call failed: {value_diagnostic}")


def _normalized_whole_molecule(source: Chem.Mol) -> Chem.Mol:
    # Normalize chooses products per fragment; cleanup instead runs NormalizeInPlace.
    copy = Chem.Mol(source)
    rdMolStandardize.NormalizeInPlace(copy)
    return copy


def chemistry(mol,task,p):
    if task=="pains": return pains(mol, p)  # FilterCatalog is readonly.
    if task == "disconnect_metals":
        disconnector = rdMolStandardize.MetalDisconnector()
        return _paired_standardization(mol, disconnector.Disconnect, disconnector.DisconnectInPlace)
    if task == "normalize_functional_groups":
        return _paired_standardization(mol, _normalized_whole_molecule, rdMolStandardize.NormalizeInPlace)
    if task == "normalize_by_fragment":
        return charge_state(rdMolStandardize.Normalize(mol))
    if task == "cleanup":
        return _paired_standardization(mol, rdMolStandardize.Cleanup, rdMolStandardize.CleanupInPlace)
    if task == "fragment_parent":
        return _paired_standardization(
            mol,
            lambda source: rdMolStandardize.FragmentParent(source, skipStandardize=p["skip_standardize"]),
            lambda receiver: rdMolStandardize.FragmentParentInPlace(receiver, skipStandardize=p["skip_standardize"]),
        )
    if task == "charge_parent":
        return _paired_standardization(
            mol,
            lambda source: rdMolStandardize.ChargeParent(source, skipStandardize=p["skip_standardize"]),
            lambda receiver: rdMolStandardize.ChargeParentInPlace(receiver, skipStandardize=p["skip_standardize"]),
        )
    if task == "reionize":
        return charge_state(rdMolStandardize.Reionizer().reionize(mol))
    if task == "uncharge":
        uncharger = rdMolStandardize.Uncharger(
            p["canonical_order"], p["force"], p["protonation_only"]
        )
        return charge_state(uncharger.uncharge(mol))
    if task == "choose_largest_fragment":
        return state(rdMolStandardize.LargestFragmentChooser().choose(mol))
    if task == "remove_matched_fragments":
        return state(_default_remover().remove(mol))
    m=Chem.Mol(mol)  # Every mutating profile receives an independent native value.
    if task=="smiles_read": return state(m)
    if task=="sanitize":
        Chem.SanitizeMol(m)
        return state(m)
    if task=="kekulize":
        Chem.Kekulize(m,clearAromaticFlags=p["clear_aromatic_flags"])
        return state(m)
    if task=="add_hs":
        params=Chem.AddHsParameters()
        params.explicitOnly=p["explicit_only"]
        return state(Chem.AddHs(m,params,[0] if p["first_atom_only"] else None))
    if task=="remove_hs":
        params=Chem.RemoveHsParameters()
        params.removeIsotopes=p["remove_isotopes"]
        params.removeMapped=p["remove_mapped"]
        params.removeHydrides=p["remove_hydrides"]
        return state(Chem.RemoveHs(m,params,p["sanitize"]))
    if task=="distance_matrix":
        matrix=Chem.GetDistanceMatrix(m,useBO=p["use_bond_order"],useAtomWts=p["use_atom_weights"],force=True)
        return [len(matrix),[float(x) for x in matrix.flat]]
    if task=="potential_stereo":
        before=Chem.GetAllowNontetrahedralChirality()
        Chem.SetAllowNontetrahedralChirality(p["allow_nontetrahedral"])
        try:
            rows=Chem.FindPotentialStereo(m,cleanIt=p["clean"],flagPossible=p["flag_possible"])
            result=[[int(s.type),int(s.specified),s.centeredOn,int(s.descriptor),s.permutation,list(s.controllingAtoms)] for s in rows]
            return [result,state(m) if p["clean"] else None]
        finally: Chem.SetAllowNontetrahedralChirality(before)
    if task in ("find_r_brics_bonds", "r_brics_cut_graph", "decompose_r_brics"):
        from upstream.r_brics import rBRICS_public as revised

        if task == "decompose_r_brics":
            return sorted(revised.rBRICSDecompose(m))
        hits = list(revised.FindrBRICSBonds(m))
        if task == "find_r_brics_bonds":
            return [[m.GetBondBetweenAtoms(a, b).GetIdx(), a, int(x), b, int(y)] for (a, b), (x, y) in hits]
        cut = revised.BreakrBRICSBonds(m, iter(hits))
        endpoints = [a.GetIdx() if a.GetIdx() < m.GetNumAtoms() else -1 - a.GetIsotope() for a in cut.GetAtoms()]
        return [cut.GetNumAtoms(), sorted(sorted([endpoints[b.GetBeginAtomIdx()], endpoints[b.GetEndAtomIdx()]]) for b in cut.GetBonds())]

    if task == "decompose_recap":
        from rdkit.Chem import Recap

        nodes = {}
        root = Recap.RecapDecompose(m, allNodes=nodes)
        keys = sorted(nodes)
        indices = {key: index for index, key in enumerate(keys)}
        rows = [[key, sorted(indices[p] for p in nodes[key].parents),
                 sorted(indices[c] for c in nodes[key].children)] for key in keys]
        # GetLeaves visits shared subtrees once per path. All interned nodes are reachable.
        leaves = [indices[key] for key in keys if key != root.smiles and not nodes[key].children]
        return [root.smiles, rows, leaves]

    if task == "decompose_brics":
        from rdkit.Chem.BRICS import BRICSDecompose

        return sorted(BRICSDecompose(m))

    if task in ("find_brics_bonds", "brics_fragment_occurrences"):
        from rdkit.Chem.BRICS import FindBRICSBonds

        sites = []
        bond_ids = []
        labels = []
        for (a, b), (left, right) in FindBRICSBonds(m):
            bond = m.GetBondBetweenAtoms(a, b)
            x, y = int(left), int(right)
            sites.append([bond.GetIdx(), a, x, b, y])
            bond_ids.append(bond.GetIdx())
            labels.append((y, x) if a == bond.GetBeginAtomIdx() else (x, y))
        if task == "find_brics_bonds":
            return sites
        product = Chem.FragmentOnBonds(m, bond_ids, dummyLabels=labels) if bond_ids else m
        return [state(part) for part in Chem.GetMolFrags(product, asMols=True)]
    if task == "with_bonds_cut":
        count = m.GetNumBonds()
        bonds = sorted({0, count - 1}) if count else []
        if p["explicit_labels"]:
            # RDKit orders its labels by the atom replaced, opposite the attachment side.
            pairs = [(202 + 2*j, 101 + 2*j) for j in range(len(bonds))]
            return state(Chem.FragmentOnBonds(m, bonds, dummyLabels=pairs))
        return state(Chem.FragmentOnBonds(m, bonds))
    if task=="fragments": return [state(x) for x in Chem.GetMolFrags(m,asMols=True,sanitizeFrags=True)]
    if task == "fragments_with_atom_mapping":
        mapping = []
        parts = Chem.GetMolFrags(m, asMols=True, sanitizeFrags=p["sanitize"], fragsMolAtomMapping=mapping)
        return [[state(part), list(indices)] for part, indices in zip(parts, mapping, strict=True)]
    if task=="largest_fragment":
        rows=Chem.GetMolFrags(m,asMols=True,sanitizeFrags=True)
        if not rows: raise ValueError("empty fragments")
        return state(max(enumerate(rows),key=lambda pair:(pair[1].GetNumAtoms(),pair[0]))[1])
    if task=="murcko_decompose": return state(Chem.MurckoDecompose(m))
    if task in ("murcko_scaffold","net_scaffold"):
        fn=rdMolHash.HashFunction.MurckoScaffold if task=="murcko_scaffold" else rdMolHash.HashFunction.ExtendedMurcko
        return rdMolHash.MolHash(m,fn).encode("utf-8")
    raise ValueError(f"unknown core task {task}")
