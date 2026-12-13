"""Pinned structural file and chemical component reference projections."""
import json
import gemmi

GEMMI = "0.7.5"
CCD_TASKS = {"ccd_entry", "ccd_component", "ccd_molecule", "ccd_molecule_sanitized"}


def assembly(row):
    """Observe the expanded hierarchy before any output format rounds coordinates."""
    if gemmi.__version__ != GEMMI:
        raise RuntimeError(f"assembly requires Gemmi {GEMMI}")
    structure = gemmi.make_structure_from_block(gemmi.cif.read_string(row["text"]).sole_block())
    structure.transform_to_assembly(row["assembly"], gemmi.HowToNameCopiedChain.AddNumber)
    def address(a):
        r = a.res_id
        return [a.chain_name, r.name, r.seqid.num, ord(r.seqid.icode), r.segment,
                a.atom_name, ord(a.altloc)]

    # Gemmi stores the chain label on the first surviving residue. Map
    # entity names and subchains to their ordered rows in the final structure.
    entities = [[e.name, list(e.subchains)] for e in structure.entities]
    by_name, by_subchain = {}, {}
    for index, (name, labels) in enumerate(entities):
        by_name.setdefault(name, index)
        for label in labels:
            if label:
                by_subchain.setdefault(label, index)
    models = [[m.num, len(m)] for m in structure]
    chains = []
    for m in structure:
        for c in m:
            label = c[0].subchain if len(c) else ""
            chains.append([c.name, label, by_subchain.get(label), len(c)])
    residues = [[r.name, r.subchain, r.entity_id, by_name.get(r.entity_id), len(r)]
                for m in structure for c in m for r in c]
    atoms = [[a.name, a.serial, a.occ, a.b_iso, list(a.pos), a.aniso.elements_pdb()]
             for m in structure for c in m for r in c for a in r]
    return [models, chains, residues, atoms, entities,
            [[c.name, address(c.partner1), address(c.partner2)] for c in structure.connections],
            [[address(p.partner_c), address(p.partner_n)] for p in structure.cispeps],
            [[address(h.start), address(h.end)] for h in structure.helices],
            [[[address(s.start), address(s.end), address(s.hbond_atom1), address(s.hbond_atom2)]
              for s in sheet.strands] for sheet in structure.sheets],
            structure.spacegroup_hm, list(structure.cell.parameters), len(structure.assemblies)]


def parse(text):
    if gemmi.__version__ != GEMMI:
        raise RuntimeError(f"Gemmi {GEMMI} required, found {gemmi.__version__}")
    row = json.loads(text)
    formats = {"pdb": gemmi.CoorFormat.Pdb, "cif": gemmi.CoorFormat.Mmcif}
    return gemmi.read_structure_string(row["text"], merge_chain_parts=False,
                                       format=formats[row["format"]])


def pdb(structure, profile):
    if profile["gemmi_version"] != GEMMI:
        raise RuntimeError("BIO profile uses a different Gemmi version")
    options = gemmi.PdbWriteOptions(minimal=True)
    options.cryst1_record = False
    for name in ("ter_records", "numbered_ter", "ter_ignores_type", "preserve_serial", "end_record"):
        setattr(options, name, profile[name])
    # CK's public coordinate writer emits precisely these record categories.
    records = {"ATOM", "HETATM", "ANISOU", "TER", "MODEL", "ENDMDL", "END"}
    return "".join(line for line in structure.make_pdb_string(options).splitlines(keepends=True)
                   if line[:6].strip() in records).encode("utf-8")


def verify_ccd_profile(profile):
    from importlib.metadata import version
    if gemmi.__version__ != profile["gemmi_version"]:
        raise RuntimeError("CCD Gemmi version does not match the selected reference")
    for name in ("biotite", "pdbeccdutils"):
        if name in profile and version(name) != profile[name]:
            raise RuntimeError(f"{name} version does not match the selected CCD reference")


def ccd_observe(task, row, profile):
    text, name = row["text"], row["block"]
    try:
        doc = gemmi.cif.read_string(text)
    except RuntimeError as error:
        if str(error).startswith("string: duplicate block name: "):
            return 1, str(error)
        raise
    block = doc.find_block(name)
    if task == "ccd_entry":
        codes = [b.name for b in doc]
        if block is None:
            return 0, [codes, None]
        categories = []
        for category in block.get_mmcif_category_names():
            columns = []
            for tag in block.find_mmcif_category(category).tags:
                raw = list(block.find_values(tag))
                columns.append([tag, raw, [
                    None if gemmi.cif.is_null(x) else gemmi.cif.as_string(x) for x in raw
                ]])
            categories.append([category, columns])
        return 0, [codes, [block.name, categories]]
    if block is None:
        raise ValueError("CCD projection requires an existing entry")
    if task == "ccd_component":
        if "use_ideal_coord" in profile:
            return ccd_component(text, name, {
                "use_ideal_coord": profile["use_ideal_coord"],
                "allow_missing_coord": profile["allow_missing_coord"],
                "res_name": name if profile["filter_by_block"] else None,
            })
        return ccd_component(text, name, row.get("params", {}))
    if task in ("ccd_molecule", "ccd_molecule_sanitized"):
        return ccd_molecule(block, task == "ccd_molecule_sanitized")
    raise ValueError(f"unknown CCD projection {task}")



def ccd_component(text, name, params):
    """Observe the pinned text-CIF reader on the unmodified source document."""
    import io
    import warnings
    from biotite.file import DeserializationError, InvalidFileError
    from biotite.structure.io.pdbx import CIFFile, get_component

    with warnings.catch_warnings(record=True) as emitted:
        warnings.simplefilter("always")
        try:
            array = get_component(CIFFile.read(io.StringIO(text)), data_block=name, **params)
        except (InvalidFileError, DeserializationError, KeyError, IndexError,
                ValueError, OverflowError) as error:
            return 1, [type(error).__name__, str(error), [str(w.message) for w in emitted]]

    annotations = [[key, array.get_annotation(key).tolist()]
                   for key in array.get_annotation_categories()]
    bonds = None
    if array.bonds is not None:
        rows = array.bonds.as_array()
        bonds = [array.bonds.get_atom_count(), rows.dtype.name, rows.tolist()]
    # ndarray.tolist() widens each binary32 coordinate to a Python float.
    return 0, [annotations, array.coord.dtype.name, array.coord.tolist(),
               bonds, [str(w.message) for w in emitted]]


def _ccd_molecule_properties(owner):
    """Observe the ordered public property bag, preserving numeric-looking text."""
    properties = owner.GetPropsAsDict(
        includePrivate=True, includeComputed=True, autoConvertStrings=False
    )
    result = []
    for key, value in properties.items():
        if key == "_CIPNeighborOrder":
            # CK stores RDKit's own bracketed vector spelling. GetProp retains
            # the exact neighbor sequence (RDGeneral/RDValue.h, vectToString).
            value = owner.GetProp(key)
        elif type(value).__name__.startswith("_vect"):
            value = list(value)
        result.append([key, value])
    return result


def ccd_molecule(block, sanitize):
    """Call the single-block CCDUtils reader with a fresh molecule per mode."""
    from chemistry import charge_state, state
    from geometry import conformers
    from pdbeccdutils.core import ccd_reader
    from pdbeccdutils.core.exceptions import CCDUtilsError
    from rdkit.Chem import rdchem

    try:
        result = ccd_reader._parse_pdb_mmcif(block, sanitize=sanitize)
    except (CCDUtilsError, rdchem.KekulizeException, rdchem.AtomKekulizeException,
            rdchem.AtomValenceException) as error:
        return 1, [type(error).__name__, str(error)]
    except (AttributeError, IndexError, OverflowError, TypeError, ValueError, RuntimeError) as error:
        # Restrict built-in exception pairs to the actual reader operation.
        # Unexpected failures in imports, chemistry or output extraction must
        # not become comparable just because the exception class is familiar.
        trace = error.__traceback__
        while trace.tb_next:
            trace = trace.tb_next
        origin = trace.tb_frame.f_code
        message = str(error)
        if ((origin is ccd_reader._parse_pdb_properties.__code__
             and type(error) in (IndexError, OverflowError, TypeError, ValueError))
                or (origin is ccd_reader.ReleaseStatus.from_str.__code__
                    and type(error) is AttributeError)
                or (origin is ccd_reader._parse_pdb_atoms.__code__
                    and type(error) in (IndexError, OverflowError))
                or (origin is ccd_reader._parse_pdb_bonds.__code__
                    and type(error) is RuntimeError
                    and message == "Column name not found: _chem_comp_atom.atom_id")):
            return 1, [type(error).__name__, message]
        # RDKit wraps these two pre/postcondition diagnostics in build and
        # source-location text. Compare only their paired native messages.
        lines = message.splitlines()
        if type(error) is RuntimeError and len(lines) >= 4:
            if (origin is ccd_reader._parse_pdb_atoms.__code__
                    and lines[0] == "Post-condition Violation"
                    and lines[3] == "\tFailed Expression: anum > -1"):
                return 1, ["ElementLookup", lines[1].removeprefix("\t")]
            if (origin is ccd_reader._parse_pdb_conformers.__code__
                    and lines[0] == "Pre-condition Violation"
                    and lines[3] == "\tFailed Expression: conf->getNumAtoms() == this->getNumAtoms()"):
                return 1, ["ConformerSize", lines[1].removeprefix("\t")]
        raise

    component = result.component
    mol = component.mol
    props = component._cif_properties
    metadata = [props.id, props.name, props.formula, props.modified_date.isoformat(),
                int(props.pdbx_release_status), props.weight]
    # The original component retains descriptors and identifiers in one list.
    records = [list(record) for record in component._descriptors]
    graph = charge_state(mol) if sanitize else state(mol)
    return 0, [
        result.warnings, result.errors, result.sanitized, graph,
        _ccd_molecule_properties(mol),
        [_ccd_molecule_properties(a) for a in mol.GetAtoms()],
        [_ccd_molecule_properties(b) for b in mol.GetBonds()],
        conformers(mol),
        [_ccd_molecule_properties(c) for c in mol.GetConformers()],
        metadata, records,
    ]
