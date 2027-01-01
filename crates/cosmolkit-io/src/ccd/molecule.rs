//! Detached graph construction adapted from PDBe CCDUtils 2.0.1,
//! 3c7e7e694c1fbaf59d9d4ad77d67aacb70e57597, under Apache-2.0.
//! Copyright 2018 EMBL - European Bioinformatics Institute.
//! Python paths below start at pdbeccdutils/. RDKit 2026.09.3 paths start
//! at Code/GraphMol/. Gemmi 0.7.5 table selection lives in crate::cif.

use super::numeric::numeric_text;
use crate::cif::{CifBlock, CifReadError, CifRow, CifTable, CifValue};
use cosmolkit_core::{AtomicSymbolLookupError, rdkit_atomic_number_from_symbol};
use cosmolkit_model::{
    Atom, AtomId, AtomPropertyError, AtomSpec, Bond, BondOrder, Conformer3D, CoordinateBlock,
    CoordinateDimension, CoordinateValidationError, Element, MoleculeProperties, NeighborRef,
    SourceBondNeighbors, TopologyBlock, TopologyEditError, TopologyValidationError,
    add_source_bond_order,
};
use std::collections::HashMap;

/// Detached CCDUtils working state, initially populated through hydrogen handling.
#[derive(Debug, Clone, PartialEq)]
pub struct CcdMoleculeParts {
    pub topology: TopologyBlock,
    pub coordinates: CoordinateBlock,
    pub properties: MoleculeProperties,
    pub warnings: Vec<String>,
    /// Bond errors in input order followed by any chemistry diagnostics.
    pub errors: Vec<String>,
}

/// Fatal failures constructing a graph from an original dictionary block.
#[derive(Debug, thiserror::Error)]
pub enum CcdMoleculeError {
    #[error("Cannot process macromolecule file. Supports only ligands in CIF format")]
    Macromolecule,
    #[error("Missing mandatory categories: {0}; cannot process input file.")]
    MissingCategories(String),
    #[error("missing required CIF value at column {column}")]
    MissingValue { column: usize },
    #[error("string index out of range")]
    EmptyElement { row: usize },
    #[error("{source}")]
    Element {
        row: usize,
        #[source]
        source: AtomicSymbolLookupError,
    },
    #[error("{message}")]
    ChargeOverflow { row: usize, message: &'static str },
    /// The upstream wrapper dereferences a null pointer in this case.
    #[error("block {block} has no complete six-column CCD conformer table")]
    MissingConformerTable { block: String },
    #[error("Column name not found: _chem_comp_atom.atom_id")]
    MissingAtomId,
    #[error(transparent)]
    Cif(#[from] CifReadError),
    #[error(transparent)]
    AtomProperty(#[from] AtomPropertyError),
    #[error(transparent)]
    Coordinate(#[from] CoordinateValidationError),
    #[error(transparent)]
    Insertion(#[from] TopologyEditError),
    #[error(transparent)]
    Topology(#[from] TopologyValidationError),
    #[error(transparent)]
    Sanitize(#[from] cosmolkit_core::SanitizeError),
    #[error("'name'")]
    MissingConformerName { id: usize },
    #[error("conformer ID {id} exceeds the signed 3D selector range")]
    ConformerIdOverflow { id: usize },
    #[error(transparent)]
    Stereo(#[from] cosmolkit_core::StereoFrom3DError),
    #[error(
        "is_null(): incompatible function arguments. The following argument types are supported:\n    1. is_null(value: str) -> bool\n\nInvoked with types: NoneType"
    )]
    MissingNullableProperty { tag: &'static str },
    #[error(
        "as_string(): incompatible function arguments. The following argument types are supported:\n    1. as_string(value: str) -> str\n\nInvoked with types: NoneType"
    )]
    MissingStringProperty { tag: &'static str },
    #[error("'NoneType' object has no attribute 'upper'")]
    MissingReleaseStatus,
    #[error("list index out of range")]
    IncompleteModifiedDate,
    #[error("{0}")]
    InvalidModifiedDate(String),
    #[error("{0}")]
    ModifiedDateOverflow(&'static str),
}

use CcdMoleculeError as Error;

/// Read the original CIF categories independently of the structural projection.
pub fn ccd_molecule_parts(block: &CifBlock) -> Result<CcdMoleculeParts, Error> {
    ccd_molecule_parts_with_coordinates(block, true)
}

/// The declaration-driven projection builds only the connection table.
#[doc(hidden)]
pub fn ccd_molecule_parts_with_coordinates(
    block: &CifBlock,
    include_coordinates: bool,
) -> Result<CcdMoleculeParts, Error> {
    // CCDUtils core/ccd_reader.py 146,159-172
    // CCDUtils✔️✔️: def _parse_pdb_mmcif(cif_block, sanitize=True):
    // CCDUtils✔️✔️:     warnings = []
    // CCDUtils✔️✔️:     errors = []
    // CCDUtils✔️✔️:     sanitized = False
    // CCDUtils✔️✔️:     mol = rdkit.Chem.RWMol()
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     w = cif_tools.validate_ligand_cif_categories(cif_block)
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     if w:
    // CCDUtils✔️✔️:         warnings.append(w)
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     _parse_pdb_atoms(mol, cif_block)
    // CCDUtils✔️✔️:     _parse_pdb_conformers(mol, cif_block)
    // CCDUtils✔️✔️:     _parse_pdb_bonds(mol, cif_block, errors)
    // CCDUtils✔️✔️:     _handle_implicit_hydrogens(mol)
    // All operations borrow the same immutable block. Its category names are
    // invariant across the reader's lookups. The graph and both arrays are
    // built in source order, using O(atoms + bonds) detached storage.
    let categories = block.mmcif_category_names();
    let warnings = validate_categories(&categories)?;
    let mut atoms = parse_atoms(block)?;
    let coordinates = if include_coordinates {
        parse_conformers(block, atoms.len())?
    } else {
        CoordinateBlock::default()
    };
    let mut errors = Vec::new();
    let mut neighbors = vec![Vec::new(); atoms.len()];
    let bonds = if categories.iter().any(|name| name == "_chem_comp_bond.") {
        parse_bonds(block, &mut atoms, &mut neighbors, &mut errors)?
    } else {
        Vec::new()
    };
    handle_implicit_hydrogens(&mut atoms, &neighbors);
    drop(neighbors);
    Ok(CcdMoleculeParts {
        topology: TopologyBlock::try_from_parts(atoms, bonds, Vec::new(), Vec::new())?,
        coordinates,
        properties: MoleculeProperties::default(),
        warnings,
        errors,
    })
}

fn validate_categories(categories: &[String]) -> Result<Vec<String>, Error> {
    // CCDUtils helpers/cif_tools.py 265-297
    // CCDUtils✔️✔️: def validate_ligand_cif_categories(cif_block):
    // CCDUtils✔️✔️:     """Validate CIF block of ligand file based on their categories"""
    // CCDUtils✔️✔️:     categories = set(cif_block.get_mmcif_category_names())
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     mandatory_fields = [
    // CCDUtils✔️✔️:         "_chem_comp.",
    // CCDUtils✔️✔️:         "_chem_comp_atom.",
    // CCDUtils✔️✔️:     ]
    // CCDUtils✔️✔️:     optional_fields = [
    // CCDUtils✔️✔️:         "_chem_comp_bond.",
    // CCDUtils✔️✔️:         "_pdbx_chem_comp_identifier.",
    // CCDUtils✔️✔️:         "_pdbx_chem_comp_descriptor.",
    // CCDUtils✔️✔️:     ]
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     # Check if the input file is a mmCIF file
    // CCDUtils✔️✔️:     if "_entry." in categories:
    // CCDUtils✔️✔️:         raise CCDUtilsError(
    // CCDUtils✔️✔️:             f"Cannot process macromolecule file. Supports only ligands in CIF format"
    // CCDUtils✔️✔️:         )
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     # Check mandatory fields
    // CCDUtils✔️✔️:     missing_mandatory = [f for f in mandatory_fields if f not in categories]
    // CCDUtils✔️✔️:     if missing_mandatory:
    // CCDUtils✔️✔️:         raise CCDUtilsError(
    // CCDUtils✔️✔️:             f"Missing mandatory categories: {', '.join(missing_mandatory)}; cannot process input file."
    // CCDUtils✔️✔️:         )
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     # Check optional fields
    // CCDUtils✔️✔️:     missing_optional = [f for f in optional_fields if f not in categories]
    // CCDUtils✔️✔️:     if missing_optional:
    // CCDUtils✔️✔️:         return f"missing: {', '.join(missing_optional)}"
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     return None  # Explicitly return None if everything is fine
    // Gemmi cifdoc.hpp 918-939
    // Gemmi✔️✔️: inline std::vector<std::string> Block::get_mmcif_category_names() const {
    // Gemmi✔️✔️:   std::vector<std::string> cats;
    // Gemmi✔️✔️:   for (const Item& item : items) {
    // Gemmi✔️✔️:     const std::string* tag = nullptr;
    // Gemmi✔️✔️:     if (item.type == ItemType::Pair)
    // Gemmi✔️✔️:       tag = &item.pair[0];
    // Gemmi✔️✔️:     else if (item.type == ItemType::Loop && !item.loop.tags.empty())
    // Gemmi✔️✔️:       tag = &item.loop.tags[0];
    // Gemmi✔️✔️:     if (tag)
    // Gemmi✔️✔️:       for (auto j = cats.rbegin(); j != cats.rend(); ++j)
    // Gemmi✔️✔️:         if (gemmi::starts_with(*tag, *j)) {
    // Gemmi✔️✔️:           tag = nullptr;
    // Gemmi✔️✔️:           break;
    // Gemmi✔️✔️:         }
    // Gemmi✔️✔️:     if (tag) {
    // Gemmi✔️✔️:       size_t dot = tag->find('.');
    // Gemmi✔️✔️:       if (dot != std::string::npos)
    // Gemmi✔️✔️:         cats.emplace_back(*tag, 0, dot + 1);
    // Gemmi✔️✔️:     }
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:   return cats;
    // Gemmi✔️✔️: }
    // Gemmi supplies distinct literal names. The six fixed membership
    // queries take O(category count) total without another owned set.
    let present = |key: &str| categories.iter().any(|name| name == key);
    if present("_entry.") {
        return Err(Error::Macromolecule);
    }
    let missing = |fields: &[&str]| {
        fields
            .iter()
            .copied()
            .filter(|key| !present(key))
            .collect::<Vec<_>>()
            .join(", ")
    };
    let mandatory = missing(&["_chem_comp.", "_chem_comp_atom."]);
    if !mandatory.is_empty() {
        return Err(Error::MissingCategories(mandatory));
    }
    let optional = missing(&[
        "_chem_comp_bond.",
        "_pdbx_chem_comp_identifier.",
        "_pdbx_chem_comp_descriptor.",
    ]);
    Ok(if optional.is_empty() {
        Vec::new()
    } else {
        vec![format!("missing: {optional}")]
    })
}

// All columns requested in this reader are required. Gemmi rejects a missing
// value during normal document reading. Guard syntax-only blocks as well.
pub(super) fn value<'a>(row: &CifRow<'a>, column: usize) -> Result<&'a CifValue, Error> {
    // Gemmi cifdoc.hpp 717-727
    // Gemmi✔️✔️: inline std::string& Table::Row::value_at_unsafe(int pos) {
    // Gemmi✔️✔️:   Loop* loop = tab.get_loop();
    // Gemmi✔️✔️:   if (row_index == -1) { // tags
    // Gemmi✔️✔️:     if (loop)
    // Gemmi✔️✔️:       return loop->tags.at(pos);
    // Gemmi✔️✔️:     return tab.bloc.items[pos].pair[0];
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:   if (loop)
    // Gemmi✔️✔️:     return loop->values.at(loop->width() * row_index + pos);
    // Gemmi✔️✔️:   return tab.bloc.items[pos].pair[1];
    // Gemmi✔️✔️: }
    row.get(column).ok_or(Error::MissingValue { column })
}

fn formal_charge(input: &str, row: usize) -> Result<i8, Error> {
    // CCDUtils helpers/conversions.py 19,30-33
    // CCDUtils❗✔️: def str_to_int(i):
    // CCDUtils❗✔️:     try:
    // CCDUtils❗✔️:         return int(i)
    // CCDUtils❗✔️:     except ValueError:
    // CCDUtils❗✔️:         return 0
    // RDKit Atom.h 216,419
    // RDKit✔️✔️:   void setFormalCharge(int what) { d_formalCharge = what; }
    // RDKit✔️✔️:   std::int8_t d_formalCharge;
    // CPython 3.13.12 int rejects malformed strings and more than 4300
    // decimal digits with ValueError. The Boost.Python argument conversion
    // then checks C long (LP64) and int, before RDKit stores a signed byte.
    // Check syntax before range in linear time, even for an overflowing prefix.
    let Some(number) = numeric_text(input) else {
        return Ok(0);
    };
    let digits = number.strip_prefix(['+', '-']).unwrap_or(&number);
    if digits.is_empty() || digits.len() > 4300 || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Ok(0);
    }
    let long = number.parse::<i64>().map_err(|_| Error::ChargeOverflow {
        row,
        message: "Python int too large to convert to C long",
    })?;
    let int = i32::try_from(long).map_err(|_| Error::ChargeOverflow {
        row,
        message: if long < 0 {
            "bad numeric conversion: negative overflow"
        } else {
            "bad numeric conversion: positive overflow"
        },
    })?;
    Ok(int as i8)
}

fn parse_atoms(block: &CifBlock) -> Result<Vec<Atom>, Error> {
    // CCDUtils core/ccd_reader.py 195,204-236
    // CCDUtils✔️✔️: def _parse_pdb_atoms(mol, cif_block):
    // CCDUtils✔️✔️:     if "_chem_comp_atom." not in cif_block.get_mmcif_category_names():
    // CCDUtils✔️✔️:         return
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     atoms = cif_block.find(
    // CCDUtils✔️✔️:         "_chem_comp_atom.",
    // CCDUtils✔️✔️:         ["atom_id", "type_symbol", "alt_atom_id", "pdbx_leaving_atom_flag", "charge"],
    // CCDUtils✔️✔️:     )
    // CCDUtils✔️✔️:     for row in atoms:
    // CCDUtils✔️✔️:         atom_id = cif.as_string(row["_chem_comp_atom.atom_id"])
    // CCDUtils✔️✔️:         element = cif.as_string(row["_chem_comp_atom.type_symbol"])
    // CCDUtils✔️✔️:         alt_atom_id = cif.as_string(row["_chem_comp_atom.alt_atom_id"])
    // CCDUtils✔️✔️:         leaving_atom = cif.as_string(row["_chem_comp_atom.pdbx_leaving_atom_flag"])
    // CCDUtils✔️✔️:         charge = cif.as_string(row["_chem_comp_atom.charge"])
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         element = element if len(element) == 1 else element[0] + element[1].lower()
    // CCDUtils✔️✔️:         isotope = None
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         if element == "D":
    // CCDUtils✔️✔️:             element = "H"
    // CCDUtils✔️✔️:             isotope = 2
    // CCDUtils✔️✔️:         elif element == "X":
    // CCDUtils✔️✔️:             element = "*"
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         atom = rdkit.Chem.Atom(element)
    // CCDUtils✔️✔️:         atom.SetProp("name", atom_id)
    // CCDUtils✔️✔️:         atom.SetProp("alt_name", alt_atom_id)
    // CCDUtils✔️✔️:         atom.SetBoolProp("leaving_atom", leaving_atom == "Y")
    // CCDUtils✔️✔️:         atom.SetFormalCharge(conversions.str_to_int(charge))
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         if isotope is not None:
    // CCDUtils✔️✔️:             atom.SetIsotope(isotope)
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         mol.AddAtom(atom)
    // RDKit Atom.cpp 193-196,235-250,660
    // RDKit✔️✔️: Atom::Atom(const std::string &what) : RDProps() {
    // RDKit✔️✔️:   d_atomicNum = PeriodicTable::getTable()->getAtomicNumber(what);
    // RDKit✔️✔️:   initAtom();
    // RDKit✔️✔️: };
    // RDKit✔️✔️: void Atom::initAtom() {
    // RDKit✔️✔️:   df_isAromatic = false;
    // RDKit✔️✔️:   df_noImplicit = false;
    // RDKit✔️✔️:   d_numExplicitHs = 0;
    // RDKit✔️✔️:   d_numRadicalElectrons = 0;
    // RDKit✔️✔️:   d_formalCharge = 0;
    // RDKit✔️✔️:   d_index = 0;
    // RDKit✔️✔️:   d_isotope = 0;
    // RDKit✔️✔️:   d_chiralTag = CHI_UNSPECIFIED;
    // RDKit✔️✔️:   d_hybrid = UNSPECIFIED;
    // RDKit✔️✔️:   dp_mol = nullptr;
    // RDKit✔️✔️:   dp_monomerInfo = nullptr;
    // RDKit✔️✔️:
    // RDKit✔️✔️:   d_implicitValence = -1;
    // RDKit✔️✔️:   d_explicitValence = -1;
    // RDKit✔️✔️: }
    // RDKit✔️✔️: void Atom::setIsotope(unsigned int what) { d_isotope = what; }
    // RDKit Wrap/Atom.cpp 50-54
    // RDKit✔️✔️: template <class T>
    // RDKit✔️✔️: void AtomSetProp(const Atom *atom, const std::string &key, const T &val) {
    // RDKit✔️✔️:   // std::cerr<<"asp: "<<atom<<" " << key<<" - " << val << std::endl;
    // RDKit✔️✔️:   atom->setProp<T>(key, val);
    // RDKit✔️✔️: }
    // RDKit Wrap/Mol.cpp 196-199
    // RDKit✔️✔️:   int AddAtom(Atom *atom) {
    // RDKit✔️✔️:     PRECONDITION(atom, "bad atom");
    // RDKit✔️✔️:     return addAtom(atom, true, false);
    // RDKit✔️✔️:   };
    // RDKit ROMol.cpp 377-401
    // RDKit✔️✔️: unsigned int ROMol::addAtom(Atom *atom_pin, bool updateLabel,
    // RDKit✔️✔️:                             bool takeOwnership) {
    // RDKit✔️✔️:   PRECONDITION(atom_pin, "null atom passed in");
    // RDKit✔️✔️:   PRECONDITION(!takeOwnership || !atom_pin->hasOwningMol() ||
    // RDKit✔️✔️:                    &atom_pin->getOwningMol() == this,
    // RDKit✔️✔️:                "cannot take ownership of an atom which already has an owner");
    // RDKit✔️✔️:   Atom *atom_p;
    // RDKit✔️✔️:   if (!takeOwnership) {
    // RDKit✔️✔️:     atom_p = atom_pin->copy();
    // RDKit✔️✔️:   } else {
    // RDKit✔️✔️:     atom_p = atom_pin;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:
    // RDKit✔️✔️:   atom_p->setOwningMol(this);
    // RDKit✔️✔️:   auto which = boost::add_vertex(d_graph);
    // RDKit✔️✔️:   d_graph[which] = atom_p;
    // RDKit✔️✔️:   atom_p->setIdx(which);
    // RDKit✔️✔️:   if (updateLabel) {
    // RDKit✔️✔️:     replaceAtomBookmark(atom_p, ci_RIGHTMOST_ATOM);
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   for (auto &conf : d_confs) {
    // RDKit✔️✔️:     conf->setAtomPos(which, RDGeom::Point3D(0.0, 0.0, 0.0));
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   return rdcast<unsigned int>(which);
    // RDKit✔️✔️: };
    // Mandatory category presence was checked first. Use the complete
    // five-column projection or zero rows, as in Gemmi Block::find. Read
    // fields by their projected positions and move each property into its
    // row. No conformers exist yet when indices are assigned.
    let table = block.find(
        "_chem_comp_atom.",
        &[
            "atom_id",
            "type_symbol",
            "alt_atom_id",
            "pdbx_leaving_atom_flag",
            "charge",
        ],
    )?;
    let mut atoms = Vec::with_capacity(table.len());
    for (index, row) in table.iter().enumerate() {
        let name = value(&row, 0)?.decoded();
        let mut symbol = value(&row, 1)?.decoded();
        let alt_name = value(&row, 2)?.decoded();
        let leaving = value(&row, 3)?.decoded();
        let charge = value(&row, 4)?.decoded();
        let mut chars = symbol.chars();
        let first = chars.next().ok_or(Error::EmptyElement { row: index })?;
        if let Some(second) = chars.next() {
            symbol.truncate(first.len_utf8());
            symbol.extend(second.to_lowercase());
        }
        let deuterium = symbol == "D";
        let symbol = match symbol.as_str() {
            "D" => "H",
            "X" => "*",
            other => other,
        };
        let number = rdkit_atomic_number_from_symbol(symbol)
            .map_err(|source| Error::Element { row: index, source })?;
        let element = Element::from_atomic_number(number).expect("validated periodic table index");
        let mut atom = AtomSpec::new(element)
            .with_prop("name", name)?
            .with_prop("alt_name", alt_name)?
            .with_prop("leaving_atom", leaving == "Y")?
            .with_formal_charge(formal_charge(&charge, index)?);
        if deuterium {
            atom = atom.with_isotope(2);
        }
        atoms.push(Atom::from_spec(AtomId::new(index), atom));
    }
    Ok(atoms)
}

fn coordinate(raw: &str) -> f64 {
    // CCDUtils helpers/conversions.py 36,47-50
    // CCDUtils❗✔️: def str_to_float(f):
    // CCDUtils❗✔️:     try:
    // CCDUtils❗✔️:         return float(f)
    // CCDUtils❗✔️:     except ValueError:
    // CCDUtils❗✔️:         return 0.0
    // Keep quotes and null markers. The Python float constructor sees the
    // raw token, so quoted numerals follow the ValueError branch.
    numeric_text(raw)
        .and_then(|text| text.parse().ok())
        .unwrap_or(0.0)
}

fn setup_conformer(
    table: &CifTable<'_>,
    columns: [usize; 3],
    name: &str,
    id: usize,
) -> Result<Conformer3D, Error> {
    // CCDUtils core/ccd_reader.py 269,280-301
    // CCDUtils✔️✔️: def _setup_pdb_conformer(atoms, label, name):
    // CCDUtils✔️✔️:     if not atoms:
    // CCDUtils✔️✔️:         return
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     conformer = rdkit.Chem.Conformer(len(atoms))
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     for row in atoms:
    // CCDUtils✔️✔️:         x = conversions.str_to_float(
    // CCDUtils✔️✔️:             row["_chem_comp_atom.{}".format(label.format("x"))]
    // CCDUtils✔️✔️:         )
    // CCDUtils✔️✔️:         y = conversions.str_to_float(
    // CCDUtils✔️✔️:             row["_chem_comp_atom.{}".format(label.format("y"))]
    // CCDUtils✔️✔️:         )
    // CCDUtils✔️✔️:         z = conversions.str_to_float(
    // CCDUtils✔️✔️:             row["_chem_comp_atom.{}".format(label.format("z"))]
    // CCDUtils✔️✔️:         )
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         atom_position = rdkit.Chem.rdGeometry.Point3D(x, y, z)
    // CCDUtils✔️✔️:         conformer.SetAtomPosition(row.row_index, atom_position)
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     conformer.SetProp("name", name)
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     return conformer
    // RDKit Conformer.h 54-55,119-127,154
    // RDKit✔️✔️:   Conformer(unsigned int numAtoms)
    // RDKit✔️✔️:       : d_positions(numAtoms, RDGeom::Point3D(0.0, 0.0, 0.0)) {}
    // RDKit✔️✔️:   inline void setAtomPos(unsigned int atomId, const RDGeom::Point3D &position) {
    // RDKit✔️✔️:     if (atomId == std::numeric_limits<unsigned int>::max()) {
    // RDKit✔️✔️:       throw ValueErrorException("atom index overflow");
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:     if (atomId >= d_positions.size()) {
    // RDKit✔️✔️:       d_positions.resize(atomId + 1, RDGeom::Point3D(0.0, 0.0, 0.0));
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:     d_positions[atomId] = position;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   bool df_is3D{true};                // is this a 3D conformation?
    // RDKit Wrap/Conformer.cpp 116-123
    // RDKit✔️✔️: void SetAtomPos(Conformer *conf, unsigned int aid, python::object loc) {
    // RDKit✔️✔️:   // const std::vector<double> &loc) {
    // RDKit✔️✔️:   unsigned int dim = python::len(loc);
    // RDKit✔️✔️:   CHECK_INVARIANT(dim == 3, "");
    // RDKit✔️✔️:   PySequenceHolder<double> pdata(loc);
    // RDKit✔️✔️:   RDGeom::Point3D pt(pdata[0], pdata[1], pdata[2]);
    // RDKit✔️✔️:   conf->setAtomPos(aid, pt);
    // RDKit✔️✔️: }
    // RDKit Wrap/props.hpp 390-394
    // RDKit✔️✔️: template <class RDOb, class T>
    // RDKit✔️✔️: void MolSetProp(const RDOb &mol, const std::string &key, const T &val,
    // RDKit✔️✔️:                 bool computed = false) {
    // RDKit✔️✔️:   mol.setProp(key, val, computed);
    // RDKit✔️✔️: }
    // The table's presence has already been checked. Indices increase by
    // one, so each position can be appended in its final row in O(1).
    let mut positions = Vec::with_capacity(table.len());
    for row in table.iter() {
        let axis = |i| value(&row, i).map(|token| coordinate(token.raw()));
        positions.push([axis(columns[0])?, axis(columns[1])?, axis(columns[2])?]);
    }
    Ok(Conformer3D::new(id, positions, true).with_prop("name", name))
}

fn parse_conformers(block: &CifBlock, count: usize) -> Result<CoordinateBlock, Error> {
    // CCDUtils core/ccd_reader.py 239,248-266
    // CCDUtils✔️✔️: def _parse_pdb_conformers(mol, cif_block):
    // CCDUtils✔️✔️:     if "_chem_comp_atom." not in cif_block.get_mmcif_category_names():
    // CCDUtils✔️✔️:         return
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     required_fields = [
    // CCDUtils✔️✔️:         "model_Cartn_x",
    // CCDUtils✔️✔️:         "model_Cartn_y",
    // CCDUtils✔️✔️:         "model_Cartn_z",
    // CCDUtils✔️✔️:         "pdbx_model_Cartn_x_ideal",
    // CCDUtils✔️✔️:         "pdbx_model_Cartn_y_ideal",
    // CCDUtils✔️✔️:         "pdbx_model_Cartn_z_ideal",
    // CCDUtils✔️✔️:     ]
    // CCDUtils✔️✔️:     atoms = cif_block.find("_chem_comp_atom.", required_fields)
    // CCDUtils✔️✔️:     ideal = _setup_pdb_conformer(
    // CCDUtils✔️✔️:         atoms, "pdbx_model_Cartn_{}_ideal", ConformerType.Ideal.name
    // CCDUtils✔️✔️:     )
    // CCDUtils✔️✔️:     model = _setup_pdb_conformer(atoms, "model_Cartn_{}", ConformerType.Model.name)
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     mol.AddConformer(ideal, assignId=True)
    // CCDUtils✔️✔️:     mol.AddConformer(model, assignId=True)
    // CCDUtils core/models.py 61,72-73
    // CCDUtils✔️✔️: class ConformerType(IntEnum):
    // CCDUtils✔️✔️:     Ideal = 1
    // CCDUtils✔️✔️:     Model = 2
    // Gemmi cifdoc.hpp 357,733-735
    // Gemmi✔️✔️:   bool ok() const { return !positions.empty(); }
    // Gemmi✔️✔️: inline size_t Table::length() const {
    // Gemmi✔️✔️:   return loop_item ? loop_item->loop.length() : (positions.empty() ? 0 : 1);
    // Gemmi✔️✔️: }
    // RDKit Wrap/Mol.cpp 95-99
    // RDKit❗✔️: unsigned int AddMolConformer(ROMol &mol, Conformer *conf,
    // RDKit❗✔️:                              bool assignId = false) {
    // RDKit❗✔️:   auto *nconf = new Conformer(*conf);
    // RDKit❗✔️:   return mol.addConformer(nconf, assignId);
    // RDKit❗✔️: }
    // RDKit ROMol.cpp 678-694
    // RDKit✔️✔️: unsigned int ROMol::addConformer(Conformer *conf, bool assignId) {
    // RDKit✔️✔️:   PRECONDITION(conf, "bad conformer");
    // RDKit✔️✔️:   PRECONDITION(conf->getNumAtoms() == this->getNumAtoms(),
    // RDKit✔️✔️:                "Number of atom mismatch");
    // RDKit✔️✔️:   if (assignId) {
    // RDKit✔️✔️:     int maxId = -1;
    // RDKit✔️✔️:     for (auto cptr : d_confs) {
    // RDKit✔️✔️:       maxId = std::max((int)(cptr->getId()), maxId);
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:     maxId++;
    // RDKit✔️✔️:     conf->setId((unsigned int)maxId);
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   conf->setOwningMol(this);
    // RDKit✔️✔️:   CONFORMER_SPTR nConf(conf);
    // RDKit✔️✔️:   d_confs.push_back(nConf);
    // RDKit✔️✔️:   return conf->getId();
    // RDKit✔️✔️: }
    // A missing required column gives a false Table. CCDUtils returns None
    // from both setup calls and the native wrapper dereferences it (signal
    // 11 on the pinned build). Stop at this undefined boundary. A present
    // zero-row loop still creates both conformers.
    let table = block.find(
        "_chem_comp_atom.",
        &[
            "model_Cartn_x",
            "model_Cartn_y",
            "model_Cartn_z",
            "pdbx_model_Cartn_x_ideal",
            "pdbx_model_Cartn_y_ideal",
            "pdbx_model_Cartn_z_ideal",
        ],
    )?;
    if !table.is_present() {
        return Err(Error::MissingConformerTable {
            block: block.name().to_owned(),
        });
    }
    // On a new molecule the successive max-ID-plus-one values are 0 and 1.
    // Both independently allocated arrays move into the only 3D collection.
    let ideal = setup_conformer(&table, [3, 4, 5], "Ideal", 0)?;
    let model = setup_conformer(&table, [0, 1, 2], "Model", 1)?;
    ideal.validate_for_atom_count(count)?;
    model.validate_for_atom_count(count)?;
    Ok(CoordinateBlock {
        conformers_3d: vec![ideal, model],
        source_coordinate_dim: Some(CoordinateDimension::ThreeD),
        ..Default::default()
    })
}

fn bond_order(token: &str) -> Option<BondOrder> {
    // CCDUtils helpers/helper.py 33,43-50
    // CCDUtils✔️✔️: def bond_pdb_order(value_order):
    // CCDUtils✔️✔️:     if value_order.casefold() == "sing":
    // CCDUtils✔️✔️:         return rdkit.Chem.rdchem.BondType(1)
    // CCDUtils✔️✔️:     if value_order.casefold() == "doub":
    // CCDUtils✔️✔️:         return rdkit.Chem.rdchem.BondType(2)
    // CCDUtils✔️✔️:     if value_order.casefold() == "trip":
    // CCDUtils✔️✔️:         return rdkit.Chem.rdchem.BondType(3)
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     return None
    // In CPython 3.13 (Unicode 15.1), U+017F is the only non-ASCII
    // scalar whose casefold is a substring of any of these three keys.
    // This exhausts the possible matches without allocating folded strings.
    if token.eq_ignore_ascii_case("sing")
        || token
            .strip_prefix('ſ')
            .is_some_and(|suffix| suffix.eq_ignore_ascii_case("ing"))
    {
        Some(BondOrder::Single)
    } else if token.eq_ignore_ascii_case("doub") {
        Some(BondOrder::Double)
    } else if token.eq_ignore_ascii_case("trip") {
        Some(BondOrder::Triple)
    } else {
        None
    }
}

fn parse_bonds(
    block: &CifBlock,
    atoms: &mut [Atom],
    neighbors: &mut [Vec<NeighborRef>],
    errors: &mut Vec<String>,
) -> Result<Vec<Bond>, Error> {
    // CCDUtils core/ccd_reader.py 304,313-349
    // CCDUtils✔️✔️: def _parse_pdb_bonds(mol, cif_block, errors):
    // CCDUtils✔️✔️:     if (
    // CCDUtils✔️✔️:         "_chem_comp_atom." not in cif_block.get_mmcif_category_names()
    // CCDUtils✔️✔️:         or "_chem_comp_bond." not in cif_block.get_mmcif_category_names()
    // CCDUtils✔️✔️:     ):
    // CCDUtils✔️✔️:         return
    // CCDUtils✔️✔️:     atoms = cif_block.find("_chem_comp_atom.", ["atom_id"])
    // CCDUtils✔️✔️:     bonds = cif_block.find(
    // CCDUtils✔️✔️:         "_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"]
    // CCDUtils✔️✔️:     )
    // CCDUtils✔️✔️:     atom_indices = {
    // CCDUtils✔️✔️:         atom_id: atom_index
    // CCDUtils✔️✔️:         for atom_index, _atom_id in enumerate(
    // CCDUtils✔️✔️:             atoms.find_column("_chem_comp_atom.atom_id")
    // CCDUtils✔️✔️:         ) if (atom_id := cif.as_string(_atom_id))
    // CCDUtils✔️✔️:     }
    // CCDUtils✔️✔️:     for index, row in enumerate(bonds):
    // CCDUtils✔️✔️:         atom_1 = cif.as_string(row["_chem_comp_bond.atom_id_1"])
    // CCDUtils✔️✔️:         atom_2 = cif.as_string(row["_chem_comp_bond.atom_id_2"])
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         try:
    // CCDUtils✔️✔️:             atom_1_id = atom_indices[atom_1]
    // CCDUtils✔️✔️:             atom_2_id = atom_indices[atom_2]
    // CCDUtils✔️✔️:             bond_order = helper.bond_pdb_order(cif.as_string(row["_chem_comp_bond.value_order"]))
    // CCDUtils✔️✔️:             if bond_order is None:
    // CCDUtils✔️✔️:                 errors.append(
    // CCDUtils✔️✔️:                     f"""Unknown bond order {cif.as_string(row['_chem_comp_bond.value_order'])} in
    // CCDUtils✔️✔️:                     {index} entry in _chem_comp_bond"""
    // CCDUtils✔️✔️:                 )
    // CCDUtils✔️✔️:                 continue
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:             mol.AddBond(atom_1_id, atom_2_id, bond_order)
    // CCDUtils✔️✔️:         except KeyError:
    // CCDUtils✔️✔️:             errors.append(
    // CCDUtils✔️✔️:                 f"Missing atom in {index} entry in _chem_comp_bond"
    // CCDUtils✔️✔️:             )
    // CCDUtils✔️✔️:         except RuntimeError:
    // CCDUtils✔️✔️:             errors.append(f"Duplicit bond {atom_1} - {atom_2}")
    // Gemmi cifdoc.hpp 414-428
    // Gemmi✔️✔️:   int find_column_position(const std::string& tag) const {
    // Gemmi✔️✔️:     std::string lctag = gemmi::to_lower(tag);
    // Gemmi✔️✔️:     Row tag_row = const_cast<Table*>(this)->tags();
    // Gemmi✔️✔️:     for (int pos : positions) {
    // Gemmi✔️✔️:       const std::string& v = tag_row.value_at_unsafe(pos);
    // Gemmi✔️✔️:       if (v.length() == lctag.length() ? gemmi::iequal(v, lctag)
    // Gemmi✔️✔️:                                        : gemmi::iequal_from(v, prefix_length, lctag))
    // Gemmi✔️✔️:         return pos;
    // Gemmi✔️✔️:     }
    // Gemmi✔️✔️:     fail("Column name not found: " + tag);
    // Gemmi✔️✔️:   }
    // Gemmi✔️✔️:
    // Gemmi✔️✔️:   Column find_column(const std::string& tag) {
    // Gemmi✔️✔️:     return column_at_pos(find_column_position(tag));
    // Gemmi✔️✔️:   }
    // RDKit Wrap/Mol.cpp 192-195
    // RDKit✔️✔️:   int AddBond(unsigned int begAtomIdx, unsigned int endAtomIdx,
    // RDKit✔️✔️:               Bond::BondType order = Bond::UNSPECIFIED) {
    // RDKit✔️✔️:     return addBond(begAtomIdx, endAtomIdx, order);
    // RDKit✔️✔️:   };
    // Category guards ran in validation and the caller. An absent atom_id
    // projection fails at find_column even when the bond table has no rows.
    // Build one last-occurrence map. Insertion through the existing RWMol
    // order overload preserves direction and checks only the begin adjacency
    // for duplicates. Storage is linear in names, accepted edges and errors.
    let names = block.find("_chem_comp_atom.", &["atom_id"])?;
    let table = block.find(
        "_chem_comp_bond.",
        &["atom_id_1", "atom_id_2", "value_order"],
    )?;
    if !names.is_present() {
        return Err(Error::MissingAtomId);
    }
    let mut indices = HashMap::with_capacity(names.len());
    for (index, row) in names.iter().enumerate() {
        let name = value(&row, 0)?.decoded();
        if !name.is_empty() {
            indices.insert(name, AtomId::new(index));
        }
    }
    let mut bonds = Vec::with_capacity(table.len());
    for (index, row) in table.iter().enumerate() {
        let first = value(&row, 0)?.decoded();
        let second = value(&row, 1)?.decoded();
        let (Some(&begin), Some(&end)) = (indices.get(&first), indices.get(&second)) else {
            errors.push(format!("Missing atom in {index} entry in _chem_comp_bond"));
            continue;
        };
        let token = value(&row, 2)?.decoded();
        let Some(order) = bond_order(&token) else {
            // The triple-quoted message includes a space before the newline.
            errors.push(format!("Unknown bond order {token} in \n                    {index} entry in _chem_comp_bond"));
            continue;
        };
        match add_source_bond_order(
            atoms,
            &mut bonds,
            SourceBondNeighbors {
                original: None,
                appended: neighbors,
            },
            None,
            begin,
            end,
            order,
        ) {
            Ok(_) => {}
            Err(
                TopologyEditError::DuplicateBond { .. }
                | TopologyEditError::AtomOutOfRange { .. }
                | TopologyEditError::InvalidResult(TopologyValidationError::SelfLoopBond { .. }),
            ) => {
                errors.push(format!("Duplicit bond {first} - {second}"));
            }
            Err(error) => return Err(error.into()),
        }
    }
    Ok(bonds)
}

fn handle_implicit_hydrogens(atoms: &mut [Atom], neighbors: &[Vec<NeighborRef>]) {
    // CCDUtils core/ccd_reader.py 352,359-370
    // CCDUtils✔️✔️: def _handle_implicit_hydrogens(mol):
    // CCDUtils✔️✔️:     for atom in mol.GetAtoms():
    // CCDUtils✔️✔️:         if atom.GetAtomicNum() == 1:
    // CCDUtils✔️✔️:             continue
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         no_Hs = True
    // CCDUtils✔️✔️:         for bond in atom.GetBonds():
    // CCDUtils✔️✔️:             other = bond.GetOtherAtom(atom)
    // CCDUtils✔️✔️:             if other.GetAtomicNum() == 1:
    // CCDUtils✔️✔️:                 no_Hs = False
    // CCDUtils✔️✔️:                 break
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         atom.SetNoImplicit(no_Hs)
    // RDKit Wrap/Atom.cpp 77-83
    // RDKit✔️✔️: python::tuple AtomGetBonds(Atom *atom) {
    // RDKit✔️✔️:   python::list res;
    // RDKit✔️✔️:   for (auto bond : atom->getOwningMol().atomBonds(atom)) {
    // RDKit✔️✔️:     res.append(python::ptr(bond));
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   return python::tuple(res);
    // RDKit✔️✔️: }
    // RDKit Bond.cpp 88-97,130-134
    // RDKit✔️✔️: unsigned int Bond::getOtherAtomIdx(const unsigned int thisIdx) const {
    // RDKit✔️✔️:   if (d_beginAtomIdx == thisIdx) {
    // RDKit✔️✔️:     return d_endAtomIdx;
    // RDKit✔️✔️:   } else if (d_endAtomIdx == thisIdx) {
    // RDKit✔️✔️:     return d_beginAtomIdx;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   // This "precondition" would check exactly the same that is checked
    // RDKit✔️✔️:   // above, but no need to be redundant, so just throw.
    // RDKit✔️✔️:   POSTCONDITION(false, "bad index");
    // RDKit✔️✔️: }
    // RDKit✔️✔️: Atom *Bond::getOtherAtom(Atom const *what) const {
    // RDKit✔️✔️:   PRECONDITION(dp_mol != nullptr, "no owning molecule for bond");
    // RDKit✔️✔️:
    // RDKit✔️✔️:   return dp_mol->getAtomWithIdx(getOtherAtomIdx(what->getIdx()));
    // RDKit✔️✔️: };
    // RDKit Atom.h 146,220
    // RDKit✔️✔️:   int getAtomicNum() const { return d_atomicNum; }
    // RDKit✔️✔️:   void setNoImplicit(bool what) { df_noImplicit = what; }
    // Ordered endpoints in the insertion adjacency already identify each
    // opposite atom. Only accepted bonds enter this O(atoms + bonds) pass.
    for (index, adjacent) in neighbors.iter().enumerate() {
        if atoms[index].atomic_number() == 1 {
            continue;
        }
        let no_h = !adjacent
            .iter()
            .any(|entry| atoms[entry.atom_index].atomic_number() == 1);
        atoms[index].set_no_implicit(no_h);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ccd::CcdDocument;
    use cosmolkit_model::PropertyValue;

    const ATOMS: &str = "data_Q
_chem_comp.id OTHER
loop_
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.alt_atom_id
_chem_comp_atom.pdbx_leaving_atom_flag
_chem_comp_atom.charge
_chem_comp_atom.model_Cartn_x
_chem_comp_atom.model_Cartn_y
_chem_comp_atom.model_Cartn_z
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
";

    const BONDS: &str = "loop_
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
";

    fn read(text: &str) -> Result<CcdMoleculeParts, Error> {
        let document = CcdDocument::from_cif(text).unwrap();
        ccd_molecule_parts(document.block(0).unwrap())
    }

    #[test]
    fn ccd_category_errors_precede_graph_construction() {
        assert!(matches!(
            read("data_Q\n_entry.id Q\n"),
            Err(Error::Macromolecule)
        ));
        assert_eq!(
            read("data_Q\n_CHEM_COMP.id Q\n").unwrap_err().to_string(),
            "Missing mandatory categories: _chem_comp., _chem_comp_atom.; cannot process input file."
        );
        let empty = read(ATOMS).unwrap();
        assert_eq!(
            empty.warnings,
            ["missing: _chem_comp_bond., _pdbx_chem_comp_identifier., _pdbx_chem_comp_descriptor."]
        );
        assert!(empty.topology.atoms.is_empty());
        assert_eq!(empty.coordinates.conformers_3d.len(), 2);
        assert!(
            empty
                .coordinates
                .conformers_3d
                .iter()
                .all(|c| c.coordinates().is_empty())
        );
    }

    #[test]
    fn ccd_two_named_conformers_use_raw_tokens_in_atom_order() {
        let parts = read(&format!("{ATOMS}A C 'A 1' N ' +١_٢ ' '3' 4.2(1) 1_0 -0 1e309 1e-999\nB CL . y -1 1 2 3 4 5 0.123456789\n")).unwrap();
        let atoms = &parts.topology.atoms;
        assert_eq!(atoms[0].prop("name"), Some(&PropertyValue::from("A")));
        assert_eq!(atoms[0].prop("alt_name"), Some(&PropertyValue::from("A 1")));
        assert_eq!(atoms[0].formal_charge(), 12);
        assert_eq!(atoms[1].element(), Element::CL);
        assert_eq!(atoms[1].formal_charge(), -1);
        assert_eq!(atoms[1].prop("alt_name"), Some(&PropertyValue::from("")));
        assert_eq!(
            atoms[1].prop("leaving_atom"),
            Some(&PropertyValue::Bool(false))
        );
        let conformers = &parts.coordinates.conformers_3d;
        assert_eq!(conformers.len(), 2);
        for (id, name) in ["Ideal", "Model"].into_iter().enumerate() {
            let c = &conformers[id];
            assert_eq!(c.id(), id);
            assert!(c.is_3d());
            assert_eq!(c.props()[b"name".as_slice()].as_str().unwrap(), name);
        }
        let ideal = conformers[0].coordinates();
        assert_eq!(
            ideal[0].map(f64::to_bits),
            [-0.0_f64, f64::INFINITY, 0.0].map(f64::to_bits)
        );
        assert_eq!(ideal[1], [4.0, 5.0, 0.123456789]);
        assert_eq!(
            conformers[1].coordinates(),
            &[[0.0, 0.0, 10.0], [1.0, 2.0, 3.0]]
        );
    }

    #[test]
    fn ccd_absent_axes_and_incomplete_atom_table_are_distinct_failures() {
        let text = format!("{ATOMS}A C A N 0 1 2 3 4 5 6\n");
        assert!(matches!(
            read(&text.replace("model_Cartn_y_ideal", "other")),
            Err(Error::MissingConformerTable { .. })
        ));
        assert!(matches!(
            read(&text.replace(".charge", ".other")),
            Err(Error::Coordinate(CoordinateValidationError::RowCount {
                conformer: 0,
                rows: 1,
                atom_count: 0,
                ..
            }))
        ));
    }

    #[test]
    fn ccd_atom_symbol_and_charge_conversion_boundaries() {
        let atom = |symbol: &str| read(&format!("{ATOMS}A {symbol} ? N . 1 2 3 4 5 6\n"));
        assert!(matches!(atom("?"), Err(Error::EmptyElement { row: 0 })));
        assert!(matches!(atom("c"), Err(Error::Element { row: 0, .. })));
        assert_eq!(
            atom("PBO").unwrap().topology.atoms[0].element(),
            Element::PB
        );
        assert_eq!(formal_charge("128", 0).unwrap(), -128);
        assert_eq!(formal_charge("-129", 0).unwrap(), 127);
        assert_eq!(formal_charge("1__2", 0).unwrap(), 0);
        assert_eq!(formal_charge(&"9".repeat(4301), 0).unwrap(), 0);
        for (charge, expected) in [
            ("2147483648", "bad numeric conversion: positive overflow"),
            ("-2147483649", "bad numeric conversion: negative overflow"),
            (
                "9223372036854775808",
                "Python int too large to convert to C long",
            ),
        ] {
            assert_eq!(formal_charge(charge, 0).unwrap_err().to_string(), expected);
        }
    }

    #[test]
    fn ccd_last_named_endpoint_diagnostics_and_hydrogen_neighbors() {
        let text = format!(
            "{ATOMS}A O A N 0 1 0 0 1 0 0
D1 D ? Y ? 2 0 0 2 0 0
A C B N 0 3 0 0 3 0 0
X1 X X1 N bad 4 0 0 4 0 0
H1 H H1 N . 5 0 0 5 0 0
. N . N 0 6 0 0 6 0 0
{BONDS}A . OTHER
A D1 siNG
D1 A DOUB
X1 X1 SING
X1 H1 AROM
H1 X1 SING
X1 A trip
A MISSING SING
"
        );
        let parts = read(&text).unwrap();
        assert_eq!(
            parts.warnings,
            ["missing: _pdbx_chem_comp_identifier., _pdbx_chem_comp_descriptor."]
        );
        assert_eq!(
            parts.errors,
            [
                "Missing atom in 0 entry in _chem_comp_bond",
                "Duplicit bond D1 - A",
                "Duplicit bond X1 - X1",
                "Unknown bond order AROM in \n                    4 entry in _chem_comp_bond",
                "Missing atom in 7 entry in _chem_comp_bond",
            ]
        );
        let atoms = &parts.topology.atoms;
        assert_eq!(atoms[1].element(), Element::H);
        assert_eq!(atoms[1].isotope(), Some(2));
        assert_eq!(
            atoms[1].prop("leaving_atom"),
            Some(&PropertyValue::Bool(true))
        );
        assert_eq!(atoms[3].element(), Element::DUMMY);
        assert_eq!(atoms[3].formal_charge(), 0);
        assert_eq!(
            atoms.iter().map(Atom::no_implicit).collect::<Vec<_>>(),
            [true, false, false, false, false, true]
        );
        let edges = parts
            .topology
            .bonds
            .iter()
            .map(|bond| (bond.begin().index(), bond.end().index(), bond.order()))
            .collect::<Vec<_>>();
        assert_eq!(
            edges,
            [
                (2, 1, BondOrder::Single),
                (4, 3, BondOrder::Single),
                (3, 2, BondOrder::Triple)
            ]
        );
        assert_eq!(bond_order("ſING"), Some(BondOrder::Single));
        assert_eq!(bond_order("doub"), Some(BondOrder::Double));
    }
}
