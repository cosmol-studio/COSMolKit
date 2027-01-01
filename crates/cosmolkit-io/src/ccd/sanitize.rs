//! Adapted from PDBe CCDUtils 2.0.1, revision
//! 3c7e7e694c1fbaf59d9d4ad77d67aacb70e57597, Apache-2.0.
//! Copyright 2021 EMBL - European Bioinformatics Institute.
//! Python anchors refer to pdbeccdutils/helpers/mol_tools.py unless noted.
//! RDKit 2026.09.3 paths are relative to Code/GraphMol/.

use super::{CcdMoleculeError, CcdMoleculeParts};
use cosmolkit_core::{
    RingInfo, SanitizeError, SanitizeOperations, SanitizeParams, StructureTagParams,
    assign_stereochemistry_from_3d, detect_chemistry_problems,
    source_kekulize_preserving_aromatic_flags, source_sanitize_attempt,
    source_update_property_cache,
};
use cosmolkit_model::{Conformer3D, MoleculeProperties, TopologyBlock};

/// Working ring state and the result of the first sanitization attempt.
#[doc(hidden)]
#[derive(Debug)]
pub struct CcdSanitization {
    pub sanitized: bool,
    pub rings: Option<RingInfo>,
}

/// Prepare a detached graph for the CCD reader's optional stereo assignment.
#[doc(hidden)]
pub fn ccd_sanitize(
    mut parts: CcdMoleculeParts,
) -> Result<(CcdMoleculeParts, CcdSanitization), CcdMoleculeError> {
    // CCDUtils core/ccd_reader.py 174-177
    // CCDUtils✔️✔️:     if sanitize:
    // CCDUtils✔️✔️:         sanitized_result = mol_tools.sanitize(mol)
    // CCDUtils✔️✔️:         mol, sanitized, sanitization_error = sanitized_result.mol, sanitized_result.status, sanitized_result.errors
    // CCDUtils✔️✔️:         errors.extend(sanitization_error)
    // CCDUtils helpers/mol_tools.py 72,85-92
    // CCDUtils✔️✔️: def sanitize(rwmol):
    // CCDUtils✔️🔝:     mol_copy = rdkit.Chem.RWMol(rwmol)
    // The caller relinquishes the unpublished D1 result. Its unique storage
    // can serve as mol_copy, saving one O(atoms + bonds + coordinates) copy.
    // CCDUtils✔️✔️:     sanitised = True
    // CCDUtils✔️✔️:     errors = []
    // CCDUtils✔️✔️:     with rdkit.Chem.rdBase.BlockLogs():
    // CCDUtils✔️✔️:         sanity_issues = rdkit.Chem.SanitizeMol(mol_copy, catchErrors=True)
    // CCDUtils✔️✔️:         if sanity_issues:
    // CCDUtils✔️✔️:             chem_problems = rdkit.Chem.DetectChemistryProblems(mol_copy)
    // CCDUtils✔️✔️:             errors.extend([f"{error.GetType()}: {error.Message()}" for error in chem_problems])
    // RDKit Wrap/MolOps.cpp 406-423,1257-1260
    // RDKit❗✔️: MolOps::SanitizeFlags sanitizeMol(ROMol &mol, boost::uint64_t sanitizeOps,
    // RDKit❗✔️:                                   bool catchErrors) {
    // RDKit❗✔️:   auto &wmol = static_cast<RWMol &>(mol);
    // RDKit❗✔️:   unsigned int operationThatFailed;
    // RDKit❗✔️:   if (catchErrors) {
    // RDKit❗✔️:     try {
    // RDKit❗✔️:       MolOps::sanitizeMol(wmol, operationThatFailed, sanitizeOps);
    // RDKit❗✔️:     } catch (const MolSanitizeException &) {
    // RDKit❗✔️:       // this really should not be necessary, but at some point it
    // RDKit❗✔️:       // started to be required with VC++17. Doesn't seem like it does
    // RDKit❗✔️:       // any harm.
    // RDKit❗✔️:     } catch (...) {
    // RDKit❗✔️:     }
    // RDKit❗✔️:   } else {
    // RDKit❗✔️:     MolOps::sanitizeMol(wmol, operationThatFailed, sanitizeOps);
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return static_cast<MolOps::SanitizeFlags>(operationThatFailed);
    // RDKit❗✔️: }
    // RDKit❗✔️:         "SanitizeMol", sanitizeMol,
    // RDKit❗✔️:         (python::arg("mol"), python::arg("sanitizeOps") = MolOps::SANITIZE_ALL,
    // RDKit❗✔️:          python::arg("catchErrors") = false),
    // RDKit❗✔️:         docString.c_str());
    // _parse_pdb_mmcif replaces its fresh molecule with the result and never
    // reads the original again. Moving these unique parts gives all attempts
    // the same private working state, without copying the graph or coordinates.
    // On a fatal error both the working graph and its diagnostics are dropped.
    // CK representation failures propagate separately from chemistry exceptions.
    let topology = &mut parts.topology;
    let properties = &mut parts.properties;
    let mut rings = None;
    let sanitized =
        match source_sanitize_attempt(topology, properties, &mut rings, SanitizeOperations::ALL) {
            Ok(()) => true,
            Err(failure) if failure.is_source_chemistry_failure() => {
                // Detect on the state at failure. An exception in detection
                // propagates before entering CCDUtils' retry handler.
                append_chemistry_diagnostics(topology, &mut parts.errors)?;
                recover(topology, properties, &mut rings)?;
                false
            }
            Err(error) => return Err(error.into()),
        };
    // CCDUtils helpers/mol_tools.py 106
    // CCDUtils✔️✔️:         rdkit.Chem.Kekulize(mol_copy)
    // RDKit Wrap/MolOps.cpp 425-429,1868-1871
    // RDKit❗✔️: void kekulizeMol(ROMol &mol, bool clearAromaticFlags = false,
    // RDKit❗✔️:                  bool canonical = true) {
    // RDKit❗✔️:   auto &wmol = static_cast<RWMol &>(mol);
    // RDKit❗✔️:   MolOps::Kekulize(wmol, clearAromaticFlags, canonical);
    // RDKit❗✔️: }
    // RDKit❗✔️:     python::def("Kekulize", kekulizeMol,
    // RDKit❗✔️:                 (python::arg("mol"), python::arg("clearAromaticFlags") = false,
    // RDKit❗✔️:                  python::arg("canonical") = true),
    // RDKit❗✔️:                 docString.c_str());
    // The Python defaults preserve aromatic flags while assigning canonical
    // Kekule orders. This call is unconditional and outside the catch.
    source_kekulize_preserving_aromatic_flags(topology, &mut rings)?;
    Ok((parts, CcdSanitization { sanitized, rings }))
}

fn append_chemistry_diagnostics(
    topology: &TopologyBlock,
    errors: &mut Vec<String>,
) -> Result<(), SanitizeError> {
    // CCDUtils helpers/mol_tools.py 91-92
    // CCDUtils✔️✔️:             chem_problems = rdkit.Chem.DetectChemistryProblems(mol_copy)
    // CCDUtils✔️✔️:             errors.extend([f"{error.GetType()}: {error.Message()}" for error in chem_problems])
    // RDKit Wrap/MolOps.cpp 914-922,3340-3342
    // RDKit❗✔️: python::tuple detectChemistryProblemsHelper(const ROMol &mol,
    // RDKit❗✔️:                                             unsigned int sanitizeOps) {
    // RDKit❗✔️:   auto probs = MolOps::detectChemistryProblems(mol, sanitizeOps);
    // RDKit❗✔️:   python::list res;
    // RDKit❗✔️:   for (const auto &exc_ptr : probs) {
    // RDKit❗✔️:     res.append(boost::shared_ptr<MolSanitizeException>(exc_ptr->copy()));
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return python::tuple(res);
    // RDKit❗✔️: }
    // RDKit❗✔️:         "DetectChemistryProblems", detectChemistryProblemsHelper,
    // RDKit❗✔️:         (python::arg("mol"), python::arg("sanitizeOps") = MolOps::SANITIZE_ALL),
    // RDKit❗✔️:         docString.c_str());
    // RDKit Wrap/rdchem.cpp 135-139
    // RDKit❗✔️:   python::class_<MolSanitizeException>("_cppMolSanitizeException",
    // RDKit❗✔️:                                        "exception arising from sanitization",
    // RDKit❗✔️:                                        python::no_init)
    // RDKit❗✔️:       .def("Message", &MolSanitizeException::what, python::args("self"))
    // RDKit❗✔️:       .def("GetType", &MolSanitizeException::getType, python::args("self"));
    // RDKit SanitException.h 34
    // RDKit❗✔️:   const char *what() const noexcept override { return d_msg.c_str(); }
    // The core detector owns the inspection copy and exception sequence.
    // Format each message once, preserving whitespace and source order.
    let report = detect_chemistry_problems(topology, &SanitizeParams::default())?;
    errors.extend(
        report
            .problems
            .into_iter()
            .map(|problem| format!("{}: {}", problem.source_exception_type(), problem.error)),
    );
    Ok(())
}

fn recover(
    topology: &mut TopologyBlock,
    properties: &mut MoleculeProperties,
    rings: &mut Option<RingInfo>,
) -> Result<(), SanitizeError> {
    // CCDUtils helpers/mol_tools.py 93-104
    // CCDUtils✔️✔️:             try:
    // CCDUtils✔️✔️:                 mol_copy.UpdatePropertyCache(strict=False)
    // CCDUtils✔️✔️:                 rdkit.Chem.SanitizeMol(
    // CCDUtils✔️✔️:                     mol_copy,
    // CCDUtils✔️✔️:                     sanitizeOps=rdkit.Chem.SanitizeFlags.SANITIZE_ALL ^ rdkit.Chem.SanitizeFlags.SANITIZE_PROPERTIES
    // CCDUtils✔️✔️:                     )
    // CCDUtils✔️✔️:             except Exception:
    // CCDUtils✔️✔️:                 rdkit.Chem.SanitizeMol(mol_copy,
    // CCDUtils✔️✔️:                 sanitizeOps=rdkit.Chem.SanitizeFlags.SANITIZE_CLEANUP
    // CCDUtils✔️✔️:                 )
    // CCDUtils✔️✔️:             finally:
    // CCDUtils✔️✔️:                 sanitised = False
    // RDKit Wrap/Mol.cpp 871-874
    // RDKit❗✔️:         .def("UpdatePropertyCache", &ROMol::updatePropertyCache,
    // RDKit❗✔️:              (python::arg("self"), python::arg("strict") = true),
    // RDKit❗✔️:              "Regenerates computed properties like implicit valence and ring "
    // RDKit❗✔️:              "information.\n\n")
    // RDKit ROMol.cpp 618-625
    // RDKit❗✔️: void ROMol::updatePropertyCache(bool strict) {
    // RDKit❗✔️:   for (auto atom : atoms()) {
    // RDKit❗✔️:     atom->updatePropertyCache(strict);
    // RDKit❗✔️:   }
    // RDKit❗✔️:   for (auto bond : bonds()) {
    // RDKit❗✔️:     bond->updatePropertyCache(strict);
    // RDKit❗✔️:   }
    // RDKit❗✔️: }
    // Both operations share the source's try block. A failed cache update
    // bypasses the extended pass. Keep prior mutations for the cleanup-only
    // attempt, whose own exceptions escape. No extra graph copy per retry.
    let retry = source_update_property_cache(topology, false).and_then(|()| {
        source_sanitize_attempt(
            topology,
            properties,
            rings,
            SanitizeOperations::ALL_EXCEPT_PROPERTIES,
        )
    });
    match retry {
        Err(failure) if failure.is_source_chemistry_failure() => {
            source_sanitize_attempt(topology, properties, rings, SanitizeOperations::CLEANUP)
        }
        result => result,
    }
}

/// Apply CCDUtils' 3D perception step. The second return value tells the
/// combined facade whether to continue with CIP labeling.
#[doc(hidden)]
pub fn ccd_assign_stereochemistry(
    mut parts: CcdMoleculeParts,
    state: &mut CcdSanitization,
) -> Result<(CcdMoleculeParts, bool), CcdMoleculeError> {
    // CCDUtils helpers/mol_tools.py 117-118,125-126
    // CCDUtils✔️✔️:         if conformer_id != -1:
    // CCDUtils✔️✔️:             rdkit.Chem.rdmolops.AssignStereochemistryFrom3D(mol_copy, conformer_id)
    // CCDUtils✔️✔️:         else:
    // CCDUtils✔️✔️:             errors.append("DegenerateConformerException: Missing coordinates in both Ideal and Model conformers")
    // RDKit Wrap/MolOps.cpp 2385-2389
    // RDKit✔️✔️:     python::def("AssignStereochemistryFrom3D",
    // RDKit✔️✔️:                 MolOps::assignStereochemistryFrom3D,
    // RDKit✔️✔️:                 (python::arg("mol"), python::arg("confId") = -1,
    // RDKit✔️✔️:                  python::arg("replaceExistingTags") = true),
    // RDKit✔️✔️:                 docString.c_str());
    // Preserve the first sanitize result even if neither conformer qualifies.
    // R1 needs the original sequence for default-conformer lookups, including
    // when Model supplies the selected geometry. Move only the working graph.
    let conformers = &parts.coordinates.conformers_3d;
    let Some(conformer_id) = stereo_conformer_id(conformers, parts.topology.atoms.len())? else {
        parts.errors.push(
            "DegenerateConformerException: Missing coordinates in both Ideal and Model conformers"
                .into(),
        );
        return Ok((parts, false));
    };
    parts.topology = assign_stereochemistry_from_3d(
        parts.topology,
        conformers,
        &mut parts.properties,
        &mut state.rings,
        &StructureTagParams {
            conformer_id,
            ..Default::default()
        },
    )?;
    Ok((parts, true))
}

fn stereo_conformer_id(
    conformers: &[Conformer3D],
    atom_count: usize,
) -> Result<Option<i32>, CcdMoleculeError> {
    // CCDUtils helpers/mol_tools.py 107-115,133-137
    // CCDUtils✔️✔️:         # find correct conformer to assign stereochemistry
    // CCDUtils✔️✔️:         # ideal conformer comes first
    // CCDUtils✔️✔️:         conformer_id = -1
    // CCDUtils✔️✔️:         conformer_types = [ConformerType.Ideal, ConformerType.Model]
    // CCDUtils✔️✔️:         for conf_type in conformer_types:
    // CCDUtils✔️✔️:             conformer = get_conformer(mol_copy, conf_type)
    // CCDUtils✔️✔️:             if not is_degenerate_conformer(conformer):
    // CCDUtils✔️✔️:                 conformer_id = conformer.GetId()
    // CCDUtils✔️✔️:                 break
    // CCDUtils✔️✔️: def get_conformer(rwmol, c_type):
    // CCDUtils✔️✔️:     """Returns requested Conformer from mol"""
    // CCDUtils✔️✔️:     for conformer in rwmol.GetConformers():
    // CCDUtils✔️✔️:         if conformer.GetProp("name") == c_type.name:
    // CCDUtils✔️✔️:             return conformer
    // CCDUtils core/models.py 61,72-73
    // CCDUtils✔️✔️: class ConformerType(IntEnum):
    // CCDUtils✔️✔️:     Ideal = 1
    // CCDUtils✔️✔️:     Model = 2
    // RDKit Wrap/Mol.cpp 143-148
    // RDKit✔️✔️: ConformerIterSeq *GetMolConformers(const ROMOL_SPTR &mol) {
    // RDKit✔️✔️:   auto res =
    // RDKit✔️✔️:       new ConformerIterSeq(mol, mol->beginConformers(), mol->endConformers(),
    // RDKit✔️✔️:                            ConformerCountFunctor(mol));
    // RDKit✔️✔️:   return res;
    // RDKit✔️✔️: }
    // RDKit Wrap/Conformer.cpp 230-233
    // RDKit✔️✔️:         .def(
    // RDKit✔️✔️:             "GetProp", GetPyProp<Conformer>,
    // RDKit✔️✔️:             (python::arg("self"), python::arg("key"),
    // RDKit✔️✔️:              python::arg("autoConvert") = false),
    // RDKit Wrap/props.hpp 258-272,353-356
    // RDKit✔️✔️: template <class RDOb>
    // RDKit✔️✔️: PyObject *GetPyPropImpl(const RDOb *obj, const std::string &key,
    // RDKit✔️✔️:                         bool autoConvert, python::object *default_val_ptr) {
    // RDKit✔️✔️:   python::object pobj;
    // RDKit✔️✔️:   if (!autoConvert) {
    // RDKit✔️✔️:     std::string res;
    // RDKit✔️✔️:     if (obj->getPropIfPresent(key, res)) {
    // RDKit✔️✔️:       return rawPy(res);
    // RDKit✔️✔️:     } else if (default_val_ptr && !obj->hasProp(key)) {
    // RDKit✔️✔️:       return rawPy(*default_val_ptr);
    // RDKit✔️✔️:     } else {
    // RDKit✔️✔️:       PyErr_SetString(PyExc_KeyError, key.c_str());
    // RDKit✔️✔️:       return nullptr;
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:   } else {
    // RDKit✔️✔️: template <class RDOb>
    // RDKit✔️✔️: PyObject *GetPyProp(const RDOb *obj, const std::string &key, bool autoConvert) {
    // RDKit✔️✔️:   return GetPyPropImpl(obj, key, autoConvert, nullptr);
    // RDKit✔️✔️: }
    // RDKit Conformer.h 134
    // RDKit✔️✔️:   inline unsigned int getId() const { return d_id; }
    // D1 only stores 3D rows. Search from the beginning for each name.
    // A missing property fails before the geometry exception handler.
    // Stop at the first matching row for each name, even if degenerate.
    for expected in ["Ideal", "Model"] {
        for conformer in conformers {
            let id = conformer.id();
            let name = conformer
                .props()
                .get(b"name".as_slice())
                .ok_or(CcdMoleculeError::MissingConformerName { id })?;
            if name.as_bytes() == expected.as_bytes() {
                if !is_degenerate(conformer, atom_count) {
                    return i32::try_from(id)
                        .map(Some)
                        .map_err(|_| CcdMoleculeError::ConformerIdOverflow { id });
                }
                break;
            }
        }
    }
    Ok(None)
}

fn is_degenerate(conformer: &Conformer3D, atom_count: usize) -> bool {
    // CCDUtils helpers/mol_tools.py 36,43,56-69
    // CCDUtils✔️✔️: empty_coords = rdkit.Chem.rdGeometry.Point3D(0, 0, 0)
    // CCDUtils✔️✔️: def is_degenerate_conformer(conformer):
    // CCDUtils✔️✔️:     counter = 0
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     try:
    // CCDUtils✔️✔️:         for i in range(conformer.GetNumAtoms()):
    // CCDUtils✔️✔️:             pos = conformer.GetAtomPosition(i)
    // CCDUtils✔️✔️:             if pos.Distance(empty_coords) == 0.0:
    // CCDUtils✔️✔️:                 counter += 1
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:             if counter > 1:
    // CCDUtils✔️✔️:                 return True
    // CCDUtils✔️✔️:     except Exception:  # Conformer does not exist
    // CCDUtils✔️✔️:         return True
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     return False
    // RDKit Conformer.h 140-142
    // RDKit✔️✔️:   inline unsigned int getNumAtoms() const {
    // RDKit✔️✔️:     return rdcast<unsigned int>(d_positions.size());
    // RDKit✔️✔️:   }
    // RDKit Wrap/Conformer.cpp 33-36
    // RDKit✔️✔️: RDGeom::Point3D GetAtomPos(const Conformer *conf, unsigned int aid) {
    // RDKit✔️✔️:   RDGeom::Point3D res = conf->getAtomPos(aid);
    // RDKit✔️✔️:   return res;
    // RDKit✔️✔️: }
    // RDKit Conformer.cpp 31-37
    // RDKit✔️✔️: const RDGeom::Point3D &Conformer::getAtomPos(unsigned int atomId) const {
    // RDKit✔️✔️:   if (dp_mol) {
    // RDKit✔️✔️:     PRECONDITION(dp_mol->getNumAtoms() == d_positions.size(), "");
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   URANGE_CHECK(atomId, d_positions.size());
    // RDKit✔️✔️:   return d_positions.at(atomId);
    // RDKit✔️✔️: }
    // RDKit ../Geometry/Wrap/Point.cpp 56-60,160-161
    // RDKit✔️✔️: double point3Ddist(const Point3D &pt1, const Point3D &pt2) {
    // RDKit✔️✔️:   Point3D tpt(pt1);
    // RDKit✔️✔️:   tpt -= pt2;
    // RDKit✔️✔️:   return tpt.length();
    // RDKit✔️✔️: }
    // RDKit✔️✔️:         .def("Distance", point3Ddist, python::args("self", "pt2"),
    // RDKit✔️✔️:              "Distance from this point to another point")
    // RDKit ../Geometry/point.h 118-123,158-161
    // RDKit✔️✔️:   constexpr Point3D &operator-=(const Point3D &other) {
    // RDKit✔️✔️:     x -= other.x;
    // RDKit✔️✔️:     y -= other.y;
    // RDKit✔️✔️:     z -= other.z;
    // RDKit✔️✔️:     return *this;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   double length() const override {
    // RDKit✔️✔️:     double res = x * x + y * y + z * z;
    // RDKit✔️✔️:     return sqrt(res);
    // RDKit✔️✔️:   }
    // The position precondition can fail only on a nonempty iteration.
    // Retain the binary64 sum of squares, including underflow and NaN.
    // Subtracting the zero vector leaves each component unchanged. At most
    // two linear coordinate scans are needed with constant extra storage.
    let positions = conformer.coordinates();
    if !positions.is_empty() && positions.len() != atom_count {
        return true;
    }
    let mut zeros = 0;
    for &[x, y, z] in positions {
        if (x * x + y * y + z * z).sqrt() == 0.0 {
            zeros += 1;
            if zeros > 1 {
                return true;
            }
        }
    }
    false
}

// Adapted from OpenFF Toolkit 74c1f0863d19fc59e7e3d819ac372065f3329c9b (MIT).
// Copyright (c) 2016-2019 Open Force Field Initiative.
type Center = (cosmolkit_model::AtomId, cosmolkit_model::CipDescriptor);

/// Read declarations in the same CIF loop and row order as parse_atoms.
fn visit_declared_centers(
    block: &crate::cif::CifBlock,
    graph: &TopologyBlock,
    mut errors: Option<&mut Vec<String>>,
    mut visit: impl FnMut(&cosmolkit_model::Atom, cosmolkit_model::CipDescriptor),
) {
    use cosmolkit_model::CipDescriptor::{R, S};
    // utilities/make_substructure_dict/_cif_to_substructure_dict.py:222
    // OpenFF❗✔️:         stereochemistry = [None if x == "N" else x for x in cif_entry_data["_chem_comp_atom.pdbx_stereo_config"]]
    // CK additionally treats CIF nulls as absent and diagnoses invalid values.
    // Selecting both tags together prevents pairing a separate, equally long
    // loop with the atom rows by accident.
    let table = match block.find("_chem_comp_atom.", &["atom_id", "pdbx_stereo_config"]) {
        Ok(table) if table.is_present() && table.len() == graph.atoms.len() => table,
        Ok(_) => {
            if let Some(errors) = errors {
                errors.push("Missing or misaligned _chem_comp_atom.pdbx_stereo_config".into());
            }
            return;
        }
        Err(error) => {
            if let Some(errors) = errors {
                errors.push(error.to_string());
            }
            return;
        }
    };
    for (atom, row) in graph.atoms.iter().zip(table.iter()) {
        let Some(value) = row.get(1) else {
            continue;
        };
        if value.is_null() {
            continue;
        }
        let target = match value.decoded().to_ascii_uppercase().as_str() {
            "R" => R,
            "S" => S,
            "N" => continue,
            other => {
                if let Some(errors) = errors.as_deref_mut() {
                    errors.push(format!(
                        "CCD atom {}: invalid pdbx_stereo_config {other:?}",
                        atom.id().index()
                    ));
                }
                continue;
            }
        };
        visit(atom, target);
    }
}

/// Compare only explicit, comparable R/S pairs after coordinate perception.
/// No inference, fallback or edits to the molecule are performed here.
#[doc(hidden)]
pub fn check_declared_centers(block: &crate::cif::CifBlock, parts: &mut CcdMoleculeParts) {
    use cosmolkit_model::CipDescriptor::{R, S};
    visit_declared_centers(block, &parts.topology, None, |atom, declared| {
        let Ok(Some(actual @ (R | S))) = atom.cip_descriptor() else {
            return;
        };
        if actual != declared {
            let name = atom
                .prop("name")
                .and_then(|v| v.as_string().ok())
                .and_then(|s| s.as_str().ok())
                .unwrap_or("?");
            parts.warnings.push(format!(
                "CCD atom {name}: declared {}, coordinate-derived {}",
                declared.as_str(),
                actual.as_str()
            ));
        }
    });
}

/// Recover local tetrahedral tags without deriving stereo from coordinates.
#[doc(hidden)]
pub fn assign_declared_centers(
    parts: &mut CcdMoleculeParts,
    state: &mut CcdSanitization,
    block: &crate::cif::CifBlock,
) -> Result<Vec<Center>, cosmolkit_core::LegacyStereoError> {
    use cosmolkit_model::{
        ChiralTag::{TetrahedralCcw as CCW, TetrahedralCw as CW, Unspecified},
        CipDescriptor,
    };
    let mut targets = Vec::new();
    visit_declared_centers(
        block,
        &parts.topology,
        Some(&mut parts.errors),
        |atom, target| targets.push((atom.id(), target)),
    );
    if targets.is_empty() {
        return Ok(targets);
    }
    let graph = &mut parts.topology;
    let valence = cosmolkit_core::ValenceAssignment::from_source_atoms(&graph.atoms);
    let rings = match &mut state.rings {
        Some(rings) => rings,
        None => state.rings.insert(cosmolkit_core::fast_find_rings(graph)?),
    };
    // openff/toolkit/utils/rdkit_wrapper.py:2377-2380,2424-2447.
    // OpenFF❗✔️:             if atom.stereochemistry == "S":
    // OpenFF❗✔️:                 rdatom.SetChiralTag(Chem.CHI_TETRAHEDRAL_CW)
    // OpenFF❗✔️:             elif atom.stereochemistry == "R":
    // OpenFF❗✔️:                 rdatom.SetChiralTag(Chem.CHI_TETRAHEDRAL_CCW)
    // Seed all centers before the first perception pass, including dependent ligands.
    for &(id, target) in &targets {
        graph.atoms[id.index()].set_chiral_tag(if target == CipDescriptor::S { CW } else { CCW });
    }
    // OpenFF❗✔️:             rdatom.SetChiralTag(Chem.CHI_TETRAHEDRAL_CW)
    // OpenFF❗✔️:             Chem.AssignStereochemistry(rdmol, force=True, cleanIt=True)
    // OpenFF❗✔️:             if rdatom.HasProp("_CIPCode") and rdatom.GetProp("_CIPCode") == atom.stereochemistry:
    // OpenFF❗✔️:                 continue
    // OpenFF❗✔️:             rdatom.SetChiralTag(Chem.CHI_TETRAHEDRAL_CCW)
    // OpenFF❗✔️:             Chem.AssignStereochemistry(rdmol, force=True, cleanIt=True)
    // OpenFF❗✔️:             if rdatom.HasProp("_CIPCode") and rdatom.GetProp("_CIPCode") == atom.stereochemistry:
    // OpenFF❗✔️:                 continue
    // At most two forced legacy assignments per center, on the same owned graph.
    let mut updates = Vec::new();
    for &(id, target) in &targets {
        for tag in [CW, CCW] {
            graph.atoms[id.index()].set_chiral_tag(tag);
            let mut replacement = None;
            updates.clear();
            cosmolkit_core::assign_legacy_stereochemistry_source(
                graph,
                &valence,
                rings,
                None,
                true,
                false,
                &mut replacement,
                &mut updates,
            )?;
            if let Some(update) = replacement {
                *rings = update;
            }
            let atom = &mut graph.atoms[id.index()];
            if atom.cip_descriptor() == Ok(Some(target)) {
                break;
            }
            atom.set_chiral_tag(Unspecified);
        }
    }
    // Unlike OpenFF's undefined-stereo fallback, never force _CIPCode. Require
    // independent labels from the final modern CIP pass on the assembled graph.
    for atom in &mut graph.atoms {
        atom.clear_prop("_CIPCode")?;
    }
    Ok(targets)
}

#[cfg(test)]
mod tests {
    use super::*;
    use BondOrder::{Aromatic, Double, Single};
    use cosmolkit_core::KekulizeError;
    use cosmolkit_model::{
        Atom, AtomId, AtomSpec, Bond, BondId, BondOrder, BondSpec, Element, Hybridization,
        PropertyValue,
    };

    // Exercise the detached helper at the same boundary as mol_tools.sanitize.
    // No conformer or stereo work is involved in this portion of the reader.
    fn graph(elements: &[Element], edges: &[(usize, usize, BondOrder)]) -> CcdMoleculeParts {
        let atoms = elements
            .iter()
            .enumerate()
            .map(|(id, &element)| {
                Atom::from_spec(
                    AtomId::new(id),
                    AtomSpec::new(element).with_no_implicit(true),
                )
            })
            .collect();
        let bonds = edges
            .iter()
            .enumerate()
            .map(|(id, &(a, b, order))| {
                Bond::from_spec(
                    BondId::new(id),
                    BondSpec::new(AtomId::new(a), AtomId::new(b), order)
                        .with_aromatic(order == Aromatic),
                )
            })
            .collect();
        CcdMoleculeParts {
            topology: TopologyBlock::try_from_parts(atoms, bonds, vec![], vec![]).unwrap(),
            coordinates: Default::default(),
            properties: Default::default(),
            warnings: Vec::new(),
            errors: Vec::new(),
        }
    }

    #[test]
    fn ccd_conformer_selection_checks_name_priority_and_exact_origin_distance() {
        let named = |id, name: &str, x| {
            Conformer3D::new(id, vec![[0.0; 3], [x, 0.0, 0.0]], true).with_prop("name", name)
        };
        let mut rows = [named(7, "Model", 1.0), named(4, "Ideal", 1e-100)];
        assert_eq!(stereo_conformer_id(&rows, 2).unwrap(), Some(4));
        rows[1] = named(4, "Ideal", 1e-200);
        assert_eq!(stereo_conformer_id(&rows, 2).unwrap(), Some(7));
        rows[1] = named(4, "Ideal", f64::NAN);
        assert_eq!(stereo_conformer_id(&rows, 2).unwrap(), Some(4));
        rows[0] = Conformer3D::new(7, Vec::new(), true);
        assert!(matches!(
            stereo_conformer_id(&rows, 2),
            Err(CcdMoleculeError::MissingConformerName { id: 7 })
        ));
    }

    #[test]
    fn ccd_degenerate_conformers_skip_stereo_without_changing_sanitized_status() {
        let mut parts = graph(&[Element::C, Element::C], &[]);
        parts.errors.push("Duplicit bond A - A".into());
        for (id, name) in ["Ideal", "Model"].into_iter().enumerate() {
            parts
                .coordinates
                .conformers_3d
                .push(Conformer3D::new(id, vec![[0.0; 3]; 2], true).with_prop("name", name));
        }
        let (parts, mut state) = ccd_sanitize(parts).unwrap();
        let (parts, assign_cip) = ccd_assign_stereochemistry(parts, &mut state).unwrap();
        assert!(state.sanitized);
        assert!(!assign_cip);
        assert_eq!(parts.properties.prop("_StereochemDone"), None);
        assert_eq!(
            parts.errors,
            [
                "Duplicit bond A - A",
                "DegenerateConformerException: Missing coordinates in both Ideal and Model conformers",
            ]
        );
    }

    #[test]
    fn ccd_sanitize_keeps_aromatic_flags_on_canonical_kekule_orders() {
        let parts = graph(
            &[Element::C; 6],
            &[
                (0, 1, Double),
                (1, 2, Single),
                (2, 3, Double),
                (3, 4, Single),
                (4, 5, Double),
                (5, 0, Single),
            ],
        );
        let (parts, result) = ccd_sanitize(parts).unwrap();
        assert!(result.sanitized);
        assert!(parts.errors.is_empty());
        assert_eq!(result.rings.unwrap().num_rings(), 1);
        assert_eq!(
            parts.properties.prop("numArom"),
            Some(&PropertyValue::Int(1))
        );
        assert!(parts.properties.is_prop_computed("numArom").unwrap());
        assert!(parts.topology.atoms.iter().all(Atom::is_aromatic));
        assert!(parts.topology.bonds.iter().all(Bond::is_aromatic));
        assert_eq!(
            parts
                .topology
                .bonds
                .iter()
                .map(Bond::order)
                .collect::<Vec<_>>(),
            [Single, Double, Single, Double, Single, Double]
        );
    }

    #[test]
    fn ccd_sanitize_retry_retains_cleanup_and_appends_every_valence_problem() {
        let mut parts = graph(
            &[
                Element::N,
                Element::O,
                Element::O,
                Element::C,
                Element::F,
                Element::F,
            ],
            &[
                (0, 1, Double),
                (0, 2, Double),
                (0, 3, Single),
                (4, 5, Double),
            ],
        );
        parts
            .errors
            .push("Missing atom in 4 entry in _chem_comp_bond".into());
        let (parts, result) = ccd_sanitize(parts).unwrap();
        assert!(!result.sanitized);
        assert_eq!(
            parts.errors,
            [
                "Missing atom in 4 entry in _chem_comp_bond",
                "AtomValenceException: Explicit valence for atom # 4 F, 2, is greater than permitted",
                "AtomValenceException: Explicit valence for atom # 5 F, 2, is greater than permitted",
            ]
        );
        let atoms = &parts.topology.atoms;
        assert_eq!(atoms[0].formal_charge(), 1);
        assert_eq!(atoms[1].formal_charge(), -1);
        assert_eq!(parts.topology.bonds[0].order(), Single);
        assert_eq!(atoms[3].radical_electrons(), 3);
        assert_eq!(atoms[5].source_valence_facts().explicit_valence, 2);
        assert_eq!(
            parts.properties.prop("numArom"),
            Some(&PropertyValue::Int(0))
        );
        assert_eq!(result.rings.unwrap().num_rings(), 0);
    }

    #[test]
    fn ccd_sanitize_cleanup_only_after_second_organometallic_failure() {
        // C(-127) makes the effective atomic number exceed the periodic table.
        // Detection skips organometallic cleanup, so there is no diagnostic.
        let mut parts = graph(&[Element::C], &[]);
        parts.topology.atoms[0].set_formal_charge(-127);
        let (parts, result) = ccd_sanitize(parts).unwrap();
        assert!(!result.sanitized);
        assert!(parts.errors.is_empty());
        assert!(result.rings.is_none());
        assert_eq!(parts.properties.prop("numArom"), None);
        let atom = &parts.topology.atoms[0];
        assert_eq!(atom.source_valence_facts().explicit_valence, 0);
        assert_eq!(atom.source_valence_facts().implicit_valence, 0);
        assert_eq!(atom.radical_electrons(), 0);
        assert_eq!(atom.hybridization(), Hybridization::Unspecified);
    }

    // D1 only inserts single, double or triple bonds. Supply the aromatic
    // state directly to distinguish mutations of a failed Kekulize attempt
    // from the original input at the CCDUtils helper boundary.
    fn aromatic_five(no_implicit: bool) -> CcdMoleculeParts {
        let mut parts = graph(
            &[Element::C; 5],
            &[
                (0, 1, Aromatic),
                (1, 2, Aromatic),
                (2, 3, Aromatic),
                (3, 4, Aromatic),
                (4, 0, Aromatic),
            ],
        );
        for atom in &mut parts.topology.atoms {
            atom.set_aromatic(true);
            atom.set_no_implicit(no_implicit);
        }
        parts
    }

    #[test]
    fn ccd_sanitize_detection_sees_the_failed_kekulization_state() {
        let parts = aromatic_five(false);
        let (parts, result) = ccd_sanitize(parts).unwrap();
        assert!(!result.sanitized);
        assert!(parts.errors.is_empty());
        assert_eq!(result.rings.unwrap().num_rings(), 1);
        assert!(
            parts
                .topology
                .bonds
                .iter()
                .all(|bond| bond.order() == Single && !bond.is_aromatic())
        );
        assert_eq!(
            parts.properties.prop("numArom"),
            Some(&PropertyValue::Int(0))
        );
    }

    #[test]
    fn ccd_sanitize_valence_then_kekulization_diagnostics_survive_cleanup_only() {
        let (c, f) = (Element::C, Element::F);
        let mut parts = graph(
            &[f, c, f, f, f, f, c, c, c, c, c],
            &[
                (0, 1, Single),
                (1, 2, Single),
                (1, 3, Single),
                (1, 4, Single),
                (1, 5, Single),
                (6, 7, Aromatic),
                (7, 8, Aromatic),
                (8, 9, Aromatic),
                (9, 10, Aromatic),
                (10, 6, Aromatic),
            ],
        );
        for (id, atom) in parts.topology.atoms.iter_mut().enumerate() {
            atom.set_no_implicit(false);
            atom.set_aromatic(id >= 6);
        }
        let (parts, result) = ccd_sanitize(parts).unwrap();
        assert!(!result.sanitized);
        assert_eq!(
            parts.errors,
            [
                "AtomValenceException: Explicit valence for atom # 1 C, 5, is greater than permitted",
                "KekulizeException: Can't kekulize mol.  Unkekulized atoms: 6 7 8 9 10",
            ]
        );
        assert_eq!(parts.properties.prop("numArom"), None);
        assert_eq!(result.rings.unwrap().num_rings(), 1);
        assert!(
            parts.topology.bonds[5..]
                .iter()
                .all(|bond| bond.order() == Single && bond.is_aromatic())
        );
    }

    #[test]
    fn ccd_sanitize_final_kekulization_failure_propagates() {
        let parts = aromatic_five(true);
        let CcdMoleculeError::Sanitize(SanitizeError::Kekulize {
            source: error @ KekulizeError::NotKekulizable { .. },
            ..
        }) = ccd_sanitize(parts).unwrap_err()
        else {
            panic!("expected a final KekulizeException");
        };
        assert_eq!(
            error.to_string(),
            "Can't kekulize mol.  Unkekulized atoms: 0 1 2 3 4"
        );
    }
}
