//! Assembly of CCD molecule results from the detached IO and stereo owners.
//! Adapted from PDBe CCDUtils 2.0.1, helpers/mol_tools.py and core/ccd_reader.py.
//! Revision 3c7e7e694c1fbaf59d9d4ad77d67aacb70e57597.
//! Copyright 2018, 2019, 2021 EMBL - European Bioinformatics Institute, Apache-2.0.

use crate::{CcdDescriptor, CcdEntry, CcdProperties, Molecule};
use cosmolkit_io::ccd::{self, CcdMoleculeParts};
use std::fmt;

/// A fatal component conversion failure. Recoverable reader diagnostics
/// accompany the molecule in the successful result.
#[derive(Debug)]
pub enum CcdConversionError {
    Reader(ccd::CcdMoleculeError),
    Stereo(crate::CipLabelerError),
    Construction(crate::OperationError),
}

impl CcdConversionError {
    fn cause(&self) -> &(dyn std::error::Error + 'static) {
        match self {
            Self::Reader(error) => error,
            Self::Stereo(error) => error,
            Self::Construction(error) => error,
        }
    }
}

impl fmt::Display for CcdConversionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self.cause(), f)
    }
}

impl std::error::Error for CcdConversionError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(self.cause())
    }
}

/// Options for converting one CCD entry to a molecular graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, cosmolkit_macros::Configuration)]
#[configuration(scalar)]
pub struct CcdMoleculeParams {
    /// Attempt sanitization and stereo assignment. Defaults to true.
    pub sanitize: bool,
}

impl CcdMoleculeParams {
    /// Choose whether to run sanitization and stereo assignment.
    pub const fn new(sanitize: bool) -> Self {
        Self { sanitize }
    }
}

impl Default for CcdMoleculeParams {
    fn default() -> Self {
        // CCDUtils core/ccd_reader.py 146
        // CCDUtils✔️✔️: def _parse_pdb_mmcif(cif_block, sanitize=True):
        Self::new(true)
    }
}

/// The interpreted molecule, component metadata and ordered reader diagnostics.
/// A result may contain a partial bond graph. Inspect [`Self::errors`] even
/// when [`Self::sanitized`] is true.
#[derive(Debug, Clone, PartialEq)]
pub struct CcdMoleculeResult {
    molecule: Molecule,
    properties: CcdProperties,
    descriptors: Vec<CcdDescriptor>,
    warnings: Vec<String>,
    errors: Vec<String>,
    sanitized: bool,
}

impl CcdMoleculeResult {
    /// Borrow the finalized molecule, including explicit and leaving atoms.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Metadata from the entry's `_chem_comp.` category.
    pub fn properties(&self) -> &CcdProperties {
        &self.properties
    }

    /// Descriptor records followed by identifier records, in source row order.
    pub fn descriptors(&self) -> &[CcdDescriptor] {
        &self.descriptors
    }

    /// Reader warnings, including missing optional categories.
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// Recoverable bond, sanitization and stereo diagnostics in encounter order.
    pub fn errors(&self) -> &[String] {
        &self.errors
    }

    /// Whether the first full sanitization succeeded. Skipping sanitization
    /// or recovering from a failed first attempt leaves this false.
    pub fn sanitized(&self) -> bool {
        self.sanitized
    }

    /// Move out the molecule and drop the component metadata, diagnostics and status.
    #[must_use]
    pub fn into_molecule(self) -> Molecule {
        self.molecule
    }

    /// Move out the molecule, properties, descriptors, warnings, errors and status.
    #[must_use]
    pub fn into_parts(
        self,
    ) -> (
        Molecule,
        CcdProperties,
        Vec<CcdDescriptor>,
        Vec<String>,
        Vec<String>,
        bool,
    ) {
        (
            self.molecule,
            self.properties,
            self.descriptors,
            self.warnings,
            self.errors,
            self.sanitized,
        )
    }
}

impl CcdEntry {
    /// Convert this entry using the CCD reader's default sanitization and stereo handling.
    pub fn to_molecule(&self) -> Result<CcdMoleculeResult, CcdConversionError> {
        self.to_molecule_with_params(&CcdMoleculeParams::default())
    }

    /// Build a fresh molecular graph directly from the original CIF block.
    /// Both named coordinate sets and all atoms are retained. The entry
    /// remains available for inspecting rows omitted during conversion.
    pub fn to_molecule_with_params(
        &self,
        params: &CcdMoleculeParams,
    ) -> Result<CcdMoleculeResult, CcdConversionError> {
        // CCDUtils core/ccd_reader.py 159-177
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
        // CCDUtils✔️✔️:
        // CCDUtils✔️✔️:     if sanitize:
        // CCDUtils✔️✔️:         sanitized_result = mol_tools.sanitize(mol)
        // CCDUtils✔️✔️:         mol, sanitized, sanitization_error = sanitized_result.mol, sanitized_result.status, sanitized_result.errors
        // CCDUtils✔️✔️:         errors.extend(sanitization_error)
        // IO reads the block independently of the structural projection. The
        // helper carries the same private parts through each chemical stage.
        let block = self.block();
        let parts = ccd::ccd_molecule_parts(block).map_err(CcdConversionError::Reader)?;
        let (parts, sanitized, rings) = if params.sanitize {
            let (parts, state) = sanitize_component(parts)?;
            (parts, state.sanitized, state.rings)
        } else {
            (parts, false, None)
        };

        // CCDUtils core/ccd_reader.py 179-185
        // CCDUtils✔️✔️:     descriptors = _parse_pdb_descriptors(
        // CCDUtils✔️✔️:         cif_block, "_pdbx_chem_comp_descriptor.", "descriptor"
        // CCDUtils✔️✔️:     )
        // CCDUtils✔️✔️:     descriptors += _parse_pdb_descriptors(
        // CCDUtils✔️✔️:         cif_block, "_pdbx_chem_comp_identifier.", "identifier"
        // CCDUtils✔️✔️:     )
        // CCDUtils✔️✔️:     properties = _parse_pdb_properties(cif_block)
        // A fatal metadata error takes precedence over publishing the molecule.
        let (properties, descriptors) =
            ccd::ccd_metadata(block).map_err(CcdConversionError::Reader)?;

        // CCDUtils core/ccd_reader.py 187-192
        // CCDUtils✔️✔️:     comp = Component(mol.GetMol(), cif_block, properties, descriptors)
        // CCDUtils✔️✔️:     reader_result = CCDReaderResult(
        // CCDUtils✔️✔️:         warnings=warnings, errors=errors, component=comp, sanitized=sanitized
        // CCDUtils✔️✔️:     )
        // CCDUtils✔️✔️:
        // CCDUtils✔️✔️:     return reader_result
        // CCDUtils core/ccd_reader.py 46,62-65
        // CCDUtils✔️✔️: class CCDReaderResult(NamedTuple):
        // CCDUtils✔️✔️:     warnings: List[str]
        // CCDUtils✔️✔️:     errors: List[str]
        // CCDUtils✔️✔️:     component: Component
        // CCDUtils✔️✔️:     sanitized: bool
        // CCDUtils core/component.py 56-79
        // CCDUtils✔️✔️:     def __init__(
        // CCDUtils✔️✔️:         self,
        // CCDUtils✔️✔️:         mol: rdkit.Chem.rdchem.Mol,
        // CCDUtils✔️✔️:         ccd_cif_block: gemmi.cif.Block,
        // CCDUtils✔️✔️:         properties: CCDProperties = None,
        // CCDUtils✔️✔️:         descriptors: List[Descriptor] = None,
        // CCDUtils✔️✔️:     ) -> None:
        // CCDUtils✔️✔️:         self.mol = mol
        // CCDUtils✔️✔️:         self._mol_no_h = None
        // CCDUtils✔️✔️:         self.mol2D = None
        // CCDUtils✔️✔️:         self.ccd_cif_block = ccd_cif_block
        // CCDUtils✔️✔️:         self._fragments: Dict[str, SubstructureMapping] = {}
        // CCDUtils✔️✔️:         self._scaffolds: Dict[str, SubstructureMapping] = {}
        // CCDUtils✔️✔️:         self._descriptors: List[Descriptor] = []
        // CCDUtils✔️✔️:         self._inchi_from_rdkit = ""
        // CCDUtils✔️✔️:         self._inchikey_from_rdkit = ""
        // CCDUtils✔️✔️:         self._physchem_properties: Dict[str, Any] = {}
        // CCDUtils✔️✔️:         self._external_mapping: List[Tuple[str, str]] = []
        // CCDUtils✔️✔️:
        // CCDUtils✔️✔️:         if descriptors is not None:
        // CCDUtils✔️✔️:             self._descriptors = descriptors
        // CCDUtils✔️✔️:
        // CCDUtils✔️✔️:         if properties is not None:
        // CCDUtils✔️✔️:             self._cif_properties = properties
        // RDKit Wrap/Mol.cpp 226-229
        // RDKit✔️🔝:   ROMol *GetMol() const {
        // RDKit✔️🔝:     auto *res = new ROMol(*this);
        // RDKit✔️🔝:     return res;
        // RDKit✔️🔝:   }
        // The source keeps the original block on Component. CK keeps that
        // immutable view on the entry itself. No lazy Component calculations
        // run in this reader. GetMol separates the returned graph from the
        // private working molecule. Moving its owned blocks gives the same
        // isolation without copying the graph or either coordinate array.
        //
        // Both the strict and recovery paths wrote the source atom fields.
        // Transport them once in O(atoms) following ops/sanitize.rs. Move
        // the final ring state unchanged. Neither stage ran when skipped.
        let valence = params
            .sanitize
            .then(|| cosmolkit_core::ValenceAssignment::from_stored_fields(&parts.topology.atoms));
        let molecule = Molecule::from_parsed_parts_with_derived_state(
            parts.topology,
            parts.coordinates,
            parts.properties,
            valence,
            rings,
        )
        .map_err(CcdConversionError::Construction)?;
        Ok(CcdMoleculeResult {
            molecule,
            properties,
            descriptors,
            warnings: parts.warnings,
            errors: parts.errors,
            sanitized,
        })
    }
}

fn sanitize_component(
    parts: CcdMoleculeParts,
) -> Result<(CcdMoleculeParts, ccd::CcdSanitization), CcdConversionError> {
    // CCDUtils✔️✔️:     if sanitize:
    // CCDUtils✔️✔️:         sanitized_result = mol_tools.sanitize(mol)
    // CCDUtils✔️✔️:         mol, sanitized, sanitization_error = sanitized_result.mol, sanitized_result.status, sanitized_result.errors
    // CCDUtils✔️✔️:         errors.extend(sanitization_error)
    let (parts, mut state) = ccd::ccd_sanitize(parts).map_err(CcdConversionError::Reader)?;
    let (mut parts, assign_cip) =
        ccd::ccd_assign_stereochemistry(parts, &mut state).map_err(CcdConversionError::Reader)?;
    // CCDUtils✔️✔️:         if conformer_id != -1:
    // CCDUtils✔️✔️:             rdkit.Chem.rdmolops.AssignStereochemistryFrom3D(mol_copy, conformer_id)
    // CCDUtils✔️✔️:             # new CIP labeler can exceed its digraph size limit on highly
    // CCDUtils✔️✔️:             # symmetric cages (e.g. polyoxometalates); keep the legacy labels
    // CCDUtils✔️✔️:             try:
    // CCDUtils✔️✔️:                 rdkit.Chem.rdCIPLabeler.AssignCIPLabels(mol_copy)
    // CCDUtils✔️✔️:             except RuntimeError as e:
    // CCDUtils✔️✔️:                 errors.append(f"CIPLabelerException: {e}")
    // Move the same graph through the two assignments. The labeler returns
    // the state reached on a caught exception, including completed labels.
    if assign_cip {
        let (assignment, diagnostic) = cosmolkit_stereo::source_assign_cip_labels(
            parts.topology,
            parts.properties,
            state.rings.as_ref(),
        )
        .map_err(CcdConversionError::Stereo)?;
        (parts.topology, parts.properties) = assignment.into_parts();
        if let Some(message) = diagnostic {
            parts.errors.push(format!("CIPLabelerException: {message}"));
        }
    }
    Ok((parts, state))
}

#[cfg(test)]
mod tests {
    use super::*;
    use cosmolkit_model::PropertyValue;

    const CHIRAL: &str = "data_FX
_chem_comp.id FX
_chem_comp.name 'Synthetic fixture'
_chem_comp.type NON-POLYMER
_chem_comp.formula ?
_chem_comp.mon_nstd_parent_comp_id PAR
_chem_comp.pdbx_modified_date ?
_chem_comp.pdbx_release_status REL
_chem_comp.formula_weight .
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.alt_atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_leaving_atom_flag
_chem_comp_atom.model_Cartn_x
_chem_comp_atom.model_Cartn_y
_chem_comp_atom.model_Cartn_z
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
FX C C C 0 N 0 0 0 0 0 0
FX F F F 0 N -1 1 1 1 1 1
FX L L CL 0 N 1 -1 1 -1 -1 1
FX B B BR 0 N 1 1 -1 -1 1 -1
FX H H H 0 N -1 -1 -1 1 -1 -1
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
FX C F SING N
FX C L SING N
FX C B SING N
FX C H SING N
#
";

    fn entry(text: &str) -> CcdEntry {
        crate::CcdDictionary::from_cif(text)
            .unwrap()
            .get("FX")
            .unwrap()
    }

    #[test]
    fn ccd_unsanitized_read_retains_source_and_both_coordinate_sets() {
        let input = entry(CHIRAL);
        let result = input
            .to_molecule_with_params(&CcdMoleculeParams { sanitize: false })
            .unwrap();
        assert_eq!(result.properties().id, "FX");
        assert_eq!(result.properties().modified_date.to_string(), "1970-01-01");
        assert_eq!(input.raw_column("_chem_comp.formula").unwrap(), ["?"]);
        assert_eq!(input.column("_chem_comp.formula").unwrap(), [None]);
        assert!(input.column("_chem_comp.absent").is_none());
        assert_eq!(input.component_atoms().unwrap().atoms.len(), 5);
        let (mol, _, _, _, errors, sanitized) = result.into_parts();
        assert!(!sanitized);
        assert!(errors.is_empty());
        assert_eq!(mol.num_atoms(), 5);
        assert_eq!(mol.num_bonds(), 4);
        assert_eq!(mol.conformers_3d().len(), 2);
        assert_eq!(mol.conformers_3d()[0].coordinates()[1], [1., 1., 1.]);
        assert_eq!(mol.conformers_3d()[1].coordinates()[1], [-1., 1., 1.]);
        assert!(mol.property("_CIPComputed").is_none());
    }

    #[test]
    fn ccd_modern_labels_follow_first_usable_conformer() {
        // The two geometries have opposite handedness. A second atom at
        // the origin invalidates Ideal, making Model the stereo source.
        let fallback = CHIRAL.replace("-1 1 1 1 1 1", "-1 1 1 0 0 0");
        for (text, code) in [(CHIRAL, "S"), (fallback.as_str(), "R")] {
            let parts = entry(text).to_molecule().unwrap();
            assert!(parts.sanitized());
            assert!(parts.errors.is_empty());
            let center = parts.molecule().atom(0.into()).unwrap();
            assert_eq!(
                center.value().prop("_CIPCode"),
                Some(&PropertyValue::from(code))
            );
            assert!(center.cip_neighbor_order().unwrap().is_some());
        }
    }

    #[test]
    fn ccd_degenerate_coordinates_append_after_bond_diagnostics() {
        let parts = entry(
            "data_FX
_chem_comp.id FX
_chem_comp.name 'Synthetic fixture'
_chem_comp.type NON-POLYMER
_chem_comp.formula ?
_chem_comp.mon_nstd_parent_comp_id PAR
_chem_comp.pdbx_modified_date ?
_chem_comp.pdbx_release_status REL
_chem_comp.formula_weight .
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.alt_atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_leaving_atom_flag
_chem_comp_atom.model_Cartn_x
_chem_comp_atom.model_Cartn_y
_chem_comp_atom.model_Cartn_z
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
FX A A C 0 N 0 0 0 0 0 0
FX B B C 0 N 0 0 0 0 0 0
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
FX A B AROM Y
#
",
        )
        .to_molecule()
        .unwrap();
        assert!(parts.sanitized());
        assert_eq!(
            parts.errors,
            [
                "Unknown bond order AROM in \n                    0 entry in _chem_comp_bond",
                "DegenerateConformerException: Missing coordinates in both Ideal and Model conformers"
            ]
        );
        assert!(parts.molecule().property("_CIPComputed").is_none());
    }
}
