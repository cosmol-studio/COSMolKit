//! Immutable CCD data blocks, indexed after the Gemmi document checks.

use crate::cif::{CifBlock, CifCheckLevel, CifDocument, CifReadError, read_cif_document};
use std::collections::HashMap;

mod columns;
#[cfg(feature = "molecule")]
mod metadata;
#[cfg(feature = "molecule")]
mod molecule;
mod numeric;
#[cfg(feature = "molecule")]
mod sanitize;
mod structural;
#[cfg(feature = "molecule")]
pub use metadata::*;
#[cfg(feature = "molecule")]
pub use molecule::*;
#[cfg(feature = "molecule")]
#[doc(hidden)]
pub use sanitize::{
    CcdSanitization, assign_declared_centers, ccd_assign_stereochemistry, ccd_sanitize,
    check_declared_centers,
};
pub use structural::*;

/// A validated dictionary. Public handles share this allocation and store
/// block positions, so looking up an entry never copies a CIF table.
#[derive(Debug)]
pub struct CcdDocument {
    document: CifDocument,
    by_name: HashMap<String, usize>,
    component_text: columns::ComponentText,
}

impl CcdDocument {
    /// Read text with Gemmi's default missing-value and duplicate checks.
    pub fn from_cif(text: &str) -> Result<Self, CifReadError> {
        let document = read_cif_document(text, "string", CifCheckLevel::Default)?;
        let mut by_name = HashMap::with_capacity(document.blocks().len());
        for (index, block) in document.blocks().iter().enumerate() {
            by_name.entry(block.name().to_owned()).or_insert(index);
        }
        let component_text = columns::ComponentText::new(text, &by_name, document.blocks().len());
        Ok(Self {
            document,
            by_name,
            component_text,
        })
    }

    /// Source order, including all blocks independently of their contents.
    pub fn blocks(&self) -> &[CifBlock] {
        self.document.blocks()
    }

    /// Look up the block header, independent of any `_chem_comp.id` field.
    pub fn block_index(&self, name: &str) -> Option<usize> {
        // Gemmi 0.7.5, cifdoc.hpp, Document::find_block.
        // Gemmi✔️🔝:   Block* find_block(const std::string& name) {
        // Gemmi✔️🔝:     for (Block& b : blocks)
        // Gemmi✔️🔝:       if (b.name == name)
        // Gemmi✔️🔝:         return &b;
        // Gemmi✔️🔝:     return nullptr;
        // Gemmi✔️🔝:   }
        // The immutable index keeps the first exact match (even for repeated
        // global blocks). One O(blocks) pass replaces a scan per lookup.
        self.by_name.get(name).copied()
    }

    /// Borrow a selected block for raw table access or component conversion.
    pub fn block(&self, index: usize) -> Option<&CifBlock> {
        self.blocks().get(index)
    }

    /// Project the selected source entry with Biotite's text reader rules.
    pub fn component_atoms(
        &self,
        name: &str,
        params: &CcdComponentParams,
    ) -> Result<CcdComponent, CcdComponentError> {
        let text = self
            .block_index(name)
            .and_then(|index| self.component_text.get(index))
            .ok_or_else(|| CcdComponentError::missing_block(name))?;
        component_atoms(text, params)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ccd_structural_lookup_uses_the_original_selected_block() {
        let doc = CcdDocument::from_cif(concat!(
            "data_A\n_x.id A\r\ndata_B\r\n",
            "_chem_comp_atom.comp_id B\r\n_chem_comp_atom.atom_id 'C 1'\n",
            "_chem_comp_atom.type_symbol C\n_chem_comp_atom.charge '?'\n",
            "_chem_comp_atom.pdbx_model_Cartn_x_ideal 3\n",
            "_chem_comp_atom.pdbx_model_Cartn_y_ideal -2\n",
            "_chem_comp_atom.pdbx_model_Cartn_z_ideal 1\n",
            "data_C\n_x.id C\n"
        ))
        .unwrap();
        let view = doc.component_atoms("B", &Default::default()).unwrap();
        assert_eq!(view.atoms[0].atom_name, "C 1");
        assert_eq!(view.atoms[0].charge, 0);
        assert_eq!(view.coordinates, [[3.0, -2.0, 1.0]]);
        let value = doc
            .block(1)
            .unwrap()
            .find_value("_chem_comp_atom.charge")
            .unwrap();
        assert_eq!(value.raw(), "'?'");
        assert!(!value.is_null());
        assert!(doc.component_atoms("A", &Default::default()).is_err());
    }

    #[test]
    fn ccd_validates_before_indexing_and_preserves_lookup_case() {
        let empty = "  \n# no entries\n";
        assert!(CcdDocument::from_cif(empty).unwrap().blocks().is_empty());
        assert!(crate::cif::check_cif_syntax(empty, "string").is_err());
        assert!(CcdDocument::from_cif("data_A\ndata_a\n").is_err());
        assert!(CcdDocument::from_cif("data_A\n_x.id\n").is_err());
        let doc = CcdDocument::from_cif("data_A\ndata_Mix\n_chem_comp.id Other\n").unwrap();
        assert_eq!(doc.blocks().len(), 2);
        assert_eq!(doc.block_index("Mix"), Some(1));
        assert_eq!(doc.block_index("mix"), None);
        assert_eq!(doc.block_index("Other"), None);
        assert!(doc.block(2).is_none());
        let globals = CcdDocument::from_cif("global_\nglobal_\n").unwrap();
        assert_eq!(globals.block_index(""), Some(0));
    }

    #[test]
    fn ccd_borrowed_columns_keep_null_markers_and_quoted_literals_distinct() {
        let doc = CcdDocument::from_cif("data_C\nloop_\n_x.id\n.\n?\n'.'\n\"?\"\n;abc\ndef\n;\n")
            .unwrap();
        let block = doc.block(doc.block_index("C").unwrap()).unwrap();
        let values = block.find_values("_x.id").unwrap();
        assert!(block.find_values("_x.absent").is_none());
        assert_eq!(
            values.iter().map(|v| v.raw()).collect::<Vec<_>>(),
            [".", "?", "'.'", "\"?\"", ";abc\ndef\n;"]
        );
        assert_eq!(
            values.iter().map(|v| v.is_null()).collect::<Vec<_>>(),
            [true, true, false, false, false]
        );
        assert_eq!(
            values.iter().map(|v| v.decoded()).collect::<Vec<_>>(),
            ["", "", ".", "?", "abc\ndef"]
        );
    }
}
