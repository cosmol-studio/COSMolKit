//! Read-only handles to an indexed text Chemical Component Dictionary.

use crate::{CcdComponent, CcdComponentError, CcdComponentParams, CifReadError};
use cosmolkit_io::{ccd::CcdDocument, cif::CifBlock};
use std::{fmt, sync::Arc};

/// An immutable dictionary indexed by the exact CIF data block names.
#[derive(Clone)]
pub struct CcdDictionary {
    document: Arc<CcdDocument>,
}

impl fmt::Debug for CcdDictionary {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("CcdDictionary")
            .field("len", &self.len())
            .finish()
    }
}

impl CcdDictionary {
    /// Read and validate a text CIF document once, including duplicate names.
    pub fn from_cif(text: &str) -> Result<Self, CifReadError> {
        Ok(Self {
            document: Arc::new(CcdDocument::from_cif(text)?),
        })
    }

    /// Number of data blocks in source order.
    pub fn len(&self) -> usize {
        self.document.blocks().len()
    }

    /// Whether this document has no data blocks.
    pub fn is_empty(&self) -> bool {
        self.document.blocks().is_empty()
    }

    /// Block names in file order, without the `data_` prefix.
    pub fn codes(&self) -> Vec<&str> {
        self.document.blocks().iter().map(CifBlock::name).collect()
    }

    /// Look up an exact block name. The entry retains the source document.
    pub fn get(&self, code: &str) -> Option<CcdEntry> {
        let index = self.document.block_index(code)?;
        Some(CcdEntry {
            document: Arc::clone(&self.document),
            index,
        })
    }
}

/// A dictionary entry whose original values remain available independently
/// of structural projection and molecular conversion.
#[derive(Clone)]
pub struct CcdEntry {
    document: Arc<CcdDocument>,
    index: usize,
}

impl fmt::Debug for CcdEntry {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("CcdEntry")
            .field("name", &self.name())
            .finish()
    }
}

impl CcdEntry {
    pub(crate) fn block(&self) -> &CifBlock {
        &self.document.blocks()[self.index]
    }

    /// The original block name. It can differ from `_chem_comp.id`.
    pub fn name(&self) -> &str {
        self.block().name()
    }

    /// Source category prefixes, including the leading underscore and final dot.
    pub fn category_names(&self) -> Vec<String> {
        self.block().mmcif_category_names()
    }

    /// Full tags in source order, for example those under `_chem_comp_atom.`.
    pub fn column_names(&self, category: &str) -> Result<Vec<&str>, CifReadError> {
        let table = self.block().find_mmcif_category(category)?;
        Ok((0..table.width())
            .map(|i| {
                table
                    .tag(i)
                    .expect("category contains only present columns")
            })
            .collect())
    }

    /// Original tokens for a full tag, preserving quotes, `.` and `?`.
    /// An absent column returns `None`.
    pub fn raw_column(&self, tag: &str) -> Option<Vec<&str>> {
        let column = self.block().find_values(tag)?;
        let mut values = Vec::with_capacity(column.len());
        values.extend(column.iter().map(|v| v.raw()));
        Some(values)
    }

    /// Decoded values for a full tag. The outer option indicates column
    /// presence. Each inner `None` corresponds to an unquoted CIF null.
    pub fn column(&self, tag: &str) -> Option<Vec<Option<String>>> {
        let column = self.block().find_values(tag)?;
        let mut values = Vec::with_capacity(column.len());
        values.extend(column.iter().map(|v| (!v.is_null()).then(|| v.decoded())));
        Some(values)
    }

    /// Read ordered structural atoms, coordinates and bonds using Biotite defaults.
    pub fn component_atoms(&self) -> Result<CcdComponent, CcdComponentError> {
        self.component_atoms_with_params(&CcdComponentParams::default())
    }

    /// Select the coordinate preference, missing-value handling and residue filter.
    pub fn component_atoms_with_params(
        &self,
        params: &CcdComponentParams,
    ) -> Result<CcdComponent, CcdComponentError> {
        self.document.component_atoms(self.name(), params)
    }
}
