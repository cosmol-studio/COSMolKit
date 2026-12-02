//! RDKit MolStandardize fragment policies over detached molecule data.

mod catalog;
mod chooser;
mod remover;

#[doc(hidden)]
pub use chooser::__configuration_LargestFragmentChooser;
pub use chooser::LargestFragmentChooser;
pub use remover::FragmentRemover;

use cosmolkit_model::AtomId;

/// The identity edit or the surviving source atoms in their original order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FragmentRetention {
    All,
    /// An empty subset removes every atom.
    Subset(Vec<AtomId>),
}

/// The first failed selection step, retaining the source error and catalog rule.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum FragmentPolicyError {
    #[error("component labeling failed: {0}")]
    Components(#[from] cosmolkit_core::PathError),
    #[error("component SMILES failed: {0}")]
    FragmentSmiles(#[from] cosmolkit_smiles::FragmentWriteInputError),
    #[error("hydrogen count failed: {0}")]
    HydrogenCount(#[from] cosmolkit_core::ValenceError),
    #[error("component extraction failed: {0}")]
    Fragments(#[from] cosmolkit_core::MoleculeFragmentsError),
    #[error("could not parse fragment rule {index} ({name}): {source}")]
    ParseRule {
        index: usize,
        name: String,
        source: cosmolkit_search::SmartsParseError,
    },
    #[error("could not compile fragment rule {index} ({name}): {source}")]
    CompileRule {
        index: usize,
        name: String,
        source: cosmolkit_search::QueryCompileError,
    },
    #[error("could not match fragment rule {index} ({name}): {source}")]
    MatchRule {
        index: usize,
        name: String,
        source: cosmolkit_search::SubstructMatchError,
    },
}

#[cfg(test)]
mod tests;
