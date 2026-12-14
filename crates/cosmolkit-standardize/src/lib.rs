//! RDKit MolStandardize policies over detached molecule data.

mod catalog;
mod charge_working_state;
mod chooser;
mod metal;
mod normalizer;
mod reionizer;
mod reionizer_catalog;
mod remover;
mod uncharger;

#[doc(hidden)]
pub use chooser::__configuration_LargestFragmentChooser;
pub use chooser::LargestFragmentChooser;
pub use metal::{MetalDisconnectionError, MetalDisconnectionOutcome, disconnect_metals};
pub use normalizer::{
    FragmentNormalizationError, FragmentPreparationError, FragmentRecombinationError,
    FunctionalGroupEdit, FunctionalGroupNormalizationError, NormalizationCatalogError,
    NormalizationFragment, normalize_by_fragment, normalize_fragments, normalize_functional_groups,
    prepare_normalization_rings,
};
pub use reionizer::reionize;
pub use remover::FragmentRemover;
#[doc(hidden)]
pub use uncharger::__configuration_UnchargerParams;
pub use uncharger::{UnchargerParams, uncharge};

use cosmolkit_model::AtomId;

/// A failed step in a standalone charge policy.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum ChargePolicyError {
    #[error("could not parse charge rule {rule}: {source}")]
    ParseRule {
        rule: &'static str,
        source: cosmolkit_search::SmartsParseError,
    },
    #[error("could not compile charge rule {rule}: {source}")]
    CompileRule {
        rule: &'static str,
        source: cosmolkit_search::QueryCompileError,
    },
    #[error("could not match charge rule {rule}: {source}")]
    MatchRule {
        rule: &'static str,
        source: cosmolkit_search::SubstructMatchError,
    },
    #[error("could not rank charge sites: {0}")]
    CanonicalRank(#[from] cosmolkit_core::CanonicalRankError),
    #[error("charge valence failed: {0}")]
    Valence(#[from] cosmolkit_core::ValenceError),
    #[error("charge valence failed after editing an atom: {0}")]
    PartialValence(#[source] cosmolkit_core::ValenceError),
}

impl ChargePolicyError {
    /// Whether detached outputs carry the source state at a chemistry failure.
    pub fn has_partial_state(&self) -> bool {
        use cosmolkit_core::{CanonicalRankError, ValenceError};
        use cosmolkit_search::{QueryMatchContextError, SubstructMatchError};

        // Matching, ranking and site edits can fail to read one atom's
        // valence after preparation has populated the other atoms' rows.
        matches!(
            self,
            Self::PartialValence(_)
                | Self::CanonicalRank(CanonicalRankError::PreparedValenceInvalid { .. })
                | Self::MatchRule {
                    source: SubstructMatchError::QueryContext(
                        QueryMatchContextError::ValencePrecondition { .. }
                    ),
                    ..
                }
                | Self::Valence(
                    ValenceError::ExplicitValenceCacheNotInitialized { .. }
                        | ValenceError::ImplicitValenceCacheNotInitialized { .. }
                )
        )
    }
}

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
mod charge_tests;
#[cfg(test)]
mod tests;
