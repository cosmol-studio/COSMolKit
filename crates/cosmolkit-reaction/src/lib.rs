//! Detached reaction values and source-backed execution.
//!
//! The facade retains the sole live Molecule and runtime commit authority.

mod brics;
mod decomposition;
mod recap;
pub use recap::{RecapDecomposition, RecapDecompositionError, RecapLookupError, decompose_recap};
mod local_params;
#[doc(hidden)]
pub use brics::{BricsDecompositionError, decompose_brics, decompose_r_brics};
mod management;
mod model_error;
mod product;
mod public_api;
mod reaction;
pub use cosmolkit_cx::CxParseError;
pub use cosmolkit_search::SubstructMatchParams;
pub use cosmolkit_smiles::CxSmilesFields;

pub use local_params::ReactionTemplateRemovalParams;
pub use management::ReactionTemplateRemoval;
#[doc(hidden)]
pub use management::{without_agents, without_unmapped_products, without_unmapped_reactants};
pub use model_error::{ReactionModelError, ReactionRole};
#[doc(hidden)]
pub use product::{ReactionInput, ReactionProduct, ReactionRowOrigin};
pub use reaction::Reaction;

mod parse;
mod parse_error;
mod template_stereo;
pub use parse::{ReactionParseParams, parse_smirks, parse_smirks_with_params};
pub use parse_error::ReactionParseError;

mod validation;
mod validation_error;
pub use validation::{
    ReactionValidationIssue, ReactionValidationIssueKind, ReactionValidationParams,
    ReactionValidationReport, ReactionValidationSeverity,
};
#[doc(hidden)]
pub use validation::{initialize_reaction, validate_reaction};
pub use validation_error::{ReactionInitializationError, ReactionValidationError};

mod matching;
mod run_error;
pub use run_error::ReactionRunError;

mod materialize;
mod product_error;
#[doc(hidden)]
pub use product_error::ReactionProductError;

mod coordinate_selection;
pub use coordinate_selection::ReactionCoordinateSelection;
mod product_stereo;

mod run_params;
pub use run_params::{ReactionRunParams, ReactionSingleRunParams};
mod runner;
#[doc(hidden)]
pub use runner::{run_reactant, run_reactants, run_transform_products};

mod apply_params;
pub use apply_params::ReactionApplyParams;
mod apply_error;
pub use apply_error::ReactionApplyError;
mod apply;
#[doc(hidden)]
pub use apply::{ReactionApplyChanges, apply_first_transform, apply_reaction};

mod write_params;
pub use write_params::ReactionWriteParams;
mod write_error;
pub use write_error::ReactionWriteError;
mod write;

#[doc(hidden)]
pub use apply_params::__configuration_ReactionApplyParams;
#[doc(hidden)]
pub use local_params::__configuration_ReactionTemplateRemovalParams;
#[doc(hidden)]
pub use validation::__configuration_ReactionValidationParams;

#[doc(hidden)]
pub use parse::__configuration_ReactionParseParams;
#[doc(hidden)]
pub use run_params::__configuration_ReactionRunParams;
#[doc(hidden)]
pub use write_params::__configuration_ReactionWriteParams;

#[doc(hidden)]
pub use run_params::__configuration_ReactionSingleRunParams;
