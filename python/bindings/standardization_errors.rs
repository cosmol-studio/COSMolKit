//! Typed Python projections for molecule-standardization stages and causes.
use crate::error_framework::{ErrorObject, Source, error_projection};
use crate::hydrogen_errors::HydrogenError;
use crate::indexed_graph_errors::IndexedGraphError;
use crate::match_errors::SubstructMatchError;
use crate::model_edit_errors::{AtomPropertyError, BondValueError, MoleculePropertyError};
use crate::operation_errors::OperationError;
use crate::property_values::PropertyValueError;
use crate::reaction_execution_errors::{ReactionApplyError, ReactionRunError};
use crate::reaction_parse::ReactionParseError;
use crate::reaction_validation::ReactionInitializationError;
use crate::ring_errors::RingFindingError;
use crate::sanitize_errors::SanitizeError;
use crate::smarts_errors::SmartsParseError;
use crate::smiles_parse_errors::SmilesParseError;
use crate::stereo_errors::LegacyStereoError;
use crate::string_errors::QueryCompileError;
use crate::topology_edit_errors::TopologyEditError;
use crate::valence_errors::ValenceError;
use crate::{
    fragment_errors::{MoleculeFragmentsError, MoleculeFragmentsFailure},
    standardization::FragmentStandardizationError,
};
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

pub(crate) type MetalDisconnectionSource = Source<
    ErrorObject<SmartsParseError>,
    Source<
        ErrorObject<QueryCompileError>,
        Source<
            ErrorObject<SubstructMatchError>,
            Source<ErrorObject<TopologyEditError>, ErrorObject<ValenceError>>,
        >,
    >,
>;

error_projection!(MetalDisconnectionError, MetalDisconnectionErrorKind, ck::MetalDisconnectionError, "standardization", {
    ParseRule { rule, source }, CompileRule { rule, source }, MatchRule { rule, source },
    TopologyEdit(_), PropertyValue(_), InvalidMatch { rule, actual, expected },
    MissingMatchedBond { metal: usize => |value: &ck::AtomId| value.index(), ligand: usize => |value: &ck::AtomId| value.index() },
    ValenceAssignmentLength { field: &'static str, actual, expected }, Valence(_),
    MissingMetalValenceList { atom: usize => |value: &ck::AtomId| value.index() },
}, cause = |error: &ck::MetalDisconnectionError| Some(match error {
    ck::MetalDisconnectionError::ParseRule { source, .. } => SmartsParseError::from_rust(source.clone()),
    ck::MetalDisconnectionError::CompileRule { source, .. } => QueryCompileError::from_rust(source.clone()),
    ck::MetalDisconnectionError::MatchRule { source, .. } => SubstructMatchError::from_rust(source.clone()),
    ck::MetalDisconnectionError::TopologyEdit(source) => TopologyEditError::from_rust(source.clone()),
    ck::MetalDisconnectionError::PropertyValue(_) => return None,
    ck::MetalDisconnectionError::Valence(source) => ValenceError::from_rust(source.clone()),
    ck::MetalDisconnectionError::InvalidMatch { .. } | ck::MetalDisconnectionError::MissingMatchedBond { .. }
    | ck::MetalDisconnectionError::ValenceAssignmentLength { .. }
    | ck::MetalDisconnectionError::MissingMetalValenceList { .. } => return None,
}), source = Option<MetalDisconnectionSource>, methods = {
    #[getter]
    /// Built-in metal rule name for rule-specific failures, if one was reached.
    fn rule(&self) -> Option<&'static str> {
        match self.inner {
            ck::MetalDisconnectionError::ParseRule { rule, .. }
            | ck::MetalDisconnectionError::CompileRule { rule, .. }
            | ck::MetalDisconnectionError::MatchRule { rule, .. }
            | ck::MetalDisconnectionError::InvalidMatch { rule, .. } => Some(rule),
            _ => None,
        }
    }
    #[getter]
    /// Observed mapping or valence row count, when available.
    fn actual(&self) -> Option<usize> {
        match self.inner {
            ck::MetalDisconnectionError::InvalidMatch { actual, .. }
            | ck::MetalDisconnectionError::ValenceAssignmentLength { actual, .. } => Some(actual),
            _ => None,
        }
    }
    #[getter]
    /// Expected mapping or valence row count, when available.
    fn expected(&self) -> Option<usize> {
        match self.inner {
            ck::MetalDisconnectionError::InvalidMatch { expected, .. }
            | ck::MetalDisconnectionError::ValenceAssignmentLength { expected, .. } => Some(expected),
            _ => None,
        }
    }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    /// PropertyValueError payload of the malformed SubstanceGroup property variant.
    fn property_value(&self, py: Python<'_>) -> PyResult<Option<ErrorObject<PropertyValueError>>> {
        match &self.inner {
            ck::MetalDisconnectionError::PropertyValue(value) => PropertyValueError::from_rust(value.clone())
                .value(py)
                .extract()
                .map(Some),
            _ => Ok(None),
        }
    }
});

pub(crate) type NormalizationCatalogSource =
    Source<ErrorObject<ReactionParseError>, ErrorObject<ReactionInitializationError>>;

error_projection!(NormalizationCatalogError, NormalizationCatalogErrorKind, ck::NormalizationCatalogError, "standardization", {
    Parse { rule, name, source },
    Initialization { rule, name, source },
    TransformShape { rule, name },
}, cause = |error: &ck::NormalizationCatalogError| Some(match error {
    ck::NormalizationCatalogError::Parse { source, .. } => ReactionParseError::from_rust(source.clone()),
    ck::NormalizationCatalogError::Initialization { source, .. } => ReactionInitializationError::from_rust(source.clone()),
    ck::NormalizationCatalogError::TransformShape { .. } => return None,
}), source = Option<NormalizationCatalogSource>, methods = {
    #[getter]
    /// One-based catalog position of the failing built-in rule.
    fn rule(&self) -> usize {
        match self.inner {
            ck::NormalizationCatalogError::Parse { rule, .. }
            | ck::NormalizationCatalogError::Initialization { rule, .. }
            | ck::NormalizationCatalogError::TransformShape { rule, .. } => rule,
        }
    }
    #[getter]
    /// Built-in rule display name; catalog position remains the unique identifier.
    fn name(&self) -> &'static str {
        match self.inner {
            ck::NormalizationCatalogError::Parse { name, .. }
            | ck::NormalizationCatalogError::Initialization { name, .. }
            | ck::NormalizationCatalogError::TransformShape { name, .. } => name,
        }
    }
});

pub(crate) type FunctionalGroupNormalizationSource = Source<
    NormalizationCatalogSource,
    Source<
        ErrorObject<RingFindingError>,
        Source<ErrorObject<ReactionApplyError>, ErrorObject<SanitizeError>>,
    >,
>;

error_projection!(FunctionalGroupNormalizationError, FunctionalGroupNormalizationErrorKind, ck::FunctionalGroupNormalizationError, "standardization", {
    Catalog(_), RingPreparation(_), Apply { rule, source }, Sanitize { rule, source },
}, cause = |error: &ck::FunctionalGroupNormalizationError| Python::attach(|py| match error {
    ck::FunctionalGroupNormalizationError::Catalog(source) => NormalizationCatalogError::from_rust(source.clone()).cause(py),
    ck::FunctionalGroupNormalizationError::RingPreparation(source) => Some(RingFindingError::from_rust(source.clone())),
    ck::FunctionalGroupNormalizationError::Apply { source, .. } => Some(ReactionApplyError::from_rust(source.clone())),
    ck::FunctionalGroupNormalizationError::Sanitize { source, .. } => Some(SanitizeError::from_rust(source.clone())),
}), source = Option<FunctionalGroupNormalizationSource>, methods = {
    #[getter]
    /// One-based catalog position for an edit or sanitize failure; None otherwise.
    fn rule(&self) -> Option<usize> {
        match self.inner {
            ck::FunctionalGroupNormalizationError::Apply { rule, .. }
            | ck::FunctionalGroupNormalizationError::Sanitize { rule, .. } => Some(rule),
            _ => None,
        }
    }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    /// Normalization catalog error carried by the transparent catalog variant.
    fn catalog(&self, py: Python<'_>) -> PyResult<Option<ErrorObject<NormalizationCatalogError>>> {
        match &self.inner {
            ck::FunctionalGroupNormalizationError::Catalog(value) => NormalizationCatalogError::from_rust(value.clone())
                .value(py)
                .extract()
                .map(Some),
            _ => Ok(None),
        }
    }
});

pub(crate) type FragmentPreparationSource = Source<
    ErrorObject<MoleculeFragmentsFailure>,
    Source<ErrorObject<ValenceError>, ErrorObject<RingFindingError>>,
>;

error_projection!(FragmentPreparationError, FragmentPreparationErrorKind, ck::FragmentPreparationError, "standardization", {
    Extraction(_), PropertyCache { fragment, atom: usize, source },
    Rings { fragment, source },
}, cause = |error: &ck::FragmentPreparationError| Python::attach(|py| match error {
    ck::FragmentPreparationError::Extraction(source) => MoleculeFragmentsError::from_rust(source.clone()).cause(py),
    ck::FragmentPreparationError::PropertyCache { source, .. } => Some(ValenceError::from_rust(source.clone())),
    ck::FragmentPreparationError::Rings { source, .. } => Some(RingFindingError::from_rust(source.clone())),
}), source = Option<FragmentPreparationSource>, methods = {
    #[getter]
    /// Zero-based fragment position being extracted or prepared.
    fn fragment(&self) -> Option<usize> {
        match self.inner {
            ck::FragmentPreparationError::PropertyCache { fragment, .. }
            | ck::FragmentPreparationError::Rings { fragment, .. } => Some(fragment),
            _ => None,
        }
    }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    /// Molecule fragment extraction failure carried by the transparent extraction variant.
    fn extraction(&self, py: Python<'_>) -> PyResult<Option<ErrorObject<MoleculeFragmentsError>>> {
        match &self.inner {
            ck::FragmentPreparationError::Extraction(value) => MoleculeFragmentsError::from_rust(value.clone())
                .value(py)
                .extract()
                .map(Some),
            _ => Ok(None),
        }
    }
});

pub(crate) type FragmentRecombinationSource = Source<
    ErrorObject<IndexedGraphError>,
    Source<
        ErrorObject<MoleculePropertyError>,
        Source<ErrorObject<AtomPropertyError>, ErrorObject<BondValueError>>,
    >,
>;

error_projection!(FragmentRecombinationError, FragmentRecombinationErrorKind, ck::FragmentRecombinationError, "standardization", {
    Append(_), EmptyFragment { fragment },
    AtomOriginCount { fragment, origins, atoms: usize },
    BondOriginCount { fragment, origins, bonds: usize },
    MoleculeProperties(_),
    AtomProperties { atom: usize => |value: &ck::AtomId| value.index(), source },
    BondProperties { bond: usize => |value: &ck::BondId| value.index(), source },
}, cause = |error: &ck::FragmentRecombinationError| match error {
    ck::FragmentRecombinationError::Append(source) => Some(IndexedGraphError::from_rust(source.clone())),
    ck::FragmentRecombinationError::MoleculeProperties(source) => Some(MoleculePropertyError::from_rust(source.clone())),
    ck::FragmentRecombinationError::AtomProperties { source, .. } => Some(AtomPropertyError::from_rust(source.clone())),
    ck::FragmentRecombinationError::BondProperties { source, .. } => Some(BondValueError::from_rust(source.clone())),
    ck::FragmentRecombinationError::EmptyFragment { .. }
    | ck::FragmentRecombinationError::AtomOriginCount { .. }
    | ck::FragmentRecombinationError::BondOriginCount { .. } => None,
}, source = Option<FragmentRecombinationSource>, methods = {
    #[getter]
    /// Fragment position implicated in recombination, if available.
    fn fragment(&self) -> Option<usize> {
        match self.inner {
            ck::FragmentRecombinationError::EmptyFragment { fragment }
            | ck::FragmentRecombinationError::AtomOriginCount { fragment, .. }
            | ck::FragmentRecombinationError::BondOriginCount { fragment, .. } => Some(fragment),
            _ => None,
        }
    }
    #[getter]
    /// Number of origin rows reported for the selected fragment.
    fn origins(&self) -> Option<usize> {
        match self.inner {
            ck::FragmentRecombinationError::AtomOriginCount { origins, .. }
            | ck::FragmentRecombinationError::BondOriginCount { origins, .. } => Some(origins),
            _ => None,
        }
    }
});

pub(crate) type FragmentNormalizationSource = Source<
    NormalizationCatalogSource,
    Source<
        ErrorObject<FragmentPreparationError>,
        Source<
            ErrorObject<FragmentRecombinationError>,
            Source<
                ErrorObject<ReactionRunError>,
                Source<ErrorObject<SanitizeError>, ErrorObject<SmilesParseError>>,
            >,
        >,
    >,
>;

error_projection!(FragmentNormalizationError, FragmentNormalizationErrorKind, ck::FragmentNormalizationError, "standardization", {
    Catalog(_), Preparation(_), Recombination(_), Products { rule, source },
    EmptyProductSet { rule, set }, Sanitize { rule, source },
    CanonicalSmiles { rule, source },
    InvalidOrigin { rule, kind, input, row, count },
}, cause = |error: &ck::FragmentNormalizationError| Python::attach(|py| match error {
    ck::FragmentNormalizationError::Catalog(source) => NormalizationCatalogError::from_rust(source.clone()).cause(py),
    ck::FragmentNormalizationError::Preparation(source) => Some(FragmentPreparationError::from_rust(source.clone())),
    ck::FragmentNormalizationError::Recombination(source) => Some(FragmentRecombinationError::from_rust(source.clone())),
    ck::FragmentNormalizationError::Products { source, .. } => Some(ReactionRunError::from_rust(source.clone())),
    ck::FragmentNormalizationError::Sanitize { source, .. } => Some(SanitizeError::from_rust(source.clone())),
    ck::FragmentNormalizationError::CanonicalSmiles { source, .. } => Some(SmilesParseError::from_rust(source.clone())),
    ck::FragmentNormalizationError::EmptyProductSet { .. } | ck::FragmentNormalizationError::InvalidOrigin { .. } => None,
}), source = Option<FragmentNormalizationSource>, methods = {
    #[getter]
    /// One-based normalization rule position; None for extraction or recombination errors.
    fn rule(&self) -> Option<usize> {
        match self.inner {
            ck::FragmentNormalizationError::Products { rule, .. }
            | ck::FragmentNormalizationError::EmptyProductSet { rule, .. }
            | ck::FragmentNormalizationError::Sanitize { rule, .. }
            | ck::FragmentNormalizationError::CanonicalSmiles { rule, .. }
            | ck::FragmentNormalizationError::InvalidOrigin { rule, .. } => Some(rule),
            _ => None,
        }
    }
    #[getter]
    /// Product tuple position in the native enumeration.
    fn set(&self) -> Option<usize> {
        match self.inner {
            ck::FragmentNormalizationError::EmptyProductSet { set, .. } => Some(set),
            _ => None,
        }
    }
    #[getter]
    /// Fragment or row kind reported by invalid reaction provenance.
    fn kind(&self) -> Option<&'static str> {
        match self.inner {
            ck::FragmentNormalizationError::InvalidOrigin { kind, .. } => Some(kind),
            _ => None,
        }
    }
    #[getter]
    /// Reactant index retained in invalid reaction provenance.
    fn input(&self) -> Option<usize> {
        match self.inner {
            ck::FragmentNormalizationError::InvalidOrigin { input, .. } => Some(input),
            _ => None,
        }
    }
    #[getter]
    /// Immediate reactant row reported by invalid reaction provenance.
    fn row(&self) -> Option<usize> {
        match self.inner {
            ck::FragmentNormalizationError::InvalidOrigin { row, .. } => Some(row),
            _ => None,
        }
    }
    #[getter]
    /// Source row count used to validate reaction provenance.
    fn count(&self) -> Option<usize> {
        match self.inner {
            ck::FragmentNormalizationError::InvalidOrigin { count, .. } => Some(count),
            _ => None,
        }
    }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    /// Normalization catalog error carried by the transparent catalog variant.
    fn catalog(&self, py: Python<'_>) -> PyResult<Option<ErrorObject<NormalizationCatalogError>>> {
        match &self.inner {
            ck::FragmentNormalizationError::Catalog(value) => NormalizationCatalogError::from_rust(value.clone())
                .value(py)
                .extract()
                .map(Some),
            _ => Ok(None),
        }
    }
});

pub(crate) type MoleculeStandardizationSource = Source<
    ErrorObject<HydrogenError>,
    Source<
        ErrorObject<MetalDisconnectionError>,
        Source<
            ErrorObject<FunctionalGroupNormalizationError>,
            Source<
                ErrorObject<FragmentNormalizationError>,
                Source<
                    ErrorObject<crate::standardization::ChargePolicyError>,
                    Source<
                        ErrorObject<LegacyStereoError>,
                        Source<
                            ErrorObject<FragmentStandardizationError>,
                            ErrorObject<OperationError>,
                        >,
                    >,
                >,
            >,
        >,
    >,
>;

error_projection!(MoleculeStandardizationError, MoleculeStandardizationErrorKind, ck::MoleculeStandardizationError, "standardization", {
    HydrogenRemoval(_), MetalDisconnection(_), FunctionalGroupNormalization(_), FragmentNormalization(_),
    Reionization(_), Stereochemistry(_), FragmentSelection(_), Uncharging(_), Runtime(_),
}, cause = |error: &ck::MoleculeStandardizationError| Some(match error {
    ck::MoleculeStandardizationError::HydrogenRemoval(source) => HydrogenError::from_rust(source.clone()),
    ck::MoleculeStandardizationError::MetalDisconnection(source) => MetalDisconnectionError::from_rust(source.clone()),
    ck::MoleculeStandardizationError::FunctionalGroupNormalization(source) => FunctionalGroupNormalizationError::from_rust(source.clone()),
    ck::MoleculeStandardizationError::FragmentNormalization(source) => FragmentNormalizationError::from_rust(source.clone()),
    ck::MoleculeStandardizationError::Reionization(source) | ck::MoleculeStandardizationError::Uncharging(source) => crate::standardization::ChargePolicyError::from_rust(source.clone()),
    ck::MoleculeStandardizationError::Stereochemistry(source) => LegacyStereoError::from_rust(source.clone()),
    ck::MoleculeStandardizationError::FragmentSelection(source) => FragmentStandardizationError::from_rust(source.clone()),
    ck::MoleculeStandardizationError::Runtime(source) => OperationError::from_rust(source.clone()),
}), source = Option<MoleculeStandardizationSource>);
