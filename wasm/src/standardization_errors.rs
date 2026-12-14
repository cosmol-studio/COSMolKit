//! Error payloads and cause chains for molecule standardization.
use crate::{
    canonical_errors::CanonicalRankError,
    errors::{child, enum_error},
    fragment_errors::MoleculeFragmentsError,
    indexed_graph_errors::IndexedGraphError,
    match_errors::SubstructMatchError,
    model_errors::{AtomPropertyError, BondValueError, MoleculePropertyError, PropertyValueError},
    operation_errors::OperationError,
    path_errors::PathError,
    query_compile_error::QueryCompileError,
    reaction_errors::ReactionParseError,
    reaction_execution_errors::{ReactionApplyError, ReactionRunError},
    reaction_validation_errors::ReactionInitializationError,
    ring_errors::RingFindingError,
    sanitize_errors::SanitizeError,
    smarts_parse_errors::SmartsParseError,
    smiles_errors::FragmentWriteInputError,
    smiles_parse_errors::SmilesParseError,
    storage::ReadonlyValue,
    topology_errors::TopologyEditError,
    valence_errors::ValenceError,
};
use cosmolkit as ck;
use wasm_bindgen::{JsCast, prelude::*};

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(
        typescript_type = "PathError | FragmentWriteInputError | ValenceError | MoleculeFragmentsError | SmartsParseError | QueryCompileError | SubstructMatchError"
    )]
    #[derive(Clone)]
    pub type FragmentPolicySource;
    #[wasm_bindgen(typescript_type = "FragmentPolicyError | OperationError")]
    #[derive(Clone)]
    pub type FragmentStandardizationSource;
}

fn policy_source(owner: &ReadonlyValue<ck::FragmentPolicyError>) -> Option<FragmentPolicySource> {
    use ck::FragmentPolicyError as E;
    Some(match owner.as_ref() {
        E::Components(_) => child!(owner, E::Components, PathError),
        E::FragmentSmiles(_) => child!(owner, E::FragmentSmiles, FragmentWriteInputError),
        E::HydrogenCount(_) => child!(owner, E::HydrogenCount, ValenceError),
        E::Fragments(_) => child!(owner, E::Fragments, MoleculeFragmentsError),
        E::ParseRule { .. } => SmartsParseError::from_owner(owner.child(|e| match e {
            E::ParseRule { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::CompileRule { .. } => QueryCompileError::from_owner(owner.child(|e| match e {
            E::CompileRule { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::MatchRule { .. } => SubstructMatchError::from_owner(owner.child(|e| match e {
            E::MatchRule { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
    })
}

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(
        typescript_type = "SmartsParseError | QueryCompileError | SubstructMatchError | CanonicalRankError | ValenceError"
    )]
    #[derive(Clone)]
    pub type ChargePolicySource;
}

fn charge_policy_source(
    owner: &ReadonlyValue<ck::ChargePolicyError>,
) -> Option<ChargePolicySource> {
    use ck::ChargePolicyError as E;
    Some(match owner.as_ref() {
        E::ParseRule { .. } => SmartsParseError::from_owner(owner.child(|e| match e {
            E::ParseRule { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::CompileRule { .. } => QueryCompileError::from_owner(owner.child(|e| match e {
            E::CompileRule { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::MatchRule { .. } => SubstructMatchError::from_owner(owner.child(|e| match e {
            E::MatchRule { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::CanonicalRank(_) => child!(owner, E::CanonicalRank, CanonicalRankError),
        E::Valence(_) => child!(owner, E::Valence, ValenceError),
        E::PartialValence(_) => child!(owner, E::PartialValence, ValenceError),
    })
}

enum_error!(ChargePolicyError, ChargePolicyErrorKind, ck::ChargePolicyError, {
    ParseRule => ck::ChargePolicyError::ParseRule { .. },
    CompileRule => ck::ChargePolicyError::CompileRule { .. },
    MatchRule => ck::ChargePolicyError::MatchRule { .. },
    CanonicalRank => ck::ChargePolicyError::CanonicalRank(_),
    Valence => ck::ChargePolicyError::Valence(_),
    PartialValence => ck::ChargePolicyError::PartialValence(_),
}, {
    /// Name of the source catalog rule, or undefined when the failure is not rule-specific.
    #[wasm_bindgen(getter)]
    pub fn rule(&self) -> Option<String> {
        use ck::ChargePolicyError as E;
        match self.inner.as_ref() {
            E::ParseRule { rule, .. } | E::CompileRule { rule, .. } | E::MatchRule { rule, .. } => Some((*rule).into()),
            _ => None,
        }
    }

    /// Typed child error associated with this policy failure.
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<ChargePolicySource> {
        charge_policy_source(&self.inner)
    }
}, source = ChargePolicySource, cause = charge_policy_source);

enum_error!(FragmentPolicyError, FragmentPolicyErrorKind, ck::FragmentPolicyError, {
    Components => ck::FragmentPolicyError::Components(_),
    FragmentSmiles => ck::FragmentPolicyError::FragmentSmiles(_),
    HydrogenCount => ck::FragmentPolicyError::HydrogenCount(_),
    Fragments => ck::FragmentPolicyError::Fragments(_),
    ParseRule => ck::FragmentPolicyError::ParseRule { .. },
    CompileRule => ck::FragmentPolicyError::CompileRule { .. },
    MatchRule => ck::FragmentPolicyError::MatchRule { .. },
}, {
    /// Zero-based index of the failing catalog rule, or undefined if no rule is associated.
    #[wasm_bindgen(getter)]
    pub fn index(&self) -> Option<usize> {
        use ck::FragmentPolicyError as E;
        match self.inner.as_ref() {
            E::ParseRule { index, .. } | E::CompileRule { index, .. } | E::MatchRule { index, .. } => Some(*index),
            _ => None,
        }
    }

    /// Name supplied for the failing catalog rule, or undefined if no rule is associated.
    #[wasm_bindgen(getter)]
    pub fn name(&self) -> Option<String> {
        use ck::FragmentPolicyError as E;
        match self.inner.as_ref() {
            E::ParseRule { name, .. } | E::CompileRule { name, .. } | E::MatchRule { name, .. } => Some(name.clone()),
            _ => None,
        }
    }

    /// Typed child error associated with this policy failure; also exposed as cause.
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<FragmentPolicySource> {
        policy_source(&self.inner)
    }
}, source = FragmentPolicySource, cause = policy_source);

fn operation_source(
    owner: &ReadonlyValue<ck::FragmentStandardizationError>,
) -> Option<FragmentStandardizationSource> {
    use ck::FragmentStandardizationError as E;
    Some(match owner.as_ref() {
        E::Policy(_) => child!(owner, E::Policy, FragmentPolicyError),
        E::Operation(_) => child!(owner, E::Operation, OperationError),
    })
}

enum_error!(FragmentStandardizationError, FragmentStandardizationErrorKind, ck::FragmentStandardizationError, {
    Policy => ck::FragmentStandardizationError::Policy(_),
    Operation => ck::FragmentStandardizationError::Operation(_),
}, {}, source = FragmentStandardizationSource, cause = operation_source);

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(
        typescript_type = "SmartsParseError | QueryCompileError | SubstructMatchError | TopologyEditError | PropertyValueError | ValenceError"
    )]
    #[derive(Clone)]
    pub type MetalDisconnectionSource;
    #[wasm_bindgen(
        typescript_type = "SmartsParseError | QueryCompileError | SubstructMatchError | TopologyEditError | ValenceError"
    )]
    #[derive(Clone)]
    pub type MetalDisconnectionCause;
    #[wasm_bindgen(typescript_type = "ReactionParseError | ReactionInitializationError")]
    #[derive(Clone)]
    pub type NormalizationCatalogSource;
    #[wasm_bindgen(
        typescript_type = "NormalizationCatalogError | RingFindingError | ReactionApplyError | SanitizeError"
    )]
    #[derive(Clone)]
    pub type FunctionalGroupNormalizationSource;
    #[wasm_bindgen(
        typescript_type = "NonNullable<NormalizationCatalogError['cause']> | RingFindingError | ReactionApplyError | SanitizeError"
    )]
    #[derive(Clone)]
    pub type FunctionalGroupNormalizationCause;
    #[wasm_bindgen(
        typescript_type = "NormalizationCatalogError | FragmentPreparationError | FragmentRecombinationError | ReactionRunError | SanitizeError | SmilesParseError"
    )]
    #[derive(Clone)]
    pub type FragmentNormalizationSource;
    #[wasm_bindgen(
        typescript_type = "NonNullable<NormalizationCatalogError['cause']> | FragmentPreparationError | FragmentRecombinationError | ReactionRunError | SanitizeError | SmilesParseError"
    )]
    #[derive(Clone)]
    pub type FragmentNormalizationCause;
    #[wasm_bindgen(typescript_type = "MoleculeFragmentsError | ValenceError | RingFindingError")]
    #[derive(Clone)]
    pub type FragmentPreparationSource;
    #[wasm_bindgen(
        typescript_type = "NonNullable<MoleculeFragmentsError['cause']> | ValenceError | RingFindingError"
    )]
    #[derive(Clone)]
    pub type FragmentPreparationCause;
    #[wasm_bindgen(
        typescript_type = "IndexedGraphError | MoleculePropertyError | AtomPropertyError | BondValueError"
    )]
    #[derive(Clone)]
    pub type FragmentRecombinationSource;
    #[wasm_bindgen(
        typescript_type = "HydrogenError | MetalDisconnectionError | FunctionalGroupNormalizationError | FragmentNormalizationError | ChargePolicyError | LegacyStereoError | FragmentStandardizationError | OperationError"
    )]
    #[derive(Clone)]
    pub type MoleculeStandardizationSource;
}

fn metal_disconnection_source(
    owner: &ReadonlyValue<ck::MetalDisconnectionError>,
) -> Option<MetalDisconnectionSource> {
    use ck::MetalDisconnectionError as E;
    Some(match owner.as_ref() {
        E::ParseRule { .. } => SmartsParseError::from_owner(owner.child(|e| match e {
            E::ParseRule { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::CompileRule { .. } => QueryCompileError::from_owner(owner.child(|e| match e {
            E::CompileRule { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::MatchRule { .. } => SubstructMatchError::from_owner(owner.child(|e| match e {
            E::MatchRule { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::TopologyEdit(_) => child!(owner, E::TopologyEdit, TopologyEditError),
        E::PropertyValue(_) => child!(owner, E::PropertyValue, PropertyValueError),
        E::Valence(_) => child!(owner, E::Valence, ValenceError),
        E::InvalidMatch { .. }
        | E::MissingMatchedBond { .. }
        | E::ValenceAssignmentLength { .. }
        | E::MissingMetalValenceList { .. } => return None,
    })
}

fn metal_disconnection_cause(
    owner: &ReadonlyValue<ck::MetalDisconnectionError>,
) -> Option<MetalDisconnectionCause> {
    if matches!(
        owner.as_ref(),
        ck::MetalDisconnectionError::PropertyValue(_)
    ) {
        return None;
    }
    metal_disconnection_source(owner).map(JsCast::unchecked_into)
}

enum_error!(MetalDisconnectionError, MetalDisconnectionErrorKind, ck::MetalDisconnectionError, {
    ParseRule => ck::MetalDisconnectionError::ParseRule { .. },
    CompileRule => ck::MetalDisconnectionError::CompileRule { .. },
    MatchRule => ck::MetalDisconnectionError::MatchRule { .. },
    TopologyEdit => ck::MetalDisconnectionError::TopologyEdit(_),
    PropertyValue => ck::MetalDisconnectionError::PropertyValue(_),
    InvalidMatch => ck::MetalDisconnectionError::InvalidMatch { .. },
    MissingMatchedBond => ck::MetalDisconnectionError::MissingMatchedBond { .. },
    ValenceAssignmentLength => ck::MetalDisconnectionError::ValenceAssignmentLength { .. },
    Valence => ck::MetalDisconnectionError::Valence(_),
    MissingMetalValenceList => ck::MetalDisconnectionError::MissingMetalValenceList { .. },
}, {
    #[wasm_bindgen(getter)]
    pub fn rule(&self) -> Option<String> {
        use ck::MetalDisconnectionError as E;
        match self.inner.as_ref() {
            E::ParseRule { rule, .. }
            | E::CompileRule { rule, .. }
            | E::MatchRule { rule, .. }
            | E::InvalidMatch { rule, .. } => Some((*rule).into()),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn atom(&self) -> Option<usize> {
        match *self.inner {
            ck::MetalDisconnectionError::MissingMetalValenceList { atom } => Some(atom.index()),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn metal(&self) -> Option<usize> {
        match *self.inner {
            ck::MetalDisconnectionError::MissingMatchedBond { metal, .. } => Some(metal.index()),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn ligand(&self) -> Option<usize> {
        match *self.inner {
            ck::MetalDisconnectionError::MissingMatchedBond { ligand, .. } => Some(ligand.index()),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn field(&self) -> Option<String> {
        match self.inner.as_ref() {
            ck::MetalDisconnectionError::ValenceAssignmentLength { field, .. } => {
                Some((*field).into())
            }
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn expected(&self) -> Option<usize> {
        match *self.inner {
            ck::MetalDisconnectionError::InvalidMatch { expected, .. }
            | ck::MetalDisconnectionError::ValenceAssignmentLength { expected, .. } => {
                Some(expected)
            }
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn actual(&self) -> Option<usize> {
        match *self.inner {
            ck::MetalDisconnectionError::InvalidMatch { actual, .. }
            | ck::MetalDisconnectionError::ValenceAssignmentLength { actual, .. } => Some(actual),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<MetalDisconnectionSource> {
        metal_disconnection_source(&self.inner)
    }
}, source = MetalDisconnectionCause, cause = metal_disconnection_cause);

fn normalization_catalog_source(
    owner: &ReadonlyValue<ck::NormalizationCatalogError>,
) -> Option<NormalizationCatalogSource> {
    use ck::NormalizationCatalogError as E;
    Some(match owner.as_ref() {
        E::Parse { .. } => ReactionParseError::from_owner(owner.child(|e| match e {
            E::Parse { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::Initialization { .. } => {
            ReactionInitializationError::from_owner(owner.child(|e| match e {
                E::Initialization { source, .. } => source,
                _ => unreachable!(),
            }))
            .unchecked_into()
        }
        E::TransformShape { .. } => return None,
    })
}

enum_error!(NormalizationCatalogError, NormalizationCatalogErrorKind, ck::NormalizationCatalogError, {
    Parse => ck::NormalizationCatalogError::Parse { .. },
    Initialization => ck::NormalizationCatalogError::Initialization { .. },
    TransformShape => ck::NormalizationCatalogError::TransformShape { .. },
}, {
    #[wasm_bindgen(getter)]
    pub fn rule(&self) -> usize {
        match *self.inner {
            ck::NormalizationCatalogError::Parse { rule, .. }
            | ck::NormalizationCatalogError::Initialization { rule, .. }
            | ck::NormalizationCatalogError::TransformShape { rule, .. } => rule,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn name(&self) -> String {
        match self.inner.as_ref() {
            ck::NormalizationCatalogError::Parse { name, .. }
            | ck::NormalizationCatalogError::Initialization { name, .. }
            | ck::NormalizationCatalogError::TransformShape { name, .. } => (*name).into(),
        }
    }
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<NormalizationCatalogSource> {
        normalization_catalog_source(&self.inner)
    }
}, source = NormalizationCatalogSource, cause = normalization_catalog_source);

fn functional_group_normalization_source(
    owner: &ReadonlyValue<ck::FunctionalGroupNormalizationError>,
) -> Option<FunctionalGroupNormalizationSource> {
    use ck::FunctionalGroupNormalizationError as E;
    Some(match owner.as_ref() {
        E::Catalog(_) => child!(owner, E::Catalog, NormalizationCatalogError),
        E::RingPreparation(_) => child!(owner, E::RingPreparation, RingFindingError),
        E::Apply { .. } => ReactionApplyError::from_owner(owner.child(|e| match e {
            E::Apply { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::Sanitize { .. } => SanitizeError::from_owner(owner.child(|e| match e {
            E::Sanitize { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
    })
}

fn functional_group_normalization_cause(
    owner: &ReadonlyValue<ck::FunctionalGroupNormalizationError>,
) -> Option<FunctionalGroupNormalizationCause> {
    use ck::FunctionalGroupNormalizationError as E;
    match owner.as_ref() {
        E::Catalog(_) => NormalizationCatalogError::native_cause(&owner.child(|e| match e {
            E::Catalog(catalog) => catalog,
            _ => unreachable!(),
        }))
        .map(JsCast::unchecked_into),
        _ => functional_group_normalization_source(owner).map(JsCast::unchecked_into),
    }
}

enum_error!(FunctionalGroupNormalizationError, FunctionalGroupNormalizationErrorKind, ck::FunctionalGroupNormalizationError, {
    Catalog => ck::FunctionalGroupNormalizationError::Catalog(_),
    RingPreparation => ck::FunctionalGroupNormalizationError::RingPreparation(_),
    Apply => ck::FunctionalGroupNormalizationError::Apply { .. },
    Sanitize => ck::FunctionalGroupNormalizationError::Sanitize { .. },
}, {
    #[wasm_bindgen(getter)]
    pub fn rule(&self) -> Option<usize> {
        match *self.inner {
            ck::FunctionalGroupNormalizationError::Apply { rule, .. }
            | ck::FunctionalGroupNormalizationError::Sanitize { rule, .. } => Some(rule),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<FunctionalGroupNormalizationSource> {
        functional_group_normalization_source(&self.inner)
    }
}, source = FunctionalGroupNormalizationCause, cause = functional_group_normalization_cause);

fn fragment_normalization_source(
    owner: &ReadonlyValue<ck::FragmentNormalizationError>,
) -> Option<FragmentNormalizationSource> {
    use ck::FragmentNormalizationError as E;
    Some(match owner.as_ref() {
        E::Catalog(_) => child!(owner, E::Catalog, NormalizationCatalogError),
        E::Preparation(_) => child!(owner, E::Preparation, FragmentPreparationError),
        E::Recombination(_) => child!(owner, E::Recombination, FragmentRecombinationError),
        E::Products { .. } => ReactionRunError::from_owner(owner.child(|e| match e {
            E::Products { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::Sanitize { .. } => SanitizeError::from_owner(owner.child(|e| match e {
            E::Sanitize { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::CanonicalSmiles { .. } => SmilesParseError::from_owner(owner.child(|e| match e {
            E::CanonicalSmiles { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::EmptyProductSet { .. } | E::InvalidOrigin { .. } => return None,
    })
}

fn fragment_normalization_cause(
    owner: &ReadonlyValue<ck::FragmentNormalizationError>,
) -> Option<FragmentNormalizationCause> {
    use ck::FragmentNormalizationError as E;
    match owner.as_ref() {
        E::Catalog(_) => NormalizationCatalogError::native_cause(&owner.child(|e| match e {
            E::Catalog(catalog) => catalog,
            _ => unreachable!(),
        }))
        .map(JsCast::unchecked_into),
        _ => fragment_normalization_source(owner).map(JsCast::unchecked_into),
    }
}

enum_error!(FragmentNormalizationError, FragmentNormalizationErrorKind, ck::FragmentNormalizationError, {
    Catalog => ck::FragmentNormalizationError::Catalog(_),
    Preparation => ck::FragmentNormalizationError::Preparation(_),
    Recombination => ck::FragmentNormalizationError::Recombination(_),
    Products => ck::FragmentNormalizationError::Products { .. },
    EmptyProductSet => ck::FragmentNormalizationError::EmptyProductSet { .. },
    Sanitize => ck::FragmentNormalizationError::Sanitize { .. },
    CanonicalSmiles => ck::FragmentNormalizationError::CanonicalSmiles { .. },
    InvalidOrigin => ck::FragmentNormalizationError::InvalidOrigin { .. },
}, {
    #[wasm_bindgen(getter)]
    pub fn rule(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentNormalizationError::Products { rule, .. }
            | ck::FragmentNormalizationError::EmptyProductSet { rule, .. }
            | ck::FragmentNormalizationError::Sanitize { rule, .. }
            | ck::FragmentNormalizationError::CanonicalSmiles { rule, .. }
            | ck::FragmentNormalizationError::InvalidOrigin { rule, .. } => Some(rule),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn set(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentNormalizationError::EmptyProductSet { set, .. } => Some(set),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn kind(&self) -> Option<String> {
        match self.inner.as_ref() {
            ck::FragmentNormalizationError::InvalidOrigin { kind, .. } => Some((*kind).into()),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn input(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentNormalizationError::InvalidOrigin { input, .. } => Some(input),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn row(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentNormalizationError::InvalidOrigin { row, .. } => Some(row),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn count(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentNormalizationError::InvalidOrigin { count, .. } => Some(count),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<FragmentNormalizationSource> {
        fragment_normalization_source(&self.inner)
    }
}, source = FragmentNormalizationCause, cause = fragment_normalization_cause);

fn fragment_preparation_source(
    owner: &ReadonlyValue<ck::FragmentPreparationError>,
) -> Option<FragmentPreparationSource> {
    use ck::FragmentPreparationError as E;
    Some(match owner.as_ref() {
        E::Extraction(_) => child!(owner, E::Extraction, MoleculeFragmentsError),
        E::PropertyCache { .. } => ValenceError::from_owner(owner.child(|e| match e {
            E::PropertyCache { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::Rings { .. } => RingFindingError::from_owner(owner.child(|e| match e {
            E::Rings { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
    })
}

fn fragment_preparation_cause(
    owner: &ReadonlyValue<ck::FragmentPreparationError>,
) -> Option<FragmentPreparationCause> {
    use ck::FragmentPreparationError as E;
    match owner.as_ref() {
        E::Extraction(_) => MoleculeFragmentsError::native_cause(&owner.child(|e| match e {
            E::Extraction(extraction) => extraction,
            _ => unreachable!(),
        }))
        .map(JsCast::unchecked_into),
        _ => fragment_preparation_source(owner).map(JsCast::unchecked_into),
    }
}

enum_error!(FragmentPreparationError, FragmentPreparationErrorKind, ck::FragmentPreparationError, {
    Extraction => ck::FragmentPreparationError::Extraction(_),
    PropertyCache => ck::FragmentPreparationError::PropertyCache { .. },
    Rings => ck::FragmentPreparationError::Rings { .. },
}, {
    #[wasm_bindgen(getter)]
    pub fn fragment(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentPreparationError::PropertyCache { fragment, .. }
            | ck::FragmentPreparationError::Rings { fragment, .. } => Some(fragment),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn atom(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentPreparationError::PropertyCache { atom, .. } => Some(atom),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<FragmentPreparationSource> {
        fragment_preparation_source(&self.inner)
    }
}, source = FragmentPreparationCause, cause = fragment_preparation_cause);

fn fragment_recombination_source(
    owner: &ReadonlyValue<ck::FragmentRecombinationError>,
) -> Option<FragmentRecombinationSource> {
    use ck::FragmentRecombinationError as E;
    Some(match owner.as_ref() {
        E::Append(_) => child!(owner, E::Append, IndexedGraphError),
        E::MoleculeProperties(_) => child!(owner, E::MoleculeProperties, MoleculePropertyError),
        E::AtomProperties { .. } => AtomPropertyError::from_owner(owner.child(|e| match e {
            E::AtomProperties { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::BondProperties { .. } => BondValueError::from_owner(owner.child(|e| match e {
            E::BondProperties { source, .. } => source,
            _ => unreachable!(),
        }))
        .unchecked_into(),
        E::EmptyFragment { .. } | E::AtomOriginCount { .. } | E::BondOriginCount { .. } => {
            return None;
        }
    })
}

enum_error!(FragmentRecombinationError, FragmentRecombinationErrorKind, ck::FragmentRecombinationError, {
    Append => ck::FragmentRecombinationError::Append(_),
    EmptyFragment => ck::FragmentRecombinationError::EmptyFragment { .. },
    AtomOriginCount => ck::FragmentRecombinationError::AtomOriginCount { .. },
    BondOriginCount => ck::FragmentRecombinationError::BondOriginCount { .. },
    MoleculeProperties => ck::FragmentRecombinationError::MoleculeProperties(_),
    AtomProperties => ck::FragmentRecombinationError::AtomProperties { .. },
    BondProperties => ck::FragmentRecombinationError::BondProperties { .. },
}, {
    #[wasm_bindgen(getter)]
    pub fn fragment(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentRecombinationError::EmptyFragment { fragment }
            | ck::FragmentRecombinationError::AtomOriginCount { fragment, .. }
            | ck::FragmentRecombinationError::BondOriginCount { fragment, .. } => Some(fragment),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn origins(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentRecombinationError::AtomOriginCount { origins, .. }
            | ck::FragmentRecombinationError::BondOriginCount { origins, .. } => Some(origins),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn atoms(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentRecombinationError::AtomOriginCount { atoms, .. } => Some(atoms),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn bonds(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentRecombinationError::BondOriginCount { bonds, .. } => Some(bonds),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn atom(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentRecombinationError::AtomProperties { atom, .. } => Some(atom.index()),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn bond(&self) -> Option<usize> {
        match *self.inner {
            ck::FragmentRecombinationError::BondProperties { bond, .. } => Some(bond.index()),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<FragmentRecombinationSource> {
        fragment_recombination_source(&self.inner)
    }
}, source = FragmentRecombinationSource, cause = fragment_recombination_source);

fn molecule_standardization_source(
    owner: &ReadonlyValue<ck::MoleculeStandardizationError>,
) -> MoleculeStandardizationSource {
    use ck::MoleculeStandardizationError as E;
    match owner.as_ref() {
        E::HydrogenRemoval(_) => child!(
            owner,
            E::HydrogenRemoval,
            crate::hydrogen_errors::HydrogenError
        ),
        E::MetalDisconnection(_) => child!(owner, E::MetalDisconnection, MetalDisconnectionError),
        E::FunctionalGroupNormalization(_) => child!(
            owner,
            E::FunctionalGroupNormalization,
            FunctionalGroupNormalizationError
        ),
        E::FragmentNormalization(_) => {
            child!(owner, E::FragmentNormalization, FragmentNormalizationError)
        }
        E::Reionization(_) => child!(owner, E::Reionization, ChargePolicyError),
        E::Stereochemistry(_) => child!(
            owner,
            E::Stereochemistry,
            crate::legacy_stereo_errors::LegacyStereoError
        ),
        E::FragmentSelection(_) => {
            child!(owner, E::FragmentSelection, FragmentStandardizationError)
        }
        E::Uncharging(_) => child!(owner, E::Uncharging, ChargePolicyError),
        E::Runtime(_) => child!(owner, E::Runtime, OperationError),
    }
}

enum_error!(MoleculeStandardizationError, MoleculeStandardizationErrorKind, ck::MoleculeStandardizationError, {
    HydrogenRemoval => ck::MoleculeStandardizationError::HydrogenRemoval(_),
    MetalDisconnection => ck::MoleculeStandardizationError::MetalDisconnection(_),
    FunctionalGroupNormalization => ck::MoleculeStandardizationError::FunctionalGroupNormalization(_),
    FragmentNormalization => ck::MoleculeStandardizationError::FragmentNormalization(_),
    Reionization => ck::MoleculeStandardizationError::Reionization(_),
    Stereochemistry => ck::MoleculeStandardizationError::Stereochemistry(_),
    FragmentSelection => ck::MoleculeStandardizationError::FragmentSelection(_),
    Uncharging => ck::MoleculeStandardizationError::Uncharging(_),
    Runtime => ck::MoleculeStandardizationError::Runtime(_),
}, {
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> MoleculeStandardizationSource {
        molecule_standardization_source(&self.inner)
    }
}, source = MoleculeStandardizationSource, cause = |owner| Some(molecule_standardization_source(owner)));
