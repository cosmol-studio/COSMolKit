//! Recursive error projections for fragment policies.
use crate::{
    canonical_errors::CanonicalRankError,
    errors::{child, enum_error},
    fragment_errors::MoleculeFragmentsError,
    match_errors::SubstructMatchError,
    operation_errors::OperationError,
    path_errors::PathError,
    query_compile_error::QueryCompileError,
    smarts_parse_errors::SmartsParseError,
    smiles_errors::FragmentWriteInputError,
    storage::ReadonlyValue,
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
