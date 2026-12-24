use crate::{
    Molecule,
    errors::{child, enum_error},
    input, iterator,
    kekulize_errors::KekulizeError,
    model_errors::AtomPropertyError,
    operation_errors::OperationError,
    sanitize_errors::SanitizeError,
    storage::{NativeField, ReadonlyValue},
    valence_errors::ValenceError,
};
use cosmolkit as ck;
use tsify::Ts;
use wasm_bindgen::{JsCast, prelude::*};

crate::enums::enum_value!(ResonanceMethod, "ResonanceMethod" {
    RdkitCompatible = "rdkit_compatible", RdkitLike = "rdkit_like", RmgLike = "rmg_like"
});

ck::__ck_configuration_ResonanceParams!(crate::project_parameters, ck::ResonanceParams, {}, {
    ResonanceParams
});

#[wasm_bindgen]
impl Molecule {
    /// Search a sanitized, non-query molecule. The default is ResonanceMethod.RdkitCompatible.
    /// Omit charge and octet flags for ResonanceMethod.RmgLike. Renumbering atoms can change
    /// which drawings fit under maxStructures (default 1000). The timeout in
    /// seconds applies only to search; zero disables it.
    #[wasm_bindgen(js_name = enumerateResonance)]
    pub fn enumerate_resonance(
        &self,
        params: Option<ResonanceParamsInput>,
    ) -> Result<ResonanceSupplier, JsValue> {
        let molecule = self.native()?;
        match params.as_ref() {
            None => molecule
                .enumerate_resonance()
                .map(|supplier| ResonanceSupplier(NativeField::owned(supplier)))
                .map_err(ResonanceError::from_rust),
            Some(params) => ResonanceParams::with_input(Some(params), |params| {
                molecule
                    .enumerate_resonance_with_params(params)
                    .map(|supplier| ResonanceSupplier(NativeField::owned(supplier)))
                    .map_err(ResonanceError::from_rust)
            }),
        }
    }
}

/// Each read builds a molecule from the original snapshot. A failed RDKit slot
/// yields null. A native drawing that cannot be built throws a ResonanceError
/// without invalidating later slots.
///
/// The supplier does not reassign bond stereochemistry for each drawing.
/// A double bond that becomes single can retain its original E/Z annotation.
#[wasm_bindgen]
pub struct ResonanceSupplier(NativeField<ck::ResonanceSupplier>);

#[wasm_bindgen]
pub struct ResonanceIterator(NativeField<ck::ResonanceSupplier>);

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(typescript_type = "Molecule | null")]
    pub type ResonanceSlot;
    #[wasm_bindgen(typescript_type = "boolean | null")]
    pub type ResonanceTruncation;
    #[wasm_bindgen(typescript_type = "IteratorResult<Molecule | null, undefined>")]
    pub type ResonanceIteration;
}

fn project_slot(slot: Option<ck::Molecule>) -> JsValue {
    slot.map(Molecule::from)
        .map_or(JsValue::NULL, JsValue::from)
}

fn project_iteration(
    item: Option<<ck::ResonanceSupplier as Iterator>::Item>,
) -> Result<ResonanceIteration, JsValue> {
    let item = item.transpose().map_err(ResonanceError::from_rust)?;
    iterator::result(item.map(project_slot)).map(JsCast::unchecked_into)
}

#[wasm_bindgen]
impl ResonanceSupplier {
    #[wasm_bindgen(getter)]
    pub fn len(&self) -> Result<usize, JsValue> {
        self.0.read(ck::ResonanceSupplier::len)
    }

    #[wasm_bindgen(getter, js_name = isEmpty)]
    pub fn is_empty(&self) -> Result<bool, JsValue> {
        self.0.read(ck::ResonanceSupplier::is_empty)
    }

    /// Null for the RDKit-compatible search where the cap also affects selection.
    #[wasm_bindgen(getter)]
    pub fn truncated(&self) -> Result<ResonanceTruncation, JsValue> {
        Ok(self
            .0
            .read(ck::ResonanceSupplier::truncated)?
            .map_or(JsValue::NULL, JsValue::from)
            .unchecked_into())
    }

    /// Returns null for an in-range slot the RDKit-compatible method could not materialize.
    pub fn get(&self, index: Ts<input::IndexInput>) -> Result<ResonanceSlot, JsValue> {
        let index = input::read::<usize>(index)?;
        self.0
            .read(|supplier| supplier.get(index))?
            .map(|slot| project_slot(slot).unchecked_into())
            .map_err(ResonanceError::from_rust)
    }

    pub fn reset(&self) -> Result<(), JsValue> {
        self.0.write(ck::ResonanceSupplier::reset)
    }

    pub fn next(&self) -> Result<ResonanceIteration, JsValue> {
        project_iteration(self.0.write(Iterator::next)?)
    }

    /// Iterator handles share the supplier cursor. Call reset() to rewind.
    #[wasm_bindgen(js_name = "[Symbol.iterator]")]
    pub fn iterator(&self) -> ResonanceIterator {
        ResonanceIterator(self.0.clone())
    }
}

#[wasm_bindgen]
impl ResonanceIterator {
    #[wasm_bindgen(js_name = "[Symbol.iterator]")]
    pub fn iterator(&self) -> Self {
        Self(self.0.clone())
    }

    pub fn next(&self) -> Result<ResonanceIteration, JsValue> {
        project_iteration(self.0.write(Iterator::next)?)
    }
}

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(typescript_type = "ResonanceFailure | OperationError")]
    #[derive(Clone)]
    pub type ResonanceErrorSource;
    #[wasm_bindgen(
        typescript_type = "ValenceError | KekulizeError | SanitizeError | AtomPropertyError"
    )]
    #[derive(Clone)]
    pub type ResonanceFailureSource;
}

fn failure_source(owner: &ReadonlyValue<ck::ResonanceFailure>) -> Option<ResonanceFailureSource> {
    use ck::ResonanceFailure as F;
    Some(match owner.as_ref() {
        F::Valence(_) => child!(owner, F::Valence, ValenceError),
        F::Kekulize(_) => child!(owner, F::Kekulize, KekulizeError),
        F::Sanitize(_) => child!(owner, F::Sanitize, SanitizeError),
        F::Properties(_) => child!(owner, F::Properties, AtomPropertyError),
        _ => return None,
    })
}

enum_error!(ResonanceFailure, ResonanceFailureKind, ck::ResonanceFailure, {
    InvalidOptions => ck::ResonanceFailure::InvalidOptions(_),
    Timeout => ck::ResonanceFailure::Timeout,
    ResourceLimit => ck::ResonanceFailure::ResourceLimit(_),
    Valence => ck::ResonanceFailure::Valence(_),
    Kekulize => ck::ResonanceFailure::Kekulize(_),
    Sanitize => ck::ResonanceFailure::Sanitize(_),
    Properties => ck::ResonanceFailure::Properties(_),
    BondOrder => ck::ResonanceFailure::BondOrder(_),
    Range => ck::ResonanceFailure::Range(_),
    Infeasible => ck::ResonanceFailure::Infeasible,
    Drift => ck::ResonanceFailure::Drift(_),
    Index => ck::ResonanceFailure::Index(_),
    EmptyDepth => ck::ResonanceFailure::EmptyDepth,
}, {
    #[wasm_bindgen(getter)]
    pub fn reason(&self) -> Option<String> {
        use ck::ResonanceFailure::*;
        match *self.inner.as_ref() {
            InvalidOptions(s) | ResourceLimit(s) | Range(s) | Drift(s) => Some(s.into()),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn bond(&self) -> Option<usize> {
        match *self.inner.as_ref() { ck::ResonanceFailure::BondOrder(b) => Some(b.index()), _ => None }
    }
    #[wasm_bindgen(getter)]
    pub fn index(&self) -> Option<usize> {
        match *self.inner.as_ref() { ck::ResonanceFailure::Index(i) => Some(i), _ => None }
    }
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<ResonanceFailureSource> {
        failure_source(&self.inner)
    }
}, source = ResonanceFailureSource, cause = failure_source);

fn resonance_source(owner: &ReadonlyValue<ck::ResonanceError>) -> Option<ResonanceErrorSource> {
    use ck::ResonanceError::*;
    Some(
        match owner.as_ref() {
            Runtime { .. } => OperationError::from_owner(owner.child(|e| match e {
                Runtime { source, .. } => source,
                _ => unreachable!(),
            })),
            Preparation(_) | Unsupported(_) | Materialization { .. } => {
                ResonanceFailure::from_owner(owner.child(|e| match e {
                    Preparation(source) | Unsupported(source) | Materialization { source, .. } => {
                        source.as_ref()
                    }
                    _ => unreachable!(),
                }))
            }
            _ => return None,
        }
        .unchecked_into(),
    )
}

enum_error!(ResonanceError, ResonanceErrorKind, ck::ResonanceError, {
    InvalidOptions => ck::ResonanceError::InvalidOptions(_),
    Unsupported => ck::ResonanceError::Unsupported(_),
    Timeout => ck::ResonanceError::Timeout,
    ResourceLimit => ck::ResonanceError::ResourceLimit(_),
    Index => ck::ResonanceError::Index { .. },
    Preparation => ck::ResonanceError::Preparation(_),
    Materialization => ck::ResonanceError::Materialization { .. },
    Runtime => ck::ResonanceError::Runtime { .. },
}, {
    #[wasm_bindgen(getter)]
    pub fn index(&self) -> Option<usize> {
        self.inner.index()
    }

    #[wasm_bindgen(getter)]
    pub fn len(&self) -> Option<usize> {
        match *self.inner {
            ck::ResonanceError::Index { len, .. } => Some(len),
            _ => None,
        }
    }

    #[wasm_bindgen(getter)]
    pub fn reason(&self) -> Option<String> {
        match *self.inner {
            ck::ResonanceError::InvalidOptions(reason)
            | ck::ResonanceError::ResourceLimit(reason) => Some(reason.into()),
            _ => None,
        }
    }

    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<ResonanceErrorSource> {
        resonance_source(&self.inner)
    }
}, source = ResonanceErrorSource, cause = resonance_source);
