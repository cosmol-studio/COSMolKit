use crate::{
    Molecule,
    errors::enum_error,
    fields::Field,
    input, iterator,
    operation_errors::OperationError,
    storage::{NativeField, ReadonlyValue},
};
use cosmolkit as ck;
use tsify::Ts;
use wasm_bindgen::{JsCast, prelude::*};

/// Numeric method returned by parameter reads. Inputs also accept snake_case spellings.
#[wasm_bindgen]
#[derive(Clone, Copy)]
pub enum ResonanceMethod {
    RdkitCompatible,
    RdkitLike,
    RmgLike,
}

const _: () = {
    assert!(ResonanceMethod::RdkitCompatible as u32 == ck::ResonanceMethod::RdkitCompatible as u32);
    assert!(ResonanceMethod::RdkitLike as u32 == ck::ResonanceMethod::RdkitLike as u32);
    assert!(ResonanceMethod::RmgLike as u32 == ck::ResonanceMethod::RmgLike as u32);
};

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(typescript_type = "ResonanceMethod | string")]
    pub type ResonanceMethodInput;
}

impl Field for ck::ResonanceMethod {
    type Input = ResonanceMethodInput;
    // The generated options field uses the property's type. At runtime reads
    // always return the numeric enum, while writes accept either input form.
    type Output = ResonanceMethodInput;

    fn input(value: Self::Input) -> Result<Self, JsValue> {
        Self::decode(value.as_ref())
    }

    fn decode(value: &JsValue) -> Result<Self, JsValue> {
        if value.is_string() {
            return String::decode(value)?
                .parse()
                .map_err(|message: &'static str| js_sys::TypeError::new(message).into());
        }
        match u32::decode(value)? {
            value if value == ResonanceMethod::RdkitCompatible as u32 => Ok(Self::RdkitCompatible),
            value if value == ResonanceMethod::RdkitLike as u32 => Ok(Self::RdkitLike),
            value if value == ResonanceMethod::RmgLike as u32 => Ok(Self::RmgLike),
            _ => Err(js_sys::TypeError::new("unknown ResonanceMethod value").into()),
        }
    }

    fn get(value: NativeField<Self>) -> Result<Self::Output, JsValue> {
        value.read(|method| {
            let method = match method {
                Self::RdkitCompatible => ResonanceMethod::RdkitCompatible,
                Self::RdkitLike => ResonanceMethod::RdkitLike,
                Self::RmgLike => ResonanceMethod::RmgLike,
            };
            JsValue::from(method).unchecked_into()
        })
    }
}

ck::__ck_configuration_ResonanceParams!(crate::project_parameters, ck::ResonanceParams, {}, {
    ResonanceParams
});

#[wasm_bindgen]
impl Molecule {
    /// Search a sanitized, non-query molecule. The default is "rdkit_compatible".
    /// Omit charge and octet flags for "rmg_like". Renumbering atoms can change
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
                .map(ResonanceSupplier)
                .map_err(ResonanceError::from_rust),
            Some(params) => ResonanceParams::with_input(Some(params), |params| {
                molecule
                    .enumerate_resonance_with_params(params)
                    .map(ResonanceSupplier)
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
pub struct ResonanceSupplier(ck::ResonanceSupplier);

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
    pub fn len(&self) -> usize {
        self.0.len()
    }

    #[wasm_bindgen(getter, js_name = isEmpty)]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Whether the cap omitted drawings, or null for "rdkit_compatible",
    /// where the limit also affects the search.
    #[wasm_bindgen(getter)]
    pub fn truncated(&self) -> ResonanceTruncation {
        self.0
            .truncated()
            .map_or(JsValue::NULL, JsValue::from)
            .unchecked_into()
    }

    /// Returns null for an in-range slot the RDKit-compatible method could not materialize.
    pub fn get(&self, index: Ts<input::IndexInput>) -> Result<ResonanceSlot, JsValue> {
        self.0
            .get(input::read::<usize>(index)?)
            .map(|slot| project_slot(slot).unchecked_into())
            .map_err(ResonanceError::from_rust)
    }

    pub fn reset(&mut self) {
        self.0.reset();
    }

    pub fn next(&mut self) -> Result<ResonanceIteration, JsValue> {
        project_iteration(self.0.next())
    }

    /// Each new traversal starts at slot zero without moving the supplier's cursor.
    #[wasm_bindgen(js_name = "[Symbol.iterator]")]
    pub fn iterator(&self) -> ResonanceIterator {
        let mut supplier = self.0.clone();
        supplier.reset();
        ResonanceIterator(NativeField::owned(supplier))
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
    #[wasm_bindgen(typescript_type = "OperationError")]
    #[derive(Clone)]
    pub type ResonanceRuntimeCause;
    #[wasm_bindgen(typescript_type = "OperationError | string")]
    pub type ResonanceErrorSource;
}

fn runtime_cause(owner: &ReadonlyValue<ck::ResonanceError>) -> Option<ResonanceRuntimeCause> {
    match owner.as_ref() {
        ck::ResonanceError::Runtime { .. } => Some(
            OperationError::from_owner(owner.child(|error| match error {
                ck::ResonanceError::Runtime { source, .. } => source,
                _ => unreachable!("immutable native error variant"),
            }))
            .unchecked_into(),
        ),
        _ => None,
    }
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
            | ck::ResonanceError::Unsupported(reason)
            | ck::ResonanceError::ResourceLimit(reason) => Some(reason.into()),
            _ => None,
        }
    }

    #[wasm_bindgen(getter)]
    pub fn source(&self) -> Option<ResonanceErrorSource> {
        let source = match self.inner.as_ref() {
            ck::ResonanceError::Preparation(source) => source.to_string(),
            ck::ResonanceError::Materialization { source, .. } => source.to_string(),
            _ => return runtime_cause(&self.inner).map(JsCast::unchecked_into),
        };
        Some(JsValue::from(source).unchecked_into())
    }
}, source = ResonanceRuntimeCause, cause = runtime_cause);
