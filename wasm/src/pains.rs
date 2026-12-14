//! PAINS projects the canonical readonly Rust search API.
use crate::{
    Molecule,
    fields::Field,
    storage::{NativeField, ReadonlyValue},
};
use cosmolkit as ck;
use wasm_bindgen::{JsCast, prelude::*};

crate::enums::enum_value!(PainsFamily, "PainsFamily" { A = "a", B = "b", C = "c" });
crate::fields::value_array!(ck::PainsFamily, PainsFamilies, "ReadonlyArray<PainsFamily>");
ck::__ck_configuration_PainsParams!(crate::project_parameters, ck::PainsParams, {}, {
    PainsParams
});

/// One matching PAINS rule and its first merged-query-to-target mapping.
#[wasm_bindgen]
pub struct PainsMatch(ck::PainsMatch);

#[wasm_bindgen]
impl PainsMatch {
    /// Catalog family containing the rule.
    #[wasm_bindgen(getter)]
    pub fn family(&self) -> PainsFamily {
        self.0.family().into()
    }
    /// Exact upstream PAINS rule description.
    #[wasm_bindgen(getter)]
    pub fn name(&self) -> String {
        self.0.name().into()
    }
    /// Target atom indices in merged query atom order.
    #[wasm_bindgen(getter, js_name = atomMapping)]
    pub fn atom_mapping(&self) -> Result<tsify::Ts<crate::fields::IndexArray>, JsValue> {
        Vec::<usize>::get(NativeField::owned(
            ck::AtomId::as_indices(self.0.atom_mapping()).to_vec(),
        ))
    }
}

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(typescript_type = "SmartsParseError | QueryCompileError | SubstructMatchError")]
    #[derive(Clone)]
    pub type PainsCause;
}

fn pains_cause(owner: &ReadonlyValue<ck::PainsError>) -> Option<PainsCause> {
    Some(match owner.as_ref() {
        ck::PainsError::Parse { .. } => crate::smarts_parse_errors::SmartsParseError::from_owner(
            owner.child(|error| match error {
                ck::PainsError::Parse { source, .. } => source,
                _ => unreachable!("immutable native error variant"),
            }),
        )
        .unchecked_into(),
        ck::PainsError::Compile { .. } => {
            crate::query_compile_error::QueryCompileError::from_owner(owner.child(|error| {
                match error {
                    ck::PainsError::Compile { source, .. } => source,
                    _ => unreachable!("immutable native error variant"),
                }
            }))
            .unchecked_into()
        }
        ck::PainsError::Match { .. } => {
            crate::match_errors::SubstructMatchError::from_owner(owner.child(|error| match error {
                ck::PainsError::Match { source, .. } => source,
                _ => unreachable!("immutable native error variant"),
            }))
            .unchecked_into()
        }
    })
}

crate::errors::enum_error!(PainsError, PainsErrorKind, ck::PainsError, {
    Parse => ck::PainsError::Parse { .. },
    Compile => ck::PainsError::Compile { .. },
    Match => ck::PainsError::Match { .. },
}, {
    /// Catalog family containing the failed rule.
    #[wasm_bindgen(getter)]
    pub fn family(&self) -> PainsFamily {
        match self.inner.as_ref() {
            ck::PainsError::Parse { family, .. } | ck::PainsError::Compile { family, .. } | ck::PainsError::Match { family, .. } => (*family).into(),
        }
    }
    /// Exact description of the failed rule.
    #[wasm_bindgen(getter)]
    pub fn name(&self) -> String {
        match self.inner.as_ref() {
            ck::PainsError::Parse { name, .. } | ck::PainsError::Compile { name, .. } | ck::PainsError::Match { name, .. } => (*name).into(),
        }
    }
    /// The actual parser, compiler or matcher cause.
    #[wasm_bindgen(getter)]
    pub fn source(&self) -> PainsCause { pains_cause(&self.inner).expect("all PAINS failures have a source") }
}, source = PainsCause, cause = pains_cause);

#[wasm_bindgen]
impl Molecule {
    /// Whether any selected PAINS rule matches; defaults to A, B and C.
    #[wasm_bindgen(js_name = hasPains)]
    pub fn has_pains(&self, params: Option<PainsParamsInput>) -> Result<bool, JsValue> {
        let native_mol = self.native()?;

        PainsParams::with_input(params.as_ref(), |params| {
            native_mol
                .has_pains_with_params(params)
                .map_err(PainsError::from_rust)
        })
    }

    /// First matching rule in selected catalog and entry order.
    #[wasm_bindgen(js_name = firstPainsMatch)]
    pub fn first_pains_match(
        &self,
        params: Option<PainsParamsInput>,
    ) -> Result<Option<PainsMatch>, JsValue> {
        let native_mol = self.native()?;

        PainsParams::with_input(params.as_ref(), |params| {
            native_mol
                .first_pains_match_with_params(params)
                .map(|found| found.map(PainsMatch))
                .map_err(PainsError::from_rust)
        })
    }

    /// Every matching rule, once per selected catalog occurrence.
    #[wasm_bindgen(js_name = painsMatches)]
    pub fn pains_matches(
        &self,
        params: Option<PainsParamsInput>,
    ) -> Result<Vec<PainsMatch>, JsValue> {
        let native_mol = self.native()?;

        PainsParams::with_input(params.as_ref(), |params| {
            native_mol
                .pains_matches_with_params(params)
                .map(|found| found.into_iter().map(PainsMatch).collect())
                .map_err(PainsError::from_rust)
        })
    }
}
