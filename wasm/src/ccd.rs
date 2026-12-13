//! Immutable dictionary handles and the structural view of a selected block.

use crate::{
    bio_read_errors::CifReadError,
    builder::Points3,
    errors::error_projection,
    fields::{Field, TextArray},
    group_values::Point3,
    input,
    storage::NativeField,
};
use cosmolkit as ck;
use tsify::{Ts, Tsify};
use wasm_bindgen::{JsCast, prelude::*};

ck::__ck_configuration_CcdComponentParams!(
    crate::project_parameters,
    ck::CcdComponentParams,
    {},
    { CcdComponentParams }
);

crate::enums::enum_value!(CcdComponentBondType, "CcdComponentBondType" {
    Single => 1 = "single", Double => 2 = "double", Triple => 3 = "triple",
    Quadruple => 4 = "quadruple", AromaticSingle => 5 = "aromatic_single",
    AromaticDouble => 6 = "aromatic_double", AromaticTriple => 7 = "aromatic_triple",
    Aromatic => 9 = "aromatic"
});

crate::enums::enum_value!(CcdComponentErrorKind, "CcdComponentErrorKind" {
    InvalidFile = "invalid_file", Deserialization = "deserialization", Key = "key",
    Index = "index", Value = "value", Overflow = "overflow"
});

error_projection!(CcdComponentError, ck::CcdComponentError, {
    #[wasm_bindgen(getter)]
    pub fn kind(&self) -> CcdComponentErrorKind {
        self.inner.kind.into()
    }
    #[wasm_bindgen(getter)]
    pub fn message(&self) -> String {
        self.inner.message.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn warnings(&self) -> Result<Ts<TextArray>, JsValue> {
        texts(self.inner.warnings.clone())
    }
});

pub(crate) fn texts(values: Vec<String>) -> Result<Ts<TextArray>, JsValue> {
    let result = TextArray(values).into_ts().map_err(JsError::from)?;
    js_sys::Object::freeze(result.js_value().unchecked_ref::<js_sys::Object>());
    Ok(result)
}

#[wasm_bindgen]
pub struct CcdDictionary(ck::CcdDictionary);

#[wasm_bindgen]
impl CcdDictionary {
    #[wasm_bindgen(js_name = fromCif)]
    pub fn from_cif(text: Ts<input::TextInput>) -> Result<Self, JsValue> {
        ck::CcdDictionary::from_cif(&input::read::<String>(text)?)
            .map(Self)
            .map_err(CifReadError::from_rust)
    }

    #[wasm_bindgen(getter)]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    #[wasm_bindgen(getter, js_name = isEmpty)]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    #[wasm_bindgen(getter)]
    pub fn codes(&self) -> Result<Ts<TextArray>, JsValue> {
        texts(self.0.codes().into_iter().map(str::to_owned).collect())
    }

    pub fn get(&self, code: Ts<input::TextInput>) -> Result<Option<CcdEntry>, JsValue> {
        Ok(self.0.get(&input::read::<String>(code)?).map(CcdEntry))
    }
}

/// A decoded column contains null for each unquoted CIF null token.
#[derive(serde::Serialize, Tsify)]
#[serde(transparent)]
#[tsify(missing_as_null)]
pub struct CcdColumn(#[tsify(type = "ReadonlyArray<string | null>")] Vec<Option<String>>);

#[wasm_bindgen]
pub struct CcdEntry(pub(crate) ck::CcdEntry);

#[wasm_bindgen]
impl CcdEntry {
    #[wasm_bindgen(getter)]
    pub fn name(&self) -> String {
        self.0.name().to_owned()
    }

    #[wasm_bindgen(getter, js_name = categoryNames)]
    pub fn category_names(&self) -> Result<Ts<TextArray>, JsValue> {
        texts(self.0.category_names())
    }

    #[wasm_bindgen(js_name = columnNames)]
    pub fn column_names(&self, category: Ts<input::TextInput>) -> Result<Ts<TextArray>, JsValue> {
        let tags = self
            .0
            .column_names(&input::read::<String>(category)?)
            .map_err(CifReadError::from_rust)?;
        texts(tags.into_iter().map(str::to_owned).collect())
    }

    #[wasm_bindgen(js_name = rawColumn)]
    pub fn raw_column(&self, tag: Ts<input::TextInput>) -> Result<Option<Ts<TextArray>>, JsValue> {
        self.0
            .raw_column(&input::read::<String>(tag)?)
            .map(|values| texts(values.into_iter().map(str::to_owned).collect()))
            .transpose()
    }

    pub fn column(&self, tag: Ts<input::TextInput>) -> Result<Option<Ts<CcdColumn>>, JsValue> {
        let Some(values) = self.0.column(&input::read::<String>(tag)?) else {
            return Ok(None);
        };
        let result = CcdColumn(values).into_ts().map_err(JsError::from)?;
        js_sys::Object::freeze(result.js_value().unchecked_ref::<js_sys::Object>());
        Ok(Some(result))
    }

    #[wasm_bindgen(js_name = componentAtoms)]
    pub fn component_atoms(
        &self,
        params: Option<CcdComponentParamsInput>,
    ) -> Result<CcdComponent, JsValue> {
        CcdComponentParams::with_input(params.as_ref(), |params| {
            self.0
                .component_atoms_with_params(params)
                .map(CcdComponent)
                .map_err(CcdComponentError::from_rust)
        })
    }
}

#[wasm_bindgen]
pub struct CcdComponent(ck::CcdComponent);

#[wasm_bindgen]
impl CcdComponent {
    #[wasm_bindgen(getter)]
    pub fn atoms(&self) -> Result<CcdComponentAtoms, JsValue> {
        <Vec<ck::CcdComponentAtom> as Field>::get(NativeField::owned(self.0.atoms.clone()))
    }

    #[wasm_bindgen(getter)]
    pub fn coordinates(&self) -> Result<Ts<Points3>, JsValue> {
        Points3(
            self.0
                .coordinates
                .iter()
                .map(|xyz| Point3(xyz.map(f64::from)))
                .collect(),
        )
        .into_ts()
        .map_err(JsError::from)
        .map_err(Into::into)
    }

    #[wasm_bindgen(getter)]
    pub fn bonds(&self) -> Result<Option<CcdComponentBonds>, JsValue> {
        <Option<Vec<ck::CcdComponentBond>> as Field>::get(NativeField::owned(self.0.bonds.clone()))
    }

    #[wasm_bindgen(getter)]
    pub fn warnings(&self) -> Result<Ts<TextArray>, JsValue> {
        texts(self.0.warnings.clone())
    }
}

#[wasm_bindgen]
pub struct CcdComponentAtom(ck::CcdComponentAtom);
crate::fields::value_field!(
    ck::CcdComponentAtom,
    CcdComponentAtom,
    CcdComponentAtomInput,
    "CcdComponentAtom"
);
crate::fields::value_array!(
    ck::CcdComponentAtom,
    CcdComponentAtoms,
    "ReadonlyArray<CcdComponentAtom>"
);

#[wasm_bindgen]
impl CcdComponentAtom {
    #[wasm_bindgen(getter, js_name = chainId)]
    pub fn chain_id(&self) -> String {
        self.0.chain_id.clone()
    }
    #[wasm_bindgen(getter, js_name = resId)]
    pub fn res_id(&self) -> i64 {
        self.0.res_id
    }
    #[wasm_bindgen(getter, js_name = insCode)]
    pub fn ins_code(&self) -> String {
        self.0.ins_code.clone()
    }
    #[wasm_bindgen(getter, js_name = resName)]
    pub fn res_name(&self) -> String {
        self.0.res_name.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn hetero(&self) -> bool {
        self.0.hetero
    }
    #[wasm_bindgen(getter, js_name = atomName)]
    pub fn atom_name(&self) -> String {
        self.0.atom_name.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn element(&self) -> String {
        self.0.element.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn charge(&self) -> i64 {
        self.0.charge
    }
}

#[wasm_bindgen]
pub struct CcdComponentBond(ck::CcdComponentBond);
crate::fields::value_field!(
    ck::CcdComponentBond,
    CcdComponentBond,
    CcdComponentBondInput,
    "CcdComponentBond"
);
crate::fields::value_array!(
    ck::CcdComponentBond,
    CcdComponentBonds,
    "ReadonlyArray<CcdComponentBond>"
);

#[wasm_bindgen]
impl CcdComponentBond {
    #[wasm_bindgen(getter)]
    pub fn atom1(&self) -> u32 {
        self.0.atom1.value()
    }
    #[wasm_bindgen(getter)]
    pub fn atom2(&self) -> u32 {
        self.0.atom2.value()
    }
    #[wasm_bindgen(getter, js_name = bondType)]
    pub fn bond_type(&self) -> CcdComponentBondType {
        self.0.bond_type.into()
    }
}
