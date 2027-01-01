//! Chemical conversion is available when the BIO, IO and stereo owners are enabled.

use crate::{
    Molecule,
    ccd::{CcdEntry, texts},
    ccd_errors::CcdConversionError,
    fields::{Field, TextArray},
    storage::NativeField,
};
use cosmolkit as ck;
use tsify::Ts;
use wasm_bindgen::prelude::*;

ck::__ck_configuration_CcdMoleculeParams!(crate::project_parameters, ck::CcdMoleculeParams, {}, {
    CcdMoleculeParams
});

crate::enums::enum_value!(CcdStereoSource, "CcdStereoSource" {
    Coordinates = "coordinates", CoordinatesChecked = "coordinates_checked", Declared = "declared"
});

crate::enums::enum_value!(CcdReleaseStatus, "CcdReleaseStatus" {
    NotSet = "not_set", Del = "del", Hold = "hold", Hpub = "hpub",
    Obs = "obs", RefOnly = "ref_only", Rel = "rel"
});

#[wasm_bindgen]
impl CcdEntry {
    #[wasm_bindgen(js_name = toMolecule)]
    pub fn to_molecule(
        &self,
        params: Option<CcdMoleculeParamsInput>,
    ) -> Result<CcdMoleculeResult, JsValue> {
        CcdMoleculeParams::with_input(params.as_ref(), |p| {
            self.0
                .to_molecule_with_params(p)
                .map(CcdMoleculeResult)
                .map_err(CcdConversionError::from_rust)
        })
    }
}

#[wasm_bindgen]
pub struct CcdMoleculeResult(ck::CcdMoleculeResult);

#[wasm_bindgen]
impl CcdMoleculeResult {
    #[wasm_bindgen(getter)]
    pub fn molecule(&self) -> Molecule {
        Molecule::from(self.0.molecule().clone())
    }

    #[wasm_bindgen(getter)]
    pub fn properties(&self) -> CcdProperties {
        CcdProperties(self.0.properties().clone())
    }

    #[wasm_bindgen(getter)]
    pub fn descriptors(&self) -> Result<CcdDescriptors, JsValue> {
        <Vec<ck::CcdDescriptor> as Field>::get(NativeField::owned(self.0.descriptors().to_vec()))
    }

    #[wasm_bindgen(getter)]
    pub fn warnings(&self) -> Result<Ts<TextArray>, JsValue> {
        texts(self.0.warnings().to_vec())
    }

    #[wasm_bindgen(getter)]
    pub fn errors(&self) -> Result<Ts<TextArray>, JsValue> {
        texts(self.0.errors().to_vec())
    }

    #[wasm_bindgen(getter)]
    pub fn sanitized(&self) -> bool {
        self.0.sanitized()
    }
}

#[wasm_bindgen]
pub struct CcdProperties(ck::CcdProperties);

#[wasm_bindgen]
impl CcdProperties {
    #[wasm_bindgen(getter)]
    pub fn id(&self) -> String {
        self.0.id.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn name(&self) -> String {
        self.0.name.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn formula(&self) -> String {
        self.0.formula.clone()
    }
    #[wasm_bindgen(getter, js_name = modifiedDate)]
    pub fn modified_date(&self) -> CcdDate {
        CcdDate(self.0.modified_date)
    }
    #[wasm_bindgen(getter, js_name = pdbxReleaseStatus)]
    pub fn pdbx_release_status(&self) -> CcdReleaseStatus {
        self.0.pdbx_release_status.into()
    }
    #[wasm_bindgen(getter)]
    pub fn weight(&self) -> f64 {
        self.0.weight
    }
}

#[wasm_bindgen]
pub struct CcdDate(ck::CcdDate);

#[wasm_bindgen]
impl CcdDate {
    #[wasm_bindgen(getter)]
    pub fn year(&self) -> u16 {
        self.0.year
    }
    #[wasm_bindgen(getter)]
    pub fn month(&self) -> u8 {
        self.0.month
    }
    #[wasm_bindgen(getter)]
    pub fn day(&self) -> u8 {
        self.0.day
    }
}

#[wasm_bindgen]
pub struct CcdDescriptor(ck::CcdDescriptor);
crate::fields::value_field!(
    ck::CcdDescriptor,
    CcdDescriptor,
    CcdDescriptorInput,
    "CcdDescriptor"
);
crate::fields::value_array!(
    ck::CcdDescriptor,
    CcdDescriptors,
    "ReadonlyArray<CcdDescriptor>"
);

#[wasm_bindgen]
impl CcdDescriptor {
    #[wasm_bindgen(getter, js_name = descriptorType)]
    pub fn descriptor_type(&self) -> String {
        self.0.descriptor_type.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn program(&self) -> String {
        self.0.program.clone()
    }
    #[wasm_bindgen(getter, js_name = programVersion)]
    pub fn program_version(&self) -> String {
        self.0.program_version.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn value(&self) -> String {
        self.0.value.clone()
    }
}
