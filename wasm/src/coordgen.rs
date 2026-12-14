//! Existing native value/configuration projections for explicit CoordGen layout.
use crate::enums::enum_value;
use crate::{Molecule, input};
use cosmolkit as ck;
use wasm_bindgen::prelude::*;

#[cfg(feature = "cap-depict")]
enum_value!(Coordinate2DBackend,"Coordinate2DBackend" {Rdkit="rdkit",CoordGen="coord_gen"});
#[cfg(feature = "cap-depict")]
ck::__ck_configuration_CoordGenParams!(crate::project_parameters, ck::CoordGenParams, {}, {
    CoordGenParams
});

#[cfg(feature = "cap-depict")]
#[wasm_bindgen]
pub struct CoordGenTemplate(pub(crate) ck::CoordGenTemplate);
#[cfg(feature = "cap-depict")]
crate::fields::value_field!(
    ck::CoordGenTemplate,
    CoordGenTemplate,
    CoordGenTemplateInput,
    "CoordGenTemplate"
);
#[wasm_bindgen]
pub struct CoordGenTemplateSelection(pub(crate) ck::CoordGenTemplateSelection);
crate::fields::value_field!(
    ck::CoordGenTemplateSelection,
    CoordGenTemplateSelection,
    CoordGenTemplateSelectionInput,
    "CoordGenTemplateSelection"
);
#[wasm_bindgen]
pub enum CoordGenTemplateSelectionKind {
    Auto,
    TwoD,
    ThreeD,
}
#[wasm_bindgen]
impl CoordGenTemplateSelection {
    #[cfg(feature = "cap-depict")]
    pub fn auto() -> Self {
        Self(ck::CoordGenTemplateSelection::Auto)
    }
    #[cfg(feature = "cap-depict")]
    #[wasm_bindgen(js_name=twoD)]
    pub fn two_d(id: tsify::Ts<<usize as input::CheckedValue>::Wire>) -> Result<Self, JsValue> {
        Ok(Self(ck::CoordGenTemplateSelection::TwoD {
            id: input::read::<usize>(id)?,
        }))
    }
    #[cfg(feature = "cap-depict")]
    #[wasm_bindgen(js_name=threeD)]
    pub fn three_d(id: tsify::Ts<<usize as input::CheckedValue>::Wire>) -> Result<Self, JsValue> {
        Ok(Self(ck::CoordGenTemplateSelection::ThreeD {
            id: input::read::<usize>(id)?,
        }))
    }
    #[wasm_bindgen(getter)]
    pub fn variant(&self) -> CoordGenTemplateSelectionKind {
        match self.0 {
            ck::CoordGenTemplateSelection::Auto => CoordGenTemplateSelectionKind::Auto,
            ck::CoordGenTemplateSelection::TwoD { .. } => CoordGenTemplateSelectionKind::TwoD,
            ck::CoordGenTemplateSelection::ThreeD { .. } => CoordGenTemplateSelectionKind::ThreeD,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn id(&self) -> Option<usize> {
        match self.0 {
            ck::CoordGenTemplateSelection::Auto => None,
            ck::CoordGenTemplateSelection::TwoD { id }
            | ck::CoordGenTemplateSelection::ThreeD { id } => Some(id),
        }
    }
}
#[cfg(feature = "cap-depict")]
#[wasm_bindgen]
impl Molecule {
    #[wasm_bindgen(js_name=coordgenTemplate)]
    pub fn coordgen_template(
        &self,
        selection: Option<CoordGenTemplateSelectionInput>,
    ) -> Result<CoordGenTemplate, JsValue> {
        let native_mol = self.native()?;

        use crate::fields::Field;
        let selection = selection
            .map(<ck::CoordGenTemplateSelection as Field>::input)
            .transpose()?
            .unwrap_or_default();
        native_mol
            .coordgen_template(selection)
            .map(CoordGenTemplate)
            .map_err(crate::depict_errors::Coordinate2DError::from_rust)
    }
}

#[cfg(feature = "cap-depict")]
#[wasm_bindgen]
impl CoordGenTemplate {
    #[wasm_bindgen(js_name=fromQueryGraph)]
    pub fn from_query_graph(
        query: &crate::query_values::QueryGraph,
        selection: Option<CoordGenTemplateSelectionInput>,
    ) -> Result<Self, JsValue> {
        use crate::fields::Field;
        let selection = selection
            .map(<ck::CoordGenTemplateSelection as Field>::input)
            .transpose()?
            .unwrap_or_default();
        ck::CoordGenTemplate::from_query_graph(&query.0, selection)
            .map(Self)
            .map_err(crate::depict_errors::Coordinate2DError::from_rust)
    }
}
