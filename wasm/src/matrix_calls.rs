//! Dense matrices retain the native row-major shape and checked lookup.
use crate::{Molecule, input, matrix_errors::MatrixError};
use cosmolkit as ck;
use tsify::{Ts, Tsify};
use wasm_bindgen::prelude::*;

#[derive(serde::Serialize, Tsify)]
#[serde(transparent)]
pub struct MatrixShape([usize; 2]);
#[cfg(feature = "cap-matrices")]
ck::__ck_configuration_DistanceMatrixParams!(
    crate::project_parameters,
    ck::DistanceMatrixParams,
    {},
    { DistanceMatrixParams }
);
#[cfg(feature = "cap-matrices")]
ck::__ck_configuration_DistanceMatrix3dParams!(
    crate::project_parameters,
    ck::DistanceMatrix3dParams,
    {},
    { DistanceMatrix3dParams }
);
#[wasm_bindgen]
pub struct DenseMatrix(pub(crate) ck::DenseMatrix);
#[wasm_bindgen]
impl DenseMatrix {
    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(getter)]
    pub fn dimension(&self) -> usize {
        self.0.dimension()
    }
    /// Matrix shape as [rows, columns].
    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(getter)]
    pub fn shape(&self) -> Result<tsify::Ts<MatrixShape>, JsValue> {
        MatrixShape(self.0.shape())
            .into_ts()
            .map_err(wasm_bindgen::JsError::from)
            .map_err(Into::into)
    }
    /// Copy one row to a Float64Array, or return undefined if out of range.
    #[cfg(feature = "cap-matrices")]
    pub fn row(&self, index: tsify::Ts<input::IndexInput>) -> Result<Option<Vec<f64>>, JsValue> {
        Ok(self.0.row(input::read(index)?).map(<[f64]>::to_vec))
    }
    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(getter)]
    pub fn values(&self) -> Vec<f64> {
        self.0.values().to_vec()
    }
    #[cfg(feature = "cap-matrices")]
    pub fn get(
        &self,
        row: tsify::Ts<input::IndexInput>,
        column: tsify::Ts<input::IndexInput>,
    ) -> Result<Option<f64>, JsValue> {
        Ok(self.0.get(input::read(row)?, input::read(column)?))
    }
}
#[wasm_bindgen]
impl Molecule {
    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(js_name=distanceMatrix)]
    pub fn distance_matrix(
        &self,
        params: Option<DistanceMatrixParamsInput>,
    ) -> Result<DenseMatrix, JsValue> {
        let native_mol = self.native()?;

        DistanceMatrixParams::with_input(params.as_ref(), |p| {
            native_mol
                .distance_matrix_with_params(p)
                .map(DenseMatrix)
                .map_err(MatrixError::from_rust)
        })
    }
    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(js_name=distanceMatrix3d)]
    pub fn distance_matrix_3d(
        &self,
        params: Option<DistanceMatrix3dParamsInput>,
    ) -> Result<DenseMatrix, JsValue> {
        let native_mol = self.native()?;

        DistanceMatrix3dParams::with_input(params.as_ref(), |p| {
            native_mol
                .distance_matrix_3d_with_params(p)
                .map(DenseMatrix)
                .map_err(MatrixError::from_rust)
        })
    }
}

#[wasm_bindgen]
impl Molecule {
    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(js_name = distanceMatrixWithParams)]
    pub fn distance_matrix_with_params(
        &self,
        params: DistanceMatrixParamsInput,
    ) -> Result<DenseMatrix, JsValue> {
        self.distance_matrix(Some(params))
    }
    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(js_name = distanceMatrix3dWithParams)]
    pub fn distance_matrix_3d_with_params(
        &self,
        params: DistanceMatrix3dParamsInput,
    ) -> Result<DenseMatrix, JsValue> {
        self.distance_matrix_3d(Some(params))
    }
}

#[wasm_bindgen]
impl Molecule {
    /// Return adjacency in atom order, optionally weighted by each bond's valence contribution to the row atom.
    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(js_name=adjacencyMatrix)]
    pub fn adjacency_matrix(
        &self,
        use_bond_order: Option<Ts<input::BoolInput>>,
    ) -> Result<DenseMatrix, JsValue> {
        let native_mol = self.native()?;

        let v = native_mol
            .adjacency_matrix(
                use_bond_order
                    .map(input::read)
                    .transpose()?
                    .unwrap_or(false),
            )
            .map_err(MatrixError::from_rust)?;
        Ok(DenseMatrix(v))
    }
}
