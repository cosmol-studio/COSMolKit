//! Borrowed distance matrices and numeric row overrides for graph information content.
use crate::{Molecule, errors::enum_error};
use cosmolkit as ck;
use wasm_bindgen::prelude::*;

crate::enums::enum_value!(IpcMethod, "IpcMethod" {
    RdkitCompatible = "rdkit_compatible", ExactPolynomial = "exact_polynomial"
});

#[derive(serde::Deserialize, tsify::Tsify)]
#[serde(transparent)]
struct IpcRows(Vec<Vec<f64>>);

#[wasm_bindgen]
extern "C" {
    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(typescript_type = "ReadonlyArray<ReadonlyArray<number>> | DenseMatrix")]
    pub type IpcMatrixInput;
    #[cfg(not(feature = "cap-matrices"))]
    #[wasm_bindgen(typescript_type = "ReadonlyArray<ReadonlyArray<number>>")]
    pub type IpcMatrixInput;

    #[cfg(feature = "cap-matrices")]
    #[wasm_bindgen(catch, js_namespace = Reflect, js_name = apply)]
    fn borrow_matrix(
        visit: &mut dyn FnMut(&crate::matrix_calls::DenseMatrix),
        receiver: &JsValue,
        args: &js_sys::Array,
    ) -> Result<JsValue, JsValue>;
}

impl IpcMatrixInput {
    fn with_matrix<R>(
        &self,
        apply: impl FnOnce(ck::IpcDistanceMatrix<'_>) -> Result<R, JsValue>,
    ) -> Result<R, JsValue> {
        let raw: &JsValue = self.as_ref();
        if raw.is_instance_of::<js_sys::Array>() {
            let rows = crate::input::decode(tsify::Ts::<IpcRows>::new_unchecked(raw.clone()))?.0;
            return apply(rows.as_slice().into());
        }

        #[cfg(feature = "cap-matrices")]
        {
            crate::input::with_instance(
                raw,
                "DenseMatrix",
                |visit, receiver, args| borrow_matrix(&mut |matrix| visit(matrix), receiver, args),
                |matrix| apply((&matrix.0).into()),
            )
        }
        #[cfg(not(feature = "cap-matrices"))]
        {
            Err(js_sys::TypeError::new("expected an array of numeric rows").into())
        }
    }
}

#[wasm_bindgen]
impl Molecule {
    /// Total information content using an explicit polynomial algorithm.
    /// ExactPolynomial uses exact integer coefficients and floating-point entropy.
    #[wasm_bindgen(js_name = ipcWithMethod)]
    pub fn ipc_with_method(&self, method: IpcMethodInput) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        use crate::fields::Field;
        let method = ck::IpcMethod::input(method)?;
        native_mol
            .ipc_with_method(method)
            .map_err(IpcError::from_rust)
    }

    /// Average information content using an explicit polynomial algorithm.
    /// ExactPolynomial uses exact integer coefficients and floating-point entropy.
    #[wasm_bindgen(js_name = avgIpcWithMethod)]
    pub fn avg_ipc_with_method(&self, method: IpcMethodInput) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        use crate::fields::Field;
        let method = ck::IpcMethod::input(method)?;
        native_mol
            .avg_ipc_with_method(method)
            .map_err(IpcError::from_rust)
    }

    pub fn ipc(&self, matrix: Option<IpcMatrixInput>) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        match matrix {
            Some(matrix) => self.ipc_with_distance_matrix(matrix),
            None => native_mol.ipc().map_err(IpcError::from_rust),
        }
    }

    /// Use unit entries in the lower triangle, including the diagonal, as adjacency.
    #[wasm_bindgen(js_name = ipcWithDistanceMatrix)]
    pub fn ipc_with_distance_matrix(&self, matrix: IpcMatrixInput) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        matrix.with_matrix(|m| {
            native_mol
                .ipc_with_distance_matrix(m)
                .map_err(IpcError::from_rust)
        })
    }

    #[wasm_bindgen(js_name = avgIpc)]
    pub fn avg_ipc(&self, matrix: Option<IpcMatrixInput>) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        match matrix {
            Some(matrix) => self.avg_ipc_with_distance_matrix(matrix),
            None => native_mol.avg_ipc().map_err(IpcError::from_rust),
        }
    }

    /// Average information content using the lower triangle of a square matrix.
    #[wasm_bindgen(js_name = avgIpcWithDistanceMatrix)]
    pub fn avg_ipc_with_distance_matrix(&self, matrix: IpcMatrixInput) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        matrix.with_matrix(|m| {
            native_mol
                .avg_ipc_with_distance_matrix(m)
                .map_err(IpcError::from_rust)
        })
    }
}

enum_error!(IpcError, IpcErrorKind, ck::IpcError, {
    InvalidDistanceMatrixShape => ck::IpcError::InvalidDistanceMatrixShape { .. },
    InvalidBondEndpoint => ck::IpcError::InvalidBondEndpoint { .. },
    EigenvaluesDidNotConverge => ck::IpcError::EigenvaluesDidNotConverge { .. },
    InvalidNumericalArgument => ck::IpcError::InvalidNumericalArgument { .. },
    InsufficientNumericalStorage => ck::IpcError::InsufficientNumericalStorage { .. },
    NumericalDimensionOverflow => ck::IpcError::NumericalDimensionOverflow,
    NumericalSortingStackExhausted => ck::IpcError::NumericalSortingStackExhausted,
}, {
    #[wasm_bindgen(getter)]
    pub fn row(&self) -> Option<usize> { match *self.inner {
        ck::IpcError::InvalidDistanceMatrixShape { row, .. } => row, _ => None,
    } }
    #[wasm_bindgen(getter)]
    pub fn actual(&self) -> Option<usize> { match *self.inner {
        ck::IpcError::InvalidDistanceMatrixShape { actual, .. }
        | ck::IpcError::InsufficientNumericalStorage { actual, .. } => Some(actual), _ => None,
    } }
    #[wasm_bindgen(getter)]
    pub fn expected(&self) -> Option<usize> { match *self.inner {
        ck::IpcError::InvalidDistanceMatrixShape { expected, .. } => Some(expected), _ => None,
    } }
    #[wasm_bindgen(getter)]
    pub fn bond(&self) -> Option<usize> { match *self.inner {
        ck::IpcError::InvalidBondEndpoint { bond, .. } => Some(bond), _ => None,
    } }
    #[wasm_bindgen(getter)]
    pub fn endpoint(&self) -> Option<String> { match *self.inner {
        ck::IpcError::InvalidBondEndpoint { endpoint, .. } => Some(endpoint.to_owned()), _ => None,
    } }
    #[wasm_bindgen(getter)]
    pub fn atom(&self) -> Option<usize> { match *self.inner {
        ck::IpcError::InvalidBondEndpoint { atom, .. } => Some(atom), _ => None,
    } }
    #[wasm_bindgen(getter)]
    /// Source numerical routine; absent outside a named numerical routine.
    pub fn routine(&self) -> Option<String> { match *self.inner {
        ck::IpcError::EigenvaluesDidNotConverge { routine, .. }
        | ck::IpcError::InvalidNumericalArgument { routine, .. }
        | ck::IpcError::InsufficientNumericalStorage { routine, .. } => Some(routine.to_owned()),
        _ => None,
    } }
    #[wasm_bindgen(getter)]
    /// Original positive LAPACK INFO when eigenvalues did not converge.
    pub fn info(&self) -> Option<usize> { match *self.inner {
        ck::IpcError::EigenvaluesDidNotConverge { info, .. } => Some(info), _ => None,
    } }
    #[wasm_bindgen(getter)]
    /// Rejected one-based source argument position.
    pub fn argument(&self) -> Option<u8> { match *self.inner {
        ck::IpcError::InvalidNumericalArgument { argument, .. } => Some(argument), _ => None,
    } }
    #[wasm_bindgen(getter)]
    /// Source matrix or vector whose backing storage is too short.
    pub fn matrix(&self) -> Option<String> { match *self.inner {
        ck::IpcError::InsufficientNumericalStorage { matrix, .. } => Some(matrix.to_owned()), _ => None,
    } }
    #[wasm_bindgen(getter)]
    /// Minimum required number of numerical backing elements.
    pub fn required(&self) -> Option<usize> { match *self.inner {
        ck::IpcError::InsufficientNumericalStorage { required, .. } => Some(required), _ => None,
    } }
    #[wasm_bindgen(getter, js_name = atomCount)]
    pub fn atom_count(&self) -> Option<usize> { match *self.inner {
        ck::IpcError::InvalidBondEndpoint { atom_count, .. } => Some(atom_count), _ => None,
    } }
});
