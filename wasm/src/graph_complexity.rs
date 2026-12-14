use crate::fields::Field;
use crate::storage::ReadonlyValue;
use crate::{
    Molecule,
    errors::{child, enum_error},
    input,
};
use cosmolkit as ck;
use tsify::Ts;
use wasm_bindgen::{JsCast, prelude::*};

crate::enums::enum_value!(BertzMethod, "BertzMethod" {
    RdkitCompatible = "rdkit_compatible", NormalizeSignedZero = "normalize_signed_zero"
});

#[derive(serde::Deserialize, tsify::Tsify)]
#[serde(transparent)]
pub struct GraphDistanceRows(#[tsify(type = "ReadonlyArray<ReadonlyArray<number>>")] Vec<Vec<f64>>);

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(typescript_type = "MatrixError")]
    #[derive(Clone)]
    pub type GraphComplexitySource;
}

fn graph_complexity_source(
    owner: &ReadonlyValue<ck::GraphComplexityError>,
) -> Option<GraphComplexitySource> {
    match owner.as_ref() {
        ck::GraphComplexityError::Matrix(_) => Some(child!(
            owner,
            ck::GraphComplexityError::Matrix,
            crate::matrix_errors::MatrixError
        )),
        _ => None,
    }
}

enum_error!(GraphComplexityError, GraphComplexityErrorKind, ck::GraphComplexityError, {
    InvalidDistanceMatrixShape => ck::GraphComplexityError::InvalidDistanceMatrixShape { .. },
    EmptyBalabanGraph => ck::GraphComplexityError::EmptyBalabanGraph,
    ZeroBertzConnections => ck::GraphComplexityError::ZeroBertzConnections,
    InvalidBondEndpoint => ck::GraphComplexityError::InvalidBondEndpoint { .. },
    Matrix => ck::GraphComplexityError::Matrix(_),
}, {
    #[wasm_bindgen(getter)]
    pub fn row(&self) -> Option<usize> {
        match *self.inner {
            ck::GraphComplexityError::InvalidDistanceMatrixShape { row, .. } => row,
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn actual(&self) -> Option<usize> {
        match *self.inner {
            ck::GraphComplexityError::InvalidDistanceMatrixShape { actual, .. } => Some(actual),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn expected(&self) -> Option<usize> {
        match *self.inner {
            ck::GraphComplexityError::InvalidDistanceMatrixShape { expected, .. } => Some(expected),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn bond(&self) -> Option<usize> {
        match *self.inner {
            ck::GraphComplexityError::InvalidBondEndpoint { bond, .. } => Some(bond),
            _ => None,
        }
    }
    #[wasm_bindgen(getter)]
    pub fn atom(&self) -> Option<usize> {
        match *self.inner {
            ck::GraphComplexityError::InvalidBondEndpoint { atom, .. } => Some(atom),
            _ => None,
        }
    }
    #[wasm_bindgen(getter, js_name = atomCount)]
    pub fn atom_count(&self) -> Option<usize> {
        match *self.inner {
            ck::GraphComplexityError::InvalidBondEndpoint { atom_count, .. } => Some(atom_count),
            _ => None,
        }
    }
}, source = GraphComplexitySource, cause = graph_complexity_source);

#[wasm_bindgen]
impl Molecule {
    /// Balaban's J. When force is true, compute bond-order distances and
    /// ignore the matrix. An unforced override needs one row and column per atom.
    #[wasm_bindgen(js_name = balabanJ)]
    pub fn balaban_j(
        &self,
        distance_matrix: Option<Ts<GraphDistanceRows>>,
        force: Option<Ts<input::BoolInput>>,
    ) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        let rows = distance_matrix.map(input::decode).transpose()?;
        let force = force.map(input::read::<bool>).transpose()?.unwrap_or(false);
        native_mol
            .balaban_j_with_params(rows.as_ref().map(|r| r.0.as_slice()), force)
            .map_err(GraphComplexityError::from_rust)
    }

    /// Bertz complexity. Cutoff is an unsigned 32-bit entry limit on each sorted
    /// distance row (default 100).
    /// By default ignores the matrix and computes bond-order distances.
    /// With force disabled, uses the supplied square matrix (one row per atom)
    /// or computes unweighted distances.
    /// NormalizeSignedZero (default) treats both signs of exact zero as equal.
    /// RdkitCompatible preserves the pinned RDKit C++ symmetry keys.
    #[wasm_bindgen(js_name = bertzCt)]
    pub fn bertz_ct(
        &self,
        cutoff: Option<Ts<input::U32Input>>,
        distance_matrix: Option<Ts<GraphDistanceRows>>,
        force: Option<Ts<input::BoolInput>>,
        method: Option<BertzMethodInput>,
    ) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        let cutoff = cutoff.map(input::read::<u32>).transpose()?.unwrap_or(100);
        let rows = distance_matrix.map(input::decode).transpose()?;
        let force = force.map(input::read::<bool>).transpose()?.unwrap_or(true);
        let method = method
            .map(ck::BertzMethod::input)
            .transpose()?
            .unwrap_or_default();
        native_mol
            .bertz_ct_with_params(cutoff, rows.as_ref().map(|r| r.0.as_slice()), force, method)
            .map_err(GraphComplexityError::from_rust)
    }

    /// Bertz complexity with default distances/cutoff and an explicit method.
    #[wasm_bindgen(js_name = bertzCtWithMethod)]
    pub fn bertz_ct_with_method(&self, method: BertzMethodInput) -> Result<f64, JsValue> {
        let native_mol = self.native()?;

        native_mol
            .bertz_ct_with_method(ck::BertzMethod::input(method)?)
            .map_err(GraphComplexityError::from_rust)
    }
}
