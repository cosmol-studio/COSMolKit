use crate::chemical_values::enum_value;
use crate::{error_framework::error_projection, matrix_errors::MatrixError, native::Molecule};
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

enum_value!(BertzMethod, { RdkitCompatible, NormalizeSignedZero });

error_projection!(GraphComplexityError, GraphComplexityErrorKind, ck::GraphComplexityError, "descriptors", {
    InvalidDistanceMatrixShape { row, actual, expected: usize },
    EmptyBalabanGraph,
    ZeroBertzConnections,
    InvalidBondEndpoint { bond, atom, atom_count: usize },
    Matrix(_),
}, cause = |error: &ck::GraphComplexityError| match error {
    ck::GraphComplexityError::Matrix(source) => Some(MatrixError::from_rust(source.clone())),
    _ => None,
}, methods = {
    #[getter]
    /// The reported row index, if the number of columns was wrong.
    fn row(&self) -> Option<usize> {
        match self.inner {
            ck::GraphComplexityError::InvalidDistanceMatrixShape { row, .. } => row,
            _ => None,
        }
    }

    #[getter]
    /// The supplied row count or width, when reporting a shape error.
    fn actual(&self) -> Option<usize> {
        match self.inner {
            ck::GraphComplexityError::InvalidDistanceMatrixShape { actual, .. } => Some(actual),
            _ => None,
        }
    }
});

#[pymethods]
impl Molecule {
    /// Calculate Balaban's J graph descriptor.
    ///
    /// Parameters
    /// ----------
    /// distance_matrix : sequence of sequences of float or None, optional
    ///     Distances in atom order. If omitted, compute bond-order distances.
    /// force : bool, optional
    ///     Compute bond-order distances even when a matrix was supplied.
    ///
    /// Returns
    /// -------
    /// float
    ///     Balaban's J.
    ///
    /// Raises
    /// ------
    /// GraphComplexityError
    ///     If the graph is empty, distances cannot be computed, or an
    ///     unforced override does not have one row and column per atom.
    #[pyo3(signature = (distance_matrix=None, force=false))]
    fn balaban_j(
        &self,
        py: Python<'_>,
        distance_matrix: Option<Vec<Vec<f64>>>,
        force: bool,
    ) -> PyResult<f64> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.balaban_j_with_params(distance_matrix.as_deref(), force))
            .map_err(GraphComplexityError::from_rust)
    }

    /// Calculate Bertz graph complexity.
    ///
    /// Parameters
    /// ----------
    /// cutoff : int, optional
    ///     Unsigned 32-bit limit on entries per sorted distance row. Defaults to 100.
    /// distance_matrix : sequence of sequences of float or None, optional
    ///     Distances in atom order.
    /// force : bool, optional
    ///     When true (the default), compute bond-order distances. Otherwise
    ///     use the supplied matrix or compute unweighted distances.
    /// method : BertzMethod, optional
    ///     NormalizeSignedZero (default) ignores the sign of exact zero.
    ///     RdkitCompatible preserves the pinned RDKit C++ symmetry keys.
    ///
    /// Returns
    /// -------
    /// float
    ///     Bertz complexity; zero for graphs with fewer than two atoms.
    ///
    /// Raises
    /// ------
    /// GraphComplexityError
    ///     If the graph cannot be scored or an unforced override does not
    ///     have one row and column per atom.
    #[pyo3(signature = (cutoff=100, distance_matrix=None, force=true, *, method=BertzMethod::NormalizeSignedZero))]
    fn bertz_ct(
        &self,
        py: Python<'_>,
        cutoff: u32,
        distance_matrix: Option<Vec<Vec<f64>>>,
        force: bool,
        method: BertzMethod,
    ) -> PyResult<f64> {
        let native_mol = self.native()?;

        py.detach(|| {
            native_mol.bertz_ct_with_params(
                cutoff,
                distance_matrix.as_deref(),
                force,
                method.into(),
            )
        })
        .map_err(GraphComplexityError::from_rust)
    }

    /// Calculate Bertz complexity with default distances/cutoff and an explicit method.
    fn bertz_ct_with_method(&self, py: Python<'_>, method: BertzMethod) -> PyResult<f64> {
        let native_mol = self.native()?;

        py.detach(|| native_mol.bertz_ct_with_method(method.into()))
            .map_err(GraphComplexityError::from_rust)
    }
}
