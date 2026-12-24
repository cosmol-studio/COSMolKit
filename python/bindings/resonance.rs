//! Project the native resonance configuration and lazy supplier into Python.
use crate::arguments::{Argument, configuration_arguments};
use crate::chemical_values::enum_value;
use crate::configuration::FieldProjection;
use crate::error_framework::{ErrorObject, error_projection};
use crate::indexing::{Integer, normalize};
use crate::native::Molecule;
use crate::operation_errors::OperationError;
use crate::parameters::ContainerInput;
use cosmolkit as ck;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::error::Error;

enum_value!(ResonanceMethod, input = ResonanceMethodInput, { RdkitCompatible, RdkitLike, RmgLike });

#[derive(FromPyObject)]
enum ResonanceMethodInput {
    Enum(ResonanceMethod),
    Name(String),
}

impl ResonanceMethodInput {
    fn into_rust(self) -> PyResult<ck::ResonanceMethod> {
        match self {
            Self::Enum(value) => Ok(value.into()),
            Self::Name(name) => name.parse().map_err(PyValueError::new_err),
        }
    }
}

ck::project_configuration!(ck::ResonanceParams);

error_projection!(ResonanceError, ResonanceErrorKind, ck::ResonanceError, "resonance", {
    InvalidOptions(_), Unsupported(_), Timeout, ResourceLimit(_), Index { index, len },
    Preparation(_), Materialization { index, source }, Runtime { index, source },
}, cause = |error: &ck::ResonanceError| match error {
    ck::ResonanceError::Runtime { source, .. } => Some(OperationError::from_rust(source.clone())),
    _ => None,
}, source = Option<ErrorObject<OperationError>>, methods = {
    #[getter]
    /// Candidate slot index associated with the native failure, if any.
    fn index(&self) -> Option<usize> { self.inner.index() }
});

#[pyclass(module = "cosmolkit")]
/// Search runs once. Each read builds a molecule from the original snapshot.
/// As in RDKit, iter(supplier) rewinds the shared cursor. Indexed reads do not.
/// A failed RDKit slot yields None. A native drawing that cannot be built
/// raises ResonanceError without invalidating later slots.
///
/// The supplier does not reassign bond stereochemistry for each drawing.
/// A double bond that becomes single can retain its original E/Z annotation.
pub struct ResonanceSupplier {
    inner: ck::ResonanceSupplier,
}

#[pymethods]
impl ResonanceSupplier {
    fn __repr__(&self) -> String {
        format!("{:?}", self.inner)
    }

    #[getter]
    /// Capped number of candidate slots, including failed slots.
    fn len(&self) -> usize {
        self.inner.len()
    }

    fn __len__(&self) -> usize {
        self.len()
    }

    #[getter]
    /// Whether the supplier contains no candidate slots.
    fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    #[getter]
    /// Whether the cap omitted drawings, or None for "rdkit_compatible",
    /// where the limit also affects the search.
    fn truncated(&self) -> Option<bool> {
        self.inner.truncated()
    }

    /// Read a candidate slot without moving the cursor. A failed RDKit slot returns None.
    /// Negative indices count from the end; indices out of range raise IndexError.
    fn get(&self, py: Python<'_>, index: Integer) -> PyResult<Option<Molecule>> {
        let index = normalize(index, self.len())?;
        project_slot(py.detach(|| self.inner.get(index)))
    }

    fn __getitem__(&self, py: Python<'_>, index: Integer) -> PyResult<Option<Molecule>> {
        self.get(py, index)
    }

    /// Rewind the iterator to its first candidate slot.
    fn reset(&mut self) {
        self.inner.reset();
    }

    fn __iter__(mut slf: PyRefMut<'_, Self>) -> PyRefMut<'_, Self> {
        slf.reset();
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<Option<Molecule>>> {
        // The outer Option signals exhaustion; a missing slot is a Python None item.
        py.detach(|| self.inner.next())
            .map(project_slot)
            .transpose()
    }
}

fn project_slot(
    slot: Result<Option<ck::Molecule>, ck::ResonanceError>,
) -> PyResult<Option<Molecule>> {
    slot.map(|value| value.map(|inner| Molecule { inner: Some(inner) }))
        .map_err(ResonanceError::from_rust)
}

fn enumerate(
    molecule: &Molecule,
    py: Python<'_>,
    params: Option<ck::ResonanceParams>,
) -> PyResult<ResonanceSupplier> {
    let molecule = molecule.native()?;
    py.detach(|| match params {
        Some(params) => molecule.enumerate_resonance_with_params(&params),
        None => molecule.enumerate_resonance(),
    })
    .map(|inner| ResonanceSupplier { inner })
    .map_err(ResonanceError::from_rust)
}

type ResonanceFieldInput<T> = ContainerInput<<T as FieldProjection>::Adapter>;

// Draw the keyword overload from the same field metadata and typed inputs as
// the constructor, retaining the difference between omitted and explicit None.
macro_rules! resonance_call {
    (@fields $(#[$doc:meta])* $native:path { $($(#[$field_doc:meta])* $field:ident: $ty:ty),+ } methods {}) => {
        #[pymethods]
        impl Molecule {
            /// Search a sanitized, non-query molecule using a parameter object or field keywords.
            /// Pass a ResonanceMethod member or "rdkit_compatible" (default), "rdkit_like",
            /// or "rmg_like" as method. Omit charge and octet flags for "rmg_like".
            /// Renumbering atoms can change which drawings fit under max_structures
            /// (default 1000). The timeout in seconds applies only to search; zero disables it.
            #[pyo3(signature = (params=Argument::Missing, *, $($field=Argument::Missing),+))]
            fn enumerate_resonance(
                &self,
                py: Python<'_>,
                params: Argument<Option<PyRef<'_, ResonanceParams>>>,
                $($field: Argument<ResonanceFieldInput<$ty>>),+
            ) -> PyResult<ResonanceSupplier> {
                let keywords = if false $(|| $field.is_supplied())+ {
                    Argument::Value(Some(($($field,)+)))
                } else {
                    Argument::Missing
                };
                configuration_arguments!(params; keywords);
                let Some(($($field,)+)) = keywords else {
                    return self._enumerate_resonance_params(py, params);
                };
                let defaults = <$native>::default();
                self._enumerate_resonance_keywords(py, $(match $field {
                    Argument::Missing => ContainerInput(defaults.$field),
                    Argument::Value(value) => value,
                }),+)
            }

            #[doc = r#"{"role":"overload","target":"Molecule.enumerate_resonance"}"#]
            #[pyo3(signature = (params=None))]
            fn _enumerate_resonance_params(
                &self, py: Python<'_>, params: Option<PyRef<'_, ResonanceParams>>,
            ) -> PyResult<ResonanceSupplier> {
                let params = params.map(|params| params.to_rust(py)).transpose()?;
                enumerate(self, py, params)
            }

            #[doc = r#"{"role":"overload","target":"Molecule.enumerate_resonance"}"#]
            #[pyo3(signature = (*, $($field=ContainerInput::<<$ty as FieldProjection>::Adapter>(<$native>::default().$field)),+))]
            fn _enumerate_resonance_keywords(
                &self, py: Python<'_>, $($field: ResonanceFieldInput<$ty>),+,
            ) -> PyResult<ResonanceSupplier> {
                use $native as Native;
                enumerate(self, py, Some(Native { $($field: $field.0),+ }))
            }
        }
    };
}
ck::__ck_configuration_ResonanceParams!(resonance_call, ck::ResonanceParams, {});
