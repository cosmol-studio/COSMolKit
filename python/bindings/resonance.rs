//! Project the native resonance configuration and lazy supplier into Python.
use crate::arguments::{Argument, configuration_arguments};
use crate::chemical_values::enum_value;
use crate::configuration::FieldProjection;
use crate::error_framework::{ErrorObject, Source, error_projection};
use crate::indexing::{Integer, normalize};
use crate::kekulize_errors::KekulizeError;
use crate::model_edit_errors::AtomPropertyError;
use crate::native::Molecule;
use crate::operation_errors::OperationError;
use crate::parameters::ContainerInput;
use crate::sanitize_errors::SanitizeError;
use crate::valence_errors::ValenceError;
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

enum_value!(ResonanceMethod, { RdkitCompatible, RdkitLike, RmgLike });

ck::project_configuration!(ck::ResonanceParams);

type FailureCause = Source<
    ErrorObject<ValenceError>,
    Source<
        ErrorObject<KekulizeError>,
        Source<ErrorObject<SanitizeError>, ErrorObject<AtomPropertyError>>,
    >,
>;

error_projection!(ResonanceFailure, ResonanceFailureKind, ck::ResonanceFailure, "resonance", {
    InvalidOptions(_), Timeout, ResourceLimit(_), Valence(_), Kekulize(_), Sanitize(_),
    Properties(_), BondOrder(_), Range(_), Infeasible, Drift(_), Index(_), EmptyDepth,
}, cause = |e: &ck::ResonanceFailure| match e {
    ck::ResonanceFailure::Valence(v) => Some(ValenceError::from_rust(v.clone())),
    ck::ResonanceFailure::Kekulize(v) => Some(KekulizeError::from_rust(v.clone())),
    ck::ResonanceFailure::Sanitize(v) => Some(SanitizeError::from_rust(v.clone())),
    ck::ResonanceFailure::Properties(v) => Some(AtomPropertyError::from_rust(v.clone())),
    _ => None,
}, source = Option<FailureCause>, methods = {
    #[getter]
    /// Bond with an unsupported conjugated order.
    fn bond(&self) -> Option<usize> {
        match self.inner { ck::ResonanceFailure::BondOrder(b) => Some(b.index()), _ => None }
    }
    #[getter]
    /// Invalid slot requested from the search plan.
    fn index(&self) -> Option<usize> {
        match self.inner { ck::ResonanceFailure::Index(i) => Some(i), _ => None }
    }
    #[getter]
    /// Native constraint or resource involved in the failure.
    fn reason(&self) -> Option<&'static str> {
        use ck::ResonanceFailure::*;
        match self.inner { InvalidOptions(s) | ResourceLimit(s) | Range(s) | Drift(s) => Some(s), _ => None }
    }
});

error_projection!(ResonanceError, ResonanceErrorKind, ck::ResonanceError, "resonance", {
    InvalidOptions(_), Unsupported(_), Timeout, ResourceLimit(_), Index { index, len },
    Preparation(_), Materialization { index, source }, Runtime { index, source },
}, cause = |error: &ck::ResonanceError| match error {
    ck::ResonanceError::Preparation(source) | ck::ResonanceError::Unsupported(source)
    | ck::ResonanceError::Materialization { source, .. } => Some(ResonanceFailure::from_rust(source.as_ref().clone())),
    ck::ResonanceError::Runtime { source, .. } => Some(OperationError::from_rust(source.clone())),
    _ => None,
}, source = Option<Source<ErrorObject<ResonanceFailure>, ErrorObject<OperationError>>>, methods = {
    #[getter]
    /// Number of available slots for an out-of-range access.
    fn len(&self) -> Option<usize> {
        match self.inner { ck::ResonanceError::Index { len, .. } => Some(len), _ => None }
    }
    #[getter]
    /// Invalid option or exhausted resource.
    fn reason(&self) -> Option<&'static str> {
        match self.inner {
            ck::ResonanceError::InvalidOptions(s) | ck::ResonanceError::ResourceLimit(s) => Some(s),
            _ => None,
        }
    }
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
            /// Use a ResonanceMethod member (default: ResonanceMethod.RdkitCompatible).
            /// Snake-case strings remain accepted. Omit charge and octet flags for RmgLike.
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
