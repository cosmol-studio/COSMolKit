//! Native detector results; the binding neither sanitizes nor detects chemistry.
use crate::error_framework::error_projection;
use crate::kekulize_errors::{KekulizeError, KekulizeSource};
use crate::sanitize_values::SanitizeStage;
use crate::valence_errors::ValenceError;
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

error_projection!(ChemistryProblemError, ChemistryProblemErrorKind, ck::ChemistryProblemError, "sanitize", {
    Valence(_), Kekulize(_),
}, cause = |inner: &ck::ChemistryProblemError| Python::attach(|py| match inner {
    ck::ChemistryProblemError::Valence(value) => ValenceError::from_rust(value.clone()).cause(py),
    ck::ChemistryProblemError::Kekulize(value) => KekulizeError::from_rust(value.clone()).cause(py),
}), source = Option<KekulizeSource>, methods = {
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Structured ValenceError payload of ChemistryProblemError.Valence; None for other variants. Inspect __cause__ separately for the actual exception chain."] fn valence(&self, py: Python<'_>) -> PyResult<Option<crate::error_framework::ErrorObject<ValenceError>>> { match &self.inner {
        ck::ChemistryProblemError::Valence(value) => ValenceError::from_rust(value.clone()).value(py).extract().map(Some).map_err(Into::into), _ => Ok(None),
    } }
    #[getter]
    #[doc = r#"{"role":"error_payload"}"#]
    #[doc = "Structured KekulizeError payload of ChemistryProblemError.Kekulize; None for other variants. Inspect __cause__ separately for the actual exception chain."] fn kekulize(&self, py: Python<'_>) -> PyResult<Option<crate::error_framework::ErrorObject<KekulizeError>>> { match &self.inner {
        ck::ChemistryProblemError::Kekulize(value) => KekulizeError::from_rust(value.clone()).value(py).extract().map(Some).map_err(Into::into), _ => Ok(None),
    } }
});

crate::configuration::type_projection! {
    #[pyclass(module = "cosmolkit", frozen, from_py_object)]
    #[derive(Clone)]
    /// One sanitization-stage diagnostic with its concrete native error.
    pub struct ChemistryProblem {
        pub(crate) inner: ck::ChemistryProblem,
    }
}
#[pymethods]
impl ChemistryProblem {
    #[new]
    fn new(
        py: Python<'_>,
        operation: SanitizeStage,
        error: crate::error_framework::ErrorObject<ChemistryProblemError>,
    ) -> Self {
        Self {
            inner: ck::ChemistryProblem {
                operation: operation.into(),
                error: error.borrow(py).inner.clone(),
            },
        }
    }
    #[getter]
    /// Sanitization stage that reported this chemistry problem.
    fn operation(&self) -> SanitizeStage {
        self.inner.operation.into()
    }
    #[getter]
    /// Concrete structured error associated with this chemistry problem.
    fn error(
        &self,
        py: Python<'_>,
    ) -> PyResult<crate::error_framework::ErrorObject<ChemistryProblemError>> {
        ChemistryProblemError::from_rust(self.inner.error.clone())
            .value(py)
            .extract()
            .map_err(Into::into)
    }
}

crate::configuration::type_projection! {
    #[pyclass(module = "cosmolkit", frozen, from_py_object)]
    #[derive(Clone)]
    /// Ordered chemistry problems reported by the non-throwing native detector.
    pub struct ChemistryProblemReport {
        pub(crate) inner: ck::ChemistryProblemReport,
    }
}
#[pymethods]
impl ChemistryProblemReport {
    #[new]
    #[pyo3(signature = (problems=None))]
    fn new(problems: Option<Vec<ChemistryProblem>>) -> Self {
        Self {
            inner: match problems {
                None => ck::ChemistryProblemReport::default(),
                Some(rows) => ck::ChemistryProblemReport {
                    problems: rows.into_iter().map(|row| row.inner).collect(),
                },
            },
        }
    }
    #[getter]
    /// Independent list of chemistry problems in native detection order.
    fn problems(&self) -> Vec<ChemistryProblem> {
        self.inner
            .problems
            .iter()
            .cloned()
            .map(|inner| ChemistryProblem { inner })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sanitize_values::SanitizeParams;

    #[test]
    fn real_detector_reports_keep_native_order_stages_errors_and_call_forms() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            for text in ["CCO", "C(C)(C)(C)(C)C", "c1cccc1"] {
                let native = ck::Molecule::from_smiles_with_params(
                    text,
                    &ck::SmilesParseParams {
                        sanitize: false,
                        remove_hs: false,
                        ..Default::default()
                    },
                )
                .unwrap();
                let before = native.to_binary().unwrap();
                let molecule = Py::new(py, crate::native::Molecule {inner:Some(native)})?;
                let expected = molecule
                    .borrow(py)
                    .inner.as_ref().unwrap()
                    .detect_chemistry_problems()
                    .unwrap();
                let report = molecule
                    .bind(py)
                    .call_method0("detect_chemistry_problems")?
                    .extract::<Py<ChemistryProblemReport>>()?;
                assert_eq!(report.borrow(py).inner, expected);
                let rows = report
                    .bind(py)
                    .getattr("problems")?
                    .extract::<Vec<ChemistryProblem>>()?;
                assert_eq!(rows.len(), expected.problems.len());
                for (row, expected) in rows.iter().zip(&expected.problems) {
                    assert_eq!(row.inner, *expected);
                    let operation = row.operation();
                    assert_eq!(ck::SanitizeStage::from(operation), expected.operation);
                    let error = row.error(py)?;
                    assert_eq!(error.bind(py).str()?.to_str()?, expected.error.to_string());
                    match &expected.error {
                        ck::ChemistryProblemError::Valence(value) => {
                            assert!(
                                error
                                    .bind(py)
                                    .getattr("valence")?
                                    .is_instance(<ValenceError as crate::error_framework::ExceptionPayload>::exception_type(py).expect("error backend").as_any())?
                            );
                            assert_eq!(
                                error.bind(py).getattr("valence")?.str()?.to_str()?,
                                value.to_string()
                            );
                        }
                        ck::ChemistryProblemError::Kekulize(value) => {
                            assert!(
                                error
                                    .bind(py)
                                    .getattr("kekulize")?
                                    .is_instance(<KekulizeError as crate::error_framework::ExceptionPayload>::exception_type(py).expect("error backend").as_any())?
                            );
                            assert_eq!(
                                error.bind(py).getattr("kekulize")?.str()?.to_str()?,
                                value.to_string()
                            );
                        }
                    }
                    assert!(error.bind(py).setattr("variant", py.None()).is_err());
                }
                assert!(report.bind(py).setattr("problems", py.None()).is_err());
                for operations in [
                    ck::SanitizeOperations::NONE,
                    ck::SanitizeOperations::PROPERTIES,
                    ck::SanitizeOperations::KEKULIZE,
                ] {
                    let params = Py::new(
                        py,
                        SanitizeParams {
                            inner: crate::parameters::NativeField::Owned(ck::SanitizeParams {
                                operations,
                            }),
                        },
                    )?;
                    let expected = molecule
                        .borrow(py)
                        .inner.as_ref().unwrap()
                        .detect_chemistry_problems_with_params(&params.borrow(py).to_rust(py)?)
                        .unwrap();
                    let kwargs = pyo3::types::PyDict::new(py);
                    kwargs.set_item(
                        "operations",
                        crate::sanitize_values::SanitizeOperations { inner: operations },
                    )?;
                    for actual in [
                        molecule
                            .bind(py)
                            .call_method1("detect_chemistry_problems", (params.clone_ref(py),))?,
                        molecule.bind(py).call_method(
                            "detect_chemistry_problems",
                            (),
                            Some(&kwargs),
                        )?,
                        molecule.bind(py).call_method1(
                            "detect_chemistry_problems_with_params",
                            (params.clone_ref(py),),
                        )?,
                    ] {
                        assert_eq!(
                            actual.extract::<PyRef<'_, ChemistryProblemReport>>()?.inner,
                            expected
                        );
                    }
                    assert!(
                        molecule
                            .bind(py)
                            .call_method("detect_chemistry_problems", (params,), Some(&kwargs))
                            .is_err()
                    );
                }
                assert_eq!(molecule.borrow(py).inner.as_ref().unwrap().to_binary().unwrap(), before);
                drop(molecule);
                assert_eq!(report.borrow(py).inner, expected);
            }
            Ok(())
        })
        .unwrap();
    }
}
