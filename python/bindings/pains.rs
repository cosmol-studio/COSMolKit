//! PAINS language projection; catalog and matching behavior remain in Rust.
use crate::arguments::{Argument, configuration_arguments};
use crate::chemical_values::enum_value;
use crate::error_framework::{Source, error_projection};
use crate::native::Molecule;
use cosmolkit as ck;
use pyo3::prelude::*;
use std::error::Error;

// Native field associations are declared by the same shared enum/value adapters.
enum_value!(PainsFamily, { A, B, C });
ck::project_configuration!(ck::PainsParams);

crate::configuration::type_projection! {
    value(eq)
    /// One matching PAINS rule and its first merged-query-to-target atom mapping.
    pub struct PainsMatch { pub(crate) inner: ck::PainsMatch }
}

#[pymethods]
impl PainsMatch {
    /// Catalog family containing this rule.
    #[getter]
    fn family(&self) -> PainsFamily {
        self.inner.family().into()
    }
    /// Exact upstream PAINS rule description.
    #[getter]
    fn name(&self) -> &'static str {
        self.inner.name()
    }
    /// Target atom indices in merged query atom order.
    #[getter]
    fn atom_mapping(&self) -> Vec<usize> {
        ck::AtomId::as_indices(self.inner.atom_mapping()).to_vec()
    }
}

error_projection!(PainsError, PainsErrorKind, ck::PainsError, "search", {
    Parse { family, name, source },
    Compile { family, name, source },
    Match { family, name, source },
}, cause = |inner: &ck::PainsError| Some(match inner {
    ck::PainsError::Parse { source, .. } => crate::smarts_errors::SmartsParseError::from_rust(source.clone()),
    ck::PainsError::Compile { source, .. } => crate::string_errors::QueryCompileError::from_rust(source.clone()),
    ck::PainsError::Match { source, .. } => crate::match_errors::SubstructMatchError::from_rust(source.clone()),
}), source = Option<Source<crate::error_framework::ErrorObject<crate::smarts_errors::SmartsParseError>, Source<crate::error_framework::ErrorObject<crate::string_errors::QueryCompileError>, crate::error_framework::ErrorObject<crate::match_errors::SubstructMatchError>>>>, methods = {
    /// Catalog family containing the failed rule.
    #[getter]
    fn family(&self) -> PainsFamily {
        match &self.inner {
            ck::PainsError::Parse { family, .. } | ck::PainsError::Compile { family, .. } | ck::PainsError::Match { family, .. } => (*family).into(),
        }
    }
    /// Exact upstream description of the failed rule.
    #[getter]
    fn name(&self) -> &'static str {
        match &self.inner {
            ck::PainsError::Parse { name, .. } | ck::PainsError::Compile { name, .. } | ck::PainsError::Match { name, .. } => name,
        }
    }
});

type FamiliesInput = crate::parameters::FieldInput<
    <Vec<ck::PainsFamily> as crate::configuration::FieldProjection>::Adapter,
>;

#[pymethods]
impl Molecule {
    /// Whether any selected PAINS rule matches. Supply PainsParams or families, not both.
    #[pyo3(signature = (params=Argument::Missing, *, families=Argument::Missing))]
    fn has_pains(
        &self,
        py: Python<'_>,
        params: Argument<Option<PyRef<'_, PainsParams>>>,
        families: Argument<FamiliesInput>,
    ) -> PyResult<bool> {
        let keywords = families.is_supplied();
        configuration_arguments!(params; families);
        if keywords {
            self._has_pains_keywords(py, families)
        } else {
            self._has_pains_params(py, params.as_deref())
        }
    }

    #[doc = r#"{"role":"overload","target":"Molecule.has_pains"}"#]
    #[pyo3(signature = (params=None))]
    fn _has_pains_params(&self, py: Python<'_>, params: Option<&PainsParams>) -> PyResult<bool> {
        let native_mol = self.native()?;

        let params = params
            .map(|p| p.to_rust(py))
            .transpose()?
            .unwrap_or_default();
        py.detach(|| native_mol.has_pains_with_params(&params))
            .map(|value| value)
            .map_err(PainsError::from_rust)
    }

    #[doc = r#"{"role":"overload","target":"Molecule.has_pains"}"#]
    #[pyo3(signature = (*, families))]
    fn _has_pains_keywords(&self, py: Python<'_>, families: FamiliesInput) -> PyResult<bool> {
        let native_mol = self.native()?;

        let params = ck::PainsParams {
            families: families.or_default(|| ck::PainsParams::default().families),
        };
        py.detach(|| native_mol.has_pains_with_params(&params))
            .map(|value| value)
            .map_err(PainsError::from_rust)
    }

    /// First matching PAINS rule in selected catalog and entry order. Supply PainsParams or families, not both.
    #[pyo3(signature = (params=Argument::Missing, *, families=Argument::Missing))]
    fn first_pains_match(
        &self,
        py: Python<'_>,
        params: Argument<Option<PyRef<'_, PainsParams>>>,
        families: Argument<FamiliesInput>,
    ) -> PyResult<Option<PainsMatch>> {
        let keywords = families.is_supplied();
        configuration_arguments!(params; families);
        if keywords {
            self._first_pains_match_keywords(py, families)
        } else {
            self._first_pains_match_params(py, params.as_deref())
        }
    }

    #[doc = r#"{"role":"overload","target":"Molecule.first_pains_match"}"#]
    #[pyo3(signature = (params=None))]
    fn _first_pains_match_params(
        &self,
        py: Python<'_>,
        params: Option<&PainsParams>,
    ) -> PyResult<Option<PainsMatch>> {
        let native_mol = self.native()?;

        let params = params
            .map(|p| p.to_rust(py))
            .transpose()?
            .unwrap_or_default();
        py.detach(|| native_mol.first_pains_match_with_params(&params))
            .map(|value| value.map(|inner| PainsMatch { inner }))
            .map_err(PainsError::from_rust)
    }

    #[doc = r#"{"role":"overload","target":"Molecule.first_pains_match"}"#]
    #[pyo3(signature = (*, families))]
    fn _first_pains_match_keywords(
        &self,
        py: Python<'_>,
        families: FamiliesInput,
    ) -> PyResult<Option<PainsMatch>> {
        let native_mol = self.native()?;

        let params = ck::PainsParams {
            families: families.or_default(|| ck::PainsParams::default().families),
        };
        py.detach(|| native_mol.first_pains_match_with_params(&params))
            .map(|value| value.map(|inner| PainsMatch { inner }))
            .map_err(PainsError::from_rust)
    }

    /// All matching PAINS rules, once per selected catalog occurrence. Supply PainsParams or families, not both.
    #[pyo3(signature = (params=Argument::Missing, *, families=Argument::Missing))]
    fn pains_matches(
        &self,
        py: Python<'_>,
        params: Argument<Option<PyRef<'_, PainsParams>>>,
        families: Argument<FamiliesInput>,
    ) -> PyResult<Vec<PainsMatch>> {
        let keywords = families.is_supplied();
        configuration_arguments!(params; families);
        if keywords {
            self._pains_matches_keywords(py, families)
        } else {
            self._pains_matches_params(py, params.as_deref())
        }
    }

    #[doc = r#"{"role":"overload","target":"Molecule.pains_matches"}"#]
    #[pyo3(signature = (params=None))]
    fn _pains_matches_params(
        &self,
        py: Python<'_>,
        params: Option<&PainsParams>,
    ) -> PyResult<Vec<PainsMatch>> {
        let native_mol = self.native()?;

        let params = params
            .map(|p| p.to_rust(py))
            .transpose()?
            .unwrap_or_default();
        py.detach(|| native_mol.pains_matches_with_params(&params))
            .map(|value| {
                value
                    .into_iter()
                    .map(|inner| PainsMatch { inner })
                    .collect()
            })
            .map_err(PainsError::from_rust)
    }

    #[doc = r#"{"role":"overload","target":"Molecule.pains_matches"}"#]
    #[pyo3(signature = (*, families))]
    fn _pains_matches_keywords(
        &self,
        py: Python<'_>,
        families: FamiliesInput,
    ) -> PyResult<Vec<PainsMatch>> {
        let native_mol = self.native()?;

        let params = ck::PainsParams {
            families: families.or_default(|| ck::PainsParams::default().families),
        };
        py.detach(|| native_mol.pains_matches_with_params(&params))
            .map(|value| {
                value
                    .into_iter()
                    .map(|inner| PainsMatch { inner })
                    .collect()
            })
            .map_err(PainsError::from_rust)
    }
}
