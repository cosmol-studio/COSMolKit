//! CoordGen values and direct facade forwarding; chemistry stays in Rust.
use crate::chemical_values::{EnumValue, enum_value};
use cosmolkit as ck;
use pyo3::prelude::*;

enum_value!(Coordinate2DBackend, { Rdkit, CoordGen });
ck::project_configuration!(ck::CoordGenParams);

crate::configuration::type_projection! {
    value(eq)
    /// Immutable atom-ordered CoordGen template snapshot from a molecule.
    pub struct CoordGenTemplate { pub(crate) inner: ck::CoordGenTemplate }
}
crate::configuration::type_projection! {
    value(eq)
    /// Unique-or-explicit dimension and conformer-ID selection for templates.
    pub struct CoordGenTemplateSelection { pub(crate) inner: ck::CoordGenTemplateSelection }
}
#[pymethods]
impl CoordGenTemplateSelection {
    #[classattr]
    #[pyo3(name = "Auto")]
    fn auto() -> Self {
        Self {
            inner: ck::CoordGenTemplateSelection::Auto,
        }
    }
    /// Select the stored 2D conformer with this ID for the template snapshot.
    #[staticmethod]
    #[pyo3(name = "TwoD")]
    fn two_d(id: usize) -> Self {
        Self {
            inner: ck::CoordGenTemplateSelection::TwoD { id },
        }
    }
    /// Select the stored 3D conformer with this ID for the template snapshot.
    #[staticmethod]
    #[pyo3(name = "ThreeD")]
    fn three_d(id: usize) -> Self {
        Self {
            inner: ck::CoordGenTemplateSelection::ThreeD { id },
        }
    }
    /// Selected conformer ID, or None for automatic selection.
    #[getter]
    fn id(&self) -> Option<usize> {
        match self.inner {
            ck::CoordGenTemplateSelection::Auto => None,
            ck::CoordGenTemplateSelection::TwoD { id }
            | ck::CoordGenTemplateSelection::ThreeD { id } => Some(id),
        }
    }
}
#[pymethods]
impl crate::native::Molecule {
    /// Capture a detached template using one stored coordinate set.
    #[pyo3(signature=(selection=None))]
    fn coordgen_template(
        &self,
        py: Python<'_>,
        selection: Option<&CoordGenTemplateSelection>,
    ) -> PyResult<CoordGenTemplate> {
        let native_mol = self.native()?;

        let selection = selection.map(|s| s.inner).unwrap_or_default();
        py.detach(|| native_mol.coordgen_template(selection))
            .map(|inner| CoordGenTemplate { inner })
            .map_err(crate::coordinate_2d_errors::Coordinate2DError::from_rust)
    }
}

#[pymethods]
impl CoordGenTemplate {
    /// Capture stored query coordinates and the complete native query predicates.
    #[staticmethod]
    #[pyo3(signature=(query,selection=None))]
    fn from_query_graph(
        query: &crate::query_compiler::QueryGraph,
        selection: Option<&CoordGenTemplateSelection>,
    ) -> PyResult<Self> {
        ck::CoordGenTemplate::from_query_graph(
            query.inner(),
            selection.map(|s| s.inner).unwrap_or_default(),
        )
        .map(|inner| Self { inner })
        .map_err(crate::coordinate_2d_errors::Coordinate2DError::from_rust)
    }
}
