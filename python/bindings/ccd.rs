//! Python views of the two independent CCD projections.
use crate::arguments::{Argument, configuration_arguments};
use crate::bio_mmcif_writer::CifReadError;
use crate::ccd_errors::{CcdComponentError, CcdConversionError};
use crate::chemical_values::enum_value;
use crate::configuration::type_projection;
use crate::native::Molecule;
use crate::parameters::{ContainerInput, EnumField};
use cosmolkit as ck;
use numpy::IntoPyArray;
use pyo3::prelude::*;

ck::project_configuration!(ck::CcdComponentParams);
ck::project_configuration!(ck::CcdMoleculeParams);
enum_value!(CcdComponentBondType, {
    Single, Double, Triple, Quadruple, AromaticSingle, AromaticDouble, AromaticTriple, Aromatic
});
enum_value!(CcdStereoSource, { Coordinates, CoordinatesChecked, Declared });
enum_value!(CcdReleaseStatus, { NotSet, Del, Hold, Hpub, Obs, RefOnly, Rel });

type_projection! {
    #[pyclass(module="cosmolkit", frozen, from_py_object)]
    #[derive(Clone)]
    /// Immutable text CIF dictionary. Entries retain the source document.
    pub struct CcdDictionary { pub(crate) inner: ck::CcdDictionary }
}

#[pymethods]
impl CcdDictionary {
    /// Validate a text CIF dictionary and index its block names.
    #[staticmethod]
    fn from_cif(py: Python<'_>, text: &str) -> PyResult<Self> {
        py.detach(|| ck::CcdDictionary::from_cif(text))
            .map(|inner| Self { inner })
            .map_err(CifReadError::from_rust)
    }
    /// Number of blocks in the original document.
    #[getter]
    fn len(&self) -> usize {
        self.inner.len()
    }
    /// Count all source blocks, including those without an atom table.
    fn __len__(&self) -> usize {
        self.len()
    }
    /// Whether the dictionary contains no blocks.
    #[getter]
    fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }
    /// Exact block names in source order.
    #[getter]
    fn codes(&self) -> Vec<&str> {
        self.inner.codes()
    }
    /// Look up an exact block name, returning None on a miss.
    fn get(&self, code: &str) -> Option<CcdEntry> {
        self.inner.get(code).map(|inner| CcdEntry { inner })
    }
}

type_projection! {
    #[pyclass(module="cosmolkit", frozen, from_py_object)]
    #[derive(Clone)]
    /// One dictionary block, including the original fields of both coordinate sets.
    pub struct CcdEntry { pub(crate) inner: ck::CcdEntry }
}
#[pymethods]
impl CcdEntry {
    /// Original block name without its ``data_`` prefix.
    #[getter]
    fn name(&self) -> &str {
        self.inner.name()
    }

    /// Category prefixes in source order, including the leading underscore and final dot.
    #[getter]
    fn category_names(&self) -> Vec<String> {
        self.inner.category_names()
    }

    /// Full tags of the requested category in source order.
    fn column_names(&self, category: &str) -> PyResult<Vec<&str>> {
        self.inner
            .column_names(category)
            .map_err(CifReadError::from_rust)
    }

    /// Original tokens for a full tag, or None for an absent column.
    fn raw_column(&self, tag: &str) -> Option<Vec<&str>> {
        self.inner.raw_column(tag)
    }

    /// Decoded values, with None for unquoted nulls. An absent column returns None.
    fn column(&self, tag: &str) -> Option<Vec<Option<String>>> {
        self.inner.column(tag)
    }

    /// Read ordered atoms, one coordinate set and optional structural bonds.
    /// Supply a CcdComponentParams object or individual keyword options.
    #[pyo3(signature=(params=Argument::Missing, *, use_ideal_coord=Argument::Missing, res_name=Argument::Missing, allow_missing_coord=Argument::Missing))]
    fn component_atoms(
        &self,
        py: Python<'_>,
        params: Argument<Option<PyRef<'_, CcdComponentParams>>>,
        use_ideal_coord: Argument<Option<bool>>,
        res_name: Argument<Option<String>>,
        allow_missing_coord: Argument<Option<bool>>,
    ) -> PyResult<CcdComponent> {
        let keywords = use_ideal_coord.is_supplied()
            || res_name.is_supplied()
            || allow_missing_coord.is_supplied();
        configuration_arguments!(params; use_ideal_coord, res_name, allow_missing_coord);
        if keywords {
            self._component_atoms_keywords(py, use_ideal_coord, res_name, allow_missing_coord)
        } else {
            self._component_atoms_params(py, params.as_deref())
        }
    }

    #[doc = r#"{"role":"overload","target":"CcdEntry.component_atoms"}"#]
    #[pyo3(signature=(params=None))]
    fn _component_atoms_params(
        &self,
        py: Python<'_>,
        params: Option<&CcdComponentParams>,
    ) -> PyResult<CcdComponent> {
        let params = params
            .map(|value| value.to_rust(py))
            .transpose()?
            .unwrap_or_default();
        self.read_component(py, params)
    }

    #[doc = r#"{"role":"overload","target":"CcdEntry.component_atoms"}"#]
    #[pyo3(signature=(*,use_ideal_coord=None,res_name=None,allow_missing_coord=None))]
    fn _component_atoms_keywords(
        &self,
        py: Python<'_>,
        use_ideal_coord: Option<bool>,
        res_name: Option<String>,
        allow_missing_coord: Option<bool>,
    ) -> PyResult<CcdComponent> {
        let defaults = ck::CcdComponentParams::default();
        self.read_component(
            py,
            ck::CcdComponentParams::new(
                use_ideal_coord.unwrap_or(defaults.use_ideal_coord),
                res_name,
                allow_missing_coord.unwrap_or(defaults.allow_missing_coord),
            ),
        )
    }

    /// Convert the original block to a molecule and ordered reader diagnostics.
    /// By default, stereo comes from Ideal then Model coordinates without checking
    /// declared R/S labels. CoordinatesChecked warns on R/S conflicts without
    /// changing the molecule. CcdStereoSource.Declared builds a coordinate-free
    /// graph using atom R/S declarations. Check errors for unresolved centers.
    #[pyo3(signature=(params=Argument::Missing, *, sanitize=Argument::Missing, stereo_source=Argument::Missing))]
    fn to_molecule(
        &self,
        py: Python<'_>,
        params: Argument<Option<PyRef<'_, CcdMoleculeParams>>>,
        sanitize: Argument<Option<bool>>,
        stereo_source: Argument<Option<ContainerInput<EnumField<CcdStereoSource>>>>,
    ) -> PyResult<CcdMoleculeResult> {
        let keywords = sanitize.is_supplied() || stereo_source.is_supplied();
        configuration_arguments!(params; sanitize, stereo_source);
        if keywords {
            self._to_molecule_keywords(py, sanitize, stereo_source)
        } else {
            self._to_molecule_params(py, params.as_deref())
        }
    }

    #[doc = r#"{"role":"overload","target":"CcdEntry.to_molecule"}"#]
    #[pyo3(signature=(params=None))]
    fn _to_molecule_params(
        &self,
        py: Python<'_>,
        params: Option<&CcdMoleculeParams>,
    ) -> PyResult<CcdMoleculeResult> {
        let params = params
            .map(|value| value.to_rust(py))
            .transpose()?
            .unwrap_or_default();
        self.convert_molecule(py, params)
    }

    #[doc = r#"{"role":"overload","target":"CcdEntry.to_molecule"}"#]
    #[pyo3(signature=(*,sanitize=None,stereo_source=None))]
    fn _to_molecule_keywords(
        &self,
        py: Python<'_>,
        sanitize: Option<bool>,
        stereo_source: Option<ContainerInput<EnumField<CcdStereoSource>>>,
    ) -> PyResult<CcdMoleculeResult> {
        let defaults = ck::CcdMoleculeParams::default();
        self.convert_molecule(
            py,
            ck::CcdMoleculeParams {
                sanitize: sanitize.unwrap_or(defaults.sanitize),
                stereo_source: stereo_source.map_or(defaults.stereo_source, |source| source.0),
            },
        )
    }
}

impl CcdEntry {
    fn read_component(
        &self,
        py: Python<'_>,
        params: ck::CcdComponentParams,
    ) -> PyResult<CcdComponent> {
        py.detach(|| self.inner.component_atoms_with_params(&params))
            .map(|inner| CcdComponent { inner })
            .map_err(CcdComponentError::from_rust)
    }

    fn convert_molecule(
        &self,
        py: Python<'_>,
        params: ck::CcdMoleculeParams,
    ) -> PyResult<CcdMoleculeResult> {
        py.detach(|| self.inner.to_molecule_with_params(&params))
            .map(|inner| CcdMoleculeResult { inner })
            .map_err(CcdConversionError::from_rust)
    }
}

type_projection! {
    value(eq)
    /// Annotations of one selected structural atom, retaining source spelling.
    pub struct CcdComponentAtom { pub(crate) inner: ck::CcdComponentAtom }
}
#[pymethods]
impl CcdComponentAtom {
    /// Chain identifier in the structural projection.
    #[getter]
    fn chain_id(&self) -> &str {
        &self.inner.chain_id
    }
    /// Residue number in the structural projection.
    #[getter]
    fn res_id(&self) -> i64 {
        self.inner.res_id
    }
    /// Residue insertion code.
    #[getter]
    fn ins_code(&self) -> &str {
        &self.inner.ins_code
    }
    /// Source component identifier.
    #[getter]
    fn res_name(&self) -> &str {
        &self.inner.res_name
    }
    /// Whether this is a hetero atom.
    #[getter]
    fn hetero(&self) -> bool {
        self.inner.hetero
    }
    /// Source atom identifier.
    #[getter]
    fn atom_name(&self) -> &str {
        &self.inner.atom_name
    }
    /// Source element symbol.
    #[getter]
    fn element(&self) -> &str {
        &self.inner.element
    }
    /// Integer charge after applying column masks.
    #[getter]
    fn charge(&self) -> i64 {
        self.inner.charge
    }
}

type_projection! {
    value(eq)
    /// Bond between ordered structural atom rows.
    pub struct CcdComponentBond { pub(crate) inner: ck::CcdComponentBond }
}
#[pymethods]
impl CcdComponentBond {
    /// Lower zero-based row index in the selected atom list.
    #[getter]
    fn atom1(&self) -> u32 {
        self.inner.atom1.value()
    }
    /// Higher zero-based row index in the selected atom list.
    #[getter]
    fn atom2(&self) -> u32 {
        self.inner.atom2.value()
    }
    /// Combined structural order and aromaticity code.
    #[getter]
    fn bond_type(&self) -> CcdComponentBondType {
        self.inner.bond_type.into()
    }
}

type_projection! {
    value(eq)
    /// Structural atoms, selected coordinates, optional bonds and warnings.
    pub struct CcdComponent { pub(crate) inner: ck::CcdComponent }
}
#[pymethods]
impl CcdComponent {
    /// Selected structural rows in source order.
    #[getter]
    fn atoms(&self) -> Vec<CcdComponentAtom> {
        self.inner
            .atoms
            .iter()
            .cloned()
            .map(|inner| CcdComponentAtom { inner })
            .collect()
    }
    #[doc = r#"{"role":"return_type","imports":["numpy"],"type":"numpy.ndarray[tuple[int, int], numpy.dtype[numpy.float32]]"}"#]
    /// Independent float32 XYZ array with shape (number of selected atoms, 3), in ångströms.
    #[getter]
    fn coordinates<'py>(&self, py: Python<'py>) -> Bound<'py, numpy::PyArray2<f32>> {
        let rows = &self.inner.coordinates;
        numpy::ndarray::Array2::from_shape_fn((rows.len(), 3), |(row, col)| rows[row][col])
            .into_pyarray(py)
    }
    /// Ordered unique atom pairs, or None if the bond category was unavailable.
    #[getter]
    fn bonds(&self) -> Option<Vec<CcdComponentBond>> {
        self.inner.bonds.as_ref().map(|bonds| {
            bonds
                .iter()
                .copied()
                .map(|inner| CcdComponentBond { inner })
                .collect()
        })
    }
    /// Warnings in reader order.
    #[getter]
    fn warnings(&self) -> Vec<String> {
        self.inner.warnings.clone()
    }
}

type_projection! {
    value(eq, hash)
    /// Dictionary modification date.
    pub struct CcdDate { pub(crate) inner: ck::CcdDate }
}
#[pymethods]
impl CcdDate {
    /// Calendar year.
    #[getter]
    fn year(&self) -> u16 {
        self.inner.year
    }
    /// Month number, starting at one.
    #[getter]
    fn month(&self) -> u8 {
        self.inner.month
    }
    /// Day of the month, starting at one.
    #[getter]
    fn day(&self) -> u8 {
        self.inner.day
    }
    fn __str__(&self) -> String {
        self.inner.to_string()
    }
}

type_projection! {
    value(eq)
    /// Component metadata returned by molecular conversion.
    pub struct CcdProperties { pub(crate) inner: ck::CcdProperties }
}
#[pymethods]
impl CcdProperties {
    /// Component identifier from the entry metadata.
    #[getter]
    fn id(&self) -> &str {
        &self.inner.id
    }
    /// Deposited component name.
    #[getter]
    fn name(&self) -> &str {
        &self.inner.name
    }
    /// Deposited molecular formula.
    #[getter]
    fn formula(&self) -> &str {
        &self.inner.formula
    }
    /// Modification date returned by the reader.
    #[getter]
    fn modified_date(&self) -> CcdDate {
        CcdDate {
            inner: self.inner.modified_date,
        }
    }
    /// Release status interpreted from the entry.
    #[getter]
    fn pdbx_release_status(&self) -> CcdReleaseStatus {
        self.inner.pdbx_release_status.into()
    }
    /// Formula weight returned by the reader.
    #[getter]
    fn weight(&self) -> f64 {
        self.inner.weight
    }
}

type_projection! {
    value(eq)
    /// One source descriptor or identifier.
    pub struct CcdDescriptor { pub(crate) inner: ck::CcdDescriptor }
}
#[pymethods]
impl CcdDescriptor {
    /// Source descriptor or identifier type.
    #[getter]
    fn descriptor_type(&self) -> &str {
        &self.inner.descriptor_type
    }
    /// Program that supplied this record.
    #[getter]
    fn program(&self) -> &str {
        &self.inner.program
    }
    /// Version of the source program.
    #[getter]
    fn program_version(&self) -> &str {
        &self.inner.program_version
    }
    /// Decoded descriptor or identifier.
    #[getter]
    fn value(&self) -> &str {
        &self.inner.value
    }
}

type_projection! {
    custom_repr
    #[pyclass(module="cosmolkit", frozen, from_py_object, eq)]
    #[derive(Clone, PartialEq)]
    /// A converted molecule, its source metadata and the reader diagnostics.
    pub struct CcdMoleculeResult { pub(crate) inner: ck::CcdMoleculeResult }
}
#[pymethods]
impl CcdMoleculeResult {
    fn __repr__(&self) -> String {
        format!(
            "CcdMoleculeResult(id={}, sanitized={}, warnings={}, errors={})",
            crate::representation::preview(&self.inner.properties().id),
            self.inner.sanitized(),
            self.inner.warnings().len(),
            self.inner.errors().len()
        )
    }
    /// Independent molecule value with the stored conformers and atom properties.
    #[getter]
    fn molecule(&self) -> Molecule {
        Molecule {
            inner: Some(self.inner.molecule().clone()),
        }
    }
    /// Decoded component metadata.
    #[getter]
    fn properties(&self) -> CcdProperties {
        CcdProperties {
            inner: self.inner.properties().clone(),
        }
    }
    /// Descriptor rows followed by identifier rows, preserving duplicates.
    #[getter]
    fn descriptors(&self) -> Vec<CcdDescriptor> {
        self.inner
            .descriptors()
            .iter()
            .cloned()
            .map(|inner| CcdDescriptor { inner })
            .collect()
    }
    /// Warnings in reader order.
    #[getter]
    fn warnings(&self) -> Vec<String> {
        self.inner.warnings().to_vec()
    }
    /// Recoverable reader diagnostics, including dropped input bonds.
    #[getter]
    fn errors(&self) -> Vec<String> {
        self.inner.errors().to_vec()
    }
    /// Whether the first sanitization attempt succeeded.
    #[getter]
    fn sanitized(&self) -> bool {
        self.inner.sanitized()
    }
}
