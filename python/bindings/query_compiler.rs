//! Immutable native query transport and the single facade compiler.
use crate::chemical_values::{BondDirection, BondOrder};
use crate::coordgen::{CoordGenParams, Coordinate2DBackend};
use crate::coordinates::{Conformer2D, Conformer3D};
use crate::notation_params::SmartsParseParams;
use crate::optional_configuration::Coordinate2DParams;
use crate::parameters::{ContainerInput, EnumField};
use crate::search_callbacks::QueryAtom;
use crate::string_errors::QueryCompileError;
use ck::QueryGraphDepiction;
use cosmolkit as ck;
use pyo3::prelude::*;
use std::sync::Arc;

crate::configuration::type_projection! {
    value(eq)
    /// Readonly query bond. Its stored order and drawing direction do not replace its query predicate.
    pub struct QueryBond { pub(crate) inner: ck::QueryBond }
}
#[pymethods]
impl QueryBond {
    /// Bond ID in its query graph.
    #[getter]
    fn id(&self) -> usize {
        self.inner.id().index()
    }
    /// Atom ID at the beginning of the drawing direction.
    #[getter]
    fn begin(&self) -> usize {
        self.inner.begin().index()
    }
    /// Atom ID at the end of the drawing direction.
    #[getter]
    fn end(&self) -> usize {
        self.inner.end().index()
    }
    /// Stored bond order, independent of its matching predicate.
    #[getter]
    fn order(&self) -> BondOrder {
        self.inner.order().into()
    }
    /// Drawing direction relative to begin and end.
    #[getter]
    fn direction(&self) -> BondDirection {
        self.inner.direction().into()
    }
}

#[derive(Clone)]
enum QueryOwner {
    Graph(Arc<ck::QueryGraph>),
    Compiled(Arc<ck::CompiledQuery>),
    McsPrimary(Arc<ck::McsResult>),
    McsDegenerate(Arc<ck::McsResult>, ck::PropertyText),
    ReactionTemplate(crate::reaction::ReactionOwner, ck::ReactionRole, usize),
    RemovedTemplate(Arc<ck::ReactionTemplateRemoval>, usize),
    WriterRecursive(crate::retained_error::RetainedError<ck::SmartsWriteError>),
    SdfRecord(Arc<ck::SdfRecord>),
}

#[pyclass(module = "cosmolkit", frozen, from_py_object)]
#[derive(Clone)]
/// Parsed chemical query graph used for substructure matching; distinct from a concrete molecular graph.
pub struct QueryGraph {
    owner: QueryOwner,
}

impl QueryGraph {
    fn layout_query(
        &self,
        py: Python<'_>,
        params: Option<&ck::Coordinate2DParams>,
    ) -> PyResult<Self> {
        let default = ck::Coordinate2DParams::default();
        let params = params.unwrap_or(&default);
        let query = self.inner();
        py.detach(|| query.with_2d_coordinates(params))
            .map(Self::from_rust)
            .map_err(crate::coordinate_2d_errors::Coordinate2DError::from_rust)
    }
    pub(crate) fn from_rust(inner: ck::QueryGraph) -> Self {
        Self {
            owner: QueryOwner::Graph(Arc::new(inner)),
        }
    }
    pub(crate) fn from_sdf_record(owner: Arc<ck::SdfRecord>) -> Self {
        Self {
            owner: QueryOwner::SdfRecord(owner),
        }
    }
    pub(crate) fn inner(&self) -> &ck::QueryGraph {
        match &self.owner {
            QueryOwner::Graph(owner) => owner,
            QueryOwner::Compiled(owner) => owner.query(),
            QueryOwner::McsPrimary(owner) => owner.query.as_ref().expect("native MCS query view"),
            QueryOwner::McsDegenerate(owner, key) => &owner.degenerate[key],
            QueryOwner::ReactionTemplate(owner, role, index) => match role {
                ck::ReactionRole::Reactant => &owner.inner().reactant_templates()[*index],
                ck::ReactionRole::Product => &owner.inner().product_templates()[*index],
                ck::ReactionRole::Agent => &owner.inner().agent_templates()[*index],
            },
            QueryOwner::RemovedTemplate(owner, index) => &owner.removed_templates()[*index],
            QueryOwner::SdfRecord(owner) => owner.query_graph().expect("native SDF query view"),
            QueryOwner::WriterRecursive(owner) => {
                let ck::SmartsWriteError::UnsupportedAtomQuery {
                    predicate: ck::AtomQueryPredicate::RecursiveSmarts(query),
                } = owner.as_ref()
                else {
                    unreachable!("native recursive writer payload")
                };
                query.query_graph().expect("native recursive graph view")
            }
        }
    }
    pub(crate) fn from_mcs_query(owner: Arc<ck::McsResult>) -> Option<Self> {
        owner.query.as_ref()?;
        Some(Self {
            owner: QueryOwner::McsPrimary(owner),
        })
    }
    pub(crate) fn from_mcs_degenerate(owner: Arc<ck::McsResult>, key: ck::PropertyText) -> Self {
        Self {
            owner: QueryOwner::McsDegenerate(owner, key),
        }
    }
    pub(crate) fn from_reaction_template(
        owner: crate::reaction::ReactionOwner,
        role: ck::ReactionRole,
        index: usize,
    ) -> Self {
        Self {
            owner: QueryOwner::ReactionTemplate(owner, role, index),
        }
    }
    pub(crate) fn from_removed_template(
        owner: Arc<ck::ReactionTemplateRemoval>,
        index: usize,
    ) -> Self {
        Self {
            owner: QueryOwner::RemovedTemplate(owner, index),
        }
    }
    pub(crate) fn from_writer_recursive(
        owner: crate::retained_error::RetainedError<ck::SmartsWriteError>,
    ) -> Self {
        Self {
            owner: QueryOwner::WriterRecursive(owner),
        }
    }
}

#[pymethods]
impl QueryGraph {
    /// Format a query atom's full predicate using the native SMARTS writer.
    #[pyo3(signature=(id, params=None))]
    fn atom_to_smarts(
        &self,
        py: Python<'_>,
        id: usize,
        params: Option<&crate::params::SmartsWriteParams>,
    ) -> PyResult<String> {
        let defaults = ck::SmartsWriteParams::default();
        let params = params.map(|p| p.to_rust(py)).transpose()?;
        self.inner()
            .atom_to_smarts(ck::AtomId::new(id), params.as_ref().unwrap_or(&defaults))
            .map_err(crate::smarts_writer::SmartsWriteError::from_rust)
            .and_then(crate::smarts_writer::text)
    }
    /// Format a query bond's full predicate using the native SMARTS writer.
    fn bond_to_smarts(&self, id: usize) -> PyResult<String> {
        self.inner()
            .bond_to_smarts(ck::BondId::new(id))
            .map_err(crate::smarts_writer::SmartsWriteError::from_rust)
            .and_then(crate::smarts_writer::text)
    }
    /// Readonly query atom values in source atom order.
    #[getter]
    fn atoms(&self) -> Vec<QueryAtom> {
        self.inner()
            .atoms()
            .iter()
            .cloned()
            .map(|inner| QueryAtom { inner })
            .collect()
    }
    /// Readonly query bond values in source bond order.
    #[getter]
    fn bonds(&self) -> Vec<QueryBond> {
        self.inner()
            .bonds()
            .iter()
            .cloned()
            .map(|inner| QueryBond { inner })
            .collect()
    }
    /// Query atom for the given ID, or None if absent.
    fn atom(&self, id: usize) -> Option<QueryAtom> {
        self.inner()
            .atom(ck::AtomId::new(id))
            .cloned()
            .map(|inner| QueryAtom { inner })
    }
    /// Query bond for the given ID, or None if absent.
    fn bond(&self, id: usize) -> Option<QueryBond> {
        self.inner()
            .bond(ck::BondId::new(id))
            .cloned()
            .map(|inner| QueryBond { inner })
    }
    /// Stored 2D layouts, without generating coordinates.
    #[getter]
    fn conformers_2d(&self) -> Vec<Conformer2D> {
        self.inner()
            .conformers_2d()
            .iter()
            .cloned()
            .map(|inner| Conformer2D { inner })
            .collect()
    }
    /// Stored 3D conformers, preserved independently of layouts.
    #[getter]
    fn conformers_3d(&self) -> Vec<Conformer3D> {
        self.inner()
            .conformers_3d()
            .iter()
            .cloned()
            .map(|inner| Conformer3D { inner })
            .collect()
    }
    /// Existing 2D conformer by ID, or None; an ID is not a list position.
    fn conformer_2d(&self, id: usize) -> Option<Conformer2D> {
        self.inner()
            .conformer_2d(id)
            .cloned()
            .map(|inner| Conformer2D { inner })
    }
    /// Return a new query with wedges from an existing 2D layout. Omit the ID only for a unique layout.
    #[pyo3(signature=(*, conformer_id=None))]
    fn with_wedged_bonds(&self, py: Python<'_>, conformer_id: Option<usize>) -> PyResult<Self> {
        py.detach(|| self.inner().with_wedged_bonds(conformer_id))
            .map(Self::from_rust)
            .map_err(crate::smarts_writer_support_errors::WedgeError::from_rust)
    }
    #[pyo3(signature=(params=crate::arguments::Argument::Missing, *, backend=crate::arguments::Argument::Missing,coordgen=crate::arguments::Argument::Missing,coordinate_map=crate::arguments::Argument::Missing,canonical_orientation=crate::arguments::Argument::Missing,clear_existing_2d=crate::arguments::Argument::Missing,flips_per_sample=crate::arguments::Argument::Missing,samples=crate::arguments::Argument::Missing,sample_seed=crate::arguments::Argument::Missing,permute_degree_four=crate::arguments::Argument::Missing,force_rdkit=crate::arguments::Argument::Missing,use_ring_templates=crate::arguments::Argument::Missing,use_path_angle_expansion=crate::arguments::Argument::Missing))]
    /// Generate a 2D depiction layout in a new query. Supply Coordinate2DParams or keyword layout options, not both; the source is unchanged.
    fn with_2d_coordinates(
        &self,
        py: Python<'_>,
        params: crate::arguments::Argument<Option<PyRef<'_, Coordinate2DParams>>>,
        backend: crate::arguments::Argument<Option<ContainerInput<EnumField<Coordinate2DBackend>>>>,
        coordgen: crate::arguments::Argument<Option<PyRef<'_, CoordGenParams>>>,
        coordinate_map: crate::arguments::Argument<
            Option<crate::parameters::ContainerInput<<std::collections::BTreeMap<ck::AtomId, [f64; 2]> as crate::configuration::FieldProjection>::Adapter>>,
        >,
        canonical_orientation: crate::arguments::Argument<Option<bool>>,
        clear_existing_2d: crate::arguments::Argument<Option<bool>>,
        flips_per_sample: crate::arguments::Argument<Option<u32>>,
        samples: crate::arguments::Argument<Option<u32>>,
        sample_seed: crate::arguments::Argument<Option<i32>>,
        permute_degree_four: crate::arguments::Argument<Option<bool>>,
        force_rdkit: crate::arguments::Argument<Option<bool>>,
        use_ring_templates: crate::arguments::Argument<Option<bool>>,
        use_path_angle_expansion: crate::arguments::Argument<Option<bool>>,
    ) -> PyResult<Self> {
        let keyword_form = backend.is_supplied()
            || coordgen.is_supplied()
            || coordinate_map.is_supplied()
            || canonical_orientation.is_supplied()
            || clear_existing_2d.is_supplied()
            || flips_per_sample.is_supplied()
            || samples.is_supplied()
            || sample_seed.is_supplied()
            || permute_degree_four.is_supplied()
            || force_rdkit.is_supplied()
            || use_ring_templates.is_supplied()
            || use_path_angle_expansion.is_supplied();
        crate::arguments::configuration_arguments!(params; backend, coordgen, coordinate_map, canonical_orientation, clear_existing_2d, flips_per_sample, samples, sample_seed, permute_degree_four, force_rdkit, use_ring_templates, use_path_angle_expansion);
        let params = params.as_deref();
        if keyword_form {
            self._with_2d_coordinates_keywords(
                py,
                backend,
                coordgen.as_deref(),
                coordinate_map,
                canonical_orientation,
                clear_existing_2d,
                flips_per_sample,
                samples,
                sample_seed,
                permute_degree_four,
                force_rdkit,
                use_ring_templates,
                use_path_angle_expansion,
            )
        } else {
            self._with_2d_coordinates_params(py, params)
        }
    }
    #[doc = r#"{"role":"overload","target":"QueryGraph.with_2d_coordinates"}"#]
    #[pyo3(signature=(params=None))]
    fn _with_2d_coordinates_params(
        &self,
        py: Python<'_>,
        params: Option<&Coordinate2DParams>,
    ) -> PyResult<Self> {
        let params = params.map(|value| value.to_rust(py)).transpose()?;
        self.layout_query(py, params.as_ref())
    }
    #[doc = r#"{"role":"overload","target":"QueryGraph.with_2d_coordinates"}"#]
    #[pyo3(signature=(*, backend=None,coordgen=None,coordinate_map=None,canonical_orientation=None,clear_existing_2d=None,flips_per_sample=None,samples=None,sample_seed=None,permute_degree_four=None,force_rdkit=None,use_ring_templates=None,use_path_angle_expansion=None))]
    fn _with_2d_coordinates_keywords(
        &self,
        py: Python<'_>,
        backend: Option<ContainerInput<EnumField<Coordinate2DBackend>>>,
        coordgen: Option<&CoordGenParams>,
        coordinate_map: Option<crate::parameters::ContainerInput<<std::collections::BTreeMap<ck::AtomId, [f64; 2]> as crate::configuration::FieldProjection>::Adapter>>,
        canonical_orientation: Option<bool>,
        clear_existing_2d: Option<bool>,
        flips_per_sample: Option<u32>,
        samples: Option<u32>,
        sample_seed: Option<i32>,
        permute_degree_four: Option<bool>,
        force_rdkit: Option<bool>,
        use_ring_templates: Option<bool>,
        use_path_angle_expansion: Option<bool>,
    ) -> PyResult<Self> {
        let params = super::coordinate_calls::layout(
            backend.map(|backend| backend.0),
            coordgen.map(|p| p.to_rust(py)).transpose()?,
            coordinate_map,
            canonical_orientation,
            clear_existing_2d,
            flips_per_sample,
            samples,
            sample_seed,
            permute_degree_four,
            force_rdkit,
            use_ring_templates,
            use_path_angle_expansion,
        );
        self.layout_query(py, Some(&params))
    }
    fn __repr__(&self) -> String {
        format!(
            "QueryGraph(num_atoms={}, num_bonds={})",
            self.inner().num_atoms(),
            self.inner().num_bonds()
        )
    }
    #[staticmethod]
    #[pyo3(signature = (text, params=crate::arguments::Argument::Missing, *, allow_cxsmiles=crate::arguments::Argument::Missing, strict_cxsmiles=crate::arguments::Argument::Missing, parse_name=crate::arguments::Argument::Missing, merge_hs=crate::arguments::Argument::Missing, skip_cleanup=crate::arguments::Argument::Missing, debug_parse=crate::arguments::Argument::Missing, replacements=crate::arguments::Argument::Missing))]
    /// Parse SMARTS into a query graph; accept a parameter object or keyword options, not both.
    fn from_smarts(
        text: &str,
        params: crate::arguments::Argument<Option<PyRef<'_, SmartsParseParams>>>,
        allow_cxsmiles: crate::arguments::Argument<Option<bool>>,
        strict_cxsmiles: crate::arguments::Argument<Option<bool>>,
        parse_name: crate::arguments::Argument<Option<bool>>,
        merge_hs: crate::arguments::Argument<Option<bool>>,
        skip_cleanup: crate::arguments::Argument<Option<bool>>,
        debug_parse: crate::arguments::Argument<Option<bool>>,
        replacements: crate::arguments::Argument<
            Option<std::collections::BTreeMap<String, String>>,
        >,
    ) -> PyResult<Self> {
        let keyword_form = allow_cxsmiles.is_supplied()
            || strict_cxsmiles.is_supplied()
            || parse_name.is_supplied()
            || merge_hs.is_supplied()
            || skip_cleanup.is_supplied()
            || debug_parse.is_supplied()
            || replacements.is_supplied();
        crate::arguments::configuration_arguments!(params; allow_cxsmiles, strict_cxsmiles, parse_name, merge_hs, skip_cleanup, debug_parse, replacements);
        let params = params.as_deref();
        if keyword_form {
            Self::_from_smarts_keywords(
                text,
                allow_cxsmiles,
                strict_cxsmiles,
                parse_name,
                merge_hs,
                skip_cleanup,
                debug_parse,
                replacements,
            )
        } else {
            Self::_from_smarts_params(text, params)
        }
    }
    #[staticmethod]
    #[doc = r#"{"role":"overload","target":"QueryGraph.from_smarts"}"#]
    #[pyo3(signature = (text, params=None))]
    fn _from_smarts_params(text: &str, params: Option<&SmartsParseParams>) -> PyResult<Self> {
        crate::smarts_factory::_parse_smarts_params(text, params)
    }
    #[staticmethod]
    #[doc = r#"{"role":"overload","target":"QueryGraph.from_smarts"}"#]
    #[pyo3(signature = (text, *, allow_cxsmiles=None, strict_cxsmiles=None, parse_name=None, merge_hs=None, skip_cleanup=None, debug_parse=None, replacements=None))]
    fn _from_smarts_keywords(
        text: &str,
        allow_cxsmiles: Option<bool>,
        strict_cxsmiles: Option<bool>,
        parse_name: Option<bool>,
        merge_hs: Option<bool>,
        skip_cleanup: Option<bool>,
        debug_parse: Option<bool>,
        replacements: Option<std::collections::BTreeMap<String, String>>,
    ) -> PyResult<Self> {
        crate::smarts_factory::_parse_smarts_keywords(
            text,
            allow_cxsmiles,
            strict_cxsmiles,
            parse_name,
            merge_hs,
            skip_cleanup,
            debug_parse,
            replacements,
        )
    }
    #[staticmethod]
    /// Parse SMARTS into a query graph using the supplied parsing parameters.
    fn from_smarts_with_params(text: &str, params: &SmartsParseParams) -> PyResult<Self> {
        Self::_from_smarts_params(text, Some(params))
    }
    #[getter]
    /// Number of query atoms.
    fn num_atoms(&self) -> usize {
        self.inner().num_atoms()
    }
    #[getter]
    /// Query name retained from the input, or None if absent.
    fn name(&self, py: Python<'_>) -> PyResult<Option<String>> {
        self.inner()
            .name()
            .map_err(crate::property_values::PropertyValueError::from_rust)?
            .map(|text| crate::property_values::decode_source_text(py, text))
            .transpose()
    }
    #[getter]
    /// Number of query bonds.
    fn num_bonds(&self) -> usize {
        self.inner().num_bonds()
    }
}

#[pyclass(module = "cosmolkit", frozen)]
/// Compiled native substructure query with its graph and planned atom order.
pub struct CompiledQuery {
    inner: Arc<ck::CompiledQuery>,
}

impl CompiledQuery {
    pub(crate) fn inner(&self) -> &ck::CompiledQuery {
        &self.inner
    }
}

#[pymethods]
impl CompiledQuery {
    fn __repr__(&self) -> String {
        format!(
            "CompiledQuery(num_atoms={}, num_bonds={})",
            self.inner.num_atoms(),
            self.inner.num_bonds()
        )
    }
    #[getter]
    /// Number of query atoms.
    fn num_atoms(&self) -> usize {
        self.inner.num_atoms()
    }
    #[getter]
    /// Number of query bonds.
    fn num_bonds(&self) -> usize {
        self.inner.num_bonds()
    }
    #[getter]
    /// Query atom visitation order selected by the native query compiler.
    fn atom_order(&self) -> Vec<usize> {
        ck::AtomId::as_indices(self.inner.atom_order()).to_vec()
    }
    #[getter]
    /// Query graph retained by the compiled matcher.
    fn query(&self) -> QueryGraph {
        QueryGraph {
            owner: QueryOwner::Compiled(Arc::clone(&self.inner)),
        }
    }
}

#[pyfunction]
/// Compile a QueryGraph into a reusable native query; invalid query state produces a structured error.
pub fn compile_query(query: &QueryGraph) -> PyResult<CompiledQuery> {
    ck::compile_query(query.inner())
        .map(|inner| CompiledQuery {
            inner: Arc::new(inner),
        })
        .map_err(QueryCompileError::from_rust)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn actual_compiler_preserves_native_graph_order_and_owned_view() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let graph = ck::parse_smarts("C(=O)O").unwrap();
            let expected = ck::compile_query(&graph).unwrap();
            let query = QueryGraph::from_rust(graph);
            let compiled = compile_query(&query)?;
            assert_eq!(compiled.num_atoms(), expected.num_atoms());
            assert_eq!(compiled.num_bonds(), expected.num_bonds());
            assert_eq!(
                compiled.atom_order(),
                ck::AtomId::as_indices(expected.atom_order())
            );
            let view = compiled.query();
            let QueryOwner::Compiled(owner) = &view.owner else {
                panic!("expected native owner view")
            };
            assert!(Arc::ptr_eq(owner, &compiled.inner));
            assert!(std::ptr::eq(view.inner(), compiled.inner.query()));
            drop(query);
            drop(compiled);
            let view = Py::new(py, view)?;
            assert_eq!(
                view.bind(py).getattr("num_atoms")?.extract::<usize>()?,
                expected.num_atoms()
            );
            assert_eq!(
                view.bind(py).getattr("num_bonds")?.extract::<usize>()?,
                expected.num_bonds()
            );
            let module = PyModule::new(py, "compiler_probe")?;
            module.add_function(wrap_pyfunction!(compile_query, &module)?)?;
            let compiled = module.getattr("compile_query")?.call1((view,))?;
            assert_eq!(
                compiled.getattr("atom_order")?.extract::<Vec<usize>>()?,
                ck::AtomId::as_indices(expected.atom_order())
            );
            Ok(())
        })
        .unwrap();
    }
}
