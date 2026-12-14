//! Native SDF graph alternatives, with owned molecule values and query owners.
use crate::native::Molecule;
use crate::query_compiler::QueryGraph;
use cosmolkit as ck;
use pyo3::prelude::*;

#[pyclass(module = "cosmolkit", frozen)]
/// SDF graph holding either a concrete Molecule or a QueryGraph.
pub enum SdfGraph {
    /// Concrete molecular graph stored in this SDF record.
    Molecule {
        /// Concrete molecular value held by this record variant.
        value: Molecule,
    },
    /// Query graph stored in this SDF record.
    Query {
        /// Query graph held by this record variant.
        value: QueryGraph,
    },
}

#[pymethods]
impl SdfGraph {
    fn __repr__(&self) -> PyResult<String> {
        Ok(match self {
            Self::Molecule { value } => format!(
                "SdfGraph.Molecule(num_atoms={}, num_bonds={})",
                value.native()?.num_atoms(),
                value.native()?.num_bonds()
            ),
            Self::Query { value } => format!(
                "SdfGraph.Query(num_atoms={}, num_bonds={})",
                value.inner().num_atoms(),
                value.inner().num_bonds()
            ),
        })
    }
}

impl SdfGraph {
    pub(crate) fn from_rust(inner: ck::SdfGraph) -> Self {
        match inner {
            ck::SdfGraph::Molecule(inner) => Self::Molecule {
                value: Molecule { inner: Some(inner) },
            },
            ck::SdfGraph::Query(inner) => Self::Query {
                value: QueryGraph::from_rust(inner),
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn actual_graph_variants_keep_value_cow_and_query_owner_lifetime() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let native = ck::Molecule::from_smiles("CCO").unwrap();
            let expected = native.clone();
            let original = Py::new(
                py,
                Molecule {
                    inner: Some(native),
                },
            )?;
            let class = py.get_type::<SdfGraph>();
            let graph = class.getattr("Molecule")?.call1((&original,))?;
            assert!(graph.is_instance(&class.getattr("Molecule")?)?);
            let value = graph.getattr("value")?.extract::<Py<Molecule>>()?;
            assert_eq!(value.borrow(py).inner.as_ref().unwrap(), &expected);
            assert!(std::ptr::eq(
                value.borrow(py).inner.as_ref().unwrap().topology(),
                expected.topology()
            ));
            original
                .borrow_mut(py)
                .edit()
                .unwrap()
                .run(|m| m.add_hydrogens_().map(|m| (m, ())))
                .unwrap();
            assert_eq!(original.borrow(py).inner.as_ref().unwrap().num_atoms(), 9);
            assert_eq!(value.borrow(py).inner.as_ref().unwrap().num_atoms(), 3);
            let value_again = graph.getattr("value")?.extract::<Py<Molecule>>()?;
            assert_eq!(value_again.borrow(py).inner.as_ref().unwrap(), &expected);
            drop(original);
            drop(graph);
            assert_eq!(value.borrow(py).inner.as_ref().unwrap().num_atoms(), 3);

            let query = QueryGraph::from_rust(ck::parse_smarts("C=O").unwrap());
            let query = Py::new(py, query)?;
            let graph = class.getattr("Query")?.call1((&query,))?;
            assert!(graph.is_instance(&class.getattr("Query")?)?);
            let value = graph.getattr("value")?.extract::<Py<QueryGraph>>()?;
            assert!(std::ptr::eq(
                value.borrow(py).inner(),
                query.borrow(py).inner()
            ));
            drop(query);
            drop(graph);
            assert_eq!(value.bind(py).getattr("num_atoms")?.extract::<usize>()?, 2);

            let native = ck::SdfGraph::Query(ck::parse_smarts("N").unwrap());
            let graph = SdfGraph::from_rust(native).into_pyobject(py)?.into_any();
            assert!(graph.is_instance(&class.getattr("Query")?)?);
            assert_eq!(
                graph
                    .getattr("value")?
                    .getattr("num_atoms")?
                    .extract::<usize>()?,
                1
            );
            Ok(())
        })
        .unwrap();
    }
}
