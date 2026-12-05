//! Public SDF record value. Parsing and chemistry finalization belong to
//! `cosmolkit-io` and its detached algorithm dependencies.

use std::fmt;

use cosmolkit_model::query_substance_groups;

use crate::{
    CoordinateDimension, Molecule, MoleculeProperties, OperationError, PropertyText, QueryGraph,
    SubstanceGroup,
};

pub use cosmolkit_io::SdfCoordinateMode;

/// Public policy for reading one SDF record into its final Rust graph value.
#[derive(Debug, Clone, Copy, PartialEq, Eq, cosmolkit_macros::Configuration)]
#[configuration(scalar)]
pub struct SdfReadParams {
    /// Sanitize concrete molecules after parsing.
    pub sanitize: bool,
    /// Remove removable explicit hydrogens during native post-processing.
    pub remove_hs: bool,
    /// Use strict MolBlock parsing rather than the native permissive path.
    pub strict_parsing: bool,
    /// Expand encoded attachment points into explicit graph entries.
    pub expand_attachment_points: bool,
    /// Interpret supported SDF atom/bond property lists.
    pub process_property_lists: bool,
    /// Preserve source coordinate dimensionality or require a specific dimension.
    pub coordinate_mode: SdfCoordinateMode,
}

impl Default for SdfReadParams {
    fn default() -> Self {
        Self {
            sanitize: true,
            remove_hs: true,
            strict_parsing: true,
            expand_attachment_points: false,
            process_property_lists: true,
            coordinate_mode: SdfCoordinateMode::Preserve,
        }
    }
}

/// The one existing chemistry value carried by a finalized SDF record.
#[derive(Clone, Debug)]
pub enum SdfGraph {
    /// A runtime-validated concrete molecule.
    Molecule(Molecule),
    /// The canonical detached query graph, without lossy concrete lowering.
    Query(QueryGraph),
}

impl SdfGraph {
    const fn kind(&self) -> &'static str {
        match self {
            Self::Molecule(_) => "molecule",
            Self::Query(_) => "query_graph",
        }
    }
}

/// Failure of the public SDF record and molecule-reading boundary.
#[derive(Debug)]
pub enum SdfError {
    /// Detached record framing, parsing, or property-list processing failed.
    Read(cosmolkit_io::SdfReadError),
    /// Source-ordered chemistry finalization failed.
    Post(cosmolkit_io::MolPostError),
    /// Validated live molecule construction failed.
    Construction(OperationError),
    /// Invalid detached query record input.
    QueryGraph(cosmolkit_model::QueryGraphError),
    /// A concrete-only reader encountered a finalized query record.
    QueryRecord,
    /// An accessor requested the other tagged graph payload.
    WrongGraphKind {
        expected: &'static str,
        actual: &'static str,
    },
}

impl fmt::Display for SdfError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Read(error) => write!(formatter, "SDF reading failed: {error}"),
            Self::Post(error) => write!(formatter, "SDF finalization failed: {error}"),
            Self::Construction(error) => write!(formatter, "SDF construction failed: {error}"),
            Self::QueryGraph(error) => {
                write!(formatter, "SDF query graph validation failed: {error}")
            }
            Self::QueryRecord => formatter
                .write_str("query-bearing SDF record cannot be represented as a concrete molecule"),
            Self::WrongGraphKind { expected, actual } => {
                write!(formatter, "expected SDF {expected} payload, found {actual}")
            }
        }
    }
}

impl std::error::Error for SdfError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Read(error) => Some(error),
            Self::Post(error) => Some(error),
            Self::Construction(error) => Some(error),
            Self::QueryGraph(error) => Some(error),
            Self::QueryRecord | Self::WrongGraphKind { .. } => None,
        }
    }
}

impl From<cosmolkit_io::SdfReadError> for SdfError {
    fn from(error: cosmolkit_io::SdfReadError) -> Self {
        match error {
            cosmolkit_io::SdfReadError::QueryRecord => Self::QueryRecord,
            cosmolkit_io::SdfReadError::MolPost(error) => Self::Post(error),
            other => Self::Read(other),
        }
    }
}

impl From<cosmolkit_io::MolPostError> for SdfError {
    fn from(error: cosmolkit_io::MolPostError) -> Self {
        Self::Post(error)
    }
}

impl From<OperationError> for SdfError {
    fn from(error: OperationError) -> Self {
        Self::Construction(error)
    }
}

/// One finalized SDF record with its ordered raw fields and typed state.
///
/// The record does not define a third molecule model. Its graph is exactly
/// one `Molecule` or `QueryGraph` value; accessors borrow without mutation.
#[derive(Clone, Debug)]
pub struct SdfRecord {
    graph: SdfGraph,
    index: usize,
    data_fields: Vec<(PropertyText, PropertyText)>,
    properties: MoleculeProperties,
    source_coordinate_dim: Option<CoordinateDimension>,
    query_rings: Option<cosmolkit_core::RingInfo>,
}

impl SdfRecord {
    /// Validate the canonical query graph and retain every ordered source field.
    pub fn from_query_graph(
        query: QueryGraph,
        properties: MoleculeProperties,
    ) -> Result<Self, SdfError> {
        // COSMolKit❗✔️:     pub fn from_query_graph(
        // COSMolKit❗✔️:         query: QueryGraph,
        // COSMolKit❗✔️:         properties: MoleculeProperties,
        // COSMolKit❗✔️:     ) -> Result<Self, SdfError> {
        // COSMolKit❗✔️:         query.validate().map_err(SdfError::QueryGraph)?;
        // COSMolKit❗✔️:         let fields = properties.sdf_data_fields().to_vec();
        // COSMolKit❗✔️:         Ok(Self::from_finalized_graph(
        // COSMolKit❗✔️:             SdfGraph::Query(query),
        // COSMolKit❗✔️:             fields,
        // COSMolKit❗✔️:             properties,
        // COSMolKit❗✔️:             None,
        // COSMolKit❗✔️:         ))
        // COSMolKit❗✔️:     }
        // Same structural validation, ordered field clone and ownership moves
        // as the existing source; PropertyText keeps counted non-UTF-8 bytes.
        if !cfg!(feature = "cap-search") {
            return Err(SdfError::Read(
                cosmolkit_io::SdfReadError::MissingCapability("search"),
            ));
        }
        #[cfg(feature = "runtime-invariants")]
        query.validate().map_err(SdfError::QueryGraph)?;
        let fields = properties.sdf_data_fields().to_vec();
        Ok(Self::from_finalized_graph(
            SdfGraph::Query(query),
            fields,
            properties,
            None,
        ))
    }

    pub fn to_mol(&self) -> Result<String, crate::MolecularIoError> {
        self.to_mol_with_params(&crate::MolBlockWriteParams::default())
    }
    pub fn to_mol_with_params(
        &self,
        params: &crate::MolBlockWriteParams,
    ) -> Result<String, crate::MolecularIoError> {
        match &self.graph {
            SdfGraph::Molecule(molecule) => molecule.to_mol_with_params(params),
            SdfGraph::Query(query) => crate::molecular_io::output_string(
                cosmolkit_io::write_query_mol_block_with_params(
                    cosmolkit_io::QueryMolWriteInput {
                        query,
                        properties: &self.properties,
                        source_coordinate_dim: self.source_coordinate_dim,
                        rings: self.query_rings.as_ref(),
                        allow_coordinate_generation: cfg!(feature = "cap-depict"),
                    },
                    params,
                )
                .map_err(crate::MolecularIoError::MolWrite)?,
                "MOL",
            ),
        }
    }
    pub fn to_sdf(&self) -> Result<String, crate::MolecularIoError> {
        self.to_sdf_with_params(&crate::MolBlockWriteParams::default())
    }
    pub fn to_sdf_with_params(
        &self,
        params: &crate::MolBlockWriteParams,
    ) -> Result<String, crate::MolecularIoError> {
        match &self.graph {
            SdfGraph::Molecule(molecule) => molecule.to_sdf_with_params(params),
            SdfGraph::Query(query) => crate::molecular_io::output_string(
                cosmolkit_io::write_query_sdf_with_params(
                    cosmolkit_io::QueryMolWriteInput {
                        query,
                        properties: &self.properties,
                        source_coordinate_dim: self.source_coordinate_dim,
                        rings: self.query_rings.as_ref(),
                        allow_coordinate_generation: cfg!(feature = "cap-depict"),
                    },
                    params,
                )
                .map_err(crate::MolecularIoError::MolWrite)?,
                "SDF",
            ),
        }
    }

    /// Read and finalize the first SDF record using the default source policy.
    pub fn from_sdf(text: &str) -> Result<Self, SdfError> {
        Self::from_sdf_with_params(text, &SdfReadParams::default())
    }

    /// Read and finalize the first SDF record without lowering query graphs.
    pub fn from_sdf_with_params(text: &str, params: &SdfReadParams) -> Result<Self, SdfError> {
        // The IO owner finishes the MolBlock before reading each SDF field.
        let parsed = cosmolkit_io::read_sdf_graph_record_detached_with_params(
            text,
            crate::sdf_supplier::data_params(params),
        )?;
        Self::from_parsed(parsed, 0)
    }

    pub(crate) fn from_parsed(
        mut finalized: cosmolkit_io::SdfGraphRecord,
        index: usize,
    ) -> Result<Self, SdfError> {
        // Every public reader selected its full detached policy before fields.
        // Preserve that single finalized result; repeating postprocessing here
        // would overwrite source fields and change list targets a second time.
        let state = finalized.take_post_state();
        // Move counted field buffers from the UTF-8 input framer into the
        // canonical byte carrier; no metadata decoding or additional clone.
        let data_fields = finalized
            .data_fields
            .into_iter()
            .map(|(name, value)| (name.into(), value.into()))
            .collect();
        let mol_block = finalized.mol_block;
        let mut record = match mol_block {
            cosmolkit_io::MolBlockRecord::Concrete {
                topology,
                coordinates,
                properties,
            } => {
                let source_coordinate_dim = coordinates.source_coordinate_dim;
                let graph = SdfGraph::Molecule(Molecule::from_parsed_parts_with_derived_state(
                    topology,
                    coordinates,
                    properties.clone(),
                    state.valence,
                    state.rings,
                )?);
                Ok::<Self, SdfError>(Self::from_finalized_graph(
                    graph,
                    data_fields,
                    properties,
                    source_coordinate_dim,
                ))
            }
            cosmolkit_io::MolBlockRecord::Query(record) => {
                if !cfg!(feature = "cap-search") {
                    return Err(SdfError::Read(
                        cosmolkit_io::SdfReadError::MissingCapability("search"),
                    ));
                }
                let mut finalized = Self::from_finalized_graph(
                    SdfGraph::Query(record.query),
                    data_fields,
                    record.properties,
                    record.source_coordinate_dim,
                );
                finalized.query_rings = state.rings;
                Ok(finalized)
            }
        }?;
        record.index = index;
        Ok(record)
    }

    pub const fn index(&self) -> usize {
        self.index
    }

    pub fn title(&self) -> Option<&PropertyText> {
        // COSMolKit❗✔️:     pub fn title(&self) -> Option<&str> {
        // COSMolKit❗✔️:         self.properties.name()
        // COSMolKit❗✔️:     }
        self.properties.name()
    }
    pub fn data_field(&self, name: &str) -> Option<&PropertyText> {
        // COSMolKit❗✔️:     pub fn data_field(&self, name: &str) -> Option<&str> {
        // COSMolKit❗✔️:         self.data_fields
        // COSMolKit❗✔️:             .iter()
        // COSMolKit❗✔️:             .find_map(|(key, value)| (key == name).then_some(value.as_str()))
        // COSMolKit❗✔️:     }
        // Source returns the first matching ordered field, including duplicate
        // names; compare counted bytes without decoding stored source text.
        self.data_fields
            .iter()
            .find_map(|(key, value)| (key.as_bytes() == name.as_bytes()).then_some(value))
    }

    /// Receives a graph only after detached finalization and, for a concrete
    /// payload, private runtime construction validation have succeeded.
    pub(crate) fn from_finalized_graph(
        graph: SdfGraph,
        data_fields: Vec<(PropertyText, PropertyText)>,
        properties: MoleculeProperties,
        source_coordinate_dim: Option<CoordinateDimension>,
    ) -> Self {
        Self {
            graph,
            index: 0,
            data_fields,
            properties,
            source_coordinate_dim,
            query_rings: None,
        }
    }

    #[must_use]
    pub const fn graph(&self) -> &SdfGraph {
        &self.graph
    }

    /// Consume the record and return its concrete or query graph without cloning.
    /// Record-level fields and metadata are dropped.
    #[must_use]
    pub fn into_graph(self) -> SdfGraph {
        self.graph
    }

    /// Consume the record and take its molecule, retaining the graph-kind check.
    /// Use `into_graph` to handle either graph kind without discarding a query.
    pub fn into_molecule(self) -> Result<Molecule, SdfError> {
        match self.graph {
            SdfGraph::Molecule(molecule) => Ok(molecule),
            other => Err(SdfError::WrongGraphKind {
                expected: "molecule",
                actual: other.kind(),
            }),
        }
    }

    /// Consume the record and take its query graph, retaining the graph-kind check.
    /// Use `into_graph` to handle either graph kind without discarding a molecule.
    pub fn into_query_graph(self) -> Result<QueryGraph, SdfError> {
        match self.graph {
            SdfGraph::Query(query) => Ok(query),
            other => Err(SdfError::WrongGraphKind {
                expected: "query_graph",
                actual: other.kind(),
            }),
        }
    }

    pub fn molecule(&self) -> Result<&Molecule, SdfError> {
        match &self.graph {
            SdfGraph::Molecule(molecule) => Ok(molecule),
            other => Err(SdfError::WrongGraphKind {
                expected: "molecule",
                actual: other.kind(),
            }),
        }
    }

    pub fn query_graph(&self) -> Result<&QueryGraph, SdfError> {
        match &self.graph {
            SdfGraph::Query(query) => Ok(query),
            other => Err(SdfError::WrongGraphKind {
                expected: "query_graph",
                actual: other.kind(),
            }),
        }
    }

    #[must_use]
    pub fn data_fields(&self) -> &[(PropertyText, PropertyText)] {
        &self.data_fields
    }

    #[must_use]
    pub const fn properties(&self) -> &MoleculeProperties {
        &self.properties
    }

    #[must_use]
    pub fn substance_groups(&self) -> &[SubstanceGroup] {
        match &self.graph {
            SdfGraph::Molecule(molecule) => &molecule.topology().substance_groups,
            SdfGraph::Query(query) => query_substance_groups(query),
        }
    }

    #[must_use]
    pub const fn source_coordinate_dim(&self) -> Option<CoordinateDimension> {
        self.source_coordinate_dim
    }
}

impl Molecule {
    /// Read the first SDF record, rejecting a finalized query-bearing graph.
    pub fn from_sdf(text: &str) -> Result<Self, SdfError> {
        Self::from_sdf_with_params(text, &SdfReadParams::default())
    }

    /// Read one SDF record into the validated concrete live-molecule boundary.
    pub fn from_sdf_with_params(text: &str, params: &SdfReadParams) -> Result<Self, SdfError> {
        match SdfRecord::from_sdf_with_params(text, params)?.graph {
            SdfGraph::Molecule(molecule) => Ok(molecule),
            SdfGraph::Query(_) => Err(SdfError::QueryRecord),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use crate::{
        CoordinateBlock, SGroupData, SubstanceGroupId, SubstanceGroupKind, TopologyBlock,
        replace_query_substance_groups,
    };

    use super::*;

    fn query_sgroups_typed_data_group() -> SubstanceGroup {
        SubstanceGroup::new(SubstanceGroupId::new(0), SubstanceGroupKind::Data)
            .with_external_id(42)
            .with_rdkit_sequence_id(7)
            .with_label("finalized data group")
            .with_data(SGroupData {
                field_name: Some("FIELD".into()),
                values: vec!["first".into(), "second".into()],
                ..SGroupData::default()
            })
            .with_data_field("raw data row")
    }

    #[test]
    fn query_sgroups_sdf_record_concrete_accessor_borrows_topology_payload() {
        let group = query_sgroups_typed_data_group();
        let topology = TopologyBlock::try_from_parts(vec![], vec![], vec![group.clone()], vec![])
            .expect("typed data group has valid empty-graph references");
        let molecule = Molecule::from_validated_parts(
            topology,
            CoordinateBlock::default(),
            MoleculeProperties::default(),
        )
        .expect("private validated construction");
        let record = SdfRecord::from_finalized_graph(
            SdfGraph::Molecule(molecule),
            vec![],
            MoleculeProperties::default(),
            None,
        );

        let topology_groups = &record
            .molecule()
            .expect("concrete graph payload")
            .topology()
            .substance_groups;
        assert_eq!(record.substance_groups(), &[group]);
        assert!(std::ptr::eq(
            record.substance_groups().as_ptr(),
            topology_groups.as_ptr()
        ));
        assert_eq!(record.substance_groups()[0].external_id(), Some(42));
        assert_eq!(record.substance_groups()[0].rdkit_sequence_id(), Some(7));
        assert_eq!(
            record.substance_groups()[0]
                .label()
                .map(|value| value.as_bytes()),
            Some(b"finalized data group".as_slice())
        );
        assert_eq!(
            record.substance_groups()[0]
                .data()
                .expect("typed DAT data")
                .values
                .iter()
                .map(|value| value.as_bytes())
                .collect::<Vec<_>>(),
            [b"first".as_slice(), b"second".as_slice()]
        );
        assert_eq!(
            record.substance_groups()[0]
                .data_fields()
                .iter()
                .map(|value| value.as_bytes())
                .collect::<Vec<_>>(),
            [b"raw data row".as_slice()]
        );
    }

    #[test]
    fn query_sgroups_sdf_record_query_accessor_borrows_query_payload() {
        let group = query_sgroups_typed_data_group();
        let mut query =
            QueryGraph::from_parts(vec![], vec![], BTreeMap::new(), vec![], vec![], vec![])
                .expect("empty detached query graph is valid");
        replace_query_substance_groups(&mut query, vec![group.clone()])
            .expect("typed data group has valid empty-graph references");
        let record = SdfRecord::from_finalized_graph(
            SdfGraph::Query(query),
            vec![],
            MoleculeProperties::default(),
            None,
        );

        let query_groups = cosmolkit_model::query_substance_groups(
            record.query_graph().expect("query graph payload"),
        );
        assert_eq!(record.substance_groups(), &[group]);
        assert!(std::ptr::eq(
            record.substance_groups().as_ptr(),
            query_groups.as_ptr()
        ));
        assert_eq!(record.substance_groups()[0].external_id(), Some(42));
        assert_eq!(record.substance_groups()[0].rdkit_sequence_id(), Some(7));
        assert_eq!(
            record.substance_groups()[0]
                .label()
                .map(|value| value.as_bytes()),
            Some(b"finalized data group".as_slice())
        );
        assert_eq!(
            record.substance_groups()[0]
                .data()
                .expect("typed DAT data")
                .values
                .iter()
                .map(|value| value.as_bytes())
                .collect::<Vec<_>>(),
            [b"first".as_slice(), b"second".as_slice()]
        );
        assert_eq!(
            record.substance_groups()[0]
                .data_fields()
                .iter()
                .map(|value| value.as_bytes())
                .collect::<Vec<_>>(),
            [b"raw data row".as_slice()]
        );
    }

    #[test]
    fn sdf_record_result_boundary_concrete_preserves_ordered_typed_state() {
        let fields = vec![
            ("ID".into(), "first".into()),
            ("ID".into(), "second".into()),
        ];
        let properties = MoleculeProperties::default()
            .with_name("record")
            .with_sdf_data_field("ID", "first")
            .with_sdf_data_field("ID", "second");
        let group = SubstanceGroup::new(SubstanceGroupId::new(0), SubstanceGroupKind::Data)
            .with_label("typed");
        let molecule = Molecule::from_validated_parts(
            TopologyBlock::try_from_parts(vec![], vec![], vec![group.clone()], vec![])
                .expect("validated SGroup topology"),
            CoordinateBlock::default(),
            properties.clone(),
        )
        .expect("private validated construction");
        let record = SdfRecord::from_finalized_graph(
            SdfGraph::Molecule(molecule),
            fields.clone(),
            properties.clone(),
            Some(CoordinateDimension::TwoD),
        );

        assert!(matches!(record.graph(), SdfGraph::Molecule(_)));
        assert!(record.molecule().is_ok());
        assert!(matches!(
            record.query_graph(),
            Err(SdfError::WrongGraphKind {
                expected: "query_graph",
                actual: "molecule"
            })
        ));
        assert_eq!(record.data_fields(), fields);
        assert_eq!(record.properties(), &properties);
        assert_eq!(record.substance_groups(), &[group]);
        assert_eq!(
            record.source_coordinate_dim(),
            Some(CoordinateDimension::TwoD)
        );
        // Every accessor is an immutable borrow; inspecting a clone cannot
        // mutate the original record's graph or ordered metadata.
        let clone = record.clone();
        assert_eq!(clone.data_fields(), record.data_fields());
        assert_eq!(clone.properties(), record.properties());
        assert!(record.molecule().is_ok());
    }

    #[test]
    fn sdf_record_result_boundary_query_preserves_graph_and_wrong_kind_error() {
        let query = QueryGraph::from_parts(vec![], vec![], BTreeMap::new(), vec![], vec![], vec![])
            .expect("empty detached query graph is valid");
        let record = SdfRecord::from_finalized_graph(
            SdfGraph::Query(query.clone()),
            vec![("Q".into(), "one".into())],
            MoleculeProperties::default(),
            Some(CoordinateDimension::ThreeD),
        );

        assert!(matches!(record.graph(), SdfGraph::Query(_)));
        assert_eq!(record.query_graph().expect("query payload"), &query);
        assert!(matches!(
            record.molecule(),
            Err(SdfError::WrongGraphKind {
                expected: "molecule",
                actual: "query_graph"
            })
        ));
        assert_eq!(record.data_fields(), &[("Q".into(), "one".into())]);
        assert_eq!(
            record.source_coordinate_dim(),
            Some(CoordinateDimension::ThreeD)
        );
    }
}
