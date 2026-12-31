//! Detached configuration and template values for the explicit CoordGen route.
use cosmolkit_model::QueryGraph;

/// Algorithm selected for ordinary two-dimensional coordinate generation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Coordinate2DBackend {
    #[default]
    Rdkit,
    CoordGen,
}

/// Coordinate row selected when taking a detached CoordGen template snapshot.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CoordGenTemplateSelection {
    #[default]
    Auto,
    TwoD {
        id: usize,
    },
    ThreeD {
        id: usize,
    },
}

/// Immutable matching input and atom-ordered template positions.
#[derive(Debug, Clone, PartialEq)]
pub struct CoordGenTemplate {
    pub(crate) query: std::sync::Arc<QueryGraph>,
    pub(crate) coordinates: std::sync::Arc<[[f64; 2]]>,
}

/// Parameters of RDKit's in-memory CoordGen adapter.
#[derive(Debug, Clone, PartialEq, cosmolkit_macros::Configuration)]
pub struct CoordGenParams {
    /// CoordGen search precision; defaults to the upstream coarse setting (0.01).
    pub minimizer_precision: f32,
    /// Scale used to convert template and output coordinates; defaults to 50.0.
    pub coordinate_scaling: f64,
    /// Constrain mapped or template atoms during layout; defaults to true.
    pub constrained: bool,
    /// Keep mapped or template atoms fixed during layout; defaults to false.
    pub fixed: bool,
    /// Treat nonterminal bonds to metal atoms as zero-order bonds for layout.
    pub treat_nonterminal_bonds_to_metal_as_zero_order: bool,
    /// Optional detached template for substructure-matched layout; defaults to None.
    pub template: Option<CoordGenTemplate>,
    /// Continue searching after a perfect macrocycle fit as in CoordGen 3.0.2.
    /// Defaults to false. Legacy search can be extremely slow on large rings
    /// and can discard an earlier fit if the final batch fails its constraints.
    pub legacy_macrocycle_search: bool,
}
impl Default for CoordGenParams {
    fn default() -> Self {
        // RDKit✔️✔️:   const float sketcherCoarsePrecision = 0.01f;
        // RDKit✔️✔️:   double coordgenScaling = 50.0;
        // RDKit✔️✔️:   float minimizerPrecision =
        // RDKit✔️✔️:       sketcherCoarsePrecision;     // controls sketch precision
        // RDKit✔️✔️:   bool dbg_useConstrained = true;  // debugging
        // RDKit✔️✔️:   bool dbg_useFixed = false;       // debugging
        // RDKit✔️✔️:   bool treatNonterminalBondsToMetalAsZeroOrder =
        // RDKit✔️✔️:       false;  // set non-terminal bonds to metal atoms to be zero-order bonds
        // RDKit✔️✔️:   const ROMol *templateMol = nullptr;  // a molecule to use as a template
        // Behavior/cost: original scalar/null defaults, constant construction.
        Self {
            minimizer_precision: 0.01,
            coordinate_scaling: 50.0,
            constrained: true,
            fixed: false,
            treat_nonterminal_bonds_to_metal_as_zero_order: false,
            template: None,
            legacy_macrocycle_search: false,
        }
    }
}

impl CoordGenTemplate {
    pub(crate) fn snapshot(
        topology: &cosmolkit_model::TopologyBlock,
        coordinates: Vec<[f64; 2]>,
    ) -> Result<Self, cosmolkit_model::QueryGraphError> {
        // RDKit✔️✔️:     if (SubstructMatch(mol, *(params->templateMol), mv)) {
        // RDKit✔️✔️:       hasTemplateMatch = true;
        // RDKit✔️✔️:     }
        // Snapshot transport is CK's explicit detached boundary. Plain atom
        // carriers preserve Atom::Match's atomic number, dummy isotope and
        // nondefault formal charge/isotope/radical fields, together with the
        // complete properties. Bond carriers retain order, stereo references,
        // properties and any explicit Bond.query (from_carrier_parts owns it).
        // Native defaults disable query-query, chirality, enhanced stereo,
        // generic matchers and property filters; no molecule property, SGroup,
        // coordinate or source ring-cache getter is read for this concrete
        // template input. Coordinates are separately kept in original order.
        // Cost: one source-sized immutable query snapshot; Arc shares only this
        // frozen detached value across configuration clones, so binding reads
        // and calls do not repeatedly clone its whole graph or XY rows.
        use cosmolkit_model::{
            AtomQueryPredicate, BondQueryPredicate, QueryAtom, QueryBond, QueryNode,
        };
        let atoms = topology
            .atoms
            .iter()
            .map(|a| {
                QueryAtom::from_carrier_parts(
                    a.clone(),
                    QueryNode::predicate(AtomQueryPredicate::AtomicNumber(a.atomic_number())),
                )
            })
            .collect();
        let bonds = topology
            .bonds
            .iter()
            .map(|b| {
                QueryBond::from_carrier_parts(
                    b.clone(),
                    QueryNode::predicate(BondQueryPredicate::Order(b.order())),
                )
            })
            .collect();
        let query = QueryGraph::from_parts(
            atoms,
            bonds,
            std::iter::empty(),
            Vec::new(),
            Vec::new(),
            topology.stereo_groups.clone(),
        )?;
        Ok(Self::from_selected_query(query, coordinates))
    }
}

/// Detached snapshot construction used by the read-only facade operation.
#[doc(hidden)]
pub fn extract_coordgen_template(
    topology: &cosmolkit_model::TopologyBlock,
    coordinates: &cosmolkit_model::CoordinateBlock,
    selection: CoordGenTemplateSelection,
) -> Result<CoordGenTemplate, crate::DepictError> {
    // RDKit✔️✔️:             const RDGeom::Point3D &coords =
    // RDKit✔️✔️:                 params->templateMol->getConformer().getAtomPos(pr.first);
    // RDKit✔️✔️:             atom->templateCoordinates = sketcherMinimizerPointF(
    // RDKit✔️✔️:                 coords.x * scaleFactor, coords.y * scaleFactor);
    // CK's approved unique-or-explicit snapshot selection is resolved before
    // adapter matching; it is intentionally not RDKit's first conformer rule.
    // Three-dimensional x/y are this adapter's explicit algorithm input, never
    // a cross-dimension storage fallback. IDs, not vector positions, select.
    // Cost: one row lookup then one atom-ordered XY/query snapshot allocation.
    let xy = selected_coordinates(
        &coordinates.conformers_2d,
        &coordinates.conformers_3d,
        selection,
    )?;
    CoordGenTemplate::snapshot(topology, xy).map_err(crate::DepictError::CoordGenTemplateInput)
}

fn selected_coordinates(
    two_d: &[cosmolkit_model::Conformer2D],
    three_d: &[cosmolkit_model::Conformer3D],
    selection: CoordGenTemplateSelection,
) -> Result<Vec<[f64; 2]>, crate::DepictError> {
    // One approved coordinate-selection policy shared by both snapshot inputs.
    // Lookup uses dimension-scoped ID, then copies selected x/y in atom order.
    use crate::DepictError as E;
    let xy = match selection {
        CoordGenTemplateSelection::Auto => match (two_d.len(), three_d.len()) {
            (0, 0) => return Err(E::CoordGenTemplateCoordinatesMissing),
            (1, 0) => two_d[0].coordinates().to_vec(),
            (0, 1) => three_d[0]
                .coordinates()
                .iter()
                .map(|p| [p[0], p[1]])
                .collect(),
            (two_d, three_d) => {
                return Err(E::CoordGenTemplateCoordinatesAmbiguous { two_d, three_d });
            }
        },
        CoordGenTemplateSelection::TwoD { id } => two_d
            .iter()
            .find(|c| c.id() == id)
            .ok_or(E::CoordGenTemplateSelectionMissing { selection })?
            .coordinates()
            .to_vec(),
        CoordGenTemplateSelection::ThreeD { id } => three_d
            .iter()
            .find(|c| c.id() == id)
            .ok_or(E::CoordGenTemplateSelectionMissing { selection })?
            .coordinates()
            .iter()
            .map(|p| [p[0], p[1]])
            .collect(),
    };
    Ok(xy)
}

impl CoordGenTemplate {
    fn from_selected_query(query: QueryGraph, coordinates: Vec<[f64; 2]>) -> Self {
        Self {
            query: std::sync::Arc::new(query),
            coordinates: coordinates.into(),
        }
    }
    /// Capture a query template without converting its atoms to concrete atoms.
    /// Auto requires one coordinate set; explicit selection uses dimension and ID.
    pub fn from_query_graph(
        query: &QueryGraph,
        selection: CoordGenTemplateSelection,
    ) -> Result<Self, crate::DepictError> {
        let xy = selected_coordinates(query.conformers_2d(), query.conformers_3d(), selection)?;
        // Snapshot transport clones the existing detached query exactly once,
        // including explicit predicate trees, carrier properties, recursive
        // query molecule properties/caches and original traversal order.
        // Arc shares only immutable detached data across later Params clones.
        Ok(Self::from_selected_query(query.clone(), xy))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cosmolkit_model::{
        Atom, AtomId, AtomSpec, Conformer2D, Conformer3D, CoordinateBlock, Element, TopologyBlock,
    };
    #[test]
    fn snapshot_selection_uses_unique_or_explicit_dimension_and_id() {
        let topology = TopologyBlock::try_from_parts(
            vec![Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::C))],
            Vec::new(),
            Vec::new(),
            Vec::new(),
        )
        .unwrap();
        let mut coordinates = CoordinateBlock::default();
        assert_eq!(
            extract_coordgen_template(&topology, &coordinates, CoordGenTemplateSelection::Auto),
            Err(crate::DepictError::CoordGenTemplateCoordinatesMissing)
        );
        coordinates
            .conformers_3d
            .push(Conformer3D::new(41, vec![[2.0, 3.0, 17.0]], true));
        assert_eq!(
            extract_coordgen_template(&topology, &coordinates, CoordGenTemplateSelection::Auto)
                .unwrap()
                .coordinates
                .as_ref(),
            [[2.0, 3.0]]
        );
        coordinates
            .conformers_2d
            .push(Conformer2D::new(41, vec![[5.0, 7.0]]));
        assert_eq!(
            extract_coordgen_template(&topology, &coordinates, CoordGenTemplateSelection::Auto),
            Err(crate::DepictError::CoordGenTemplateCoordinatesAmbiguous {
                two_d: 1,
                three_d: 1
            })
        );
        assert_eq!(
            extract_coordgen_template(
                &topology,
                &coordinates,
                CoordGenTemplateSelection::TwoD { id: 41 }
            )
            .unwrap()
            .coordinates
            .as_ref(),
            [[5.0, 7.0]]
        );
        let missing = CoordGenTemplateSelection::ThreeD { id: 0 };
        assert_eq!(
            extract_coordgen_template(&topology, &coordinates, missing),
            Err(crate::DepictError::CoordGenTemplateSelectionMissing { selection: missing })
        );
    }
}
