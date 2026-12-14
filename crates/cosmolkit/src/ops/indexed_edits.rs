//! Registered single-molecule edits on source-indexed graph rows.
use crate::{AtomId, BondId, DerivedState, Molecule, OperationError};
use cosmolkit_core::indexed_edits as core;
use cosmolkit_macros::mol_op_body;

/// Local-to-source atom and bond indices at the time of subset extraction.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SubgraphMapping {
    atoms: Vec<AtomId>,
    bonds: Vec<BondId>,
}
impl SubgraphMapping {
    /// Consume the mapping, returning local-to-source atom IDs and bond IDs.
    #[must_use]
    pub fn into_parts(self) -> (Vec<AtomId>, Vec<BondId>) {
        (self.atoms, self.bonds)
    }

    fn from_subset(mapping: &crate::TopologyMapping) -> Result<Self, OperationError> {
        fn source_rows<I: Copy>(
            rows: &[Option<I>],
            field: &'static str,
        ) -> Result<Vec<I>, OperationError> {
            rows.iter()
                .copied()
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| OperationError::InvalidAlgorithmResult {
                    operation: "extract_subgraph",
                    field,
                    actual: rows.iter().flatten().count(),
                    expected: rows.len(),
                })
        }
        Ok(Self {
            atoms: source_rows(&mapping.atoms.new_to_old, "source atoms")?,
            bonds: source_rows(&mapping.bonds.new_to_old, "source bonds")?,
        })
    }

    pub fn source_atom_indices(&self) -> &[AtomId] {
        &self.atoms
    }
    pub fn source_bond_indices(&self) -> &[BondId] {
        &self.bonds
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct MappedSubgraph {
    molecule: Molecule,
    mapping: SubgraphMapping,
}
impl MappedSubgraph {
    /// Consume the result, returning its molecule and extraction-time mapping.
    #[must_use]
    pub fn into_parts(self) -> (Molecule, SubgraphMapping) {
        (self.molecule, self.mapping)
    }

    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Consume this result and return its finalized molecule without cloning.
    /// Other result fields are dropped; inspect them before consuming the result.
    #[must_use]
    pub fn into_molecule(self) -> Molecule {
        self.molecule
    }
    pub fn mapping(&self) -> &SubgraphMapping {
        &self.mapping
    }
}
impl From<(Molecule, SubgraphMapping)> for MappedSubgraph {
    fn from((molecule, mapping): (Molecule, SubgraphMapping)) -> Self {
        Self { molecule, mapping }
    }
}

const GRAPH_DERIVED: DerivedState = DerivedState::VALENCE
    .union(DerivedState::RINGS)
    .union(DerivedState::RING_FAMILIES)
    .union(DerivedState::AROMATICITY)
    .union(DerivedState::STEREO)
    .union(DerivedState::COORDINATES)
    .union(DerivedState::DRAWING)
    .union(DerivedState::FINGERPRINT);

#[mol_op_body(with_atoms_renumbered, parts)]
pub(crate) fn with_atoms_renumbered_impl(order: &[crate::AtomId]) -> Result<(), OperationError> {
    let mut blocks = parts.blocks()?;
    let (topology, coordinates, properties, mapping) =
        core::renumber_atoms(blocks.topology.read(), blocks.coordinates.read(), order)
            .map_err(OperationError::IndexedGraph)?;
    blocks.coordinates.replace(coordinates);
    blocks.properties.replace(properties);
    let (rings, families) = {
        let cache = blocks.derived_cache.write();
        let old_to_new = &mapping.atoms.old_to_new;
        let (rings, families) = cosmolkit_core::renumber_ring_state(
            &topology,
            cache.valid_ring_info(),
            cache
                .valid_states()
                .contains(DerivedState::RING_FAMILIES)
                .then(|| cache.ring_family_info())
                .flatten(),
            old_to_new,
        )
        .map_err(OperationError::Rings)?;
        let present = (rings.is_some(), families.is_some());
        if let Some(rings) = rings {
            cache.install_ring_info(rings);
        }
        if let Some(families) = families {
            cache.install_ring_family_info(families);
        }
        present
    };
    blocks.topology.replace(topology);
    parts.record_topology_mapping(mapping)?;
    for (state, present) in [
        (DerivedState::RINGS, rings),
        (DerivedState::RING_FAMILIES, families),
    ] {
        if present {
            parts.mark_cache_updated(state)?;
        } else {
            parts.clear_cache(state)?;
        }
    }
    parts.clear_cache(
        DerivedState::VALENCE
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.apply_cip_policy()
}

#[mol_op_body(without_atom, parts)]
pub(crate) fn without_atom_impl(atom: crate::AtomId) -> Result<(), OperationError> {
    let mut blocks = parts.blocks()?;
    let mapping = core::remove_atom(
        &mut blocks.topology,
        &mut blocks.coordinates,
        &mut blocks.properties,
        atom,
    )
    .map_err(OperationError::IndexedGraph)?;
    parts.record_topology_mapping(mapping)?;
    parts.clear_cache(GRAPH_DERIVED)?;
    parts.apply_cip_policy()
}

#[mol_op_body(with_atom_replaced, parts)]
pub(crate) fn with_atom_replaced_impl(
    atom: crate::AtomId,
    replacement: &crate::AtomSpec,
    preserve_props: bool,
) -> Result<(), OperationError> {
    let mut blocks = parts.blocks()?;
    let prepared =
        core::prepare_atom_replacement(blocks.topology.read(), atom, replacement, preserve_props)
            .map_err(OperationError::IndexedGraph)?;
    core::replace_atom(blocks.topology.write(), prepared);
    parts.clear_cache(GRAPH_DERIVED)?;
    parts.apply_cip_policy()
}

#[mol_op_body(with_bond_replaced, parts)]
pub(crate) fn with_bond_replaced_impl(
    bond: crate::BondId,
    replacement: &crate::BondSpec,
    preserve_props: bool,
    keep_sgroups: bool,
) -> Result<(), OperationError> {
    let mut blocks = parts.blocks()?;
    let prepared = core::prepare_bond_replacement(
        blocks.topology.read(),
        bond,
        replacement,
        preserve_props,
        keep_sgroups,
    )
    .map_err(OperationError::IndexedGraph)?;
    core::replace_bond(blocks.topology.write(), prepared).map_err(OperationError::IndexedGraph)?;
    parts.clear_cache(GRAPH_DERIVED)?;
    parts.apply_cip_policy()
}

#[mol_op_body(with_molecule_appended, parts)]
pub(crate) fn with_molecule_appended_impl(right: &crate::Molecule) -> Result<(), OperationError> {
    let mut blocks = parts.blocks()?;
    let right_topology = right.detached_topology_arc();
    let prepared = core::prepare_molecule_append(
        blocks.topology.read(),
        blocks.coordinates.read(),
        &right_topology,
        right.coordinate_block_runtime(),
    )
    .map_err(OperationError::IndexedGraph)?;
    let mapping = core::append_molecule(
        &mut blocks.topology,
        &mut blocks.coordinates,
        &mut blocks.properties,
        prepared,
    );
    parts.record_topology_mapping(mapping)?;
    parts.clear_cache(GRAPH_DERIVED)?;
    parts.apply_cip_policy()
}

#[mol_op_body(extract_subgraph_with_params, parts)]
pub(crate) fn extract_subgraph_with_params_impl(
    selection: &crate::SubgraphSelection,
    params: &crate::SubgraphExtractionParams,
) -> Result<SubgraphMapping, OperationError> {
    let mut blocks = parts.blocks()?;
    let t = blocks.topology.read();
    let c = blocks.coordinates.read();
    let p = blocks.properties.read();
    let (topology, coordinates, properties, mapping) = {
        cosmolkit_core::extract_indexed_subgraph(t, c, p, selection, params)
            .map_err(|e| OperationError::IndexedGraph(e.into()))
    }?;
    blocks.topology.replace(topology);
    blocks.coordinates.replace(coordinates);
    blocks.properties.replace(properties);
    let report = SubgraphMapping::from_subset(&mapping)?;
    parts.record_topology_mapping(mapping)?;
    parts.clear_cache(GRAPH_DERIVED)?;
    parts.apply_cip_policy()?;
    Ok(report)
}

#[cfg(all(test, feature = "cap-smiles", feature = "cap-rings"))]
mod rdkit093_ring_tests {
    use super::*;
    use cosmolkit_core::{RingFindType, RingInfo, RingSearchParams};

    #[test]
    fn rdkit093_renumber_retains_ring_quality_and_rebuilds_families() {
        // Renumber.cpp github #9629; identity also has to preserve initialized URFs.
        let source = Molecule::from_smiles("C1CCN2CCCC2C1")
            .unwrap()
            .with_assigned_ring_families()
            .unwrap();
        let source_rows = source.derived_cache_runtime().valid_ring_info().unwrap();
        for quality in [
            RingFindType::Fast,
            RingFindType::Sssr,
            RingFindType::SymmSssr,
        ] {
            let mut input = source.clone();
            let mut rows = RingInfo::new(quality, input.num_atoms(), input.num_bonds());
            for (atoms, bonds) in source_rows
                .atom_rings()
                .iter()
                .zip(source_rows.bond_rings())
            {
                rows.add_ring(
                    &atoms.iter().map(|a| a.index()).collect::<Vec<_>>(),
                    &bonds.iter().map(|b| b.index()).collect::<Vec<_>>(),
                )
                .unwrap();
            }
            let mut cache = input.derived_cache_runtime().clone();
            cache.install_ring_info(rows.clone());
            input = Molecule::from_runtime_parts(
                input.topology_arc_runtime(),
                input.coordinates_arc_runtime(),
                input.properties_arc_runtime(),
                std::sync::Arc::new(cache),
            )
            .unwrap();
            for reverse in [false, true] {
                let order = (0..input.num_atoms())
                    .map(|i| {
                        crate::AtomId::new(if reverse {
                            input.num_atoms() - 1 - i
                        } else {
                            i
                        })
                    })
                    .collect::<Vec<_>>();
                let output = input.with_atoms_renumbered(&order).unwrap();
                let cache = output.derived_cache_runtime();
                let actual = cache.valid_ring_info().unwrap();
                assert_eq!(actual.find_type(), quality);
                assert_eq!(actual.bond_rings(), rows.bond_rings());
                for (old, new) in rows.atom_rings().iter().zip(actual.atom_rings()) {
                    assert_eq!(
                        *new,
                        old.iter()
                            .map(|a| crate::AtomId::new(if reverse {
                                input.num_atoms() - 1 - a.index()
                            } else {
                                a.index()
                            }))
                            .collect::<Vec<_>>()
                    );
                }
                let expected = cosmolkit_core::find_ring_families(
                    output.topology(),
                    &RingSearchParams::default(),
                )
                .unwrap();
                assert_eq!(cache.ring_family_info().unwrap(), &expected);
            }
        }
    }

    #[test]
    fn rdkit093_renumber_recovers_family_bond_selection() {
        for order in [crate::BondOrder::Dative, crate::BondOrder::Hydrogen] {
            let topology = crate::TopologyBlock::try_from_parts(
                (0..4)
                    .map(|i| {
                        crate::Atom::from_spec(
                            crate::AtomId::new(i),
                            crate::AtomSpec::new(crate::Element::C),
                        )
                    })
                    .collect(),
                [(0, 1), (1, 2), (2, 3), (3, 0)]
                    .into_iter()
                    .enumerate()
                    .map(|(i, (a, b))| {
                        crate::Bond::from_spec(
                            crate::BondId::new(i),
                            crate::BondSpec::new(
                                crate::AtomId::new(a),
                                crate::AtomId::new(b),
                                if i == 0 {
                                    order
                                } else {
                                    crate::BondOrder::Single
                                },
                            ),
                        )
                    })
                    .collect(),
                Vec::new(),
                Vec::new(),
            )
            .unwrap();
            let params = RingSearchParams {
                include_dative_bonds: true,
                include_hydrogen_bonds: true,
            };
            let input = Molecule::from_parts(topology, Default::default(), Default::default())
                .unwrap()
                .with_assigned_ring_families_with_params(&params)
                .unwrap();
            let output = input
                .with_atoms_renumbered(&[3, 2, 1, 0].map(crate::AtomId::new))
                .unwrap();
            let families = output.derived_cache_runtime().ring_family_info().unwrap();
            assert_eq!(families.num_ring_families(), 1);
            assert_eq!(
                families,
                &cosmolkit_core::find_ring_families(output.topology(), &params).unwrap()
            );
            let without = Molecule::from_parts(
                input.topology().clone(),
                Default::default(),
                Default::default(),
            )
            .unwrap()
            .with_atoms_renumbered(&[0, 1, 2, 3].map(crate::AtomId::new))
            .unwrap();
            assert!(without.derived_cache_runtime().ring_family_info().is_none());
        }
    }
}
