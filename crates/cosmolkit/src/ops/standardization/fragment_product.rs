//! Map the final detached normalization product back to the input molecule's row space.
use cosmolkit_macros::mol_op_body;
use cosmolkit_model::{
    AtomId, AtomMapping, BondId, BondMapping, MappingValidationError, TopologyMapping,
};
use cosmolkit_standardize::NormalizationFragment;

use crate::{DerivedState, MoleculeStandardizationError, OperationError};

fn original_to_product_rows<Row: Copy>(
    entity: &'static str,
    count: usize,
    origins: &[Option<Row>],
    index: fn(Row) -> usize,
    row_id: fn(usize) -> Row,
) -> Result<Vec<Option<Row>>, OperationError> {
    let invalid = |source| OperationError::InvalidTopologyMapping {
        operation: "with_functional_groups_normalized_by_fragment",
        source,
    };
    let mut result = vec![None; count];
    for (row, origin) in origins.iter().enumerate() {
        let Some(old) = origin.map(index) else {
            continue;
        };
        let slot = result.get_mut(old).ok_or_else(|| {
            invalid(MappingValidationError::OutOfRange {
                entity,
                direction: "new-to-old",
                row,
                mapped: old,
                target_count: count,
            })
        })?;
        if slot.replace(row_id(row)).is_some() {
            return Err(invalid(MappingValidationError::InverseMismatch {
                entity,
                direction: "new-to-old",
                row,
                mapped: old,
            }));
        }
    }
    Ok(result)
}

#[mol_op_body(with_functional_groups_normalized_by_fragment, parts)]
pub(crate) fn normalize_by_fragment_impl() -> Result<(), MoleculeStandardizationError> {
    let mut blocks = parts.blocks()?;
    // RDKit✔️✔️:   if (!mol.getNumAtoms()) {
    // RDKit✔️🔝:     return new ROMol(mol);
    // RDKit✔️✔️:   }
    if blocks.topology.read().atoms.is_empty() {
        parts.record_topology_mapping(TopologyMapping::identity(0, 0))?;
        return Ok(());
    }
    let product = cosmolkit_standardize::normalize_by_fragment(
        blocks.topology.read(),
        blocks.coordinates.read(),
        blocks.properties.read(),
        blocks.derived_cache.read().valid_ring_info(),
    )
    .map_err(MoleculeStandardizationError::FragmentNormalization)?
    .ok_or(OperationError::EmptyFragments)?;
    let NormalizationFragment {
        topology,
        coordinates,
        properties,
        rings,
        valence,
        atom_origins,
        bond_origins,
    } = product;
    let atoms = AtomMapping {
        old_to_new: original_to_product_rows(
            "atom",
            blocks.topology.read().atoms.len(),
            &atom_origins,
            AtomId::index,
            AtomId::new,
        )?,
        new_to_old: atom_origins,
    };
    let bonds = BondMapping {
        old_to_new: original_to_product_rows(
            "bond",
            blocks.topology.read().bonds.len(),
            &bond_origins,
            BondId::index,
            BondId::new,
        )?,
        new_to_old: bond_origins,
    };
    blocks.topology.replace(topology);
    blocks.coordinates.replace(coordinates);
    blocks.properties.replace(properties);
    parts.record_topology_mapping(TopologyMapping { atoms, bonds })?;
    let mut blocks = parts.blocks()?;
    let cache = blocks.derived_cache.write();
    cache.install_valence_assignment(valence);
    let mut populated = DerivedState::VALENCE;
    if let Some(rings) = rings.filter(cosmolkit_core::RingInfo::is_initialized) {
        cache.install_ring_info(rings);
        populated = populated.union(DerivedState::RINGS);
    }

    parts.mark_cache_updated(populated)?;
    parts.clear_cache(
        DerivedState::RINGS
            .difference(populated)
            .union(DerivedState::RING_FAMILIES)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.apply_cip_policy()?;
    Ok(())
}
