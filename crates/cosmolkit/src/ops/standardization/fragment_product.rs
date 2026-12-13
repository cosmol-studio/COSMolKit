//! Map the final detached normalization product back to the input molecule's row space.
use cosmolkit_macros::mol_op_body;
use cosmolkit_model::{
    AtomId, AtomMapping, BondId, BondMapping, MappingValidationError, TopologyMapping,
};
use cosmolkit_standardize::NormalizationFragment;

use crate::{DerivedState, OperationError};

fn original_to_product_rows<Row: Copy>(
    entity: &'static str,
    count: usize,
    origins: &[Option<Row>],
    index: fn(Row) -> usize,
    row_id: fn(usize) -> Row,
) -> Result<Vec<Option<Row>>, OperationError> {
    let invalid = |source| OperationError::InvalidTopologyMapping {
        operation: "with_fragment_normalization_product",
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

#[mol_op_body(with_fragment_normalization_product, parts)]
pub(crate) fn install_product(product: NormalizationFragment) -> Result<(), OperationError> {
    let NormalizationFragment {
        topology,
        coordinates,
        properties,
        rings,
        valence,
        atom_origins,
        bond_origins,
    } = product;
    parts.transform_mapped_blocks(|source, _, _| {
        let atoms = AtomMapping {
            old_to_new: original_to_product_rows(
                "atom",
                source.atoms.len(),
                &atom_origins,
                AtomId::index,
                AtomId::new,
            )?,
            new_to_old: atom_origins,
        };
        let bonds = BondMapping {
            old_to_new: original_to_product_rows(
                "bond",
                source.bonds.len(),
                &bond_origins,
                BondId::index,
                BondId::new,
            )?,
            new_to_old: bond_origins,
        };
        Ok((
            topology,
            coordinates,
            properties,
            TopologyMapping { atoms, bonds },
        ))
    })?;

    let mut cache = parts.checkout_derived_cache()?;
    cache.install_valence_assignment(valence);
    let mut populated = DerivedState::VALENCE;
    if let Some(rings) = rings.filter(cosmolkit_core::RingInfo::is_initialized) {
        cache.install_ring_info(rings);
        populated = populated.union(DerivedState::RINGS);
    }
    parts.install_derived_cache(cache)?;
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
    parts.apply_cip_policy()
}
