//! Map the final detached normalization product back to the input molecule's row space.
use cosmolkit_macros::mol_op_body;
use cosmolkit_model::{
    AtomId, AtomMapping, BondId, BondMapping, MappingValidationError, TopologyMapping,
};
use cosmolkit_standardize::NormalizationFragment;
use std::borrow::Cow;

use crate::{DerivedState, MoleculeStandardizationError, OperationError};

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
pub(crate) fn normalize_by_fragment_impl() -> Result<(), MoleculeStandardizationError> {
    // Fragment preparation reads the source ring state before replacing it.
    let mut cache = parts.checkout_derived_cache()?;
    let input_rings = cache.take_standardization_rings();
    parts.install_derived_cache(cache)?;
    let mut outcome = None;
    parts.edit_mapped_blocks(
        |t, c, p| {
            Ok(cosmolkit_standardize::normalize_by_fragment(
                t,
                c,
                p,
                input_rings.as_ref(),
            ))
        },
        |t, c, p, result| {
            let product = match result {
                Ok(Some(product)) => product,
                Ok(None) => return Err(OperationError::EmptyFragments),
                Err(error) => {
                    outcome = Some(Err(error));
                    return Ok(TopologyMapping::identity(t.atoms.len(), t.bonds.len()));
                }
            };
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
                    t.atoms.len(),
                    &atom_origins,
                    AtomId::index,
                    AtomId::new,
                )?,
                new_to_old: atom_origins,
            };
            let bonds = BondMapping {
                old_to_new: original_to_product_rows(
                    "bond",
                    t.bonds.len(),
                    &bond_origins,
                    BondId::index,
                    BondId::new,
                )?,
                new_to_old: bond_origins,
            };
            *t = Cow::Owned(topology);
            *c = Cow::Owned(coordinates);
            *p = Cow::Owned(properties);
            outcome = Some(Ok((valence, rings)));
            Ok(TopologyMapping { atoms, bonds })
        },
    )?;
    let (valence, rings) = outcome
        .ok_or(OperationError::EmptyFragments)?
        .map_err(MoleculeStandardizationError::FragmentNormalization)?;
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
    parts.apply_cip_policy()?;
    Ok(())
}
