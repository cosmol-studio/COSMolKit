//! Default bond wedging delegates to core; the runtime owns the value transform.
use super::OperationError;
use crate::{DerivedState, PreservationProof};
use cosmolkit_macros::mol_op_body;

#[mol_op_body(with_wedged_bonds, parts)]
pub(crate) fn with_wedged_bonds_impl() -> Result<(), OperationError> {
    parts.with_candidate_blocks(|topology, coordinates, properties, cache| {
        let [layout] = coordinates.conformers_2d.as_slice() else {
            return Err(OperationError::Wedge(crate::WedgeError::SourcePrecondition {
                message: "with_wedged_bonds requires exactly one existing 2D conformer; generate or select a single 2D conformer first",
            }));
        };
        let mut rings = cache.valid_ring_info().cloned().unwrap_or_else(|| {
            cosmolkit_core::RingInfo::new(cosmolkit_core::RingFindType::Fast, topology.atoms.len(), topology.bonds.len())
        });
        let result = cosmolkit_core::wedge_mol_bonds(
            topology, cosmolkit_core::AtropisomerConformer::TwoD(layout),
            &mut rings, Some(properties),
        );
        cache.install_ring_info(rings);
        result.map_err(OperationError::Wedge)
    })?;
    parts.mark_cache_updated(DerivedState::RINGS)?;
    parts.clear_cache(
        DerivedState::RING_FAMILIES
            .union(DerivedState::VALENCE)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.prove_preserved(
        DerivedState::COORDINATES,
        PreservationProof::StableAtomCoordinates,
    )?;
    parts.apply_cip_policy()
}
