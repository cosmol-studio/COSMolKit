//! Default bond wedging delegates to core; the runtime owns the value transform.
use super::OperationError;
use crate::{DerivedState, PreservationProof};
use cosmolkit_macros::mol_op_body;

#[mol_op_body(with_wedged_bonds, parts)]
pub(crate) fn with_wedged_bonds_impl(conformer_id: Option<usize>) -> Result<(), OperationError> {
    {
        let mut blocks = parts.blocks()?;
        let topology = blocks.topology.write();
        let coordinates = blocks.coordinates;
        let properties = blocks.properties.write();
        let cache = blocks.derived_cache.write();
        // CK-COORD-002: select a dimension-local ID, never a vector position or
        // a 3D conformer. Only the chosen borrowed layout reaches the unchanged
        // native wedge algorithm; no generation, conversion or reordering.
        let layout =
            cosmolkit_core::select_wedge_conformer(&coordinates.conformers_2d, conformer_id)
                .map_err(OperationError::Wedge)?;
        let mut rings = cache.valid_ring_info().cloned().unwrap_or_else(|| {
            cosmolkit_core::RingInfo::new(
                cosmolkit_core::RingFindType::Fast,
                topology.atoms.len(),
                topology.bonds.len(),
            )
        });
        let result = cosmolkit_core::wedge_mol_bonds(
            topology,
            cosmolkit_core::AtropisomerConformer::TwoD(layout),
            &mut rings,
            Some(properties),
        );
        cache.install_ring_info(rings);
        result.map_err(OperationError::Wedge)?;
    }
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
