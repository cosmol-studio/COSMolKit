//! Thin atom-position operation projection over the detached core owner.

use cosmolkit_macros::mol_op_body;

use super::OperationError;
use crate::{AtomId, AtomPositionParams, DerivedState, PreservationProof};

#[mol_op_body(with_atom_position, parts)]
pub(crate) fn with_atom_position_impl(
    atom: AtomId,
    position: [f64; 3],
    params: &AtomPositionParams,
) -> Result<(), OperationError> {
    let mut blocks = parts.blocks()?;
    let index = cosmolkit_core::atom_position_index(
        blocks.topology.read(),
        blocks.coordinates.read(),
        atom,
        position,
        params,
    )
    .map_err(OperationError::Transform)?;
    let coordinates = blocks.coordinates.write();
    coordinates.conformers_3d[index].coordinates_mut()[atom.index()] = position;
    coordinates.complete_coordinate_dimension();
    parts.clear_cache(DerivedState::STEREO.union(DerivedState::DRAWING))?;
    parts.prove_preserved(
        DerivedState::RINGS
            .union(DerivedState::RING_FAMILIES)
            .union(DerivedState::VALENCE)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::FINGERPRINT),
        PreservationProof::CoordinateOnly,
    )?;
    parts.apply_cip_policy()
}
