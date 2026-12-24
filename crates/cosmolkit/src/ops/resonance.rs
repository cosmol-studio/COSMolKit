//! Materialize one indexed drawing against its source snapshot.
use crate::resonance::{SlotError, SourcePlan};
use crate::{DerivedState, OperationError, PreservationProof};
use cosmolkit_macros::mol_op_body;

#[mol_op_body(resonance_structure, parts)]
pub(crate) fn materialize(plan: &SourcePlan, index: usize) -> Result<(), SlotError> {
    let mut blocks = parts.blocks()?;
    let graph = plan
        .for_topology(blocks.topology.read())?
        .get(index)
        .map_err(SlotError::Materialization)?
        .ok_or(SlotError::Empty)?;
    let valence = cosmolkit_core::assign_valence_with_options_for_topology(
        &graph,
        cosmolkit_core::ValenceModel::RdkitLike,
        false,
    )
    .map_err(OperationError::Valence)?;
    blocks.topology.replace(graph);
    blocks
        .derived_cache
        .write()
        .install_valence_assignment(valence);
    parts.mark_cache_updated(DerivedState::VALENCE)?;
    parts.clear_cache(
        DerivedState::RINGS
            .union(DerivedState::RING_FAMILIES)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.prove_preserved(
        DerivedState::COORDINATES,
        PreservationProof::StableAtomCoordinates,
    )?;
    parts.apply_cip_policy()?;
    Ok(())
}
