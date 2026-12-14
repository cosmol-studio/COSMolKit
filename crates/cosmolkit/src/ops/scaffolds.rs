//! Thin generated scaffold transactions; all chemistry is in cosmolkit-core.
use super::OperationError;
use crate::DerivedState;
use cosmolkit_macros::mol_op_body;

#[mol_op_body(murcko_scaffold, parts)]
pub(crate) fn murcko_scaffold_impl() -> Result<(), OperationError> {
    let mut blocks = parts.blocks()?;
    let topology = std::mem::take(blocks.topology.write());
    let coordinates = std::mem::take(blocks.coordinates.write());
    let properties = std::mem::take(blocks.properties.write());
    let cache = blocks.derived_cache.write();
    let result = cosmolkit_core::murcko_scaffold(
        topology,
        coordinates,
        properties,
        cache.valid_ring_info(),
        cache.valence_assignment(),
    )
    .map_err(OperationError::Scaffold)?;
    cache.install_valence_assignment(result.valence.expect("complete MolHash finalization"));
    if let Some(rings) = result.rings {
        cache.install_ring_info(rings);
    }

    parts.mark_cache_updated(DerivedState::VALENCE.union(DerivedState::RINGS))?;
    parts.blocks()?.topology.replace(result.topology);
    parts.blocks()?.coordinates.replace(result.coordinates);
    parts
        .blocks()?
        .coordinates
        .write()
        .complete_coordinate_dimension();
    parts.blocks()?.properties.replace(result.properties);
    parts.record_topology_mapping(result.mapping)?;

    parts.clear_cache(
        DerivedState::RING_FAMILIES
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.apply_cip_policy()
}

#[mol_op_body(net_scaffold, parts)]
pub(crate) fn net_scaffold_impl() -> Result<(), OperationError> {
    let mut blocks = parts.blocks()?;
    let topology = std::mem::take(blocks.topology.write());
    let coordinates = std::mem::take(blocks.coordinates.write());
    let properties = std::mem::take(blocks.properties.write());
    let cache = blocks.derived_cache.write();
    let result = cosmolkit_core::net_scaffold(
        topology,
        coordinates,
        properties,
        cache.valid_ring_info(),
        cache.valence_assignment(),
    )
    .map_err(OperationError::Scaffold)?;
    cache.install_valence_assignment(result.valence.expect("complete MolHash finalization"));
    if let Some(rings) = result.rings {
        cache.install_ring_info(rings);
    }

    parts.mark_cache_updated(DerivedState::VALENCE.union(DerivedState::RINGS))?;
    parts.blocks()?.topology.replace(result.topology);
    parts.blocks()?.coordinates.replace(result.coordinates);
    parts
        .blocks()?
        .coordinates
        .write()
        .complete_coordinate_dimension();
    parts.blocks()?.properties.replace(result.properties);
    parts.record_topology_mapping(result.mapping)?;

    parts.clear_cache(
        DerivedState::RING_FAMILIES
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.apply_cip_policy()
}

#[mol_op_body(murcko_decompose, parts)]
pub(crate) fn murcko_decompose_impl() -> Result<(), OperationError> {
    let mut blocks = parts.blocks()?;
    let topology = std::mem::take(blocks.topology.write());
    let coordinates = std::mem::take(blocks.coordinates.write());
    let properties = std::mem::take(blocks.properties.write());
    let cache = blocks.derived_cache.read();
    let result = cosmolkit_core::murcko_decompose(
        topology,
        coordinates,
        properties,
        cache.valid_ring_info(),
    )
    .map_err(OperationError::Scaffold)?;

    parts.blocks()?.topology.replace(result.topology);
    parts.blocks()?.coordinates.replace(result.coordinates);
    parts
        .blocks()?
        .coordinates
        .write()
        .complete_coordinate_dimension();
    parts.blocks()?.properties.replace(result.properties);
    parts.record_topology_mapping(result.mapping)?;

    parts.clear_cache(
        DerivedState::VALENCE
            .union(DerivedState::RINGS)
            .union(DerivedState::RING_FAMILIES)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::DRAWING)
            .union(DerivedState::FINGERPRINT),
    )?;
    parts.apply_cip_policy()
}
