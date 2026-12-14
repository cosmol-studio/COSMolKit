//! Coordinate-only operation adapters over the sole detached alignment owner.
use crate::{
    AlignmentParameters, AlignmentResult, ConformerAlignmentParameters, ConformerAlignmentReport,
    DerivedState, Molecule, OperationError, PreservationProof,
};
use cosmolkit_macros::mol_op_body;

#[mol_op_body(with_alignment_to, parts)]
pub(crate) fn with_alignment_to_impl(
    reference: &Molecule,
    params: &AlignmentParameters,
) -> Result<AlignmentResult, OperationError> {
    let mut blocks = parts.blocks()?;
    let result = crate::alignment::alignment_transform_candidate(
        blocks.topology,
        blocks.coordinates.read(),
        blocks.derived_cache.read(),
        reference,
        params,
    )
    .map_err(OperationError::Alignment)?;
    let coordinates = blocks.coordinates.write();
    cosmolkit_alignment::apply_alignment(coordinates, params.probe_conformer_id, &result)
        .map_err(OperationError::Alignment)?;
    coordinates.complete_coordinate_dimension();
    parts.clear_cache(DerivedState::DRAWING)?;
    parts.prove_preserved(
        DerivedState::RINGS
            .union(DerivedState::RING_FAMILIES)
            .union(DerivedState::VALENCE)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::FINGERPRINT),
        PreservationProof::CoordinateOnly,
    )?;
    parts.apply_cip_policy()?;
    Ok(result)
}

#[mol_op_body(with_aligned_conformers, parts)]
pub(crate) fn with_aligned_conformers_impl(
    params: &ConformerAlignmentParameters,
) -> Result<ConformerAlignmentReport, OperationError> {
    let atom_count = parts.topology()?.atoms.len();
    let mut blocks = parts.blocks()?;
    let coordinates = blocks.coordinates.write();
    let rmsds = cosmolkit_alignment::align_conformers(coordinates, atom_count, params)
        .map_err(OperationError::Alignment)?;
    coordinates.complete_coordinate_dimension();
    parts.clear_cache(DerivedState::DRAWING)?;
    parts.prove_preserved(
        DerivedState::RINGS
            .union(DerivedState::RING_FAMILIES)
            .union(DerivedState::VALENCE)
            .union(DerivedState::AROMATICITY)
            .union(DerivedState::STEREO)
            .union(DerivedState::COORDINATES)
            .union(DerivedState::FINGERPRINT),
        PreservationProof::CoordinateOnly,
    )?;
    parts.apply_cip_policy()?;
    Ok(ConformerAlignmentReport { rmsds })
}
