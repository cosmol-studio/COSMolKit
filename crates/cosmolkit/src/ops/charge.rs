//! Registered whole-molecule charge edits. The detached algorithm returns
//! the actual source cache rows even when a strict atom update fails.
use cosmolkit_macros::mol_op_body;

use crate::{DerivedState, OperationError, PreservationProof, UnchargerParams};

// Both declarations grant the same block access, but have distinct generated
// capability types. Keep the installation and error ordering identical.
macro_rules! apply_charge_policy {
    ($parts:ident, $policy:path $(, $params:expr)?) => {{
        let (result, has_valence) = $parts.edit_topology_and_cache(|topology, coordinates, cache| {
            let mut valence = cache.take_charge_input_valence();
            let result = $policy(
                topology,
                coordinates,
                cache.valid_ring_info(),
                &mut valence,
                $($params,)?
            );
            let has_valence = valence.is_some();
            if let Some(rows) = valence {
                cache.install_valence_assignment(rows);
            }
            (result, has_valence)
        })?;

        if has_valence {
            $parts.mark_cache_updated(DerivedState::VALENCE)?;
        } else {
            $parts.clear_cache(DerivedState::VALENCE)?;
        }

        $parts.clear_cache(
            DerivedState::AROMATICITY
                .union(DerivedState::STEREO)
                .union(DerivedState::DRAWING)
                .union(DerivedState::FINGERPRINT),
        )?;
        $parts.prove_preserved(
            DerivedState::RINGS.union(DerivedState::RING_FAMILIES),
            PreservationProof::ChargeSiteAssignment,
        )?;
        $parts.prove_preserved(
            DerivedState::COORDINATES,
            PreservationProof::StableAtomCoordinates,
        )?;
        $parts.apply_cip_policy()?;
        result.map_err(OperationError::ChargeStandardization)
    }};
}

#[mol_op_body(with_reionized_sites, parts)]
pub(crate) fn reionize_impl() -> Result<(), OperationError> {
    apply_charge_policy!(parts, cosmolkit_standardize::reionize)
}

#[mol_op_body(with_uncharged_sites, parts)]
pub(crate) fn uncharge_impl(params: &UnchargerParams) -> Result<(), OperationError> {
    apply_charge_policy!(parts, cosmolkit_standardize::uncharge, params)
}
