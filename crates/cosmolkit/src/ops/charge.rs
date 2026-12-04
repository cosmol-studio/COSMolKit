//! Charge-policy adapters using existing operation reports and block ownership.
use cosmolkit_macros::mol_op_body;

use crate::{
    ChargePolicyError, DerivedState, Molecule, OperationError, PreservationProof, UnchargerParams,
};

impl Molecule {
    /// Apply built-in charge corrections and competitive reionization to a copy.
    pub fn with_reionized_sites(&self) -> Result<Molecule, OperationError> {
        let (molecule, outcome) = self.reionized_sites_report()?;
        outcome
            .map(|()| molecule)
            .map_err(OperationError::ChargeStandardization)
    }

    /// Reionize in place, retaining the source state reached before a chemistry error.
    pub fn reionize_(&mut self) -> Result<(), OperationError> {
        self.reionize_report_()?
            .map_err(OperationError::ChargeStandardization)
    }

    /// Return a copy with eligible charges removed using the default policy.
    pub fn with_uncharged_sites(&self) -> Result<Molecule, OperationError> {
        self.with_uncharged_sites_with_params(&UnchargerParams::default())
    }

    /// Return a copy with eligible charges removed using the supplied policy.
    pub fn with_uncharged_sites_with_params(
        &self,
        params: &UnchargerParams,
    ) -> Result<Molecule, OperationError> {
        let (molecule, outcome) = self.uncharged_sites_report(params)?;
        outcome
            .map(|()| molecule)
            .map_err(OperationError::ChargeStandardization)
    }

    /// Remove eligible charges in place using the default policy.
    pub fn uncharge_(&mut self) -> Result<(), OperationError> {
        self.uncharge_with_params_(&UnchargerParams::default())
    }

    /// Remove eligible charges in place, retaining the reached source state on error.
    pub fn uncharge_with_params_(
        &mut self,
        params: &UnchargerParams,
    ) -> Result<(), OperationError> {
        self.uncharge_report_(params)?
            .map_err(OperationError::ChargeStandardization)
    }
}

// The report separates a source algorithm failure from a runtime contract failure.
// Complete blocks and their effects are finalized by the existing generated wrapper;
// the public facade then propagates the original chemistry error. No domain code
// obtains transaction creation, finish, or abort authority.
macro_rules! apply_charge_policy {
    ($parts:ident, $policy:path $(, $params:expr)?) => {{
        let mut topology = $parts.checkout_topology()?;
        let mut cache = match $parts.checkout_derived_cache() {
            Ok(cache) => cache,
            Err(error) => {
                $parts.install_topology(topology)?;
                return Err(error);
            }
        };
        let coordinates = match $parts.coordinates() {
            Ok(coordinates) => coordinates,
            Err(error) => {
                $parts.install_topology(topology)?;
                $parts.install_derived_cache(cache)?;
                return Err(error);
            }
        };
        let mut valence = cache.take_charge_input_valence();
        let outcome = $policy(
            &mut topology,
            coordinates,
            cache.valid_ring_info(),
            &mut valence,
            $($params,)?
        );
        let has_valence = valence.is_some();
        if let Some(rows) = valence {
            cache.install_valence_assignment(rows);
        }
        $parts.install_topology(topology)?;
        $parts.install_derived_cache(cache)?;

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
        Ok(outcome)
    }};
}

#[mol_op_body(with_reionized_sites, parts)]
pub(crate) fn reionize_impl() -> Result<Result<(), ChargePolicyError>, OperationError> {
    apply_charge_policy!(parts, cosmolkit_standardize::reionize)
}

#[mol_op_body(with_uncharged_sites, parts)]
pub(crate) fn uncharge_impl(
    params: &UnchargerParams,
) -> Result<Result<(), ChargePolicyError>, OperationError> {
    apply_charge_policy!(parts, cosmolkit_standardize::uncharge, params)
}
