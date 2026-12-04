//! Compile-only probes for the real operation-body/runtime module boundary.
//!
//! This module is a sibling of `runtime`, exactly like production operation
//! bodies. It is enabled only by the integration compile test.

#![allow(dead_code, unexpected_cfgs)]

#[cfg(any(
    cosmolkit_runtime_privacy_case = "sanitize_allowed",
    cosmolkit_runtime_privacy_case = "sanitize_forbidden"
))]
use crate::SanitizeAccess;
#[cfg(any(
    cosmolkit_runtime_privacy_case = "allowed",
    cosmolkit_runtime_privacy_case = "forbidden"
))]
use crate::{MultiOutputOpParts, WithHydrogensAccess};
use crate::{OpParts, OperationError};

use super::runtime::registry::{PreserveCacheNoneProbeAccess, PreserveCacheReadProbeAccess};

#[cfg(cosmolkit_runtime_privacy_case = "model_local_preconditions")]
fn model_local_preconditions() {
    // Source/input checks remain available without operation audit features.
    let _ = cosmolkit_model::BondSpec::validate;
    let _ = cosmolkit_model::Conformer2D::validate_for_atom_count;
    let _ = cosmolkit_model::Conformer3D::validate_for_atom_count;
    let _ = cosmolkit_model::TopologyBlock::try_from_parts;
}

#[cfg(cosmolkit_runtime_privacy_case = "audit_definitions")]
fn audit_definitions() {
    let _ = cosmolkit_model::TopologyBlock::validate;
    let _ = cosmolkit_model::QueryGraph::validate;
    let _ = cosmolkit_model::QueryStateRef::validate_for_topology;
    let _ = cosmolkit_model::CoordinateBlock::validate_for_atom_count;
    let _ = cosmolkit_model::TopologyMapping::validate_for_counts;
}

#[cfg(cosmolkit_runtime_privacy_case = "cip_cow_allowed")]
fn cip_cow_allowed(
    parts: &mut OpParts<'_, crate::WithCipLabelsAccess>,
) -> Result<(), OperationError> {
    let _ = parts.stage_topology_properties_cow(|topology, properties, cache| {
        let _ = cache.valid_states();
        Ok(((), Some((topology, properties))))
    })?;
    let _ = parts.stage_topology_properties_cow(|topology, mut properties, _cache| {
        properties.to_mut();
        Ok(((), Some((topology, properties))))
    })?;
    #[cfg(feature = "op-contracts")]
    parts.apply_cip_assignment_policy(
        &[],
        &[],
        cosmolkit_model::CipAssignmentCompletion::Completed,
    )?;
    #[cfg(not(feature = "op-contracts"))]
    parts.apply_cip_assignment_policy()?;
    Ok(())
}

#[cfg(cosmolkit_runtime_privacy_case = "cip_assignment_wrong_marker")]
fn cip_assignment_wrong_marker(parts: &mut OpParts<'_, PreserveCacheReadProbeAccess>) {
    #[cfg(feature = "op-contracts")]
    let _ = parts.apply_cip_assignment_policy(
        &[],
        &[],
        cosmolkit_model::CipAssignmentCompletion::Completed,
    );
    #[cfg(not(feature = "op-contracts"))]
    let _ = parts.apply_cip_assignment_policy();
}

#[cfg(cosmolkit_runtime_privacy_case = "cip_assignment_runtime_private")]
fn cip_assignment_runtime_private(parts: &mut OpParts<'_, crate::WithCipLabelsAccess>) {
    #[cfg(feature = "op-contracts")]
    let _ = parts.validate_cip_assignment_runtime(
        &[],
        &[],
        cosmolkit_model::CipAssignmentCompletion::Completed,
    );
    #[cfg(not(feature = "op-contracts"))]
    let _ = parts.validate_cip_assignment_runtime();
}

#[cfg(cosmolkit_runtime_privacy_case = "cip_cow_missing_writes")]
fn cip_cow_missing_writes(parts: &mut OpParts<'_, PreserveCacheReadProbeAccess>) {
    let _ = parts.stage_topology_properties_cow(|topology, properties, _cache| {
        Ok(((), Some((topology, properties))))
    });
}

#[cfg(cosmolkit_runtime_privacy_case = "cip_cow_runtime_private")]
fn cip_cow_runtime_private(parts: &mut OpParts<'_, crate::WithCipLabelsAccess>) {
    let _ = parts.stage_topology_properties_cow_runtime(|topology, properties, _cache| {
        Ok(((), Some((topology, properties))))
    });
}

#[cfg(cosmolkit_runtime_privacy_case = "cip_cow_borrow_escape")]
fn cip_cow_borrow_escape(parts: &mut OpParts<'_, crate::WithCipLabelsAccess>) {
    let _ = parts.stage_topology_properties_cow(|topology, properties, _cache| {
        let std::borrow::Cow::Borrowed(value) = topology else {
            unreachable!()
        };
        Ok((value, Some((std::borrow::Cow::Borrowed(value), properties))))
    });
}

#[cfg(cosmolkit_runtime_privacy_case = "atom_code_cow_allowed")]
fn atom_code_cow_allowed(
    parts: &mut OpParts<'_, crate::WithAtomPairAtomCodeAccess>,
) -> Result<(), OperationError> {
    let _ = parts.stage_topology_properties(|topology, properties, cache| {
        let _ = (
            topology.atoms.len(),
            properties.prop("user"),
            cache.valid_states(),
        );
        Ok(((), None))
    })?;
    Ok(())
}

#[cfg(cosmolkit_runtime_privacy_case = "atom_code_cow_missing_writes")]
fn atom_code_cow_missing_writes(parts: &mut OpParts<'_, PreserveCacheReadProbeAccess>) {
    let _ = parts.stage_topology_properties(|_topology, _properties, _cache| Ok(((), None)));
}

#[cfg(cosmolkit_runtime_privacy_case = "atom_code_cow_runtime_private")]
fn atom_code_cow_runtime_private(parts: &mut OpParts<'_, crate::WithAtomPairAtomCodeAccess>) {
    let _ =
        parts.stage_topology_properties_runtime(|_topology, _properties, _cache| Ok(((), None)));
}

#[cfg(cosmolkit_runtime_privacy_case = "atom_code_cow_borrow_escape")]
fn atom_code_cow_borrow_escape(parts: &mut OpParts<'_, crate::WithAtomPairAtomCodeAccess>) {
    let _ = parts.stage_topology_properties(|topology, _properties, _cache| {
        let std::borrow::Cow::Borrowed(topology) = topology else {
            unreachable!()
        };
        Ok((topology, None))
    });
}

// Complete the compile-only lazy operation declared in the probe registry.
// An empty detached stream exercises the generated emitter without chemistry.
pub(crate) fn lazy_output_probe_impl(
    parts: &mut crate::MultiOutputOpParts<'_, super::LazyOutputProbeAccess>,
) -> Result<(), OperationError> {
    let _ = parts.topology()?;
    let _ = parts.properties()?;
    parts.emit_lazy(std::iter::empty())
}

pub(crate) fn preserve_cache_read_probe_impl(
    parts: &mut OpParts<'_, PreserveCacheReadProbeAccess>,
) -> Result<(), OperationError> {
    let _ = parts.derived_cache()?.valid_states();
    let coordinates = parts.checkout_coordinates()?;
    parts.install_coordinates(coordinates)?;
    parts.prove_preserved(
        crate::DerivedState::RINGS,
        crate::PreservationProof::CoordinateOnly,
    )?;
    parts.apply_cip_policy()
}

pub(crate) fn preserve_cache_none_probe_impl(
    parts: &mut OpParts<'_, PreserveCacheNoneProbeAccess>,
) -> Result<(), OperationError> {
    let coordinates = parts.checkout_coordinates()?;
    parts.install_coordinates(coordinates)?;
    parts.prove_preserved(
        crate::DerivedState::RINGS,
        crate::PreservationProof::CoordinateOnly,
    )?;
    parts.apply_cip_policy()
}

#[cfg(cosmolkit_runtime_privacy_case = "preserve_forbidden")]
fn preserve_read_grants_no_mutation(parts: &mut OpParts<'_, PreserveCacheReadProbeAccess>) {
    let _ = parts.transform_mapped_blocks(|_, _, _| unreachable!());
    let _ = parts.checkout_derived_cache();
    let _ = parts.install_derived_cache(crate::molecule::DerivedCacheBlock::default());
    let _ = parts.clear_cache(crate::DerivedState::RINGS);
    let _ = parts.mark_cache_updated(crate::DerivedState::RINGS);
    let _ = parts.read_derived_cache_runtime();
    let _ = parts.checkout_derived_cache_runtime();
    let _ = parts.prove_preserved_runtime(
        crate::DerivedState::RINGS,
        crate::PreservationProof::CoordinateOnly,
    );
}

#[cfg(cosmolkit_runtime_privacy_case = "preserve_no_read")]
fn preservation_does_not_grant_cache_read(parts: &OpParts<'_, PreserveCacheNoneProbeAccess>) {
    let _ = parts.derived_cache();
}

#[cfg(cosmolkit_runtime_privacy_case = "preserve_immutable")]
fn cache_borrow_is_not_mutable(
    parts: &OpParts<'_, PreserveCacheReadProbeAccess>,
) -> Result<(), OperationError> {
    parts
        .derived_cache()?
        .mark_valid(crate::DerivedState::RINGS);
    Ok(())
}

#[cfg(cosmolkit_runtime_privacy_case = "pending_allowed")]
#[cosmolkit_macros::mol_op_body(potential_stereo, context)]
fn pending_result_body() -> Result<
    crate::PotentialStereoResult<crate::PendingMolecule<super::PotentialStereoAccess>>,
    OperationError,
> {
    Ok(crate::PotentialStereoResult {
        stereo: Vec::new(),
        atom_ranks: Vec::new(),
        ring_relations: Vec::new(),
        cleaned_molecule: Some(context.pending_molecule()?),
    })
}

#[cfg(cosmolkit_runtime_privacy_case = "pending_forbidden")]
fn unregistered_pending_capability_is_hidden(parts: &mut OpParts<'_, crate::WithHydrogensAccess>) {
    let _ = parts.pending_molecule();
}

#[cfg(cosmolkit_runtime_privacy_case = "pending_forbidden")]
fn pending_runtime_lifecycle_is_hidden(mut parts: OpParts<'_, super::PotentialStereoAccess>) {
    let _ = parts.pending_molecule_runtime();
    let _ = parts.ensure_unsealed_runtime();
    let _ = parts.finish_result(crate::PotentialStereoResult::<
        crate::PendingMolecule<super::PotentialStereoAccess>,
    > {
        stereo: Vec::new(),
        atom_ranks: Vec::new(),
        ring_relations: Vec::new(),
        cleaned_molecule: None,
    });
}

#[cfg(cosmolkit_runtime_privacy_case = "pending_forbidden")]
fn pending_is_not_a_molecule(pending: crate::PendingMolecule<super::PotentialStereoAccess>) {
    let _ = &pending.identity;
    let _ = &pending.topology;
    let _ = &pending.coordinates;
    let _ = &pending.properties;
    let _ = &pending.derived_cache;
    let _ = pending.clone();
    let _ = pending.num_atoms();
    let _: crate::Molecule = pending;
}

#[cfg(cosmolkit_runtime_privacy_case = "pending_finalizer")]
fn finalizer_cannot_be_constructed() {
    let _ = crate::ResultFinalizer::<super::PotentialStereoAccess> {
        parts: None,
        operation: "forged",
    };
}

#[cfg(cosmolkit_runtime_privacy_case = "pending_wrong_marker")]
fn pending_marker_cannot_be_changed(
    pending: crate::PendingMolecule<super::PotentialStereoAccess>,
) -> crate::PendingMolecule<crate::WithHydrogensAccess> {
    pending
}

#[cfg(cosmolkit_runtime_privacy_case = "pending_reuse")]
fn pending_cannot_be_used_twice(pending: crate::PendingMolecule<super::PotentialStereoAccess>) {
    let first = Some(pending);
    let second = Some(pending);
    drop((first, second));
}

#[cfg(cosmolkit_runtime_privacy_case = "allowed")]
fn declaration_generated_capabilities_are_visible(
    parts: &mut OpParts<'_, WithHydrogensAccess>,
) -> Result<(), OperationError> {
    parts.transform_mapped_blocks(|t, c, p| {
        Ok((
            t.clone(),
            c.clone(),
            p.clone(),
            cosmolkit_model::TopologyMapping::identity(t.atoms.len(), t.bonds.len()),
        ))
    })?;
    let topology = parts.checkout_topology()?;
    parts.install_topology(topology)?;
    let coordinates = parts.checkout_coordinates()?;
    parts.install_coordinates(coordinates)?;
    let properties = parts.checkout_properties()?;
    parts.install_properties(properties)?;
    let cache = parts.checkout_derived_cache()?;
    parts.install_derived_cache(cache)?;
    parts.record_topology_mapping(cosmolkit_model::TopologyMapping::identity(0, 0))?;
    parts.apply_runtime_remap()?;
    parts.clear_cache(crate::DerivedState::RINGS)?;
    parts.apply_cip_policy()
}

#[cfg(cosmolkit_runtime_privacy_case = "forbidden")]
fn unauthorized_generated_method_is_hidden(parts: &OpParts<'_, WithHydrogensAccess>) {
    let _ = parts.properties();
}

#[cfg(cosmolkit_runtime_privacy_case = "forbidden")]
fn unrestricted_single_output_primitives_are_hidden(parts: &mut OpParts<'_, WithHydrogensAccess>) {
    let _ = parts.transform_mapped_blocks_runtime(|_, _, _| unreachable!());
    let _ = parts.read_properties_runtime();
    let _ = parts.checkout_topology_runtime();
    let _ = parts.checkout_coordinates_runtime();
    let _ = parts.checkout_properties_runtime();
    let _ = parts.checkout_derived_cache_runtime();
    let _ = OpParts::<WithHydrogensAccess>::install_topology_runtime;
    let _ = OpParts::<WithHydrogensAccess>::install_coordinates_runtime;
    let _ = OpParts::<WithHydrogensAccess>::install_properties_runtime;
    let _ = OpParts::<WithHydrogensAccess>::install_derived_cache_runtime;
}

#[cfg(cosmolkit_runtime_privacy_case = "forbidden")]
fn unrestricted_multiple_output_primitives_are_hidden(
    parts: &mut MultiOutputOpParts<'_, WithHydrogensAccess>,
) {
    let _ = parts.source_topology_runtime();
    let _ = parts.source_coordinates_runtime();
    let _ = parts.source_properties_runtime();
    let _ = MultiOutputOpParts::<WithHydrogensAccess>::emit_all_runtime;
}

#[cfg(cosmolkit_runtime_privacy_case = "forbidden")]
fn runtime_fields_are_hidden(parts: &OpParts<'_, WithHydrogensAccess>) {
    let _ = &parts.spec;
    let _ = &parts.source;
    let _ = &parts.topology;
    let _ = &parts.coordinates;
    let _ = &parts.properties;
    let _ = &parts.derived_cache;
    let _ = &parts.in_place_target;
}

#[cfg(cosmolkit_runtime_privacy_case = "forbidden")]
fn wrapper_owned_lifecycle_is_hidden() {
    let _ = OpParts::<WithHydrogensAccess>::new;
    let _ = OpParts::<WithHydrogensAccess>::new_in_place;
    let _ = OpParts::<WithHydrogensAccess>::finish;
    let _ = OpParts::<WithHydrogensAccess>::abort_in_place;
    let _ = OpParts::<WithHydrogensAccess>::finish_in_place;
    let _ = MultiOutputOpParts::<WithHydrogensAccess>::new;
    let _ = MultiOutputOpParts::<WithHydrogensAccess>::finish;
}

#[cfg(cosmolkit_runtime_privacy_case = "sanitize_allowed")]
fn sanitize_declaration_generated_capabilities_are_visible(
    parts: &mut OpParts<'_, SanitizeAccess>,
) -> Result<(), OperationError> {
    let topology = parts.checkout_topology()?;
    parts.install_topology(topology)?;
    parts.clear_cache(
        crate::DerivedState::RINGS
            .union(crate::DerivedState::RING_FAMILIES)
            .union(crate::DerivedState::VALENCE)
            .union(crate::DerivedState::AROMATICITY)
            .union(crate::DerivedState::STEREO)
            .union(crate::DerivedState::DRAWING)
            .union(crate::DerivedState::FINGERPRINT),
    )?;
    parts.prove_preserved(
        crate::DerivedState::COORDINATES,
        crate::PreservationProof::SanitizeTopologyState,
    )?;
    parts.apply_cip_policy()
}

#[cfg(cosmolkit_runtime_privacy_case = "sanitize_forbidden")]
fn sanitize_unauthorized_generated_methods_are_hidden(parts: &mut OpParts<'_, SanitizeAccess>) {
    let _ = parts.topology();
    let _ = parts.coordinates();
    let _ = parts.properties();
    let _ = parts.derived_cache();
    let _ = parts.checkout_coordinates();
    let _ = parts.install_coordinates(cosmolkit_model::CoordinateBlock::default());
}

#[cfg(cosmolkit_runtime_privacy_case = "sanitize_forbidden")]
fn sanitize_unrestricted_runtime_and_lifecycle_are_hidden(parts: &mut OpParts<'_, SanitizeAccess>) {
    let _ = parts.read_topology_runtime();
    let _ = parts.read_properties_runtime();
    let _ = parts.checkout_topology_runtime();
    let _ = parts.install_topology_runtime(cosmolkit_model::TopologyBlock::default());
    let _ = &parts.spec;
    let _ = &parts.source;
    let _ = &parts.topology;
    let _ = &parts.coordinates;
    let _ = &parts.properties;
    let _ = &parts.derived_cache;
    let _ = &parts.in_place_target;
    let _ = OpParts::<SanitizeAccess>::new;
    let _ = OpParts::<SanitizeAccess>::new_in_place;
    let _ = OpParts::<SanitizeAccess>::finish;
    let _ = OpParts::<SanitizeAccess>::abort_in_place;
    let _ = OpParts::<SanitizeAccess>::finish_in_place;
}

#[cfg(cosmolkit_runtime_privacy_case = "scoped_cow_allowed")]
fn scoped_cow_allowed(
    parts: &mut OpParts<'_, super::WithAtomReplacedAccess>,
) -> Result<(), OperationError> {
    parts.edit_topology(|_| Ok(()), |_, ()| Ok(()))
}

#[cfg(cosmolkit_runtime_privacy_case = "scoped_cow_forbidden")]
fn scoped_cow_forbidden(parts: &mut OpParts<'_, PreserveCacheNoneProbeAccess>) {
    let _ = parts.edit_topology(|_| Ok(()), |_, ()| Ok(()));
    let _ = parts.edit_topology_runtime(|_| Ok(()), |_, ()| Ok(()));
    let _ = parts.edit_topology_and_cache_runtime(|_, _, _| ());
    let _ = crate::ops::RuntimeWritePermit(());
}

#[cfg(cosmolkit_runtime_privacy_case = "scoped_cow_narrow")]
fn scoped_cow_narrow(parts: &mut OpParts<'_, super::WithAtomReplacedAccess>) {
    let _ = parts.edit_topology_and_cache(|_, _, _| ());
    let _ = parts.checkout_coordinates();
    let _ = parts.checkout_properties();
    let _ = parts.edit_mapped_blocks(|_, _, _| Ok(()), |_, _, _, ()| unreachable!());
}
