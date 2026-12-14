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
    let mut blocks = parts.blocks()?;
    let _ = blocks.topology.read();
    let _ = blocks.properties.write();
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

#[cfg(cosmolkit_runtime_privacy_case = "cip_cow_borrow_escape")]
fn cip_cow_borrow_escape(
    parts: &mut OpParts<'_, crate::WithCipLabelsAccess>,
) -> &'static mut cosmolkit_model::MoleculeProperties {
    parts.blocks().unwrap().properties.write()
}

#[cfg(cosmolkit_runtime_privacy_case = "atom_code_cow_allowed")]
fn atom_code_cow_allowed(
    parts: &mut OpParts<'_, crate::WithAtomPairAtomCodeAccess>,
) -> Result<(), OperationError> {
    let _ = parts.blocks()?.topology.read();
    Ok(())
}

#[cfg(cosmolkit_runtime_privacy_case = "atom_code_cow_borrow_escape")]
fn atom_code_cow_borrow_escape(
    parts: &mut OpParts<'_, crate::WithAtomPairAtomCodeAccess>,
) -> &'static cosmolkit_model::TopologyBlock {
    parts.blocks().unwrap().topology.read()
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
    let _ = parts.blocks()?.coordinates.write();
    parts.prove_preserved(
        crate::DerivedState::RINGS,
        crate::PreservationProof::CoordinateOnly,
    )?;
    parts.apply_cip_policy()
}

pub(crate) fn preserve_cache_none_probe_impl(
    parts: &mut OpParts<'_, PreserveCacheNoneProbeAccess>,
) -> Result<(), OperationError> {
    let _ = parts.blocks()?.coordinates.write();
    parts.prove_preserved(
        crate::DerivedState::RINGS,
        crate::PreservationProof::CoordinateOnly,
    )?;
    parts.apply_cip_policy()
}

#[cfg(cosmolkit_runtime_privacy_case = "preserve_forbidden")]
fn preserve_read_grants_no_mutation(parts: &mut OpParts<'_, PreserveCacheReadProbeAccess>) {
    let _ = parts.blocks().unwrap().derived_cache.write();
    parts
        .blocks()
        .unwrap()
        .derived_cache
        .replace(Default::default());
    let _ = parts.clear_cache(crate::DerivedState::RINGS);
    let _ = parts.mark_cache_updated(crate::DerivedState::RINGS);
    let _ = parts.read_derived_cache_runtime();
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
    let mut blocks = parts.blocks()?;
    let _ = blocks.topology.write();
    blocks.coordinates.replace(Default::default());
    let _ = blocks.properties.read();
    let _ = blocks.derived_cache.write();
    parts.record_topology_mapping(cosmolkit_model::TopologyMapping::identity(0, 0))?;

    parts.clear_cache(crate::DerivedState::RINGS)?;
    parts.apply_cip_policy()
}

#[cfg(cosmolkit_runtime_privacy_case = "forbidden")]
fn unauthorized_generated_method_is_hidden(parts: &OpParts<'_, WithHydrogensAccess>) {
    let _ = parts.properties();
}

#[cfg(cosmolkit_runtime_privacy_case = "forbidden")]
fn unrestricted_single_output_primitives_are_hidden(parts: &mut OpParts<'_, WithHydrogensAccess>) {
    let _ = parts.blocks_runtime();
    let _ = parts.read_properties_runtime();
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
}

#[cfg(cosmolkit_runtime_privacy_case = "forbidden")]
fn wrapper_owned_lifecycle_is_hidden() {
    let _ = OpParts::<WithHydrogensAccess>::new;
    let _ = OpParts::<WithHydrogensAccess>::from_owned;
    let _ = OpParts::<WithHydrogensAccess>::finish;
    let _ = MultiOutputOpParts::<WithHydrogensAccess>::new;
    let _ = MultiOutputOpParts::<WithHydrogensAccess>::finish;
}

#[cfg(cosmolkit_runtime_privacy_case = "sanitize_allowed")]
fn sanitize_declaration_generated_capabilities_are_visible(
    parts: &mut OpParts<'_, SanitizeAccess>,
) -> Result<(), OperationError> {
    let _ = parts.blocks()?.topology.write();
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
}

#[cfg(cosmolkit_runtime_privacy_case = "sanitize_forbidden")]
fn sanitize_unrestricted_runtime_and_lifecycle_are_hidden(parts: &mut OpParts<'_, SanitizeAccess>) {
    let _ = parts.read_topology_runtime();
    let _ = parts.read_properties_runtime();
    let _ = &parts.spec;
    let _ = &parts.source;
    let _ = &parts.topology;
    let _ = &parts.coordinates;
    let _ = &parts.properties;
    let _ = &parts.derived_cache;
    let _ = OpParts::<SanitizeAccess>::new;
    let _ = OpParts::<SanitizeAccess>::from_owned;
    let _ = OpParts::<SanitizeAccess>::finish;
}

#[cfg(cosmolkit_runtime_privacy_case = "scoped_cow_allowed")]
fn scoped_cow_allowed(
    parts: &mut OpParts<'_, super::WithAtomReplacedAccess>,
) -> Result<(), OperationError> {
    let _ = parts.blocks()?.topology.write();
    Ok(())
}

#[cfg(cosmolkit_runtime_privacy_case = "scoped_cow_forbidden")]
fn scoped_cow_forbidden(parts: &mut OpParts<'_, PreserveCacheNoneProbeAccess>) {
    let _ = parts.blocks().unwrap().topology.write();
    let _ = parts.blocks_runtime();
    let _ = crate::ops::RuntimeWritePermit(());
}

#[cfg(cosmolkit_runtime_privacy_case = "scoped_cow_narrow")]
fn scoped_cow_narrow(parts: &mut OpParts<'_, super::WithAtomReplacedAccess>) {
    let mut blocks = parts.blocks().unwrap();
    let _ = blocks.coordinates.write();
    blocks.properties.replace(Default::default());
}
