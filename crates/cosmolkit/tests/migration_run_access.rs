#![cfg(not(feature = "cap-hydrogens"))]

use cosmolkit_macros::{mol_op_body, molecule_ops};
use cosmolkit_model::{CoordinateBlock, MoleculeProperties, TopologyBlock};

pub use cosmolkit::ops::{
    CipStatePolicy, DerivedEffects, DerivedState, MappingRequirement, OperationInvariantEntry,
    ParityMatrixEntry, ParityPolicy, SemanticPreconditionSet, SupportMatrixEntry,
};
pub use cosmolkit::{
    BlockAccess, BlockSet, FeatureSpec, FunctionStatus, MoleculeOpKind, MoleculeOpOutput,
    MoleculeOpSpec, OperationDomain, OperationError, UnsupportedFeatureError,
};

mod ops {
    pub use crate::{
        BlockAccess, BlockSet, CipStatePolicy, DerivedEffects, DerivedState, FunctionStatus,
        MappingRequirement, MoleculeOpKind, MoleculeOpOutput, MoleculeOpSpec, OperationDomain,
        OperationError, OperationInvariantEntry, ParityMatrixEntry, ParityPolicy,
        SemanticPreconditionSet, SupportMatrixEntry, UnsupportedFeatureError,
    };
}

mod strict {
    pub(crate) const RUNTIME_INVARIANTS_ENABLED: bool = cfg!(feature = "runtime-invariants");
    pub(crate) const OPERATION_CONTRACTS_ENABLED: bool = cfg!(feature = "op-contracts");
}

#[path = "support/minimal_runtime_molecule.rs"]
mod molecule;

pub use molecule::Molecule;

#[path = "../src/ops/context.rs"]
mod context;
#[path = "../src/ops/multiple.rs"]
mod multiple;
pub(crate) use context::{
    BlockWrite, OpParts, OperationBlocks, PendingMolecule, PendingResult, PreservationProof,
    ResultFinalizer,
};

pub const SYNTHETIC_FEATURE: FeatureSpec = FeatureSpec {
    name: "synthetic-runtime-access",
    category: "internal-test",

    docs: "Compile-only operation projection used by RUN-access tests.",
};

#[mol_op_body(synthetic_access, parts)]
fn synthetic_access_impl() -> Result<(), OperationError> {
    let _ = parts.topology()?;
    let _ = parts.blocks()?.coordinates.write();
    parts.apply_cip_policy()
}

molecule_ops! {
    op synthetic_access {
        method: synthetic_access,
        impl_fn: crate::synthetic_access_impl,
        domain: coordinate,
        kind: weak,
        access: { read: [topology], write: [coordinates] },
        derived_effects: {
            recompute: [], preserve: [], invalidate: [], operation_defined: [],
        },
        cip_state: preserve,
        semantic_preconditions: [],
        requires_mapping: none,
        feature: crate::SYNTHETIC_FEATURE,
        parity: not_applicable,
        io_roundtrip: false,
        invariant_profile: "run-access-synthetic",
    }
}

#[test]
fn generated_marker_spec_matrices_and_wrapper_compile_at_the_runtime_callsite() {
    assert_eq!(SyntheticAccessAccess::__COSMOLKIT_BODY_CLASS, 0);
    assert_eq!(SyntheticAccessAccess::__COSMOLKIT_ACCESS_READ, 1);
    assert_eq!(SyntheticAccessAccess::__COSMOLKIT_ACCESS_WRITE, 2);
    assert_eq!(SYNTHETIC_ACCESS_SPEC.access.read().bits(), 1);
    assert_eq!(SYNTHETIC_ACCESS_SPEC.access.write().bits(), 2);
    assert_eq!(MOLECULE_OPS, &[&SYNTHETIC_ACCESS_SPEC]);
    assert_eq!(SUPPORT_MATRIX.len(), 1);
    assert_eq!(SUPPORT_MATRIX[0].operation, Some(&SYNTHETIC_ACCESS_SPEC));
    assert_eq!(OPERATION_INVARIANT_MATRIX.len(), 1);
    assert_eq!(
        OPERATION_INVARIANT_MATRIX[0],
        OperationInvariantEntry::for_operation(&SYNTHETIC_ACCESS_SPEC, "run-access-synthetic")
    );
    assert!(PARITY_MATRIX.is_empty());

    let source = Molecule::from_parts(
        TopologyBlock::default(),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
    )
    .unwrap();
    let result = source.synthetic_access().unwrap();
    assert_eq!(result.num_atoms(), 0);
    assert_eq!(source.num_atoms(), 0);
}

#[test]
fn source_guards_enforce_private_fields_and_one_generated_capability_source() {
    let context = include_str!("../src/ops/context.rs");
    let registry = include_str!("../src/ops/registry.rs");
    let hydrogens = include_str!("../src/ops/hydrogens.rs");

    // The generic output fields carry only the projected capabilities.
    // Raw storage and the transaction must both stay private.
    for owner in ["OpParts<'a, Access>", "BlockWrite<'a, T>"] {
        let fields = context
            .split_once(&format!("pub(crate) struct {owner} {{"))
            .unwrap()
            .1
            .split_once("\n}")
            .unwrap()
            .0;
        assert!(!fields.contains("pub"), "exposed storage in {owner}");
    }
    for forbidden in [
        "pub struct OpParts",
        "pub(crate) spec:",
        "pub(crate) source:",
        "pub(crate) fn read_topology_runtime",
        "pub(crate) fn blocks_runtime",
        "pub fn working",
        "pub(crate) fn working",
    ] {
        assert!(
            !context.contains(forbidden),
            "found forbidden source: {forbidden}"
        );
    }

    assert_eq!(registry.matches("molecule_ops!").count(), 1);
    assert!(!registry.contains("pub(crate) struct WithHydrogensAccess"));
    assert!(!registry.contains("pub(crate) struct WithoutHydrogensAccess"));
    assert!(!registry.contains("const WITH_HYDROGENS_SPEC: MoleculeOpSpec ="));
    assert!(!registry.contains("const WITHOUT_HYDROGENS_SPEC: MoleculeOpSpec ="));
    assert!(!hydrogens.contains("impl Molecule"));
    assert!(!context.contains("cosmolkit_core"));

    // The declaration macro is the only capability table. Runtime source has
    // no marker-specific grant list that can drift from registry access.
    assert!(!context.contains("impl_all_block_write_access"));
    assert!(!context.contains("WithHydrogensAccess"));
    assert!(!context.contains("WithoutHydrogensAccess"));
}
