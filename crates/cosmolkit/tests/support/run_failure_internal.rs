use std::panic::{AssertUnwindSafe, catch_unwind};

use cosmolkit_model::{
    Atom, AtomId, AtomSpec, Bond, BondId, BondOrder, BondSpec, Conformer2D, CoordinateBlock,
    Element, MoleculeProperties, SdfPropertyList, SdfPropertyListTarget, TopologyBlock,
};

use super::*;
use crate::ops::{
    BlockAccess, CipStatePolicy, DerivedEffects, DerivedState, FunctionStatus, MappingRequirement,
    MoleculeOpKind, OperationDomain, ParityPolicy, SemanticPreconditionSet,
};

struct FailureAccess;

fn no_effects() -> DerivedEffects {
    DerivedEffects::new(
        DerivedState::NONE,
        DerivedState::NONE,
        DerivedState::NONE,
        DerivedState::NONE,
    )
}

fn spec(
    method: &'static str,
    output: MoleculeOpOutput,
    access: BlockAccess,
    preconditions: SemanticPreconditionSet,
) -> &'static MoleculeOpSpec {
    Box::leak(Box::new(MoleculeOpSpec {
        method,
        impl_fn: "failure_test_impl",
        output,
        result_type: "Molecule",
        domain: OperationDomain::Topology,
        kind: MoleculeOpKind::Weak,
        access,

        derived_effects: no_effects(),
        cip_state: CipStatePolicy::Preserve,
        semantic_preconditions: preconditions,
        requires_mapping: MappingRequirement::None,
        status: FunctionStatus::Experimental,
        parity: ParityPolicy::NotApplicable,
        io_roundtrip: false,
    }))
}

fn atom(index: usize, element: Element) -> Atom {
    Atom::from_spec(AtomId::new(index), AtomSpec::new(element))
}

fn molecule() -> Molecule {
    let topology = TopologyBlock::try_from_parts(
        vec![atom(0, Element::C), atom(1, Element::N)],
        vec![Bond::from_spec(
            BondId::new(0),
            BondSpec::new(AtomId::new(0), AtomId::new(1), BondOrder::Single),
        )],
        Vec::new(),
        Vec::new(),
    )
    .unwrap();
    let coordinates = CoordinateBlock {
        conformers_2d: vec![Conformer2D::new(7, vec![[0.0, 0.0], [1.0, 0.0]])],
        ..Default::default()
    };
    let properties = MoleculeProperties::default()
        .with_name("source")
        .with_sdf_property_list(SdfPropertyList::new(
            SdfPropertyListTarget::Atom,
            "atom_rows",
            vec![
                Some(cosmolkit_model::PropertyValue::from("c")),
                Some(cosmolkit_model::PropertyValue::from("n")),
            ],
        ))
        .with_sdf_property_list(SdfPropertyList::new(
            SdfPropertyListTarget::Bond,
            "bond_rows",
            vec![Some(cosmolkit_model::PropertyValue::from("cn"))],
        ));
    Molecule::from_parts(topology, coordinates, properties).unwrap()
}

fn property_write_spec(method: &'static str) -> &'static MoleculeOpSpec {
    spec(
        method,
        MoleculeOpOutput::Single,
        BlockAccess::new(BlockSet::NONE, BlockSet::PROPERTIES),
        SemanticPreconditionSet::NONE,
    )
}

fn algorithm_error(method: &'static str) -> OperationError {
    OperationError::Algorithm {
        operation: method,
        detail: "detached body rejected input".to_owned(),
    }
}

fn stage_property_then_fail(
    parts: &mut OpParts<'_, FailureAccess>,
    method: &'static str,
) -> Result<(), OperationError> {
    let properties = std::mem::take(parts.blocks_runtime()?.properties.write())
        .with_name("staged-not-authoritative");
    parts.blocks_runtime()?.properties.replace(properties);
    Err(algorithm_error(method))
}

#[test]
fn value_body_error_preserves_the_complete_source_and_exact_error() {
    let source = molecule();
    let before = source.clone();
    let operation = property_write_spec("value-body-error");
    let mut parts = OpParts::<FailureAccess>::new(&source, operation).unwrap();
    let error = stage_property_then_fail(&mut parts, operation.method).unwrap_err();
    assert_eq!(error, algorithm_error("value-body-error"));
    drop(parts);
    assert_eq!(source, before);
    assert_eq!(
        source.properties().name().map(|value| value.as_bytes()),
        Some(b"source".as_slice())
    );
}

#[test]
fn value_body_panic_propagates_and_preserves_the_complete_source() {
    let source = molecule();
    let before = source.clone();
    let result = catch_unwind(AssertUnwindSafe(|| {
        let mut parts =
            OpParts::<FailureAccess>::new(&source, property_write_spec("value-panic")).unwrap();
        let properties = std::mem::take(parts.blocks_runtime().unwrap().properties.write())
            .with_name("staged-before-panic");
        parts
            .blocks_runtime()
            .unwrap()
            .properties
            .replace(properties);
        panic!("body panic remains a panic");
    }));
    assert!(result.is_err());
    assert_eq!(source, before);
}

#[test]
fn in_place_constructor_rejections_leave_the_target_unchanged() {
    let target = molecule();
    let before = target.clone();
    let output_error = match OpParts::<FailureAccess>::from_owned(
        target.clone(),
        spec(
            "wrong-output",
            MoleculeOpOutput::Multiple,
            BlockAccess::new(BlockSet::NONE, BlockSet::NONE),
            SemanticPreconditionSet::NONE,
        ),
    ) {
        Ok(_) => panic!("multiple-output spec unexpectedly constructed single-output parts"),
        Err(error) => error,
    };
    assert_eq!(
        output_error,
        OperationError::OutputMismatch {
            operation: "wrong-output",
            expected: MoleculeOpOutput::Single,
            actual: MoleculeOpOutput::Multiple,
        }
    );
    assert_eq!(target, before);

    let precondition_error = match OpParts::<FailureAccess>::from_owned(
        target.clone(),
        spec(
            "missing-precondition",
            MoleculeOpOutput::Single,
            BlockAccess::new(BlockSet::NONE, BlockSet::NONE),
            SemanticPreconditionSet::TRUSTED_BOND_TOPOLOGY,
        ),
    ) {
        Ok(_) => panic!("missing precondition unexpectedly constructed parts"),
        Err(error) => error,
    };
    assert_eq!(
        precondition_error,
        OperationError::SemanticPreconditionContract {
            operation: "missing-precondition",
            missing: SemanticPreconditionSet::TRUSTED_BOND_TOPOLOGY,
            issue: "the live runtime has no authoritative provenance evidence for this precondition",
        }
    );
    assert_eq!(target, before);
}

#[test]
fn consumed_body_error_preserves_shared_observers() {
    let source = molecule();
    let before = source.clone();
    let mut parts =
        OpParts::<FailureAccess>::from_owned(source, property_write_spec("failure")).unwrap();
    let error = stage_property_then_fail(&mut parts, "failure").unwrap_err();
    assert_eq!(error, algorithm_error("failure"));
    drop(parts);
    assert_eq!(before, molecule());
}

#[test]
fn consumed_finish_rejects_incomplete_blocks() {
    let mut parts =
        OpParts::<FailureAccess>::from_owned(molecule(), property_write_spec("failure")).unwrap();
    parts.properties = WorkingBlock::CheckedOut;
    assert!(matches!(
        parts.finish(),
        Err(OperationError::IncompleteCommit {
            block: "properties",
            ..
        })
    ));
}
