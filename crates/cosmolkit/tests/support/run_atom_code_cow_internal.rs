//! Additional proposed runtime/COW cases; original effect negatives unchanged.
use super::*;
use crate::{Atom, AtomId, AtomSpec, BlockAccess, Element};

struct Probe;
fn operation() -> MoleculeOpSpec {
    *crate::operation_spec("with_atom_pair_atom_code").unwrap()
}
fn source() -> Molecule {
    Molecule::from_parts(
        TopologyBlock::try_from_parts(
            vec![Atom::from_spec(AtomId::new(0), AtomSpec::new(Element::C))],
            Vec::new(),
            Vec::new(),
            Vec::new(),
        )
        .unwrap(),
        CoordinateBlock::default(),
        MoleculeProperties::default(),
    )
    .unwrap()
}

#[test]
#[cfg(feature = "op-contracts")]
fn new_exact_cip_method_rejects_each_missing_authority_and_unrelated_methods() {
    let valid = operation();
    OpParts::<Probe>::validate_effect_contract(Box::leak(Box::new(valid))).unwrap();
    for missing in [BlockSet::TOPOLOGY, BlockSet::PROPERTIES] {
        let mut invalid = valid;
        invalid.access = BlockAccess::new(BlockSet::NONE, valid.access.write().difference(missing));
        assert!(matches!(
            OpParts::<Probe>::validate_effect_contract(Box::leak(Box::new(invalid))),
            Err(OperationError::CipStateContract { .. })
        ));
    }
    for method in [
        "wrong",
        "with_atom_pair_atom_code_with_params",
        "with_cip_labels",
        "atom_code",
    ] {
        let mut invalid = valid;
        invalid.method = method;
        assert!(matches!(
            OpParts::<Probe>::validate_effect_contract(Box::leak(Box::new(invalid))),
            Err(OperationError::CipStateContract { .. })
        ));
    }
}

#[test]
fn no_effect_scoped_callback_retains_every_arc_and_error_leaves_complete_slots() {
    let source = source();
    let spec = Box::leak(Box::new(operation()));
    let mut parts = OpParts::<Probe>::new(&source, spec).unwrap();
    let blocks = parts.blocks_runtime().unwrap();
    assert!(std::ptr::eq(blocks.topology.read(), source.topology()));
    assert!(std::ptr::eq(blocks.properties.read(), source.properties()));
    let output = parts.finish().unwrap();
    assert!(Arc::ptr_eq(
        &source.topology_arc_runtime(),
        &output.topology_arc_runtime()
    ));
    assert!(Arc::ptr_eq(
        &source.properties_arc_runtime(),
        &output.properties_arc_runtime()
    ));
    assert!(Arc::ptr_eq(
        &source.coordinates_arc_runtime(),
        &output.coordinates_arc_runtime()
    ));
    assert!(Arc::ptr_eq(
        &source.derived_cache_arc_runtime(),
        &output.derived_cache_arc_runtime()
    ));
    let mut parts = OpParts::<Probe>::new(&source, spec).unwrap();
    let mut blocks = parts.blocks_runtime().unwrap();
    blocks.topology.write().atoms[0]
        .set_prop("probe", "local")
        .unwrap();
    blocks
        .properties
        .write()
        .set_prop("probe", "local")
        .unwrap();
    drop(parts);
    assert!(source.properties().prop("probe").is_none());
    assert!(source.topology().atoms[0].prop("probe").is_none());
}

#[test]
#[cfg(feature = "op-contracts")]
fn new_exact_method_still_requires_computed_assignment_evidence() {
    let source = source();
    let spec = Box::leak(Box::new(operation()));
    for state in [None, Some(false), Some(true)] {
        let mut parts = OpParts::<Probe>::new(&source, spec).unwrap();
        let mut properties = std::mem::take(parts.blocks_runtime().unwrap().properties.write());
        if let Some(value) = state {
            properties
                .set_prop("_CIPComputed", if value { "1" } else { "0" })
                .unwrap();
        }
        parts
            .blocks_runtime()
            .unwrap()
            .properties
            .replace(properties);
        assert!(matches!(
            parts.apply_cip_policy_runtime(),
            Err(OperationError::CipStateContract {
                issue: "assignment did not install computed _CIPComputed evidence",
                ..
            })
        ));
    }
    let mut parts = OpParts::<Probe>::new(&source, spec).unwrap();
    let mut properties = std::mem::take(parts.blocks_runtime().unwrap().properties.write());
    // Successful assignment installs BoolTag true, not a string projection.
    properties.set_computed_prop("_CIPComputed", true).unwrap();
    parts
        .blocks_runtime()
        .unwrap()
        .properties
        .replace(properties);
    parts.apply_cip_policy_runtime().unwrap();
}
