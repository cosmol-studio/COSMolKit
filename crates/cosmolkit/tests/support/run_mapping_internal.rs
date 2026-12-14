use cosmolkit_model::{
    Atom, AtomId, AtomMapping, AtomSpec, Bond, BondId, BondMapping, BondOrder, BondSpec,
    Conformer2D, Conformer3D, CoordinateBlock, Element, MappingValidationError, MoleculeProperties,
    SdfPropertyList, SdfPropertyListTarget, TopologyBlock, TopologyMapping,
};

use super::*;
use crate::ops::{
    BlockAccess, CipStatePolicy, DerivedEffects, DerivedState, FunctionStatus, MappingRequirement,
    MoleculeOpKind, OperationDomain, ParityPolicy, SemanticPreconditionSet,
};

struct MappingAccess;

fn spec(
    method: &'static str,
    kind: MoleculeOpKind,
    requirement: MappingRequirement,
    access: BlockAccess,
) -> &'static MoleculeOpSpec {
    spec_with_cip(method, kind, requirement, access, CipStatePolicy::Preserve)
}

fn spec_with_cip(
    method: &'static str,
    kind: MoleculeOpKind,
    requirement: MappingRequirement,
    access: BlockAccess,

    cip_state: CipStatePolicy,
) -> &'static MoleculeOpSpec {
    Box::leak(Box::new(MoleculeOpSpec {
        method,
        impl_fn: "mapping_test_impl",
        output: MoleculeOpOutput::Single,
        result_type: "Molecule",
        domain: OperationDomain::Topology,
        kind,
        access,

        derived_effects: DerivedEffects::new(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        cip_state,
        semantic_preconditions: SemanticPreconditionSet::NONE,
        requires_mapping: requirement,
        status: FunctionStatus::Experimental,
        parity: ParityPolicy::NotApplicable,
        io_roundtrip: false,
    }))
}

fn atom(index: usize, element: Element) -> Atom {
    Atom::from_spec(AtomId::new(index), AtomSpec::new(element))
}

fn topology(elements: &[Element]) -> TopologyBlock {
    TopologyBlock::try_from_parts(
        elements
            .iter()
            .copied()
            .enumerate()
            .map(|(index, element)| atom(index, element))
            .collect(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
    )
    .unwrap()
}

fn bonded_topology() -> TopologyBlock {
    TopologyBlock::try_from_parts(
        vec![atom(0, Element::C), atom(1, Element::N)],
        vec![Bond::from_spec(
            BondId::new(0),
            BondSpec::new(AtomId::new(0), AtomId::new(1), BondOrder::Single),
        )],
        Vec::new(),
        Vec::new(),
    )
    .unwrap()
}

fn all_write() -> BlockAccess {
    BlockAccess::new(
        BlockSet::NONE,
        BlockSet::TOPOLOGY
            .union(BlockSet::COORDINATES)
            .union(BlockSet::PROPERTIES)
            .union(BlockSet::DERIVED_CACHE),
    )
}

fn mapping(
    old_atoms: Vec<Option<usize>>,
    new_atoms: Vec<Option<usize>>,
    old_bonds: Vec<Option<usize>>,
    new_bonds: Vec<Option<usize>>,
) -> TopologyMapping {
    TopologyMapping {
        atoms: AtomMapping {
            old_to_new: old_atoms
                .into_iter()
                .map(|id| id.map(AtomId::new))
                .collect(),
            new_to_old: new_atoms
                .into_iter()
                .map(|id| id.map(AtomId::new))
                .collect(),
        },
        bonds: BondMapping {
            old_to_new: old_bonds
                .into_iter()
                .map(|id| id.map(BondId::new))
                .collect(),
            new_to_old: new_bonds
                .into_iter()
                .map(|id| id.map(BondId::new))
                .collect(),
        },
    }
}

fn molecule_with_rows(with_coordinates: bool) -> Molecule {
    let coordinates = if with_coordinates {
        CoordinateBlock {
            conformers_2d: vec![Conformer2D::new(
                0,
                vec![[0.0, 0.0], [1.0, 2.0], [3.0, 4.0]],
            )],
            conformers_3d: vec![Conformer3D::new(
                1,
                vec![[0.0; 3], [1.0; 3], [2.0; 3]],
                true,
            )],
            source_conformer_order: Some(vec![
                cosmolkit_model::CoordinateDimension::TwoD,
                cosmolkit_model::CoordinateDimension::ThreeD,
            ]),
            ..Default::default()
        }
    } else {
        CoordinateBlock::default()
    };
    let properties = MoleculeProperties::default().with_sdf_property_list(SdfPropertyList::new(
        SdfPropertyListTarget::Atom,
        "source-rows",
        vec![
            Some(10_i32.into()),
            Some(20_i32.into()),
            Some(30_i32.into()),
        ],
    ));
    Molecule::from_parts(
        topology(&[Element::C, Element::N, Element::O]),
        coordinates,
        properties,
    )
    .unwrap()
}

#[test]
fn requirement_profiles_reject_missing_unexpected_and_nonidentity_mappings() {
    let one = topology(&[Element::C]);
    let none = spec(
        "none",
        MoleculeOpKind::Weak,
        MappingRequirement::None,
        BlockAccess::new(BlockSet::TOPOLOGY, BlockSet::NONE),
    );
    assert_eq!(
        OpParts::<MappingAccess>::validate_mapping_obligation(
            none,
            one.atoms.iter().map(|row| row.id()),
            one.bonds.iter().map(|row| row.id()),
            &one,
            None,
            false
        ),
        Ok(())
    );
    assert!(matches!(
        OpParts::<MappingAccess>::validate_mapping_obligation(
            none,
            one.atoms.iter().map(|row| row.id()),
            one.bonds.iter().map(|row| row.id()),
            &one,
            Some(&TopologyMapping::identity(1, 0)),
            false
        ),
        Err(OperationError::MappingContract {
            operation: "none",
            issue: "mapping was not expected",
            requirement: MappingRequirement::None,
        })
    ));

    let identity = spec(
        "identity",
        MoleculeOpKind::Weak,
        MappingRequirement::Identity,
        all_write(),
    );
    assert!(matches!(
        OpParts::<MappingAccess>::validate_mapping_obligation(
            identity,
            one.atoms.iter().map(|row| row.id()),
            one.bonds.iter().map(|row| row.id()),
            &one,
            None,
            false
        ),
        Err(OperationError::MappingContract {
            issue: "required mapping was not recorded",
            ..
        })
    ));
    assert_eq!(
        OpParts::<MappingAccess>::validate_mapping_obligation(
            identity,
            one.atoms.iter().map(|row| row.id()),
            one.bonds.iter().map(|row| row.id()),
            &one,
            Some(&TopologyMapping::identity(1, 0)),
            false
        ),
        Ok(())
    );
    let nonidentity = mapping(vec![None], vec![None], Vec::new(), Vec::new());
    assert!(matches!(
        OpParts::<MappingAccess>::validate_mapping_obligation(
            identity,
            one.atoms.iter().map(|row| row.id()),
            one.bonds.iter().map(|row| row.id()),
            &one,
            Some(&nonidentity),
            false
        ),
        Err(OperationError::MappingContract {
            issue: "mapping is not identity",
            ..
        })
    ));
}

#[test]
fn weak_operations_reject_changed_row_identity_without_an_edit_label() {
    let before = topology(&[Element::C]);
    let operation = spec(
        "weak-row-identity",
        MoleculeOpKind::Weak,
        MappingRequirement::None,
        all_write(),
    );
    let mut changed_id = before.clone();
    changed_id.atoms[0] = changed_id.atoms[0].clone().with_id(AtomId::new(7));
    for after in [topology(&[Element::C, Element::N]), changed_id] {
        assert_eq!(
            OpParts::<MappingAccess>::validate_mapping_obligation(
                operation,
                before.atoms.iter().map(|row| row.id()),
                before.bonds.iter().map(|row| row.id()),
                &after,
                None,
                false
            ),
            Err(OperationError::MappingContract {
                operation: "weak-row-identity",
                issue: "weak operation changed atom or bond row identity",
                requirement: MappingRequirement::None,
            })
        );
    }
}

#[test]
fn mapping_records_are_at_most_once_without_edit_labels() {
    let source = molecule_with_rows(false);
    let operation = spec(
        "mapped",
        MoleculeOpKind::Strong,
        MappingRequirement::Required,
        all_write(),
    );
    let mut parts = OpParts::<MappingAccess>::new(&source, operation).unwrap();
    parts
        .record_topology_mapping_runtime(TopologyMapping::identity(3, 0))
        .unwrap();
    assert!(matches!(
        parts.record_topology_mapping_runtime(TopologyMapping::identity(3, 0)),
        Err(OperationError::MappingContract {
            issue: "duplicate mapping record",
            ..
        })
    ));
}

#[test]
fn atom_mapping_failures_preserve_exact_direction_and_fields() {
    let topology = topology(&[Element::C]);
    let required = spec(
        "atom-errors",
        MoleculeOpKind::Weak,
        MappingRequirement::Required,
        all_write(),
    );
    let cases = [
        (
            mapping(Vec::new(), vec![Some(0)], Vec::new(), Vec::new()),
            MappingValidationError::Length {
                entity: "atom",
                direction: "old-to-new",
                actual: 0,
                expected: 1,
            },
        ),
        (
            mapping(vec![Some(0)], Vec::new(), Vec::new(), Vec::new()),
            MappingValidationError::Length {
                entity: "atom",
                direction: "new-to-old",
                actual: 0,
                expected: 1,
            },
        ),
        (
            mapping(vec![Some(2)], vec![None], Vec::new(), Vec::new()),
            MappingValidationError::OutOfRange {
                entity: "atom",
                direction: "old-to-new",
                row: 0,
                mapped: 2,
                target_count: 1,
            },
        ),
        (
            mapping(vec![None], vec![Some(2)], Vec::new(), Vec::new()),
            MappingValidationError::OutOfRange {
                entity: "atom",
                direction: "new-to-old",
                row: 0,
                mapped: 2,
                target_count: 1,
            },
        ),
        (
            mapping(vec![Some(0)], vec![None], Vec::new(), Vec::new()),
            MappingValidationError::InverseMismatch {
                entity: "atom",
                direction: "old-to-new",
                row: 0,
                mapped: 0,
            },
        ),
        (
            mapping(vec![None], vec![Some(0)], Vec::new(), Vec::new()),
            MappingValidationError::InverseMismatch {
                entity: "atom",
                direction: "new-to-old",
                row: 0,
                mapped: 0,
            },
        ),
    ];
    for (candidate, expected) in cases {
        assert_eq!(
            OpParts::<MappingAccess>::validate_mapping_obligation(
                required,
                topology.atoms.iter().map(|row| row.id()),
                topology.bonds.iter().map(|row| row.id()),
                &topology,
                Some(&candidate),
                false
            ),
            Err(OperationError::InvalidTopologyMapping {
                operation: "atom-errors",
                source: expected,
            })
        );
    }
}

#[test]
fn bond_mapping_failures_preserve_exact_direction_and_fields() {
    let topology = bonded_topology();
    let required = spec(
        "bond-errors",
        MoleculeOpKind::Weak,
        MappingRequirement::Required,
        all_write(),
    );
    let atoms = || (vec![Some(0), Some(1)], vec![Some(0), Some(1)]);
    let cases = [
        {
            let (old, new) = atoms();
            (
                mapping(old, new, Vec::new(), vec![Some(0)]),
                MappingValidationError::Length {
                    entity: "bond",
                    direction: "old-to-new",
                    actual: 0,
                    expected: 1,
                },
            )
        },
        {
            let (old, new) = atoms();
            (
                mapping(old, new, vec![Some(0)], Vec::new()),
                MappingValidationError::Length {
                    entity: "bond",
                    direction: "new-to-old",
                    actual: 0,
                    expected: 1,
                },
            )
        },
        {
            let (old, new) = atoms();
            (
                mapping(old, new, vec![Some(3)], vec![None]),
                MappingValidationError::OutOfRange {
                    entity: "bond",
                    direction: "old-to-new",
                    row: 0,
                    mapped: 3,
                    target_count: 1,
                },
            )
        },
        {
            let (old, new) = atoms();
            (
                mapping(old, new, vec![None], vec![Some(3)]),
                MappingValidationError::OutOfRange {
                    entity: "bond",
                    direction: "new-to-old",
                    row: 0,
                    mapped: 3,
                    target_count: 1,
                },
            )
        },
        {
            let (old, new) = atoms();
            (
                mapping(old, new, vec![Some(0)], vec![None]),
                MappingValidationError::InverseMismatch {
                    entity: "bond",
                    direction: "old-to-new",
                    row: 0,
                    mapped: 0,
                },
            )
        },
        {
            let (old, new) = atoms();
            (
                mapping(old, new, vec![None], vec![Some(0)]),
                MappingValidationError::InverseMismatch {
                    entity: "bond",
                    direction: "new-to-old",
                    row: 0,
                    mapped: 0,
                },
            )
        },
    ];
    for (candidate, expected) in cases {
        assert_eq!(
            OpParts::<MappingAccess>::validate_mapping_obligation(
                required,
                topology.atoms.iter().map(|row| row.id()),
                topology.bonds.iter().map(|row| row.id()),
                &topology,
                Some(&candidate),
                false
            ),
            Err(OperationError::InvalidTopologyMapping {
                operation: "bond-errors",
                source: expected,
            })
        );
    }
}

#[test]
fn malformed_mapping_is_rejected_before_commit() {
    let source = molecule_with_rows(true);
    let original_coordinates = source.coordinate_block_runtime().clone();
    let original_properties = source.properties().clone();
    let compact = spec(
        "invalid-before-helper",
        MoleculeOpKind::Strong,
        MappingRequirement::Required,
        all_write(),
    );
    let mut parts = OpParts::<MappingAccess>::new(&source, compact).unwrap();
    let _ = std::mem::take(parts.blocks_runtime().unwrap().topology.write());
    parts
        .blocks_runtime()
        .unwrap()
        .topology
        .replace(topology(&[Element::O, Element::C]));
    parts
        .record_topology_mapping_runtime(mapping(
            vec![None, None, None],
            vec![None, Some(99)],
            Vec::new(),
            Vec::new(),
        ))
        .unwrap();

    assert!(matches!(
        parts.validate_mapping_completion(),
        Err(OperationError::InvalidTopologyMapping {
            source: MappingValidationError::OutOfRange {
                entity: "atom",
                direction: "new-to-old",
                row: 1,
                mapped: 99,
                target_count: 3,
            },
            ..
        })
    ));
    assert!(matches!(parts.coordinates, WorkingBlock::Shared));
    assert!(matches!(parts.properties, WorkingBlock::Shared));
    assert_eq!(source.coordinate_block_runtime(), &original_coordinates);
    assert_eq!(source.properties(), &original_properties);
}

#[test]
fn source_guards_keep_mapping_runtime_private_and_algorithm_free() {
    let context = include_str!("../../src/ops/context.rs");
    let model_mapping = include_str!("../../../cosmolkit-model/src/mapping.rs");
    let registry = include_str!("../../src/ops/registry.rs");

    let obligation_start = context
        .find("fn validate_mapping_obligation(")
        .expect("mapping-obligation validator must remain present");
    let obligation_end = context[obligation_start..]
        .find("fn effect_error(")
        .map(|offset| obligation_start + offset)
        .expect("mapping-obligation validator must end before effect handling");
    let obligation = &context[obligation_start..obligation_end];
    let required_mapping = obligation
        .find("required mapping was not recorded")
        .expect("mapping obligation must first require the declared mapping");
    let obligation_validation = obligation
        .find(".validate_for_counts(")
        .expect("mapping obligation must validate mapping dimensions");
    let identity_validation = obligation
        .find("mapping != TopologyMapping::identity")
        .expect("identity mappings must receive the additional identity check");
    assert!(required_mapping < obligation_validation);
    assert!(obligation_validation < identity_validation);
    assert_eq!(obligation.match_indices(".validate_for_counts(").count(), 1);

    let leaf_start = context
        .find("PreservationProof::LeafAtomAppend => {")
        .expect("leaf-atom-append preservation proof must remain present");
    let leaf_end = context[leaf_start..]
        .find("PreservationProof::RadicalElectronAssignment => {")
        .map(|offset| leaf_start + offset)
        .expect("leaf-atom-append proof must end at the next proof arm");
    let leaf_proof = &context[leaf_start..leaf_end];
    let leaf_mapping = leaf_proof
        .find("leaf-atom-append proof requires a recorded topology mapping")
        .expect("leaf proof must require a recorded mapping");
    let leaf_validation = leaf_proof
        .find(".validate_for_counts(")
        .expect("leaf proof must validate mapping dimensions");
    let prefix_validation = leaf_proof
        .find("let atom_prefix_is_identity")
        .expect("leaf proof must validate preserved row identity");
    assert!(leaf_mapping < leaf_validation);
    assert!(leaf_validation < prefix_validation);
    assert_eq!(leaf_proof.match_indices(".validate_for_counts(").count(), 1);

    let multiple_start = context
        .find("pub(super) fn validate_multiple_candidate(")
        .expect("multiple outputs must use the shared runtime validator");
    let multiple = &context[multiple_start..];
    let evidence = multiple
        .find("if let Some(mapping) = mapping_evidence")
        .expect("nonidentity multiple outputs must carry explicit mapping evidence");
    let required = multiple
        .find("spec.requires_mapping != MappingRequirement::Required")
        .expect("explicit mapping evidence must require declared mapping authority");
    let multiple_validation = multiple
        .find(".validate_for_counts(")
        .expect("multiple outputs must validate both dimensions and inverse rows");
    let typed_failure = multiple
        .find("OperationError::InvalidTopologyMapping")
        .expect("invalid mapping evidence must retain its typed error");
    let construction = multiple
        .find("let mut candidate = OpParts::<()>")
        .expect("validated outputs must enter the canonical candidate lifecycle");
    assert!(evidence < required);
    assert!(required < multiple_validation);
    assert!(multiple_validation < typed_failure);
    assert!(typed_failure < construction);
    assert_eq!(multiple.match_indices(".validate_for_counts(").count(), 1);

    let authoritative_validations = context
        .match_indices(".validate_for_counts(")
        .map(|(position, _)| position)
        .collect::<Vec<_>>();
    assert_eq!(
        authoritative_validations,
        vec![
            obligation_start + obligation_validation,
            leaf_start + leaf_validation,
            multiple_start + multiple_validation,
        ],
        "every mapping-dimension validation must belong to an audited authority boundary"
    );
    assert!(!context.contains(".remap_topology("));
    assert_eq!(
        model_mapping.matches("pub fn validate_for_counts(").count(),
        1
    );
    assert_eq!(registry.matches("molecule_ops!").count(), 1);
    for forbidden in [
        "pub topology_mapping:",
        "pub(crate) topology_mapping:",
        "pub fn record_topology_mapping",
        "pub(crate) fn record_topology_mapping_runtime",
        "cosmolkit_core",
        "RDKit",
    ] {
        assert!(
            !context.contains(forbidden),
            "found forbidden source: {forbidden}"
        );
    }
}
