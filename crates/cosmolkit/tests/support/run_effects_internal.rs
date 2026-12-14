use std::sync::Arc;

use cosmolkit_model::{
    Atom, AtomId, AtomSpec, Bond, BondId, BondOrder, BondSpec, CoordinateBlock, Element,
    MoleculeProperties, TopologyBlock,
};

use super::*;
use crate::molecule::DerivedCacheBlock;
use crate::ops::{
    BlockAccess, CipStatePolicy, DerivedEffects, DerivedState, FunctionStatus, MappingRequirement,
    MoleculeOpKind, OperationDomain, ParityPolicy, SemanticPreconditionSet,
};
use crate::strict::OPERATION_CONTRACTS_ENABLED;

struct EffectsAccess;

#[test]
#[cfg(feature = "op-contracts")]
fn indexed_transition_accepts_independent_block_authority() {
    let write = BlockSet::TOPOLOGY
        .union(BlockSet::PROPERTIES)
        .union(BlockSet::DERIVED_CACHE);
    for read in [BlockSet::NONE, BlockSet::COORDINATES] {
        for (kind, mapping) in [
            (MoleculeOpKind::Strong, MappingRequirement::Required),
            (MoleculeOpKind::Weak, MappingRequirement::None),
        ] {
            let mut declaration = *spec(
                "example_indexed_edit",
                MoleculeOpOutput::Single,
                BlockAccess::new(read, write),
                effects(
                    DerivedState::NONE,
                    DerivedState::NONE,
                    DerivedState::NONE,
                    DerivedState::NONE,
                ),
                CipStatePolicy::IndexedGraphSourceTransition,
            );
            declaration.kind = kind;
            let check = |output, requires_mapping| {
                OpParts::<EffectsAccess>::validate_effect_contract(Box::leak(Box::new(
                    MoleculeOpSpec {
                        output,
                        requires_mapping,
                        ..declaration
                    },
                )))
            };
            check(MoleculeOpOutput::Single, mapping).unwrap();
            assert!(matches!(
                check(MoleculeOpOutput::Multiple, mapping),
                Err(OperationError::CipStateContract { .. })
            ));
            for invalid in [
                MappingRequirement::None,
                MappingRequirement::Required,
                MappingRequirement::Identity,
                MappingRequirement::Reconstruction,
            ] {
                if invalid != mapping {
                    assert!(matches!(
                        check(MoleculeOpOutput::Single, invalid),
                        Err(OperationError::CipStateContract { .. })
                    ));
                }
            }
        }
    }
}

fn all_effect_access() -> BlockAccess {
    BlockAccess::new(
        BlockSet::NONE,
        BlockSet::TOPOLOGY
            .union(BlockSet::PROPERTIES)
            .union(BlockSet::DERIVED_CACHE),
    )
}

fn spec(
    method: &'static str,
    output: MoleculeOpOutput,
    access: BlockAccess,

    effects: DerivedEffects,
    cip_state: CipStatePolicy,
) -> &'static MoleculeOpSpec {
    Box::leak(Box::new(MoleculeOpSpec {
        method,
        impl_fn: "effects_test_impl",
        output,
        result_type: "Molecule",
        domain: OperationDomain::Topology,
        kind: MoleculeOpKind::Weak,
        access,

        derived_effects: effects,
        cip_state,
        semantic_preconditions: SemanticPreconditionSet::NONE,
        requires_mapping: MappingRequirement::None,
        status: FunctionStatus::Experimental,
        parity: ParityPolicy::NotApplicable,
        io_roundtrip: false,
    }))
}

fn effects(
    recompute: DerivedState,
    preserve: DerivedState,
    invalidate: DerivedState,
    operation_defined: DerivedState,
) -> DerivedEffects {
    DerivedEffects::new(recompute, preserve, invalidate, operation_defined)
}

fn atom(index: usize) -> Atom {
    Atom::from_spec(AtomId::new(index), AtomSpec::new(Element::C))
}

fn molecule() -> Molecule {
    let topology = TopologyBlock::try_from_parts(
        vec![atom(0), atom(1)],
        vec![Bond::from_spec(
            BondId::new(0),
            BondSpec::new(AtomId::new(0), AtomId::new(1), BondOrder::Single),
        )],
        Vec::new(),
        Vec::new(),
    )
    .unwrap();
    Molecule::from_parts(
        topology,
        CoordinateBlock::default(),
        MoleculeProperties::default(),
    )
    .unwrap()
}

fn molecule_with_valid(states: DerivedState) -> Molecule {
    let source = molecule();
    let mut cache = DerivedCacheBlock::default();
    #[cfg(any(feature = "cap-rings", feature = "cap-reaction"))]
    if states.intersects(DerivedState::RINGS) {
        cache.install_ring_info(cosmolkit_core::RingInfo::new(
            cosmolkit_core::RingFindType::SymmSssr,
            source.topology().atoms.len(),
            source.topology().bonds.len(),
        ));
    }
    cache.mark_valid(states);
    Molecule::from_runtime_parts(
        Arc::new(source.topology().clone()),
        Arc::new(source.coordinate_block_runtime().clone()),
        Arc::new(source.properties().clone()),
        Arc::new(cache),
    )
    .unwrap()
}

fn effect_error(result: Result<(), OperationError>) -> OperationError {
    result.expect_err("effect action unexpectedly succeeded")
}

#[test]
fn derived_state_set_algebra_preserves_exact_masks() {
    let a = DerivedState::RINGS.union(DerivedState::VALENCE);
    let b = DerivedState::VALENCE.union(DerivedState::STEREO);
    assert_eq!(a.intersection(b), DerivedState::VALENCE);
    assert_eq!(a.difference(b), DerivedState::RINGS);
    assert!(a.intersects(b));
    assert!(DerivedState::NONE.is_empty());
    assert_eq!(
        a.bits(),
        DerivedState::RINGS.bits() | DerivedState::VALENCE.bits()
    );
}

#[test]
#[cfg(feature = "op-contracts")]
fn empty_and_each_independent_category_validate() {
    for declared in [
        effects(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        effects(
            DerivedState::RINGS,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        effects(
            DerivedState::NONE,
            DerivedState::RINGS,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        effects(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::RINGS,
            DerivedState::NONE,
        ),
    ] {
        let operation = spec(
            "independent",
            MoleculeOpOutput::Single,
            all_effect_access(),
            declared,
            CipStatePolicy::Preserve,
        );
        assert_eq!(
            OpParts::<EffectsAccess>::validate_effect_contract(operation),
            Ok(())
        );
    }
}

#[test]
#[cfg(feature = "op-contracts")]
fn every_pairwise_overlap_reports_the_exact_state() {
    let ring = DerivedState::RINGS;
    let declarations = [
        effects(ring, ring, DerivedState::NONE, DerivedState::NONE),
        effects(ring, DerivedState::NONE, ring, DerivedState::NONE),
        effects(ring, DerivedState::NONE, DerivedState::NONE, ring),
        effects(DerivedState::NONE, ring, ring, DerivedState::NONE),
        effects(DerivedState::NONE, ring, DerivedState::NONE, ring),
        effects(DerivedState::NONE, DerivedState::NONE, ring, ring),
        effects(ring, ring, ring, ring),
    ];
    for declared in declarations {
        let operation = spec(
            "overlap",
            MoleculeOpOutput::Single,
            all_effect_access(),
            declared,
            CipStatePolicy::Preserve,
        );
        assert_eq!(
            OpParts::<EffectsAccess>::validate_effect_contract(operation),
            Err(OperationError::DerivedEffectContract {
                operation: "overlap",
                action: "declaration",
                states: ring,
                issue: "effect categories overlap",
            })
        );
    }
}

#[test]
#[cfg(feature = "op-contracts")]
fn effects_require_cache_write_authority() {
    let declared = effects(
        DerivedState::RINGS,
        DerivedState::NONE,
        DerivedState::NONE,
        DerivedState::NONE,
    );
    let operation = spec(
        "authority",
        MoleculeOpOutput::Single,
        BlockAccess::new(BlockSet::NONE, BlockSet::NONE),
        declared,
        CipStatePolicy::Preserve,
    );
    assert!(matches!(
        OpParts::<EffectsAccess>::validate_effect_contract(operation),
        Err(OperationError::DerivedEffectContract {
            operation: "authority",
            action: "declaration",
            states: DerivedState::RINGS,
            issue: "derived effects require derived_cache write authority",
        })
    ));
}

#[test]
#[cfg(feature = "op-contracts")]
fn operation_defined_allow_list_is_exact() {
    for method in ["without_hydrogens", "without_hydrogens_with_params"] {
        let operation = spec(
            method,
            MoleculeOpOutput::Single,
            all_effect_access(),
            effects(
                DerivedState::NONE,
                DerivedState::NONE,
                DerivedState::NONE,
                DerivedState::VALENCE,
            ),
            CipStatePolicy::Preserve,
        );
        assert_eq!(
            OpParts::<EffectsAccess>::validate_effect_contract(operation),
            Ok(())
        );
    }
    for (method, states) in [
        ("other", DerivedState::VALENCE),
        ("without_hydrogens", DerivedState::RINGS),
        (
            "without_hydrogens",
            DerivedState::VALENCE.union(DerivedState::RINGS),
        ),
    ] {
        let operation = spec(
            method,
            MoleculeOpOutput::Single,
            all_effect_access(),
            effects(
                DerivedState::NONE,
                DerivedState::NONE,
                DerivedState::NONE,
                states,
            ),
            CipStatePolicy::Preserve,
        );
        assert!(matches!(
            OpParts::<EffectsAccess>::validate_effect_contract(operation),
            Err(OperationError::DerivedEffectContract {
                action: "operation_defined",
                issue: "only approved exact hydrogen and Weak valence source transitions are allow-listed",
                ..
            })
        ));
    }
}

#[test]
#[cfg(any(feature = "cap-valence", feature = "cap-hydrogens"))]
fn update_and_clear_change_only_declared_cache_bits() {
    let source = molecule_with_valid(DerivedState::RINGS.union(DerivedState::DRAWING));
    let operation = spec(
        "cache",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::VALENCE,
            DerivedState::NONE,
            DerivedState::RINGS,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    let mut cache = std::mem::take(parts.blocks_runtime().unwrap().derived_cache.write());
    cache.install_valence_assignment(
        cosmolkit_core::assign_valence(source.topology(), &Default::default()).unwrap(),
    );
    parts.blocks_runtime().unwrap().derived_cache.replace(cache);
    parts
        .mark_cache_updated_runtime(DerivedState::VALENCE)
        .unwrap();
    parts.clear_cache_runtime(DerivedState::RINGS).unwrap();
    parts.apply_cip_policy_runtime().unwrap();
    #[cfg(feature = "op-contracts")]
    parts.validate_effect_completion().unwrap();
    let output = parts.finish().unwrap();
    let valid = output.derived_cache_runtime().valid_states();
    assert!(valid.contains(DerivedState::VALENCE));
    assert!(valid.contains(DerivedState::DRAWING));
    assert!(!valid.intersects(DerivedState::RINGS));
    assert!(
        source
            .derived_cache_runtime()
            .valid_states()
            .contains(DerivedState::RINGS)
    );
}

#[test]
#[cfg(feature = "op-contracts")]
fn empty_wrong_category_and_duplicate_actions_are_atomic() {
    let source = molecule_with_valid(DerivedState::DRAWING);
    let operation = spec(
        "bad-actions",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::VALENCE,
            DerivedState::NONE,
            DerivedState::RINGS,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    for error in [
        effect_error(parts.mark_cache_updated_runtime(DerivedState::NONE)),
        effect_error(parts.mark_cache_updated_runtime(DerivedState::RINGS)),
        effect_error(parts.clear_cache_runtime(DerivedState::DRAWING)),
    ] {
        assert!(matches!(
            error,
            OperationError::DerivedEffectContract { .. }
        ));
    }
    assert_eq!(parts.effect_trace, EffectTrace::default());
    assert_eq!(
        parts.current_cache_candidate().unwrap().valid_states(),
        DerivedState::DRAWING
    );
    parts
        .mark_cache_updated_runtime(DerivedState::VALENCE)
        .unwrap();
    let before = parts.current_cache_candidate().unwrap().clone();
    assert!(matches!(
        parts.mark_cache_updated_runtime(DerivedState::VALENCE),
        Err(OperationError::DerivedEffectContract {
            issue: "state was already handled",
            ..
        })
    ));
    assert_eq!(parts.current_cache_candidate().unwrap(), &before);
}

#[test]
#[cfg(feature = "op-contracts")]
fn preserve_only_runtime_category_access_product() {
    let mut rows = 0;
    for category in 0..4 {
        let mut masks = [DerivedState::NONE; 4];
        masks[category] = DerivedState::VALENCE;
        for mode in 0..3 {
            let read = if mode == 1 {
                BlockSet::DERIVED_CACHE
            } else {
                BlockSet::NONE
            };
            let write = if mode == 2 {
                BlockSet::DERIVED_CACHE
            } else {
                BlockSet::NONE
            };
            let operation = spec(
                "without_hydrogens",
                MoleculeOpOutput::Single,
                BlockAccess::new(read, write),
                effects(masks[0], masks[1], masks[2], masks[3]),
                CipStatePolicy::Preserve,
            );
            assert_eq!(
                OpParts::<EffectsAccess>::validate_effect_contract(operation).is_ok(),
                category == 1 || mode == 2,
                "category={category}, access={mode}",
            );
            rows += 1;
        }
    }
    assert_eq!(rows, 12);
    for mutation in [0, 2, 3] {
        let mut masks = [DerivedState::NONE; 4];
        masks[1] = DerivedState::RINGS;
        masks[mutation] = DerivedState::VALENCE;
        let operation = spec(
            "without_hydrogens",
            MoleculeOpOutput::Single,
            BlockAccess::new(BlockSet::DERIVED_CACHE, BlockSet::NONE),
            effects(masks[0], masks[1], masks[2], masks[3]),
            CipStatePolicy::Preserve,
        );
        assert!(matches!(
            OpParts::<EffectsAccess>::validate_effect_contract(operation),
            Err(OperationError::DerivedEffectContract {
                states: DerivedState::VALENCE,
                ..
            })
        ));
    }
}

#[test]
#[cfg(feature = "op-contracts")]
fn preserve_only_borrow_proof_and_commit_keep_cache_storage() {
    let mut rows = 0;
    for read in [BlockSet::NONE, BlockSet::DERIVED_CACHE] {
        for valid in [false, true] {
            let source = molecule_with_valid(if valid {
                DerivedState::RINGS
            } else {
                DerivedState::NONE
            });
            let peer = source.clone();
            let operation = spec(
                "preserve_only",
                MoleculeOpOutput::Single,
                BlockAccess::new(read, BlockSet::COORDINATES),
                effects(
                    DerivedState::NONE,
                    DerivedState::RINGS,
                    DerivedState::NONE,
                    DerivedState::NONE,
                ),
                CipStatePolicy::Preserve,
            );
            let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
            assert!(std::ptr::eq(
                parts.current_cache_candidate().unwrap(),
                source.derived_cache_runtime()
            ));
            if read.is_empty() {
                assert!(matches!(
                    parts.read_derived_cache_runtime(),
                    Err(OperationError::AccessDenied {
                        block: "derived_cache",
                        ..
                    })
                ));
            } else {
                assert!(std::ptr::eq(
                    parts.read_derived_cache_runtime().unwrap(),
                    source.derived_cache_runtime()
                ));
            }
            assert!(matches!(
                parts.ensure_write_access(BlockSet::DERIVED_CACHE, "derived_cache"),
                Err(OperationError::AccessDenied {
                    block: "derived_cache",
                    ..
                })
            ));
            assert!(matches!(
                parts.clear_cache_runtime(DerivedState::RINGS),
                Err(OperationError::DerivedEffectContract { .. })
            ));
            assert!(matches!(
                parts.mark_cache_updated_runtime(DerivedState::RINGS),
                Err(OperationError::DerivedEffectContract { .. })
            ));
            assert_eq!(parts.effect_trace, EffectTrace::default());
            let mut coordinates =
                std::mem::take(parts.blocks_runtime().unwrap().coordinates.write());
            coordinates
                .conformers_3d
                .push(cosmolkit_model::Conformer3D::new(
                    9,
                    vec![[1.0, 2.0, 3.0]; 2],
                    true,
                ));
            parts
                .blocks_runtime()
                .unwrap()
                .coordinates
                .replace(coordinates);
            assert!(matches!(
                parts.validate_effect_completion(),
                Err(OperationError::DerivedEffectContract {
                    action: "preserve",
                    ..
                })
            ));
            #[cfg(feature = "op-contracts")]
            {
                assert!(matches!(
                    parts.prove_preserved_runtime(
                        DerivedState::RINGS,
                        PreservationProof::UnchangedInput
                    ),
                    Err(OperationError::DerivedEffectContract {
                        issue: "unchanged-input proof failed",
                        ..
                    })
                ));
                assert_eq!(parts.effect_trace, EffectTrace::default());
            }
            parts
                .prove_preserved_runtime(DerivedState::RINGS, PreservationProof::CoordinateOnly)
                .unwrap();
            parts.apply_cip_policy_runtime().unwrap();
            #[cfg(feature = "op-contracts")]
            parts.validate_effect_completion().unwrap();
            assert!(matches!(parts.derived_cache, WorkingBlock::Shared));
            let output = parts.finish().unwrap();
            assert!(Arc::ptr_eq(
                &source.derived_cache_arc_runtime(),
                &output.derived_cache_arc_runtime()
            ));
            assert!(Arc::ptr_eq(
                &source.derived_cache_arc_runtime(),
                &peer.derived_cache_arc_runtime()
            ));
            assert!(std::ptr::eq(source.topology(), output.topology()));
            assert!(std::ptr::eq(source.properties(), output.properties()));
            assert_eq!(
                output.derived_cache_runtime().valid_states(),
                source.derived_cache_runtime().valid_states()
            );
            assert!(source.conformers_3d().is_empty());
            assert_eq!(output.conformers_3d()[0].id(), 9);
            rows += 1;
        }
    }
    assert_eq!(rows, 4);
}

#[test]
fn preserve_only_cache_inspection_borrows_installed_values_and_rejects_checkout() {
    let source = molecule_with_valid(DerivedState::RINGS);
    let operation = spec(
        "cache_borrow",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::RINGS,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    let cache = std::mem::take(parts.blocks_runtime().unwrap().derived_cache.write());
    parts.derived_cache = WorkingBlock::CheckedOut;
    assert!(matches!(
        parts.current_cache_candidate(),
        Err(OperationError::BlockCheckedOut {
            block: "derived_cache",
            ..
        })
    ));
    parts.derived_cache = WorkingBlock::Installed(cache);
    let WorkingBlock::Installed(stored) = &parts.derived_cache else {
        panic!("installed cache expected")
    };
    assert!(std::ptr::eq(
        parts.current_cache_candidate().unwrap(),
        stored
    ));
    parts
        .prove_preserved_runtime(DerivedState::RINGS, PreservationProof::UnchangedInput)
        .unwrap();
}

#[test]
#[cfg(feature = "op-contracts")]
fn preservation_requires_an_objective_supported_proof() {
    let source = molecule_with_valid(DerivedState::RINGS);
    let operation = spec(
        "preserve",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::RINGS,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    assert!(matches!(
        parts.prove_preserved_runtime(DerivedState::RINGS, PreservationProof::LeafAtomAppend),
        Err(OperationError::DerivedEffectContract {
            issue: "leaf-atom-append proof requires a recorded topology mapping",
            ..
        })
    ));
    assert_eq!(parts.effect_trace, EffectTrace::default());
    parts
        .prove_preserved_runtime(DerivedState::RINGS, PreservationProof::UnchangedInput)
        .unwrap();

    let mut changed = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    let properties = std::mem::take(changed.blocks_runtime().unwrap().properties.write());
    changed
        .blocks_runtime()
        .unwrap()
        .properties
        .replace(properties.with_name("changed"));
    assert!(matches!(
        changed.prove_preserved_runtime(DerivedState::RINGS, PreservationProof::UnchangedInput),
        Err(OperationError::DerivedEffectContract {
            issue: "unchanged-input proof failed",
            ..
        })
    ));
}

#[test]
#[cfg(feature = "op-contracts")]
fn leaf_append_proof_rejects_mapping_and_output_corruption_at_runtime_boundary() {
    let source = molecule();
    let before = source.clone();
    let operation = spec(
        "leaf_append_audit",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::RINGS,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    for case in 0..7 {
        let mut topology = source.topology().clone();
        topology
            .atoms
            .push(Atom::from_spec(AtomId::new(2), AtomSpec::new(Element::H)));
        topology.bonds.push(Bond::from_spec(
            BondId::new(1),
            BondSpec::new(AtomId::new(1), AtomId::new(2), BondOrder::Single),
        ));
        topology.adjacency = cosmolkit_model::AdjacencyList::from_topology(3, &topology.bonds);
        let mut mapping = TopologyMapping::with_appended(2, 1, 1, 1);
        let expected_issue = match case {
            0 => None,
            1 => {
                topology.atoms.pop();
                topology.bonds.pop();
                Some("leaf-atom-append mapping is invalid")
            }
            2 => {
                topology.bonds.pop();
                Some("leaf-atom-append mapping is invalid")
            }
            3 => {
                mapping.atoms.old_to_new.clear();
                Some("leaf-atom-append mapping is invalid")
            }
            4 => {
                mapping.atoms.old_to_new[0] = None;
                mapping.atoms.new_to_old[0] = None;
                Some("leaf-atom-append proof failed")
            }
            5 => {
                topology.atoms[2] = Atom::from_spec(AtomId::new(2), AtomSpec::new(Element::HE));
                Some("leaf-atom-append proof failed")
            }
            _ => {
                topology.bonds[1] = Bond::from_spec(
                    BondId::new(1),
                    BondSpec::new(AtomId::new(2), AtomId::new(1), BondOrder::Single),
                );
                None // Ring preservation is independent of endpoint orientation.
            }
        };
        let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
        // Inject faulty detached outputs directly into the runtime's private
        // test boundary, without asking a chemistry owner to audit them.
        parts.topology = WorkingBlock::Installed(topology);
        parts.topology_mapping = Some(mapping);
        let result =
            parts.prove_preserved_runtime(DerivedState::RINGS, PreservationProof::LeafAtomAppend);
        match expected_issue {
            None => result.unwrap(),
            Some(expected) => assert!(
                matches!(result,
                Err(OperationError::DerivedEffectContract { issue, .. }) if issue == expected),
                "case {case}: {result:?}"
            ),
        }
        assert_eq!(source.topology(), before.topology());
        assert!(Arc::ptr_eq(
            &source.topology_arc_runtime(),
            &before.topology_arc_runtime()
        ));
    }
}

#[test]
#[cfg(feature = "op-contracts")]
fn unchanged_input_proof_preserves_nan_bits_and_rejects_real_coordinate_changes() {
    let source = molecule();
    // Match the dimension metadata established by the real Molecule constructor;
    // minimal-runtime fixtures intentionally do not perform that normalization.
    let mut coordinates = CoordinateBlock {
        source_coordinate_dim: Some(cosmolkit_model::CoordinateDimension::ThreeD),
        ..Default::default()
    };
    coordinates
        .conformers_3d
        .push(cosmolkit_model::Conformer3D::new(
            9,
            vec![[f64::from_bits(0x7ff8_0000_0000_0001), 0.0, 1.0]; 2],
            true,
        ));
    let source = Molecule::from_parts(
        source.topology().clone(),
        coordinates,
        source.properties().clone(),
    )
    .unwrap();
    let access = BlockAccess::new(
        BlockSet::NONE,
        all_effect_access().write().union(BlockSet::COORDINATES),
    );
    let operation = spec(
        "unchanged_nan",
        MoleculeOpOutput::Single,
        access,
        effects(
            DerivedState::NONE,
            DerivedState::COORDINATES,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    let mut shared = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    shared
        .prove_preserved_runtime(DerivedState::COORDINATES, PreservationProof::UnchangedInput)
        .unwrap();
    assert!(matches!(shared.coordinates, WorkingBlock::Shared));
    for (proof, issue) in [
        (
            PreservationProof::UnchangedInput,
            "unchanged-input proof failed",
        ),
        (
            PreservationProof::StructureTagAssignment {
                clear_stereochem_done: false,
            },
            "structure-tag-assignment proof failed",
        ),
    ] {
        for mutation in 0..5 {
            let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
            let mut candidate = std::mem::take(parts.blocks_runtime().unwrap().coordinates.write());
            match mutation {
                0 => {}
                1 => {
                    candidate.conformers_3d[0].coordinates_mut()[0][0] =
                        f64::from_bits(0x7ff8_0000_0000_0002)
                }
                2 => candidate.conformers_3d[0].coordinates_mut()[0][1] = -0.0,
                3 => candidate.conformers_3d[0].coordinates_mut()[0][2] = 2.0,
                4 => {
                    candidate.source_coordinate_dim =
                        Some(cosmolkit_model::CoordinateDimension::TwoD)
                }
                _ => unreachable!(),
            }
            parts
                .blocks_runtime()
                .unwrap()
                .coordinates
                .replace(candidate);
            let result = parts.prove_preserved_runtime(DerivedState::COORDINATES, proof);
            if mutation == 0 {
                result.unwrap();
            } else {
                assert!(
                    matches!(result, Err(OperationError::DerivedEffectContract { issue: actual, .. }) if actual == issue),
                    "mutation {mutation}, proof {proof:?}"
                );
            }
        }
    }
}

#[test]
#[cfg(all(feature = "op-contracts", feature = "runtime-invariants"))]
fn sanitize_coordinate_proof_accepts_orientation_but_rejects_rewiring_and_new_identity() {
    let topology = TopologyBlock::try_from_parts(
        vec![atom(0), atom(1), atom(2)],
        vec![Bond::from_spec(
            BondId::new(0),
            BondSpec::new(AtomId::new(0), AtomId::new(1), BondOrder::Single),
        )],
        Vec::new(),
        Vec::new(),
    )
    .unwrap();
    let source = Molecule::from_parts(
        topology,
        CoordinateBlock::default(),
        MoleculeProperties::default(),
    )
    .unwrap();
    let operation = spec(
        "sanitize-coordinate-proof",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::COORDINATES,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    for (id, begin, end, allowed) in [(0, 1, 0, true), (0, 2, 0, false), (1, 1, 0, false)] {
        let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
        let mut candidate = std::mem::take(parts.blocks_runtime().unwrap().topology.write());
        candidate.bonds[0] = Bond::from_spec(
            BondId::new(id),
            BondSpec::new(AtomId::new(begin), AtomId::new(end), BondOrder::Dative),
        );
        // Rebuild adjacency so the rewiring control is internally consistent;
        // rejection must come from changed identity, not malformed adjacency.
        candidate.adjacency =
            cosmolkit_model::AdjacencyList::from_topology(candidate.atoms.len(), &candidate.bonds);
        parts.blocks_runtime().unwrap().topology.replace(candidate);
        let installation = parts.validate_candidate_invariants();
        if id != 0 {
            // Row identity is rejected by structural validation even before
            // a preservation proof can inspect the candidate.
            assert_eq!(
                installation,
                Err(OperationError::InvalidTopology(
                    cosmolkit_model::TopologyValidationError::BondIdMismatch {
                        position: 0,
                        id: BondId::new(id),
                    }
                ))
            );
            continue;
        }
        installation.unwrap();
        let result = parts.prove_preserved_runtime(
            DerivedState::COORDINATES,
            PreservationProof::SanitizeTopologyState,
        );
        if allowed || !OPERATION_CONTRACTS_ENABLED {
            assert_eq!(result, Ok(()));
        } else {
            assert!(matches!(
                result,
                Err(OperationError::DerivedEffectContract {
                    issue: "sanitize topology-identity and coordinate-preservation proof failed",
                    ..
                })
            ));
        }
    }
}

#[test]
#[cfg(not(feature = "op-contracts"))]
fn preservation_without_contracts_records_effects_without_inspecting_blocks() {
    let source = molecule();
    let access = BlockAccess::new(BlockSet::NONE, BlockSet::COORDINATES);
    let operation = spec(
        "unchecked_preservation",
        MoleculeOpOutput::Single,
        access,
        effects(
            DerivedState::NONE,
            DerivedState::COORDINATES,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    parts.coordinates = WorkingBlock::CheckedOut;
    // A diagnostic would inspect this checked-out block and return an error.
    // Default-mode bookkeeping neither reads it nor allocates a snapshot.
    parts
        .prove_preserved_runtime(DerivedState::COORDINATES, PreservationProof::UnchangedInput)
        .unwrap();
    assert_eq!(parts.effect_trace.preserved, DerivedState::COORDINATES);
    assert!(matches!(parts.derived_cache, WorkingBlock::Shared));
    // Removing diagnostics does not permit an incomplete transaction to commit.
    assert!(matches!(
        parts.finish(),
        Err(OperationError::IncompleteCommit {
            block: "coordinates",
            ..
        })
    ));
}

#[test]
#[cfg(feature = "cap-forcefields")]
fn mmff_preservation_keeps_cow_and_coordinate_bits_in_both_modes() {
    let source = molecule();
    let mut properties = source.properties().clone();
    properties
        .set_computed_prop("_MMFFSanitized", 1_i32)
        .unwrap();
    let mut coordinates = CoordinateBlock::default();
    coordinates
        .conformers_3d
        .push(cosmolkit_model::Conformer3D::new(
            0,
            vec![[f64::from_bits(0x7ff8_0000_0000_0001), 0.0, 1.0]; 2],
            true,
        ));
    let source = Molecule::from_parts(source.topology().clone(), coordinates, properties).unwrap();
    let peer = source.clone();
    let access = BlockAccess::new(
        BlockSet::NONE,
        all_effect_access().write().union(BlockSet::COORDINATES),
    );
    let operation = spec(
        "mmff_cow",
        MoleculeOpOutput::Single,
        access,
        effects(
            DerivedState::NONE,
            DerivedState::COORDINATES,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    for mutation in 0..4 {
        let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
        let topology = std::mem::take(parts.blocks_runtime().unwrap().topology.write());
        parts.blocks_runtime().unwrap().topology.replace(topology);
        let properties = std::mem::take(parts.blocks_runtime().unwrap().properties.write());
        parts
            .blocks_runtime()
            .unwrap()
            .properties
            .replace(properties);
        let cache = std::mem::take(parts.blocks_runtime().unwrap().derived_cache.write());
        parts.blocks_runtime().unwrap().derived_cache.replace(cache);
        let mut coordinates = std::mem::take(parts.blocks_runtime().unwrap().coordinates.write());
        match mutation {
            0 => {}
            1 => {
                coordinates.conformers_3d[0].coordinates_mut()[0][0] =
                    f64::from_bits(0x7ff8_0000_0000_0002)
            }
            2 => coordinates.conformers_3d[0].coordinates_mut()[0][1] = -0.0,
            3 => coordinates.conformers_3d[0].coordinates_mut()[0][2] = 2.0,
            _ => unreachable!(),
        }
        let expected_bits: Vec<_> = coordinates.conformers_3d[0]
            .coordinates()
            .iter()
            .flatten()
            .map(|x| x.to_bits())
            .collect();
        parts
            .blocks_runtime()
            .unwrap()
            .coordinates
            .replace(coordinates);
        parts
            .prove_preserved_runtime(
                DerivedState::COORDINATES,
                PreservationProof::MmffPreparedOptimization,
            )
            .unwrap();
        assert!(matches!(parts.topology, WorkingBlock::Shared));
        assert!(matches!(parts.properties, WorkingBlock::Shared));
        assert!(matches!(parts.derived_cache, WorkingBlock::Shared));
        assert_eq!(
            matches!(parts.coordinates, WorkingBlock::Shared),
            mutation == 0
        );
        let actual_bits: Vec<_> = parts.current_coordinates_candidate().unwrap().conformers_3d[0]
            .coordinates()
            .iter()
            .flatten()
            .map(|x| x.to_bits())
            .collect();
        assert_eq!(actual_bits, expected_bits);
        assert!(Arc::ptr_eq(
            &source.coordinates_arc_runtime(),
            &peer.coordinates_arc_runtime()
        ));
        assert_eq!(
            source.conformers_3d()[0].coordinates()[0][0].to_bits(),
            0x7ff8_0000_0000_0001
        );
        assert_eq!(
            source.conformers_3d()[0].coordinates()[0][1].to_bits(),
            0.0f64.to_bits()
        );
    }
}

#[test]
#[cfg(feature = "op-contracts")]
fn completion_reports_each_missing_category_then_accepts_all() {
    let operation = spec(
        "complete",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::VALENCE,
            DerivedState::RING_FAMILIES,
            DerivedState::RINGS,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    let source = molecule();
    let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    let properties = std::mem::take(parts.blocks_runtime().unwrap().properties.write());
    parts
        .blocks_runtime()
        .unwrap()
        .properties
        .replace(properties);
    assert!(matches!(
        parts.validate_effect_completion(),
        Err(OperationError::DerivedEffectContract {
            action: "recompute",
            states: DerivedState::VALENCE,
            ..
        })
    ));
    parts
        .mark_cache_updated_runtime(DerivedState::VALENCE)
        .unwrap();
    assert!(matches!(
        parts.validate_effect_completion(),
        Err(OperationError::DerivedEffectContract {
            action: "preserve",
            states: DerivedState::RING_FAMILIES,
            ..
        })
    ));
    parts
        .prove_preserved_runtime(
            DerivedState::RING_FAMILIES,
            PreservationProof::UnchangedInput,
        )
        .unwrap();
    assert!(matches!(
        parts.validate_effect_completion(),
        Err(OperationError::DerivedEffectContract {
            action: "invalidate",
            states: DerivedState::RINGS,
            ..
        })
    ));
    parts.clear_cache_runtime(DerivedState::RINGS).unwrap();
    assert!(matches!(
        parts.validate_effect_completion(),
        Err(OperationError::CipStateContract {
            issue: "CIP policy was not applied",
            ..
        })
    ));
    parts.apply_cip_policy_runtime().unwrap();
    assert_eq!(parts.validate_effect_completion(), Ok(()));
}

fn cip_source() -> Molecule {
    let mut source = molecule();
    let mut topology = source.topology().clone();
    topology.atoms[0].set_prop("_CIPCode", "R").unwrap();
    topology.atoms[0]
        .set_computed_prop("_CIPNeighborOrder", "1")
        .unwrap();
    topology.bonds[0]
        .set_computed_prop("_CIPNeighborOrder", "0")
        .unwrap();
    let mut properties = source.properties().clone();
    properties
        .set_computed_prop("_CIPComputed", "true")
        .unwrap();
    properties.set_prop("ordinary", "kept").unwrap();
    source = Molecule::from_parts(topology, CoordinateBlock::default(), properties).unwrap();
    source
}

#[test]
#[cfg(feature = "op-contracts")]
fn cip_preserve_accepts_equal_state_and_rejects_changed_observable_state() {
    let source = cip_source();
    let operation = spec(
        "cip-preserve",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    let mut unchanged = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    unchanged.apply_cip_policy_runtime().unwrap();

    let mut changed = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    let mut topology = std::mem::take(changed.blocks_runtime().unwrap().topology.write());
    topology.atoms[0].set_prop("_CIPCode", "S").unwrap();
    changed.blocks_runtime().unwrap().topology.replace(topology);
    assert_eq!(
        changed.apply_cip_policy_runtime(),
        Err(OperationError::CipStateContract {
            operation: "cip-preserve",
            policy: CipStatePolicy::Preserve,
            issue: "candidate changed CIP-observable state",
        })
    );
    assert!(!changed.effect_trace.cip_applied);
}

#[test]
fn cip_clear_removes_computed_members_only_and_is_atomic() {
    let source = cip_source();
    let operation = spec(
        "cip-clear",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::ClearComputed,
    );
    let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    parts.apply_cip_policy_runtime().unwrap();
    let output = parts.finish().unwrap();
    assert_eq!(
        output.topology().atoms[0].prop("_CIPCode"),
        Some(&cosmolkit_model::PropertyValue::from("R"))
    );
    assert_eq!(output.topology().atoms[0].prop("_CIPNeighborOrder"), None);
    assert_eq!(output.topology().bonds[0].prop("_CIPNeighborOrder"), None);
    assert_eq!(output.properties().prop("_CIPComputed"), None);
    assert_eq!(
        output.properties().prop("ordinary"),
        Some(&cosmolkit_model::PropertyValue::String("kept".into()))
    );
    assert_eq!(
        source.topology().atoms[0].prop("_CIPNeighborOrder"),
        Some(&cosmolkit_model::PropertyValue::from("1"))
    );

    let denied = spec(
        "cip-clear-denied",
        MoleculeOpOutput::Single,
        BlockAccess::new(BlockSet::NONE, BlockSet::TOPOLOGY),
        effects(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::ClearComputed,
    );
    #[cfg(feature = "op-contracts")]
    assert!(matches!(
        OpParts::<EffectsAccess>::validate_effect_contract(denied),
        Err(OperationError::CipStateContract { .. })
    ));
}

#[test]
#[cfg(feature = "op-contracts")]
fn cip_assignment_proof_preserves_unowned_typed_property_state_and_order() {
    let operation = spec(
        "with_cip_labels_with_options",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::RINGS,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Assign,
    );
    // Exercise both row kinds and each independent unowned property dimension.
    // Case zero changes only owned keys, including their insertion order.
    for bond_row in [false, true] {
        for change in 0..=5 {
            let mut topology = molecule().topology().clone();
            macro_rules! seed {
                ($row:expr) => {{
                    let row = $row;
                    row.set_prop("first", "1").unwrap();
                    row.set_prop("_CIPCode", "old").unwrap();
                    row.set_computed_prop("_CIPNeighborOrder", "[0]").unwrap();
                    row.set_prop("last", "2").unwrap();
                }};
            }
            if bond_row {
                seed!(&mut topology.bonds[0]);
            } else {
                seed!(&mut topology.atoms[0]);
            }
            let source = Molecule::from_parts(
                topology,
                CoordinateBlock::default(),
                MoleculeProperties::default(),
            )
            .unwrap();
            let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
            let mut candidate = std::mem::take(parts.blocks_runtime().unwrap().topology.write());
            macro_rules! edit {
                ($row:expr) => {{
                    let row = $row;
                    row.clear_prop("_CIPCode");
                    row.set_prop("_CIPCode", "R").unwrap();
                    row.set_computed_prop("_CIPNeighborOrder", "[1,0]").unwrap();
                    match change {
                        0 => {}
                        1 => {
                            row.set_prop("first", "different").unwrap();
                        }
                        2 => {
                            row.set_prop("first", cosmolkit_model::PropertyValue::Int(1))
                                .unwrap();
                        }
                        3 => {
                            row.set_computed_prop("first", "1").unwrap();
                        }
                        4 => {
                            row.clear_prop("first");
                            row.set_prop("first", "1").unwrap();
                        }
                        5 => {
                            row.clear_prop("last");
                        }
                        _ => unreachable!(),
                    }
                }};
            }
            if bond_row {
                edit!(&mut candidate.bonds[0]);
            } else {
                edit!(&mut candidate.atoms[0]);
            }
            parts.blocks_runtime().unwrap().topology.replace(candidate);
            let result = parts.prove_preserved_runtime(
                DerivedState::RINGS,
                PreservationProof::CipLabelAssignment,
            );
            if change == 0 {
                result.unwrap();
            } else {
                assert!(
                    matches!(
                        result,
                        Err(OperationError::DerivedEffectContract {
                            issue: "CIP-label assignment changed state outside its declared fields",
                            ..
                        })
                    ),
                    "bond_row={bond_row}, change={change}: {result:?}"
                );
            }
        }
    }
}

#[test]
#[cfg(feature = "op-contracts")]
fn cip_assign_requires_exact_operation_authority_and_assignment_evidence() {
    for method in ["wrong", "with_cip_labels_with_options"] {
        let access = if method == "wrong" {
            all_effect_access()
        } else {
            BlockAccess::new(BlockSet::NONE, BlockSet::TOPOLOGY)
        };
        let operation = spec(
            method,
            MoleculeOpOutput::Single,
            access,
            effects(
                DerivedState::NONE,
                DerivedState::NONE,
                DerivedState::NONE,
                DerivedState::NONE,
            ),
            CipStatePolicy::Assign,
        );
        assert!(matches!(
            OpParts::<EffectsAccess>::validate_effect_contract(operation),
            Err(OperationError::CipStateContract { .. })
        ));
    }

    let operation = spec(
        "with_cip_labels_with_options",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Assign,
    );
    let source = molecule();
    let mut missing = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    assert!(matches!(
        missing.apply_cip_policy_runtime(),
        Err(OperationError::CipStateContract {
            issue: "assignment did not install computed _CIPComputed evidence",
            ..
        })
    ));
    let mut assigned = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    let mut properties = std::mem::take(assigned.blocks_runtime().unwrap().properties.write());
    // CIPLabeler.cpp installs a BoolTag true, not the text "true".
    properties.set_computed_prop("_CIPComputed", true).unwrap();
    assigned
        .blocks_runtime()
        .unwrap()
        .properties
        .replace(properties);
    assigned.apply_cip_policy_runtime().unwrap();
    let mut wrong_type = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    let mut properties = std::mem::take(wrong_type.blocks_runtime().unwrap().properties.write());
    properties
        .set_computed_prop("_CIPComputed", "true")
        .unwrap();
    wrong_type
        .blocks_runtime()
        .unwrap()
        .properties
        .replace(properties);
    assert!(matches!(
        wrong_type.apply_cip_policy_runtime(),
        Err(OperationError::CipStateContract { .. })
    ));
}

#[test]
#[cfg(feature = "op-contracts")]
fn cip_assignment_selection_and_completion_check_actual_candidate_state() {
    use cosmolkit_model::CipAssignmentCompletion::{Completed, Interrupted};
    let operation = spec(
        "with_cip_labels_with_options",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Assign,
    );
    let source = molecule();
    // Cover both row kinds, marker truth/computedness, deduplicated full
    // selections, completed partial selections and actual interrupted output.
    for completion in [Completed, Interrupted] {
        for full in [false, true] {
            for marker in [None, Some(false), Some(true)] {
                let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
                if let Some(value) = marker {
                    let mut properties =
                        std::mem::take(parts.blocks_runtime().unwrap().properties.write());
                    properties.set_computed_prop("_CIPComputed", value).unwrap();
                    parts
                        .blocks_runtime()
                        .unwrap()
                        .properties
                        .replace(properties);
                }
                let atoms: Vec<_> = if full {
                    source
                        .topology()
                        .atoms
                        .iter()
                        .map(|a| a.id())
                        .chain([AtomId::new(0)])
                        .collect()
                } else {
                    vec![AtomId::new(0)]
                };
                let bonds: Vec<_> = if full {
                    source.topology().bonds.iter().map(|b| b.id()).collect()
                } else {
                    vec![]
                };
                let result = parts.validate_cip_assignment_runtime(&atoms, &bonds, completion);
                let expected = if full && completion == Completed {
                    marker == Some(true)
                } else {
                    marker.is_none()
                };
                assert_eq!(
                    result.is_ok(),
                    expected,
                    "{completion:?} full={full} marker={marker:?}: {result:?}"
                );
                if expected {
                    parts.apply_cip_policy_runtime().unwrap();
                }
            }
        }
    }
    for bond_row in [false, true] {
        let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
        let mut topology = std::mem::take(parts.blocks_runtime().unwrap().topology.write());
        if bond_row {
            topology.bonds[0].set_prop("_CIPCode", "E").unwrap();
        } else {
            topology.atoms[1].set_prop("_CIPCode", "R").unwrap();
        }
        parts.blocks_runtime().unwrap().topology.replace(topology);
        assert!(matches!(
            parts.validate_cip_assignment_runtime(&[AtomId::new(0)], &[], Completed),
            Err(OperationError::CipStateContract {
                issue: "CIP assignment changed an unselected atom"
                    | "CIP assignment changed an unselected bond",
                ..
            })
        ));
    }
    let mut uncomputed = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
    let mut properties = std::mem::take(uncomputed.blocks_runtime().unwrap().properties.write());
    properties.set_prop("_CIPComputed", true).unwrap();
    uncomputed
        .blocks_runtime()
        .unwrap()
        .properties
        .replace(properties);
    assert!(
        uncomputed
            .validate_cip_assignment_runtime(&[], &[], Completed)
            .is_err()
    );
}

#[test]
#[cfg(feature = "op-contracts")]
fn tautomer_transition_guard_is_exact_and_single_output_cannot_apply_it() {
    let valid = spec(
        "enumerate_tautomers_with_params",
        MoleculeOpOutput::Multiple,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::TautomerSourceTransition,
    );
    assert_eq!(
        OpParts::<EffectsAccess>::validate_effect_contract(valid),
        Ok(())
    );
    for (method, output, access) in [
        ("wrong", MoleculeOpOutput::Multiple, all_effect_access()),
        (
            "enumerate_tautomers_with_params",
            MoleculeOpOutput::Single,
            all_effect_access(),
        ),
        (
            "enumerate_tautomers_with_params",
            MoleculeOpOutput::Multiple,
            BlockAccess::new(BlockSet::NONE, BlockSet::TOPOLOGY),
        ),
    ] {
        let invalid = spec(
            method,
            output,
            access,
            effects(
                DerivedState::NONE,
                DerivedState::NONE,
                DerivedState::NONE,
                DerivedState::NONE,
            ),
            CipStatePolicy::TautomerSourceTransition,
        );
        assert!(matches!(
            OpParts::<EffectsAccess>::validate_effect_contract(invalid),
            Err(OperationError::CipStateContract { .. })
        ));
    }
}

#[cfg(feature = "cap-reaction")]
#[test]
#[cfg(feature = "op-contracts")]
fn reaction_source_transition_rejects_other_runtime_shapes() {
    let blocks = BlockSet::TOPOLOGY
        .union(BlockSet::COORDINATES)
        .union(BlockSet::PROPERTIES)
        .union(BlockSet::DERIVED_CACHE);
    for method in [
        "reaction_products_with_params",
        "reaction_products_from_inputs",
        "apply_reaction_with_params",
    ] {
        let good = crate::ops::MOLECULE_OPS
            .iter()
            .copied()
            .find(|spec| spec.method == method)
            .unwrap();
        assert_eq!(good.cip_state, CipStatePolicy::ReactionSourceTransition);
        assert!(OpParts::<EffectsAccess>::validate_effect_contract(good).is_ok());
        for case in 0..10 {
            let mut bad = *good;
            match case {
                0 => bad.method = "other_operation",
                1 => bad.output = MoleculeOpOutput::LazyMultiple,
                2 => bad.kind = MoleculeOpKind::Weak,
                3 => bad.requires_mapping = MappingRequirement::Identity,
                4 => bad.requires_mapping = MappingRequirement::None,

                5 => bad.access = BlockAccess::new(BlockSet::TOPOLOGY, blocks),
                6 => {
                    bad.access =
                        BlockAccess::new(BlockSet::NONE, blocks.difference(BlockSet::TOPOLOGY))
                }
                7 => {
                    bad.access =
                        BlockAccess::new(BlockSet::NONE, blocks.difference(BlockSet::COORDINATES))
                }
                8 => {
                    bad.access =
                        BlockAccess::new(BlockSet::NONE, blocks.difference(BlockSet::PROPERTIES))
                }
                9 => {
                    bad.access =
                        BlockAccess::new(BlockSet::NONE, blocks.difference(BlockSet::DERIVED_CACHE))
                }

                _ => unreachable!(),
            }
            let error =
                OpParts::<EffectsAccess>::validate_effect_contract(Box::leak(Box::new(bad)))
                    .expect_err("illegal reaction policy must be rejected");
            if case == 9 {
                // Declared cache effects require write authority and are
                // checked before the independent CIP policy allow-list.
                assert!(
                    matches!(error, OperationError::DerivedEffectContract { .. }),
                    "{method}: {error:?}"
                );
            } else {
                assert!(
                    matches!(error, OperationError::CipStateContract { .. }),
                    "{method}: case {case}: {error:?}"
                );
            }
        }
    }
}

#[test]
fn source_shape_keeps_effect_authority_private_and_domain_free() {
    fn contains_exact_callable(source: &str, name: &str) -> bool {
        source.match_indices(name).any(|(start, _)| {
            let before_is_ident = source[..start]
                .chars()
                .next_back()
                .is_some_and(|ch| ch == '_' || ch.is_alphanumeric());
            let end = start + name.len();
            let after_is_ident = source[end..]
                .chars()
                .next()
                .is_some_and(|ch| ch == '_' || ch.is_alphanumeric());
            !before_is_ident && !after_is_ident && source[end..].trim_start().starts_with('(')
        })
    }

    let context = include_str!("../../src/ops/context.rs");
    let molecule = include_str!("../../src/molecule.rs");
    let manifest = include_str!("../../Cargo.toml");
    assert!(context.contains("struct EffectTrace"));
    assert!(context.contains("fn validate_effect_contract"));
    assert!(context.contains("fn clear_cache_runtime"));
    assert!(!context.contains("pub struct EffectTrace"));
    assert!(!context.contains("pub fn clear_cache"));
    assert!(!molecule.contains("pub struct DerivedCacheBlock"));
    assert!(!manifest.contains("cosmolkit ="));
    assert!(!context.contains("cosmolkit_core::"));
    for required_proof_text in [
        "atoms_only_change_kekulize_fields",
        "bonds_only_change_kekulize_fields",
        "kekulize-bond-assignment proof failed",
        "sanitize topology-identity and coordinate-preservation proof failed",
    ] {
        assert!(context.contains(required_proof_text));
    }
    for forbidden in ["aromatize", "kekulize", "sanitize", "assign_valence"] {
        assert!(!contains_exact_callable(context, forbidden));
    }
}

#[test]
#[cfg(all(
    feature = "cap-hydrogens",
    feature = "cap-kekulize",
    feature = "cap-sanitize"
))]
#[cfg(feature = "op-contracts")]
fn add_hs_operation_defined_requires_the_exact_generated_source_transition() {
    let canonical = crate::operation_spec("with_hydrogens_with_params").unwrap();
    assert_eq!(
        OpParts::<EffectsAccess>::validate_effect_contract(canonical),
        Ok(())
    );
    for mutation in 0..8 {
        let mut changed = *canonical;
        match mutation {
            0 => changed.method = "other_add_hs",
            1 => changed.output = MoleculeOpOutput::Multiple,
            2 => changed.kind = MoleculeOpKind::Weak,
            3 => changed.requires_mapping = MappingRequirement::Identity,
            4 => changed.requires_mapping = MappingRequirement::None,
            5 => changed.cip_state = CipStatePolicy::Preserve,
            6 => changed.access = BlockAccess::new(BlockSet::TOPOLOGY, canonical.access.write()),
            7 => {
                changed.access = BlockAccess::new(
                    BlockSet::NONE,
                    BlockSet::TOPOLOGY
                        .union(BlockSet::PROPERTIES)
                        .union(BlockSet::DERIVED_CACHE),
                )
            }
            _ => unreachable!(),
        }
        assert!(
            matches!(
                OpParts::<EffectsAccess>::validate_effect_contract(Box::leak(Box::new(changed))),
                Err(OperationError::DerivedEffectContract {
                    action: "operation_defined",
                    ..
                })
            ),
            "mutation {mutation} must not acquire source transition authority"
        );
    }
}

#[test]
#[cfg(all(
    feature = "cap-hydrogens",
    feature = "cap-kekulize",
    feature = "cap-sanitize"
))]
#[cfg(feature = "op-contracts")]
fn weak_source_valence_guards_match_exact_generated_registry_shapes() {
    for method in ["with_kekulized_bonds_with_params", "sanitize_with_params"] {
        let canonical = crate::operation_spec(method).unwrap();
        assert_eq!(
            canonical.derived_effects.operation_defined,
            DerivedState::VALENCE
        );
        assert_eq!(canonical.derived_effects.recompute, DerivedState::RINGS);
        assert_eq!(
            OpParts::<EffectsAccess>::validate_effect_contract(canonical),
            Ok(())
        );
        for mutation in 0..12 {
            let mut changed = *canonical;
            match mutation {
                0 => changed.method = "other_weak_source",
                1 => changed.kind = MoleculeOpKind::Strong,
                2 => changed.requires_mapping = MappingRequirement::Identity,
                3 => changed.output = MoleculeOpOutput::Multiple,
                4 => changed.requires_mapping = MappingRequirement::Required,
                5 => {
                    changed.cip_state = if canonical.cip_state == CipStatePolicy::Preserve {
                        CipStatePolicy::ClearComputed
                    } else {
                        CipStatePolicy::Preserve
                    }
                }
                6 => {
                    changed.access =
                        BlockAccess::new(BlockSet::COORDINATES, canonical.access.write())
                }
                7 => {
                    changed.access = BlockAccess::new(
                        BlockSet::NONE,
                        canonical.access.write().union(BlockSet::COORDINATES),
                    )
                }
                8 => changed.derived_effects.recompute = DerivedState::NONE,
                9 => changed.derived_effects.preserve = DerivedState::NONE,
                10 => changed.derived_effects.invalidate = DerivedState::NONE,
                11 => changed.derived_effects.operation_defined = DerivedState::DRAWING,
                _ => unreachable!(),
            }
            assert!(
                matches!(
                    OpParts::<EffectsAccess>::validate_effect_contract(Box::leak(Box::new(
                        changed
                    ))),
                    Err(OperationError::DerivedEffectContract { .. })
                ),
                "{method}: mutation {mutation}"
            );
        }
    }
}

#[cfg(feature = "cap-stereoisomers")]
#[test]
#[cfg(feature = "op-contracts")]
fn stereoisomer_source_transition_rejects_other_runtime_shapes() {
    let blocks = BlockSet::TOPOLOGY
        .union(BlockSet::COORDINATES)
        .union(BlockSet::PROPERTIES)
        .union(BlockSet::DERIVED_CACHE);
    let good = spec(
        "enumerate_stereoisomers_with_options",
        MoleculeOpOutput::LazyMultiple,
        BlockAccess::new(BlockSet::NONE, blocks),
        effects(
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::StereoisomerSourceTransition,
    );
    assert!(OpParts::<EffectsAccess>::validate_effect_contract(good).is_ok());
    let mut callback = *good;
    callback.method = "enumerate_stereoisomers_with_random_bits";
    assert!(
        OpParts::<EffectsAccess>::validate_effect_contract(Box::leak(Box::new(callback))).is_ok()
    );
    for case in 0..10 {
        let mut bad = *good;
        match case {
            0 => bad.method = "other_operation",
            1 => bad.output = MoleculeOpOutput::Single,
            2 => bad.output = MoleculeOpOutput::Multiple,
            3 => bad.kind = MoleculeOpKind::Strong,
            4 => bad.requires_mapping = MappingRequirement::Identity,
            5 => bad.requires_mapping = MappingRequirement::Identity,
            6 => bad.access = BlockAccess::new(BlockSet::TOPOLOGY, blocks),
            7 => {
                bad.access =
                    BlockAccess::new(BlockSet::NONE, blocks.difference(BlockSet::COORDINATES))
            }
            8 => {
                bad.access = BlockAccess::new(BlockSet::NONE, blocks.difference(BlockSet::TOPOLOGY))
            }
            9 => {
                bad.access =
                    BlockAccess::new(BlockSet::NONE, blocks.difference(BlockSet::PROPERTIES))
            }

            _ => unreachable!(),
        }
        assert!(
            matches!(
                OpParts::<EffectsAccess>::validate_effect_contract(Box::leak(Box::new(bad))),
                Err(OperationError::CipStateContract { .. })
            ),
            "accepted illegal source policy case {case}"
        );
    }
}

#[test]
#[cfg(feature = "op-contracts")]
fn stereo_cleanup_proof_allows_only_exact_ring_partner_deletion() {
    let operation = spec(
        "stereo_cleanup_proof",
        MoleculeOpOutput::Single,
        all_effect_access(),
        effects(
            DerivedState::NONE,
            DerivedState::RINGS,
            DerivedState::NONE,
            DerivedState::NONE,
        ),
        CipStatePolicy::Preserve,
    );
    for change in 0..=5 {
        let mut topology = molecule().topology().clone();
        topology.atoms[0]
            .set_computed_prop(
                "_ringStereoAtoms",
                cosmolkit_model::PropertyValue::IntVector(vec![2]),
            )
            .unwrap();
        topology.atoms[0]
            .set_computed_prop("unowned", "retain")
            .unwrap();
        let source = Molecule::from_parts(
            topology,
            CoordinateBlock::default(),
            MoleculeProperties::default(),
        )
        .unwrap();
        let mut parts = OpParts::<EffectsAccess>::new(&source, operation).unwrap();
        let mut candidate = std::mem::take(parts.blocks_runtime().unwrap().topology.write());
        match change {
            0 => {
                candidate.atoms[0].clear_prop("_ringStereoAtoms").unwrap();
            }
            1 => {
                candidate.atoms[0]
                    .set_prop(
                        "_ringStereoAtoms",
                        cosmolkit_model::PropertyValue::IntVector(vec![1]),
                    )
                    .unwrap();
            }
            2 => {
                candidate.atoms[1]
                    .set_prop(
                        "_ringStereoAtoms",
                        cosmolkit_model::PropertyValue::IntVector(vec![1]),
                    )
                    .unwrap();
            }
            3 => {
                candidate.atoms[0].clear_prop("_ringStereoAtoms").unwrap();
                candidate.atoms[0].clear_prop("unowned").unwrap();
            }
            4 => {
                candidate.atoms[0].clear_prop("_ringStereoAtoms").unwrap();
                candidate.atoms[0]
                    .set_prop(
                        "__computedProps",
                        cosmolkit_model::PropertyValue::StringVector(vec![]),
                    )
                    .unwrap();
            }
            5 => {
                candidate.atoms[0].clear_prop("_ringStereoAtoms").unwrap();
                candidate.atoms[0].set_formal_charge(1);
            }
            _ => unreachable!(),
        }
        parts.blocks_runtime().unwrap().topology.replace(candidate);
        let result =
            parts.prove_preserved_runtime(DerivedState::RINGS, PreservationProof::StereoCleanup);
        if change == 0 {
            result.unwrap();
        } else {
            assert!(
                matches!(result, Err(OperationError::DerivedEffectContract { .. })),
                "change={change}: {result:?}"
            );
        }
    }
}
