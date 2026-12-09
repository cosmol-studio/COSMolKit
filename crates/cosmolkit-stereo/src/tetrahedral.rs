//! Project-native stereo reads adapted from preserved d892 source.
use cosmolkit_core::{
    PotentialStereoCenter, PotentialStereoDescriptor, PotentialStereoParams,
    PotentialStereoSpecified, PotentialStereoType, potential_stereo,
};
use cosmolkit_core::{RingInfo, ValenceAssignment};
use cosmolkit_model::{
    AtomId, BondId, LigandRef, TetrahedralStereo, TopologyBlock, TopologyValidationError,
};
use cosmolkit_types::{BondOrder, ChiralTag};

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum StereoReadError {
    #[error(transparent)]
    InvalidTopology(#[from] TopologyValidationError),
    #[error("valence preparation failed: {0}")]
    Valence(#[from] cosmolkit_core::ValenceError),
    #[error("ring preparation failed: {0}")]
    Rings(#[from] cosmolkit_core::RingFindingError),
    #[error("potential stereo perception failed: {0}")]
    PotentialStereo(#[from] cosmolkit_core::PotentialStereoError),
    #[error("CIP label assignment failed: {0}")]
    CipLabeler(#[from] crate::CipLabelerError),
    #[error("CIP label property conversion failed: {0}")]
    PropertyString(#[from] cosmolkit_core::PropertyStringError),
    #[error("CIP label at {atom:?} is not UTF-8: {source}")]
    CipLabelEncoding {
        atom: AtomId,
        #[source]
        source: std::string::FromUtf8Error,
    },
}

pub fn tetrahedral_stereo(
    topology: &TopologyBlock,
    source_valence: Option<&ValenceAssignment>,
    source_rings: Option<&RingInfo>,
    include_unassigned: bool,
) -> Result<Vec<TetrahedralStereo>, StereoReadError> {
    let (valence, rings) =
        crate::chiral_centers::prepare_chiral_state(topology, source_valence, source_rings)?;
    let perception = potential_stereo(
        topology,
        &valence,
        &rings,
        &PotentialStereoParams::default(),
    )?;
    let mut result = Vec::new();
    // RDKit✔️✔️:       for si in itms:
    // RDKit✔️✔️:         if si.type == StereoType.Atom_Tetrahedral and (includeUnassigned or si.specified
    // RDKit✔️✔️:                                                        == StereoSpecified.Specified):
    // Reuse modern perception without computing CIP labels. Ordered ligands
    // are COSMolKit's value convention: a Specified flag without a tetrahedral
    // CW/CCW descriptor cannot supply an orientation (e.g. retained PDB
    // _chiralPermutation after residue chirality cleanup). Treat that result
    // as undetermined here without altering the source perception or topology.
    for info in perception.stereo {
        if info.stereo_type != PotentialStereoType::AtomTetrahedral {
            continue;
        }
        let PotentialStereoCenter::Atom(center) = info.centered_on else {
            unreachable!("tetrahedral perception uses atom identifiers");
        };
        let tag = topology.atoms[center.index()].chiral_tag();
        let determined = info.specified == PotentialStereoSpecified::Specified
            && matches!(
                info.descriptor,
                PotentialStereoDescriptor::TetrahedralClockwise
                    | PotentialStereoDescriptor::TetrahedralCounterclockwise
            )
            && matches!(tag, ChiralTag::TetrahedralCw | ChiralTag::TetrahedralCcw);
        if !include_unassigned && !determined {
            continue;
        }
        if !determined {
            result.push(TetrahedralStereo {
                center,
                ligands: None,
            });
            continue;
        }
        // RDKit FindStereo.cpp::getStereoInfo(const Atom *):
        // RDKit✔️✔️:   for (const auto &nbri : boost::make_iterator_range(mol.getAtomBonds(atom))) {
        // RDKit✔️✔️:     sinfo.controllingAtoms.push_back(bnd->getOtherAtomIdx(atom->getIdx()));
        // RDKit✔️✔️:   }
        // RDKit✔️✔️:   std::vector<unsigned> origNbrOrder = sinfo.controllingAtoms;
        // RDKit✔️✔️:     Atom::ChiralType stereo = atom->getChiralTag();
        // The stored CW/CCW tag is relative to this incident-neighbor order.
        // updateAtoms may rank-normalize the public perception descriptor
        // without reordering controllingAtoms; use perception only for center
        // eligibility, never to orient a separate ligand sequence. The existing
        // even-permutation canonicalization normalizes our value convention.
        // Cost: one degree-bounded neighbor pass, no graph copy or CIP ranking.
        let neighbors = topology.adjacency.neighbors_of(center.index());
        let hydrogens = cosmolkit_core::total_hydrogen_count_from_validated(
            topology, &*valence, center, false,
        )? as usize;
        let occupied = neighbors.len() + hydrogens;
        if !(3..=4).contains(&occupied) {
            return Err(cosmolkit_core::PotentialStereoError::InvalidAtomDegree {
                atom: center,
                degree: occupied,
            }
            .into());
        }
        let mut ligands = [LigandRef::LonePair; 4];
        for (slot, neighbor) in ligands.iter_mut().zip(neighbors) {
            *slot = LigandRef::Atom(AtomId::new(neighbor.atom_index));
        }
        for slot in &mut ligands[neighbors.len()..occupied] {
            *slot = LigandRef::ImplicitHydrogen;
        }
        match tag {
            ChiralTag::TetrahedralCw => ligands.swap(0, 1),
            ChiralTag::TetrahedralCcw => {}
            _ => unreachable!("determined tetrahedral configuration has a CW/CCW tag"),
        }
        result.push(TetrahedralStereo {
            center,
            ligands: Some(canonicalize_tetrahedral_ligands(ligands)),
        });
    }
    Ok(result)
}

fn canonicalize_tetrahedral_ligands(ligands: [LigandRef; 4]) -> [LigandRef; 4] {
    // Keep virtual positions last; even permutations preserve handedness.
    let last = if ligands.contains(&LigandRef::LonePair) {
        Some(LigandRef::LonePair)
    } else if ligands.contains(&LigandRef::ImplicitHydrogen) {
        Some(LigandRef::ImplicitHydrogen)
    } else {
        None
    };
    let both_virtual =
        ligands.contains(&LigandRef::LonePair) && ligands.contains(&LigandRef::ImplicitHydrogen);
    let mut best = None;
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let perm = [a, b, c, d];
                    if has_duplicate_indices(perm) || !is_even_permutation(perm) {
                        continue;
                    }
                    let candidate = [ligands[a], ligands[b], ligands[c], ligands[d]];
                    if last.is_some_and(|last| candidate[3] != last)
                        || (both_virtual && candidate[2] != LigandRef::ImplicitHydrogen)
                    {
                        continue;
                    }
                    if best.is_none_or(|best| candidate < best) {
                        best = Some(candidate);
                    }
                }
            }
        }
    }
    best.expect("an even permutation places virtual ligands last")
}

fn has_duplicate_indices(indices: [usize; 4]) -> bool {
    indices[0] == indices[1]
        || indices[0] == indices[2]
        || indices[0] == indices[3]
        || indices[1] == indices[2]
        || indices[1] == indices[3]
        || indices[2] == indices[3]
}

fn is_even_permutation(indices: [usize; 4]) -> bool {
    let mut inversions = 0;
    for i in 0..4 {
        for j in (i + 1)..4 {
            if indices[i] > indices[j] {
                inversions += 1;
            }
        }
    }
    inversions % 2 == 0
}

fn should_detect_double_bond_stereo(
    topology: &TopologyBlock,
    rings: Option<&RingInfo>,
    bond: BondId,
) -> bool {
    // BEGIN RDKIT CPP FUNCTION shouldDetectDoubleBondStereo (Chirality.cpp)
    // RDKit✔️✔️: bool shouldDetectDoubleBondStereo(const Bond *bond) {
    // RDKit✔️✔️:   const RingInfo *ri = bond->getOwningMol().getRingInfo();
    // RDKit✔️✔️:   return (!ri->numBondRings(bond->getIdx()) ||
    // RDKit✔️✔️:           ri->minBondRingSize(bond->getIdx()) >=
    // RDKit✔️✔️:               Chirality::minRingSizeForDoubleBondStereo);
    // RDKit✔️✔️: }
    // END RDKIT CPP FUNCTION
    // Preserve the original project caller's Double/Aromatic gate and absent
    // ring assignment branch. Queries borrow the existing indexed ring owner.
    let bond = &topology.bonds[bond.index()];
    if bond.order() != BondOrder::Double && bond.order() != BondOrder::Aromatic {
        return false;
    }
    let Some(rings) = rings else {
        return true;
    };
    rings.num_bond_rings(bond.id()) == 0 || rings.min_bond_ring_size(bond.id()) >= 8
}

pub fn perceive_stereochemistry(
    topology: &TopologyBlock,
    valence: Option<&ValenceAssignment>,
    rings: Option<&RingInfo>,
) -> Result<(), StereoReadError> {
    // COSMolKit-native source d892 stereo.rs:392. This is a read-only validation
    // query: no chiral tag, CIP descriptor or geometry is assigned.
    let _ = tetrahedral_stereo(topology, valence, rings, false)?;
    for bond in &topology.bonds {
        let _ = should_detect_double_bond_stereo(topology, rings, bond.id());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn specified_permutation_without_tetrahedral_direction_is_undetermined() {
        use cosmolkit_model::{Atom, AtomSpec, Bond, BondSpec};
        use cosmolkit_types::Element;

        // RDKit FindPotentialStereo: an unspecified four-coordinate Si with
        // _chiralPermutation=2 is Atom_Tetrahedral/Specified/None/permutation=2.
        // A retained permutation alone does not encode a CW/CCW descriptor.
        let atoms = [
            Element::SI,
            Element::F,
            Element::CL,
            Element::BR,
            Element::I,
        ]
        .into_iter()
        .enumerate()
        .map(|(index, element)| {
            let spec = AtomSpec::new(element);
            Atom::from_spec(
                AtomId::new(index),
                if index == 0 {
                    spec.with_chiral_permutation(2)
                } else {
                    spec
                },
            )
        })
        .collect();
        let bonds = (1..5)
            .map(|index| {
                Bond::from_spec(
                    BondId::new(index - 1),
                    BondSpec::new(AtomId::new(0), AtomId::new(index), BondOrder::Single),
                )
            })
            .collect();
        let topology = TopologyBlock::try_from_parts(atoms, bonds, vec![], vec![]).unwrap();
        let before = topology.clone();
        let (valence, rings) =
            crate::chiral_centers::prepare_chiral_state(&topology, None, None).unwrap();
        let perception = potential_stereo(
            &topology,
            &valence,
            &rings,
            &PotentialStereoParams::default(),
        )
        .unwrap();
        assert_eq!(perception.stereo.len(), 1);
        assert_eq!(
            perception.stereo[0].specified,
            PotentialStereoSpecified::Specified
        );
        assert_eq!(
            perception.stereo[0].descriptor,
            PotentialStereoDescriptor::None
        );
        assert_eq!(perception.stereo[0].permutation, 2);
        assert_eq!(
            tetrahedral_stereo(&topology, None, None, true).unwrap(),
            vec![TetrahedralStereo {
                center: AtomId::new(0),
                ligands: None
            }]
        );
        assert!(
            tetrahedral_stereo(&topology, None, None, false)
                .unwrap()
                .is_empty()
        );
        assert_eq!(topology, before);
    }

    #[test]
    fn tetrahedral_stereo_canonicalizes_even_ligand_permutations() {
        let base = [
            LigandRef::Atom(AtomId::new(0)),
            LigandRef::Atom(AtomId::new(2)),
            LigandRef::Atom(AtomId::new(3)),
            LigandRef::Atom(AtomId::new(4)),
        ];

        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    for d in 0..4 {
                        let perm = [a, b, c, d];
                        if has_duplicate_indices(perm) {
                            continue;
                        }
                        let candidate = [base[a], base[b], base[c], base[d]];
                        if is_even_permutation(perm) {
                            assert_eq!(canonicalize_tetrahedral_ligands(candidate), base);
                        } else {
                            assert_ne!(canonicalize_tetrahedral_ligands(candidate), base);
                        }
                    }
                }
            }
        }
    }
}
