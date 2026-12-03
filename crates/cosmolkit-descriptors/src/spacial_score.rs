//! Spacial score using the stereo preparation from RDKit's SpacialScore.py.

//
//  Copyright (c) 2023, RDKit Hackathon 2023, implemented by:
// - Arsenio Cruz
// - José-Manuel Gally
// - Axel Pahl
// - Vincenzo Palmacci
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//   * Redistributions of source code must retain the above copyright
//     notice, this list of conditions and the following disclaimer.
//   * Redistributions in binary form must reproduce the above
//     copyright notice, this list of conditions and the following
//     disclaimer in the documentation and/or other materials provided
//     with the distribution.
//   * Neither the name of Novartis Institutes for BioMedical Research Inc.
//     nor the names of its contributors may be used to endorse or promote
//     products derived from this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//

use cosmolkit_core::{
    CipRankError, PotentialStereoCenter, PotentialStereoError, PotentialStereoType,
};
use cosmolkit_model::{
    AtomId, Bond, BondOrder, BondStereo, BondValueError, Hybridization, TopologyBlock,
};

use crate::{DescriptorError, DescriptorInput, DescriptorResult};

/// Failure preparing the detached input for a spacial score.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum SpacialScoreError {
    #[error("normalized spacial score requires at least one heavy atom")]
    NoHeavyAtoms,
    #[error("legacy CIP rank for atom {atom} is missing")]
    MissingCipRank { atom: AtomId },
    #[error("legacy CIP rank for atom {atom}: {source}")]
    InvalidCipRank {
        atom: AtomId,
        source: cosmolkit_model::PropertyValueError,
    },
    #[error("{0}")]
    CipRank(#[from] CipRankError),
    #[error("{0}")]
    PotentialStereo(#[from] PotentialStereoError),
    #[error("{0}")]
    BondStereo(#[from] BondValueError),
}

impl From<SpacialScoreError> for DescriptorError {
    fn from(source: SpacialScoreError) -> Self {
        Self::SpacialScore { source }
    }
}

/// Spacial score per heavy atom.
pub fn spacial_score(input: &DescriptorInput<'_>) -> DescriptorResult<f64> {
    let absolute = absolute_spacial_score(input)?;
    // RDKit✔️✔️:   auto numHeavy = molCp.getNumHeavyAtoms();
    // RDKit✔️✔️:   if (!numHeavy) {
    // RDKit✔️✔️:     return 0.0;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   return static_cast<double>(score) / numHeavy;
    let heavy = crate::counts::num_heavy_atoms_kernel(input.topology())?;
    if heavy == 0 {
        return Ok(0.0);
    }
    Ok(absolute as f64 / f64::from(heavy))
}

/// Spacial score of the supplied molecular graph without normalization.
pub fn absolute_spacial_score(input: &DescriptorInput<'_>) -> DescriptorResult<u64> {
    const FUNCTION: &str = "absolute_spacial_score";
    // RDKit❗✔️: molCp = Chem.Mol(mol)
    // RDKit❗✔️: rdmolops.FindPotentialStereoBonds(molCp)
    let mut graph = input.topology().clone();
    prepare_double_stereo(&mut graph, input)?;
    let rings = crate::stereo::rings_for_potential_stereo(&graph, input.ring_info(), FUNCTION)?;
    // RDKit❗✔️: stereo_centers = Chem.FindMolChiralCenters(
    // RDKit❗✔️:   self.mol,
    // RDKit❗✔️:   includeUnassigned=includeUnassigned,
    // RDKit❗✔️:   includeCIP=False,
    // RDKit❗✔️:   useLegacyImplementation=False,
    // RDKit❗✔️: )
    let possible =
        cosmolkit_core::potential_stereo(&graph, input.valence(), &rings, &Default::default())
            .map_err(SpacialScoreError::from)?;
    let mut stereogenic = vec![false; graph.atoms.len()];
    for info in possible.stereo {
        if info.stereo_type == PotentialStereoType::AtomTetrahedral
            && let PotentialStereoCenter::Atom(atom) = info.centered_on
        {
            stereogenic[atom.index()] = true;
        }
    }
    for bond in &graph.bonds {
        if bond.order() == BondOrder::Double && bond.stereo() != BondStereo::None {
            stereogenic[bond.begin().index()] = true;
            stereogenic[bond.end().index()] = true;
        }
    }

    let mut total = 0u64;
    let overflow = || DescriptorError::CountOverflow {
        function: FUNCTION,
        field: "score",
    };
    for atom in &graph.atoms {
        let hybridisation = match atom.hybridization() {
            Hybridization::Sp => 1,
            Hybridization::Sp2 => 2,
            Hybridization::Sp3 => 3,
            _ => 4,
        };
        let stereo = if stereogenic[atom.id().index()] { 2 } else { 1 };
        let ring = if !atom.is_aromatic() && rings.num_atom_rings(atom.id()) > 0 {
            2
        } else {
            1
        };
        let degree = graph.adjacency.neighbors_of(atom.id().index()).len() as u64;
        // RDKit❗✔️: atom_score = (self.hyb_score[atom_idx] * self.stereo_score[atom_idx] *
        // RDKit❗✔️:                   self.ring_score[atom_idx] * self.bond_score[atom_idx])
        let score = degree
            .checked_mul(degree)
            .and_then(|square| square.checked_mul(hybridisation * stereo * ring))
            .ok_or_else(overflow)?;
        total = total.checked_add(score).ok_or_else(overflow)?;
    }
    Ok(total)
}

fn prepare_double_stereo(
    graph: &mut TopologyBlock,
    input: &DescriptorInput<'_>,
) -> Result<(), SpacialScoreError> {
    // The legacy FindPotentialStereoBonds operation marks unspecified acyclic
    // double bonds using CIP ranks. The modern potential-stereo list alone
    // also reports unspecified double bonds in sufficiently large rings,
    // which must not earn the SPS stereo factor.
    let mut ranks = None;
    for index in 0..graph.bonds.len() {
        let bond = &graph.bonds[index];
        // RDKit❗✔️: if (dblBond->getBondType() == Bond::DOUBLE &&
        // RDKit❗✔️:     !(mol.getRingInfo()->numBondRings(dblBond->getIdx()))) {
        if bond.order() != BondOrder::Double || input.ring_info().num_bond_rings(bond.id()) != 0 {
            continue;
        }
        // RDKit❗✔️: if (cleanIt || dblBond->getStereo() == Bond::STEREONONE ||
        // RDKit❗✔️:     (dblBond->getStereo() == Bond::STEREOANY &&
        // RDKit❗✔️:      dblBond->getStereoAtoms().size() != 2)) {
        if bond.stereo() != BondStereo::None
            && !(bond.stereo() == BondStereo::Any && bond.stereo_atoms().is_none())
        {
            continue;
        }

        let begin = bond.begin();
        let end = bond.end();
        let endpoints_fit = [begin, end]
            .iter()
            .all(|atom| matches!(graph.adjacency.neighbors_of(atom.index()).len(), 2 | 3));
        let selected = if endpoints_fit {
            if ranks.is_none() {
                ranks = Some(legacy_ranks(input, begin)?);
            }
            let ranks = ranks.as_deref().expect("CIP ranks were assigned");
            let first = stereo_neighbor(graph, bond, begin, ranks);
            let second = stereo_neighbor(graph, bond, end, ranks);
            first.zip(second).map(|(first, second)| [first, second])
        } else {
            None
        };

        let bond = &mut graph.bonds[index];
        bond.set_stereo_atoms(selected);
        bond.set_stereo(if selected.is_some() {
            BondStereo::Any
        } else {
            BondStereo::None
        })?;
    }
    Ok(())
}

fn legacy_ranks(input: &DescriptorInput<'_>, first: AtomId) -> Result<Vec<u32>, SpacialScoreError> {
    let graph = input.topology();
    let rank = |id: AtomId| {
        graph.atoms[id.index()]
            .cip_rank()
            .map_err(|source| SpacialScoreError::InvalidCipRank { atom: id, source })
    };
    // RDKit❗✔️: if (!begAtom->hasProp(common_properties::_CIPRank)) {
    // RDKit❗✔️:   Chirality::assignAtomCIPRanks(mol, ranks);
    // RDKit❗✔️: } else {
    // RDKit❗✔️:   for (unsigned int ai = 0; ai < mol.getNumAtoms(); ++ai) {
    // RDKit❗✔️:     ranks[ai] = mol.getAtomWithIdx(ai)->getProp<unsigned int>(
    // RDKit❗✔️:         common_properties::_CIPRank);
    // RDKit❗✔️:   }
    // RDKit❗✔️: }
    if rank(first)?.is_none() {
        return Ok(cosmolkit_core::assign_atom_cip_ranks(
            graph,
            input.valence(),
        )?);
    }
    graph
        .atoms
        .iter()
        .map(|atom| rank(atom.id())?.ok_or(SpacialScoreError::MissingCipRank { atom: atom.id() }))
        .collect()
}

fn stereo_neighbor(
    graph: &TopologyBlock,
    reference: &Bond,
    atom: AtomId,
    ranks: &[u32],
) -> Option<AtomId> {
    // findAtomNeighborsHelper(checkDir=false, includeAromatic=true):
    // RDKit❗✔️: if (bond == refBond) {
    // RDKit❗✔️:   continue;
    // RDKit❗✔️: }
    // RDKit❗✔️: if (bond->getBondType() == Bond::SINGLE ||
    // RDKit❗✔️:     (includeAromatic && bond->getBondType() == Bond::AROMATIC)) {
    let mut neighbors = graph
        .adjacency
        .neighbors_of(atom.index())
        .iter()
        .filter(|entry| {
            entry.bond != reference.id()
                && matches!(
                    graph.bonds[entry.bond.index()].order(),
                    BondOrder::Single | BondOrder::Aromatic
                )
        })
        .map(|entry| AtomId::new(entry.atom_index));
    let first = neighbors.next()?;
    let Some(second) = neighbors.next() else {
        return Some(first);
    };
    match ranks[first.index()].cmp(&ranks[second.index()]) {
        std::cmp::Ordering::Equal => None,
        std::cmp::Ordering::Greater => Some(first),
        std::cmp::Ordering::Less => Some(second),
    }
}
