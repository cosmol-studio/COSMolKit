//! Component ranking from RDKit's MolStandardize/Fragment.cpp.

use std::borrow::Cow;

use cosmolkit_core::{
    RingInfo, ValenceAssignment, connected_components, total_hydrogen_count_from_cache,
};
use cosmolkit_model::{AtomId, CoordinateBlock, MoleculeProperties, PropertyText, TopologyBlock};
use cosmolkit_smiles::{
    FragmentWriteInputError, SmilesRecordView, SmilesWriteParams, write_fragment_smiles_output,
};

use crate::{FragmentPolicyError, FragmentRetention};

/// Ranking options for RDKit's LargestFragmentChooser.
///
/// Parameters
/// ----------
/// prefer_organic : bool, optional
///     Prefer components containing carbon. Defaults to False.
/// use_atom_count : bool, optional
///     Rank by atom count before reference weight. Defaults to True.
/// count_heavy_atoms_only : bool, optional
///     Omit attached hydrogens from the count and weight. Explicit hydrogen
///     vertices still count. Defaults to False.
#[derive(Debug, Clone, Copy, PartialEq, Eq, cosmolkit_macros::Configuration)]
#[configuration(scalar)]
pub struct LargestFragmentChooser {
    /// Prefer components containing carbon.
    pub prefer_organic: bool,
    /// Rank first by atom count, then by the reference weight.
    pub use_atom_count: bool,
    /// Suppress attached hydrogen contributions; explicit hydrogen vertices still count.
    pub count_heavy_atoms_only: bool,
}

impl Default for LargestFragmentChooser {
    fn default() -> Self {
        Self {
            prefer_organic: false,
            use_atom_count: true,
            count_heavy_atoms_only: false,
        }
    }
}

struct Candidate {
    atoms: Vec<AtomId>,
    smiles: PropertyText,
    organic: bool,
    count: u32,
    weight: f64,
}

impl LargestFragmentChooser {
    /// Determine surviving source rows. The caller owns any final sanitization.
    pub fn select(
        &self,
        topology: &TopologyBlock,
        coordinates: &CoordinateBlock,
        properties: &MoleculeProperties,
        rings: Option<&RingInfo>,
        valence: Option<&ValenceAssignment>,
    ) -> Result<FragmentRetention, FragmentPolicyError> {
        self.select_fragments(
            topology,
            coordinates,
            &mut Cow::Borrowed(properties),
            rings,
            valence,
            false,
        )
    }

    /// Record each completed fragment traversal before ranking it, including on a later error.
    #[doc(hidden)]
    pub fn select_recording_order(
        &self,
        topology: &TopologyBlock,
        coordinates: &CoordinateBlock,
        properties: &mut Cow<'_, MoleculeProperties>,
        rings: Option<&RingInfo>,
        valence: Option<&ValenceAssignment>,
    ) -> Result<FragmentRetention, FragmentPolicyError> {
        self.select_fragments(topology, coordinates, properties, rings, valence, true)
    }

    fn select_fragments(
        &self,
        topology: &TopologyBlock,
        coordinates: &CoordinateBlock,
        properties: &mut Cow<'_, MoleculeProperties>,
        rings: Option<&RingInfo>,
        valence: Option<&ValenceAssignment>,
        record_order: bool,
    ) -> Result<FragmentRetention, FragmentPolicyError> {
        // RDKit✔️✔️:   if (!mol.getNumAtoms()) {
        // RDKit✔️✔️:     return;
        // RDKit✔️✔️:   }
        // RDKit✔️✔️:   std::vector<std::vector<int>> frags;
        // RDKit✔️✔️:   MolOps::getMolFrags(mol, frags);
        // RDKit✔️✔️:   if (frags.size() == 1) {
        // RDKit✔️✔️:     // nothing to do
        // RDKit✔️✔️:     return;
        // RDKit✔️✔️:   }
        if topology.atoms.is_empty() {
            return Ok(FragmentRetention::All);
        }
        let components = connected_components(topology)?.components;
        if components.len() == 1 {
            return Ok(FragmentRetention::All);
        }

        // Source atoms can retain their H counts after the runtime drops its assignment.
        // Only the fragment writer may refresh missing fields on its own copy.
        let source_valence = match valence {
            Some(assignment) => Cow::Borrowed(assignment),
            None => Cow::Owned(ValenceAssignment::from_source_atoms(&topology.atoms)),
        };
        let source_valence = Some(source_valence.as_ref());

        // RDKit❗❌:   LargestFragmentChooser::Largest l;
        // RDKit❗❌:   SmilesWriteParams ps;
        // RDKit❗❌:   int bestFragment = -1;
        // RDKit❗❌:   for (auto fidx = 0u; fidx < frags.size(); ++fidx) {
        // RDKit❗❌:     const auto &frag = frags[fidx];
        // RDKit❗❌:     std::string smiles = MolFragmentToSmiles(mol, ps, frag);
        let params = SmilesWriteParams::default();
        let mut best: Option<Candidate> = None;
        for atoms in components {
            let output = write_fragment_smiles_output(
                SmilesRecordView {
                    topology,
                    coordinates,
                    properties,
                    rings,
                },
                &params,
                &atoms,
                None,
                None,
                None,
                rings,
                source_valence,
            )?;
            let smiles = if record_order {
                let record = |reached: &mut MoleculeProperties| {
                    output
                        .record_order(reached)
                        .map_err(FragmentWriteInputError::from)
                };
                match properties {
                    Cow::Owned(reached) => record(reached)?,
                    Cow::Borrowed(source) => {
                        let mut reached = (**source).clone();
                        let text = record(&mut reached)?;
                        *properties = Cow::Owned(reached);
                        text
                    }
                }
            } else {
                output.text
            };

            // RDKit✔️✔️: bool isOrganic(const ROMol &mol, const std::vector<int> &indices) {
            // RDKit✔️✔️:   // Returns true if fragment contains at least one carbon atom.
            // RDKit✔️✔️:   for (auto idx : indices) {
            // RDKit✔️✔️:     if (mol.getAtomWithIdx(idx)->getAtomicNum() == 6) {
            // RDKit✔️✔️:       return true;
            // RDKit✔️✔️:     }
            // RDKit✔️✔️:   }
            // RDKit✔️✔️:   return false;
            // RDKit✔️✔️: }
            // RDKit✔️✔️:     bool organic = isOrganic(mol, frag);
            // RDKit✔️✔️:     if (this->preferOrganic) {
            // RDKit✔️✔️:       // Skip this fragment if not organic and we already have an organic
            // RDKit✔️✔️:       // fragment as the largest so far
            // RDKit✔️✔️:       if (bestFragment >= 0 && l.Organic && !organic) {
            // RDKit✔️✔️:         continue;
            // RDKit✔️✔️:       }
            // RDKit✔️✔️:       // Reset largest if it wasn't organic and this fragment is organic
            // RDKit✔️✔️:       // if largest and organic and not largest['organic']:
            // RDKit✔️✔️:       if (bestFragment >= 0 && organic && !l.Organic) {
            // RDKit✔️✔️:         bestFragment = -1;
            // RDKit✔️✔️:       }
            // RDKit✔️✔️:     }
            let organic = atoms
                .iter()
                .any(|atom| topology.atoms[atom.index()].atomic_number() == 6);
            if self.prefer_organic
                && let Some(previous) = &best
            {
                if previous.organic && !organic {
                    continue;
                }
                if organic && !previous.organic {
                    best = None;
                }
            }

            // RDKit✔️✔️:     unsigned int numatoms = 0;
            // RDKit✔️✔️:     if (this->useAtomCount) {
            // RDKit✔️✔️:       for (const auto idx : frag) {
            // RDKit✔️✔️:         ++numatoms;
            // RDKit✔️✔️:         if (!this->countHeavyAtomsOnly) {
            // RDKit✔️✔️:           numatoms += mol.getAtomWithIdx(idx)->getTotalNumHs();
            // RDKit✔️✔️:         }
            // RDKit✔️✔️:       }
            // RDKit✔️✔️:       // Skip this fragment if fewer atoms than the largest
            // RDKit✔️✔️:       if (bestFragment >= 0 && (numatoms < l.NumAtoms)) {
            // RDKit✔️✔️:         continue;
            // RDKit✔️✔️:       }
            // RDKit✔️✔️:     }
            let mut count = 0u32;
            if self.use_atom_count {
                for &id in &atoms {
                    count = count.wrapping_add(1);
                    if !self.count_heavy_atoms_only {
                        count = count.wrapping_add(total_hydrogen_count_from_cache(
                            topology,
                            source_valence,
                            id,
                            false,
                        )?);
                    }
                }
                if best.as_ref().is_some_and(|previous| count < previous.count) {
                    continue;
                }
            }

            // RDKit✔️✔️:     // Skip this fragment if equal number of atoms but weight is lower
            // RDKit✔️✔️:     double weight = 0.0;
            // RDKit✔️✔️:     for (auto idx : frag) {
            // RDKit✔️✔️:       const auto atom = mol.getAtomWithIdx(idx);
            // RDKit✔️✔️:       // it's not important to be perfect here
            // RDKit✔️✔️:       weight += 100 * atom->getAtomicNum() + atom->getIsotope() -
            // RDKit✔️✔️:                 atom->getFormalCharge() * .1;
            // RDKit✔️✔️:       if (!this->countHeavyAtomsOnly) {
            // RDKit✔️✔️:         weight += atom->getTotalNumHs();
            // RDKit✔️✔️:       }
            // RDKit✔️✔️:     }
            let mut weight = 0.0;
            for &id in &atoms {
                let atom = &topology.atoms[id.index()];
                let z = u32::from(atom.atomic_number());
                let isotope = u32::from(atom.isotope().unwrap_or_default());
                weight += f64::from(100 * z + isotope) - f64::from(atom.formal_charge()) * 0.1;
                if !self.count_heavy_atoms_only {
                    weight += f64::from(total_hydrogen_count_from_cache(
                        topology,
                        source_valence,
                        id,
                        false,
                    )?);
                }
            }

            // RDKit✔️✔️:     if (bestFragment >= 0 && (!this->useAtomCount || numatoms == l.NumAtoms) &&
            // RDKit✔️✔️:         (weight < l.Weight)) {
            // RDKit✔️✔️:       continue;
            // RDKit✔️✔️:     }
            // RDKit✔️✔️:     // Skip this fragment if equal number of atoms and equal weight but smiles
            // RDKit✔️✔️:     // comes last alphabetically
            // RDKit✔️✔️:     if (bestFragment >= 0 && (!this->useAtomCount || numatoms == l.NumAtoms) &&
            // RDKit✔️✔️:         (weight == l.Weight) && (smiles > l.Smiles)) {
            // RDKit✔️✔️:       continue;
            // RDKit✔️✔️:     }
            if best.as_ref().is_some_and(|previous| {
                count == previous.count
                    && (weight < previous.weight
                        || (weight == previous.weight && smiles > previous.smiles))
            }) {
                continue;
            }
            // RDKit✔️✔️:     // Otherwise this is the largest so far
            // RDKit✔️✔️:     l.Smiles = smiles;
            // RDKit✔️✔️:     bestFragment = fidx;
            // RDKit✔️✔️:     l.NumAtoms = numatoms;
            // RDKit✔️✔️:     l.Weight = weight;
            // RDKit✔️✔️:     l.Organic = organic;
            best = Some(Candidate {
                atoms,
                smiles,
                organic,
                count,
                weight,
            });
        }

        // RDKit✔️✔️:   mol.beginBatchEdit();
        // RDKit✔️✔️:   for (auto fi = 0; fi < static_cast<int>(frags.size()); ++fi) {
        // RDKit✔️✔️:     if (fi == bestFragment) {
        // RDKit✔️✔️:       continue;
        // RDKit✔️✔️:     }
        // RDKit✔️✔️:     for (auto i : frags[fi]) {
        // RDKit✔️✔️:       mol.removeAtom(i);
        // RDKit✔️✔️:     }
        // RDKit✔️✔️:   }
        // RDKit✔️✔️:   mol.commitBatchEdit();
        // The facade applies the complement as a single source-indexed edit.
        Ok(FragmentRetention::Subset(
            best.expect("multiple nonempty components").atoms,
        ))
    }
}
