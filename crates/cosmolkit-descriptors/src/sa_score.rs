//! RDKit Contrib and native synthetic accessibility scores.

use cosmolkit_core::{PotentialStereoError, PotentialStereoType, RingInfo};
use cosmolkit_model::AtomPropertyError;

use crate::{
    DescriptorError, DescriptorInput, morgan_density::sparse_morgan_counts, reference_math,
};

const CORE_TABLE: &[u8; 4_245_964] = include_bytes!("sa_model/fpscores.bin");
const LEGACY_SCORES: &[u8; 28_392] = include_bytes!("sa_model/fpscores-legacy-f64.bin");
const SCORE_COUNT: usize = 3_549;
const KEY_COUNT: usize = 705_292;
const KEYS_START: usize = 16 + SCORE_COUNT * 4;
const INDICES_START: usize = KEYS_START + KEY_COUNT * 4;

#[derive(Clone, Copy)]
enum Reference {
    Legacy,
    Core,
}

/// Failure evaluating a synthetic accessibility score.
#[derive(Debug, thiserror::Error)]
pub enum SaScoreError {
    #[error("SA score is not defined for an empty molecule")]
    EmptyGraph,
    #[error("Morgan fingerprint has no fragments")]
    NoFragments,
    #[error("Morgan fragment {id} is outside the SA table's u32 key domain")]
    FragmentId { id: u64 },
    #[error("cannot evaluate a Morgan fingerprint: {0}")]
    Fingerprint(#[from] cosmolkit_fingerprints::MorganError),
    #[error("cannot evaluate the molecular complexity penalty: {0}")]
    Complexity(#[from] DescriptorError),
    #[error("cannot determine core SA tetrahedral centers: {0}")]
    Stereo(#[from] PotentialStereoError),
    #[error("cannot reset the legacy stereocenter marker: {0}")]
    AtomProperty(#[from] AtomPropertyError),
}

/// RDKit 2026.09.2 Contrib SA Score, with no score for the empty molecule.
pub fn sa_score_legacy(input: &DescriptorInput<'_>) -> Result<Option<f64>, SaScoreError> {
    if input.topology().atoms.is_empty() {
        return Ok(None);
    }
    score(input, Reference::Legacy).map(Some)
}

/// Native RDKit SA Score, using the corrected upper-tail transform.
pub fn sa_score_core(input: &DescriptorInput<'_>) -> Result<f64, SaScoreError> {
    // RDKit❗✔️: const unsigned int nAtoms = mol.getNumAtoms();
    // RDKit❗✔️: if (!nAtoms) {
    // RDKit❗✔️:   throw ValueErrorException("SA score is not defined for an empty molecule");
    // RDKit❗✔️: }
    if input.topology().atoms.is_empty() {
        return Err(SaScoreError::EmptyGraph);
    }
    score(input, Reference::Core)
}

fn contribution(id: u32, reference: Reference) -> f64 {
    // RDKit❗✔️: const auto pos = std::lower_bound(d_keys.begin(), d_keys.end(), bitId);
    // RDKit❗✔️: if (pos == d_keys.end() || *pos != bitId) {
    // RDKit❗✔️:   return defaultScore;
    // RDKit❗✔️: }
    // RDKit❗✔️: return d_scores[d_index[pos - d_keys.begin()]];
    let (keys, _) = CORE_TABLE[KEYS_START..INDICES_START].as_chunks::<4>();
    let Ok(position) = keys.binary_search_by_key(&id, |&key| u32::from_le_bytes(key)) else {
        return -4.0;
    };
    let (indices, _) = CORE_TABLE[INDICES_START..].as_chunks::<2>();
    let score_index = usize::from(u16::from_le_bytes(indices[position]));
    match reference {
        Reference::Legacy => {
            let (scores, _) = LEGACY_SCORES.as_chunks::<8>();
            f64::from_le_bytes(scores[score_index])
        }
        Reference::Core => {
            let (scores, _) = CORE_TABLE[16..KEYS_START].as_chunks::<4>();
            f64::from(f32::from_le_bytes(scores[score_index]))
        }
    }
}

fn chiral_centers(
    input: &DescriptorInput<'_>,
    rings: &RingInfo,
    reference: Reference,
) -> Result<usize, SaScoreError> {
    match reference {
        Reference::Legacy => {
            // Chem.FindMolChiralCenters(force=True, includeUnassigned=True)
            // with legacy stereo perception pinned.
            let mut graph = input.topology().clone();
            for atom in &mut graph.atoms {
                atom.clear_prop("_ChiralityPossible")?;
            }
            let assigned = cosmolkit_core::assign_legacy_stereochemistry_with_flags(
                graph,
                input.valence(),
                rings,
                true,
                true,
            )
            .map_err(|source| DescriptorError::Stereo {
                function: "sa_score_legacy",
                source,
            })?;
            Ok(assigned
                .atoms
                .iter()
                .filter(|atom| {
                    atom.prop("_CIPCode").is_some() || atom.prop("_ChiralityPossible").is_some()
                })
                .count())
        }
        Reference::Core => {
            // RDKit❗✔️: constexpr bool cleanIt = false;
            // RDKit❗✔️: constexpr bool flagPossible = true;
            // RDKit❗✔️: const auto stereoInfo =
            // RDKit❗✔️:     Chirality::findPotentialStereo(molCopy, cleanIt, flagPossible);
            // RDKit❗✔️: return std::count_if(
            // RDKit❗✔️:     stereoInfo.begin(), stereoInfo.end(), [](const auto &info) {
            // RDKit❗✔️:       return info.type == Chirality::StereoType::Atom_Tetrahedral;
            // RDKit❗✔️:     });
            let rings = crate::stereo::rings_for_potential_stereo(
                input.topology(),
                rings,
                "sa_score_core",
            )?;
            let assignment = cosmolkit_core::potential_stereo(
                input.topology(),
                input.valence(),
                &rings,
                &Default::default(),
            )?;
            Ok(assignment
                .stereo
                .iter()
                .filter(|info| info.stereo_type == PotentialStereoType::AtomTetrahedral)
                .count())
        }
    }
}

fn score(input: &DescriptorInput<'_>, reference: Reference) -> Result<f64, SaScoreError> {
    let n_atoms = input.topology().atoms.len();
    let fingerprint = sparse_morgan_counts(input, 2)?;
    let entries = fingerprint.nonzero_elements();
    if entries.is_empty() {
        return Err(SaScoreError::NoFragments);
    }

    // RDKit❗✔️: double fragmentScore = 0.0;
    // RDKit❗✔️: std::uint64_t nFragments = 0;
    // RDKit❗✔️: for (const auto &[bitId, count] : nonzeroElements) {
    // RDKit❗✔️:   nFragments += count;
    // RDKit❗✔️:   fragmentScore += table.score(bitId) * count;
    // RDKit❗✔️: }
    // RDKit❗✔️: fragmentScore /= nFragments;
    let mut fragment_score = 0.0;
    let mut n_fragments = 0_u64;
    for (&id, &count) in entries {
        let key = u32::try_from(id).map_err(|_| SaScoreError::FragmentId { id })?;
        n_fragments += u64::try_from(count).expect("generated sparse counts are nonnegative");
        fragment_score += contribution(key, reference) * f64::from(count);
    }
    fragment_score /= n_fragments as f64;

    // RDKit❗✔️: if (!mol.getRingInfo() || !mol.getRingInfo()->isSssrOrBetter()) {
    // RDKit❗✔️:   MolOps::findSSSR(mol);
    // RDKit❗✔️: }
    let computed_rings;
    let rings = if matches!(reference, Reference::Core) && !input.ring_info().is_sssr_or_better() {
        computed_rings = crate::ring_info(input.topology(), "sa_score_core")?;
        &computed_rings
    } else {
        input.ring_info()
    };
    let stereo = chiral_centers(input, rings, reference)?;
    let spiro = crate::num_spiro_atoms_with_ring_info(input.topology(), Some(rings))?;
    let bridge = crate::num_bridgehead_atoms_with_ring_info(input.topology(), Some(rings))?;

    // RDKit❗✔️: const double sizePenalty = std::pow(nAtoms, 1.005) - nAtoms;
    // RDKit❗✔️: const double stereoPenalty = std::log10(numChiralCenters(mol) + 1);
    // RDKit❗✔️: const double spiroPenalty = std::log10(calcNumSpiroAtoms(mol) + 1);
    // RDKit❗✔️: const double bridgePenalty = std::log10(calcNumBridgeheadAtoms(mol) + 1);
    // RDKit❗✔️: const double macrocyclePenalty = nMacrocycles > 0 ? std::log10(2.0) : 0.0;
    let atoms = n_atoms as f64;
    let size_penalty = reference_math::sa_atom_power(atoms) - atoms;
    let stereo_penalty = reference_math::log10_positive(stereo as f64 + 1.0);
    let spiro_penalty = reference_math::log10_positive(f64::from(spiro) + 1.0);
    let bridge_penalty = reference_math::log10_positive(f64::from(bridge) + 1.0);
    let macrocycle_penalty = if rings.atom_rings().iter().any(|ring| ring.len() > 8) {
        std::f64::consts::LOG10_2
    } else {
        0.0
    };
    let complexity = match reference {
        Reference::Legacy => {
            0.0 - size_penalty
                - stereo_penalty
                - spiro_penalty
                - bridge_penalty
                - macrocycle_penalty
        }
        Reference::Core => {
            // RDKit❗✔️: const double complexityScore =
            // RDKit❗✔️:     -1 * (sizePenalty + stereoPenalty + spiroPenalty + bridgePenalty +
            // RDKit❗✔️:           macrocyclePenalty);
            -(size_penalty + stereo_penalty + spiro_penalty + bridge_penalty + macrocycle_penalty)
        }
    };

    // RDKit❗✔️: const double symmetryScore =
    // RDKit❗✔️:     nAtoms > numBits ? std::log(static_cast<double>(nAtoms) / numBits) * 0.5
    // RDKit❗✔️:                      : 0.0;
    let symmetry = if n_atoms > entries.len() {
        reference_math::ln(atoms / entries.len() as f64) * 0.5
    } else {
        0.0
    };

    // RDKit❗✔️: constexpr double rawMin = -4.0;
    // RDKit❗✔️: constexpr double rawMax = 2.5;
    // RDKit❗✔️: const double raw = fragmentScore + complexityScore + symmetryScore;
    // RDKit❗✔️: double sascore = 11.0 - (raw - rawMin + 1.0) / (rawMax - rawMin) * 9.0;
    let raw = fragment_score + complexity + symmetry;
    let mut score = 11.0 - (raw + 4.0 + 1.0) / 6.5 * 9.0;
    if score > 8.0 {
        // RDKit❗✔️:   sascore = 8.0 + std::log(sascore - 7.0);
        score = 8.0
            + match reference {
                Reference::Legacy => reference_math::ln(score + 1.0 - 9.0),
                Reference::Core => reference_math::ln(score - 7.0),
            };
    }
    // RDKit❗✔️: return std::clamp(sascore, 1.0, 10.0);
    Ok(score.clamp(1.0, 10.0))
}
