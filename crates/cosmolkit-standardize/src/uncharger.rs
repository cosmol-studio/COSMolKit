use std::sync::OnceLock;

use cosmolkit_core::{
    CanonicalRankParams, RingInfo, ValenceAssignment, rank_mol_atoms_with_prepared_state,
    rdkit_is_early_atom, total_hydrogen_count_from_cache,
};
use cosmolkit_model::{AtomId, CoordinateBlock, TopologyBlock};
use cosmolkit_search::SubstructMatchParams;

use crate::{
    ChargePolicyError,
    charge_working_state::{ChargeWorkingState, Rule},
};

/// Options for the built-in charge neutralization policy.
///
/// Parameters
/// ----------
/// canonical_order : bool, optional
///     Rank eligible anions canonically when balancing permanent positive
///     charge. If false, use match order within each group. Non-acidic
///     anions precede acidic ones in either order. Defaults to true.
/// force : bool, optional
///     Neutralize eligible sites even when they would otherwise balance
///     a permanent ion. Defaults to false.
/// protonation_only : bool, optional
///     Permit only proton exchange, excluding edits that require hydride
///     exchange. Defaults to false.
#[derive(Debug, Clone, Copy, PartialEq, Eq, cosmolkit_macros::Configuration)]
#[configuration(scalar)]
pub struct UnchargerParams {
    /// Order eligible anions by canonical rank when positive charge must be balanced.
    pub canonical_order: bool,
    /// Remove eligible charges without reserving charge to balance permanent ions.
    pub force: bool,
    /// Exclude edits that would require hydride rather than proton exchange.
    pub protonation_only: bool,
}

impl UnchargerParams {
    pub const fn new(canonical_order: bool, force: bool, protonation_only: bool) -> Self {
        Self {
            canonical_order,
            force,
            protonation_only,
        }
    }
}

impl Default for UnchargerParams {
    fn default() -> Self {
        Self::new(true, false, false)
    }
}

struct UnchargerRules {
    positive_with_h: Rule,
    positive_without_h: Rule,
    negative: Rule,
    acidic_negative: Rule,
}

impl UnchargerRules {
    fn builtin() -> Result<&'static Self, ChargePolicyError> {
        // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolStandardize/Charge.cpp :: Uncharger::Uncharger
        // RDKit❗✔️: Uncharger::Uncharger()
        // RDKit❗✔️:     : pos_h(SmartsToMol("[+,+2,+3,+4;!h0;!$(*~[-]),$(*(~[-])~[-])]")),
        // RDKit❗✔️:       pos_noh(SmartsToMol("[+,+2,+3,+4;h0;!$(*~[-])]")),
        // RDKit❗✔️:       neg(SmartsToMol("[-!$(*~[+,+2,+3,+4])]")),
        // RDKit❗✔️:       neg_acid(SmartsToMol(
        // RDKit❗✔️:           // carboxylate, carbonate, sulfi(a)te,
        // RDKit❗✔️:           // and their thio-analogues
        // RDKit❗✔️:           // (among other less likely structures)
        // RDKit❗✔️:           "[$([O,S;-][C,S;+0]=[O,S]),"
        // RDKit❗✔️:           // phosphi(a)te, nitrate
        // RDKit❗✔️:           // and their thio-analogues
        // RDKit❗✔️:           "$([O,S;-][N,P;+](=[O,S])[O,S;-]),"
        // RDKit❗✔️:           // hali(a)te, perhalate
        // RDKit❗✔️:           "$([O-][Cl,Br,I;+,+2,+3][O-]),"
        // RDKit❗✔️:           // tetrazole
        // RDKit❗✔️:           "$([n-]1nnnc1),$([n-]1ncnn1)]")) {};
        // END RDKIT CPP FUNCTION
        // Share immutable compiled queries between invocations instead of
        // rebuilding their SMARTS and matching plans for each call.
        static RULES: OnceLock<Result<UnchargerRules, ChargePolicyError>> = OnceLock::new();
        RULES
            .get_or_init(|| {
                Ok(Self {
                    positive_with_h: Rule::compile(
                        "positive with H",
                        "[+,+2,+3,+4;!h0;!$(*~[-]),$(*(~[-])~[-])]",
                    )?,
                    positive_without_h: Rule::compile(
                        "positive without H",
                        "[+,+2,+3,+4;h0;!$(*~[-])]",
                    )?,
                    negative: Rule::compile("negative", "[-!$(*~[+,+2,+3,+4])]")?,
                    acidic_negative: Rule::compile(
                        "acidic negative",
                        concat!(
                            "[$([O,S;-][C,S;+0]=[O,S]),",
                            "$([O,S;-][N,P;+](=[O,S])[O,S;-]),",
                            "$([O-][Cl,Br,I;+,+2,+3][O-]),",
                            "$([n-]1nnnc1),$([n-]1ncnn1)]"
                        ),
                    )?,
                })
            })
            .as_ref()
            .map_err(Clone::clone)
    }
}

/// Apply the built-in Uncharger policy over the whole detached graph.
///
/// Permanent ions and charge-separated groups may remain charged. Atom and
/// bond rows are retained, including graph hydrogens and isotopic hydrogens.
pub fn uncharge(
    topology: &mut TopologyBlock,
    coordinates: &CoordinateBlock,
    rings: Option<&RingInfo>,
    valence: &mut Option<ValenceAssignment>,
    params: &UnchargerParams,
) -> Result<(), ChargePolicyError> {
    // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolStandardize/Charge.cpp :: Uncharger::unchargeInPlace
    // RDKit❗✔️: void Uncharger::unchargeInPlace(RWMol &mol) {
    // RDKit❗✔️:   BOOST_LOG(rdInfoLog) << "Running Uncharger\n";
    // RDKit❗✔️:   if (mol.needsUpdatePropertyCache()) {
    // RDKit❗✔️:     mol.updatePropertyCache(false);
    // RDKit❗✔️:   }
    // RDKit❗✔️:   std::vector<MatchVectType> p_matches;
    // RDKit❗✔️:   std::vector<MatchVectType> q_matches;
    // RDKit❗✔️:   std::vector<MatchVectType> n_matches;
    // RDKit❗✔️:   std::vector<MatchVectType> a_matches;
    // RDKit❗✔️:
    // RDKit❗✔️:   // Get atom ids for matches
    // RDKit❗✔️:   SubstructMatch(mol, *(this->pos_h), p_matches);
    // RDKit❗✔️:   SubstructMatch(mol, *(this->pos_noh), q_matches);
    // RDKit❗✔️:   unsigned int n_matched = SubstructMatch(mol, *(this->neg), n_matches);
    // RDKit❗✔️:   unsigned int a_matched = SubstructMatch(mol, *(this->neg_acid), a_matches);
    // RDKit❗✔️:
    let rules = UnchargerRules::builtin()?;
    let mut state = ChargeWorkingState::prepare(topology, coordinates, rings, valence)?;
    let matching = SubstructMatchParams::default();
    let positive = sites(&state, &rules.positive_with_h, &matching)?;
    let permanent = sites(&state, &rules.positive_without_h, &matching)?;
    let negative = sites(&state, &rules.negative, &matching)?;
    let acidic = sites(&state, &rules.acidic_negative, &matching)?;

    // RDKit❗✔️:   // Determine the amount of positive charge that is not
    // RDKit❗✔️:   // possible to remove
    // RDKit❗✔️:   unsigned int q_matched = 0;
    // RDKit❗✔️:   for (const auto &match : q_matches) {
    // RDKit❗✔️:     q_matched += mol.getAtomWithIdx(match[0].second)->getFormalCharge();
    // RDKit❗✔️:   }
    // RDKit❗✔️:   for (const auto &match : p_matches) {
    // RDKit❗✔️:     const auto atom = mol.getAtomWithIdx(match[0].second);
    // RDKit❗✔️:     if (!canRemovePos(atom, df_protonationOnly)) {
    // RDKit❗✔️:       q_matched += atom->getFormalCharge();
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    let mut reserved: i32 = permanent
        .iter()
        .map(|&id| i32::from(state.topology.atoms[id].formal_charge()))
        .sum();
    for &index in &positive {
        if positive_h_delta(&state, index, params.protonation_only)? == 0 {
            reserved += i32::from(state.topology.atoms[index].formal_charge());
        }
    }

    let anions = ordered_anions(&state, negative, acidic, reserved, params.canonical_order)?;

    // RDKit❗✔️:   // Surplus negative charges (initially estimated as the total amount of
    // RDKit❗✔️:   // neutralizable negative charge).
    // RDKit❗✔️:   int neg_surplus = neg_atoms.size();
    // RDKit❗✔️:   if (!df_force) {
    // RDKit❗✔️:     // unless we want to fully uncharge the compound, the estimated surplus must
    // RDKit❗✔️:     // be deduced the amount of positive charge that is not possible to
    // RDKit❗✔️:     // neutralize and must be balanced.
    // RDKit❗✔️:     neg_surplus -= q_matched;
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    // RDKit❗✔️:   // Neutralize surplus negative charges
    // RDKit❗✔️:   if (neg_surplus) {
    // RDKit❗✔️:     for (const auto &pair : neg_atoms) {
    // RDKit❗✔️:       unsigned int idx = pair.second;
    // RDKit❗✔️:       Atom *atom = mol.getAtomWithIdx(idx);
    // RDKit❗✔️:       if (removeNegIfPossible(atom, df_protonationOnly) && !--neg_surplus) {
    // RDKit❗✔️:         break;
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    // Counts are bounded by the multi-match query limit. The source condition
    // tests nonzero, not positive: excess reserved positive charge is observable.
    let mut surplus = anions.len() as i32;
    if !params.force {
        surplus -= reserved;
    }
    if surplus != 0 {
        for index in anions {
            let delta = negative_h_delta(&state, index, params.protonation_only)?;
            if delta != 0 {
                remove_charge(&mut state, index, -1, delta)?;
                surplus -= 1;
                if surplus == 0 {
                    break;
                }
            }
        }
    }

    // RDKit❗✔️:   // Compute the overall net charge for the molecule after
    // RDKit❗✔️:   // neutralizing the negatively charged sites.
    // RDKit❗✔️:   int netCharge = 0;
    // RDKit❗✔️:   for (const auto &at : mol.atoms()) {
    // RDKit❗✔️:     netCharge += at->getFormalCharge();
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    // RDKit❗✔️:   // Neutralize the protonated sites. Stop when there is no longer a
    // RDKit❗✔️:   // net charge remaining, unless we are requested to fully neutralize
    // RDKit❗✔️:   // the ionized sites:
    // RDKit❗✔️:   if (netCharge > 0 || df_force) {
    // RDKit❗✔️:     // Neutralize positive charges where H counts can be adjusted
    // RDKit❗✔️:     std::vector<unsigned int> p_idx_matches;
    // RDKit❗✔️:     for (const auto &match : p_matches) {
    // RDKit❗✔️:       for (const auto &pair : match) {
    // RDKit❗✔️:         p_idx_matches.push_back(pair.second);
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:     for (const auto &idx : p_idx_matches) {
    // RDKit❗✔️:       Atom *atom = mol.getAtomWithIdx(idx);
    // RDKit❗✔️:       while (atom->getFormalCharge() > 0 && (netCharge > 0 || df_force)) {
    // RDKit❗✔️:         if (removePosIfPossible(atom, df_protonationOnly)) {
    // RDKit❗✔️:           --netCharge;
    // RDKit❗✔️:         } else {
    // RDKit❗✔️:           break;
    // RDKit❗✔️:         }
    // RDKit❗✔️:       }
    // RDKit❗✔️:       if (!netCharge && !df_force) {
    // RDKit❗✔️:         break;
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️: }
    let mut net_charge = state.total_formal_charge();
    if net_charge > 0 || params.force {
        for index in positive {
            while state.topology.atoms[index].formal_charge() > 0
                && (net_charge > 0 || params.force)
            {
                let delta = positive_h_delta(&state, index, params.protonation_only)?;
                if delta == 0 {
                    break;
                }
                remove_charge(&mut state, index, 1, delta)?;
                net_charge -= 1;
            }
            if net_charge == 0 && !params.force {
                break;
            }
        }
    }
    // END RDKIT CPP FUNCTION
    Ok(())
}

fn sites(
    state: &ChargeWorkingState<'_>,
    rule: &Rule,
    params: &SubstructMatchParams,
) -> Result<Vec<usize>, ChargePolicyError> {
    // Recursive predicates do not add query atom rows. Every built-in
    // Uncharger rule has one mapped atom.
    state
        .mappings(rule, params)
        .map(|mappings| mappings.into_iter().map(|m| m[0]).collect())
}

fn ordered_anions(
    state: &ChargeWorkingState<'_>,
    mut negative: Vec<usize>,
    mut acidic: Vec<usize>,
    reserved: i32,
    canonical_order: bool,
) -> Result<Vec<usize>, ChargePolicyError> {
    // BEGIN RDKIT CPP FUNCTION: Charge.cpp :: Uncharger::unchargeInPlace (anion ordering)
    // RDKit❗✔️:   bool needsNeutralization =
    // RDKit❗✔️:       (q_matched > 0 && (n_matched > 0 || a_matched > 0));
    // RDKit❗✔️:   std::vector<unsigned int> atomRanks(mol.getNumAtoms());
    // RDKit❗✔️:   if (df_canonicalOrdering && needsNeutralization) {
    // RDKit❗✔️:     Canon::rankMolAtoms(mol, atomRanks);
    // RDKit❗✔️:   } else {
    // RDKit❗✔️:     std::iota(atomRanks.begin(), atomRanks.end(), 0);
    // RDKit❗✔️:   }
    // RDKit❗✔️:   auto getRankIdxPair = [&atomRanks](const MatchVectType &mv) {
    // RDKit❗✔️:     int aidx = mv.front().second;
    // RDKit❗✔️:     return std::make_pair(atomRanks[aidx], aidx);
    // RDKit❗✔️:   };
    // RDKit❗✔️:   std::vector<std::pair<int, int>> n_atoms;
    // RDKit❗✔️:   n_atoms.reserve(n_matches.size());
    // RDKit❗✔️:   std::transform(n_matches.begin(), n_matches.end(),
    // RDKit❗✔️:                  std::back_inserter(n_atoms), getRankIdxPair);
    // RDKit❗✔️:   std::vector<std::pair<int, int>> a_atoms;
    // RDKit❗✔️:   a_atoms.reserve(a_matches.size());
    // RDKit❗✔️:   std::transform(a_matches.begin(), a_matches.end(),
    // RDKit❗✔️:                  std::back_inserter(a_atoms), getRankIdxPair);
    // RDKit❗✔️:   if (df_canonicalOrdering) {
    // RDKit❗✔️:     std::sort(n_atoms.begin(), n_atoms.end());
    // RDKit❗✔️:     std::sort(a_atoms.begin(), a_atoms.end());
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    if canonical_order {
        if reserved > 0 && !(negative.is_empty() && acidic.is_empty()) {
            let ranks = rank_mol_atoms_with_prepared_state(
                state.topology,
                &CanonicalRankParams::default(),
                state.valence,
                state.rings,
            )?;
            negative.sort_unstable_by_key(|&index| (ranks[index], index));
            acidic.sort_unstable_by_key(|&index| (ranks[index], index));
        } else {
            negative.sort_unstable();
            acidic.sort_unstable();
        }
    }

    // RDKit❗✔️:   // merge n_atoms and a_atoms into one single list of
    // RDKit❗✔️:   // negatively charged sites that will be neutralized in
    // RDKit❗✔️:   // sequence
    // RDKit❗✔️:   std::vector<std::pair<int, int>> neg_atoms;
    // RDKit❗✔️:   neg_atoms.reserve(n_atoms.size() + a_atoms.size());
    // RDKit❗✔️:
    // RDKit❗✔️:   // insert the elements from n_atoms first, but skip those
    // RDKit❗✔️:   // that also appear in a_atoms and will be considered next
    // RDKit❗✔️:   boost::dynamic_bitset<> nonAcids(mol.getNumAtoms());
    // RDKit❗✔️:   nonAcids.set();
    // RDKit❗✔️:   for (const auto &pair : a_atoms) {
    // RDKit❗✔️:     nonAcids.reset(pair.second);
    // RDKit❗✔️:   }
    // RDKit❗✔️:   for (const auto &pair : n_atoms) {
    // RDKit❗✔️:     unsigned int idx = pair.second;
    // RDKit❗✔️:     if (!nonAcids[idx]) {
    // RDKit❗✔️:       continue;
    // RDKit❗✔️:     }
    // RDKit❗✔️:     neg_atoms.push_back(pair);
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    let mut is_acid = vec![false; state.topology.atoms.len()];
    for &site in &acidic {
        is_acid[site] = true;
    }
    negative.retain(|&site| !is_acid[site]);

    // RDKit❗✔️:   // insert the elements from a_atoms, but make sure that
    // RDKit❗✔️:   // the anions of monoprotic acids are not protonated multiple
    // RDKit❗✔️:   // times
    // RDKit❗✔️:   std::vector<int> skipChargeSep(mol.getNumAtoms());
    // RDKit❗✔️:   for (const auto &pair : a_atoms) {
    // RDKit❗✔️:     unsigned int idx = pair.second;
    // RDKit❗✔️:     Atom *atom = mol.getAtomWithIdx(idx);
    // RDKit❗✔️:     for (const auto &nbri :
    // RDKit❗✔️:          boost::make_iterator_range(mol.getAtomNeighbors(atom))) {
    // RDKit❗✔️:       const auto &nbr = (mol)[nbri];
    // RDKit❗✔️:       auto nbrIdx = nbr->getIdx();
    // RDKit❗✔️:       // if the neighbor has a positive charge,
    // RDKit❗✔️:       // neutralize only the negative charges that are not
    // RDKit❗✔️:       // already balanced within the functional group
    // RDKit❗✔️:       // (normally, at most once e.g., NO3-)
    // RDKit❗✔️:       auto nbrFormalCharge = nbr->getFormalCharge();
    // RDKit❗✔️:       if (nbrFormalCharge > 0) {
    // RDKit❗✔️:         if (skipChargeSep[nbrIdx] < nbrFormalCharge) {
    // RDKit❗✔️:           skipChargeSep[nbrIdx] += 1;
    // RDKit❗✔️:           skipChargeSep[idx] = 1;
    // RDKit❗✔️:         }
    // RDKit❗✔️:         break;
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   for (const auto &pair : a_atoms) {
    // RDKit❗✔️:     unsigned int idx = pair.second;
    // RDKit❗✔️:     if (skipChargeSep[idx]) {
    // RDKit❗✔️:       continue;
    // RDKit❗✔️:     }
    // RDKit❗✔️:     neg_atoms.push_back(pair);
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    let mut balanced = vec![0i8; state.topology.atoms.len()];
    for &site in &acidic {
        for neighbor in state.topology.adjacency.neighbors_of(site) {
            let index = neighbor.atom_index;
            let charge = state.topology.atoms[index].formal_charge();
            if charge > 0 {
                if balanced[index] < charge {
                    balanced[index] += 1;
                    balanced[site] = 1;
                }
                break;
            }
        }
    }
    negative.extend(acidic.into_iter().filter(|&site| balanced[site] == 0));
    // END RDKIT CPP FUNCTION
    Ok(negative)
}

fn remove_charge(
    state: &mut ChargeWorkingState<'_>,
    index: usize,
    charge: i8,
    hydrogen_delta: i8,
) -> Result<(), ChargePolicyError> {
    // BEGIN RDKIT CPP FUNCTION: Charge.cpp :: removeCharge
    // RDKit❗✔️: void removeCharge(Atom *atom, int charge, int hDelta) {
    // RDKit❗✔️:   atom->setNumExplicitHs(atom->getTotalNumHs() + hDelta);
    // RDKit❗✔️:   atom->setNoImplicit(true);
    // RDKit❗✔️:   atom->setFormalCharge(atom->getFormalCharge() - charge);
    // RDKit❗✔️:   BOOST_LOG(rdInfoLog) << "Removed " << ((charge > 0) ? "positive" : "negative")
    // RDKit❗✔️:                        << " charge.\n";
    // RDKit❗✔️:   // since we changed the number of explicit Hs, we need to update the
    // RDKit❗✔️:   // other valence parameters
    // RDKit❗✔️:   atom->updatePropertyCache(false);
    // RDKit❗✔️: }
    // END RDKIT CPP FUNCTION
    let id = AtomId::new(index);
    let hydrogens =
        total_hydrogen_count_from_cache(state.topology, Some(state.valence), id, false)?;
    let atom = &mut state.topology.atoms[index];
    // RDKit assigns the unsigned sum to the atom's uint8_t explicit-H field.
    atom.set_explicit_hydrogens((hydrogens as u8).wrapping_add_signed(hydrogen_delta));
    atom.set_no_implicit(true);
    atom.set_formal_charge(atom.formal_charge().wrapping_sub(charge));
    state.refresh_after_edit(id, false)
}

fn negative_h_delta(
    state: &ChargeWorkingState<'_>,
    index: usize,
    protonation_only: bool,
) -> Result<i8, ChargePolicyError> {
    // BEGIN RDKIT CPP FUNCTION: Charge.cpp :: hDeltaRemovingNeg / removeNegIfPossible
    // RDKit❗✔️: int hDeltaRemovingNeg(const Atom *atom, bool protonationOnly) {
    // RDKit❗✔️:   bool earlyAtom = isEarlyAtom(atom->getAtomicNum());
    // RDKit❗✔️:   bool hasHs = atom->getTotalNumHs();
    // RDKit❗✔️:   if (earlyAtom && (!hasHs || protonationOnly)) {
    // RDKit❗✔️:     return 0;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return earlyAtom ? -1 : 1;
    // RDKit❗✔️: }
    // RDKit❗✔️:
    // RDKit❗✔️: bool removeNegIfPossible(Atom *atom, bool protonationOnly) {
    // RDKit❗✔️:   int hDelta = hDeltaRemovingNeg(atom, protonationOnly);
    // RDKit❗✔️:   if (hDelta != 0) {
    // RDKit❗✔️:     removeCharge(atom, -1, hDelta);
    // RDKit❗✔️:     return true;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return false;
    // RDKit❗✔️: }
    // END RDKIT CPP FUNCTION
    let early = rdkit_is_early_atom(state.topology.atoms[index].atomic_number());
    let has_h = total_hydrogen_count_from_cache(
        state.topology,
        Some(state.valence),
        AtomId::new(index),
        false,
    )? != 0;
    Ok(if early {
        if !has_h || protonation_only { 0 } else { -1 }
    } else {
        1
    })
}

fn positive_h_delta(
    state: &ChargeWorkingState<'_>,
    index: usize,
    protonation_only: bool,
) -> Result<i8, ChargePolicyError> {
    // BEGIN RDKIT CPP FUNCTION: Charge.cpp :: hDeltaRemovingPos / canRemovePos / removePosIfPossible
    // RDKit❗✔️: int hDeltaRemovingPos(const Atom *atom, bool protonationOnly) {
    // RDKit❗✔️:   bool carbonOrEarlyAtom = (
    // RDKit❗✔️:       // the special case for C here was github #2792
    // RDKit❗✔️:       atom->getAtomicNum() == 6 || isEarlyAtom(atom->getAtomicNum()));
    // RDKit❗✔️:   if (carbonOrEarlyAtom && protonationOnly) {
    // RDKit❗✔️:     return 0;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   bool hasHs = atom->getTotalNumHs();
    // RDKit❗✔️:   if (!carbonOrEarlyAtom && !hasHs) {
    // RDKit❗✔️:     return 0;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return carbonOrEarlyAtom ? 1 : -1;
    // RDKit❗✔️: }
    // RDKit❗✔️:
    // RDKit❗✔️: bool canRemovePos(const Atom *atom, bool protonationOnly) {
    // RDKit❗✔️:   return hDeltaRemovingPos(atom, protonationOnly) != 0;
    // RDKit❗✔️: }
    // RDKit❗✔️:
    // RDKit❗✔️: bool removePosIfPossible(Atom *atom, bool protonationOnly) {
    // RDKit❗✔️:   int hDelta = hDeltaRemovingPos(atom, protonationOnly);
    // RDKit❗✔️:   if (hDelta != 0) {
    // RDKit❗✔️:     removeCharge(atom, +1, hDelta);
    // RDKit❗✔️:     return true;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return false;
    // RDKit❗✔️: }
    // END RDKIT CPP FUNCTION
    let element = state.topology.atoms[index].atomic_number();
    let carbon_or_early = element == 6 || rdkit_is_early_atom(element);
    if carbon_or_early && protonation_only {
        return Ok(0);
    }
    let has_h = total_hydrogen_count_from_cache(
        state.topology,
        Some(state.valence),
        AtomId::new(index),
        false,
    )? != 0;
    Ok(if carbon_or_early {
        1
    } else if has_h {
        -1
    } else {
        0
    })
}
