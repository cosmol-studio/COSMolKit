use std::{collections::BTreeSet, sync::OnceLock};

use cosmolkit_core::{
    RingInfo, ValenceAssignment, cached_total_valence_from_assignment,
    implicit_hydrogen_count_from_cache, required_valence_list,
};
use cosmolkit_model::{AtomId, CoordinateBlock, TopologyBlock};
use cosmolkit_search::SubstructMatchParams;

use crate::{
    ChargePolicyError,
    charge_working_state::{ChargeWorkingState, Rule},
    reionizer_catalog::{ACID_BASE_PAIRS, CHARGE_CORRECTIONS},
};

struct AcidBasePair {
    acid: Rule,
    base: Rule,
}

struct ReionizerRules {
    pairs: Vec<AcidBasePair>,
    corrections: Vec<(Rule, i8)>,
}

impl ReionizerRules {
    fn builtin() -> Result<&'static Self, ChargePolicyError> {
        // BEGIN RDKIT CPP FUNCTION: Charge.cpp :: Reionizer::Reionizer
        // RDKit❗✔️: Reionizer::Reionizer() {
        // RDKit❗✔️:   const AcidBaseCatalogParams *abparams =
        // RDKit❗✔️:       &(param_filename_flyweight(defaultCleanupParameters.acidbaseFile).get());
        // RDKit❗✔️:   this->d_abcat = new AcidBaseCatalog(abparams);
        // RDKit❗✔️:   this->d_ccs = CHARGE_CORRECTIONS;
        // RDKit❗✔️: }
        // END RDKIT CPP FUNCTION
        // BEGIN RDKIT CPP FUNCTION: AcidBaseCatalogUtils.cpp :: readPairs (built-in data) and getPair
        // RDKit❗✔️: std::vector<std::pair<ROMOL_SPTR, ROMOL_SPTR>> readPairs(
        // RDKit❗✔️:     const std::vector<std::tuple<std::string, std::string, std::string>>
        // RDKit❗✔️:         &data) {
        // RDKit❗✔️:   std::vector<std::pair<ROMOL_SPTR, ROMOL_SPTR>> pairs;
        // RDKit❗✔️:   for (const auto &tpl : data) {
        // RDKit❗✔️:     std::shared_ptr<std::pair<ROMol *, ROMol *>> mol_pair(
        // RDKit❗✔️:         getPair(std::get<0>(tpl), std::get<1>(tpl), std::get<2>(tpl)));
        // RDKit❗✔️:     pairs.emplace_back(ROMOL_SPTR(mol_pair->first),
        // RDKit❗✔️:                        ROMOL_SPTR(mol_pair->second));
        // RDKit❗✔️:   }
        // RDKit❗✔️:   return pairs;
        // RDKit❗✔️: }
        // RDKit❗✔️: std::pair<ROMol *, ROMol *> *getPair(const std::string &name,
        // RDKit❗✔️:                                      const std::string &acid_smarts,
        // RDKit❗✔️:                                      const std::string &base_smarts) {
        // RDKit❗✔️:   ROMol *acid(SmartsToMol(acid_smarts));
        // RDKit❗✔️:   if (!acid) {
        // RDKit❗✔️:     throw ValueErrorException("Failed parsing acid SMARTS: " + acid_smarts);
        // RDKit❗✔️:   }
        // RDKit❗✔️:   ROMol *base(SmartsToMol(base_smarts));
        // RDKit❗✔️:   if (!base) {
        // RDKit❗✔️:     delete acid;
        // RDKit❗✔️:     throw ValueErrorException("Failed parsing base SMARTS: " + base_smarts);
        // RDKit❗✔️:   }
        // RDKit❗✔️:
        // RDKit❗✔️:   acid->setProp(common_properties::_Name, name);
        // RDKit❗✔️:   base->setProp(common_properties::_Name, name);
        // RDKit❗✔️:
        // RDKit❗✔️:   return new std::pair<ROMol *, ROMol *>(acid, base);
        // RDKit❗✔️: }
        // END RDKIT CPP FUNCTION
        // All invocations use the same immutable catalog. Reuse compiled queries
        // even for corrections, which the source's per-call loop reparses.
        static RULES: OnceLock<Result<ReionizerRules, ChargePolicyError>> = OnceLock::new();
        RULES
            .get_or_init(|| {
                let pairs = ACID_BASE_PAIRS
                    .iter()
                    .map(|&(name, acid, base)| {
                        Ok(AcidBasePair {
                            acid: Rule::compile(name, acid)?,
                            base: Rule::compile(name, base)?,
                        })
                    })
                    .collect::<Result<Vec<_>, ChargePolicyError>>()?;
                let corrections = CHARGE_CORRECTIONS
                    .iter()
                    .map(|&(name, smarts, charge)| Ok((Rule::compile(name, smarts)?, charge)))
                    .collect::<Result<Vec<_>, ChargePolicyError>>()?;
                Ok(Self { pairs, corrections })
            })
            .as_ref()
            .map_err(Clone::clone)
    }
}

/// Apply the built-in charge corrections and competitive reionization to the
/// whole detached graph, preserving atom and bond indices.
///
/// A source chemistry error can leave partial edits and their readable valence
/// rows in the mutable outputs; live-molecule transaction policy is caller-owned.
pub fn reionize(
    topology: &mut TopologyBlock,
    coordinates: &CoordinateBlock,
    rings: Option<&RingInfo>,
    valence: &mut Option<ValenceAssignment>,
) -> Result<(), ChargePolicyError> {
    // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/MolStandardize/Charge.cpp :: Reionizer::reionizeInPlace
    // RDKit❗✔️: void Reionizer::reionizeInPlace(RWMol &mol) {
    // RDKit❗✔️:   PRECONDITION(this->d_abcat, "");
    // RDKit❗✔️:   const AcidBaseCatalogParams *abparams = this->d_abcat->getCatalogParams();
    // RDKit❗✔️:
    // RDKit❗✔️:   PRECONDITION(abparams, "");
    // RDKit❗✔️:   const std::vector<std::pair<ROMOL_SPTR, ROMOL_SPTR>> abpairs =
    // RDKit❗✔️:       abparams->getPairs();
    // RDKit❗✔️:
    let rules = ReionizerRules::builtin()?;
    let mut state = ChargeWorkingState::prepare(topology, coordinates, rings, valence)?;

    // RDKit❗✔️:   int start_charge = MolOps::getFormalCharge(mol);
    // RDKit❗✔️:
    // RDKit❗✔️:   for (const auto &cc : this->d_ccs) {
    // RDKit❗✔️:     std::vector<MatchVectType> res;
    // RDKit❗✔️:     ROMOL_SPTR ccmol(SmartsToMol(cc.Smarts));
    // RDKit❗✔️:     unsigned int matches = SubstructMatch(mol, *ccmol, res);
    // RDKit❗✔️:     if (matches) {
    // RDKit❗✔️:       for (const auto &match : res) {
    // RDKit❗✔️:         for (const auto &pair : match) {
    // RDKit❗✔️:           auto idx = pair.second;
    // RDKit❗✔️:           Atom *atom = mol.getAtomWithIdx(idx);
    // RDKit❗✔️:           BOOST_LOG(rdInfoLog)
    // RDKit❗✔️:               << "Applying charge correction " << cc.Name << " "
    // RDKit❗✔️:               << atom->getSymbol() << " " << cc.Charge << "\n";
    // RDKit❗✔️:           atom->setFormalCharge(cc.Charge);
    // RDKit❗✔️:         }
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   int current_charge = MolOps::getFormalCharge(mol);
    // RDKit❗✔️:   int charge_diff = current_charge - start_charge;
    let initial_charge = state.total_formal_charge();
    let all_matches = SubstructMatchParams::default();
    for (rule, charge) in &rules.corrections {
        for mapping in state.mappings(rule, &all_matches)? {
            for index in mapping {
                state.topology.atoms[index].set_formal_charge(*charge);
            }
        }
    }
    let current_charge = state.total_formal_charge();
    let mut charge_diff = current_charge - initial_charge;

    // RDKit❗✔️:   // std::cout << "Current charge: " << current_charge << std::endl;
    // RDKit❗✔️:   // std::cout << "Charge diff: " << charge_diff << std::endl;
    // RDKit❗✔️:
    // RDKit❗✔️:   // If molecule is now neutral, assume everything is now fixed
    // RDKit❗✔️:   // But otherwise, if charge has become more positive,
    // RDKit❗✔️:   // look for additional protonated acid groups to ionize
    // RDKit❗✔️:
    // RDKit❗✔️:   if (current_charge != 0) {
    // RDKit❗✔️:     while (charge_diff > 0) {
    // RDKit❗✔️:       // returns the acid strength ranking (ppos)
    // RDKit❗✔️:       // and the substruct match (poccur) in a pair
    // RDKit❗✔️:       std::shared_ptr<std::pair<unsigned int, std::vector<unsigned int>>> res(
    // RDKit❗✔️:           this->strongestProtonated(mol, abpairs));
    // RDKit❗✔️:       if (res == nullptr) {
    // RDKit❗✔️:         break;
    // RDKit❗✔️:       } else {
    // RDKit❗✔️:         unsigned int ppos = res->first;
    // RDKit❗✔️:         std::vector<unsigned int> poccur = res->second;
    // RDKit❗✔️:         std::string abname;
    // RDKit❗✔️:         std::pair<ROMOL_SPTR, ROMOL_SPTR> abpair = abpairs[ppos];
    // RDKit❗✔️:         (abpair.first)->getProp(common_properties::_Name, abname);
    // RDKit❗✔️:         BOOST_LOG(rdInfoLog) << "Ionizing " << abname
    // RDKit❗✔️:                              << " to balance previous charge corrections\n";
    // RDKit❗✔️:         Atom *patom = mol.getAtomWithIdx(poccur.back());
    // RDKit❗✔️:         patom->setFormalCharge(patom->getFormalCharge() - 1);
    // RDKit❗✔️:
    // RDKit❗✔️:         if (patom->getNumExplicitHs() > 0) {
    // RDKit❗✔️:           patom->setNumExplicitHs(patom->getNumExplicitHs() - 1);
    // RDKit❗✔️:         }
    // RDKit❗✔️:
    // RDKit❗✔️:         patom->updatePropertyCache();
    // RDKit❗✔️:         --charge_diff;
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:
    // RDKit❗✔️:   // std::cout << MolToSmiles(mol) << std::endl;
    // RDKit❗✔️:   // std::cout << "Charge diff: " << charge_diff << std::endl;
    if current_charge != 0 {
        while charge_diff > 0 {
            let Some((_, donor)) = strongest_protonated(&state, &rules.pairs)? else {
                break;
            };
            let atom = &mut state.topology.atoms[donor.index()];
            atom.set_formal_charge(atom.formal_charge().wrapping_sub(1));
            if atom.explicit_hydrogens() > 0 {
                atom.set_explicit_hydrogens(atom.explicit_hydrogens() - 1);
            }
            state.refresh_after_edit(donor, true)?;
            charge_diff -= 1;
        }
    }

    // RDKit❗✔️:
    // RDKit❗✔️:   std::set<std::vector<unsigned int>> already_moved;
    // RDKit❗✔️:   while (true) {
    // RDKit❗✔️:     std::shared_ptr<std::pair<unsigned int, std::vector<unsigned int>>> sp_res(
    // RDKit❗✔️:         this->strongestProtonated(mol, abpairs));
    // RDKit❗✔️:     std::shared_ptr<std::pair<unsigned int, std::vector<unsigned int>>> wi_res(
    // RDKit❗✔️:         this->weakestIonized(mol, abpairs));
    // RDKit❗✔️:     if (sp_res != nullptr && wi_res != nullptr) {
    // RDKit❗✔️:       unsigned int ppos = sp_res->first;
    // RDKit❗✔️:       unsigned int ipos = wi_res->first;
    // RDKit❗✔️:       std::vector<unsigned int> poccur = sp_res->second;
    // RDKit❗✔️:       std::vector<unsigned int> ioccur = wi_res->second;
    // RDKit❗✔️:       if (ppos < ipos) {
    // RDKit❗✔️:         if (poccur.back() == ioccur.back()) {
    // RDKit❗✔️:           // Bad! H wouldn't be moved, resulting in infinite loop.
    // RDKit❗✔️:           BOOST_LOG(rdInfoLog)
    // RDKit❗✔️:               << "Aborted reionization due to unexpected situation\n";
    // RDKit❗✔️:           break;
    // RDKit❗✔️:         }
    // RDKit❗✔️:
    // RDKit❗✔️:         std::vector<unsigned int> key = {poccur.back(), ioccur.back()};
    // RDKit❗✔️:         std::sort(key.begin(), key.end());
    // RDKit❗✔️:         const bool is_in = already_moved.find(key) != already_moved.end();
    // RDKit❗✔️:         if (is_in) {
    // RDKit❗✔️:           BOOST_LOG(rdInfoLog)
    // RDKit❗✔️:               << "Aborting reionization to avoid infinite loop due \
    // RDKit❗✔️: 								to it being ambiguous where to put a Hydrogen\n";
    // RDKit❗✔️:           break;
    // RDKit❗✔️:         }
    // RDKit❗✔️:         already_moved.insert(key);
    // RDKit❗✔️:
    // RDKit❗✔️:         std::string prot_name, ionized_name;
    // RDKit❗✔️:         std::pair<ROMOL_SPTR, ROMOL_SPTR> prot_pair = abpairs[ppos];
    // RDKit❗✔️:         std::pair<ROMOL_SPTR, ROMOL_SPTR> ionized_pair = abpairs[ipos];
    // RDKit❗✔️:         (prot_pair.first)->getProp(common_properties::_Name, prot_name);
    // RDKit❗✔️:         (ionized_pair.first)->getProp(common_properties::_Name, ionized_name);
    // RDKit❗✔️:
    // RDKit❗✔️:         BOOST_LOG(rdInfoLog) << "Moved proton from " << prot_name << " to "
    // RDKit❗✔️:                              << ionized_name << "\n";
    let mut moved = BTreeSet::new();
    loop {
        // Both searches run in source order, even when the first misses.
        let donor = strongest_protonated(&state, &rules.pairs)?;
        let acceptor = weakest_ionized(&state, &rules.pairs)?;
        let (Some((acid_rank, donor)), Some((base_rank, acceptor))) = (donor, acceptor) else {
            break;
        };
        if acid_rank >= base_rank || donor == acceptor {
            break;
        }
        if !moved.insert((donor.min(acceptor), donor.max(acceptor))) {
            break;
        }

        // RDKit❗✔️:         // Remove hydrogen from strongest protonated
        // RDKit❗✔️:         Atom *patom = mol.getAtomWithIdx(poccur.back());
        // RDKit❗✔️:         patom->setFormalCharge(patom->getFormalCharge() - 1);
        // RDKit❗✔️:         // If no implicit Hs to autoremove, and at least 1 explicit H to
        // RDKit❗✔️:         // remove,
        // RDKit❗✔️:         //  reduce explicit count by 1
        // RDKit❗✔️:         if (patom->getNumImplicitHs() == 0 && patom->getNumExplicitHs() > 0) {
        // RDKit❗✔️:           patom->setNumExplicitHs(patom->getNumExplicitHs() - 1);
        // RDKit❗✔️:           // TODO: Remove any chiral label on patom?
        // RDKit❗✔️:         }
        // RDKit❗✔️:         patom->updatePropertyCache();
        // RDKit❗✔️:
        let atom = &mut state.topology.atoms[donor.index()];
        atom.set_formal_charge(atom.formal_charge().wrapping_sub(1));
        if implicit_hydrogen_count_from_cache(atom, Some(state.valence))
            .map_err(ChargePolicyError::after_edit)?
            == 0
            && atom.explicit_hydrogens() > 0
        {
            atom.set_explicit_hydrogens(atom.explicit_hydrogens() - 1);
        }
        state.refresh_after_edit(donor, true)?;

        // RDKit❗✔️:         // Add hydrogen to weakest ionized
        // RDKit❗✔️:         Atom *iatom = mol.getAtomWithIdx(ioccur.back());
        // RDKit❗✔️:         iatom->setFormalCharge(iatom->getFormalCharge() + 1);
        // RDKit❗✔️:         // Increase explicit H count if no implicit, or aromatic N or P,
        // RDKit❗✔️:         // or non default valence state
        // RDKit❗✔️:         const PeriodicTable *table = PeriodicTable::getTable();
        // RDKit❗✔️:         INT_VECT valence_list = table->getValenceList(iatom->getAtomicNum());
        // RDKit❗✔️:         bool found =
        // RDKit❗✔️:             (std::find(valence_list.begin(), valence_list.end(),
        // RDKit❗✔️:                        iatom->getTotalValence()) != valence_list.end());
        // RDKit❗✔️:         if (iatom->getNoImplicit() ||
        // RDKit❗✔️:             ((patom->getAtomicNum() == 7 || patom->getAtomicNum() == 15) &&
        // RDKit❗✔️:              patom->getIsAromatic()) ||
        // RDKit❗✔️:             !found) {
        // RDKit❗✔️:           iatom->setNumExplicitHs(iatom->getNumExplicitHs() + 1);
        // RDKit❗✔️:         }
        // RDKit❗✔️:         iatom->updatePropertyCache();
        let donor = &state.topology.atoms[donor.index()];
        let donor_is_aromatic_np = matches!(donor.atomic_number(), 7 | 15) && donor.is_aromatic();
        let atom = &mut state.topology.atoms[acceptor.index()];
        atom.set_formal_charge(atom.formal_charge().wrapping_add(1));
        let possible_valences = required_valence_list(atom.atomic_number())?;
        let old_valence = cached_total_valence_from_assignment(atom, Some(state.valence))
            .map_err(ChargePolicyError::after_edit)?;
        if atom.no_implicit() || donor_is_aromatic_np || !possible_valences.contains(&old_valence) {
            atom.set_explicit_hydrogens(atom.explicit_hydrogens().wrapping_add(1));
        }
        state.refresh_after_edit(acceptor, true)?;
    }
    // RDKit❗✔️:       } else {
    // RDKit❗✔️:         break;
    // RDKit❗✔️:       }
    // RDKit❗✔️:     } else {
    // RDKit❗✔️:       break;
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }  // while loop
    // RDKit❗✔️: }
    // END RDKIT CPP FUNCTION
    Ok(())
}

fn strongest_protonated(
    state: &ChargeWorkingState<'_>,
    pairs: &[AcidBasePair],
) -> Result<Option<(usize, AtomId)>, ChargePolicyError> {
    // BEGIN RDKIT CPP FUNCTION: Charge.cpp :: Reionizer::strongestProtonated
    // RDKit❗✔️: std::pair<unsigned int, std::vector<unsigned int>> *
    // RDKit❗✔️: Reionizer::strongestProtonated(
    // RDKit❗✔️:     const ROMol &mol,
    // RDKit❗✔️:     const std::vector<std::pair<ROMOL_SPTR, ROMOL_SPTR>> &abpairs) {
    // RDKit❗✔️:   // position is the position in the acid list.
    // RDKit❗✔️:   unsigned int position = 0;
    // RDKit❗✔️:   for (const auto &abpair : abpairs) {
    // RDKit❗✔️:     RDKit::MatchVectType res;
    // RDKit❗✔️:     unsigned int matches = SubstructMatch(mol, *(abpair.first), res);
    // RDKit❗✔️:     if (matches > 0) {
    // RDKit❗✔️:       std::vector<unsigned int> occurrence;
    // RDKit❗✔️:       for (const auto &pair : res) {
    // RDKit❗✔️:         occurrence.push_back(pair.second);
    // RDKit❗✔️:       }
    // RDKit❗✔️:       return new std::pair<unsigned int, std::vector<unsigned int>>(position,
    // RDKit❗✔️:                                                                     occurrence);
    // RDKit❗✔️:     }
    // RDKit❗✔️:     ++position;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return nullptr;
    // RDKit❗✔️: }
    // END RDKIT CPP FUNCTION
    first_ion_site(
        state,
        pairs
            .iter()
            .enumerate()
            .map(|(index, pair)| (index, &pair.acid)),
    )
}

fn weakest_ionized(
    state: &ChargeWorkingState<'_>,
    pairs: &[AcidBasePair],
) -> Result<Option<(usize, AtomId)>, ChargePolicyError> {
    // BEGIN RDKIT CPP FUNCTION: Charge.cpp :: Reionizer::weakestIonized
    // RDKit❗✔️: std::pair<unsigned int, std::vector<unsigned int>> *Reionizer::weakestIonized(
    // RDKit❗✔️:     const ROMol &mol,
    // RDKit❗✔️:     const std::vector<std::pair<ROMOL_SPTR, ROMOL_SPTR>> &abpairs) {
    // RDKit❗✔️:   // position is the position in the acid list.
    // RDKit❗✔️:   unsigned int position = 0;
    // RDKit❗✔️:   for (const auto &abpair : boost::adaptors::reverse(abpairs)) {
    // RDKit❗✔️:     RDKit::MatchVectType res;
    // RDKit❗✔️:     unsigned int matches = SubstructMatch(mol, *(abpair.second), res);
    // RDKit❗✔️:     if (matches > 0) {
    // RDKit❗✔️:       std::vector<unsigned int> occurrence;
    // RDKit❗✔️:       for (const auto &pair : res) {
    // RDKit❗✔️:         occurrence.push_back(pair.second);
    // RDKit❗✔️:       }
    // RDKit❗✔️:       return new std::pair<unsigned int, std::vector<unsigned int>>(
    // RDKit❗✔️:           (abpairs.size() - position - 1), occurrence);
    // RDKit❗✔️:     }
    // RDKit❗✔️:     ++position;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return nullptr;
    // RDKit❗✔️: }
    // END RDKIT CPP FUNCTION
    first_ion_site(
        state,
        pairs
            .iter()
            .enumerate()
            .rev()
            .map(|(index, pair)| (index, &pair.base)),
    )
}

fn first_ion_site<'a>(
    state: &ChargeWorkingState<'_>,
    rules: impl Iterator<Item = (usize, &'a Rule)>,
) -> Result<Option<(usize, AtomId)>, ChargePolicyError> {
    // BEGIN RDKIT CPP FUNCTION: third_party/rdkit/Code/GraphMol/Substruct/SubstructMatch.h :: SubstructMatch (single result)
    // RDKit❗✔️: template <typename T1, typename T2>
    // RDKit❗✔️: bool SubstructMatch(T1 &mol, const T2 &query, MatchVectType &matchVect,
    // RDKit❗✔️:                     bool recursionPossible = true, bool useChirality = false,
    // RDKit❗✔️:                     bool useQueryQueryMatches = false) {
    // RDKit❗✔️:   SubstructMatchParameters params;
    // RDKit❗✔️:   params.recursionPossible = recursionPossible;
    // RDKit❗✔️:   params.useChirality = useChirality;
    // RDKit❗✔️:   params.useQueryQueryMatches = useQueryQueryMatches;
    // RDKit❗✔️:   params.maxMatches = 1;
    // RDKit❗✔️:   std::vector<MatchVectType> matchVects = SubstructMatch(mol, query, params);
    // RDKit❗✔️:   if (matchVects.size()) {
    // RDKit❗✔️:     matchVect = matchVects.front();
    // RDKit❗✔️:   } else {
    // RDKit❗✔️:     matchVect.clear();
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return matchVect.size() != 0;
    // RDKit❗✔️: };
    // END RDKIT CPP FUNCTION
    let params = SubstructMatchParams {
        max_matches: 1,
        ..Default::default()
    };
    for (rank, rule) in rules {
        let mappings = state.mappings(rule, &params)?;
        if let Some(mapping) = mappings.first() {
            let site = *mapping
                .last()
                .expect("built-in acid/base query has an atom");
            return Ok(Some((rank, AtomId::new(site))));
        }
    }
    Ok(None)
}
