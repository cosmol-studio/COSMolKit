use super::{
    Assignment, Group,
    fingerprint::{fingerprint, hash_bytes},
    rank::{ChargePattern, Ranking},
};
use crate::Error;
use std::collections::HashSet;

// A completed bond path claims its temporary identity *before* electron
// placement. A rejected first witness must still shadow later witnesses.
pub(super) struct Collector {
    pub ranking: Ranking,
    pub(super) visited: HashSet<u64>,
    nonbonded: Vec<u8>,
    charges: Vec<i8>,
    active: Vec<usize>,
}

impl Collector {
    pub fn seeded(group: &Group, orders: &[u8]) -> Result<Self, Error> {
        // RDKit❗✔️: void AtomElectrons::initTvNbFcFromAtom() {
        // RDKit❗✔️:   d_tv = d_atom->getTotalValence();
        // RDKit❗✔️:   d_fc = d_atom->getFormalCharge();
        // RDKit❗✔️:   d_nb = oe() - d_tv - d_fc;
        // RDKit❗✔️: }
        // RDKit❗✔️: void ConjElectrons::initCeFromMol() {
        // RDKit❗✔️:   for (ConjAtomMap::const_iterator it = d_conjAtomMap.begin();
        // RDKit❗✔️:        it != d_conjAtomMap.end(); ++it) {
        // RDKit❗✔️:     it->second->initTvNbFcFromAtom();
        // RDKit❗✔️:   }
        // RDKit❗✔️:   for (ConjBondMap::const_iterator it = d_conjBondMap.begin();
        // RDKit❗✔️:        it != d_conjBondMap.end(); ++it) {
        // RDKit❗✔️:     it->second->initOrderFromBond();
        // RDKit❗✔️:   }
        // RDKit❗✔️:   d_currElectrons = 0;
        // RDKit❗✔️: }
        // RDKit❗✔️:   auto *ceCopy = new ConjElectrons(*ce);
        // RDKit❗✔️:   // the first ConjElectrons object has the user-supplied bond
        // RDKit❗✔️:   // and formal charge arrangement and is stored as such
        // RDKit❗✔️:   ce->initCeFromMol();
        // RDKit❗✔️:   // we ignore the result of the call to checkChargesAndBondOrders()
        // RDKit❗✔️:   // but we need to call it so that the HAVE_CATION_RIGHT_OF_N flag
        // RDKit❗✔️:   // may eventually be set
        // RDKit❗✔️:   ce->checkChargesAndBondOrders();
        // RDKit❗✔️:   ce->computeMetrics();
        // RDKit❗✔️:   ce->updateDegCount(ceDegCount);
        // RDKit❗✔️:   ce->storeFP(ceMap, fpFlags);
        // RDKit❗✔️:   ce = ceCopy;
        let mut valence = Vec::new();
        let mut nonbonded = Vec::new();
        let mut charges = Vec::new();
        for id in &group.region.atoms {
            let a = &group.molecule.atoms[id.index()];
            let q = group.molecule.graph.atoms[id.index()].formal_charge();
            charges.push(q);
            valence.push(a.valence as u8);
            nonbonded.push((a.outer - a.valence - i32::from(q)) as u8);
        }
        let mut ranking = Ranking::new();
        let seed = Assignment {
            valence: &valence,
            nonbonded: &nonbonded,
            charges: &charges,
            orders,
        };
        let (_, pattern) = check(group, &seed);
        ranking.store(group, &seed, pattern, true)?;
        Ok(Self {
            ranking,
            visited: HashSet::new(),
            nonbonded,
            charges,
            active: Vec::new(),
        })
    }

    // Replay reuses the ranked prefix, but tracks only visits after it.
    pub fn for_replay(&self) -> Self {
        Self {
            ranking: self.ranking.clone(),
            visited: HashSet::new(),
            nonbonded: vec![0; self.nonbonded.len()],
            charges: vec![0; self.charges.len()],
            active: Vec::new(),
        }
    }

    pub fn visit(
        &mut self,
        group: &Group,
        valence: &[u8],
        orders: &[u8],
        available: u32,
    ) -> Result<bool, Error> {
        // RDKit❗✔️:   const unsigned int fpFlags =
        // RDKit❗✔️:       ConjElectrons::FP_ATOMS |
        // RDKit❗✔️:       ((d_flags & KEKULE_ALL) ? ConjElectrons::FP_BONDS : 0);
        // RDKit❗✔️:   const unsigned int fpFlagsTmp =
        // RDKit❗✔️:       ((d_flags & KEKULE_ALL) ? ConjElectrons::FP_BONDS
        // RDKit❗✔️:                               : ConjElectrons::FP_ATOMS);
        // RDKit❗✔️:   unsigned int nb = d_mol->getNumBonds();
        // RDKit❗✔️:   unsigned int na = d_mol->getNumAtoms();
        // RDKit❗✔️: bool ConjElectrons::haveFP(CESet &ceSet, unsigned int flags) {
        // RDKit❗✔️:   // return true if the FP did not already exist in ceMap,
        // RDKit❗✔️:   // false if it did
        // RDKit❗✔️:   return ceSet.insert(computeFP(flags)).second;
        // RDKit❗✔️: }
        // RDKit❗✔️:     if (ce) {
        // RDKit❗✔️:       // if this bond arrangement was already stored previously,
        // RDKit❗✔️:       // discard it
        // RDKit❗✔️:       if (!ce->haveFP(ceSetTmp, fpFlagsTmp)) {
        // RDKit❗✔️:         delete ce;
        // RDKit❗✔️:       } else {
        // RDKit❗✔️:         // enumerate possible non-bonded electron
        // RDKit❗✔️:         // arrangements, and store them in ceMap
        // RDKit❗✔️:         ce->enumerateNonBonded(ceMap, ceDegCount, ceStats);
        // RDKit❗✔️:         delete ce;
        let key = if group.options.kekule_all {
            fingerprint(&[], &[], orders)
        } else {
            hash_bytes(valence)
        };
        if !self.visited.insert(key) {
            return Ok(false);
        }
        group
            .limits
            .charge(2 * size_of::<u64>(), "supplier fingerprints")?;
        self.place(group, valence, orders, available)?;
        // RDKit❗✔️:         if (ceDegCount.size() >= d_maxStructs) {
        // RDKit❗✔️:           break;
        // RDKit❗✔️:         }
        // RDKit❗✔️:       }
        Ok(self.ranking.level_count() >= group.options.max_structures)
    }

    fn place(
        &mut self,
        group: &Group,
        valence: &[u8],
        orders: &[u8],
        available: u32,
    ) -> Result<(), Error> {
        // RDKit❗✔️: void ConjElectrons::enumerateNonBonded(CEMap &ceMap, CEDegCount &ceDegCount,
        // RDKit❗✔️:                                        CEStats &ceStats) {
        // RDKit❗✔️:   // the way we compute FPs for a resonance structure depends
        // RDKit❗✔️:   // on whether we want to enumerate all Kekule structures
        // RDKit❗✔️:   // or not; in the first case, we also include bond orders
        // RDKit❗✔️:   // in the FP computation in addition to atom valences
        // RDKit❗✔️:   const unsigned int fpFlags =
        // RDKit❗✔️:       FP_ATOMS |
        // RDKit❗✔️:       ((d_parent->flags() & ResonanceMolSupplier::KEKULE_ALL) ? FP_BONDS : 0);
        // RDKit❗✔️:   // count how many atoms need non-bonded electrons to complete
        // RDKit❗✔️:   // their octet ant store their indices in aiVec
        // RDKit❗✔️:   std::vector<unsigned int> aiVec;
        // RDKit❗✔️:   unsigned int nbTotal = 0;
        // RDKit❗✔️:   for (ConjAtomMap::const_iterator it = d_conjAtomMap.begin();
        // RDKit❗✔️:        it != d_conjAtomMap.end(); ++it) {
        // RDKit❗✔️:     unsigned int nb = it->second->neededNbForOctet();
        // RDKit❗✔️:     if (nb) {
        // RDKit❗✔️:       nbTotal += nb;
        // RDKit❗✔️:       aiVec.push_back(it->first);
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if (nbTotal > currElectrons()) {
        // RDKit❗✔️:     // if  the electrons required to satisfy all octets
        // RDKit❗✔️:     // are more than those currently available, some atoms will
        // RDKit❗✔️:     // be satisfied and some won't: we enumerate all permutations
        // RDKit❗✔️:     // of the unsatisfied atoms
        // RDKit❗✔️:     unsigned int missingElectrons = nbTotal - currElectrons();
        // RDKit❗✔️:     // number of atoms which won't have a complete octet
        // RDKit❗✔️:     unsigned int numCand = (missingElectrons - 1) / 2 + 1;
        // RDKit❗✔️:     unsigned int numComb;
        // RDKit❗✔️:     unsigned int v;
        // RDKit❗✔️:     // depending on the number of atoms which won't have a complete
        // RDKit❗✔️:     // octet and the number of those which need non-bonded electrons
        // RDKit❗✔️:     // we compute the number of permutations (numComb) and a
        // RDKit❗✔️:     // binary code (v) which indicates which of the atom indices in
        // RDKit❗✔️:     // aiVec will be octet-unsatisfied for each permutation
        // RDKit❗✔️:     ResonanceUtils::getNumCombStartV(numCand, aiVec.size(), numComb, v);
        self.active.clear();
        let mut needed = 0;
        for (n, &v) in self.nonbonded.iter_mut().zip(valence) {
            *n = 8 - 2 * v;
            needed += u32::from(*n);
        }
        if needed < available {
            return Ok(());
        }
        if needed == available {
            // RDKit❗✔️:     delete ceCopy;
            // RDKit❗✔️:   } else if (nbTotal == currElectrons()) {
            // RDKit❗✔️:     ConjElectrons *ce = new ConjElectrons(*this);
            // RDKit❗✔️:     // if the electrons required to satisfy all octets
            // RDKit❗✔️:     // are as many as those currently available, assignment
            // RDKit❗✔️:     // is univocal
            // RDKit❗✔️:     ce->assignNonBonded();
            // RDKit❗✔️:     // delete this candidate if it fails the formal charge check
            // RDKit❗✔️:     if (!ce->assignFormalChargesAndStore(ceMap, ceDegCount, ceStats, fpFlags)) {
            // RDKit❗✔️:       delete ce;
            // RDKit❗✔️:     }
            // RDKit❗✔️:   }
            // RDKit❗✔️:   // if the electrons required to satisfy all octets are less
            // RDKit❗✔️:   // than those currently available, we must have failed the bond
            // RDKit❗✔️:   // assignment
            // RDKit❗✔️: }
            return self.submit(group, valence, orders, 0);
        }
        let pairs = (needed - available).div_ceil(2);
        if pairs > 32 {
            return Err(Error::Range("RDKit nonbonded mask"));
        }
        // Every mask removes at least this many pairs, including the
        // saturated 32-bit mask. Check the range before skipping the masks.
        if !group.options.allow_incomplete_octets && self.ranking.dominated(2 * pairs) {
            return Ok(());
        }
        for (i, &n) in self.nonbonded.iter().enumerate() {
            if n > 0 {
                self.active.push(i);
            }
        }
        let n = self.active.len() as u32;
        let count = source_count(n, pairs);
        if count == 0 {
            return Ok(());
        }
        {
            let mut left = 0u32;
            let mut right = 0u32;
            let mut nleft = 0;
            let mut nright = 0;
            // Removing a pair increases formal charge by two. A nonnegative
            // site cannot be picked; a negative carbon cannot coexist with
            // an incomplete octet to its right.
            for (bit, &i) in self.active.iter().enumerate() {
                let v = group.outer(i);
                if v + i32::from(valence[i]) >= 8 {
                    continue;
                }
                let mask = if bit < 32 { 1 << bit } else { 0 };
                if v <= 4 {
                    left |= mask;
                    nleft += 1;
                } else {
                    right |= mask;
                    nright += 1;
                }
            }
            let all = nleft + nright;
            let mut result = Ok(());
            let mut emit = |mask| {
                if ordinal(mask) >= u64::from(count) {
                    return false;
                }
                result = self.submit(group, valence, orders, mask);
                result.is_ok()
            };
            if pairs == all && (left | right).count_ones() == pairs {
                emit(left | right);
            } else if pairs < all && group.options.allow_incomplete_octets {
                if pairs < nleft {
                    subsets(left, pairs, emit);
                } else if nleft == left.count_ones() {
                    subsets(right, pairs - nleft, |m| emit(left | m));
                }
            }
            result?;
        }
        // The unsigned 32-bit successor saturates at all ones. Repeating
        // the identical assignment cannot change the stored result.
        if n > 32 && u64::from(count) > choose(32, pairs) {
            self.submit(group, valence, orders, u32::MAX)?;
        }
        Ok(())
    }

    fn submit(
        &mut self,
        group: &Group,
        valence: &[u8],
        orders: &[u8],
        mut mask: u32,
    ) -> Result<(), Error> {
        group.limits.check()?;
        // RDKit❗✔️:     // if there are multiple permutations, make a copy of the original
        // RDKit❗✔️:     // ConjElectrons object, since the latter will be modified
        // RDKit❗✔️:     ConjElectrons *ceCopy = new ConjElectrons(*this);
        // RDKit❗✔️:     // enumerate all permutations
        // RDKit❗✔️:     for (unsigned int c = 0; c < numComb; ++c) {
        // RDKit❗✔️:       ConjElectrons *ce = new ConjElectrons(*ceCopy);
        // RDKit❗✔️:       unsigned int vc = v;
        // RDKit❗✔️:       for (unsigned int i : aiVec) {
        // RDKit❗✔️:         AtomElectrons *ae = ce->getAtomElectronsWithIdx(i);
        // RDKit❗✔️:         unsigned int e = ae->neededNbForOctet();
        // RDKit❗✔️:         // if this atom was chosen to be octet-unsatisfied in
        // RDKit❗✔️:         // this permutation, give it one electron pair less than
        // RDKit❗✔️:         // its need (which most likely means no electrons at all)
        // RDKit❗✔️:         if (vc & 1) {
        // RDKit❗✔️:           e -= 2;
        // RDKit❗✔️:         }
        // RDKit❗✔️:         ce->decrCurrElectrons(e);
        // RDKit❗✔️:         ae->assignNonBonded(e);
        // RDKit❗✔️:         vc >>= 1;
        // RDKit❗✔️:       }
        // RDKit❗✔️:       // delete this candidate if it fails the formal charge check
        // RDKit❗✔️:       if (!ce->assignFormalChargesAndStore(ceMap, ceDegCount, ceStats,
        // RDKit❗✔️:                                            fpFlags)) {
        // RDKit❗✔️:         delete ce;
        // RDKit❗✔️:       }
        // RDKit❗✔️:       // get the next binary code
        // RDKit❗✔️:       ResonanceUtils::updateV(v);
        // RDKit❗✔️:     }
        for &i in &self.active {
            self.nonbonded[i] = 8 - 2 * valence[i] - 2 * (mask as u8 & 1);
            mask >>= 1;
        }
        // RDKit❗✔️: void ConjElectrons::assignFormalCharge() {
        // RDKit❗✔️:   for (ConjAtomMap::const_iterator it = d_conjAtomMap.begin();
        // RDKit❗✔️:        it != d_conjAtomMap.end(); ++it) {
        // RDKit❗✔️:     it->second->assignFormalCharge();
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        let skip_separated = self.ranking.can_skip_separated(group.options);
        let mut positive = false;
        let mut negative = false;
        for (i, q) in self.charges.iter_mut().enumerate() {
            *q = (group.outer(i) - i32::from(valence[i]) - i32::from(self.nonbonded[i])) as i8;
            positive |= *q > 0;
            negative |= *q < 0;
            if skip_separated && positive && negative {
                return Ok(());
            }
        }
        let form = Assignment {
            valence,
            orders,
            charges: &self.charges,
            nonbonded: &self.nonbonded,
        };
        let (ok, pattern) = check(group, &form);
        if ok {
            self.ranking.store(group, &form, pattern, false)?;
        }
        Ok(())
    }
}

fn check(group: &Group, a: &Assignment) -> (bool, ChargePattern) {
    // RDKit❗✔️: bool ConjElectrons::checkChargesAndBondOrders() {
    // RDKit❗✔️:   bool areAcceptable = true;
    // RDKit❗✔️:   bool haveIncompleteOctetRightOfC = false;
    // RDKit❗✔️:   bool haveNitrogenGroup = false;
    // RDKit❗✔️:   bool havePosLeftOfN = false;
    // RDKit❗✔️:   bool haveNegLeftOfN = false;
    // RDKit❗✔️:   for (ConjAtomMap::const_iterator it = d_conjAtomMap.begin();
    // RDKit❗✔️:        areAcceptable && (it != d_conjAtomMap.end()); ++it) {
    // RDKit❗✔️:     AtomElectrons *ae = it->second;
    // RDKit❗✔️:     // formal charges should be between -2 and +1
    // RDKit❗✔️:     areAcceptable = ((ae->fc() < 2) && (ae->fc() > -3));
    // RDKit❗✔️:     if (areAcceptable) {
    // RDKit❗✔️:       if (ae->fc() > 0) {
    // RDKit❗✔️:         d_flags |= HAVE_CATION;
    // RDKit❗✔️:       } else if (ae->fc() < 0) {
    // RDKit❗✔️:         d_flags |= HAVE_ANION;
    // RDKit❗✔️:       }
    // RDKit❗✔️:       if (ae->oe() > 4) {
    // RDKit❗✔️:         if (ae->oe() == 5) {
    // RDKit❗✔️:           haveNitrogenGroup = true;
    // RDKit❗✔️:         }
    // RDKit❗✔️:         if (!ae->hasOctet()) {
    // RDKit❗✔️:           haveIncompleteOctetRightOfC = true;
    // RDKit❗✔️:         }
    // RDKit❗✔️:         if ((ae->fc() > 0) && (ae->oe() > 5)) {
    // RDKit❗✔️:           d_flags |= HAVE_CATION_RIGHT_OF_N;
    // RDKit❗✔️:         }
    // RDKit❗✔️:       } else {
    // RDKit❗✔️:         if (ae->fc() < 0) {
    // RDKit❗✔️:           haveNegLeftOfN = true;
    // RDKit❗✔️:         } else if (ae->fc() > 0) {
    // RDKit❗✔️:           havePosLeftOfN = true;
    // RDKit❗✔️:         }
    // RDKit❗✔️:       }
    // RDKit❗✔️:       // no carbanions should coexist with incomplete octets
    // RDKit❗✔️:       areAcceptable = !(haveIncompleteOctetRightOfC && haveNegLeftOfN);
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   if (areAcceptable && havePosLeftOfN &&
    // RDKit❗✔️:       !(d_parent->flags() & ResonanceMolSupplier::UNCONSTRAINED_CATIONS)) {
    // RDKit❗✔️:     // if the UNCONSTRAINED_CATIONS flag is not set, positively charged
    // RDKit❗✔️:     // atoms left of N with an incomplete octet are acceptable
    // RDKit❗✔️:     // only if the conjugated group has a positive total formal charge,
    // RDKit❗✔️:     // no atoms bearing a negative charge and no nitrogens
    // RDKit❗✔️:     areAcceptable = (d_totalFormalCharge > 0 && !(d_flags & HAVE_ANION) &&
    // RDKit❗✔️:                      !haveNitrogenGroup);
    // RDKit❗✔️:   }
    // RDKit❗✔️:   if (areAcceptable && haveNegLeftOfN &&
    // RDKit❗✔️:       !(d_parent->flags() & ResonanceMolSupplier::UNCONSTRAINED_ANIONS)) {
    // RDKit❗✔️:     // if the UNCONSTRAINED_ANIONS flag is not set, negatively charged
    // RDKit❗✔️:     // atoms left of N are acceptable only if the conjugated group has
    // RDKit❗✔️:     // a negative total formal charge and no atoms bearing a positive
    // RDKit❗✔️:     // charge
    // RDKit❗✔️:     areAcceptable = (d_totalFormalCharge < 0 && !(d_flags & HAVE_CATION));
    // RDKit❗✔️:   }
    // RDKit❗✔️:   // if the ALLOW_INCOMPLETE_OCTETS flag is not set, incomplete octets
    // RDKit❗✔️:   // right of C are only allowed in the absence of anions
    // RDKit❗✔️:   if (areAcceptable &&
    // RDKit❗✔️:       !(d_parent->flags() & ResonanceMolSupplier::ALLOW_INCOMPLETE_OCTETS)) {
    // RDKit❗✔️:     areAcceptable = !(haveIncompleteOctetRightOfC && (d_flags & HAVE_ANION));
    let mut positive = false;
    let mut negative = false;
    let mut left_cation = false;
    let mut left_anion = false;
    let mut nitrogen = false;
    let mut incomplete = false;
    let mut pattern = ChargePattern::default();
    let mut valid = true;
    for (i, &q) in a.charges.iter().enumerate() {
        if !(-2..=1).contains(&q) {
            valid = false;
            break;
        }
        positive |= q > 0;
        negative |= q < 0;
        let outer = group.outer(i);
        if outer > 4 {
            nitrogen |= outer == 5;
            incomplete |= u16::from(a.nonbonded[i]) + 2 * u16::from(a.valence[i]) != 8;
            pattern.cation_beyond_n |= q > 0 && outer > 5;
        } else {
            left_cation |= q > 0;
            left_anion |= q < 0;
        }
        if incomplete && left_anion {
            valid = false;
            break;
        }
    }
    pattern.separated = positive && negative;
    let options = group.options;
    valid &= !left_cation || options.permits_left_cation(group.total_charge, negative, nitrogen);
    valid &= !left_anion || options.permits_left_anion(group.total_charge, positive);
    valid &= options.allow_incomplete_octets || !incomplete || !negative;
    if !valid {
        return (false, pattern);
    }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   for (ConjBondMap::const_iterator it = d_conjBondMap.begin();
    // RDKit❗✔️:        areAcceptable && (it != d_conjBondMap.end()); ++it) {
    // RDKit❗✔️:     BondElectrons *be = it->second;
    // RDKit❗✔️:     AtomElectrons *ae[2] = {d_conjAtomMap[be->bond()->getBeginAtomIdx()],
    // RDKit❗✔️:                             d_conjAtomMap[be->bond()->getEndAtomIdx()]};
    // RDKit❗✔️:     for (unsigned int i = 0; areAcceptable && (i < 2); ++i) {
    // RDKit❗✔️:       // cumulated bonds are disallowed in aromatic rings
    // RDKit❗✔️:       if (be->order() > 1 && ae[i]->atom()->getIsAromatic()) {
    // RDKit❗✔️:         if (ae[i]->hasMultipleBond()) {
    // RDKit❗✔️:           areAcceptable = false;
    // RDKit❗✔️:         } else {
    // RDKit❗✔️:           ae[i]->setHasMultipleBond();
    // RDKit❗✔️:         }
    // RDKit❗✔️:       }
    // RDKit❗✔️:       if (areAcceptable && ae[i]->oe() < 5) {
    // RDKit❗✔️:         // no carbocations allowed on carbons bearing double
    // RDKit❗✔️:         // or triple bonds, carbanions allowed on all carbons
    // RDKit❗✔️:         // no double charged allowed left of N
    // RDKit❗✔️:         areAcceptable =
    // RDKit❗✔️:             ((be->order() == 1) || ((be->order() > 1) && (ae[i]->fc() < 1)));
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:     if (areAcceptable) {
    // RDKit❗✔️:       // charged neighboring atoms left of N are not acceptable
    // RDKit❗✔️:       areAcceptable = !((ae[0]->oe() < 5) && ae[0]->fc() && (ae[1]->oe() < 5) &&
    // RDKit❗✔️:                         ae[1]->fc());
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return areAcceptable;
    // RDKit❗✔️: }
    for (i, neighbors) in group.region.adjacent.iter().enumerate() {
        let mut multiple = false;
        for p in neighbors {
            if a.orders[p.edge] > 1 {
                if (multiple
                    && group.molecule.graph.atoms[group.region.atoms[i].index()].is_aromatic())
                    || (group.outer(i) < 5 && a.charges[i] > 0)
                {
                    return (false, pattern);
                }
                multiple = true;
            }
            if group.outer(i) < 5
                && group.outer(p.other) < 5
                && a.charges[i] != 0
                && a.charges[p.other] != 0
            {
                return (false, pattern);
            }
        }
    }
    (true, pattern)
}

fn source_count(n: u32, k: u32) -> u32 {
    // RDKit❗✔️: void getNumCombStartV(unsigned int nCandSlots, unsigned int nTotalSlots,
    // RDKit❗✔️:                       unsigned int &numComb, unsigned int &v) {
    // RDKit❗✔️:   numComb = 1;
    // RDKit❗✔️:   v = 0;
    // RDKit❗✔️:   for (unsigned int i = 0; i < nCandSlots; ++i) {
    // RDKit❗✔️:     numComb *= (nTotalSlots - i);
    // RDKit❗✔️:     numComb /= (i + 1);
    // RDKit❗✔️:     v |= (1 << i);
    // RDKit❗✔️:   }
    // RDKit❗✔️: }
    if k > n {
        return 0;
    }
    (0..k).fold(1u32, |c, i| c.wrapping_mul(n - i) / (i + 1))
}

fn choose(n: u32, k: u32) -> u64 {
    if k > n {
        return 0;
    }
    (0..k.min(n - k)).fold(1, |c, i| c * u64::from(n - i) / u64::from(i + 1))
}

// Zero-based rank among all masks of equal population. Skipping impossible
// masks must not extend the source's (possibly overflowed) iteration count.
fn ordinal(mut mask: u32) -> u64 {
    let mut rank = 0;
    let mut i = 1;
    while mask != 0 {
        rank += choose(mask.trailing_zeros(), i);
        mask &= mask - 1;
        i += 1;
    }
    rank
}

fn subsets(bits: u32, k: u32, mut emit: impl FnMut(u32) -> bool) {
    // RDKit❗✔️: void updateV(unsigned int &v) {
    // RDKit❗✔️:   unsigned int t = (v | (v - 1)) + 1;
    // RDKit❗✔️:   v = t | ((((t & (~t + 1)) / (v & (~v + 1))) >> 1) - 1);
    // RDKit❗✔️: }
    if k == 0 {
        emit(0);
        return;
    }
    let mut combination = (1u64 << k) - 1;
    while combination < 1u64 << bits.count_ones() {
        let mut available = bits;
        let mut mask = 0;
        let mut subset = combination;
        while subset != 0 {
            if subset & 1 != 0 {
                mask |= available.isolate_lowest_one();
            }
            subset >>= 1;
            available &= available - 1;
        }
        if !emit(mask) {
            break;
        }
        let low = combination.isolate_lowest_one();
        let next = combination + low;
        combination = next | (((next ^ combination) / low) >> 2);
    }
}
