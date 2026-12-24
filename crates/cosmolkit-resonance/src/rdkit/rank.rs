use super::{
    Assignment, Group,
    fingerprint::{SourceMap, fingerprint, hash_metrics},
};
use crate::plan::SearchOptions;
use std::{cmp::Reverse, collections::HashMap};

// Only the first five metrics define degeneracy. Atom and bond IDs
// discriminate structures *within* a level.
#[derive(Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
struct Level {
    missing: u32,
    absolute_charge: u32,
    weighted_charge: i32,
    same_sign: Reverse<u32>,
    opposite_sign: Reverse<u32>,
}

impl Level {
    // The supplier counts degenerate structures by the hash of the first
    // five CEMetrics fields in storage order, not their comparison order.
    fn degeneracy_key(self) -> u64 {
        // RDKit❗✔️:   int d_absFormalCharges{0};
        // RDKit❗✔️:   int d_fcSameSignDist{0};
        // RDKit❗✔️:   int d_fcOppSignDist{0};
        // RDKit❗✔️:   int d_nbMissing{0};
        // RDKit❗✔️:   int d_wtdFormalCharges{0};
        // RDKit❗✔️:   int d_sumFormalChargeIdxs{0};
        // RDKit❗✔️:   int d_sumMultipleBondIdxs{0};
        // RDKit❗✔️:   std::size_t d_hash{0};
        hash_metrics([
            self.absolute_charge as i32,
            self.same_sign.0 as i32,
            self.opposite_sign.0 as i32,
            self.missing as i32,
            self.weighted_charge,
        ])
    }
}

#[derive(Clone, Default, PartialEq, Eq, PartialOrd, Ord)]
struct Score {
    level: Level,
    charged_atoms: u32,
    multiple_bonds: u32,
}

#[derive(Default, Clone, Copy)]
pub(super) struct ChargePattern {
    pub separated: bool,
    pub cation_beyond_n: bool,
}

#[derive(Clone)]
pub(super) struct Ranked {
    pub charges: Vec<i8>,
    pub orders: Vec<u8>,
    pub depth: usize,
    score: Score,
    pattern: ChargePattern,
}

#[derive(Clone, Default)]
struct Preferences {
    minimum_missing: Option<u32>,
    without_separation: bool,
    without_late_cation: bool,
}

impl Preferences {
    fn admit(
        &mut self,
        options: SearchOptions,
        missing: u32,
        pattern: ChargePattern,
    ) -> (bool, bool) {
        // RDKit❗✔️: bool ConjElectrons::checkMetrics(CEStats &ceStats, bool &changed) const {
        // RDKit❗✔️:   bool ok = true;
        // RDKit❗✔️:   changed = false;
        // RDKit❗✔️:   if (!ceStats.d_init || (nbMissing() < ceStats.d_minNbMissing)) {
        // RDKit❗✔️:     changed = ceStats.d_init;
        // RDKit❗✔️:     ceStats.d_init = true;
        // RDKit❗✔️:     ceStats.d_minNbMissing = nbMissing();
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if ((d_parent->flags() & ResonanceMolSupplier::ALLOW_INCOMPLETE_OCTETS) ||
        // RDKit❗✔️:       (nbMissing() <= ceStats.d_minNbMissing)) {
        // RDKit❗✔️:     if (!hasCationRightOfN() && !ceStats.d_haveNoCationsRightOfN) {
        // RDKit❗✔️:       ceStats.d_haveNoCationsRightOfN = true;
        // RDKit❗✔️:       changed = true;
        // RDKit❗✔️:     }
        // RDKit❗✔️:     if (!hasChargeSeparation() && !ceStats.d_haveNoChargeSeparation) {
        // RDKit❗✔️:       ceStats.d_haveNoChargeSeparation = true;
        // RDKit❗✔️:       changed = true;
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️:   // if the flag ALLOW_INCOMPLETE_OCTETS is not set, ConjElectrons
        // RDKit❗✔️:   // objects having less electrons than the most electron-complete
        // RDKit❗✔️:   // structure (which most often will have all complete octets) are
        // RDKit❗✔️:   // discarded
        // RDKit❗✔️:   if ((!(d_parent->flags() & ResonanceMolSupplier::ALLOW_INCOMPLETE_OCTETS) &&
        // RDKit❗✔️:        (nbMissing() > ceStats.d_minNbMissing)) ||
        // RDKit❗✔️:       (!(d_parent->flags() & ResonanceMolSupplier::UNCONSTRAINED_CATIONS) &&
        // RDKit❗✔️:        hasCationRightOfN() && ceStats.d_haveNoCationsRightOfN) ||
        // RDKit❗✔️:       (!(d_parent->flags() & ResonanceMolSupplier::ALLOW_CHARGE_SEPARATION) &&
        // RDKit❗✔️:        hasChargeSeparation() && ceStats.d_haveNoChargeSeparation)) {
        // RDKit❗✔️:     ok = false;
        // RDKit❗✔️:   }
        // RDKit❗✔️:   return ok;
        // RDKit❗✔️: }
        let mut changed = self.minimum_missing.is_some_and(|m| missing < m);
        let least = *self.minimum_missing.get_or_insert(missing);
        self.minimum_missing = Some(least.min(missing));
        if !options.allow_incomplete_octets && missing > least {
            return (false, changed);
        }
        if !pattern.separated && !self.without_separation {
            self.without_separation = true;
            changed = true;
        }
        if !pattern.cation_beyond_n && !self.without_late_cation {
            self.without_late_cation = true;
            changed = true;
        }
        let allowed =
            (options.allow_charge_separation || !pattern.separated || !self.without_separation)
                && (options.unconstrained_cations
                    || !pattern.cation_beyond_n
                    || !self.without_late_cation);
        (allowed, changed)
    }
}

#[derive(Clone)]
pub(super) struct Ranking {
    kept: SourceMap<Ranked>,
    levels: HashMap<u64, usize>,
    preferences: Preferences,
}

impl Ranking {
    pub fn new() -> Self {
        Self {
            kept: SourceMap::new(),
            levels: HashMap::new(),
            preferences: Preferences::default(),
        }
    }

    // Every kept form owns one charge per atom and one order per bond.
    pub fn clone_bytes(&self, group: &Group) -> usize {
        self.kept
            .clone_bytes(group.region.atoms.len() + group.region.edges.len())
            + self.levels.capacity() * size_of::<(u64, usize)>()
    }

    pub fn excludes_incomplete_and_separated(&self) -> bool {
        self.preferences.minimum_missing == Some(0) && self.preferences.without_separation
    }

    // Even a rejected assignment can improve the minimum missing electron
    // count or set the cation preference and trigger a purge.
    pub fn can_skip_separated(&self, options: SearchOptions) -> bool {
        !options.allow_charge_separation
            && self.excludes_incomplete_and_separated()
            && self.preferences.without_late_cation
    }

    pub fn level_count(&self) -> usize {
        self.levels.len()
    }

    pub fn dominated(&self, missing: u32) -> bool {
        self.preferences
            .minimum_missing
            .is_some_and(|m| missing > m)
    }

    pub fn store(
        &mut self,
        group: &Group,
        assignment: &Assignment,
        pattern: ChargePattern,
        seed: bool,
    ) -> Result<(), crate::Error> {
        // RDKit❗✔️: bool ConjElectrons::assignFormalChargesAndStore(CEMap &ceMap,
        // RDKit❗✔️:                                                 CEDegCount &ceDegCount,
        // RDKit❗✔️:                                                 CEStats &ceStats,
        // RDKit❗✔️:                                                 unsigned int fpFlags) {
        // RDKit❗✔️:   assignFormalCharge();
        // RDKit❗✔️:   bool ok = checkChargesAndBondOrders();
        // RDKit❗✔️:   bool changed = false;
        // RDKit❗✔️:   if (ok) {
        // RDKit❗✔️:     computeMetrics();
        // RDKit❗✔️:     ok = checkMetrics(ceStats, changed);
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if (ok) {
        // RDKit❗✔️:     ok = storeFP(ceMap, fpFlags);
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if (changed) {
        // RDKit❗✔️:     ok = purgeMaps(ceMap, ceDegCount, ceStats) && ok;
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if (ok) {
        // RDKit❗✔️:     updateDegCount(ceDegCount);
        // RDKit❗✔️:   }
        // RDKit❗✔️:   return ok;
        // RDKit❗✔️: }
        let score = Self::score(group, assignment)?;
        let level = score.level;
        let (admit, mut changed) = if seed {
            (true, false)
        } else {
            self.preferences
                .admit(group.options, level.missing, pattern)
        };
        let mut inserted = None;
        if admit {
            let orders = assignment.orders;
            let key = fingerprint(
                assignment.valence,
                assignment.nonbonded,
                if group.options.kekule_all {
                    orders
                } else {
                    &[]
                },
            );
            if self.kept.insert(
                key,
                Ranked {
                    charges: assignment.charges.to_vec(),
                    orders: orders.to_vec(),
                    score,
                    pattern,
                    depth: 0,
                },
            ) {
                inserted = Some(key);
            }
        }
        // RDKit❗❌: bool ConjElectrons::purgeMaps(CEMap &ceMap, CEDegCount &ceDegCount,
        // RDKit❗❌:                               CEStats &ceStats) const {
        // RDKit❗❌:   bool ok = true;
        // RDKit❗❌:   bool changed = true;
        // RDKit❗❌:   while (changed) {
        // RDKit❗❌:     changed = false;
        // RDKit❗❌:     for (auto it = ceMap.begin(); it != ceMap.end();) {
        // RDKit❗❌:       if (!it->second->checkMetrics(ceStats, changed)) {
        // RDKit❗❌:         auto it2 = ceDegCount.find(it->second->hash());
        // RDKit❗❌:         if (it2 != ceDegCount.end()) {
        // RDKit❗❌:           --it2->second;
        // RDKit❗❌:           if (!it2->second) {
        // RDKit❗❌:             ceDegCount.erase(it2);
        // RDKit❗❌:           }
        // RDKit❗❌:         }
        // RDKit❗❌:         if (it->second == this) {
        // RDKit❗❌:           // postpone self deletion
        // RDKit❗❌:           ok = false;
        // RDKit❗❌:         } else {
        // RDKit❗❌:           delete it->second;
        // RDKit❗❌:         }
        // RDKit❗❌:         it = ceMap.erase(it);
        // RDKit❗❌:         changed = true;
        // RDKit❗❌:       } else {
        // RDKit❗❌:         ++it;
        // RDKit❗❌:       }
        // RDKit❗❌:       if (changed) {
        // RDKit❗❌:         break;
        // RDKit❗❌:       }
        // RDKit❗❌:     }
        // RDKit❗❌:   }
        // RDKit❗❌:   return ok;
        // RDKit❗❌: }
        while changed {
            group.limits.check()?;
            changed = false;
            let rejected = self.kept.erase_first(|value| {
                if changed {
                    return false;
                }
                let (keep, update) =
                    self.preferences
                        .admit(group.options, value.score.level.missing, value.pattern);
                changed = update;
                !keep
            });
            if let Some((key, old)) = rejected {
                let k = if Some(key) == inserted {
                    // The current candidate has not yet run updateDegCount.
                    inserted = None;
                    0
                } else {
                    old.score.level.degeneracy_key()
                };
                if let Some(n) = self.levels.get_mut(&k) {
                    *n -= 1;
                    if *n == 0 {
                        self.levels.remove(&k);
                    }
                }
                changed = true;
            }
        }
        // RDKit❗✔️: void ConjElectrons::updateDegCount(CEDegCount &ceDegCount) {
        // RDKit❗✔️:   static const size_t ceMetricsArrayLen = 5;
        // RDKit❗✔️:   const auto metricsIt = reinterpret_cast<const int *>(&d_ceMetrics);
        // RDKit❗✔️:   d_ceMetrics.d_hash =
        // RDKit❗✔️:       boost::hash_range(metricsIt, metricsIt + ceMetricsArrayLen);
        // RDKit❗✔️:   ++ceDegCount[d_ceMetrics.d_hash];
        // RDKit❗✔️: }
        if inserted.is_some() {
            group.limits.charge(
                size_of::<Ranked>() + assignment.charges.len() + assignment.orders.len(),
                "ranked supplier candidates",
            )?;
            *self.levels.entry(level.degeneracy_key()).or_default() += 1;
        }
        Ok(())
    }

    fn score(group: &Group, assignment: &Assignment) -> Result<Score, crate::Error> {
        // RDKit❗✔️: void ConjElectrons::computeMetrics() {
        // RDKit❗✔️:   // 1000 * Electronegativity according to the Allen scale
        // RDKit❗✔️:   // (Allen, L.C. J. Am. Chem. Soc. 1989, 111, 9003-9014)
        // RDKit❗✔️:   static const std::vector<unsigned int> en{
        // RDKit❗✔️:       1000, 2300, 4160, 912,  1576, 2051, 2544, 3066, 3610, 4193, 4789, 869,
        // RDKit❗✔️:       1293, 1613, 1916, 2253, 2589, 2869, 3242, 734,  1034, 1190, 1380, 1530,
        // RDKit❗✔️:       1650, 1750, 1800, 1840, 1880, 1850, 1590, 1756, 1994, 2211, 2434, 2685,
        // RDKit❗✔️:       2966, 706,  963,  1120, 1320, 1410, 1470, 1510, 1540, 1560, 1590, 1870,
        // RDKit❗✔️:       1520, 1656, 1824, 1984, 2158, 2359, 2582, 659,  881,  1000, 1000, 1000,
        // RDKit❗✔️:       1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1090,
        // RDKit❗✔️:       1160, 1340, 1470, 1600, 1650, 1680, 1720, 1920, 1760, 1789, 1854, 2010,
        // RDKit❗✔️:       2190, 2390, 2600, 670,  890};
        // RDKit❗✔️:   for (ConjAtomMap::const_iterator it = d_conjAtomMap.begin();
        // RDKit❗✔️:        it != d_conjAtomMap.end(); ++it) {
        // RDKit❗✔️:     d_ceMetrics.d_absFormalCharges += abs(it->second->fc());
        // RDKit❗✔️:     size_t anIdx = it->second->atom()->getAtomicNum();
        // RDKit❗✔️:     d_ceMetrics.d_wtdFormalCharges +=
        // RDKit❗✔️:         (it->second->fc() * ((anIdx >= en.size()) ? 1000 : en[anIdx]));
        // RDKit❗✔️:     d_ceMetrics.d_nbMissing += it->second->neededNbForOctet();
        // RDKit❗✔️:   }
        // RDKit❗✔️:   computeDistFormalCharges();
        // RDKit❗✔️:   computeSumFormalChargeIdxs();
        // RDKit❗✔️:   computeSumMultipleBondIdxs();
        // RDKit❗✔️: }
        const ALLEN: &[i32] = &[
            1000, 2300, 4160, 912, 1576, 2051, 2544, 3066, 3610, 4193, 4789, 869, 1293, 1613, 1916,
            2253, 2589, 2869, 3242, 734, 1034, 1190, 1380, 1530, 1650, 1750, 1800, 1840, 1880,
            1850, 1590, 1756, 1994, 2211, 2434, 2685, 2966, 706, 963, 1120, 1320, 1410, 1470, 1510,
            1540, 1560, 1590, 1870, 1520, 1656, 1824, 1984, 2158, 2359, 2582, 659, 881, 1000, 1000,
            1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1090, 1160,
            1340, 1470, 1600, 1650, 1680, 1720, 1920, 1760, 1789, 1854, 2010, 2190, 2390, 2600,
            670, 890,
        ];
        let graph = &group.molecule.graph;
        let mut score = Score::default();
        let level = &mut score.level;
        // RDKit❗✔️: void ConjElectrons::computeSumFormalChargeIdxs() {
        // RDKit❗✔️:   for (ConjAtomMap::const_iterator it = d_conjAtomMap.begin();
        // RDKit❗✔️:        it != d_conjAtomMap.end(); ++it) {
        // RDKit❗✔️:     if (it->second->fc()) {
        // RDKit❗✔️:       d_ceMetrics.d_sumFormalChargeIdxs += it->first;
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        for (i, atom) in group.region.atoms.iter().enumerate() {
            let a = atom.index();
            let missing =
                8 - 2 * i32::from(assignment.valence[i]) - i32::from(assignment.nonbonded[i]);
            level.missing = level.missing.wrapping_add(missing as u32);
            let q = i32::from(assignment.charges[i]);
            if q == 0 {
                continue;
            }
            level.absolute_charge += q.unsigned_abs();
            let z = usize::from(graph.atoms[a].atomic_number());
            level.weighted_charge = level
                .weighted_charge
                .wrapping_add(q * ALLEN.get(z).copied().unwrap_or(1000));
            score.charged_atoms = score.charged_atoms.wrapping_add(a as u32);
        }
        // RDKit❗✔️: void ConjElectrons::computeDistFormalCharges() {
        // RDKit❗✔️:   unsigned int n = d_parent->mol().getNumAtoms();
        // RDKit❗✔️:   for (ConjAtomMap::const_iterator it1 = d_conjAtomMap.begin();
        // RDKit❗✔️:        it1 != d_conjAtomMap.end(); ++it1) {
        // RDKit❗✔️:     if (!it1->second->fc()) {
        // RDKit❗✔️:       continue;
        // RDKit❗✔️:     }
        // RDKit❗✔️:     size_t y = it1->first * n;
        // RDKit❗✔️:     for (auto it2 = it1; it2 != d_conjAtomMap.end(); ++it2) {
        // RDKit❗✔️:       if ((it1 == it2) || !it2->second->fc()) {
        // RDKit❗✔️:         continue;
        // RDKit❗✔️:       }
        // RDKit❗✔️:       unsigned int dist = static_cast<unsigned int>(
        // RDKit❗✔️:           MolOps::getDistanceMat(d_parent->mol())[y + it2->first] + 0.1);
        // RDKit❗✔️:       if ((it1->second->fc() * it2->second->fc()) > 0) {
        // RDKit❗✔️:         d_ceMetrics.d_fcSameSignDist += dist;
        // RDKit❗✔️:       } else {
        // RDKit❗✔️:         d_ceMetrics.d_fcOppSignDist += dist;
        // RDKit❗✔️:       }
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        let charges = assignment
            .charges
            .iter()
            .enumerate()
            .rev()
            .map(|(i, &q)| (i, i32::from(q)));
        group
            .distances
            .for_each_pair(charges, |same_sign, distance| {
                let sum = if same_sign {
                    &mut level.same_sign.0
                } else {
                    &mut level.opposite_sign.0
                };
                *sum = sum.wrapping_add(distance);
            })?;
        // RDKit❗✔️: void ConjElectrons::computeSumMultipleBondIdxs() {
        // RDKit❗✔️:   for (ConjBondMap::const_iterator it = d_conjBondMap.begin();
        // RDKit❗✔️:        it != d_conjBondMap.end(); ++it) {
        // RDKit❗✔️:     if (it->second->order() > 1) {
        // RDKit❗✔️:       d_ceMetrics.d_sumMultipleBondIdxs += it->first;
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        for (edge, &order) in group.region.edges.iter().zip(assignment.orders) {
            if order > 1 {
                score.multiple_bonds = score.multiple_bonds.wrapping_add(edge.bond.index() as u32);
            }
        }
        Ok(score)
    }

    pub fn finish(self) -> Vec<Ranked> {
        // RDKit❗✔️: bool CEVect2::resonanceStructureCompare(const ConjElectrons *a,
        // RDKit❗✔️:                                         const ConjElectrons *b) {
        // RDKit❗✔️:   return ((a->nbMissing() != b->nbMissing()) ? (a->nbMissing() < b->nbMissing())
        // RDKit❗✔️:           : (a->absFormalCharges() != b->absFormalCharges())
        // RDKit❗✔️:               ? (a->absFormalCharges() < b->absFormalCharges())
        // RDKit❗✔️:           : (a->wtdFormalCharges() != b->wtdFormalCharges())
        // RDKit❗✔️:               ? (a->wtdFormalCharges() < b->wtdFormalCharges())
        // RDKit❗✔️:           : (a->fcSameSignDist() != b->fcSameSignDist())
        // RDKit❗✔️:               ? (a->fcSameSignDist() > b->fcSameSignDist())
        // RDKit❗✔️:           : (a->fcOppSignDist() != b->fcOppSignDist())
        // RDKit❗✔️:               ? (a->fcOppSignDist() > b->fcOppSignDist())
        // RDKit❗✔️:           : (a->sumFormalChargeIdxs() != b->sumFormalChargeIdxs())
        // RDKit❗✔️:               ? (a->sumFormalChargeIdxs() < b->sumFormalChargeIdxs())
        // RDKit❗✔️:               : (a->sumMultipleBondIdxs() < b->sumMultipleBondIdxs()));
        // RDKit❗✔️: }
        // RDKit❗✔️: CEVect2::CEVect2(const CEMap &ceMap) {
        // RDKit❗✔️:   d_ceVect.reserve(ceMap.size());
        // RDKit❗✔️:   for (CEMap::const_iterator it = ceMap.begin(); it != ceMap.end(); ++it) {
        // RDKit❗✔️:     d_ceVect.push_back(it->second);
        // RDKit❗✔️:   }
        // RDKit❗✔️:   std::sort(d_ceVect.begin(), d_ceVect.end(), resonanceStructureCompare);
        // RDKit❗✔️:   bool first = true;
        // RDKit❗✔️:   std::size_t hashPrev;
        // RDKit❗✔️:   for (CEVect::const_iterator it = d_ceVect.begin(); it != d_ceVect.end();
        // RDKit❗✔️:        ++it) {
        // RDKit❗✔️:     if (first || ((*it)->hash() != hashPrev)) {
        // RDKit❗✔️:       first = false;
        // RDKit❗✔️:       hashPrev = (*it)->hash();
        // RDKit❗✔️:       d_degVect.push_back(1);
        // RDKit❗✔️:     } else {
        // RDKit❗✔️:       ++d_degVect.back();
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        let mut forms: Vec<_> = self.kept.entries().map(|(_, v)| v).collect();
        cosmolkit_core::source_sort_by(&mut forms, |a, b| a.score < b.score);
        let mut previous = None;
        let mut depth = 0;
        for form in &mut forms {
            let key = form.score.level.degeneracy_key();
            if previous.is_some_and(|prev| prev != key) {
                depth += 1;
            }
            form.depth = depth;
            previous = Some(key);
        }
        forms
    }
}
