mod balance;
mod matching;
mod replay;

use super::{Group, electrons::Collector, rank::Ranked};
use crate::limits::Workspace;
use crate::traversal::{Probe, Search, Traversal};
use crate::{Error, graph::increment};
use cosmolkit_model::BondOrder;
use matching::Matchings;
use std::ops::ControlFlow;

fn initial(group: &Group) -> Result<State, Error> {
    // RDKit❗✔️: void ResonanceMolSupplier::buildCEMap(CEMap &ceMap, unsigned int conjGrpIdx) {
    // RDKit❗✔️:   const unsigned int BEGIN_POS = 0;
    // RDKit❗✔️:   const unsigned int END_POS = 1;
    let region = group.region;
    let graph = &group.molecule.graph;
    let mut orders = Vec::with_capacity(region.edges.len());
    // RDKit❗✔️: unsigned int BondElectrons::orderFromBond() {
    // RDKit❗✔️:   unsigned int bo = 0;
    // RDKit❗✔️:   switch (d_bond->getBondType()) {
    // RDKit❗✔️:     case Bond::SINGLE:
    // RDKit❗✔️:       bo = 1;
    // RDKit❗✔️:       break;
    // RDKit❗✔️:     case Bond::DOUBLE:
    // RDKit❗✔️:       bo = 2;
    // RDKit❗✔️:       break;
    // RDKit❗✔️:     case Bond::TRIPLE:
    // RDKit❗✔️:       bo = 3;
    // RDKit❗✔️:       break;
    // RDKit❗✔️:     default:
    // RDKit❗✔️:       std::stringstream ss;
    // RDKit❗✔️:       ss << "Bond idx " << d_bond->getIdx() << " between atoms "
    // RDKit❗✔️:          << d_bond->getBeginAtomIdx() << " and " << d_bond->getEndAtomIdx()
    // RDKit❗✔️:          << " has an invalid bond type";
    // RDKit❗✔️:       throw std::runtime_error(ss.str());
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return bo;
    // RDKit❗✔️: }
    // RDKit❗✔️: unsigned int ConjElectrons::countTotalElectrons() {
    // RDKit❗✔️:   // count total number of valence electrons in conjugated group
    // RDKit❗✔️:   for (ConjBondMap::const_iterator it = d_conjBondMap.begin();
    // RDKit❗✔️:        it != d_conjBondMap.end(); ++it) {
    // RDKit❗✔️:     d_totalElectrons += (2 * it->second->orderFromBond());
    // RDKit❗✔️:   }
    // RDKit❗✔️:   for (ConjAtomMap::const_iterator it = d_conjAtomMap.begin();
    // RDKit❗✔️:        it != d_conjAtomMap.end(); ++it) {
    // RDKit❗✔️:     const Atom *a = it->second->atom();
    // RDKit❗✔️:     d_totalElectrons +=
    // RDKit❗✔️:         it->second->oe() - a->getTotalValence() - a->getFormalCharge();
    // RDKit❗✔️:   }
    // RDKit❗✔️:   return d_totalElectrons;
    // RDKit❗✔️: }
    let mut available = 0u32;
    for edge in &region.edges {
        let order = increment(graph.bonds[edge.bond.index()].order())
            .ok_or(Error::BondOrder(edge.bond))?
            + 1;
        available = available.wrapping_add(u32::from(order) * 2);
        orders.push(order);
    }
    // RDKit❗✔️: AtomElectrons::AtomElectrons(ConjElectrons *parent, const Atom *a)
    // RDKit❗✔️:     : d_nb(0), d_fc(0), d_flags(0), d_atom(a), d_parent(parent) {
    // RDKit❗✔️:   PRECONDITION(d_atom, "d_atom cannot be NULL");
    // RDKit❗✔️:   d_tv = static_cast<std::uint8_t>(a->getTotalDegree());
    // RDKit❗✔️:   const ROMol &mol = d_atom->getOwningMol();
    // RDKit❗✔️:   for (const auto &bNbri :
    // RDKit❗✔️:        boost::make_iterator_range(mol.getAtomBonds(d_atom))) {
    // RDKit❗✔️:     if (d_tv && mol[bNbri]->getBondType() >= Bond::DATIVEONE) {
    // RDKit❗✔️:       --d_tv;
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️: }
    let mut valence = Vec::with_capacity(region.atoms.len());
    for id in &region.atoms {
        let i = id.index();
        let facts = &group.molecule.atoms[i];
        let q = graph.atoms[i].formal_charge();
        available = available.wrapping_add((facts.outer - facts.valence - i32::from(q)) as u32);
        let neighbors = graph.adjacency.neighbors_of(i);
        let mut degree = (neighbors.len() + usize::from(facts.hydrogens)) as u8;
        for p in neighbors {
            if graph.bonds[p.bond.index()].order().rdkit_code() >= BondOrder::DativeOne.rdkit_code()
            {
                degree = degree.saturating_sub(1);
            }
        }
        valence.push(degree);
    }
    Ok(State {
        valence,
        orders,
        available,
        allowance: group.total_charge,
    })
}

fn start<'g, 'a>(
    group: &'g Group<'a>,
    state: State,
    seed: Seed,
    collector: Collector,
) -> BondSearch<'g, 'a> {
    let mut storage = group.limits.workspace();
    BondSearch {
        group,
        plan: Plan::new(group, &state.valence, state.available, &mut storage),
        base: state.valence.clone(),
        collector,
        state,
        seed,
        cuts: None,
        storage,
        paths_to_replay: 0,
    }
}

pub(super) fn enumerate(group: &Group) -> Result<Vec<Ranked>, Error> {
    let state = initial(group)?;
    let seed = classify_seed(group, &state.valence, &state.orders);
    let collector = Collector::seeded(group, &state.orders)?;
    if matches!(seed, Seed::Unique) {
        return Ok(collector.ranking.finish());
    }
    let mut search = start(group, state, seed, collector);
    search.paths_to_replay = replay::checkpoint(group);
    Traversal::new(group.region.edges.len(), group.limits).run(&mut search)?;
    Ok(search.collector.ranking.finish())
}

// A neutral complete octet fixes every valence once separated and
// incomplete candidates have been eliminated. The base-degree check makes
// total charge invariant over the moves; at most 32 partially filled
// sites avoids relying on an unrepresentable source mask.
enum Seed {
    General,
    NeutralOctets,
    Unique,
}

fn classify_seed(group: &Group, base: &[u8], orders: &[u8]) -> Seed {
    let flags = group.options;
    if group.total_charge != 0
        || flags.kekule_all
        || flags.allow_incomplete_octets
        || flags.allow_charge_separation
    {
        return Seed::General;
    }
    let mut candidates = 0;
    let mut late_cation = false;
    for (i, id) in group.region.atoms.iter().enumerate() {
        let atom = &group.molecule.graph.atoms[id.index()];
        let facts = &group.molecule.atoms[id.index()];
        let extra: i32 = group.region.adjacent[i]
            .iter()
            .map(|p| i32::from(orders[p.edge] - 1))
            .sum();
        if !(4..=7).contains(&facts.outer)
            || atom.formal_charge() != 0
            || atom.radical_electrons() != 0
            || facts.outer + facts.valence != 8
            || facts.valence != i32::from(base[i]) + extra
        {
            return Seed::General;
        }
        candidates += usize::from(facts.outer > 4);
        late_cation |= facts.outer > 5;
    }
    if candidates > 32 {
        return Seed::General;
    }
    // Without a site beyond N, the very first valid candidate triggers a
    // purge that revisits the seed. Otherwise we must wait for that event:
    // the supplier can reach its cap before it compares against the seed.
    if late_cation {
        Seed::NeutralOctets
    } else {
        Seed::Unique
    }
}

struct State {
    valence: Vec<u8>,
    orders: Vec<u8>,
    available: u32,
    allowance: i32,
}

#[derive(Clone, Copy)]
struct Step {
    edge: usize,
    ends: [usize; 2],
}

struct Plan {
    steps: Vec<Step>,
    position: Vec<usize>,
    last: Vec<usize>,
    neutral_left: bool,
    ample: bool,
    matchings: Matchings,
}

impl Plan {
    // Stack membership and which endpoint closes depend only on assigned
    // edges, never on their orders. Compile that stack once for all branches.
    fn new(group: &Group, base: &[u8], available: u32, storage: &mut Workspace<'_>) -> Self {
        let region = group.region;
        // RDKit❗✔️: void ConjElectrons::pushToBeginStack(unsigned int ai) {
        // RDKit❗✔️:   if (!d_conjAtomMap[ai]->isStacked()) {
        // RDKit❗✔️:     d_conjAtomMap[ai]->setStacked();
        // RDKit❗✔️:     d_beginAIStack.push(ai);
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        // RDKit❗✔️: // pop an atom from the begin stack and put its index in ai
        // RDKit❗✔️: bool ConjElectrons::popFromBeginStack(unsigned int &ai) {
        // RDKit❗✔️:   bool ok = false;
        // RDKit❗✔️:   while (!d_beginAIStack.empty() && !ok) {
        // RDKit❗✔️:     ai = d_beginAIStack.top();
        // RDKit❗✔️:     d_beginAIStack.pop();
        // RDKit❗✔️:     AtomElectrons *ae = d_conjAtomMap[ai];
        // RDKit❗✔️:     ae->clearStacked();
        // RDKit❗✔️:     ok = (!ae->isDefinitive());
        // RDKit❗✔️:   }
        // RDKit❗✔️:   return ok;
        // RDKit❗✔️: }
        // RDKit❗✔️:   // loop until ceStack is empty
        // RDKit❗✔️:   while (!ceStack.empty()) {
        // RDKit❗✔️:     ce = ceStack.top();
        // RDKit❗✔️:     ceStack.pop();
        // RDKit❗✔️:     unsigned int aiBegin = 0;
        // RDKit❗✔️:     // if the atom index stack is empty, initialize it with a primer;
        // RDKit❗✔️:     // any atom index belonging to this conjugated group will do
        // RDKit❗✔️:     if (ce->isBeginStackEmpty()) {
        // RDKit❗✔️:       bool aiFound = false;
        // RDKit❗✔️:       while (aiBegin < na) {
        // RDKit❗✔️:         aiFound = (d_atomConjGrpIdx[aiBegin] == static_cast<int>(conjGrpIdx));
        // RDKit❗✔️:         if (aiFound) {
        // RDKit❗✔️:           break;
        // RDKit❗✔️:         }
        // RDKit❗✔️:         ++aiBegin;
        // RDKit❗✔️:       }
        // RDKit❗✔️:       if (!aiFound) {
        // RDKit❗✔️:         continue;
        // RDKit❗✔️:       }
        // RDKit❗✔️:       ce->pushToBeginStack(aiBegin);
        // RDKit❗✔️:     }
        // RDKit❗✔️:     // loop until the atom index stack is empty
        // RDKit❗✔️:     while (ce && ce->popFromBeginStack(aiBegin)) {
        // RDKit❗✔️:       // aiBegin holds the atom index just popped from stack
        // RDKit❗✔️:       unsigned int ai[2] = {aiBegin, na};
        // RDKit❗✔️:       AtomElectrons *ae[2] = {ce->getAtomElectronsWithIdx(ai[BEGIN_POS]),
        // RDKit❗✔️:                               nullptr};
        // RDKit❗✔️:       unsigned int bi = nb;
        // RDKit❗✔️:       BondElectrons *be = nullptr;
        // RDKit❗✔️:       // loop over neighbors of the atom popped from the
        // RDKit❗✔️:       // atom index stack
        // RDKit❗✔️:       ROMol::ADJ_ITER nbrIdx, endNbrs;
        // RDKit❗✔️:       boost::tie(nbrIdx, endNbrs) =
        // RDKit❗✔️:           d_mol->getAtomNeighbors(ae[BEGIN_POS]->atom());
        // RDKit❗✔️:       for (; nbrIdx != endNbrs; ++nbrIdx) {
        // RDKit❗✔️:         unsigned int aiNbr = *nbrIdx;
        // RDKit❗✔️:         // if this neighbor is not part of the conjugated group,
        // RDKit❗✔️:         // ignore it
        // RDKit❗✔️:         if (ce->parent()->getAtomConjGrpIdx(aiNbr) !=
        // RDKit❗✔️:             static_cast<int>(conjGrpIdx)) {
        // RDKit❗✔️:           continue;
        // RDKit❗✔️:         }
        // RDKit❗✔️:         AtomElectrons *aeNbr = ce->getAtomElectronsWithIdx(aiNbr);
        // RDKit❗✔️:         // if we've already dealt with this neighbor before, ignore it
        // RDKit❗✔️:         if (!aeNbr || aeNbr->isDefinitive()) {
        // RDKit❗✔️:           continue;
        // RDKit❗✔️:         }
        // RDKit❗✔️:         unsigned int biNbr =
        // RDKit❗✔️:             d_mol->getBondBetweenAtoms(ai[BEGIN_POS], aiNbr)->getIdx();
        // RDKit❗✔️:         BondElectrons *beNbr = ce->getBondElectronsWithIdx(biNbr);
        // RDKit❗✔️:         // if we have already assigned the bond order to this bond,
        // RDKit❗✔️:         // ignore it
        // RDKit❗✔️:         if (!beNbr || beNbr->isDefinitive()) {
        // RDKit❗✔️:           continue;
        // RDKit❗✔️:         }
        // RDKit❗✔️:         // if this is the first neighbor we find, process it
        // RDKit❗✔️:         if (!ae[END_POS]) {
        // RDKit❗✔️:           bi = biNbr;
        // RDKit❗✔️:           be = beNbr;
        // RDKit❗✔️:           ai[END_POS] = aiNbr;
        // RDKit❗✔️:           ae[END_POS] = aeNbr;
        // RDKit❗✔️:         }
        // RDKit❗✔️:         // otherwise, if there are multiple neighbors, process the first
        // RDKit❗✔️:         // and store the rest to the atom index stack
        // RDKit❗✔️:         else {
        // RDKit❗✔️:           ce->pushToBeginStack(aiNbr);
        // RDKit❗✔️:         }
        // RDKit❗✔️:       }
        // RDKit❗✔️:       // if no neighbors were found, move on to the next atom index
        // RDKit❗✔️:       // in the stack
        // RDKit❗✔️:       if (!be) {
        // RDKit❗✔️:         continue;
        // RDKit❗✔️:       }
        // RDKit❗✔️:       std::uint8_t allowedBondsPerAtom[2];
        // RDKit❗✔️:       // loop over the two atoms that need be bonded
        // RDKit❗✔️:       for (unsigned int i = 0; i < 2; ++i) {
        // RDKit❗✔️:         // for each atom, find which bond orders are allowed
        // RDKit❗✔️:         allowedBondsPerAtom[i] = ae[i]->findAllowedBonds(bi);
        // RDKit❗✔️:         // if for either atom this is the last bond, mark the
        // RDKit❗✔️:         // atom as definitive, otherwise push the atom index
        // RDKit❗✔️:         // to the stack
        // RDKit❗✔️:         if (ae[i]->isLastBond()) {
        // RDKit❗✔️:           ae[i]->setDefinitive();
        // RDKit❗✔️:         } else {
        // RDKit❗✔️:           ce->pushToBeginStack(ai[i]);
        // RDKit❗✔️:         }
        // RDKit❗✔️:       }
        let mut left: Vec<_> = region.adjacent.iter().map(Vec::len).collect();
        let mut stacked = vec![false; left.len()];
        let mut pending = vec![0];
        stacked[0] = true;
        let mut steps = Vec::with_capacity(region.edges.len());
        let mut position = vec![usize::MAX; region.edges.len()];
        let mut last = vec![0; left.len()];
        while let Some(a) = pending.pop() {
            stacked[a] = false;
            if left[a] == 0 {
                continue;
            }
            let mut push = |i: usize| {
                if !stacked[i] {
                    stacked[i] = true;
                    pending.push(i);
                }
            };
            let mut neighbors = region.adjacent[a]
                .iter()
                .filter(|p| position[p.edge] == usize::MAX);
            let first = neighbors.next().expect("remaining edge");
            for p in neighbors {
                push(p.other);
            }
            let step = Step {
                edge: first.edge,
                ends: [a, first.other],
            };
            position[step.edge] = steps.len();
            for i in step.ends {
                left[i] -= 1;
                if left[i] == 0 {
                    last[i] = steps.len();
                } else {
                    push(i);
                }
            }
            steps.push(step);
        }
        // A deficit at a site left of N can only become -1 or +1.
        // The source rejects -1 at nonnegative charge, and rejects +1
        // unless the total is positive and the region has no N-group atom.
        let neutral_left = !group.options.unconstrained_anions
            && !group.options.unconstrained_cations
            && (group.total_charge == 0
                || (group.total_charge > 0
                    && (0..region.atoms.len()).any(|i| group.outer(i) == 5)));
        // Each edge spends two electrons plus one per valence increment
        // at either end. Allow another six for testing a fork after paying
        // for the first order. Above this bound no order is budget-limited.
        let capacity = base
            .iter()
            .map(|&v| usize::from(4u8.saturating_sub(v)))
            .sum::<usize>();
        let ample = available as usize >= 2 * steps.len() + capacity + 6;
        // A matching saturates the affected carbons at four. An outside
        // site to the right of carbon that sees an earlier edge when it
        // closes has degree at least two. It therefore has at least seven
        // electrons, and the neighbor test cannot change its legal orders.
        let matchings = if neutral_left
            && !group.options.kekule_all
            && ample
            && base
                .iter()
                .enumerate()
                .all(|(i, &v)| v <= 4 && usize::from(v) >= region.adjacent[i].len())
        {
            let unit = base
                .iter()
                .enumerate()
                .map(|(i, &v)| v == 3 && group.outer(i) == 4)
                .collect::<Vec<_>>();
            let order = steps.iter().map(|s| s.edge).collect::<Vec<_>>();
            Matchings::new(region, &order, &unit, storage)
        } else {
            Matchings::default()
        };
        Self {
            matchings,
            ample,
            steps,
            position,
            last,
            neutral_left,
        }
    }

    fn accepts(
        &self,
        group: &Group,
        state: &State,
        k: usize,
        side: usize,
        order: u8,
    ) -> Option<bool> {
        // RDKit❗✔️: std::uint8_t AtomElectrons::findAllowedBonds(unsigned int bi) {
        // RDKit❗✔️:   // AtomElectrons::findAllowedBonds returns a 6-bit result
        // RDKit❗✔️:   // encoded as follows:
        // RDKit❗✔️:   // +-------------------------------------+
        // RDKit❗✔️:   // | BIT | MEANING                       |
        // RDKit❗✔️:   // |   1 | can accept single bond        |
        // RDKit❗✔️:   // |   2 | needs charge if single bonded |
        // RDKit❗✔️:   // |   3 | can accept double bond        |
        // RDKit❗✔️:   // |   4 | needs charge if double bonded |
        // RDKit❗✔️:   // |   5 | can accept triple bond        |
        // RDKit❗✔️:   // |   6 | needs charge if triple bonded |
        // RDKit❗✔️:   // +-------------------------------------+
        // RDKit❗✔️:   allConjBondsDefinitiveBut(bi);
        // RDKit❗✔️:   std::uint8_t res = 0;
        // RDKit❗✔️:   for (unsigned int i = 0; i < 3; ++i) {
        // RDKit❗✔️:     res |= (canAddBondWithOrder(i + 1) << (i * 2));
        // RDKit❗✔️:   }
        // RDKit❗✔️:   return res;
        // RDKit❗✔️: }
        // RDKit❗✔️: bool AtomElectrons::isNbrCharged(unsigned int bo, unsigned int oeConstraint) {
        // RDKit❗✔️:   bool res = false;
        // RDKit❗✔️:   const ROMol &mol = d_parent->parent()->mol();
        // RDKit❗✔️:   ROMol::OEDGE_ITER nbrIdx, endNbrs;
        // RDKit❗✔️:   boost::tie(nbrIdx, endNbrs) = mol.getAtomBonds(d_atom);
        // RDKit❗✔️:   for (; !res && (nbrIdx != endNbrs); ++nbrIdx) {
        // RDKit❗✔️:     const Bond *bondNbr = mol[*nbrIdx];
        // RDKit❗✔️:     unsigned int biNbr = bondNbr->getIdx();
        // RDKit❗✔️:     if (d_parent->parent()->getBondConjGrpIdx(biNbr) != conjGrpIdx()) {
        // RDKit❗✔️:       continue;
        // RDKit❗✔️:     }
        // RDKit❗✔️:     BondElectrons *beNbr = d_parent->getBondElectronsWithIdx(biNbr);
        // RDKit❗✔️:     if (!beNbr) {
        // RDKit❗✔️:       continue;
        // RDKit❗✔️:     }
        // RDKit❗✔️:     const Atom *atomNbr = bondNbr->getOtherAtom(d_atom);
        // RDKit❗✔️:     unsigned int aiNbr = atomNbr->getIdx();
        // RDKit❗✔️:     AtomElectrons *aeNbr = d_parent->getAtomElectronsWithIdx(aiNbr);
        // RDKit❗✔️:     if (!aeNbr) {
        // RDKit❗✔️:       continue;
        // RDKit❗✔️:     }
        // RDKit❗✔️:     res = (((beNbr->isDefinitive() && !aeNbr->hasOctet()) ||
        // RDKit❗✔️:             (!beNbr->isDefinitive() && aeNbr->isDefinitive() &&
        // RDKit❗✔️:              (aeNbr->oe() < (5 - bo)))) &&
        // RDKit❗✔️:            (!oeConstraint || (aeNbr->oe() == oeConstraint)));
        // RDKit❗✔️:   }
        // RDKit❗✔️:   return res;
        // RDKit❗✔️: }
        // RDKit❗✔️: std::uint8_t AtomElectrons::canAddBondWithOrder(unsigned int bo) {
        // RDKit❗✔️:   std::uint8_t canAdd = !isDefinitive();
        // RDKit❗✔️:   if (canAdd) {
        // RDKit❗✔️:     canAdd = (d_tv <= (5 - bo));
        // RDKit❗✔️:   }
        // RDKit❗✔️:   // if canAdd is true, loop over neighboring conjugated bonds
        // RDKit❗✔️:   // and check their definitive flag; if all neighbors are
        // RDKit❗✔️:   // definitive, we need an additional check on total valence
        // RDKit❗✔️:   if (canAdd && isLastBond()) {
        // RDKit❗✔️:     // we allow a formal charge up to 2 on atoms right of
        // RDKit❗✔️:     // carbon, not more than 1 on atoms left of N
        // RDKit❗✔️:     unsigned int rightOfC = ((oe() > 4) ? 1 : 0);
        // RDKit❗✔️:     unsigned int fcInc = 0;
        // RDKit❗✔️:     if (rightOfC) {
        // RDKit❗✔️:       fcInc = (!isNbrCharged(bo, 4) ? 1 : 0);
        // RDKit❗✔️:     } else {
        // RDKit❗✔️:       // atoms left of N can be charged only if:
        // RDKit❗✔️:       // - the neighbor is uncharged and either the conjugate
        // RDKit❗✔️:       //   group does not bear a non-zero total formal charge
        // RDKit❗✔️:       //   or it does and there is no other element left of N
        // RDKit❗✔️:       //   which has already been assigned a formal charge
        // RDKit❗✔️:       // - the neighbor is charged, and triple-bonded to
        // RDKit❗✔️:       //   this atom, which is left of N (e.g., isonitrile)
        // RDKit❗✔️:       bool isnc = isNbrCharged(bo);
        // RDKit❗✔️:       fcInc = (((!isnc && !(!d_parent->allowedChgLeftOfN() &&
        // RDKit❗✔️:                             d_parent->totalFormalCharge())) ||
        // RDKit❗✔️:                 (isnc && (bo == 3) && (oe() < 5)))
        // RDKit❗✔️:                    ? 1
        // RDKit❗✔️:                    : 0);
        // RDKit❗✔️:     }
        // RDKit❗✔️:     unsigned int e = oe() + d_tv - 1 + bo;
        // RDKit❗✔️:     canAdd = ((e + fcInc + rightOfC) >= 8);
        // RDKit❗✔️:     if (canAdd && (e < 8)) {
        // RDKit❗✔️:       if (d_parent->totalFormalCharge() != 0 ||
        // RDKit❗✔️:           (d_parent->parent()->flags() &
        // RDKit❗✔️:            (ResonanceMolSupplier::UNCONSTRAINED_CATIONS |
        // RDKit❗✔️:             ResonanceMolSupplier::UNCONSTRAINED_ANIONS)) ||
        // RDKit❗✔️:           rightOfC) {
        // RDKit❗✔️:         canAdd |= (1 << NEED_CHARGE_BIT);
        // RDKit❗✔️:       } else {
        // RDKit❗✔️:         canAdd = 0;
        // RDKit❗✔️:       }
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️:   return canAdd;
        // RDKit❗✔️: }
        // RDKit❗✔️: void AtomElectrons::allConjBondsDefinitiveBut(unsigned int bi) {
        // RDKit❗✔️:   bool allDefinitive = true;
        // RDKit❗✔️:   ROMol &mol = d_atom->getOwningMol();
        // RDKit❗✔️:   ROMol::OEDGE_ITER nbrIdx, endNbrs;
        // RDKit❗✔️:   boost::tie(nbrIdx, endNbrs) = mol.getAtomBonds(d_atom);
        // RDKit❗✔️:   for (; allDefinitive && (nbrIdx != endNbrs); ++nbrIdx) {
        // RDKit❗✔️:     unsigned int nbi = mol[*nbrIdx]->getIdx();
        // RDKit❗✔️:     if ((nbi != bi) &&
        // RDKit❗✔️:         (d_parent->parent()->getBondConjGrpIdx(nbi) == conjGrpIdx())) {
        // RDKit❗✔️:       allDefinitive = d_parent->getBondElectronsWithIdx(nbi)->isDefinitive();
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if (allDefinitive) {
        // RDKit❗✔️:     setLastBond();
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        let ends = self.steps[k].ends;
        let i = ends[side];
        let j = ends[1 - side];
        if state.valence[i] > 5 - order {
            return None;
        }
        let outer = group.outer(i);
        let electrons = outer + i32::from(state.valence[i]) + i32::from(order) - 1;
        if self.last[i] != k || electrons >= 8 {
            return Some(false);
        }
        let right = outer > 4;
        if !right
            && group.total_charge == 0
            && !group.options.unconstrained_cations
            && !group.options.unconstrained_anions
        {
            return None;
        }
        // The first endpoint is marked definitive before the second is tested.
        let charged = (side == 1
            && self.last[j] == k
            && group.outer(j) < 5 - i32::from(order)
            && (!right || group.outer(j) == 4))
            || group.region.adjacent[i].iter().any(|p| {
                self.position[p.edge] < k
                    && state.valence[p.other] != 4
                    && (!right || group.outer(p.other) == 4)
            });
        let extra = if right {
            !charged
        } else if charged {
            order == 3
        } else {
            state.allowance != 0 || group.total_charge == 0
        };
        (electrons + i32::from(extra) + i32::from(right) >= 8).then_some(true)
    }

    fn choices(&self, group: &Group, state: &State, k: usize, orders: &mut Vec<u8>) {
        // RDKit❗✔️:       // logical AND between allowed bond masks for the two atoms
        // RDKit❗✔️:       std::uint8_t allowedBonds =
        // RDKit❗✔️:           allowedBondsPerAtom[BEGIN_POS] & allowedBondsPerAtom[END_POS];
        // RDKit❗✔️:       bool isAnyBondAllowed = false;
        // RDKit❗✔️:       bool needToFork = false;
        // RDKit❗✔️:       // make a copy of the current ConjElectrons object
        // RDKit❗✔️:       ceCopy = new ConjElectrons(*ce);
        // RDKit❗✔️:       // consider single, double and triple bond alternatives in turn
        // RDKit❗✔️:       for (unsigned int i = 0; i < 3; ++i) {
        // RDKit❗✔️:         unsigned int t = i * 2;
        // RDKit❗✔️:         ConjElectrons *ceToSet = nullptr;
        // RDKit❗✔️:         std::uint8_t orderMask = (1 << t);
        // RDKit❗✔️:         std::uint8_t chgMask = (1 << (t + 1));
        // RDKit❗✔️:         unsigned int bo = i + 1;
        // RDKit❗✔️:         // if the currently available electrons are enough for this
        // RDKit❗✔️:         // bond type and both atoms can accept this bond type
        // RDKit❗✔️:         // and we are not in a situation where both atoms are left
        // RDKit❗✔️:         // of N and both need a charge to accept this bond type,
        // RDKit❗✔️:         // then this bond type is feasible
        // RDKit❗✔️:         if ((ce->currElectrons() >= (bo * 2)) && (allowedBonds & orderMask) &&
        // RDKit❗✔️:             !((allowedBonds & chgMask) &&
        // RDKit❗✔️:               ((ae[BEGIN_POS]->oe() < 5) || (ae[END_POS]->oe() < 5)))) {
        // RDKit❗✔️:           isAnyBondAllowed = true;
        // RDKit❗✔️:           // if another bond type will be possible, then we'll
        // RDKit❗✔️:           // need to save that to ceStack and keep on with the current
        // RDKit❗✔️:           // ConjElectrons object
        // RDKit❗✔️:           if (!needToFork) {
        // RDKit❗✔️:             needToFork = true;
        // RDKit❗✔️:             ceToSet = ce;
        // RDKit❗✔️:           } else {
        // RDKit❗✔️:             auto *ceFork = new ConjElectrons(*ceCopy);
        // RDKit❗✔️:             ceStack.push(ceFork);
        // RDKit❗✔️:             ceToSet = ceFork;
        // RDKit❗✔️:           }
        // RDKit❗✔️:         }
        // RDKit❗✔️:         if (ceToSet) {
        // RDKit❗✔️:           // set bond orders and finalize atoms as needed
        // RDKit❗✔️:           ceToSet->getBondElectronsWithIdx(bi)->setOrder(bo);
        // RDKit❗✔️:           for (unsigned int j = 0; j < 2; ++j) {
        // RDKit❗✔️:             if (ae[j]->isLastBond()) {
        // RDKit❗✔️:               ceToSet->getAtomElectronsWithIdx(ai[j])->finalizeAtom();
        // RDKit❗✔️:             }
        // RDKit❗✔️:           }
        let step = self.steps[k];
        let start = orders.len();
        let mut left = state.available;
        let mut keep_first = false;
        for order in 1..=3 {
            let price = u32::from(order) * 2;
            if price > left {
                break;
            }
            let Some(a) = self.accepts(group, state, k, 0, order) else {
                continue;
            };
            let Some(b) = self.accepts(group, state, k, 1, order) else {
                continue;
            };
            if a && b && step.ends.iter().any(|&i| group.outer(i) < 5) {
                continue;
            }
            let first = left == state.available;
            if first {
                left -= price;
            }
            // Charge feasibility is a property of a final valence vector,
            // independent of its witness. Filter only *after* pricing the
            // original first choice; the source has already spent that pair.
            if step.ends.iter().any(|&i| {
                let outer = group.outer(i);
                let electrons = outer + i32::from(state.valence[i]) + i32::from(order) - 1;
                electrons > 9
                    || (self.last[i] == k && self.neutral_left && outer < 5 && electrons < 8)
            }) {
                continue;
            }
            if order == 2
                && self
                    .matchings
                    .excludes_double(step.edge, |e| state.orders[e] == 2)
            {
                continue;
            }
            keep_first |= first;
            orders.push(order);
        }
        // Continue with the first choice, then pop forks in reverse order.
        let forks = start + usize::from(keep_first);
        orders[forks..].reverse();
    }

    fn assign(&self, group: &Group, state: &mut State, k: usize, order: u8) {
        // RDKit❗✔️: void BondElectrons::setOrder(unsigned int bo) {
        // RDKit❗✔️:   d_parent->getAtomElectronsWithIdx(d_bond->getBeginAtomIdx())->tvIncr(bo - 1);
        // RDKit❗✔️:   d_parent->getAtomElectronsWithIdx(d_bond->getEndAtomIdx())->tvIncr(bo - 1);
        // RDKit❗✔️:   setDefinitive();
        // RDKit❗✔️:   d_parent->decrCurrElectrons(bo * 2);
        // RDKit❗✔️:   d_bo = bo;
        // RDKit❗✔️: }
        // RDKit❗✔️: void AtomElectrons::finalizeAtom() {
        // RDKit❗✔️:   // if the atom is left of N and needs non-bonded electrons
        // RDKit❗✔️:   // to achieve the octet, it is the total formal charge
        // RDKit❗✔️:   // of the conjugated group which determines if it is
        // RDKit❗✔️:   // going to be a cation or an anion; once the formal
        // RDKit❗✔️:   // charge is assigned to an atom left of N, the counter of allowed
        // RDKit❗✔️:   // charges on atoms left of N (signed) is decremented by one
        // RDKit❗✔️:   if (oe() < 5) {
        // RDKit❗✔️:     unsigned int nb = neededNbForOctet();
        // RDKit❗✔️:     if (nb) {
        // RDKit❗✔️:       int fc = nb / 2;
        // RDKit❗✔️:       if (d_parent->allowedChgLeftOfN()) {
        // RDKit❗✔️:         if (d_parent->allowedChgLeftOfN() < 0) {
        // RDKit❗✔️:           fc = -fc;
        // RDKit❗✔️:         }
        // RDKit❗✔️:         d_parent->decrAllowedChgLeftOfN(fc);
        // RDKit❗✔️:       }
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        let step = self.steps[k];
        state.orders[step.edge] = order;
        state.available -= 2 * u32::from(order);
        for i in step.ends {
            state.valence[i] += order - 1;
            if self.last[i] == k && group.outer(i) < 5 {
                state.allowance -= state.allowance.signum() * (4 - i32::from(state.valence[i]));
            }
        }
    }

    fn undo(&self, state: &mut State, k: usize, allowance: i32) {
        let step = self.steps[k];
        let order = state.orders[step.edge];
        state.allowance = allowance;
        state.available += 2 * u32::from(order);
        for i in step.ends {
            state.valence[i] -= order - 1;
        }
    }
}

struct BondSearch<'g, 'a> {
    group: &'g Group<'a>,
    plan: Plan,
    state: State,
    base: Vec<u8>,
    seed: Seed,
    collector: Collector,
    cuts: Option<Cuts>,
    storage: Workspace<'a>,
    paths_to_replay: u64,
}

impl Search for BondSearch<'_, '_> {
    type Choice = u8;
    type Undo = i32;
    type Key = Residual;

    fn cache_payload(key: &Residual, _: &[u8]) -> usize {
        key.boundary.len()
    }

    fn probe(&mut self, k: usize, memoize: bool) -> Probe<Residual> {
        if (self.state.available as usize) / 2 < self.plan.steps.len() - k {
            return Probe::Impossible;
        }
        // Avoid the quadratic cut analysis for short searches or huge graphs.
        if !memoize || self.plan.steps.len() > 512 {
            return Probe::Explore(None);
        }
        let cuts = match &self.cuts {
            Some(cuts) => cuts,
            None => {
                let cells = self.base.len().saturating_mul(self.plan.steps.len());
                if self
                    .storage
                    .try_grow(cells.saturating_mul(4 * size_of::<u32>()))
                    .is_none()
                {
                    return Probe::Explore(None);
                }
                self.cuts
                    .insert(Cuts::new(&self.plan, self.group, &self.base))
            }
        };
        if !cuts.balance.permits(k, &self.state.valence) {
            return Probe::Impossible;
        }
        Probe::Explore(Some(cuts.key(k, &self.state, &self.plan)))
    }

    fn choices(&self, k: usize, out: &mut Vec<u8>) {
        // RDKit❗✔️:   CESet ceSetTmp;
        // RDKit❗✔️:   CEDegCount ceDegCount;
        // RDKit❗✔️:   CEStats ceStats;
        // RDKit❗✔️:   // There are two stacks in this algorithm:
        // RDKit❗✔️:   // 1) ConjElectrons stack (ceStack, unique). It stores partial bond
        // RDKit❗✔️:   //    arrangements whenever multiple paths arise. Partial bond
        // RDKit❗✔️:   //    arrangements are then popped from the stack until the latter is
        // RDKit❗✔️:   //    empty
        // RDKit❗✔️:   // 2) atom index stack (d_beginAIStack, associated to each
        // RDKit❗✔️:   //    ConjElectrons object). It stores a stack of atom indices to
        // RDKit❗✔️:   //    start from to complete the bond arrangement for each
        // RDKit❗✔️:   //    ConjElectrons object
        // RDKit❗✔️:   std::stack<ConjElectrons *> ceStack;
        // RDKit❗✔️:   auto *ce = new ConjElectrons(this, conjGrpIdx);
        self.plan.choices(self.group, &self.state, k, out);
    }

    fn apply(&mut self, k: usize, &order: &u8) -> i32 {
        let old = self.state.allowance;
        self.plan.assign(self.group, &mut self.state, k, order);
        old
    }

    fn undo(&mut self, k: usize, old: i32) {
        self.plan.undo(&mut self.state, k, old);
    }

    fn complete(&mut self) -> Result<ControlFlow<()>, Error> {
        // RDKit❗✔️:         }
        // RDKit❗✔️:       }
        // RDKit❗✔️:       delete ceCopy;
        // RDKit❗✔️:       // if a dead end was hit, discard this ConjElectrons object
        // RDKit❗✔️:       if (!isAnyBondAllowed) {
        // RDKit❗✔️:         delete ce;
        // RDKit❗✔️:         ce = nullptr;
        // RDKit❗✔️:       }
        // RDKit❗✔️:     }
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️:   while (!ceStack.empty()) {
        // RDKit❗✔️:     delete ceStack.top();
        // RDKit❗✔️:     ceStack.pop();
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        let capped = self.collector.visit(
            self.group,
            &self.state.valence,
            &self.state.orders,
            self.state.available,
        )?;
        if capped
            || (matches!(self.seed, Seed::NeutralOctets)
                && self.collector.ranking.excludes_incomplete_and_separated())
        {
            return Ok(ControlFlow::Break(()));
        }
        if self.paths_to_replay > 0 {
            self.paths_to_replay -= 1;
            if self.paths_to_replay == 0
                && let Some(ranking) = self.group.limits.speculative(|| replay::attempt(self))?
            {
                self.collector.ranking = ranking;
                return Ok(ControlFlow::Break(()));
            }
        }
        Ok(ControlFlow::Continue(()))
    }
}

#[derive(Hash, PartialEq, Eq)]
struct Residual {
    available: u32,
    allowance: i32,
    boundary: Vec<u8>,
}

// A closed atom matters only through the charged-neighbor predicate of a
// live atom. Keep exact live valences and outstanding matching decisions.
struct Cuts {
    boundary: Vec<Vec<(usize, Vec<usize>)>>,
    balance: balance::Balance,
}

impl Cuts {
    fn new(plan: &Plan, group: &Group, base: &[u8]) -> Self {
        // In a locked neutral group a left deficit is rejected outright.
        // A right site only consults earlier neighbors with four outer
        // electrons, and they all close at valence four.
        let consult_closed = !plan.neutral_left || group.total_charge != 0;
        let mut boundary = vec![Vec::new(); plan.steps.len()];
        for (i, neighbors) in group.region.adjacent.iter().enumerate() {
            let first = neighbors
                .iter()
                .map(|p| plan.position[p.edge])
                .min()
                .unwrap();
            for (k, cut) in boundary
                .iter_mut()
                .enumerate()
                .take(plan.last[i] + 1)
                .skip(first + 1)
            {
                let closed = neighbors
                    .iter()
                    .map(|p| p.other)
                    .filter(|&j| {
                        consult_closed
                            && plan.last[j] < k
                            && (group.outer(i) <= 4 || group.outer(j) == 4)
                    })
                    .collect();
                cut.push((i, closed));
            }
        }
        Self {
            boundary,
            balance: balance::Balance::new(plan, group, base),
        }
    }

    fn key(&self, k: usize, state: &State, plan: &Plan) -> Residual {
        let boundary = self.boundary[k]
            .iter()
            .map(|(i, closed)| {
                let charged = closed.iter().any(|&j| state.valence[j] != 4);
                state.valence[*i] | (u8::from(charged) << 7)
            })
            .chain(
                plan.matchings
                    .history(k, |edge| state.orders[edge] == 2)
                    .map(u8::from),
            )
            .collect();
        Residual {
            boundary,
            // Only project the decision key. Applying a choice still pays
            // its real cost, including when replayed under another prefix.
            available: if plan.ample { 0 } else { state.available },
            allowance: state.allowance,
        }
    }
}
