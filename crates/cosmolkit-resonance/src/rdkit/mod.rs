//! Single-threaded supplier semantics from RDKit 2026.09.3, GraphMol/Resonance.cpp
//! (2b54009e0b381fa12447402412dd0701d16f8138, Copyright 2015 Paolo Tosco, BSD).
//! Only indexed structures are modeled here; no progress callbacks or substructure queries.
//! Tie ordering targets the x86-64 Boost 1.85/libstdc++ build. A placement requiring
//! a shift beyond the source's 32-bit mask reports a range error.

mod bonds;
mod combine;
mod electrons;
mod fingerprint;
mod rank;

use crate::graph::{self, ORDERS, Region};
use crate::limits::Limits;
use crate::plan::SearchOptions;
use crate::{Error, Prepared};
use cosmolkit_core as ck;
use cosmolkit_model::TopologyBlock;

struct Group<'a> {
    limits: &'a Limits,
    molecule: &'a Prepared,
    region: &'a Region,
    distances: graph::ChargeDistances<'a>,
    options: SearchOptions,
    total_charge: i32,
}

impl Group<'_> {
    fn outer(&self, i: usize) -> i32 {
        self.molecule.atoms[self.region.atoms[i].index()].outer
    }
}

// Borrow one complete candidate for validation and ranking. Only retained
// forms need owned charges and bond orders.
struct Assignment<'a> {
    valence: &'a [u8],
    nonbonded: &'a [u8],
    charges: &'a [i8],
    orders: &'a [u8],
}

struct Pool {
    region: Region,
    forms: Vec<rank::Ranked>,
}

/// Ranked combinations. A slot can fail to materialize without renumbering later slots.
pub struct Structures {
    molecule: Prepared,
    groups: Vec<Pool>,
    slots: Vec<usize>,
}

#[cfg(test)]
/// Enumerate from a sanitized, non-query COSMolKit topology.
pub fn enumerate(
    input: &TopologyBlock,
    params: crate::ResonanceParams,
) -> Result<Structures, Error> {
    search(
        input,
        params.search_options()?,
        &Limits::new(params.timeout),
    )
}

pub(crate) fn search(
    input: &TopologyBlock,
    mut options: SearchOptions,
    limits: &Limits,
) -> Result<Structures, Error> {
    // RDKit❗✔️: ResonanceMolSupplier::ResonanceMolSupplier(ROMol &mol, unsigned int flags,
    // RDKit❗✔️:                                            unsigned int maxStructs)
    // RDKit❗✔️:     : d_nConjGrp(0),
    // RDKit❗✔️:       d_flags(flags),
    // RDKit❗✔️:       d_idx(0),
    // RDKit❗✔️:       d_numThreads(1),
    // RDKit❗✔️:       d_isEnumerated(false),
    // RDKit❗✔️:       d_wasCanceled(false) {
    // RDKit❗✔️:   const unsigned int MAX_STRUCTS = 1000000;
    // Flag implications are resolved for both methods in ResonanceParams::search_options.
    // RDKit❗✔️:   d_maxStructs = std::min(maxStructs, MAX_STRUCTS);
    // RDKit❗✔️:   d_length = std::min(1U, d_maxStructs);
    // RDKit❗✔️:   d_mol = new ROMol(mol);
    // RDKit❗✔️:   // call here to avoid a race condition in threads
    // RDKit❗✔️:   MolOps::getDistanceMat(*d_mol);
    // RDKit❗✔️:   MolOps::Kekulize((RWMol &)*d_mol, false);
    // RDKit❗✔️:   // identify conjugate substructures
    // RDKit❗✔️:   assignConjGrpIdx();
    // RDKit❗✔️: }
    options.max_structures = options.max_structures.min(1_000_000);
    let params = ck::KekulizeParams {
        mark_atoms_bonds: false,
        ..Default::default()
    };
    let (mut molecule, _) = Prepared::kekulize(input, params)?;
    limits.check()?;
    let regions = conjugated_regions(&molecule.graph);
    // RDKit❗✔️: ConjElectrons::ConjElectrons(ResonanceMolSupplier *parent,
    // RDKit❗✔️:                              unsigned int groupIdx)
    // RDKit❗✔️:     : d_groupIdx(groupIdx),
    // RDKit❗✔️:       d_totalElectrons(0),
    // RDKit❗✔️:       d_numFormalCharges(0),
    // RDKit❗✔️:       d_totalFormalCharge(0),
    // RDKit❗✔️:       d_flags(0),
    // RDKit❗✔️:       d_parent(parent) {
    // RDKit❗✔️:   const ROMol &mol = d_parent->mol();
    // RDKit❗✔️:   unsigned int nb = mol.getNumBonds();
    // RDKit❗✔️:   unsigned int na = mol.getNumAtoms();
    // RDKit❗✔️:   for (unsigned int ai = 0; ai < na; ++ai) {
    // RDKit❗✔️:     if (d_parent->getAtomConjGrpIdx(ai) != -1) {
    // RDKit❗✔️:       d_totalFormalCharge += mol.getAtomWithIdx(ai)->getFormalCharge();
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   d_allowedChgLeftOfN = d_totalFormalCharge;
    // RDKit❗✔️:   for (unsigned int bi = 0; bi < nb; ++bi) {
    // RDKit❗✔️:     if (d_parent->getBondConjGrpIdx(bi) != static_cast<int>(groupIdx)) {
    // RDKit❗✔️:       continue;
    // RDKit❗✔️:     }
    // RDKit❗✔️:     const Bond *bond = mol.getBondWithIdx(bi);
    // RDKit❗✔️:     // store the pointers to BondElectrons objects in a map
    // RDKit❗✔️:     d_conjBondMap[bi] = new BondElectrons(this, bond);
    // RDKit❗✔️:     // store the pointers to AtomElectrons objects in a map
    // RDKit❗✔️:     const Atom *atom[2] = {bond->getBeginAtom(), bond->getEndAtom()};
    // RDKit❗✔️:     for (auto &i : atom) {
    // RDKit❗✔️:       unsigned int ai = i->getIdx();
    // RDKit❗✔️:       if (d_conjAtomMap.find(ai) == d_conjAtomMap.end()) {
    // RDKit❗✔️:         d_conjAtomMap[ai] = new AtomElectrons(this, i);
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   // count total number of valence electrons in conjugated group
    // RDKit❗✔️:   d_currElectrons = countTotalElectrons();
    // RDKit❗✔️: }
    // The reference counts charges on *all* conjugated atoms, not the net
    // charge of this region, and not the molecular charge including spectators.
    let total_charge = regions
        .iter()
        .flat_map(|r| &r.atoms)
        .map(|id| i32::from(molecule.graph.atoms[id.index()].formal_charge()))
        .sum();
    let mut groups = Vec::with_capacity(regions.len());
    for region in regions {
        limits.check()?;
        let forms = bonds::enumerate(&Group {
            limits,
            molecule: &molecule,
            region: &region,
            distances: graph::ChargeDistances::new(&molecule.graph, &region, limits),
            options,
            total_charge,
        })?;
        groups.push(Pool { region, forms });
    }
    // RDKit❗✔️: #endif
    // RDKit❗✔️:   setResonanceMolSupplierLength();
    // RDKit❗✔️:   trimCeVect2();
    // RDKit❗✔️:   prepEnumIdxVect();
    // RDKit❗✔️:   d_isEnumerated = true;
    let slots = combine::ranked_slots(&mut groups, options.max_structures, limits)?;
    molecule.trim_for_copies(slots.len());
    Ok(Structures {
        molecule,
        groups,
        slots,
    })
}

fn conjugated_regions(graph: &TopologyBlock) -> Vec<Region> {
    // RDKit❗✔️: void ResonanceMolSupplier::assignConjGrpIdx() {
    // RDKit❗✔️:   unsigned int na = d_mol->getNumAtoms();
    // RDKit❗✔️:   d_atomConjGrpIdx.resize(na, -1);
    // RDKit❗✔️:   unsigned int nb = d_mol->getNumBonds();
    // RDKit❗✔️:   if (!nb) {
    // RDKit❗✔️:     return;
    // RDKit❗✔️:   }
    // RDKit❗✔️:   std::stack<unsigned int> bondIndexStack;
    // RDKit❗✔️:   d_bondConjGrpIdx.resize(nb, -1);
    // RDKit❗✔️:   for (d_nConjGrp = 0; true; ++d_nConjGrp) {
    // RDKit❗✔️:     for (const auto b : d_mol->bonds()) {
    // RDKit❗✔️:       unsigned int i = b->getIdx();
    // RDKit❗✔️:       if (b->getIsConjugated() && (d_bondConjGrpIdx[i] == -1)) {
    // RDKit❗✔️:         bondIndexStack.push(i);
    // RDKit❗✔️:         break;
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:     if (bondIndexStack.empty()) {
    // RDKit❗✔️:       break;
    // RDKit❗✔️:     }
    // RDKit❗✔️:     while (!bondIndexStack.empty()) {
    // RDKit❗✔️:       unsigned int i = bondIndexStack.top();
    // RDKit❗✔️:       bondIndexStack.pop();
    // RDKit❗✔️:       const Bond *bi = d_mol->getBondWithIdx(i);
    // RDKit❗✔️:       for (const Atom *bondAtom : {bi->getBeginAtom(), bi->getEndAtom()}) {
    // RDKit❗✔️:         // loop over bonds sprouting from bondAtom
    // RDKit❗✔️:         for (const auto &bNbri :
    // RDKit❗✔️:              boost::make_iterator_range(d_mol->getAtomBonds(bondAtom))) {
    // RDKit❗✔️:           const auto &bNbr = (*d_mol)[bNbri];
    // RDKit❗✔️:           unsigned int biNbr = bNbr->getIdx();
    // RDKit❗✔️:           if (bNbr->getIsConjugated() && (d_bondConjGrpIdx[biNbr] == -1)) {
    // RDKit❗✔️:             d_bondConjGrpIdx[biNbr] = d_nConjGrp;
    // RDKit❗✔️:             bondIndexStack.push(biNbr);
    // RDKit❗✔️:           }
    // RDKit❗✔️:         }
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️:   for (unsigned int i = 0; i < nb; ++i) {
    // RDKit❗✔️:     if (d_bondConjGrpIdx[i] != -1) {
    // RDKit❗✔️:       const Bond *bi = d_mol->getBondWithIdx(i);
    // RDKit❗✔️:       unsigned int biBeginIdx = bi->getBeginAtomIdx();
    // RDKit❗✔️:       unsigned int biEndIdx = bi->getEndAtomIdx();
    // RDKit❗✔️:       d_atomConjGrpIdx[biBeginIdx] = d_bondConjGrpIdx[i];
    // RDKit❗✔️:       d_atomConjGrpIdx[biEndIdx] = d_bondConjGrpIdx[i];
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    let mobile = graph
        .bonds
        .iter()
        .map(|b| b.is_conjugated())
        .collect::<Vec<_>>();
    let mut regions = graph::regions(graph, &mobile);
    regions.sort_unstable_by_key(|r| r.edges[0].bond.index());
    regions
}

impl Structures {
    /// Number of indexed slots, including any that fail to materialize.
    pub fn len(&self) -> usize {
        self.slots.len()
    }

    #[cfg(test)]
    pub fn is_empty(&self) -> bool {
        self.slots.is_empty()
    }

    /// Construct only the requested slot, including the source's per-slot failures.
    pub fn get(&self, index: usize) -> Result<TopologyBlock, Error> {
        // RDKit❗✔️: void ResonanceMolSupplier::assignBondsFormalChargesHelper(
        // RDKit❗✔️:     ROMol &mol, std::vector<unsigned int> &c) const {
        // RDKit❗✔️:   for (unsigned int conjGrpIdx = 0; conjGrpIdx < d_nConjGrp; ++conjGrpIdx) {
        // RDKit❗✔️:     unsigned int i = conjGrpIdx * 2;
        // RDKit❗✔️:     ConjElectrons *ce = d_ceVect3[conjGrpIdx]->getCE(c[i], c[i + 1]);
        // RDKit❗✔️:     ce->assignBondsFormalChargesToMol(mol);
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        // RDKit❗✔️: // returns a pointer to a ROMol with bond orders and formal charges
        // RDKit❗✔️: // assigned out of the ConjElectrons objects whose indices are passed
        // RDKit❗✔️: // with the c vector
        // RDKit❗✔️: ROMol *ResonanceMolSupplier::assignBondsFormalCharges(
        // RDKit❗✔️:     std::vector<unsigned int> &c) const {
        // RDKit❗✔️:   auto *mol = new ROMol(this->mol());
        // RDKit❗✔️:   assignBondsFormalChargesHelper(*mol, c);
        // RDKit❗✔️:   ResonanceUtils::fixExplicitImplicitHs(*mol);
        // RDKit❗✔️:   ResonanceUtils::sanitizeMol((RWMol &)*mol);
        // RDKit❗✔️:   return mol;
        // RDKit❗✔️: }
        let &ordinal = self.slots.get(index).ok_or(Error::Index(index))?;
        let mut graph = self.molecule.graph.clone();
        for (group, i) in combine::indices(&self.groups, ordinal) {
            let form = group.forms.get(i).ok_or(Error::EmptyDepth)?;
            // RDKit❗✔️: void ConjElectrons::assignBondsFormalChargesToMol(ROMol &mol) {
            // RDKit❗✔️:   const Bond::BondType bondType[3] = {Bond::SINGLE, Bond::DOUBLE, Bond::TRIPLE};
            // RDKit❗✔️:   for (ConjAtomMap::const_iterator it = d_conjAtomMap.begin();
            // RDKit❗✔️:        it != d_conjAtomMap.end(); ++it) {
            // RDKit❗✔️:     unsigned int ai = it->first;
            // RDKit❗✔️:     AtomElectrons *ae = it->second;
            // RDKit❗✔️:     mol.getAtomWithIdx(ai)->setFormalCharge(ae->fc());
            // RDKit❗✔️:   }
            // RDKit❗✔️:   for (ConjBondMap::const_iterator it = d_conjBondMap.begin();
            // RDKit❗✔️:        it != d_conjBondMap.end(); ++it) {
            // RDKit❗✔️:     unsigned int bi = it->first;
            // RDKit❗✔️:     BondElectrons *be = it->second;
            // RDKit❗✔️:     if ((be->order() < 1) || (be->order() > 3)) {
            // RDKit❗✔️:       std::stringstream ss;
            // RDKit❗✔️:       ss << "bond order for bond with index " << bi << " is " << be->order()
            // RDKit❗✔️:          << "; it should be between 1 and 3";
            // RDKit❗✔️:       throw std::runtime_error(ss.str());
            // RDKit❗✔️:     }
            // RDKit❗✔️:     mol.getBondWithIdx(bi)->setBondType(bondType[be->order() - 1]);
            // RDKit❗✔️:   }
            // RDKit❗✔️: }
            for (id, &q) in group.region.atoms.iter().zip(&form.charges) {
                graph.atoms[id.index()].set_formal_charge(q);
            }
            for (e, &order) in group.region.edges.iter().zip(&form.orders) {
                graph.bonds[e.bond.index()].set_order(ORDERS[usize::from(order - 1)]);
            }
        }
        // RDKit❗✔️: void fixExplicitImplicitHs(ROMol &mol) {
        // RDKit❗✔️:   mol.clearComputedProps(false);
        // RDKit❗✔️:   for (const auto atom : mol.atoms()) {
        // RDKit❗✔️:     atom->clearComputedProps();
        // RDKit❗✔️:     atom->setNumExplicitHs(atom->getNumImplicitHs() + atom->getNumExplicitHs());
        // RDKit❗✔️:     atom->updatePropertyCache();
        // RDKit❗✔️:   }
        // RDKit❗✔️: }
        for (atom, facts) in graph.atoms.iter_mut().zip(&self.molecule.atoms) {
            atom.clear_computed_props()?;
            atom.set_explicit_hydrogens(facts.hydrogens);
        }
        ck::assign_valence(&graph, &Default::default())?;
        // RDKit❗✔️: void sanitizeMol(RWMol &mol) {
        // RDKit❗✔️:   unsigned int opFailed;
        // RDKit❗✔️:   MolOps::sanitizeMol(
        // RDKit❗✔️:       mol, opFailed, MolOps::SANITIZE_FINDRADICALS | MolOps::SANITIZE_ADJUSTHS);
        // RDKit❗✔️: }
        let operations = ck::SanitizeOperations::FIND_RADICALS | ck::SanitizeOperations::ADJUST_HS;
        Ok(ck::sanitize_owned_topology(graph, &ck::SanitizeParams { operations })?.topology)
    }
}
