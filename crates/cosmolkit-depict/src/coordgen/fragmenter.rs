//! Original rigid-fragment decomposition and parent/chain traversal.
use super::graph::{Atom, AtomIndex, BondIndex, ComponentIndex, FragmentIndex, Graph, RingIndex};
use std::collections::{BTreeMap, VecDeque};

fn is_atom_fixed(atom: &Atom) -> bool {
    // CoordGen✔️✔️: static bool isAtomFixed(const sketcherMinimizerAtom* atom)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     // needed for the find_if algorithm
    // CoordGen✔️✔️:     return atom->fixed;
    // CoordGen✔️✔️: }
    // Behavior/cost: original constant-time flag predicate.
    atom.fixed
}
fn is_atom_constrained(atom: &Atom) -> bool {
    // CoordGen✔️✔️: static bool isAtomConstrained(const sketcherMinimizerAtom* atom)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     // needed for the find_if algorithm
    // CoordGen✔️✔️:     return atom->constrained;
    // CoordGen✔️✔️: }
    // Behavior/cost: original constant-time flag predicate.
    atom.constrained
}

impl Graph {
    pub fn split_into_fragments(&mut self, c: ComponentIndex) {
        // CoordGen✔️✔️: void CoordgenFragmenter::splitIntoFragments(sketcherMinimizerMolecule* molecule)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     /*
        // CoordGen✔️✔️:      split input molecule into rigid fragments
        // CoordGen✔️✔️:      */
        // CoordGen✔️✔️:     vector<sketcherMinimizerFragment*> fragments;
        // CoordGen✔️✔️:     for (sketcherMinimizerAtom* atom : molecule->getAtoms()) {
        // CoordGen✔️✔️:         atom->setFragment(nullptr);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     /* molecule with a single atom and no bonds */
        // CoordGen✔️✔️:     if (molecule->getAtoms().size() == 1) {
        // CoordGen✔️✔️:         auto* fragment = new sketcherMinimizerFragment();
        // CoordGen✔️✔️:         sketcherMinimizerAtom* onlyAtom = molecule->getAtoms().at(0);
        // CoordGen✔️✔️:         fragment->addAtom(onlyAtom);
        // CoordGen✔️✔️:         fragments.push_back(fragment);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (sketcherMinimizerBond* bond : molecule->_bonds) {
        // CoordGen✔️✔️:         if (bond->isResidueInteraction()) {
        // CoordGen✔️✔️:             continue;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (bond->isInterFragment()) {
        // CoordGen✔️✔️:             processInterFragmentBond(bond, fragments);
        // CoordGen✔️✔️:         } else {
        // CoordGen✔️✔️:             processBondInternalToFragment(bond, fragments);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: #ifndef NDEBUG
        // CoordGen✔️✔️:     for (auto atom : molecule->getAtoms()) {
        // CoordGen✔️✔️:         assert(atom->getFragment() != nullptr);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: #endif
        // CoordGen✔️✔️:     if (!fragments.empty()) {
        // CoordGen✔️✔️:         initializeInformation(fragments, molecule);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: same atom reset, single-atom special case, bond iteration
        // and decomposition dispatch. Base adapter bonds are non-residue.
        // Cost: same source scans and fragment allocations, no graph copies.
        let mut fragments = Vec::new();
        for &a in &self.components[c.0].atoms {
            self.atoms[a.0].fragment = None;
        }
        if self.components[c.0].atoms.len() == 1 {
            let f = self.add_fragment();
            let a = self.components[c.0].atoms[0];
            self.add_atom_to_fragment(f, a);
            fragments.push(f);
        }
        for i in 0..self.components[c.0].bonds.len() {
            let b = self.components[c.0].bonds[i];
            if self.is_inter_fragment(b) {
                self.process_inter_fragment_bond(b, &mut fragments);
            } else {
                self.process_internal_fragment_bond(b, &mut fragments);
            }
        }
        for &a in &self.components[c.0].atoms {
            assert!(
                self.atoms[a.0].fragment.is_some(),
                "source each atom belongs to a fragment"
            );
        }
        if !fragments.is_empty() {
            self.initialize_fragment_information(fragments, c);
        }
    }
    pub fn add_bond_information(&mut self, b: BondIndex) {
        // CoordGen✔️✔️: void CoordgenFragmenter::addBondInformation(sketcherMinimizerBond* bond)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (bond->isResidueInteraction()) {
        // CoordGen✔️✔️:         return;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (bond->getStartAtom()->getFragment() ==
        // CoordGen✔️✔️:         bond->getEndAtom()->getFragment()) {
        // CoordGen✔️✔️:         bond->getStartAtom()->getFragment()->addBond(bond);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         bond->getStartAtom()->getFragment()->addInterFragmentBond(bond);
        // CoordGen✔️✔️:         bond->getEndAtom()->getFragment()->addInterFragmentBond(bond);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: source ownership equality then internal/interfragment
        // append, with original endpoint append order; constant work.
        let start = self.atoms[self.bonds[b.0].start.0]
            .fragment
            .expect("source start fragment");
        let end = self.atoms[self.bonds[b.0].end.0]
            .fragment
            .expect("source end fragment");
        if start == end {
            self.add_bond_to_fragment(start, b);
        } else {
            self.fragments[start].inter_fragment_bonds.push(b);
            self.fragments[end].inter_fragment_bonds.push(b);
        }
    }
    pub fn add_ring_information(&mut self, r: RingIndex) {
        // CoordGen✔️✔️: void CoordgenFragmenter::addRingInformation(sketcherMinimizerRing* ring)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     ring->_atoms.at(0)->getFragment()->addRing(ring);
        // CoordGen✔️✔️: }
        // Behavior/cost: source first-ring-atom fragment append.
        let a = self.rings[r].atoms[0];
        self.add_ring_to_fragment(self.atoms[a.0].fragment.expect("source ring fragment"), r);
    }
    fn process_inter_fragment_bond(&mut self, b: BondIndex, fragments: &mut Vec<FragmentIndex>) {
        // CoordGen✔️✔️: void CoordgenFragmenter::processInterFragmentBond(
        // CoordGen✔️✔️:     sketcherMinimizerBond* bond, vector<sketcherMinimizerFragment*>& fragments)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (bond->getStartAtom()->getFragment() == nullptr) {
        // CoordGen✔️✔️:         auto* fragment = new sketcherMinimizerFragment();
        // CoordGen✔️✔️:         fragment->addAtom(bond->getStartAtom());
        // CoordGen✔️✔️:         fragments.push_back(fragment);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (bond->getEndAtom()->getFragment() == nullptr) {
        // CoordGen✔️✔️:         auto* fragment = new sketcherMinimizerFragment();
        // CoordGen✔️✔️:         fragment->addAtom(bond->getEndAtom());
        // CoordGen✔️✔️:         fragments.push_back(fragment);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: source creates missing start then end fragment, same
        // append/allocation order, with no extra endpoint joining.
        let start = self.bonds[b.0].start;
        let end = self.bonds[b.0].end;
        if self.atoms[start.0].fragment.is_none() {
            let f = self.add_fragment();
            self.add_atom_to_fragment(f, start);
            fragments.push(f);
        }
        if self.atoms[end.0].fragment.is_none() {
            let f = self.add_fragment();
            self.add_atom_to_fragment(f, end);
            fragments.push(f);
        }
    }
    fn process_internal_fragment_bond(&mut self, b: BondIndex, fragments: &mut Vec<FragmentIndex>) {
        // CoordGen✔️✔️: void CoordgenFragmenter::processBondInternalToFragment(
        // CoordGen✔️✔️:     sketcherMinimizerBond* bond, vector<sketcherMinimizerFragment*>& fragments)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (bond->getStartAtom()->getFragment() == nullptr &&
        // CoordGen✔️✔️:         bond->getEndAtom()->getFragment() == nullptr) {
        // CoordGen✔️✔️:         /* add the two atoms to a new fragment */
        // CoordGen✔️✔️:         auto* fragment = new sketcherMinimizerFragment();
        // CoordGen✔️✔️:         fragment->addAtom(bond->getStartAtom());
        // CoordGen✔️✔️:         fragment->addAtom(bond->getEndAtom());
        // CoordGen✔️✔️:         fragments.push_back(fragment);
        // CoordGen✔️✔️:     } else if (bond->getEndAtom()->getFragment() == nullptr) {
        // CoordGen✔️✔️:         /* extend fragment of start atom */
        // CoordGen✔️✔️:         bond->getStartAtom()->getFragment()->addAtom(bond->getEndAtom());
        // CoordGen✔️✔️:     } else if (bond->getStartAtom()->getFragment() == nullptr) {
        // CoordGen✔️✔️:         /* extend fragment of end atom */
        // CoordGen✔️✔️:         bond->getEndAtom()->getFragment()->addAtom(bond->getStartAtom());
        // CoordGen✔️✔️:     } else if (bond->getStartAtom()->getFragment() !=
        // CoordGen✔️✔️:                bond->getEndAtom()->getFragment()) {
        // CoordGen✔️✔️:         /* join the two fragments */
        // CoordGen✔️✔️:         joinFragments(bond->getStartAtom()->getFragment(),
        // CoordGen✔️✔️:                       bond->getEndAtom()->getFragment(), fragments);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source missing-endpoint cases then ordered join. Cost:
        // same constant decisions, atom appends or source join scans.
        let start = self.bonds[b.0].start;
        let end = self.bonds[b.0].end;
        let start_f = self.atoms[start.0].fragment;
        let end_f = self.atoms[end.0].fragment;
        match (start_f, end_f) {
            (None, None) => {
                let f = self.add_fragment();
                self.add_atom_to_fragment(f, start);
                self.add_atom_to_fragment(f, end);
                fragments.push(f);
            }
            (Some(f), None) => self.add_atom_to_fragment(f, end),
            (None, Some(f)) => self.add_atom_to_fragment(f, start),
            (Some(first), Some(second)) => {
                if first != second {
                    self.join_fragments(first, second, fragments);
                }
            }
        }
    }
    pub fn join_fragments(
        &mut self,
        first: FragmentIndex,
        second: FragmentIndex,
        fragments: &mut Vec<FragmentIndex>,
    ) {
        // CoordGen✔️✔️: void CoordgenFragmenter::joinFragments(
        // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment1, sketcherMinimizerFragment* fragment2,
        // CoordGen✔️✔️:     vector<sketcherMinimizerFragment*>& fragments)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (sketcherMinimizerAtom* atom : fragment2->atoms()) {
        // CoordGen✔️✔️:         fragment1->addAtom(atom);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     // remove fragment2 from fragments and free memory
        // CoordGen✔️✔️:     auto positionOfFragment2 =
        // CoordGen✔️✔️:         remove(fragments.begin(), fragments.end(), fragment2);
        // CoordGen✔️✔️:     fragments.erase(positionOfFragment2, fragments.end());
        // CoordGen✔️✔️:     delete fragment2;
        // CoordGen✔️✔️: }
        // Behavior/cost: source second-fragment atom-order appends, stable
        // removal and destruction of second and its DOFs. O(A2+fragments).
        for i in 0..self.fragments[second].atoms.len() {
            let a = self.fragments[second].atoms[i];
            self.add_atom_to_fragment(first, a);
        }
        fragments.retain(|&f| f != second);
        self.delete_fragment(second);
    }
    fn fragment_is_chain(&self, f: FragmentIndex) -> bool {
        // CoordGen✔️✔️: static bool isChain(const sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     /* can this fragment be part of a zig-zag chain, e.g. exane? */
        // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> fragmentAtoms = fragment->getAtoms();
        // CoordGen✔️✔️:     if (fragmentAtoms.size() > 3) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (sketcherMinimizerAtom* atom : fragmentAtoms) {
        // CoordGen✔️✔️:         if (atom->getBonds().size() > 3) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (!atom->getRings().empty()) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> fragmentBonds = fragment->getBonds();
        // CoordGen✔️✔️:     for (sketcherMinimizerBond* bond : fragmentBonds) {
        // CoordGen✔️✔️:         if (bond->getBondOrder() > 2) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return true;
        // CoordGen✔️✔️: }
        // Behavior: source <=3 atoms, degrees/rings and internal order bounds.
        // Cost: same O(atoms+bonds) predicate; borrowed read-only rows avoid
        // source getAtoms/getBonds temporary vector copies without mutation.
        let f = &self.fragments[f];
        if f.atoms.len() > 3 {
            return false;
        }
        for &a in &f.atoms {
            if self.atoms[a.0].bonds.len() > 3 {
                return false;
            }
            if !self.atoms[a.0].rings.is_empty() {
                return false;
            }
        }
        for &b in &f.bonds {
            if self.bonds[b.0].order > 2 {
                return false;
            }
        }
        true
    }
    fn set_fragment_flip_info(&mut self, f: FragmentIndex) {
        // CoordGen✔️✔️: static void setFlipInfo(sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     fragment->constrainedFlip = false;
        // CoordGen✔️✔️:     if (fragment->getAtoms().size() == 1 && fragment->countConstrainedAtoms() == 1) {
        // CoordGen✔️✔️:         // fragment has exactly 1 atom. should only be constrained if a child is constrained
        // CoordGen✔️✔️:         for (auto child : fragment->_children) {
        // CoordGen✔️✔️:             if(child->constrained) {
        // CoordGen✔️✔️:                 fragment->constrainedFlip = true;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         fragment->constrainedFlip  = (fragment->countConstrainedAtoms() > 1);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: original singleton-child rule and multi-constrained
        // count; this is the required source constrainedFlip initialization.
        self.fragments[f].constrained_flip = Some(false);
        if self.fragments[f].atoms.len() == 1
            && self.fragments[f].count_constrained_atoms(&self.atoms) == 1
        {
            for i in 0..self.fragments[f].children.len() {
                let child = self.fragments[f].children[i];
                if self.fragments[child].constrained {
                    self.fragments[f].constrained_flip = Some(true);
                }
            }
        } else {
            self.fragments[f].constrained_flip =
                Some(self.fragments[f].count_constrained_atoms(&self.atoms) > 1);
        }
    }
    fn set_fragment_fixed_info(&mut self, f: FragmentIndex) -> bool {
        // CoordGen✔️✔️: static bool setFixedInfo(sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     fragment->fixed =
        // CoordGen✔️✔️:         (find_if(fragment->atoms().begin(), fragment->atoms().end(),
        // CoordGen✔️✔️:                  isAtomFixed) != fragment->atoms().end());
        // CoordGen✔️✔️:     return fragment->fixed;
        // CoordGen✔️✔️: }
        // Behavior/cost: source find_if predicate and flag assignment, O(A).
        self.fragments[f].fixed = self.fragments[f]
            .atoms
            .iter()
            .any(|a| is_atom_fixed(&self.atoms[a.0]));
        self.fragments[f].fixed
    }
    fn set_fragment_constrained_info(&mut self, f: FragmentIndex) -> bool {
        // CoordGen✔️✔️: static bool setConstrainedInfo(sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     fragment->constrained =
        // CoordGen✔️✔️:         (find_if(fragment->atoms().begin(), fragment->atoms().end(),
        // CoordGen✔️✔️:                  isAtomConstrained) != fragment->atoms().end());
        // CoordGen✔️✔️:     return fragment->constrained;
        // CoordGen✔️✔️: }
        // Behavior/cost: source find_if predicate and flag assignment, O(A).
        self.fragments[f].constrained = self.fragments[f]
            .atoms
            .iter()
            .any(|a| is_atom_constrained(&self.atoms[a.0]));
        self.fragments[f].constrained
    }
    fn set_fragment_chain_info(&mut self, f: FragmentIndex) {
        // CoordGen✔️✔️: static void setChainInfo(sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     fragment->isChain = isChain(fragment);
        // CoordGen✔️✔️: }
        // Behavior/cost: source chain predicate result assignment.
        self.fragments[f].is_chain = self.fragment_is_chain(f);
    }
    fn initialize_fragment_information(
        &mut self,
        mut fragments: Vec<FragmentIndex>,
        c: ComponentIndex,
    ) {
        // CoordGen✔️✔️: void CoordgenFragmenter::initializeInformation(
        // CoordGen✔️✔️:     vector<sketcherMinimizerFragment*> fragments,
        // CoordGen✔️✔️:     sketcherMinimizerMolecule* molecule)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for_each(molecule->getBonds().begin(), molecule->getBonds().end(),
        // CoordGen✔️✔️:              addBondInformation);
        // CoordGen✔️✔️:     for_each(molecule->getRings().begin(), molecule->getRings().end(),
        // CoordGen✔️✔️:              addRingInformation);
        // CoordGen✔️✔️:     for_each(fragments.begin(), fragments.end(), setChainInfo);
        // CoordGen✔️✔️:     molecule->hasConstrainedFragments =
        // CoordGen✔️✔️:         count_if(fragments.begin(), fragments.end(), setConstrainedInfo) > 0;
        // CoordGen✔️✔️:     molecule->hasFixedFragments =
        // CoordGen✔️✔️:         count_if(fragments.begin(), fragments.end(), setFixedInfo) > 0;
        // CoordGen✔️✔️:     sketcherMinimizerFragment* mainFragment = findMainFragment(fragments);
        // CoordGen✔️✔️:     addParentRelationsToFragments(mainFragment, fragments);
        // CoordGen✔️✔️:     orderFragments(fragments, mainFragment);
        // CoordGen✔️✔️:     molecule->setMainFragment(mainFragment);
        // CoordGen✔️✔️:     molecule->setFragments(fragments);
        // CoordGen✔️✔️:     for_each(fragments.begin(), fragments.end(), setFlipInfo);
        // CoordGen✔️✔️: }
        // Behavior: source all-pass order, especially count_if invoking setters
        // for EVERY fragment before selecting/ordering parents and flip state.
        // Cost: same scans; moving the now-unused caller list avoids a copy.
        for i in 0..self.components[c.0].bonds.len() {
            let b = self.components[c.0].bonds[i];
            self.add_bond_information(b);
        }
        for i in 0..self.components[c.0].rings.len() {
            let r = self.components[c.0].rings[i];
            self.add_ring_information(r);
        }
        for &f in &fragments {
            self.set_fragment_chain_info(f);
        }
        let mut constrained = 0;
        for &f in &fragments {
            if self.set_fragment_constrained_info(f) {
                constrained += 1;
            }
        }
        self.components[c.0].has_constrained_fragments = constrained > 0;
        let mut fixed = 0;
        for &f in &fragments {
            if self.set_fragment_fixed_info(f) {
                fixed += 1;
            }
        }
        self.components[c.0].has_fixed_fragments = fixed > 0;
        let main = self.find_main_fragment(&fragments);
        self.add_parent_relations(main, &fragments);
        self.order_fragments(&mut fragments, main);
        self.components[c.0].main_fragment = Some(main);
        self.components[c.0].fragments = fragments;
        for i in 0..self.components[c.0].fragments.len() {
            let f = self.components[c.0].fragments[i];
            self.set_fragment_flip_info(f);
        }
    }
    pub fn fragment_has_priority(&self, first: FragmentIndex, second: FragmentIndex) -> bool {
        // CoordGen✔️✔️: bool CoordgenFragmenter::hasPriority(const sketcherMinimizerFragment* fragment1,
        // CoordGen✔️✔️:                                      const sketcherMinimizerFragment* fragment2)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     bool checkNoMore = false;
        // CoordGen✔️✔️:     int checkN = 0;
        // CoordGen✔️✔️:     while (!checkNoMore) {
        // CoordGen✔️✔️:         size_t leftValue = getValueOfCheck(fragment1, checkN, checkNoMore);
        // CoordGen✔️✔️:         size_t rightValue = getValueOfCheck(fragment2, checkN, checkNoMore);
        // CoordGen✔️✔️:         if (leftValue > rightValue) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (leftValue < rightValue) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         ++checkN;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior: same check ladder, shared stop flag and strict comparisons.
        // Cost: source sequential check count, each owner predicate unchanged.
        let mut no_more = false;
        let mut check = 0;
        while !no_more {
            let left = self.fragment_check_value(first, check, &mut no_more);
            let right = self.fragment_check_value(second, check, &mut no_more);
            if left > right {
                return true;
            }
            if left < right {
                return false;
            }
            check += 1;
        }
        false
    }
    fn fragment_check_value(&self, f: FragmentIndex, check: i32, no_more: &mut bool) -> usize {
        // CoordGen✔️✔️: size_t
        // CoordGen✔️✔️: CoordgenFragmenter::getValueOfCheck(const sketcherMinimizerFragment* fragment,
        // CoordGen✔️✔️:                                     int checkN, bool& checkNoMore)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     switch (checkN) {
        // CoordGen✔️✔️:     case 0:
        // CoordGen✔️✔️:         return fragment->countFixedAtoms();
        // CoordGen✔️✔️:     case 1:
        // CoordGen✔️✔️:         return fragment->countConstrainedAtoms();
        // CoordGen✔️✔️:     case 2:
        // CoordGen✔️✔️:         return fragment->getRings().size();
        // CoordGen✔️✔️:     case 3:
        // CoordGen✔️✔️:         return fragment->getAtoms().size();
        // CoordGen✔️✔️:     case 4:
        // CoordGen✔️✔️:         return fragment->_interFragmentBonds.size();
        // CoordGen✔️✔️:     case 5:
        // CoordGen✔️✔️:         return fragment->countHeavyAtoms();
        // CoordGen✔️✔️:     case 6:
        // CoordGen✔️✔️:         return fragment->totalWeight();
        // CoordGen✔️✔️:     case 7:
        // CoordGen✔️✔️:         return fragment->countDoubleBonds();
        // CoordGen✔️✔️:     default:
        // CoordGen✔️✔️:         checkNoMore = true;
        // CoordGen✔️✔️:         return 0;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: source switch and exact counter types/conversions.
        let f = &self.fragments[f];
        match check {
            0 => f.count_fixed_atoms(&self.atoms) as usize,
            1 => f.count_constrained_atoms(&self.atoms) as usize,
            2 => f.rings.len(),
            3 => f.atoms.len(),
            4 => f.inter_fragment_bonds.len(),
            5 => f.count_heavy_atoms(&self.atoms) as usize,
            6 => f.total_weight(&self.atoms) as usize,
            7 => f.count_double_bonds(&self.bonds) as usize,
            _ => {
                *no_more = true;
                0
            }
        }
    }
    fn find_main_fragment(&self, fragments: &[FragmentIndex]) -> FragmentIndex {
        // CoordGen✔️✔️: sketcherMinimizerFragment* CoordgenFragmenter::findMainFragment(
        // CoordGen✔️✔️:     const vector<sketcherMinimizerFragment*>& fragments)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     sketcherMinimizerFragment* mainFragment =
        // CoordGen✔️✔️:         *(min_element(fragments.begin(), fragments.end(), hasPriority));
        // CoordGen✔️✔️:     mainFragment = considerChains(fragments, mainFragment);
        // CoordGen✔️✔️:     return mainFragment;
        // CoordGen✔️✔️: }
        // Behavior: source min_element(hasPriority), retaining first ties.
        // Cost: same O(fragment count) comparator scan followed by chain pass.
        let mut main = fragments[0];
        for &f in &fragments[1..] {
            if self.fragment_has_priority(f, main) {
                main = f;
            }
        }
        self.consider_chains(fragments, main)
    }
    fn consider_chains(
        &self,
        fragments: &[FragmentIndex],
        mut main: FragmentIndex,
    ) -> FragmentIndex {
        // CoordGen✔️✔️: sketcherMinimizerFragment* CoordgenFragmenter::considerChains(
        // CoordGen✔️✔️:     const vector<sketcherMinimizerFragment*>& fragments,
        // CoordGen✔️✔️:     sketcherMinimizerFragment* mainFragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     for (sketcherMinimizerFragment* fragment : fragments) {
        // CoordGen✔️✔️:         if (fragment->fixed || fragment->constrained) {
        // CoordGen✔️✔️:             return mainFragment;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     vector<sketcherMinimizerFragment*> longestChain =
        // CoordGen✔️✔️:         findLongestChain(fragments);
        // CoordGen✔️✔️:     if (longestChain.size() >= acceptableChainLength(mainFragment)) {
        // CoordGen✔️✔️:         mainFragment = longestChain.at(0);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return mainFragment;
        // CoordGen✔️✔️: }
        // Behavior/cost: source first fixed/constrained guard, longest-chain
        // threshold and first atom of selected chain, same traversals.
        for &f in fragments {
            if self.fragments[f].fixed || self.fragments[f].constrained {
                return main;
            }
        }
        let chain = self.find_longest_chain(fragments);
        if chain.len() >= self.acceptable_chain_length(main) as usize {
            main = chain[0];
        }
        main
    }
    fn acceptable_chain_length(&self, main: FragmentIndex) -> u32 {
        // CoordGen✔️✔️: unsigned int CoordgenFragmenter::acceptableChainLength(
        // CoordGen✔️✔️:     sketcherMinimizerFragment* mainFragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     switch (mainFragment->getRings().size()) {
        // CoordGen✔️✔️:     case 0:
        // CoordGen✔️✔️:         return 1;
        // CoordGen✔️✔️:     case 1:
        // CoordGen✔️✔️:         return 5;
        // CoordGen✔️✔️:     case 2:
        // CoordGen✔️✔️:         return 8;
        // CoordGen✔️✔️:     case 3:
        // CoordGen✔️✔️:         return 10;
        // CoordGen✔️✔️:     default:
        // CoordGen✔️✔️:         return 12;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: source threshold by ring count, constant switch.
        match self.fragments[main].rings.len() {
            0 => 1,
            1 => 5,
            2 => 8,
            3 => 10,
            _ => 12,
        }
    }
    fn fragment_across_bond(&self, b: BondIndex, f: FragmentIndex) -> FragmentIndex {
        let b = &self.bonds[b.0];
        let start = self.atoms[b.start.0]
            .fragment
            .expect("source start fragment");
        if start != f {
            start
        } else {
            self.atoms[b.end.0].fragment.expect("source end fragment")
        }
    }
    pub fn find_longest_chain(&self, fragments: &[FragmentIndex]) -> Vec<FragmentIndex> {
        // CoordGen✔️✔️: vector<sketcherMinimizerFragment*> CoordgenFragmenter::findLongestChain(
        // CoordGen✔️✔️:     const vector<sketcherMinimizerFragment*>& fragments)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     vector<sketcherMinimizerFragment*> longestChain;
        // CoordGen✔️✔️:     for (sketcherMinimizerFragment* fragment : fragments) {
        // CoordGen✔️✔️:         if (!fragment->isChain) {
        // CoordGen✔️✔️:             continue;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         int chainN = 0;
        // CoordGen✔️✔️:         for (sketcherMinimizerBond* b : fragment->_interFragmentBonds) {
        // CoordGen✔️✔️:             sketcherMinimizerFragment* childFragment =
        // CoordGen✔️✔️:                 (b->getStartAtom()->getFragment() != fragment
        // CoordGen✔️✔️:                      ? b->getStartAtom()->getFragment()
        // CoordGen✔️✔️:                      : b->getEndAtom()->getFragment());
        // CoordGen✔️✔️:             if (childFragment->isChain) {
        // CoordGen✔️✔️:                 ++chainN;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (chainN > 1) {
        // CoordGen✔️✔️:             continue; // it's in the middle of a chain
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         queue<sketcherMinimizerFragment*> q;
        // CoordGen✔️✔️:         map<sketcherMinimizerFragment*, sketcherMinimizerFragment*> parentMap;
        // CoordGen✔️✔️:         parentMap[fragment] = fragment; // mark first fragment as parent of
        // CoordGen✔️✔️:                                         // itself so it results visited
        // CoordGen✔️✔️:         q.push(fragment);
        // CoordGen✔️✔️:         sketcherMinimizerFragment* lastFragment = nullptr;
        // CoordGen✔️✔️:         while (!q.empty()) {
        // CoordGen✔️✔️:             lastFragment = q.front();
        // CoordGen✔️✔️:             q.pop();
        // CoordGen✔️✔️:             for (sketcherMinimizerBond* b : lastFragment->_interFragmentBonds) {
        // CoordGen✔️✔️:                 sketcherMinimizerFragment* childFragment =
        // CoordGen✔️✔️:                     (b->getStartAtom()->getFragment() != lastFragment
        // CoordGen✔️✔️:                          ? b->getStartAtom()->getFragment()
        // CoordGen✔️✔️:                          : b->getEndAtom()->getFragment());
        // CoordGen✔️✔️:                 if (parentMap[childFragment] != nullptr) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (!childFragment->isChain) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 parentMap[childFragment] = lastFragment;
        // CoordGen✔️✔️:                 q.push(childFragment);
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         vector<sketcherMinimizerFragment*> chain;
        // CoordGen✔️✔️:         sketcherMinimizerFragment* recursiveFragment = lastFragment;
        // CoordGen✔️✔️:         if (recursiveFragment) {
        // CoordGen✔️✔️:             while (recursiveFragment != fragment) {
        // CoordGen✔️✔️:                 chain.insert(chain.begin(), recursiveFragment);
        // CoordGen✔️✔️:                 recursiveFragment = parentMap[recursiveFragment];
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             chain.insert(chain.begin(), recursiveFragment);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (chain.size() > longestChain.size()) {
        // CoordGen✔️✔️:             longestChain = chain;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return longestChain;
        // CoordGen✔️✔️: }
        // Behavior: original endpoint-only BFS, visited parent map, final-pop
        // backtracking and strictly-longer tie replacement. Cost: same queue,
        // map and front-inserted chain vectors; no alternate graph algorithm.
        let mut longest = Vec::new();
        for &f in fragments {
            if !self.fragments[f].is_chain {
                continue;
            }
            let mut chain_n = 0;
            for &b in &self.fragments[f].inter_fragment_bonds {
                if self.fragments[self.fragment_across_bond(b, f)].is_chain {
                    chain_n += 1;
                }
            }
            if chain_n > 1 {
                continue;
            }
            let mut q = VecDeque::new();
            let mut parent = BTreeMap::new();
            parent.insert(f, f);
            q.push_back(f);
            let mut last = None;
            while let Some(current) = q.pop_front() {
                last = Some(current);
                for &b in &self.fragments[current].inter_fragment_bonds {
                    let child = self.fragment_across_bond(b, current);
                    if parent.contains_key(&child) {
                        continue;
                    }
                    if !self.fragments[child].is_chain {
                        continue;
                    }
                    parent.insert(child, current);
                    q.push_back(child);
                }
            }
            let mut chain = Vec::new();
            if let Some(mut recursive) = last {
                while recursive != f {
                    chain.insert(0, recursive);
                    recursive = parent[&recursive];
                }
                chain.insert(0, recursive);
            }
            if chain.len() > longest.len() {
                longest = chain;
            }
        }
        longest
    }
    fn add_parent_relations(&mut self, main: FragmentIndex, fragments: &[FragmentIndex]) {
        // CoordGen✔️✔️: void CoordgenFragmenter::addParentRelationsToFragments(
        // CoordGen✔️✔️:     sketcherMinimizerFragment* mainFragment,
        // CoordGen✔️✔️:     const vector<sketcherMinimizerFragment*>& fragments)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     queue<sketcherMinimizerFragment*> fragmentsQueue;
        // CoordGen✔️✔️:     fragmentsQueue.push(mainFragment);
        // CoordGen✔️✔️:     while (!fragmentsQueue.empty()) {
        // CoordGen✔️✔️:         sketcherMinimizerFragment* fragment = fragmentsQueue.front();
        // CoordGen✔️✔️:         fragmentsQueue.pop();
        // CoordGen✔️✔️:         for (sketcherMinimizerBond* bond : fragment->_interFragmentBonds) {
        // CoordGen✔️✔️:             sketcherMinimizerFragment* childFragment =
        // CoordGen✔️✔️:                 (bond->getStartAtom()->getFragment() == fragment
        // CoordGen✔️✔️:                      ? bond->getEndAtom()->getFragment()
        // CoordGen✔️✔️:                      : bond->getStartAtom()->getFragment());
        // CoordGen✔️✔️:             if (childFragment == fragment->getParent()) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             fragment->_children.push_back(childFragment);
        // CoordGen✔️✔️:             childFragment->setParent(fragment);
        // CoordGen✔️✔️:             childFragment->_bondToParent = bond;
        // CoordGen✔️✔️:             fragmentsQueue.push(childFragment);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     for (sketcherMinimizerFragment* fragment : fragments) {
        // CoordGen✔️✔️:         /* swap bonds to parent so that startAtom is always the parent's and
        // CoordGen✔️✔️:          * endAtom always the child's */
        // CoordGen✔️✔️:         if (fragment->_bondToParent) {
        // CoordGen✔️✔️:             if (fragment->_bondToParent->getEndAtom()->getFragment() !=
        // CoordGen✔️✔️:                 fragment) {
        // CoordGen✔️✔️:                 sketcherMinimizerAtom* swap = fragment->_bondToParent->endAtom;
        // CoordGen✔️✔️:                 fragment->_bondToParent->endAtom =
        // CoordGen✔️✔️:                     fragment->_bondToParent->startAtom;
        // CoordGen✔️✔️:                 fragment->_bondToParent->startAtom = swap;
        // CoordGen✔️✔️:                 fragment->_bondToParent->isReversed =
        // CoordGen✔️✔️:                     !fragment->_bondToParent
        // CoordGen✔️✔️:                          ->isReversed; // bond stereochemistry
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             assert(fragment->_bondToParent->getEndAtom()->getFragment() ==
        // CoordGen✔️✔️:                    fragment);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source parent-only traversal guard, ordered children and
        // endpoint swaps with isReversed toggles. Cost: same BFS/bond scans;
        // no additional visited set, reordering or fallback is introduced.
        let mut q = VecDeque::new();
        q.push_back(main);
        while let Some(f) = q.pop_front() {
            for i in 0..self.fragments[f].inter_fragment_bonds.len() {
                let b = self.fragments[f].inter_fragment_bonds[i];
                let child = self.fragment_across_bond(b, f);
                if Some(child) == self.fragments[f].parent {
                    continue;
                }
                self.fragments[f].children.push(child);
                self.fragments[child].parent = Some(f);
                self.fragments[child].bond_to_parent = Some(b);
                q.push_back(child);
            }
        }
        for &f in fragments {
            if let Some(b) = self.fragments[f].bond_to_parent {
                if self.atoms[self.bonds[b.0].end.0].fragment != Some(f) {
                    let bond = &mut self.bonds[b.0];
                    std::mem::swap(&mut bond.start, &mut bond.end);
                    bond.is_reversed = !bond.is_reversed;
                }
                assert_eq!(self.atoms[self.bonds[b.0].end.0].fragment, Some(f));
            }
        }
    }
    fn order_fragments(&self, fragments: &mut Vec<FragmentIndex>, main: FragmentIndex) {
        // CoordGen✔️✔️: void CoordgenFragmenter::orderFragments(
        // CoordGen✔️✔️:     vector<sketcherMinimizerFragment*>& fragments,
        // CoordGen✔️✔️:     sketcherMinimizerFragment* mainFragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     queue<sketcherMinimizerFragment*> q;
        // CoordGen✔️✔️:     vector<sketcherMinimizerFragment*> new_fragments;
        // CoordGen✔️✔️:     q.push(mainFragment);
        // CoordGen✔️✔️:     while (!q.empty()) {
        // CoordGen✔️✔️:         sketcherMinimizerFragment* fragment = q.front();
        // CoordGen✔️✔️:         q.pop();
        // CoordGen✔️✔️:         new_fragments.push_back(fragment);
        // CoordGen✔️✔️:         for (sketcherMinimizerFragment* child : fragment->_children)
        // CoordGen✔️✔️:             q.push(child);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     assert(fragments.size() == new_fragments.size());
        // CoordGen✔️✔️:     fragments = new_fragments;
        // CoordGen✔️✔️: }
        // Behavior/cost: source BFS children order and exact count assertion,
        // one queue and replacement fragment vector.
        let mut q = VecDeque::new();
        let mut ordered = Vec::new();
        q.push_back(main);
        while let Some(f) = q.pop_front() {
            ordered.push(f);
            for &child in &self.fragments[f].children {
                q.push_back(child);
            }
        }
        assert_eq!(fragments.len(), ordered.len());
        *fragments = ordered;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn chain(size: usize) -> (Graph, ComponentIndex) {
        let mut graph = Graph::default();
        let c = graph.add_component();
        let atoms: Vec<_> = (0..size).map(|_| graph.add_atom(c)).collect();
        for i in 1..size {
            graph.add_bond(c, atoms[i - 1], atoms[i]);
        }
        graph.update_component(c);
        (graph, c)
    }
    #[test]
    fn source_six_atom_chain_keeps_first_endpoint_and_fragment_bfs_order() {
        let (mut g, c) = chain(6);
        g.split_into_fragments(c);
        let f = g.components[c.0].fragments.clone();
        assert_eq!(f.len(), 4);
        assert_eq!(g.fragments[f[0]].atoms, vec![AtomIndex(0), AtomIndex(1)]);
        assert_eq!(g.fragments[f[1]].atoms, vec![AtomIndex(2)]);
        assert_eq!(g.fragments[f[2]].atoms, vec![AtomIndex(3)]);
        assert_eq!(g.fragments[f[3]].atoms, vec![AtomIndex(4), AtomIndex(5)]);
        assert_eq!(g.find_longest_chain(&f), f);
        assert_eq!(g.components[c.0].main_fragment, Some(f[0]));
        for i in 1..f.len() {
            assert_eq!(g.fragments[f[i]].parent, Some(f[i - 1]));
            let b = g.fragments[f[i]].bond_to_parent.unwrap();
            assert_eq!(g.atoms[g.bonds[b.0].end.0].fragment, Some(f[i]));
        }
        assert!(f.iter().all(|&f| g.fragments[f].is_chain));
        assert!(
            f.iter()
                .all(|&f| g.fragments[f].constrained_flip == Some(false))
        );
    }
    #[test]
    fn source_fixed_priority_reverses_parent_endpoints_and_preserves_child_order() {
        let (mut g, c) = chain(6);
        g.atoms[3].fixed = true;
        g.split_into_fragments(c);
        let f = g.components[c.0].fragments.clone();
        assert!(g.components[c.0].has_fixed_fragments);
        assert!(!g.components[c.0].has_constrained_fragments);
        assert_eq!(g.fragments[f[0]].atoms, vec![AtomIndex(3)]);
        assert_eq!(g.fragments[f[1]].atoms, vec![AtomIndex(2)]);
        assert_eq!(g.fragments[f[2]].atoms, vec![AtomIndex(4), AtomIndex(5)]);
        assert_eq!(g.fragments[f[3]].atoms, vec![AtomIndex(0), AtomIndex(1)]);
        assert_eq!(g.fragments[f[0]].children, vec![f[1], f[2]]);
        assert_eq!(g.fragments[f[1]].children, vec![f[3]]);
        assert!(g.bonds[1].is_reversed);
        assert!(g.bonds[2].is_reversed);
        assert!(!g.bonds[3].is_reversed);
        assert_eq!(g.bonds[2].start, AtomIndex(3));
        assert_eq!(g.bonds[2].end, AtomIndex(2));
    }
    #[test]
    fn source_single_constrained_atom_flip_depends_on_constrained_child() {
        let (mut g, c) = chain(6);
        g.atoms[2].constrained = true;
        g.atoms[3].constrained = true;
        g.split_into_fragments(c);
        let f2 = g.atoms[2].fragment.unwrap();
        let f3 = g.atoms[3].fragment.unwrap();
        assert_eq!(g.components[c.0].main_fragment, Some(f2));
        assert!(g.fragments[f2].constrained);
        assert!(g.fragments[f3].constrained);
        assert_eq!(g.fragments[f2].constrained_flip, Some(true));
        assert_eq!(g.fragments[f3].constrained_flip, Some(false));
    }
    #[test]
    fn source_ring_join_order_and_empty_single_atom_boundaries() {
        let (mut g, c) = chain(0);
        g.split_into_fragments(c);
        assert!(g.components[c.0].fragments.is_empty());
        let (mut g, c) = chain(1);
        g.split_into_fragments(c);
        assert_eq!(g.components[c.0].fragments.len(), 1);
        let f = g.components[c.0].fragments[0];
        assert_eq!(g.fragments[f].atoms, vec![AtomIndex(0)]);
        let mut g = Graph::default();
        let c = g.add_component();
        let atoms: Vec<_> = (0..4).map(|_| g.add_atom(c)).collect();
        for (a, b) in [(0, 1), (2, 3), (1, 2), (3, 0)] {
            g.add_bond(c, atoms[a], atoms[b]);
        }
        g.update_component(c);
        g.split_into_fragments(c);
        assert_eq!(g.components[c.0].fragments.len(), 1);
        let f = g.components[c.0].fragments[0];
        assert_eq!(g.fragments[f].atoms, atoms);
        assert_eq!(g.fragments[f].bonds.len(), 4);
        assert_eq!(g.fragments[f].rings.len(), 1);
        assert!(!g.fragments[f].is_chain);
    }
}
