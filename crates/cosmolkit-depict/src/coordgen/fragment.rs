//! Fragment coordinate state and source degrees of freedom.
use super::graph::{
    Atom, AtomIndex, AtomOrderKey, Bond, BondIndex, ComponentIndex, DofIndex, FragmentIndex, Graph,
    RingIndex, atom_order_key,
};
use super::maths::{BOND_LENGTH, Point, mirror_point};
use std::collections::BTreeMap;
use std::ops::{Index, IndexMut};

#[derive(Debug)]
pub(super) struct Fragment {
    pub atoms: Vec<AtomIndex>,
    pub bonds: Vec<BondIndex>,
    pub rings: Vec<RingIndex>,
    pub dofs: Vec<DofIndex>,
    pub dofs_for_atom: BTreeMap<AtomIndex, Vec<DofIndex>>,
    pub inter_fragment_bonds: Vec<BondIndex>,
    pub children: Vec<FragmentIndex>,
    pub coordinates: BTreeMap<AtomOrderKey, Point>,
    pub parent_start_coordinates: Point,
    pub parent_end_coordinates: Point,
    pub fixed: bool,
    pub templated: bool,
    pub constrained: bool,
    pub constrained_flip: Option<bool>,
    pub is_chain: bool,
    pub bond_to_parent: Option<BondIndex>,
    pub longest_chain: f32,
    pub children_atom_count: usize,
    pub children_atom_rank: f32,
    pub parent: Option<FragmentIndex>,
}
impl Fragment {
    fn new() -> Self {
        // CoordGen✔️✔️: sketcherMinimizerFragment::sketcherMinimizerFragment()
        // CoordGen✔️✔️:     : fixed(false), isTemplated(false), constrained(false), isChain(false),
        // CoordGen✔️✔️:       _bondToParent(nullptr), longestChainFromHere(0.f),
        // CoordGen✔️✔️:       numberOfChildrenAtoms(0), numberOfChildrenAtomsRank(0.f),
        // CoordGen✔️✔️:       m_parent(nullptr)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_dofs.push_back(new CoordgenFlipFragmentDOF(this));
        // CoordGen✔️✔️:     //    m_dofs.push_back(new CoordgenScaleFragmentDOF(this));
        // CoordGen✔️✔️:     m_dofs.push_back(new CoordgenChangeParentBondLengthFragmentDOF(this));
        // CoordGen✔️✔️:     m_dofs.push_back(new CoordgenRotateFragmentDOF(this));
        // CoordGen✔️✔️: }
        // Behavior: constructor values; its three DOFs are installed by
        // Graph::add_fragment once the stable fragment index exists. The source
        // leaves constrainedFlip uninitialized; None records this until the
        // fragmenter's required setFlipInfo assignment, never a guessed false.
        // Cost: same initially empty vectors/maps and constant scalar state.
        Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
            rings: Vec::new(),
            dofs: Vec::new(),
            dofs_for_atom: BTreeMap::new(),
            inter_fragment_bonds: Vec::new(),
            children: Vec::new(),
            coordinates: BTreeMap::new(),
            parent_start_coordinates: Point::default(),
            parent_end_coordinates: Point::default(),
            fixed: false,
            templated: false,
            constrained: false,
            constrained_flip: None,
            is_chain: false,
            bond_to_parent: None,
            longest_chain: 0.0,
            children_atom_count: 0,
            children_atom_rank: 0.0,
            parent: None,
        }
    }
    pub fn total_weight(&self, atoms: &[Box<Atom>]) -> u32 {
        // CoordGen✔️✔️: unsigned int sketcherMinimizerFragment::totalWeight() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int n = 0;
        // CoordGen✔️✔️:     for (auto m_atom : m_atoms) {
        // CoordGen✔️✔️:         n += m_atom->atomicNumber + m_atom->_implicitHs;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return n;
        // CoordGen✔️✔️: }
        // Behavior/cost: source atomic-number-plus-implicit-H integer sum in
        // fragment order and unsigned return; O(A), explicit native wrapping.
        let mut n = 0_i32;
        for &a in &self.atoms {
            n = n
                .wrapping_add(atoms[a.0].atomic_number)
                .wrapping_add(atoms[a.0].implicit_hs);
        }
        n as u32
    }
    pub fn count_double_bonds(&self, bonds: &[Bond]) -> u32 {
        // CoordGen✔️✔️: unsigned int sketcherMinimizerFragment::countDoubleBonds() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int n = 0;
        // CoordGen✔️✔️:     for (auto m_bond : m_bonds) {
        // CoordGen✔️✔️:         if (m_bond->bondOrder == 2) {
        // CoordGen✔️✔️:             ++n;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return n;
        // CoordGen✔️✔️: }
        // Behavior/cost: exact source bond-order-2 count, O(B), no allocation.
        let mut n = 0;
        for &b in &self.bonds {
            if bonds[b.0].order == 2 {
                n += 1;
            }
        }
        n
    }
    pub fn count_heavy_atoms(&self, atoms: &[Box<Atom>]) -> u32 {
        // CoordGen✔️✔️: unsigned int sketcherMinimizerFragment::countHeavyAtoms() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int n = 0;
        // CoordGen✔️✔️:     for (auto m_atom : m_atoms) {
        // CoordGen✔️✔️:         if (m_atom->atomicNumber != 6) {
        // CoordGen✔️✔️:             ++n;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return n;
        // CoordGen✔️✔️: }
        // Behavior: source counter is atomicNumber != 6, including hydrogens;
        // do not repair its misleading name. Cost: O(A), no allocation.
        let mut n = 0;
        for &a in &self.atoms {
            if atoms[a.0].atomic_number != 6 {
                n += 1;
            }
        }
        n
    }
    pub fn count_constrained_atoms(&self, atoms: &[Box<Atom>]) -> u32 {
        // CoordGen✔️✔️: unsigned int sketcherMinimizerFragment::countConstrainedAtoms() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int n = 0;
        // CoordGen✔️✔️:     for (auto atom : m_atoms) {
        // CoordGen✔️✔️:         if (atom->constrained) {
        // CoordGen✔️✔️:             ++n;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return n;
        // CoordGen✔️✔️: }
        // Behavior/cost: same O(A) constrained flag count.
        let mut n = 0;
        for &a in &self.atoms {
            if atoms[a.0].constrained {
                n += 1;
            }
        }
        n
    }
    pub fn count_fixed_atoms(&self, atoms: &[Box<Atom>]) -> u32 {
        // CoordGen✔️✔️: unsigned int sketcherMinimizerFragment::countFixedAtoms() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int n = 0;
        // CoordGen✔️✔️:     for (auto atom : m_atoms) {
        // CoordGen✔️✔️:         if (atom->fixed) {
        // CoordGen✔️✔️:             ++n;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return n;
        // CoordGen✔️✔️: }
        // Behavior/cost: same O(A) fixed flag count.
        let mut n = 0;
        for &a in &self.atoms {
            if atoms[a.0].fixed {
                n += 1;
            }
        }
        n
    }
}

#[derive(Debug)]
pub(super) enum DofKind {
    FlipFragment,
    ScaleFragment,
    ChangeParentBondLength,
    RotateFragment,
    ScaleAtoms {
        pivot: AtomIndex,
    },
    InvertBond {
        pivot: AtomIndex,
        bound: AtomIndex,
    },
    FlipRing {
        pivot1: AtomIndex,
        pivot2: AtomIndex,
        penalty: i32,
    },
}
#[derive(Debug)]
pub(super) struct Dof {
    pub current: u16,
    pub optimal: u16,
    pub fragment: FragmentIndex,
    pub atoms: Vec<AtomIndex>,
    pub kind: DofKind,
}
impl Dof {
    fn new(fragment: FragmentIndex, kind: DofKind) -> Self {
        // CoordGen✔️✔️: CoordgenFragmentDOF::CoordgenFragmentDOF(sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️:     : m_currentState(0), m_optimalState(0), m_fragment(fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: CoordgenFlipFragmentDOF::CoordgenFlipFragmentDOF(
        // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️:     : CoordgenFragmentDOF(fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: CoordgenScaleFragmentDOF::CoordgenScaleFragmentDOF(
        // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️:     : CoordgenFragmentDOF(fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: CoordgenRotateFragmentDOF::CoordgenRotateFragmentDOF(
        // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️:     : CoordgenFragmentDOF(fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️: }
        // Behavior/cost: source base/derived constructor state, fixed record
        // and empty atom vector. Explicit enum variants replace virtual dispatch.
        // CoordGen✔️✔️:
        // CoordGen✔️✔️: CoordgenChangeParentBondLengthFragmentDOF::
        // CoordGen✔️✔️:     CoordgenChangeParentBondLengthFragmentDOF(
        // CoordGen✔️✔️:         sketcherMinimizerFragment* fragment)
        // CoordGen✔️✔️:     : CoordgenFragmentDOF(fragment)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️: }
        Self {
            current: 0,
            optimal: 0,
            fragment,
            atoms: Vec::new(),
            kind,
        }
    }
    pub fn store_current_as_optimal(&mut self) {
        // CoordGen✔️✔️: void CoordgenFragmentDOF::storeCurrentValueAsOptimal()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_optimalState = m_currentState;
        // CoordGen✔️✔️: }
        // Behavior/cost: same scalar assignment.
        self.optimal = self.current;
    }
    pub fn set_to_optimal(&mut self) {
        // CoordGen✔️✔️: void CoordgenFragmentDOF::setToOptimalValue()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_currentState = m_optimalState;
        // CoordGen✔️✔️: }
        // Behavior/cost: same scalar assignment.
        self.current = self.optimal;
    }
    pub fn number_of_states(&self, fragments: &FragmentArena) -> i32 {
        // CoordGen✔️✔️: int CoordgenFlipFragmentDOF::numberOfStates() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (m_fragment->getParent() == nullptr) {
        // CoordGen✔️✔️:         return 1;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 2;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenScaleFragmentDOF::numberOfStates() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (m_fragment->getRings().empty()) {
        // CoordGen✔️✔️:         return 1;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 5;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenScaleAtomsDOF::numberOfStates() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return 2;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenChangeParentBondLengthFragmentDOF::numberOfStates() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return 7;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenRotateFragmentDOF::numberOfStates() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (m_fragment->getParent() == nullptr) {
        // CoordGen✔️✔️:         return 1;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 5;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenInvertBondDOF::numberOfStates() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return 2;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenFlipRingDOF::numberOfStates() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return 2;
        // CoordGen✔️✔️: }
        // Behavior/cost: exact source variant-specific parent/ring conditions.
        match self.kind {
            DofKind::FlipFragment => {
                if fragments[self.fragment].parent.is_none() {
                    1
                } else {
                    2
                }
            }
            DofKind::ScaleFragment => {
                if fragments[self.fragment].rings.is_empty() {
                    1
                } else {
                    5
                }
            }
            DofKind::RotateFragment => {
                if fragments[self.fragment].parent.is_none() {
                    1
                } else {
                    5
                }
            }
            DofKind::ChangeParentBondLength => 7,
            DofKind::ScaleAtoms { .. } | DofKind::InvertBond { .. } | DofKind::FlipRing { .. } => 2,
        }
    }
    pub fn tier(&self) -> i32 {
        // CoordGen✔️✔️: int CoordgenFlipFragmentDOF::tier() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return FLIP_FRAGMENT_TIER;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenScaleFragmentDOF::tier() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return SCALE_FRAGMENT_TIER;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenScaleAtomsDOF::tier() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return SCALE_ATOMS_TIER;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenChangeParentBondLengthFragmentDOF::tier() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return ELONGATE_PARENT_BOND_TIER;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenRotateFragmentDOF::tier() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return ROTATE_FRAGMENT_TIER;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenInvertBondDOF::tier() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return INVERT_BOND_TIER;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: int CoordgenFlipRingDOF::tier() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return FLIP_RING_TIER;
        // CoordGen✔️✔️: }
        // Behavior/cost: original constant tiers, fixed switch.
        match self.kind {
            DofKind::FlipFragment => 0,
            DofKind::InvertBond { .. } | DofKind::FlipRing { .. } => 1,
            DofKind::ChangeParentBondLength => 2,
            DofKind::RotateFragment => 3,
            DofKind::ScaleAtoms { .. } => 4,
            DofKind::ScaleFragment => 5,
        }
    }
    pub fn change_state(&mut self, fragments: &FragmentArena) {
        // CoordGen✔️✔️: void CoordgenFragmentDOF::changeState()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_currentState++;
        // CoordGen✔️✔️:     m_currentState = m_currentState % numberOfStates();
        // CoordGen✔️✔️: }
        // Behavior/cost: source u16 postincrement wrap precedes integer modulo.
        self.current = self.current.wrapping_add(1);
        self.current = (self.current as i32 % self.number_of_states(fragments)) as u16;
    }
    pub fn penalty(&self, fragments: &FragmentArena) -> f32 {
        // CoordGen✔️✔️: float CoordgenFragmentDOF::getCurrentPenalty() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return 0.f;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: float CoordgenFlipFragmentDOF::getCurrentPenalty() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     float penalty = 0.f;
        // CoordGen✔️✔️:     if (m_currentState != 0 && m_fragment->constrainedFlip) {
        // CoordGen✔️✔️:         penalty += FLIP_CONSTRAINED_FRAGMENT_PENALTY;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (m_fragment->isChain && m_fragment->getParent() &&
        // CoordGen✔️✔️:         m_fragment->getParent()->isChain) {
        // CoordGen✔️✔️:         penalty += BREAK_CHAIN_PENALTY;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return penalty;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: float CoordgenScaleFragmentDOF::getCurrentPenalty() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (m_currentState != 0) {
        // CoordGen✔️✔️:         return SCALE_FRAGMENT_PENALTY * ((m_currentState + 1) / 2);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 0.f;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: float CoordgenScaleAtomsDOF::getCurrentPenalty() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (m_currentState != 0) {
        // CoordGen✔️✔️:         return SCALE_ATOMS_PENALTY * m_atoms.size();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 0.f;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: float CoordgenChangeParentBondLengthFragmentDOF::getCurrentPenalty() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (m_currentState != 0) {
        // CoordGen✔️✔️:         return CHANGE_PARENT_BOND_PENALTY * ((m_currentState + 1) / 2);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 0.f;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: float CoordgenRotateFragmentDOF::getCurrentPenalty() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (m_currentState != 0) {
        // CoordGen✔️✔️:         return ROTATE_FRAGMENT_PENALTY * ((m_currentState + 1) / 2);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 0.f;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: float CoordgenInvertBondDOF::getCurrentPenalty() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (m_currentState != 0) {
        // CoordGen✔️✔️:         return INVERTED_MACROCYCLE_BOND_PENALTY;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 0.f;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️: float CoordgenFlipRingDOF::getCurrentPenalty() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (m_currentState != 0) {
        // CoordGen✔️✔️:         return FLIP_RING_PENALTY * m_penalty;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 0.f;
        // CoordGen✔️✔️: }
        // Behavior: source chain-breaking flip penalty applies even at state 0;
        // all other penalties preserve source levels/count casts. Cost: O(1).
        if let DofKind::FlipFragment = self.kind {
            let f = &fragments[self.fragment];
            let mut penalty = 0.0;
            if self.current != 0
                && f.constrained_flip
                    .expect("source setFlipInfo before DOF scoring")
            {
                penalty += 1000.0;
            }
            if f.is_chain && f.parent.is_some_and(|p| fragments[p].is_chain) {
                penalty += 10.0;
            }
            return penalty;
        }
        if self.current == 0 {
            return 0.0;
        }
        let level = ((self.current as i32 + 1) / 2) as f32;
        match self.kind {
            DofKind::ScaleFragment => 500.0 * level,
            DofKind::ChangeParentBondLength => 200.0 * level,
            DofKind::RotateFragment => 400.0 * level,
            DofKind::ScaleAtoms { .. } => 50.0 * self.atoms.len() as f32,
            DofKind::InvertBond { .. } => 100.0,
            DofKind::FlipRing { penalty, .. } => 200.0 * penalty as f32,
            DofKind::FlipFragment => unreachable!(),
        }
    }
}

// Source-owned fragments/DOFs may be deleted by fragment joining. These are
// typed arenas, with no heterogeneous allocation ids or runtime type dispatch.
#[derive(Debug, Default)]
pub(super) struct FragmentArena {
    slots: Vec<Option<Fragment>>,
    free: Vec<FragmentIndex>,
}
impl FragmentArena {
    fn insert(&mut self, value: Fragment) -> FragmentIndex {
        if let Some(i) = self.free.pop() {
            self.slots[i.0] = Some(value);
            i
        } else {
            let i = FragmentIndex(self.slots.len());
            self.slots.push(Some(value));
            i
        }
    }
    fn remove(&mut self, i: FragmentIndex) -> Fragment {
        let f = self.slots[i.0].take().expect("source live fragment");
        self.free.push(i);
        f
    }
}
impl Index<FragmentIndex> for FragmentArena {
    type Output = Fragment;
    fn index(&self, i: FragmentIndex) -> &Fragment {
        self.slots[i.0].as_ref().expect("source live fragment")
    }
}
impl IndexMut<FragmentIndex> for FragmentArena {
    fn index_mut(&mut self, i: FragmentIndex) -> &mut Fragment {
        self.slots[i.0].as_mut().expect("source live fragment")
    }
}
#[derive(Debug, Default)]
pub(super) struct DofArena {
    slots: Vec<Option<Dof>>,
    free: Vec<DofIndex>,
}
impl DofArena {
    pub fn insert(&mut self, value: Dof) -> DofIndex {
        if let Some(i) = self.free.pop() {
            self.slots[i.0] = Some(value);
            i
        } else {
            let i = DofIndex(self.slots.len());
            self.slots.push(Some(value));
            i
        }
    }
    pub fn remove(&mut self, i: DofIndex) {
        let value = self.slots[i.0].take();
        assert!(value.is_some(), "source live DOF");
        self.free.push(i);
    }
}
impl Index<DofIndex> for DofArena {
    type Output = Dof;
    fn index(&self, i: DofIndex) -> &Dof {
        self.slots[i.0].as_ref().expect("source live DOF")
    }
}
impl IndexMut<DofIndex> for DofArena {
    fn index_mut(&mut self, i: DofIndex) -> &mut Dof {
        self.slots[i.0].as_mut().expect("source live DOF")
    }
}

impl Graph {
    pub fn add_fragment(&mut self) -> FragmentIndex {
        // CoordGen✔️✔️: sketcherMinimizerFragment::sketcherMinimizerFragment()
        // CoordGen✔️✔️:     : fixed(false), isTemplated(false), constrained(false), isChain(false),
        // CoordGen✔️✔️:       _bondToParent(nullptr), longestChainFromHere(0.f),
        // CoordGen✔️✔️:       numberOfChildrenAtoms(0), numberOfChildrenAtomsRank(0.f),
        // CoordGen✔️✔️:       m_parent(nullptr)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_dofs.push_back(new CoordgenFlipFragmentDOF(this));
        // CoordGen✔️✔️:     //    m_dofs.push_back(new CoordgenScaleFragmentDOF(this));
        // CoordGen✔️✔️:     m_dofs.push_back(new CoordgenChangeParentBondLengthFragmentDOF(this));
        // CoordGen✔️✔️:     m_dofs.push_back(new CoordgenRotateFragmentDOF(this));
        // CoordGen✔️✔️: }
        // Behavior: source default DOF construction/append order. Cost: one
        // fragment and three typed DOF arena entries, same live object counts.
        let f = self.fragments.insert(Fragment::new());
        for kind in [
            DofKind::FlipFragment,
            DofKind::ChangeParentBondLength,
            DofKind::RotateFragment,
        ] {
            let d = self.new_dof(f, kind);
            self.fragments[f].dofs.push(d);
        }
        f
    }
    pub fn delete_fragment(&mut self, f: FragmentIndex) {
        // CoordGen✔️✔️: sketcherMinimizerFragment::~sketcherMinimizerFragment()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto dof : m_dofs) {
        // CoordGen✔️✔️:         delete dof;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: source destruction releases every owned DOF and all
        // fragment fields; O(number of DOFs) with reusable typed slots.
        let f = self.fragments.remove(f);
        for d in f.dofs {
            self.dofs.remove(d);
        }
    }
    pub fn new_dof(&mut self, fragment: FragmentIndex, kind: DofKind) -> DofIndex {
        self.dofs.insert(Dof::new(fragment, kind))
    }
    pub fn add_atom_to_fragment(&mut self, f: FragmentIndex, a: AtomIndex) {
        // CoordGen✔️✔️: void sketcherMinimizerFragment::addAtom(sketcherMinimizerAtom* atom)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_atoms.push_back(atom);
        // CoordGen✔️✔️:     atom->setFragment(this);
        // CoordGen✔️✔️: }
        // Behavior/cost: same append followed by atom fragment-owner assignment.
        self.fragments[f].atoms.push(a);
        self.atoms[a.0].fragment = Some(f);
    }
    pub fn add_bond_to_fragment(&mut self, f: FragmentIndex, b: BondIndex) {
        // CoordGen✔️✔️: void sketcherMinimizerFragment::addBond(sketcherMinimizerBond* bond)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_bonds.push_back(bond);
        // CoordGen✔️✔️: }
        // Behavior/cost: same amortized constant-time vector append.
        self.fragments[f].bonds.push(b);
    }
    pub fn add_ring_to_fragment(&mut self, f: FragmentIndex, r: RingIndex) {
        // CoordGen✔️✔️: void sketcherMinimizerFragment::addRing(sketcherMinimizerRing* ring)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_rings.push_back(ring);
        // CoordGen✔️✔️: }
        // Behavior/cost: same amortized constant-time vector append.
        self.fragments[f].rings.push(r);
    }
    pub fn add_dof_to_fragment(&mut self, f: FragmentIndex, d: DofIndex) {
        // CoordGen✔️✔️: void sketcherMinimizerFragment::addDof(CoordgenFragmentDOF* dof)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_dofs.push_back(dof);
        // CoordGen✔️✔️: }
        // Behavior/cost: same amortized constant-time vector append.
        self.fragments[f].dofs.push(d);
    }
    pub fn add_atom_to_dof(&mut self, d: DofIndex, a: AtomIndex) {
        // CoordGen✔️✔️: void CoordgenFragmentDOF::addAtom(sketcherMinimizerAtom* atom)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_atoms.push_back(atom);
        // CoordGen✔️✔️:     atom->fragment->addDofToAtom(atom, this);
        // CoordGen✔️✔️: }
        // Behavior: source registers in the atom's fragment, which need not be
        // the DOF's owner. Cost: same append and ordered-map entry lookup.
        self.dofs[d].atoms.push(a);
        let f = self.atoms[a.0].fragment.expect("source atom fragment");
        self.fragments[f]
            .dofs_for_atom
            .entry(a)
            .or_default()
            .push(d);
    }
    pub fn new_scale_atoms_dof(&mut self, pivot: AtomIndex) -> DofIndex {
        // CoordGen✔️✔️: CoordgenScaleAtomsDOF::CoordgenScaleAtomsDOF(sketcherMinimizerAtom* pivotAtom)
        // CoordGen✔️✔️:     : CoordgenFragmentDOF(pivotAtom->getFragment()), m_pivotAtom(pivotAtom)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️: }
        // Behavior/cost: same source pivot and fragment reference.
        self.new_dof(
            self.atoms[pivot.0].fragment.expect("source pivot fragment"),
            DofKind::ScaleAtoms { pivot },
        )
    }
    pub fn new_invert_bond_dof(&mut self, pivot: AtomIndex, bound: AtomIndex) -> DofIndex {
        // CoordGen✔️✔️: CoordgenInvertBondDOF::CoordgenInvertBondDOF(sketcherMinimizerAtom* pivotAtom,
        // CoordGen✔️✔️:                                              sketcherMinimizerAtom* boundAtom)
        // CoordGen✔️✔️:     : CoordgenFragmentDOF(pivotAtom->getFragment()), m_pivotAtom(pivotAtom),
        // CoordGen✔️✔️:       m_boundAtom(boundAtom)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     assert(pivotAtom->bondTo(boundAtom) != nullptr);
        // CoordGen✔️✔️:     addAtom(boundAtom);
        // CoordGen✔️✔️: }
        // Behavior: source bond precondition, owner and bound-atom registration.
        // Cost: same bond lookup and single addAtom, no graph copies.
        assert!(self.atoms[pivot.0].bond_to(bound).is_some());
        let d = self.new_dof(
            self.atoms[pivot.0].fragment.expect("source pivot fragment"),
            DofKind::InvertBond { pivot, bound },
        );
        self.add_atom_to_dof(d, bound);
        d
    }
    pub fn new_flip_ring_dof(&mut self, ring: RingIndex, fusion_atoms: &[AtomIndex]) -> DofIndex {
        // CoordGen✔️✔️: CoordgenFlipRingDOF::CoordgenFlipRingDOF(
        // CoordGen✔️✔️:     sketcherMinimizerRing* ring,
        // CoordGen✔️✔️:     const std::vector<sketcherMinimizerAtom*>& fusionAtoms)
        // CoordGen✔️✔️:     : CoordgenFragmentDOF((*fusionAtoms.begin())->getFragment()),
        // CoordGen✔️✔️:       m_pivotAtom1(*(fusionAtoms.begin())),
        // CoordGen✔️✔️:       m_pivotAtom2(*(fusionAtoms.rbegin())),
        // CoordGen✔️✔️:       m_penalty(std::abs(int(ring->size() - 2 * fusionAtoms.size() + 2)))
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto atom : ring->getAtoms()) {
        // CoordGen✔️✔️:         addAtom(atom);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: same source endpoint/pentalty expression, ring atom order
        // and atom registration. Cost: same ring getAtoms copy and append loop.
        let pivot1 = fusion_atoms[0];
        let pivot2 = fusion_atoms[fusion_atoms.len() - 1];
        let penalty = ((self.rings[ring].atoms.len() as i32 as usize)
            .wrapping_sub(2 * fusion_atoms.len())
            .wrapping_add(2) as i32)
            .abs();
        let f = self.atoms[pivot1.0]
            .fragment
            .expect("source fusion atom fragment");
        let d = self.new_dof(
            f,
            DofKind::FlipRing {
                pivot1,
                pivot2,
                penalty,
            },
        );
        let atoms = self.rings[ring].atoms.clone();
        for a in atoms {
            self.add_atom_to_dof(d, a);
        }
        d
    }
    pub fn apply_dof(&mut self, d: DofIndex) {
        // CoordGen❗✔️: void CoordgenFlipFragmentDOF::apply() const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (m_currentState != 0) {
        // CoordGen❗✔️:         for (auto& atom : m_fragment->_coordinates) {
        // CoordGen❗✔️:             atom.first->coordinates.setY(-atom.first->coordinates.y());
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // CoordGen❗✔️: void CoordgenScaleFragmentDOF::apply() const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (m_currentState != 0) {
        // CoordGen❗✔️:         auto scale = static_cast<float>(pow(1.4, (m_currentState + 1) / 2));
        // CoordGen❗✔️:         if (m_currentState % 2 == 0) {
        // CoordGen❗✔️:             scale = 1 / scale;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         for (auto& atom : m_fragment->_coordinates) {
        // CoordGen❗✔️:             atom.first->setCoordinates(atom.first->getCoordinates() * scale);
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // CoordGen❗✔️: void CoordgenScaleAtomsDOF::apply() const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (m_currentState != 0) {
        // CoordGen❗✔️:         float scale = 0.4f;
        // CoordGen❗✔️:         for (auto atom : m_atoms) {
        // CoordGen❗✔️:             auto distance =
        // CoordGen❗✔️:                 atom->getCoordinates() - m_pivotAtom->getCoordinates();
        // CoordGen❗✔️:             atom->setCoordinates(distance * scale +
        // CoordGen❗✔️:                                  m_pivotAtom->getCoordinates());
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // CoordGen❗✔️: void CoordgenChangeParentBondLengthFragmentDOF::apply() const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (m_currentState != 0) {
        // CoordGen❗✔️:         auto scale = static_cast<float>(pow(1.6, (m_currentState + 1) / 2));
        // CoordGen❗✔️:         if (m_currentState % 2 == 0) {
        // CoordGen❗✔️:             scale = 1 / scale;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         float MoveBy = BONDLENGTH * (scale - 1);
        // CoordGen❗✔️:         for (auto& atom : m_fragment->_coordinates) {
        // CoordGen❗✔️:             atom.first->coordinates.setX(atom.first->coordinates.x() + MoveBy);
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // CoordGen❗✔️: void CoordgenRotateFragmentDOF::apply() const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (m_currentState != 0) {
        // CoordGen❗✔️:         auto angle =
        // CoordGen❗✔️:             static_cast<float>(M_PI / 180 * 15 * ((m_currentState + 1) / 2));
        // CoordGen❗✔️:         if (m_currentState % 2 == 0) {
        // CoordGen❗✔️:             angle = -angle;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         float sine = sin(angle);
        // CoordGen❗✔️:         float cosine = cos(angle);
        // CoordGen❗✔️:         for (auto& atom : m_fragment->_coordinates) {
        // CoordGen❗✔️:             sketcherMinimizerPointF origin(-BONDLENGTH, 0);
        // CoordGen❗✔️:             sketcherMinimizerPointF coords =
        // CoordGen❗✔️:                 atom.first->getCoordinates() - origin;
        // CoordGen❗✔️:             coords.rotate(sine, cosine);
        // CoordGen❗✔️:             atom.first->setCoordinates(coords + origin);
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // CoordGen❗✔️: void CoordgenInvertBondDOF::apply() const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (m_currentState != 0) {
        // CoordGen❗✔️:         sketcherMinimizerPointF pivot = m_pivotAtom->getCoordinates();
        // CoordGen❗✔️:         sketcherMinimizerPointF bondDir = m_boundAtom->getCoordinates() - pivot;
        // CoordGen❗✔️:         sketcherMinimizerPointF normal(bondDir.y(), -bondDir.x());
        // CoordGen❗✔️:         sketcherMinimizerPointF point1 = pivot + normal;
        // CoordGen❗✔️:         sketcherMinimizerPointF point2 = pivot - normal;
        // CoordGen❗✔️:
        // CoordGen❗✔️:         for (auto& atom : m_atoms) {
        // CoordGen❗✔️:             atom->setCoordinates(sketcherMinimizerMaths::mirrorPoint(
        // CoordGen❗✔️:                 atom->getCoordinates(), point1, point2));
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // CoordGen❗✔️: void CoordgenFlipRingDOF::apply() const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (m_currentState != 0) {
        // CoordGen❗✔️:         for (auto& atom : m_atoms) {
        // CoordGen❗✔️:             atom->setCoordinates(sketcherMinimizerMaths::mirrorPoint(
        // CoordGen❗✔️:                 atom->getCoordinates(), m_pivotAtom1->getCoordinates(),
        // CoordGen❗✔️:                 m_pivotAtom2->getCoordinates()));
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior: exact variant-specific arithmetic/setter versus raw writes.
        // Source map traversal uses actual stable Atom address keys; typed
        // handles are only payload for accesses, never comparison keys.
        // Cost: source coordinate/atom scans, no per-application graph copy.
        let dof = &self.dofs[d];
        if dof.current == 0 {
            return;
        }
        let level = (dof.current as i32 + 1) / 2;
        match dof.kind {
            DofKind::FlipFragment => {
                for key in self.fragments[dof.fragment].coordinates.keys() {
                    let a = key.atom;
                    self.atoms[a.0].coordinates.y = -self.atoms[a.0].coordinates.y;
                }
            }
            DofKind::ScaleFragment => {
                let mut scale = 1.4_f64.powf(level as f64) as f32;
                if dof.current % 2 == 0 {
                    scale = 1.0 / scale;
                }
                for key in self.fragments[dof.fragment].coordinates.keys() {
                    let a = key.atom;
                    let p = self.atoms[a.0].coordinates * scale;
                    self.atoms[a.0].set_coordinates(p);
                }
            }
            DofKind::ScaleAtoms { pivot } => {
                for &a in &dof.atoms {
                    let distance = self.atoms[a.0].coordinates - self.atoms[pivot.0].coordinates;
                    let p = distance * 0.4_f32 + self.atoms[pivot.0].coordinates;
                    self.atoms[a.0].set_coordinates(p);
                }
            }
            DofKind::ChangeParentBondLength => {
                let mut scale = 1.6_f64.powf(level as f64) as f32;
                if dof.current % 2 == 0 {
                    scale = 1.0 / scale;
                }
                let move_by = BOND_LENGTH * (scale - 1.0);
                for key in self.fragments[dof.fragment].coordinates.keys() {
                    let a = key.atom;
                    self.atoms[a.0].coordinates.x += move_by;
                }
            }
            DofKind::RotateFragment => {
                let mut angle = (std::f64::consts::PI / 180.0 * 15.0 * level as f64) as f32;
                if dof.current % 2 == 0 {
                    angle = -angle;
                }
                let sine = (angle as f64).sin() as f32;
                let cosine = (angle as f64).cos() as f32;
                for key in self.fragments[dof.fragment].coordinates.keys() {
                    let a = key.atom;
                    let origin = Point::new(-BOND_LENGTH, 0.0);
                    let mut coords = self.atoms[a.0].coordinates - origin;
                    coords.rotate(sine, cosine);
                    self.atoms[a.0].set_coordinates(coords + origin);
                }
            }
            DofKind::InvertBond { pivot, bound } => {
                let pivot = self.atoms[pivot.0].coordinates;
                let dir = self.atoms[bound.0].coordinates - pivot;
                let normal = Point::new(dir.y, -dir.x);
                let p1 = pivot + normal;
                let p2 = pivot - normal;
                for &a in &dof.atoms {
                    let p = mirror_point(self.atoms[a.0].coordinates, p1, p2);
                    self.atoms[a.0].set_coordinates(p);
                }
            }
            DofKind::FlipRing { pivot1, pivot2, .. } => {
                for &a in &dof.atoms {
                    let p = mirror_point(
                        self.atoms[a.0].coordinates,
                        self.atoms[pivot1.0].coordinates,
                        self.atoms[pivot2.0].coordinates,
                    );
                    self.atoms[a.0].set_coordinates(p);
                }
            }
        }
    }

    pub fn fragment_coordinates_to_template(&mut self, f: FragmentIndex) {
        // CoordGen✔️✔️: void sketcherMinimizerFragment::setAllCoordinatesToTemplate()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (sketcherMinimizerAtom* atom : m_atoms) {
        // CoordGen✔️✔️:         atom->setCoordinatesToTemplate();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (_bondToParent) {
        // CoordGen✔️✔️:         _bondToParent->startAtom->setCoordinatesToTemplate();
        // CoordGen✔️✔️:         _bondToParent->endAtom->setCoordinatesToTemplate();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (sketcherMinimizerFragment* child : _children) {
        // CoordGen✔️✔️:         child->_bondToParent->startAtom->setCoordinatesToTemplate();
        // CoordGen✔️✔️:         child->_bondToParent->endAtom->setCoordinatesToTemplate();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source own atoms, parent endpoints and child endpoints in
        // that order, including repeated setter calls. Cost: same O(A+children).
        for &a in &self.fragments[f].atoms {
            let p = self.atoms[a.0].template_coordinates;
            self.atoms[a.0].set_coordinates(p);
        }
        if let Some(b) = self.fragments[f].bond_to_parent {
            for a in [self.bonds[b.0].start, self.bonds[b.0].end] {
                let p = self.atoms[a.0].template_coordinates;
                self.atoms[a.0].set_coordinates(p);
            }
        }
        for &child in &self.fragments[f].children {
            let b = self.fragments[child]
                .bond_to_parent
                .expect("source child bond");
            for a in [self.bonds[b.0].start, self.bonds[b.0].end] {
                let p = self.atoms[a.0].template_coordinates;
                self.atoms[a.0].set_coordinates(p);
            }
        }
    }
    pub fn store_fragment_coordinates(&mut self, f: FragmentIndex) {
        // CoordGen✔️✔️: void sketcherMinimizerFragment::storeCoordinateInformation()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     _coordinates.clear();
        // CoordGen✔️✔️:     sketcherMinimizerPointF origin(0.f, 0.f);
        // CoordGen✔️✔️:     float angle = 0.f;
        // CoordGen✔️✔️:     if (_bondToParent) {
        // CoordGen✔️✔️:         origin = _bondToParent->endAtom->getCoordinates();
        // CoordGen✔️✔️:         angle = atan2(_bondToParent->startAtom->coordinates.y() - origin.y(),
        // CoordGen✔️✔️:                       -_bondToParent->startAtom->coordinates.x() + origin.x());
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         if (!constrained && !fixed) {
        // CoordGen✔️✔️:             origin = m_atoms[0]->getCoordinates();
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     float cosine = cos(-angle);
        // CoordGen✔️✔️:     float sine = sin(-angle);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     for (auto at : m_atoms) {
        // CoordGen✔️✔️:         sketcherMinimizerPointF c = at->coordinates - origin;
        // CoordGen✔️✔️:         c.rotate(sine, cosine);
        // CoordGen✔️✔️:         _coordinates[at] = c;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     for (auto child : _children) {
        // CoordGen✔️✔️:         sketcherMinimizerAtom* at = child->_bondToParent->endAtom;
        // CoordGen✔️✔️:         sketcherMinimizerPointF c = at->coordinates - origin;
        // CoordGen✔️✔️:         c.rotate(sine, cosine);
        // CoordGen✔️✔️:         _coordinates[at] = c;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: exact source origin/angle, atom then child insertion order,
        // direct local coordinates without setter rounding. Cost: same map
        // clear/insertion and O(A+children) transformations.
        let fragment = &mut self.fragments[f];
        fragment.coordinates.clear();
        let mut origin = Point::default();
        let mut angle = 0.0_f32;
        if let Some(b) = fragment.bond_to_parent {
            let b = &self.bonds[b.0];
            origin = self.atoms[b.end.0].coordinates;
            angle = ((self.atoms[b.start.0].coordinates.y - origin.y) as f64)
                .atan2((-self.atoms[b.start.0].coordinates.x + origin.x) as f64)
                as f32;
        } else if !fragment.constrained && !fragment.fixed {
            origin = self.atoms[fragment.atoms[0].0].coordinates;
        }
        let cosine = (-(angle as f64)).cos() as f32;
        let sine = (-(angle as f64)).sin() as f32;
        for &a in &fragment.atoms {
            let mut c = self.atoms[a.0].coordinates - origin;
            c.rotate(sine, cosine);
            fragment
                .coordinates
                .insert(atom_order_key(a, &self.atoms), c);
        }
        // Split borrows after finishing parent mutations; no vector/graph clone.
        for i in 0..self.fragments[f].children.len() {
            let child = self.fragments[f].children[i];
            let b = self.fragments[child]
                .bond_to_parent
                .expect("source child bond");
            let a = self.bonds[b.0].end;
            let mut c = self.atoms[a.0].coordinates - origin;
            c.rotate(sine, cosine);
            self.fragments[f]
                .coordinates
                .insert(atom_order_key(a, &self.atoms), c);
        }
    }
    pub fn set_fragment_coordinates(&mut self, f: FragmentIndex, position: Point, angle: f32) {
        // CoordGen❗✔️: void sketcherMinimizerFragment::setCoordinates(
        // CoordGen❗✔️:     const sketcherMinimizerPointF& position, float angle)
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     float sine = sin(angle);
        // CoordGen❗✔️:     float cosine = cos(angle);
        // CoordGen❗✔️:     assert(_coordinates.size() == m_atoms.size() + _children.size());
        // CoordGen❗✔️:     for (auto& atom : _coordinates) {
        // CoordGen❗✔️:         atom.first->setCoordinates(atom.second);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     for (auto dof : m_dofs) {
        // CoordGen❗✔️:         dof->apply();
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     for (auto& coords : _coordinates) {
        // CoordGen❗✔️:         sketcherMinimizerAtom* atom = coords.first;
        // CoordGen❗✔️:         sketcherMinimizerPointF initialCoordinates = atom->getCoordinates();
        // CoordGen❗✔️:         initialCoordinates.rotate(sine, cosine);
        // CoordGen❗✔️:         atom->setCoordinates(initialCoordinates + position);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior: source reset/apply-in-source-DOF-order/rotate/translate;
        // map iteration now uses actual stable Atom addresses as source keys.
        // Cost: same map passes, DOF applications and constant temporary points.
        let sine = (angle as f64).sin() as f32;
        let cosine = (angle as f64).cos() as f32;
        assert_eq!(
            self.fragments[f].coordinates.len(),
            self.fragments[f].atoms.len() + self.fragments[f].children.len()
        );
        for (key, &p) in &self.fragments[f].coordinates {
            let a = key.atom;
            self.atoms[a.0].set_coordinates(p);
        }
        for i in 0..self.fragments[f].dofs.len() {
            let d = self.fragments[f].dofs[i];
            self.apply_dof(d);
        }
        for key in self.fragments[f].coordinates.keys() {
            let a = key.atom;
            let mut p = self.atoms[a.0].coordinates;
            p.rotate(sine, cosine);
            self.atoms[a.0].set_coordinates(p + position);
        }
    }
}

pub(super) const REJECTED_SOLUTION_SCORE: f32 = 99_999_999.0;
#[derive(Debug)]
pub(super) struct DofSolutions {
    pub component: ComponentIndex,
    pub all_dofs: Vec<DofIndex>,
    solutions: BTreeMap<Vec<u16>, f32>,
}
impl DofSolutions {
    pub fn new(component: ComponentIndex, all_dofs: Vec<DofIndex>) -> Self {
        // CoordGen✔️✔️:     CoordgenDOFSolutions(const CoordgenMinimizer* minimizer,
        // CoordGen✔️✔️:                          sketcherMinimizerMolecule* molecule,
        // CoordGen✔️✔️:                          std::vector<CoordgenFragmentDOF*> allDofs)
        // CoordGen✔️✔️:         : m_minimizer(minimizer), m_molecule(molecule),
        // CoordGen✔️✔️:           m_allDofs(std::move(allDofs))
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:     }
        // Behavior/cost: source selected molecule and moved DOF vector, empty
        // score map. Borrowed minimizer behavior is supplied at score time.
        Self {
            component,
            all_dofs,
            solutions: BTreeMap::new(),
        }
    }
    pub fn find_best_solution(&self) -> (Vec<u16>, f32) {
        // CoordGen✔️✔️: std::pair<std::vector<short unsigned int>, float>
        // CoordGen✔️✔️: CoordgenDOFSolutions::findBestSolution() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     std::pair<std::vector<short unsigned int>, float> bestSolution =
        // CoordGen✔️✔️:         *m_solutions.begin();
        // CoordGen✔️✔️:     for (auto solution : m_solutions) {
        // CoordGen✔️✔️:         if (solution.second < bestSolution.second) {
        // CoordGen✔️✔️:             bestSolution = solution;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return bestSolution;
        // CoordGen✔️✔️: }
        // Behavior: initialize from first lexicographic state, strict-score
        // ties and NaN comparisons. Cost: same map traversal/output vector copy.
        let (state, score) = self
            .solutions
            .first_key_value()
            .expect("source nonempty scored solutions");
        let mut best = (state.clone(), *score);
        for (state, &score) in &self.solutions {
            if score < best.1 {
                best = (state.clone(), score);
            }
        }
        best
    }
    pub fn current_solution(&self, dofs: &DofArena) -> Vec<u16> {
        // CoordGen✔️✔️: std::vector<short unsigned int> CoordgenDOFSolutions::getCurrentSolution()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     std::vector<short unsigned int> solution;
        // CoordGen✔️✔️:     for (auto dof : m_allDofs) {
        // CoordGen✔️✔️:         solution.push_back(dof->getCurrentState());
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return solution;
        // CoordGen✔️✔️: }
        // Behavior/cost: exact source all-DOF order, one O(D) vector.
        let mut state = Vec::new();
        for &d in &self.all_dofs {
            state.push(dofs[d].current);
        }
        state
    }
    pub fn load_solution(&self, solution: &[u16], dofs: &mut DofArena) {
        // CoordGen✔️✔️: void CoordgenDOFSolutions::loadSolution(
        // CoordGen✔️✔️:     const std::vector<short unsigned int>& solution)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     assert(solution.size() == m_allDofs.size());
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < solution.size(); ++i) {
        // CoordGen✔️✔️:         m_allDofs.at(i)->setState(solution.at(i));
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: source length assertion and ordered direct state stores.
        assert_eq!(solution.len(), self.all_dofs.len());
        for i in 0..solution.len() {
            dofs[self.all_dofs[i]].current = solution[i];
        }
    }
    pub fn has_solution(&self, solution: &[u16]) -> bool {
        // CoordGen✔️✔️: bool CoordgenDOFSolutions::hasSolution(
        // CoordGen✔️✔️:     const std::vector<short unsigned int>& solution)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return m_solutions.find(solution) != m_solutions.end();
        // CoordGen✔️✔️: }
        // Behavior/cost: same ordered-map lookup, O(log scored states).
        self.solutions.contains_key(solution)
    }
    pub fn score_current_solution(
        &mut self,
        graph: &mut Graph,
        precision: f32,
        mut build_and_score: impl FnMut(&mut Graph, ComponentIndex) -> f32,
    ) -> f32 {
        // CoordGen✔️✔️: float CoordgenDOFSolutions::scoreCurrentSolution()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     std::vector<short unsigned int> solution;
        // CoordGen✔️✔️:     for (auto dof : m_allDofs) {
        // CoordGen✔️✔️:         solution.push_back(dof->getCurrentState());
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     //   for (auto dof : solution) cerr <<dof;
        // CoordGen✔️✔️:     //   cerr << endl;
        // CoordGen✔️✔️:     auto position = m_solutions.find(solution);
        // CoordGen✔️✔️:     if (position != m_solutions.end()) {
        // CoordGen✔️✔️:         return position->second;
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         if (m_solutions.size() >
        // CoordGen✔️✔️:             MAXIMUM_NUMBER_OF_SCORED_SOLUTIONS * m_minimizer->getPrecision()) {
        // CoordGen✔️✔️:             return REJECTED_SOLUTION_SCORE;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         m_minimizer->buildMoleculeFromFragments(m_molecule, false);
        // CoordGen✔️✔️:         float result = m_minimizer->scoreClashes(m_molecule, true);
        // CoordGen✔️✔️:         m_solutions[solution] = result;
        // CoordGen✔️✔️:         return result;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source cache-before-budget ordering, strict float cutoff,
        // and one source buildMoleculeFromFragments(false)+scoreClashes(true)
        // call on cache miss. The private monomorphized closure is bound by the
        // minimizer to those exact two methods; no alternate scorer is exported.
        // Cost: same state vector, ordered lookup/insertion, one miss evaluation.
        let solution = self.current_solution(&graph.dofs);
        if let Some(&score) = self.solutions.get(&solution) {
            return score;
        }
        if self.solutions.len() as f32 > 10_000.0_f32 * precision {
            return REJECTED_SOLUTION_SCORE;
        }
        let result = build_and_score(graph, self.component);
        self.solutions.insert(solution, result);
        result
    }
}

#[cfg(test)]
mod tests {
    use super::super::graph::Ring;
    use super::*;

    fn two_atoms() -> (Graph, FragmentIndex, AtomIndex, AtomIndex) {
        let mut graph = Graph::default();
        let c = graph.add_component();
        let a = graph.add_atom(c);
        let b = graph.add_atom(c);
        graph.add_bond(c, a, b);
        graph.update_component(c);
        let f = graph.add_fragment();
        graph.add_atom_to_fragment(f, a);
        graph.add_atom_to_fragment(f, b);
        graph.fragments[f].constrained_flip = Some(false);
        (graph, f, a, b)
    }

    #[test]
    fn source_default_dof_order_states_tiers_and_state_zero_chain_penalty() {
        let (mut g, f, _, _) = two_atoms();
        let dofs = g.fragments[f].dofs.clone();
        assert_eq!(dofs.len(), 3);
        assert_eq!(
            dofs.iter().map(|&d| g.dofs[d].tier()).collect::<Vec<_>>(),
            vec![0, 2, 3]
        );
        assert_eq!(
            dofs.iter()
                .map(|&d| g.dofs[d].number_of_states(&g.fragments))
                .collect::<Vec<_>>(),
            vec![1, 7, 1]
        );
        let parent = g.add_fragment();
        g.fragments[f].parent = Some(parent);
        g.fragments[f].is_chain = true;
        g.fragments[parent].is_chain = true;
        assert_eq!(g.dofs[dofs[0]].penalty(&g.fragments), 10.0);
        g.dofs[dofs[0]].current = 1;
        g.fragments[f].constrained_flip = Some(true);
        assert_eq!(g.dofs[dofs[0]].penalty(&g.fragments), 1010.0);
        g.dofs[dofs[0]].store_current_as_optimal();
        g.dofs[dofs[0]].current = 0;
        g.dofs[dofs[0]].set_to_optimal();
        assert_eq!(g.dofs[dofs[0]].current, 1);
        g.dofs[dofs[0]].change_state(&g.fragments);
        assert_eq!(g.dofs[dofs[0]].current, 0);
        g.dofs[dofs[1]].current = u16::MAX;
        g.dofs[dofs[1]].change_state(&g.fragments);
        assert_eq!(g.dofs[dofs[1]].current, 0);
    }

    #[test]
    fn source_fragment_storage_rounding_and_misnamed_heavy_counter() {
        let (mut g, f, a, b) = two_atoms();
        g.atoms[a.0].coordinates = Point::new(100.0, 50.0);
        g.atoms[b.0].coordinates = Point::new(150.0, 50.0);
        g.atoms[b.0].atomic_number = 1;
        g.atoms[a.0].implicit_hs = 3;
        g.atoms[b.0].implicit_hs = 0;
        assert_eq!(g.fragments[f].count_heavy_atoms(&g.atoms), 1);
        assert_eq!(g.fragments[f].total_weight(&g.atoms), 10);
        g.store_fragment_coordinates(f);
        assert_eq!(
            g.fragments[f].coordinates[&atom_order_key(a, &g.atoms)],
            Point::default()
        );
        assert_eq!(
            g.fragments[f].coordinates[&atom_order_key(b, &g.atoms)],
            Point::new(50.0, 0.0)
        );
        g.set_fragment_coordinates(f, Point::new(10.0, 20.0), 0.0);
        assert_eq!(g.atoms[a.0].coordinates, Point::new(10.0, 20.0));
        assert_eq!(g.atoms[b.0].coordinates, Point::new(60.0, 20.0));
        let flip = g.fragments[f].dofs[0];
        g.dofs[flip].current = 1;
        g.apply_dof(flip);
        assert_eq!(g.atoms[a.0].coordinates.y, -20.0);
        g.apply_dof(flip);
        assert_eq!(g.atoms[a.0].coordinates.y, 20.0);
        g.atoms[a.0].coordinates = Point::default();
        g.atoms[a.0].coordinates_set = false;
        let change = g.fragments[f].dofs[1];
        g.dofs[change].current = 1;
        g.apply_dof(change);
        assert_eq!(
            g.atoms[a.0].coordinates.x.to_bits(),
            (50.0_f32 * (1.6_f32 - 1.0)).to_bits()
        );
        assert!(!g.atoms[a.0].coordinates_set);
    }

    #[test]
    fn source_atom_scaling_inversion_and_ring_flip_registration() {
        let (mut g, f, a, b) = two_atoms();
        g.atoms[a.0].coordinates = Point::default();
        g.atoms[b.0].coordinates = Point::new(50.0, 0.0);
        let scale = g.new_scale_atoms_dof(a);
        g.add_atom_to_dof(scale, b);
        g.add_dof_to_fragment(f, scale);
        g.dofs[scale].current = 1;
        g.apply_dof(scale);
        assert_eq!(g.atoms[b.0].coordinates, Point::new(20.0, 0.0));
        assert_eq!(g.dofs[scale].penalty(&g.fragments), 50.0);
        let invert = g.new_invert_bond_dof(a, b);
        g.add_dof_to_fragment(f, invert);
        g.dofs[invert].current = 1;
        g.apply_dof(invert);
        assert_eq!(g.atoms[b.0].coordinates, Point::new(-20.0, 0.0));
        assert_eq!(g.fragments[f].dofs_for_atom[&b], vec![scale, invert]);
        g.atoms[b.0].coordinates = Point::new(50.0, 0.0);
        let c = g.atoms[a.0].component.unwrap();
        let top = g.add_atom(c);
        g.add_atom_to_fragment(f, top);
        g.atoms[top.0].coordinates = Point::new(25.0, 50.0);
        let ring = g.rings.insert(Ring {
            atoms: vec![a, b, top],
            ..Ring::default()
        });
        let flip = g.new_flip_ring_dof(ring, &[a, b]);
        g.add_dof_to_fragment(f, flip);
        g.dofs[flip].current = 1;
        g.apply_dof(flip);
        assert_eq!(g.atoms[top.0].coordinates, Point::new(25.0, -50.0));
        assert_eq!(g.dofs[flip].penalty(&g.fragments), 200.0);
    }

    #[test]
    fn source_solution_cache_budget_precedence_and_lexicographic_score_ties() {
        let (mut g, f, _, _) = two_atoms();
        let d = g.fragments[f].dofs[1];
        let c = g.atoms[0].component.unwrap();
        let mut solutions = DofSolutions::new(c, vec![d]);
        let mut calls = 0;
        let first = solutions.score_current_solution(&mut g, 0.0, |_, _| {
            calls += 1;
            4.0
        });
        assert_eq!(first, 4.0);
        assert_eq!(calls, 1);
        assert_eq!(
            solutions.score_current_solution(&mut g, -1.0, |_, _| panic!(
                "cached source state must return before cutoff"
            )),
            4.0
        );
        solutions.load_solution(&[1], &mut g.dofs);
        assert_eq!(solutions.current_solution(&g.dofs), vec![1]);
        assert_eq!(
            solutions.score_current_solution(&mut g, 0.0, |_, _| panic!(
                "source budget rejection must not score"
            )),
            REJECTED_SOLUTION_SCORE
        );
        assert!(!solutions.has_solution(&[1]));
        assert_eq!(
            solutions.score_current_solution(&mut g, f32::NAN, |_, _| {
                calls += 1;
                4.0
            }),
            4.0
        );
        assert_eq!(calls, 2);
        assert_eq!(solutions.find_best_solution(), (vec![0], 4.0));
        let mut nan_first = DofSolutions::new(c, vec![d]);
        g.dofs[d].current = 0;
        nan_first.score_current_solution(&mut g, 1.0, |_, _| f32::NAN);
        g.dofs[d].current = 1;
        nan_first.score_current_solution(&mut g, 1.0, |_, _| -100.0);
        let (best, score) = nan_first.find_best_solution();
        assert_eq!(best, vec![0]);
        assert!(score.is_nan());
    }
}
