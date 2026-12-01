//! Source-shaped detached working graph. Stable typed indices replace pointers;
//! explicit per-component vectors retain source traversal order.

use super::maths::{EPSILON, MACROCYCLE, Point};
use std::collections::VecDeque;
use std::ops::{Index, IndexMut};

macro_rules! index_type {
    ($($name:ident),*) => { $(#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub(super) struct $name(pub usize);)* };
}
index_type!(
    AtomIndex,
    BondIndex,
    ComponentIndex,
    FragmentIndex,
    DofIndex
);

/// The upstream Atom* key: real stable object address, typed access payload.
/// Keys live only inside their owning working Graph; no atom is removed from
/// that graph before its maps/sets finish using the key. The address is never
/// dereferenced or synthesized from an index.
#[derive(Debug, Clone, Copy)]
pub(super) struct AtomOrderKey {
    address: usize,
    pub atom: AtomIndex,
}
impl PartialEq for AtomOrderKey {
    fn eq(&self, rhs: &Self) -> bool {
        self.address == rhs.address
    }
}
impl Eq for AtomOrderKey {}
impl PartialOrd for AtomOrderKey {
    fn partial_cmp(&self, rhs: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(rhs))
    }
}
impl Ord for AtomOrderKey {
    fn cmp(&self, rhs: &Self) -> std::cmp::Ordering {
        self.address.cmp(&rhs.address)
    }
}
pub(super) fn atom_address(atom: AtomIndex, atoms: &[Box<Atom>]) -> usize {
    atoms[atom.0].as_ref() as *const Atom as usize
}
pub(super) fn atom_order_key(atom: AtomIndex, atoms: &[Box<Atom>]) -> AtomOrderKey {
    AtomOrderKey {
        address: atom_address(atom, atoms),
        atom,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(super) struct RingIndex(pub usize, u64);

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(super) enum Chirality {
    Clockwise,
    CounterClockwise,
    #[default]
    Unspecified,
}
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct ChiralityInfo {
    pub looking_from: Option<AtomIndex>,
    pub atom1: Option<AtomIndex>,
    pub atom2: Option<AtomIndex>,
    pub direction: Chirality,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(super) enum BondStereo {
    Cis,
    Trans,
    #[default]
    Unspecified,
}
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct BondStereoInfo {
    pub atom1: Option<AtomIndex>,
    pub atom2: Option<AtomIndex>,
    pub stereo: BondStereo,
}

#[derive(Debug)]
pub(super) struct Atom {
    pub cross_layout: bool,
    pub fixed: bool,
    pub constrained: bool,
    pub rigid: bool,
    pub shared_and_inner: bool,
    pub hidden: bool,
    pub atomic_number: i32,
    pub charge: i32,
    pub valence: i32,
    pub general_n: i32,
    pub general_n2: i32,
    pub chm_n: i32,
    pub general_visited: bool,
    pub general_visited2: bool,
    pub clockwise_invert: bool,
    pub ignore_ring_chirality: bool,
    pub rs_priorities: Vec<i32>,
    pub implicit_hs: i32,
    pub component: Option<ComponentIndex>,
    pub fragment: Option<FragmentIndex>,
    pub neighbors: Vec<AtomIndex>,
    pub bonds: Vec<BondIndex>,
    pub rings: Vec<RingIndex>,
    pub pseudo_z: f32,
    pub xyz: [f32; 3],
    pub is_clashing: bool,
    pub is_water_map: bool,
    pub pocket_distance: f32,
    pub needs_clash_check: bool,
    pub is_ligand: bool,
    pub visited: bool,
    pub coordinates_set: bool,
    pub is_r: bool,
    pub has_stereochemistry_set: bool,
    pub is_stereogenic: bool,
    pub has_ring_chirality: bool,
    pub coordinates: Point,
    pub template_coordinates: Point,
    pub force: Point,
    pub chirality: ChiralityInfo,
}
impl Default for Atom {
    fn default() -> Self {
        // CoordGen✔️✔️: sketcherMinimizerAtom::sketcherMinimizerAtom()
        // CoordGen✔️✔️:     : crossLayout(false), fixed(false), constrained(false), rigid(false),
        // CoordGen✔️✔️:       isSharedAndInner(false), atomicNumber(6), charge(0), _valence(-10),
        // CoordGen✔️✔️:       _generalUseN(-1), _generalUseN2(-1), m_chmN(-1),
        // CoordGen✔️✔️:       _generalUseVisited(false), _generalUseVisited2(false), fragment(nullptr),
        // CoordGen✔️✔️:       needsCheckForClashes(false), visited(false), coordinatesSet(false),
        // CoordGen✔️✔️:       isR(true), hasStereochemistrySet(false), _hasRingChirality(false)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     hidden = false;
        // CoordGen✔️✔️:     m_pseudoZ = 0.f;
        // CoordGen✔️✔️:     m_pocketDistance = 0.f;
        // CoordGen✔️✔️:     m_x3D = INVALID_COORDINATES;
        // CoordGen✔️✔️:     m_y3D = INVALID_COORDINATES;
        // CoordGen✔️✔️:     m_z3D = INVALID_COORDINATES;
        // CoordGen✔️✔️:     m_isClashing = false;
        // CoordGen✔️✔️:     m_isLigand = false;
        // CoordGen✔️✔️:     m_isWaterMap = false;
        // CoordGen✔️✔️:     m_clockwiseInvert = false;
        // CoordGen✔️✔️:     m_isStereogenic = false;
        // CoordGen✔️✔️:     m_ignoreRingChirality = false;
        // CoordGen✔️✔️: }
        // Behavior: source constructor/default-member values; residue subclasses
        // cannot be constructed by the RDKit adapter. An unattached component
        // is represented by None until addNewAtom assigns its owner.
        // Cost: fixed fields and initially empty vectors, like the source.
        Self {
            cross_layout: false,
            fixed: false,
            constrained: false,
            rigid: false,
            shared_and_inner: false,
            hidden: false,
            atomic_number: 6,
            charge: 0,
            valence: -10,
            general_n: -1,
            general_n2: -1,
            chm_n: -1,
            general_visited: false,
            general_visited2: false,
            clockwise_invert: false,
            ignore_ring_chirality: false,
            rs_priorities: Vec::new(),
            implicit_hs: -1,
            component: None,
            fragment: None,
            neighbors: Vec::new(),
            bonds: Vec::new(),
            rings: Vec::new(),
            pseudo_z: 0.0,
            xyz: [10_000_001.0; 3],
            is_clashing: false,
            is_water_map: false,
            pocket_distance: 0.0,
            needs_clash_check: false,
            is_ligand: false,
            visited: false,
            coordinates_set: false,
            is_r: true,
            has_stereochemistry_set: false,
            is_stereogenic: false,
            has_ring_chirality: false,
            coordinates: Point::default(),
            template_coordinates: Point::default(),
            force: Point::default(),
            chirality: ChiralityInfo::default(),
        }
    }
}

#[derive(Debug)]
pub(super) struct Bond {
    pub start: AtomIndex,
    pub end: AtomIndex,
    pub order: i32,
    pub skip: bool,
    pub ze_active: bool,
    pub is_z: bool,
    pub chm_n: i32,
    pub stereo: BondStereoInfo,
    pub is_wedge: bool,
    pub is_reversed: bool,
    pub stereochemistry_display: bool,
    pub sssr_visited: bool,
    pub sssr_parent_at_start: bool,
    pub ignore_ze: bool,
    pub sssr_parent: Option<BondIndex>,
    pub crossing_penalty_multiplier: f32,
    pub rings: Vec<RingIndex>,
}
impl Bond {
    fn new(start: AtomIndex, end: AtomIndex) -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerBond() : rings() {}
        // CoordGen✔️✔️:     sketcherMinimizerBond(sketcherMinimizerAtom* at1,
        // CoordGen✔️✔️:                           sketcherMinimizerAtom* at2)
        // CoordGen✔️✔️:         : sketcherMinimizerBond()
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         startAtom = at1;
        // CoordGen✔️✔️:         endAtom = at2;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     sketcherMinimizerBondStereoInfo m_stereo;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     bool isWedge{false};
        // CoordGen✔️✔️:     bool isReversed{false};
        // CoordGen✔️✔️:     bool hasStereochemistryDisplay{false};
        // CoordGen✔️✔️:     bool _SSSRVisited{false};
        // CoordGen✔️✔️:     bool _SSSRParentAtStart{true};
        // CoordGen✔️✔️:     bool m_ignoreZE{false};
        // CoordGen✔️✔️:     sketcherMinimizerBond* _SSSRParent{nullptr};
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     /*this modifies the penalty for crossing this bond. scores < 1 indicate bonds that can be crossed without compromising aesthetics too much (e.g. residue interactions) */
        // CoordGen✔️✔️:     float crossingBondPenaltyMultiplier{1.f};
        // CoordGen✔️✔️:     std::vector<sketcherMinimizerRing*> rings;
        // CoordGen✔️✔️: };
        // CoordGen✔️✔️:
        // CoordGen✔️✔️: #endif // sketcherMINIMIZERBOND_H
        // Behavior: source base bond fields and endpoint constructor. Base bond
        // isResidueInteraction is always false for adapter-created objects.
        // Cost: fixed scalar state and one empty vector; no graph cloning.
        Self {
            start,
            end,
            order: 1,
            skip: false,
            ze_active: false,
            is_z: false,
            chm_n: -1,
            stereo: BondStereoInfo::default(),
            is_wedge: false,
            is_reversed: false,
            stereochemistry_display: false,
            sssr_visited: false,
            sssr_parent_at_start: true,
            ignore_ze: false,
            sssr_parent: None,
            crossing_penalty_multiplier: 1.0,
            rings: Vec::new(),
        }
    }
}

#[derive(Debug)]
pub(super) struct Ring {
    pub fused_with: Vec<RingIndex>,
    pub fusion_atoms: Vec<Vec<AtomIndex>>,
    pub fusion_bonds: Vec<BondIndex>,
    pub visited: bool,
    pub coordinates_generated: bool,
    pub side: bool,
    pub atoms: Vec<AtomIndex>,
    pub bonds: Vec<BondIndex>,
}
impl Default for Ring {
    fn default() -> Self {
        // CoordGen✔️✔️: sketcherMinimizerRing::sketcherMinimizerRing()
        // CoordGen✔️✔️:     : visited(false), coordinatesGenerated(false)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     //    assert (0);
        // CoordGen✔️✔️:     side = false;
        // CoordGen✔️✔️: }
        // Behavior: source flags/default-constructed vectors; cost is constant.
        Self {
            fused_with: Vec::new(),
            fusion_atoms: Vec::new(),
            fusion_bonds: Vec::new(),
            visited: false,
            coordinates_generated: false,
            side: false,
            atoms: Vec::new(),
            bonds: Vec::new(),
        }
    }
}

// Rings are replaced during forceUpdateStruct, unlike atoms/bonds. Reuse vacant
// slots so repeated local rebuilds retain O(maximum live rings) storage. Source
// iteration always follows explicit vectors, never slot/free-list order.
#[derive(Debug, Default)]
pub(super) struct RingArena {
    slots: Vec<Option<Ring>>,
    generations: Vec<u64>,
    free: Vec<usize>,
}
impl RingArena {
    pub fn insert(&mut self, ring: Ring) -> RingIndex {
        if let Some(slot) = self.free.pop() {
            self.slots[slot] = Some(ring);
            RingIndex(slot, self.generations[slot])
        } else {
            let slot = self.slots.len();
            self.slots.push(Some(ring));
            self.generations.push(0);
            RingIndex(slot, 0)
        }
    }
    pub fn remove(&mut self, index: RingIndex) {
        assert_eq!(
            self.generations[index.0], index.1,
            "source deleted ring identity remains unresolved"
        );
        let removed = self.slots[index.0].take();
        assert!(removed.is_some(), "ring removed twice");
        self.generations[index.0] = self.generations[index.0]
            .checked_add(1)
            .expect("ring generation capacity");
        self.free.push(index.0);
    }
}
impl Index<RingIndex> for RingArena {
    type Output = Ring;
    fn index(&self, index: RingIndex) -> &Ring {
        assert_eq!(
            self.generations[index.0], index.1,
            "source deleted ring identity remains unresolved"
        );
        self.slots[index.0].as_ref().expect("live source ring")
    }
}
impl IndexMut<RingIndex> for RingArena {
    fn index_mut(&mut self, index: RingIndex) -> &mut Ring {
        assert_eq!(
            self.generations[index.0], index.1,
            "source deleted ring identity remains unresolved"
        );
        self.slots[index.0].as_mut().expect("live source ring")
    }
}

#[derive(Debug)]
pub(super) struct Component {
    pub atoms: Vec<AtomIndex>,
    pub bonds: Vec<BondIndex>,
    pub rings: Vec<RingIndex>,
    pub proximity_relations: Vec<BondIndex>,
    pub fragments: Vec<FragmentIndex>,
    pub fixed: bool,
    pub has_fixed_fragments: bool,
    pub has_constrained_fragments: bool,
    pub align_non_ring_atoms: bool,
    pub align_whole_molecule: bool,
    pub placed: bool,
    pub main_fragment: Option<FragmentIndex>,
    pub require_minimization: bool,
}
impl Default for Component {
    fn default() -> Self {
        // CoordGen✔️✔️: sketcherMinimizerMolecule::sketcherMinimizerMolecule()
        // CoordGen✔️✔️:     : fixed(false),
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:       hasFixedFragments(false), hasConstrainedFragments(false),
        // CoordGen✔️✔️:       needToAlignNonRingAtoms(false), needToAlignWholeMolecule(false),
        // CoordGen✔️✔️:       isPlaced(false), m_mainFragment(nullptr), m_requireMinimization(false){};
        // Behavior: source constructor flags and empty vectors. Source pointer
        // ownership is scoped to the working graph arenas. Cost is constant.
        Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
            rings: Vec::new(),
            proximity_relations: Vec::new(),
            fragments: Vec::new(),
            fixed: false,
            has_fixed_fragments: false,
            has_constrained_fragments: false,
            align_non_ring_atoms: false,
            align_whole_molecule: false,
            placed: false,
            main_fragment: None,
            require_minimization: false,
        }
    }
}

#[derive(Debug, Default)]
pub(super) struct Graph {
    pub atoms: Vec<Box<Atom>>,
    pub bonds: Vec<Bond>,
    pub rings: RingArena,
    pub components: Vec<Component>,
    pub fragments: super::fragment::FragmentArena,
    pub dofs: super::fragment::DofArena,
}
impl Graph {
    pub fn add_component(&mut self) -> ComponentIndex {
        let index = ComponentIndex(self.components.len());
        self.components.push(Component::default());
        index
    }
    pub fn add_atom(&mut self, component: ComponentIndex) -> AtomIndex {
        // CoordGen✔️✔️: sketcherMinimizerAtom* sketcherMinimizerMolecule::addNewAtom()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     auto atom = new sketcherMinimizerAtom();
        // CoordGen✔️✔️:     _atoms.push_back(atom);
        // CoordGen✔️✔️:     atom->molecule = this;
        // CoordGen✔️✔️:     return atom;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️:
        // Behavior: same owner assignment and append order, with stable typed
        // handles for access and one stable Box allocation per source new.
        // Address keys use this real object; vector growth moves only Boxes.
        // Cost: source individual object allocation plus amortized pointer append.
        let index = AtomIndex(self.atoms.len());
        self.atoms.push(Box::new(Atom {
            component: Some(component),
            ..Atom::default()
        }));
        self.components[component.0].atoms.push(index);
        index
    }
    pub fn add_bond(
        &mut self,
        component: ComponentIndex,
        start: AtomIndex,
        end: AtomIndex,
    ) -> BondIndex {
        // CoordGen✔️✔️: sketcherMinimizerBond*
        // CoordGen✔️✔️: sketcherMinimizerMolecule::addNewBond(sketcherMinimizerAtom* at1,
        // CoordGen✔️✔️:                                       sketcherMinimizerAtom* at2)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     auto bond = new sketcherMinimizerBond(at1, at2);
        // CoordGen✔️✔️:     _bonds.push_back(bond);
        // CoordGen✔️✔️:     return bond;
        // CoordGen✔️✔️: }
        // Behavior: source endpoint order and component append. Cost:
        // amortized constant append to dense arenas/source-order vectors.
        let index = BondIndex(self.bonds.len());
        self.bonds.push(Bond::new(start, end));
        self.components[component.0].bonds.push(index);
        index
    }
    pub fn update_component(&mut self, component: ComponentIndex) {
        let c = &mut self.components[component.0];
        force_update_struct(
            &mut self.atoms,
            &mut self.bonds,
            &mut self.rings,
            &c.atoms,
            &c.bonds,
            &mut c.rings,
        );
    }
}

impl Component {
    pub fn total_charge(&self, atoms: &[Box<Atom>]) -> i32 {
        // CoordGen✔️✔️: int sketcherMinimizerMolecule::totalCharge()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int charge = 0;
        // CoordGen✔️✔️:     for (auto& _atom : _atoms) {
        // CoordGen❗✔️:         charge += _atom->charge;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return charge;
        // CoordGen✔️✔️: }
        // Behavior: source integer accumulation in atom vector order. Cost:
        // O(A), no allocation. Explicit wrapping avoids debug-only behavior;
        // source signed-overflow domain remains undefined, not proved portable.
        let mut charge = 0_i32;
        for &a in &self.atoms {
            charge = charge.wrapping_add(atoms[a.0].charge);
        }
        charge
    }
    pub fn bounding_box(&self, atoms: &[Box<Atom>]) -> (Point, Point) {
        // CoordGen✔️✔️: void sketcherMinimizerMolecule::boundingBox(sketcherMinimizerPointF& min,
        // CoordGen✔️✔️:                                             sketcherMinimizerPointF& max)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     min.setX(0.f);
        // CoordGen✔️✔️:     min.setY(0.f);
        // CoordGen✔️✔️:     max.setX(0.f);
        // CoordGen✔️✔️:     max.setY(0.f);
        // CoordGen✔️✔️:     if (!_atoms.empty()) {
        // CoordGen✔️✔️:         min = _atoms[0]->coordinates;
        // CoordGen✔️✔️:         max = _atoms[0]->coordinates;
        // CoordGen✔️✔️:         for (auto a : _atoms) {
        // CoordGen✔️✔️:             if (a->coordinates.x() < min.x()) {
        // CoordGen✔️✔️:                 min.setX(a->coordinates.x());
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (a->coordinates.y() < min.y()) {
        // CoordGen✔️✔️:                 min.setY(a->coordinates.y());
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (a->coordinates.x() > max.x()) {
        // CoordGen✔️✔️:                 max.setX(a->coordinates.x());
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (a->coordinates.y() > max.y()) {
        // CoordGen✔️✔️:                 max.setY(a->coordinates.y());
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source first-atom seed and strict coordinate comparisons
        // (including NaNs); no min/max replacement. Cost: O(A), no allocation.
        let mut min = Point::default();
        let mut max = Point::default();
        if let Some(&first) = self.atoms.first() {
            min = atoms[first.0].coordinates;
            max = min;
            for &a in &self.atoms {
                let p = atoms[a.0].coordinates;
                if p.x < min.x {
                    min.x = p.x;
                }
                if p.y < min.y {
                    min.y = p.y;
                }
                if p.x > max.x {
                    max.x = p.x;
                }
                if p.y > max.y {
                    max.y = p.y;
                }
            }
        }
        (min, max)
    }
    pub fn require_minimization(&mut self) {
        // CoordGen✔️✔️: void sketcherMinimizerMolecule::requireMinimization()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_requireMinimization = true;
        // CoordGen✔️✔️: }
        // Behavior/cost: same constant-time flag assignment.
        self.require_minimization = true;
    }
    pub fn minimization_is_required(&self) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerMolecule::minimizationIsRequired()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return m_requireMinimization;
        // CoordGen✔️✔️: }
        // Behavior/cost: same constant-time flag read.
        self.require_minimization
    }
    pub fn center(&self, atoms: &[Box<Atom>]) -> Point {
        // CoordGen✔️✔️: sketcherMinimizerPointF sketcherMinimizerMolecule::center()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (_atoms.empty()) {
        // CoordGen✔️✔️:         return sketcherMinimizerPointF(0.f, 0.f);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     sketcherMinimizerPointF c(.0f, .0f);
        // CoordGen✔️✔️:     for (auto& _atom : _atoms) {
        // CoordGen✔️✔️:         c += _atom->coordinates;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return c / _atoms.size();
        // CoordGen✔️✔️: }
        // Behavior: source empty result, sequential f32 addition and scalar
        // narrowing of size_t divisor. Cost: O(A), no allocation.
        if self.atoms.is_empty() {
            return Point::default();
        }
        let mut center = Point::default();
        for &a in &self.atoms {
            center += atoms[a.0].coordinates;
        }
        center / self.atoms.len()
    }
}

pub(super) fn expected_valence(atomic_number: u32) -> u32 {
    // CoordGen✔️✔️: unsigned int
    // CoordGen✔️✔️: sketcherMinimizerAtom::expectedValence(unsigned int atomicNumber) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     switch (atomicNumber) {
    // CoordGen✔️✔️:     case 1:
    // CoordGen✔️✔️:         return 1;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 5:
    // CoordGen✔️✔️:         return 3;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 6:
    // CoordGen✔️✔️:         return 4;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 7:
    // CoordGen✔️✔️:         return 3;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 8:
    // CoordGen✔️✔️:         return 2;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 9:
    // CoordGen✔️✔️:         return 1;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 14:
    // CoordGen✔️✔️:         return 4;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 15:
    // CoordGen✔️✔️:         return 3;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 16:
    // CoordGen✔️✔️:         return 2;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 17:
    // CoordGen✔️✔️:         return 1;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 34:
    // CoordGen✔️✔️:         return 2;
    // CoordGen✔️✔️:     case 35:
    // CoordGen✔️✔️:         return 1;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     case 53:
    // CoordGen✔️✔️:         return 1;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     default:
    // CoordGen✔️✔️:         return 4;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return 4;
    // CoordGen✔️✔️: }
    // Behavior: source switch including default four. Cost: fixed switch.
    match atomic_number {
        1 | 9 | 17 | 35 | 53 => 1,
        5 | 7 | 15 => 3,
        6 | 14 => 4,
        8 | 16 | 34 => 2,
        _ => 4,
    }
}

pub(super) fn find_hs_number(atom: AtomIndex, atoms: &[Box<Atom>], bonds: &[Bond]) -> i32 {
    // CoordGen✔️✔️: int sketcherMinimizerAtom::findHsNumber() const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     int valence = _valence;
    // CoordGen✔️✔️:     if (valence == -10) {
    // CoordGen✔️✔️:         valence = expectedValence(atomicNumber); // valence is not yet set
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     int nBondOrders = 0;
    // CoordGen✔️✔️:     for (auto bond : bonds) {
    // CoordGen✔️✔️:         nBondOrders += bond->bondOrder;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 16) { // sulfite & sulfate
    // CoordGen✔️✔️:         int nOs = 0;
    // CoordGen✔️✔️:         for (size_t i = 0; i < neighbors.size(); ++i) {
    // CoordGen✔️✔️:             if (neighbors[i]->atomicNumber == 8 && bonds[i]->bondOrder == 2) {
    // CoordGen✔️✔️:                 ++nOs;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if ((nOs) < 3) {
    // CoordGen✔️✔️:             valence += nOs * 2;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 15) { // P
    // CoordGen✔️✔️:         int nOs = 0;
    // CoordGen✔️✔️:         for (size_t i = 0; i < neighbors.size(); ++i) {
    // CoordGen✔️✔️:             if (neighbors[i]->atomicNumber == 8 && bonds[i]->bondOrder == 2) {
    // CoordGen✔️✔️:                 ++nOs;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (nOs < 2) {
    // CoordGen✔️✔️:             valence += nOs * 2;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     int out = valence - nBondOrders + charge;
    // CoordGen✔️✔️:     if (out < 0) {
    // CoordGen✔️✔️:         out = 0;
    // CoordGen✔️✔️:     } else if (out > 4) {
    // CoordGen✔️✔️:         out = 4;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior: source sentinel/oxygen exceptions/charge/clamping; no use of
    // CK valence algorithms. Cost: same O(degree) passes, no allocation.
    let a = &atoms[atom.0];
    let mut valence = a.valence;
    if valence == -10 {
        valence = expected_valence(a.atomic_number as u32) as i32;
    }
    let mut n_bond_orders = 0_i32;
    for &b in &a.bonds {
        n_bond_orders = n_bond_orders.wrapping_add(bonds[b.0].order);
    }
    if a.atomic_number == 16 {
        let mut n_os = 0;
        for i in 0..a.neighbors.len() {
            if atoms[a.neighbors[i].0].atomic_number == 8 && bonds[a.bonds[i].0].order == 2 {
                n_os += 1;
            }
        }
        if n_os < 3 {
            valence += n_os * 2;
        }
    }
    if a.atomic_number == 15 {
        let mut n_os = 0;
        for i in 0..a.neighbors.len() {
            if atoms[a.neighbors[i].0].atomic_number == 8 && bonds[a.bonds[i].0].order == 2 {
                n_os += 1;
            }
        }
        if n_os < 2 {
            valence += n_os * 2;
        }
    }
    let out = valence.wrapping_sub(n_bond_orders).wrapping_add(a.charge);
    if out < 0 {
        0
    } else if out > 4 {
        4
    } else {
        out
    }
}

pub(super) fn assign_bonds_and_neighbors(
    atoms: &mut [Box<Atom>],
    bonds: &mut [Bond],
    atom_order: &[AtomIndex],
    bond_order: &[BondIndex],
) {
    // CoordGen✔️✔️: void sketcherMinimizerMolecule::assignBondsAndNeighbors(
    // CoordGen✔️✔️:     std::vector<sketcherMinimizerAtom*>& atoms,
    // CoordGen✔️✔️:     std::vector<sketcherMinimizerBond*>& bonds)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (auto atom : atoms) {
    // CoordGen✔️✔️:         atom->bonds.clear();
    // CoordGen✔️✔️:         atom->neighbors.clear();
    // CoordGen✔️✔️:         atom->residueInteractionPartners.clear();
    // CoordGen✔️✔️:         atom->residueInteractions.clear();
    // CoordGen✔️✔️:         atom->rings.clear();
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (auto bond : bonds) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         bond->rings.clear();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         if (!bond->isResidueInteraction()) {
    // CoordGen✔️✔️:             //    bond->_rings.clear ();
    // CoordGen✔️✔️:             bond->startAtom->bonds.push_back(bond);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             bond->endAtom->neighbors.push_back(bond->startAtom);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             bond->endAtom->bonds.push_back(bond);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             bond->startAtom->neighbors.push_back(bond->endAtom);
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             bond->startAtom->residueInteractions.push_back(bond);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             bond->endAtom->residueInteractionPartners.push_back(
    // CoordGen✔️✔️:                 bond->startAtom);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             bond->endAtom->residueInteractions.push_back(bond);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             bond->startAtom->residueInteractionPartners.push_back(
    // CoordGen✔️✔️:                 bond->endAtom);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (auto& atom : atoms) {
    // CoordGen✔️✔️:         if (atom->_implicitHs == -1) {
    // CoordGen✔️✔️:             atom->_implicitHs = atom->findHsNumber();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: adapter creates only base non-residue bonds. Keep endpoint
    // push order (including self-bond duplication) and cached-H sentinel.
    // Cost: same adjacency clears/appends and degree scans; O(A+B).
    for &a in atom_order {
        atoms[a.0].bonds.clear();
        atoms[a.0].neighbors.clear();
        atoms[a.0].rings.clear();
    }
    for &b in bond_order {
        let bond = &mut bonds[b.0];
        bond.rings.clear();
        let start = bond.start;
        let end = bond.end;
        atoms[start.0].bonds.push(b);
        atoms[end.0].neighbors.push(start);
        atoms[end.0].bonds.push(b);
        atoms[start.0].neighbors.push(end);
    }
    for &a in atom_order {
        if atoms[a.0].implicit_hs == -1 {
            let hs = find_hs_number(a, atoms, bonds);
            atoms[a.0].implicit_hs = hs;
        }
    }
}

pub(super) fn force_update_struct(
    atoms: &mut [Box<Atom>],
    bonds: &mut [Bond],
    arena: &mut RingArena,
    atom_order: &[AtomIndex],
    bond_order: &[BondIndex],
    ring_order: &mut Vec<RingIndex>,
) {
    // CoordGen✔️✔️: void sketcherMinimizerMolecule::forceUpdateStruct(
    // CoordGen✔️✔️:     std::vector<sketcherMinimizerAtom*>& atoms,
    // CoordGen✔️✔️:     std::vector<sketcherMinimizerBond*>& bonds,
    // CoordGen✔️✔️:     std::vector<sketcherMinimizerRing*>& rings)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     sketcherMinimizerMolecule::assignBondsAndNeighbors(atoms, bonds);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     findRings(bonds, rings);
    // CoordGen✔️✔️:     for (auto& bond : bonds) {
    // CoordGen✔️✔️:         for (unsigned int j = 0; j < bond->rings.size(); j++) {
    // CoordGen✔️✔️:             sketcherMinimizerRing* ring = bond->rings[j];
    // CoordGen✔️✔️:             bool found = false;
    // CoordGen✔️✔️:             for (auto& k : bond->startAtom->rings) {
    // CoordGen✔️✔️:                 if (k == ring) {
    // CoordGen✔️✔️:                     found = true;
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!found) {
    // CoordGen✔️✔️:                 bond->startAtom->rings.push_back(ring);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             found = false;
    // CoordGen✔️✔️:             for (auto& k : bond->endAtom->rings) {
    // CoordGen✔️✔️:                 if (k == ring) {
    // CoordGen✔️✔️:                     found = true;
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!found) {
    // CoordGen✔️✔️:                 bond->endAtom->rings.push_back(ring);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (auto& atom : atoms) {
    // CoordGen✔️✔️:         for (unsigned int j = 0; j < atom->rings.size(); j++) {
    // CoordGen✔️✔️:             atom->rings[j]->_atoms.push_back(atom);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: preserve bond-first ring membership and atom-order ring rows.
    // Cost: same nested membership scans; only index copies, no graph clone.
    assign_bonds_and_neighbors(atoms, bonds, atom_order, bond_order);
    find_rings(atoms, bonds, arena, bond_order, ring_order);
    for &b in bond_order {
        let bond = &bonds[b.0];
        for &r in &bond.rings {
            if !atoms[bond.start.0].rings.contains(&r) {
                atoms[bond.start.0].rings.push(r);
            }
            if !atoms[bond.end.0].rings.contains(&r) {
                atoms[bond.end.0].rings.push(r);
            }
        }
    }
    for &a in atom_order {
        for &r in &atoms[a.0].rings {
            arena[r].atoms.push(a);
        }
    }
}

pub(super) fn close_ring(bonds: &[Bond], bond: BondIndex) -> Ring {
    // CoordGen✔️✔️: sketcherMinimizerRing*
    // CoordGen✔️✔️: sketcherMinimizerMolecule::closeRing(sketcherMinimizerBond* bond)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     auto* ring = new sketcherMinimizerRing();
    // CoordGen✔️✔️:     sketcherMinimizerBond* lastBond = bond;
    // CoordGen✔️✔️:     while (lastBond) {
    // CoordGen✔️✔️:         ring->_bonds.push_back(lastBond);
    // CoordGen✔️✔️:         lastBond = lastBond->_SSSRParent;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return ring;
    // CoordGen✔️✔️: }
    // Behavior: parent chain order is retained exactly. Cost: O(ring length)
    // and one growing bond vector, as source; allocation goes to typed arena.
    let mut ring = Ring::default();
    let mut last = Some(bond);
    while let Some(b) = last {
        ring.bonds.push(b);
        last = bonds[b.0].sssr_parent;
    }
    ring
}

pub(super) fn add_ring(arena: &mut RingArena, ring: Ring, ring_order: &mut Vec<RingIndex>) {
    // CoordGen✔️✔️: void sketcherMinimizerMolecule::addRing(
    // CoordGen✔️✔️:     sketcherMinimizerRing* ring, std::vector<sketcherMinimizerRing*>& rings)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     bool found = false;
    // CoordGen✔️✔️:     for (auto& i : rings) {
    // CoordGen✔️✔️:         if (i->sameAs(ring)) {
    // CoordGen✔️✔️:             found = true;
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (!found) {
    // CoordGen✔️✔️:         rings.push_back(ring);
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         delete ring;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: first equal bond-set candidate wins, original order retained.
    // Cost: source linear candidate/ring equality scans. Duplicate temporary
    // vector is dropped instead of allocating/deleting a pointer-owned ring.
    let mut found = false;
    for &r in ring_order.iter() {
        if arena[r].same_as(&ring) {
            found = true;
            break;
        }
    }
    if !found {
        ring_order.push(arena.insert(ring));
    }
}

pub(super) fn find_rings(
    atoms: &[Box<Atom>],
    bonds: &mut [Bond],
    arena: &mut RingArena,
    bond_order: &[BondIndex],
    ring_order: &mut Vec<RingIndex>,
) {
    // CoordGen✔️✔️: void sketcherMinimizerMolecule::findRings(
    // CoordGen✔️✔️:     std::vector<sketcherMinimizerBond*>& bonds,
    // CoordGen✔️✔️:     std::vector<sketcherMinimizerRing*>& rings)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (auto& ring : rings) {
    // CoordGen✔️✔️:         delete ring;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     rings.clear();
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < bonds.size(); i++) {
    // CoordGen✔️✔️:         for (auto& bond : bonds) {
    // CoordGen✔️✔️:             bond->_SSSRVisited = false;
    // CoordGen✔️✔️:             bond->_SSSRParent = nullptr;
    // CoordGen✔️✔️:             bond->_SSSRParentAtStart = true;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         sketcherMinimizerBond* bond = bonds[i];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         std::queue<sketcherMinimizerBond*> q;
    // CoordGen✔️✔️:         bond->_SSSRVisited = true;
    // CoordGen✔️✔️:         q.push(bond);
    // CoordGen✔️✔️:         bool closedRing = false;
    // CoordGen✔️✔️:         while (!q.empty() && !closedRing) {
    // CoordGen✔️✔️:             sketcherMinimizerBond* lastBond = q.front();
    // CoordGen✔️✔️:             q.pop();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             sketcherMinimizerAtom* pivotAtom = lastBond->endAtom;
    // CoordGen✔️✔️:             if (!lastBond->_SSSRParentAtStart) {
    // CoordGen✔️✔️:                 pivotAtom = lastBond->startAtom;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (unsigned int j = 0; j < pivotAtom->bonds.size(); j++) {
    // CoordGen✔️✔️:                 sketcherMinimizerBond* nextBond = pivotAtom->bonds[j];
    // CoordGen✔️✔️:                 // sketcherMinimizerAtom *nextAtom = pivotAtom->neighbors[j];
    // CoordGen✔️✔️:                 if (nextBond == lastBond) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (nextBond->_SSSRVisited) {
    // CoordGen✔️✔️:                     if (nextBond == bond) {
    // CoordGen✔️✔️:                         addRing(closeRing(lastBond), rings);
    // CoordGen✔️✔️:                         closedRing = true;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 } else {
    // CoordGen✔️✔️:                     if (nextBond->endAtom == pivotAtom) {
    // CoordGen✔️✔️:                         nextBond->_SSSRParentAtStart = false;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     nextBond->_SSSRParent = lastBond;
    // CoordGen✔️✔️:                     nextBond->_SSSRVisited = true;
    // CoordGen✔️✔️:                     q.push(nextBond);
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (auto ring : rings) {
    // CoordGen✔️✔️:         for (unsigned int j = 0; j < ring->_bonds.size(); j++) {
    // CoordGen✔️✔️:             sketcherMinimizerBond* bond = ring->_bonds[j];
    // CoordGen✔️✔️:             bond->rings.push_back(ring);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: source bond-root BFS, endpoint-direction bookkeeping, first
    // closure stop and deduplication; not CK SSSR. Inner loop intentionally
    // keeps running after finding a closure. Cost: same per-root resets/BFS
    // and duplicate-ring scans; VecDeque supplies O(1) queue push/pop.
    for r in ring_order.drain(..) {
        arena.remove(r);
    }
    for &root in bond_order {
        for &b in bond_order {
            let b = &mut bonds[b.0];
            b.sssr_visited = false;
            b.sssr_parent = None;
            b.sssr_parent_at_start = true;
        }
        let mut q = VecDeque::new();
        bonds[root.0].sssr_visited = true;
        q.push_back(root);
        let mut closed = false;
        while !q.is_empty() && !closed {
            let last = q.pop_front().expect("source nonempty queue");
            let pivot = if bonds[last.0].sssr_parent_at_start {
                bonds[last.0].end
            } else {
                bonds[last.0].start
            };
            for &next in &atoms[pivot.0].bonds {
                if next == last {
                    continue;
                }
                if bonds[next.0].sssr_visited {
                    if next == root {
                        add_ring(arena, close_ring(bonds, last), ring_order);
                        closed = true;
                    }
                } else {
                    if bonds[next.0].end == pivot {
                        bonds[next.0].sssr_parent_at_start = false;
                    }
                    bonds[next.0].sssr_parent = Some(last);
                    bonds[next.0].sssr_visited = true;
                    q.push_back(next);
                }
            }
        }
    }
    for &r in ring_order.iter() {
        for &b in &arena[r].bonds {
            bonds[b.0].rings.push(r);
        }
    }
}

impl Ring {
    pub fn find_center(&self, atoms: &[Box<Atom>]) -> Point {
        // CoordGen✔️✔️: sketcherMinimizerPointF sketcherMinimizerRing::findCenter()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     sketcherMinimizerPointF o(0.f, 0.f);
        // CoordGen✔️✔️:     for (auto& _atom : _atoms) {
        // CoordGen✔️✔️:         o += _atom->coordinates;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     o /= _atoms.size();
        // CoordGen✔️✔️:     return o;
        // CoordGen✔️✔️: }
        // Behavior: same sequential f32 centroid, including empty 0/0. Cost: O(A).
        let mut center = Point::default();
        for &a in &self.atoms {
            center += atoms[a.0].coordinates;
        }
        center /= self.atoms.len();
        center
    }
    pub fn is_benzene(&self, atoms: &[Box<Atom>], bonds: &[Bond]) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerRing::isBenzene()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (_atoms.size() != 6) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (auto& _atom : _atoms) {
        // CoordGen✔️✔️:         if (_atom->atomicNumber != 6) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (auto a : _atoms) {
        // CoordGen✔️✔️:         bool found = false;
        // CoordGen✔️✔️:         for (auto& bond : a->bonds) {
        // CoordGen✔️✔️:             if (bond->bondOrder == 2) {
        // CoordGen✔️✔️:                 found = true;
        // CoordGen✔️✔️:                 break;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (!found) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     return true;
        // CoordGen✔️✔️: }
        // Behavior: source requires any adjacent double bond for each carbon,
        // including bonds external to this ring. Cost: same degree scans.
        if self.atoms.len() != 6 {
            return false;
        }
        for &a in &self.atoms {
            if atoms[a.0].atomic_number != 6 {
                return false;
            }
        }
        for &a in &self.atoms {
            let mut found = false;
            for &b in &atoms[a.0].bonds {
                if bonds[b.0].order == 2 {
                    found = true;
                    break;
                }
            }
            if !found {
                return false;
            }
        }
        true
    }
    pub fn is_aromatic(&self, atoms: &[Box<Atom>], bonds: &[Bond]) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerRing::isAromatic() // not chemically accurate, but good
        // CoordGen✔️✔️:                                          // enough for minimizer
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     size_t bonds = _bonds.size();
        // CoordGen✔️✔️:     int doubleBonds = 0;
        // CoordGen✔️✔️:     int NSOCount = 0;
        // CoordGen✔️✔️:     for (auto& _bond : _bonds) {
        // CoordGen✔️✔️:         if (_bond->bondOrder == 2) {
        // CoordGen✔️✔️:             doubleBonds++;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (auto& _atom : _atoms) {
        // CoordGen✔️✔️:         int an = _atom->atomicNumber;
        // CoordGen✔️✔️:         bool doubleBound = false;
        // CoordGen✔️✔️:         for (auto& bond : _atom->bonds) {
        // CoordGen✔️✔️:             if (bond->bondOrder == 2) {
        // CoordGen✔️✔️:                 doubleBound = true;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if (!doubleBound) {
        // CoordGen✔️✔️:             if (an == 8 || an == 7 || an == 16) {
        // CoordGen✔️✔️:                 NSOCount++;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (bonds == 6 && doubleBonds == 3) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (bonds == 5 && doubleBonds == 2 && NSOCount == 1) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior: source's deliberately nonchemical aromatic criterion,
        // including external double bonds; cost matches atom-degree scans.
        let mut double_bonds = 0;
        let mut nso_count = 0;
        for &b in &self.bonds {
            if bonds[b.0].order == 2 {
                double_bonds += 1;
            }
        }
        for &a in &self.atoms {
            let a = &atoms[a.0];
            let mut double_bound = false;
            for &b in &a.bonds {
                if bonds[b.0].order == 2 {
                    double_bound = true;
                }
            }
            if !double_bound && matches!(a.atomic_number, 8 | 7 | 16) {
                nso_count += 1;
            }
        }
        (self.bonds.len() == 6 && double_bonds == 3)
            || (self.bonds.len() == 5 && double_bonds == 2 && nso_count == 1)
    }
    pub fn contains_atom(&self, atom: AtomIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerRing::containsAtom(const sketcherMinimizerAtom* a) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto _atom : _atoms) {
        // CoordGen✔️✔️:         if (_atom == a) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior/cost: source identity equality and O(A) scan.
        self.atoms.contains(&atom)
    }
    pub fn contains_bond(&self, bond: BondIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerRing::containsBond(sketcherMinimizerBond* b)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto& _bond : _bonds) {
        // CoordGen✔️✔️:         if (_bond == b) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior/cost: source identity equality and O(B) scan.
        self.bonds.contains(&bond)
    }
    pub fn is_fused_with(&self, ring: RingIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerRing::isFusedWith(sketcherMinimizerRing* ring)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto& i : fusedWith) {
        // CoordGen✔️✔️:         if (i == ring) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior/cost: source identity equality and linear scan.
        self.fused_with.contains(&ring)
    }
    pub fn fusion_atoms_with(&self, ring: RingIndex) -> Vec<AtomIndex> {
        // CoordGen✔️✔️: std::vector<sketcherMinimizerAtom*> sketcherMinimizerRing::getFusionAtomsWith(
        // CoordGen✔️✔️:     const sketcherMinimizerRing* ring) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < fusedWith.size(); i++) {
        // CoordGen✔️✔️:         if (fusedWith[i] == ring) {
        // CoordGen✔️✔️:             return fusionAtoms[i];
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     std::vector<sketcherMinimizerAtom*> empty;
        // CoordGen✔️✔️:     return empty;
        // CoordGen✔️✔️: }
        // Behavior/cost: first source entry wins, returning an owned vector as
        // C++ does; same linear scan and selected-row copy.
        for i in 0..self.fused_with.len() {
            if self.fused_with[i] == ring {
                return self.fusion_atoms[i].clone();
            }
        }
        Vec::new()
    }
    pub fn same_as(&self, ring: &Self) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerRing::sameAs(sketcherMinimizerRing* ring)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (!(_bonds.size() == ring->_bonds.size())) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (auto& _bond : _bonds) {
        // CoordGen✔️✔️:         if (!ring->containsBond(_bond)) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return true;
        // CoordGen✔️✔️: }
        // Behavior/cost: source equal-length and contains tests, including
        // duplicate semantics; O(B^2) without a replacement hash/set ordering.
        if self.bonds.len() != ring.bonds.len() {
            return false;
        }
        for &b in &self.bonds {
            if !ring.contains_bond(b) {
                return false;
            }
        }
        true
    }
    pub fn contains(&self, p: Point, atoms: &[Box<Atom>], bonds: &[Bond]) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerRing::contains(const sketcherMinimizerPointF& p)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     int n = 0;
        // CoordGen✔️✔️:     for (auto b : _bonds) {
        // CoordGen✔️✔️:         if ((p.y() < b->startAtom->coordinates.y() &&
        // CoordGen✔️✔️:              p.y() > b->endAtom->coordinates.y()) ||
        // CoordGen✔️✔️:             (p.y() > b->startAtom->coordinates.y() &&
        // CoordGen✔️✔️:              p.y() < b->endAtom->coordinates.y())) {
        // CoordGen✔️✔️:             sketcherMinimizerPointF v =
        // CoordGen✔️✔️:                 b->endAtom->coordinates - b->startAtom->coordinates;
        // CoordGen✔️✔️:             if (v.y() > SKETCHER_EPSILON || v.y() < -SKETCHER_EPSILON) {
        // CoordGen✔️✔️:                 v *= (p.y() - b->startAtom->coordinates.y()) / v.y();
        // CoordGen✔️✔️:                 v += b->startAtom->coordinates;
        // CoordGen✔️✔️:                 if (p.x() > v.x()) {
        // CoordGen✔️✔️:                     n++;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return (n % 2) != 0;
        // CoordGen✔️✔️: }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️: //    std::vector <sketcherMinimizerBond *> _bonds;
        // Behavior: source strict Y bounds and epsilon crossing test,
        // including boundary exclusions. Cost: same O(B), no allocation.
        let mut n = 0;
        for &b in &self.bonds {
            let b = &bonds[b.0];
            let start = atoms[b.start.0].coordinates;
            let end = atoms[b.end.0].coordinates;
            if (p.y < start.y && p.y > end.y) || (p.y > start.y && p.y < end.y) {
                let mut v = end - start;
                if v.y > EPSILON || v.y < -EPSILON {
                    v *= (p.y - start.y) / v.y;
                    v += start;
                    if p.x > v.x {
                        n += 1;
                    }
                }
            }
        }
        n % 2 != 0
    }
    pub fn is_macrocycle(&self) -> bool {
        // CoordGen✔️✔️:     int size() const { return static_cast<int>(_atoms.size()); }
        // CoordGen✔️✔️:     bool isMacrocycle() const { return size() >= MACROCYCLE; }
        // Behavior/cost: same source size threshold and constant-time length.
        self.atoms.len() as i32 >= MACROCYCLE as i32
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn real_atom_address_keys_survive_pointer_vector_growth_and_drive_consumers() {
        // Deliberately assign handles to actual boxes in reverse address order
        // before publishing any handle. This witnesses the key boundary without
        // depending on a test process allocator's allocation order.
        let mut g = Graph::default();
        g.atoms = (0..4).map(|_| Box::new(Atom::default())).collect();
        g.atoms
            .sort_by_key(|a| std::cmp::Reverse(a.as_ref() as *const Atom as usize));
        let c = g.add_component();
        for i in 0..4 {
            g.atoms[i].component = Some(c);
            g.components[c.0].atoms.push(AtomIndex(i));
        }
        let keys: Vec<_> = (0..4)
            .map(|i| atom_order_key(AtomIndex(i), &g.atoms))
            .collect();
        let set: std::collections::BTreeSet<_> = keys.iter().copied().collect();
        let map: std::collections::BTreeMap<_, _> = keys
            .iter()
            .copied()
            .map(|k| (k, Point::default()))
            .collect();
        assert_eq!(
            set.iter().map(|k| k.atom.0).collect::<Vec<_>>(),
            vec![3, 2, 1, 0]
        );
        assert_eq!(
            map.keys().map(|k| k.atom.0).collect::<Vec<_>>(),
            vec![3, 2, 1, 0]
        );
        g.atoms[0].neighbors = vec![AtomIndex(1), AtomIndex(2), AtomIndex(3)];
        assert_eq!(
            super::super::atom::clockwise_ordered_neighbors(AtomIndex(0), &g.atoms),
            vec![AtomIndex(3), AtomIndex(2), AtomIndex(1)]
        );
        for _ in 0..96 {
            g.add_atom(c);
        }
        for (i, key) in keys.iter().enumerate() {
            assert_eq!(*key, atom_order_key(AtomIndex(i), &g.atoms));
        }
    }
    use super::*;

    fn cycle(size: usize) -> (Graph, ComponentIndex) {
        let mut graph = Graph::default();
        let component = graph.add_component();
        let atoms: Vec<_> = (0..size).map(|_| graph.add_atom(component)).collect();
        for i in 0..size {
            graph.add_bond(component, atoms[i], atoms[(i + 1) % size]);
        }
        graph.update_component(component);
        (graph, component)
    }

    #[test]
    fn deleted_ring_identity_does_not_alias_reused_slot() {
        let mut rings = RingArena::default();
        let old = rings.insert(Ring::default());
        rings.remove(old);
        let new = rings.insert(Ring::default());
        assert_eq!(old.0, new.0);
        assert_ne!(old, new);
        assert!(std::panic::catch_unwind(|| &rings[old]).is_err());
        assert_eq!(rings[new].atoms.len(), 0);
    }

    #[test]
    fn source_triangle_ring_bond_and_atom_orders_survive_rebuild() {
        let (mut graph, c) = cycle(3);
        let comp = &graph.components[c.0];
        assert_eq!(comp.rings.len(), 1);
        let r = comp.rings[0];
        assert_eq!(
            graph.rings[r].bonds,
            vec![BondIndex(2), BondIndex(1), BondIndex(0)]
        );
        assert_eq!(
            graph.rings[r].atoms,
            vec![AtomIndex(0), AtomIndex(1), AtomIndex(2)]
        );
        assert_eq!(graph.atoms[0].bonds, vec![BondIndex(0), BondIndex(2)]);
        assert_eq!(graph.atoms[0].neighbors, vec![AtomIndex(1), AtomIndex(2)]);
        graph.update_component(c);
        let comp = &graph.components[c.0];
        assert_eq!(comp.rings.len(), 1);
        let r = comp.rings[0];
        assert_eq!(
            graph.rings[r].bonds,
            vec![BondIndex(2), BondIndex(1), BondIndex(0)]
        );
        assert_eq!(graph.rings[r].atoms.len(), 3);
        assert_eq!(graph.rings.slots.len(), 1);
        for a in &graph.atoms {
            assert_eq!(a.rings, vec![r]);
        }
    }

    #[test]
    fn source_adjacency_implicit_hydrogens_cache_and_oxygen_exceptions() {
        let mut graph = Graph::default();
        let c = graph.add_component();
        let s = graph.add_atom(c);
        let o = graph.add_atom(c);
        graph.atoms[s.0].atomic_number = 16;
        graph.atoms[o.0].atomic_number = 8;
        let b = graph.add_bond(c, s, o);
        graph.bonds[b.0].order = 2;
        graph.update_component(c);
        assert_eq!(graph.atoms[s.0].implicit_hs, 2);
        assert_eq!(graph.atoms[o.0].implicit_hs, 0);
        graph.atoms[s.0].charge = 1;
        graph.update_component(c);
        assert_eq!(graph.atoms[s.0].implicit_hs, 2); // source does not refresh an assigned cache
        assert_eq!(find_hs_number(s, &graph.atoms, &graph.bonds), 3);
        graph.atoms[s.0].atomic_number = 15;
        assert_eq!(find_hs_number(s, &graph.atoms, &graph.bonds), 4);
        graph.atoms[s.0].valence = -100;
        assert_eq!(find_hs_number(s, &graph.atoms, &graph.bonds), 0);
        assert_eq!(expected_valence(0), 4); // source default, including unknown element
        let h = graph.add_atom(c);
        graph.atoms[h.0].atomic_number = 1;
        let _self_bond = graph.add_bond(c, h, h);
        graph.update_component(c);
        assert_eq!(graph.atoms[h.0].neighbors, vec![h, h]);
    }

    #[test]
    fn source_empty_centers_bounds_nan_comparisons_and_minimization_flag() {
        let mut graph = Graph::default();
        let c = graph.add_component();
        assert_eq!(graph.components[c.0].center(&graph.atoms), Point::default());
        assert_eq!(
            graph.components[c.0].bounding_box(&graph.atoms),
            (Point::default(), Point::default())
        );
        assert!(!graph.components[c.0].minimization_is_required());
        graph.components[c.0].require_minimization();
        assert!(graph.components[c.0].minimization_is_required());
        let a = graph.add_atom(c);
        let b = graph.add_atom(c);
        graph.atoms[a.0].coordinates = Point::new(f32::NAN, 3.0);
        graph.atoms[b.0].coordinates = Point::new(-2.0, -1.0);
        graph.atoms[a.0].charge = 2;
        graph.atoms[b.0].charge = -1;
        let (min, max) = graph.components[c.0].bounding_box(&graph.atoms);
        assert!(min.x.is_nan() && max.x.is_nan());
        assert_eq!(min.y, -1.0);
        assert_eq!(max.y, 3.0);
        assert_eq!(graph.components[c.0].total_charge(&graph.atoms), 1);
        let center = Ring::default().find_center(&graph.atoms);
        assert!(center.x.is_nan() && center.y.is_nan());
    }

    #[test]
    fn source_ring_membership_external_double_bonds_and_strict_containment() {
        let (mut graph, c) = cycle(6);
        let r = graph.components[c.0].rings[0];
        for i in 0..6 {
            let outside = graph.add_atom(c);
            let b = graph.add_bond(c, AtomIndex(i), outside);
            graph.bonds[b.0].order = 2;
        }
        graph.update_component(c);
        let r = graph.components[c.0].rings[0];
        assert!(graph.rings[r].is_benzene(&graph.atoms, &graph.bonds));
        assert!(!graph.rings[r].is_aromatic(&graph.atoms, &graph.bonds));
        assert!(graph.rings[r].contains_atom(AtomIndex(3)));
        assert!(graph.rings[r].contains_bond(BondIndex(3)));
        assert!(!graph.rings[r].is_macrocycle());
        let source_order = graph.rings[r].bonds.clone();
        let reverse = Ring {
            bonds: source_order.into_iter().rev().collect(),
            ..Ring::default()
        };
        assert!(graph.rings[r].same_as(&reverse));
        let empty = graph.rings.insert(Ring::default());
        graph.rings[r].fused_with.push(empty);
        graph.rings[r]
            .fusion_atoms
            .push(vec![AtomIndex(2), AtomIndex(0)]);
        assert!(graph.rings[r].is_fused_with(empty));
        assert_eq!(
            graph.rings[r].fusion_atoms_with(empty),
            vec![AtomIndex(2), AtomIndex(0)]
        );
        assert!(graph.rings[r].fusion_atoms_with(r).is_empty());
        let (mut triangle, c) = cycle(3);
        let r = triangle.components[c.0].rings[0];
        triangle.atoms[0].coordinates = Point::new(0.0, 0.0);
        triangle.atoms[1].coordinates = Point::new(2.0, 0.0);
        triangle.atoms[2].coordinates = Point::new(0.0, 2.0);
        assert!(triangle.rings[r].contains(Point::new(0.5, 0.5), &triangle.atoms, &triangle.bonds));
        assert!(!triangle.rings[r].contains(
            Point::new(0.5, 0.0),
            &triangle.atoms,
            &triangle.bonds
        ));
    }
}
