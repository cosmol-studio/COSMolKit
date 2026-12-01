//! Source fragment-ring construction helpers.
use super::graph::{AtomIndex, BondIndex, FragmentIndex, Graph, RingIndex};
use super::maths::{BOND_LENGTH, Point};
use super::{alignment, macrocycle};
use std::collections::{BTreeMap, BTreeSet};

pub(super) fn order_chain(g: &Graph, atoms: &[AtomIndex], start: AtomIndex) -> Vec<AtomIndex> {
    // CoordGen✔️✔️: vector<sketcherMinimizerAtom*> CoordgenFragmentBuilder::orderChainOfAtoms(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerAtom*>& atoms,
    // CoordGen✔️✔️:     sketcherMinimizerAtom* startAtom)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> orderedAtoms;
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, bool> stillToAdd;
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : atoms) {
    // CoordGen✔️✔️:         stillToAdd[a] = true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     sketcherMinimizerAtom* atomToAdd = startAtom;
    // CoordGen✔️✔️:     while (orderedAtoms.size() < atoms.size()) {
    // CoordGen✔️✔️:         orderedAtoms.push_back(atomToAdd);
    // CoordGen✔️✔️:         stillToAdd[atomToAdd] = false;
    // CoordGen✔️✔️:         if (orderedAtoms.size() >= atoms.size()) {
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* neighbor : atomToAdd->neighbors) {
    // CoordGen✔️✔️:             if (stillToAdd[neighbor]) {
    // CoordGen✔️✔️:                 atomToAdd = neighbor;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return orderedAtoms;
    // CoordGen✔️✔️: }
    // Behavior/cost: same neighbor-first walk, including repeating current atom when none remains; map lookup and buffer costs unchanged, map ordering never observed.
    let mut ordered = Vec::new();
    let mut still_to_add = BTreeMap::new();
    for &a in atoms {
        still_to_add.insert(a, true);
    }
    let mut next = start;
    while ordered.len() < atoms.len() {
        ordered.push(next);
        still_to_add.insert(next, false);
        if ordered.len() >= atoms.len() {
            break;
        }
        for &neighbor in &g.atoms[next.0].neighbors {
            if *still_to_add.entry(neighbor).or_insert(false) {
                next = neighbor;
                break;
            }
        }
    }
    ordered
}

pub(super) fn order_ring(g: &Graph, ring: RingIndex) -> Vec<AtomIndex> {
    // CoordGen✔️✔️: vector<sketcherMinimizerAtom*>
    // CoordGen✔️✔️: CoordgenFragmentBuilder::orderRingAtoms(const sketcherMinimizerRing* ring)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> ringAtoms = ring->getAtoms();
    // CoordGen✔️✔️:     assert(!ringAtoms.empty());
    // CoordGen✔️✔️:     return orderChainOfAtoms(ringAtoms, ringAtoms.at(0));
    // CoordGen✔️✔️: }
    // Behavior/cost: same initial atom and assertion; borrowed source list avoids an otherwise unused local copy.
    let atoms = &g.rings[ring].atoms;
    assert!(!atoms.is_empty());
    order_chain(g, atoms, atoms[0])
}

pub(super) fn regular_polygon(atoms: &[AtomIndex]) -> Vec<Point> {
    // CoordGen✔️✔️: vector<sketcherMinimizerPointF>
    // CoordGen✔️✔️: CoordgenFragmentBuilder::listOfCoordinatesFromListofRingAtoms(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerAtom*>& atoms)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<sketcherMinimizerPointF> out;
    // CoordGen✔️✔️:     assert(!atoms.empty());
    // CoordGen✔️✔️:     auto a = static_cast<float>(2 * M_PI / atoms.size());
    // CoordGen✔️✔️:     sketcherMinimizerPointF coords(0.f, 0.f);
    // CoordGen✔️✔️:     float angle = 0;
    // CoordGen✔️✔️:     for (unsigned int n = 0; n < atoms.size(); n++) {
    // CoordGen✔️✔️:         out.push_back(coords);
    // CoordGen✔️✔️:         angle = a * n;
    // CoordGen✔️✔️:         coords += sketcherMinimizerPointF(cos(angle) * bondLength,
    // CoordGen✔️✔️:                                           -sin(angle) * bondLength);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior/cost: same f64 angle division then f32 angle/trig under using namespace std; accumulation order and linear allocation unchanged.
    let mut out = Vec::new();
    assert!(!atoms.is_empty());
    let a = (2.0 * std::f64::consts::PI / atoms.len() as f64) as f32;
    let mut coordinates = Point::new(0.0, 0.0);
    for n in 0..atoms.len() {
        out.push(coordinates);
        let angle = a * n as f32;
        coordinates += Point::new(angle.cos() * BOND_LENGTH, -angle.sin() * BOND_LENGTH);
    }
    out
}

pub(super) fn central_ring(g: &Graph, rings: &[RingIndex]) -> RingIndex {
    // CoordGen✔️✔️: sketcherMinimizerRing* CoordgenFragmentBuilder::findCentralRingOfSystem(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerRing*>& rings) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     sketcherMinimizerRing* highest = nullptr;
    // CoordGen✔️✔️:     size_t high_score = 0;
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* r : rings) {
    // CoordGen✔️✔️:         size_t priority = 0;
    // CoordGen✔️✔️:         /*keep growing the system building rings neighboring already built
    // CoordGen✔️✔️:          * rings*/
    // CoordGen✔️✔️:         for (auto neighborRing : r->fusedWith) {
    // CoordGen✔️✔️:             if (neighborRing->coordinatesGenerated) {
    // CoordGen✔️✔️:                 priority += NEIGHBOR_ALREADY_BUILT_RING_SCORE;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (r->isMacrocycle()) {
    // CoordGen✔️✔️:             priority += MACROCYCLE_CENTRAL_RING_SCORE;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (r->_atoms.size() == 6) {
    // CoordGen✔️✔️:             priority += 10;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         priority += r->_atoms.size();
    // CoordGen✔️✔️:         priority +=
    // CoordGen✔️✔️:             NUMBER_OF_FUSED_RINGS_CENTRAL_RING_SCORE * (r->fusedWith.size());
    // CoordGen✔️✔️:         for (auto fusionAtoms : r->fusionAtoms) {
    // CoordGen✔️✔️:             priority +=
    // CoordGen✔️✔️:                 NUMBER_OF_FUSION_ATOMS_CENTRAL_RING_SCORE * fusionAtoms.size();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (priority > high_score || highest == nullptr) {
    // CoordGen✔️✔️:             highest = r;
    // CoordGen✔️✔️:             high_score = priority;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (highest == nullptr) {
    // CoordGen✔️✔️:         return rings.at(0);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return highest;
    // CoordGen✔️✔️: }
    // Behavior/cost: same priority integers, first tie and source empty-list failure; bounded adjacency sums unchanged.
    let mut highest = None;
    let mut high_score = 0_usize;
    for &r in rings {
        let ring = &g.rings[r];
        let mut priority = 0_usize;
        for &neighbor in &ring.fused_with {
            if g.rings[neighbor].coordinates_generated {
                priority += 100000;
                break;
            }
        }
        if ring.is_macrocycle() {
            priority += 1000;
        }
        if ring.atoms.len() == 6 {
            priority += 10;
        }
        priority += ring.atoms.len();
        priority += 40 * ring.fused_with.len();
        for fusion in &ring.fusion_atoms {
            priority += 15 * fusion.len();
        }
        if priority > high_score || highest.is_none() {
            highest = Some(r);
            high_score = priority;
        }
    }
    highest.unwrap_or_else(|| rings[0])
}

pub(super) fn score_planarity(g: &Graph, rings: &[RingIndex]) -> f32 {
    // CoordGen✔️✔️: float CoordgenFragmentBuilder::newScorePlanarity(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerRing*>& rings)
    // CoordGen✔️✔️:     const // if score > 1000 then it is not planar
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     float score = 0.f;
    // CoordGen✔️✔️:     for (const auto& ring : rings) {
    // CoordGen✔️✔️:         if (ring->isMacrocycle() &&
    // CoordGen✔️✔️:             m_macrocycleBuilder.findBondToOpen(ring) == nullptr) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (ring->isMacrocycle()) {
    // CoordGen✔️✔️:             for (const auto& otherRing : ring->fusedWith) {
    // CoordGen✔️✔️:                 if (otherRing->isMacrocycle()) {
    // CoordGen✔️✔️:                     score += NON_PLANAR_SYSTEM_SCORE;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (const auto& bond : ring->_bonds) {
    // CoordGen✔️✔️:             if (bond->rings.size() > 2) {
    // CoordGen✔️✔️:                 score += NON_PLANAR_SYSTEM_SCORE * (bond->rings.size() - 2);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (const auto& atom : ring->getAtoms()) {
    // CoordGen✔️✔️:             if (atom->neighbors.size() > 3) {
    // CoordGen✔️✔️:                 float angle = 0;
    // CoordGen✔️✔️:                 for (sketcherMinimizerRing* r : atom->rings) {
    // CoordGen✔️✔️:                     angle += static_cast<float>(M_PI -
    // CoordGen✔️✔️:                                                 (2 * M_PI / r->_atoms.size()));
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (angle >= 1.99 * M_PI) {
    // CoordGen✔️✔️:                     score += NON_PLANAR_SYSTEM_SCORE;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return score;
    // CoordGen✔️✔️: }
    // Behavior/cost: same per-ring repeated atoms, f32 sums and double threshold, with source nested scans unchanged.
    let mut score = 0.0_f32;
    for &r in rings {
        let ring = &g.rings[r];
        if ring.is_macrocycle() && macrocycle::find_bond_to_open(g, r).is_none() {
            continue;
        }
        if ring.is_macrocycle() {
            for &other in &ring.fused_with {
                if g.rings[other].is_macrocycle() {
                    score += 1000.0;
                }
            }
        }
        for &b in &ring.bonds {
            if g.bonds[b.0].rings.len() > 2 {
                score += (1000 * (g.bonds[b.0].rings.len() - 2)) as f32;
            }
        }
        for &a in &ring.atoms {
            if g.atoms[a.0].neighbors.len() > 3 {
                let mut angle = 0.0_f32;
                for &other in &g.atoms[a.0].rings {
                    angle += (std::f64::consts::PI
                        - 2.0 * std::f64::consts::PI / g.rings[other].atoms.len() as f64)
                        as f32;
                }
                if angle as f64 >= 1.99 * std::f64::consts::PI {
                    score += 1000.0;
                }
            }
        }
    }
    score
}

pub(super) fn shared_atoms_with_drawn_ring(
    g: &Graph,
    ring: RingIndex,
    fusion_atoms: &mut Vec<AtomIndex>,
    fusion_bond: &mut Option<BondIndex>,
) -> Option<RingIndex> {
    // CoordGen✔️✔️: sketcherMinimizerRing*
    // CoordGen✔️✔️: CoordgenFragmentBuilder::getSharedAtomsWithAlreadyDrawnRing(
    // CoordGen✔️✔️:     const sketcherMinimizerRing* ring,
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*>& fusionAtoms,
    // CoordGen✔️✔️:     sketcherMinimizerBond*& fusionBond) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     sketcherMinimizerRing* parent = nullptr;
    // CoordGen✔️✔️:     for (auto i : ring->fusedWith) {
    // CoordGen✔️✔️:         if (i->coordinatesGenerated) {
    // CoordGen✔️✔️:             if (parent != nullptr) {
    // CoordGen✔️✔️:                 if (i->getFusionAtomsWith(ring).size() <
    // CoordGen✔️✔️:                         parent->getFusionAtomsWith(ring).size() ||
    // CoordGen✔️✔️:                     (i->size() < parent->size()))
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             parent = i;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (parent) {
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < parent->fusedWith.size(); i++) {
    // CoordGen✔️✔️:             if (parent->fusedWith[i] == ring) {
    // CoordGen✔️✔️:                 fusionAtoms = parent->fusionAtoms[i];
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (sketcherMinimizerBond* b : parent->fusionBonds) {
    // CoordGen✔️✔️:             if (ring->containsAtom(b->startAtom) ||
    // CoordGen✔️✔️:                 ring->containsAtom(b->endAtom)) {
    // CoordGen✔️✔️:                 fusionBond = b;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     return parent;
    // CoordGen✔️✔️: }
    // Behavior/cost: same OR rejection condition, last matching fusion entry and first endpoint-sharing bond; source scans and value copies retained.
    let mut parent = None;
    for &r in &g.rings[ring].fused_with {
        if g.rings[r].coordinates_generated {
            if let Some(old) = parent {
                if g.rings[r].fusion_atoms_with(ring).len()
                    < g.rings[old].fusion_atoms_with(ring).len()
                    || g.rings[r].atoms.len() < g.rings[old].atoms.len()
                {
                    continue;
                }
            }
            parent = Some(r);
        }
    }
    if let Some(parent) = parent {
        let p = &g.rings[parent];
        for i in 0..p.fused_with.len() {
            if p.fused_with[i] == ring {
                *fusion_atoms = p.fusion_atoms[i].clone();
            }
        }
        for &b in &p.fusion_bonds {
            if g.rings[ring].atoms.contains(&g.bonds[b.0].start)
                || g.rings[ring].atoms.contains(&g.bonds[b.0].end)
            {
                *fusion_bond = Some(b);
                break;
            }
        }
    }
    parent
}

pub(super) fn neighbors_angles(g: &Graph, atom: AtomIndex, even_angles: bool) -> Vec<f32> {
    // CoordGen✔️✔️: vector<float> CoordgenFragmentBuilder::neighborsAnglesAtCenter(
    // CoordGen✔️✔️:     const sketcherMinimizerAtom* atom) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     size_t angleDivision = atom->neighbors.size();
    // CoordGen✔️✔️:     vector<float> angles;
    // CoordGen✔️✔️:     if (!m_evenAngles) {
    // CoordGen✔️✔️:         if (atom->neighbors.size() == 2) {
    // CoordGen✔️✔️:             if (atom->getAtomicNumber() == 6 ||
    // CoordGen✔️✔️:                 !atom->neighbors.at(0)->crossLayout ||
    // CoordGen✔️✔️:                 !atom->neighbors.at(1)->crossLayout) {
    // CoordGen✔️✔️:                 angleDivision = 3;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (atom->bonds[0]->getBondOrder() +
    // CoordGen✔️✔️:                     atom->bonds[1]->getBondOrder() >=
    // CoordGen✔️✔️:                 4) {
    // CoordGen✔️✔️:                 angleDivision = 2;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         } else if (atom->neighbors.size() == 4 && !atom->crossLayout) {
    // CoordGen✔️✔️:             angles.push_back(static_cast<float>(M_PI / 3));
    // CoordGen✔️✔️:             angles.push_back(static_cast<float>(M_PI * 0.5));
    // CoordGen✔️✔️:             angles.push_back(static_cast<float>(2 * M_PI / 3));
    // CoordGen✔️✔️:             angles.push_back(static_cast<float>(M_PI * 0.5));
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (angles.empty()) {
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < atom->neighbors.size(); i++) {
    // CoordGen✔️✔️:             angles.push_back(static_cast<float>(2 * M_PI / angleDivision));
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return angles;
    // CoordGen✔️✔️: }
    // Behavior/cost: same angle-division exceptions and order, double constants converted once per source push; linear output.
    let atom = &g.atoms[atom.0];
    let mut division = atom.neighbors.len();
    let mut angles = Vec::new();
    if !even_angles {
        if atom.neighbors.len() == 2 {
            if atom.atomic_number == 6
                || !g.atoms[atom.neighbors[0].0].cross_layout
                || !g.atoms[atom.neighbors[1].0].cross_layout
            {
                division = 3;
            }
            if g.bonds[atom.bonds[0].0].order + g.bonds[atom.bonds[1].0].order >= 4 {
                division = 2;
            }
        } else if atom.neighbors.len() == 4 && !atom.cross_layout {
            angles.push((std::f64::consts::PI / 3.0) as f32);
            angles.push((std::f64::consts::PI * 0.5) as f32);
            angles.push((2.0 * std::f64::consts::PI / 3.0) as f32);
            angles.push((std::f64::consts::PI * 0.5) as f32);
        }
    }
    if angles.is_empty() {
        for _ in 0..atom.neighbors.len() {
            angles.push((2.0 * std::f64::consts::PI / division as f64) as f32);
        }
    }
    angles
}

pub(super) fn rotate_main_fragment(g: &mut Graph, fragment: FragmentIndex) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::rotateMainFragment(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* f) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (f->fixed) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (f->isTemplated) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (!f->constrained) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     sketcherMinimizerPointF constrainOldCenter(0.f, 0.f);
    // CoordGen✔️✔️:     sketcherMinimizerPointF constrainNewCenter(0.f, 0.f);
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> constrainedAtoms;
    // CoordGen✔️✔️:     for (const auto& atom : f->getAtoms()) {
    // CoordGen✔️✔️:         if (atom->constrained) {
    // CoordGen✔️✔️:             constrainedAtoms.push_back(atom);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (const auto& child : f->_children) {
    // CoordGen✔️✔️:         sketcherMinimizerAtom* atom = child->_bondToParent->endAtom;
    // CoordGen✔️✔️:         if (atom->constrained) {
    // CoordGen✔️✔️:             constrainedAtoms.push_back(atom);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (const auto& a : constrainedAtoms) {
    // CoordGen✔️✔️:         constrainOldCenter += a->templateCoordinates;
    // CoordGen✔️✔️:         constrainNewCenter += a->coordinates;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (!constrainedAtoms.empty()) {
    // CoordGen✔️✔️:         constrainOldCenter /= constrainedAtoms.size();
    // CoordGen✔️✔️:         constrainNewCenter /= constrainedAtoms.size();
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     vector<sketcherMinimizerPointF> v1, v2;
    // CoordGen✔️✔️:     for (const auto& a : constrainedAtoms) {
    // CoordGen✔️✔️:         v2.push_back(a->coordinates - constrainNewCenter);
    // CoordGen✔️✔️:         v1.push_back(a->templateCoordinates - constrainOldCenter);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     float rotMat[4];
    // CoordGen✔️✔️:     sketcherMinimizer::alignmentMatrix(v1, v2, rotMat);
    // CoordGen✔️✔️:     vector<sketcherMinimizerPointF> rotatedV2;
    // CoordGen✔️✔️:     for (const auto& p : v2) {
    // CoordGen✔️✔️:         auto rotatedPoint =
    // CoordGen✔️✔️:             sketcherMinimizerPointF(p.x() * rotMat[0] + p.y() * rotMat[1],
    // CoordGen✔️✔️:                                     p.x() * rotMat[2] + p.y() * rotMat[3]);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         rotatedV2.push_back(rotatedPoint);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : f->getAtoms()) {
    // CoordGen✔️✔️:         sketcherMinimizerPointF v = a->getCoordinates() - constrainNewCenter;
    // CoordGen✔️✔️:         v = sketcherMinimizerPointF(v.x() * rotMat[0] + v.y() * rotMat[1],
    // CoordGen✔️✔️:                                     v.x() * rotMat[2] + v.y() * rotMat[3]);
    // CoordGen✔️✔️:         a->setCoordinates(v + constrainOldCenter);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (sketcherMinimizerFragment* child : f->_children) {
    // CoordGen✔️✔️:         sketcherMinimizerAtom* at = child->_bondToParent->endAtom;
    // CoordGen✔️✔️:         sketcherMinimizerPointF v = at->getCoordinates() - constrainNewCenter;
    // CoordGen✔️✔️:         v = sketcherMinimizerPointF(v.x() * rotMat[0] + v.y() * rotMat[1],
    // CoordGen✔️✔️:                                     v.x() * rotMat[2] + v.y() * rotMat[3]);
    // CoordGen✔️✔️:         at->setCoordinates(v + constrainOldCenter);
    // CoordGen✔️✔️:         at->coordinatesSet = false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same constrained atom/child sequence and rounded writes; dead rotatedV2 temporary omitted without observable use.
    let f = &g.fragments[fragment];
    if f.fixed {
        return;
    }
    if f.templated {
        return;
    }
    if !f.constrained {
        return;
    }
    let mut old_center = Point::new(0.0, 0.0);
    let mut new_center = Point::new(0.0, 0.0);
    let mut constrained = Vec::new();
    for &a in &f.atoms {
        if g.atoms[a.0].constrained {
            constrained.push(a);
        }
    }
    for &child in &f.children {
        let a = g.bonds[g.fragments[child]
            .bond_to_parent
            .expect("source child parent bond")
            .0]
            .end;
        if g.atoms[a.0].constrained {
            constrained.push(a);
        }
    }
    for &a in &constrained {
        old_center += g.atoms[a.0].template_coordinates;
        new_center += g.atoms[a.0].coordinates;
    }
    if !constrained.is_empty() {
        old_center /= constrained.len() as f32;
        new_center /= constrained.len() as f32;
    }
    let mut v1 = Vec::new();
    let mut v2 = Vec::new();
    for &a in &constrained {
        v2.push(g.atoms[a.0].coordinates - new_center);
        v1.push(g.atoms[a.0].template_coordinates - old_center);
    }
    let rotation = alignment::alignment_matrix(&v1, &v2);
    let rotate = |p: Point| {
        Point::new(
            p.x * rotation[0] + p.y * rotation[1],
            p.x * rotation[2] + p.y * rotation[3],
        )
    };
    // The source rotatedV2 buffer is never read; omit its dead calculation.
    for &a in &g.fragments[fragment].atoms {
        let v = g.atoms[a.0].coordinates - new_center;
        g.atoms[a.0].set_coordinates(rotate(v) + old_center);
    }
    for &child in &g.fragments[fragment].children {
        let a = g.bonds[g.fragments[child]
            .bond_to_parent
            .expect("source child parent bond")
            .0]
            .end;
        let v = g.atoms[a.0].coordinates - new_center;
        g.atoms[a.0].set_coordinates(rotate(v) + old_center);
        g.atoms[a.0].coordinates_set = false;
    }
}

pub(super) fn simplify_ring_system(
    g: &mut Graph,
    all: &[RingIndex],
    side: &mut Vec<RingIndex>,
    central: &mut Vec<RingIndex>,
) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::simplifyRingSystem(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerRing*>& allRings,
    // CoordGen✔️✔️:     stack<sketcherMinimizerRing*>& sideRings,
    // CoordGen✔️✔️:     vector<sketcherMinimizerRing*>& centralRings) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     map<sketcherMinimizerRing*, bool> alreadyChosenAsSide;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     bool found = true;
    // CoordGen✔️✔️:     /* simplify the structure by iteratively removing rings that have only one
    // CoordGen✔️✔️:      fusion partner. These side rings will have coordinates generated
    // CoordGen✔️✔️:      separately,
    // CoordGen✔️✔️:      one at a time, starting from the closest to the core.
    // CoordGen✔️✔️:      If we think of rings as atoms and fusion between two rings as bonds, this
    // CoordGen✔️✔️:      is the same as stripping away non-ring atoms from a fragment to generate
    // CoordGen✔️✔️:      coordinate
    // CoordGen✔️✔️:      for the ring system first
    // CoordGen✔️✔️:      */
    // CoordGen✔️✔️:     while (found) {
    // CoordGen✔️✔️:         found = false;
    // CoordGen✔️✔️:         for (sketcherMinimizerRing* r : allRings) {
    // CoordGen✔️✔️:             if (alreadyChosenAsSide[r]) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (r->isMacrocycle()) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             int n = 0;
    // CoordGen✔️✔️:             for (auto ringCounter = 0u; ringCounter < r->fusedWith.size();
    // CoordGen✔️✔️:                  ++ringCounter) {
    // CoordGen✔️✔️:                 auto fusedRing = r->fusedWith.at(ringCounter);
    // CoordGen✔️✔️:                 if (!alreadyChosenAsSide[fusedRing]) {
    // CoordGen✔️✔️:                     n++;
    // CoordGen✔️✔️:                     if (fusedRing->isMacrocycle()) {
    // CoordGen✔️✔️:                         /* disable macrocycles */
    // CoordGen✔️✔️:                         n++;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     if (r->fusionAtoms.at(ringCounter).size() > 3) {
    // CoordGen✔️✔️:                         /* disable rings that share too many atoms */
    // CoordGen✔️✔️:                         n++;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     if (r->fusionAtoms.at(ringCounter).size() == 3 &&
    // CoordGen✔️✔️:                         r->size() == 4 && fusedRing->size() == 4) {
    // CoordGen✔️✔️:                         /* don't separate rings of bicyclo (1,1,1) pentane so we
    // CoordGen✔️✔️:                          * can use a template instead */
    // CoordGen✔️✔️:                         n++;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (n == 1) /* ring is fused with only one ring,
    // CoordGen✔️✔️:                          it will be removed from the core of the system
    // CoordGen✔️✔️:                          and treated as a side ring
    // CoordGen✔️✔️:                          */
    // CoordGen✔️✔️:             {
    // CoordGen✔️✔️:                 sideRings.push(r);
    // CoordGen✔️✔️:                 found = true;
    // CoordGen✔️✔️:                 alreadyChosenAsSide[r] = true;
    // CoordGen✔️✔️:                 r->side = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     /*
    // CoordGen✔️✔️:      everything that is left after removing the side rings is the core of the
    // CoordGen✔️✔️:      ring system
    // CoordGen✔️✔️:      */
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* ring : allRings) {
    // CoordGen✔️✔️:         if (!alreadyChosenAsSide[ring]) {
    // CoordGen✔️✔️:             centralRings.push_back(ring);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same sequential stripping, source bonuses and append-only outputs; same map lookup and repeated ring scans, map order unobserved.
    let mut chosen = BTreeMap::new();
    let mut found = true;
    while found {
        found = false;
        for &r in all {
            if *chosen.entry(r).or_insert(false) {
                continue;
            }
            if g.rings[r].is_macrocycle() {
                continue;
            }
            let mut n = 0;
            for i in 0..g.rings[r].fused_with.len() {
                let fused = g.rings[r].fused_with[i];
                if !*chosen.entry(fused).or_insert(false) {
                    n += 1;
                    if g.rings[fused].is_macrocycle() {
                        n += 1;
                    }
                    if g.rings[r].fusion_atoms[i].len() > 3 {
                        n += 1;
                    }
                    if g.rings[r].fusion_atoms[i].len() == 3
                        && g.rings[r].atoms.len() == 4
                        && g.rings[fused].atoms.len() == 4
                    {
                        n += 1;
                    }
                }
            }
            if n == 1 {
                side.push(r);
                found = true;
                chosen.insert(r, true);
                g.rings[r].side = true;
            }
        }
    }
    for &r in all {
        if !*chosen.entry(r).or_insert(false) {
            central.push(r);
        }
    }
}

pub(super) fn initialize_fused_ring_information(g: &mut Graph, fragment: FragmentIndex) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::initializeFusedRingInformation(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     /*
    // CoordGen✔️✔️:      for each ring in the fragment find out which other rings it shares atoms
    // CoordGen✔️✔️:      with,
    // CoordGen✔️✔️:      or if they are connected in other ways (i.e. via a double bond).
    // CoordGen✔️✔️:      */
    // CoordGen✔️✔️:     if (fragment->getRings().size() < 2) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> fragmentAtoms = fragment->getAtoms();
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* atom : fragmentAtoms) {
    // CoordGen✔️✔️:         if (atom->rings.size() > 1) {
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < atom->rings.size(); i++) {
    // CoordGen✔️✔️:                 for (unsigned int j = i + 1; j < atom->rings.size(); j++) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     bool found = false;
    // CoordGen✔️✔️:                     for (unsigned int r = 0;
    // CoordGen✔️✔️:                          r < atom->rings[i]->fusedWith.size(); r++) {
    // CoordGen✔️✔️:                         if (atom->rings[i]->fusedWith[r] == atom->rings[j]) {
    // CoordGen✔️✔️:                             atom->rings[i]->fusionAtoms[r].push_back(atom);
    // CoordGen✔️✔️:                             for (unsigned int rr = 0;
    // CoordGen✔️✔️:                                  rr < atom->rings[j]->fusedWith.size(); rr++) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 if (atom->rings[j]->fusedWith[rr] ==
    // CoordGen✔️✔️:                                     atom->rings[i]) {
    // CoordGen✔️✔️:                                     atom->rings[j]->fusionAtoms[rr].push_back(
    // CoordGen✔️✔️:                                         atom);
    // CoordGen✔️✔️:                                     break;
    // CoordGen✔️✔️:                                 }
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                             found = true;
    // CoordGen✔️✔️:                             break;
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     if (!found) {
    // CoordGen✔️✔️:                         atom->rings[i]->fusedWith.push_back(atom->rings[j]);
    // CoordGen✔️✔️:                         atom->rings[j]->fusedWith.push_back(atom->rings[i]);
    // CoordGen✔️✔️:                         vector<sketcherMinimizerAtom*> ats;
    // CoordGen✔️✔️:                         ats.push_back(atom);
    // CoordGen✔️✔️:                         atom->rings[i]->fusionAtoms.push_back(ats);
    // CoordGen✔️✔️:                         atom->rings[j]->fusionAtoms.push_back(ats);
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> bonds = fragment->getBonds();
    // CoordGen✔️✔️:     for (sketcherMinimizerBond* b : bonds) {
    // CoordGen✔️✔️:         if ((b->bondOrder != 1) && (b->startAtom->rings.size()) &&
    // CoordGen✔️✔️:             (b->endAtom->rings.size()) &&
    // CoordGen✔️✔️:             (!sketcherMinimizer::sameRing(b->startAtom, b->endAtom))) {
    // CoordGen✔️✔️:             for (sketcherMinimizerRing* r : b->startAtom->rings) {
    // CoordGen✔️✔️:                 for (sketcherMinimizerRing* r2 : b->endAtom->rings) {
    // CoordGen✔️✔️:                     r->fusedWith.push_back(r2);
    // CoordGen✔️✔️:                     r2->fusedWith.push_back(r);
    // CoordGen✔️✔️:                     vector<sketcherMinimizerAtom*> ats;
    // CoordGen✔️✔️:                     r->fusionAtoms.push_back(ats);
    // CoordGen✔️✔️:                     r2->fusionAtoms.push_back(ats);
    // CoordGen✔️✔️:                     r->fusionBonds.push_back(b);
    // CoordGen✔️✔️:                     r2->fusionBonds.push_back(b);
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     vector<sketcherMinimizerRing*> fragmentRings = fragment->getRings();
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* r : fragmentRings) {
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < r->fusedWith.size(); i++) {
    // CoordGen✔️✔️:             vector<sketcherMinimizerAtom*> fusionAtoms = r->fusionAtoms[i];
    // CoordGen✔️✔️:             if (fusionAtoms.size() <= 2) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             // find an atom with only one neighbor in the vector
    // CoordGen✔️✔️:             sketcherMinimizerAtom* startAtom = nullptr;
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* a : fusionAtoms) {
    // CoordGen✔️✔️:                 int counter = 0;
    // CoordGen✔️✔️:                 for (sketcherMinimizerAtom* n : a->neighbors) {
    // CoordGen✔️✔️:                     if (find(fusionAtoms.begin(), fusionAtoms.end(), n) !=
    // CoordGen✔️✔️:                         fusionAtoms.end()) {
    // CoordGen✔️✔️:                         counter++;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (counter == 1) {
    // CoordGen✔️✔️:                     startAtom = a;
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             assert(startAtom != nullptr);
    // CoordGen✔️✔️:             r->fusionAtoms[i] = orderChainOfAtoms(fusionAtoms, startAtom);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* r : fragmentRings) {
    // CoordGen✔️✔️:         for (unsigned int ii = 0; ii < r->fusedWith.size(); ii++) {
    // CoordGen✔️✔️:             if (r->fusionAtoms[ii].size() > 2) {
    // CoordGen✔️✔️:                 for (sketcherMinimizerAtom* a :
    // CoordGen✔️✔️:                      r->fusionAtoms[ii]) { // looking for atoms with no
    // CoordGen✔️✔️:                                            // neighbors in r but not in
    // CoordGen✔️✔️:                                            // r->fusedWith[ii]
    // CoordGen✔️✔️:                     bool found = false;
    // CoordGen✔️✔️:                     for (sketcherMinimizerAtom* n : a->neighbors) {
    // CoordGen✔️✔️:                         int nn = 0;
    // CoordGen✔️✔️:                         for (sketcherMinimizerRing* nr : n->rings) {
    // CoordGen✔️✔️:                             if (nr == r) {
    // CoordGen✔️✔️:                                 nn++;
    // CoordGen✔️✔️:                             } else if (nr == r->fusedWith[ii]) {
    // CoordGen✔️✔️:                                 nn++;
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                         if (nn == 1) {
    // CoordGen✔️✔️:                             found = true;
    // CoordGen✔️✔️:                             break;
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     if (!found) {
    // CoordGen✔️✔️:                         a->isSharedAndInner = true;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same atom/ring/bond order and reciprocal append, endpoint search and shared-inner flags; indexed borrows eliminate unused local vector copies without changing traversal.
    if g.fragments[fragment].rings.len() < 2 {
        return;
    }
    for ai in 0..g.fragments[fragment].atoms.len() {
        let atom = g.fragments[fragment].atoms[ai];
        if g.atoms[atom.0].rings.len() > 1 {
            for i in 0..g.atoms[atom.0].rings.len() {
                for j in i + 1..g.atoms[atom.0].rings.len() {
                    let r1 = g.atoms[atom.0].rings[i];
                    let r2 = g.atoms[atom.0].rings[j];
                    let mut found = false;
                    for r in 0..g.rings[r1].fused_with.len() {
                        if g.rings[r1].fused_with[r] == r2 {
                            g.rings[r1].fusion_atoms[r].push(atom);
                            for rr in 0..g.rings[r2].fused_with.len() {
                                if g.rings[r2].fused_with[rr] == r1 {
                                    g.rings[r2].fusion_atoms[rr].push(atom);
                                    break;
                                }
                            }
                            found = true;
                            break;
                        }
                    }
                    if !found {
                        g.rings[r1].fused_with.push(r2);
                        g.rings[r2].fused_with.push(r1);
                        g.rings[r1].fusion_atoms.push(vec![atom]);
                        g.rings[r2].fusion_atoms.push(vec![atom]);
                    }
                }
            }
        }
    }
    for bi in 0..g.fragments[fragment].bonds.len() {
        let b = g.fragments[fragment].bonds[bi];
        let bond = &g.bonds[b.0];
        let start = bond.start;
        let end = bond.end;
        if bond.order != 1
            && !g.atoms[start.0].rings.is_empty()
            && !g.atoms[end.0].rings.is_empty()
            && super::atom::share_a_ring(start, end, &g.atoms, &g.rings).is_none()
        {
            for i in 0..g.atoms[start.0].rings.len() {
                let r = g.atoms[start.0].rings[i];
                for j in 0..g.atoms[end.0].rings.len() {
                    let r2 = g.atoms[end.0].rings[j];
                    g.rings[r].fused_with.push(r2);
                    g.rings[r2].fused_with.push(r);
                    g.rings[r].fusion_atoms.push(Vec::new());
                    g.rings[r2].fusion_atoms.push(Vec::new());
                    g.rings[r].fusion_bonds.push(b);
                    g.rings[r2].fusion_bonds.push(b);
                }
            }
        }
    }
    for ri in 0..g.fragments[fragment].rings.len() {
        let r = g.fragments[fragment].rings[ri];
        for i in 0..g.rings[r].fused_with.len() {
            let fusion = &g.rings[r].fusion_atoms[i];
            if fusion.len() <= 2 {
                continue;
            }
            let mut start = None;
            for &a in fusion {
                let mut counter = 0;
                for neighbor in &g.atoms[a.0].neighbors {
                    if fusion.contains(neighbor) {
                        counter += 1;
                    }
                }
                if counter == 1 {
                    start = Some(a);
                    break;
                }
            }
            let start = start.expect("source fusion chain endpoint assertion");
            let ordered = order_chain(g, fusion, start);
            g.rings[r].fusion_atoms[i] = ordered;
        }
    }
    for ri in 0..g.fragments[fragment].rings.len() {
        let r = g.fragments[fragment].rings[ri];
        for i in 0..g.rings[r].fused_with.len() {
            if g.rings[r].fusion_atoms[i].len() > 2 {
                for ai in 0..g.rings[r].fusion_atoms[i].len() {
                    let a = g.rings[r].fusion_atoms[i][ai];
                    let mut found = false;
                    for &neighbor in &g.atoms[a.0].neighbors {
                        let mut n = 0;
                        for &nr in &g.atoms[neighbor.0].rings {
                            if nr == r {
                                n += 1;
                            } else if nr == g.rings[r].fused_with[i] {
                                n += 1;
                            }
                        }
                        if n == 1 {
                            found = true;
                            break;
                        }
                    }
                    if !found {
                        g.atoms[a.0].shared_and_inner = true;
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::graph::Ring;
    use super::*;

    #[test]
    fn fused_square_placement_chooses_outward_source_orientation() {
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let a: Vec<_> = (0..6).map(|_| g.add_atom(c)).collect();
        for &a in &a {
            g.add_atom_to_fragment(f, a);
        }
        for (start, end) in [(0, 1), (1, 2), (2, 3), (3, 0), (1, 4), (4, 5), (5, 0)] {
            let b = g.add_bond(c, a[start], a[end]);
            g.add_bond_to_fragment(f, b);
        }
        g.update_component(c);
        let rings = g.components[c.0].rings.clone();
        assert_eq!(rings.len(), 2);
        for &r in &rings {
            g.add_ring_to_fragment(f, r);
        }
        initialize_fused_ring_information(&mut g, f);
        let ordered = order_ring(&g, rings[0]);
        let coordinates = regular_polygon(&ordered);
        place_ring_coordinates(&mut g, rings[0], &ordered, coordinates, None, &[], None);
        let old_center = g.rings[rings[0]].find_center(&g.atoms);
        let mut fusion = Vec::new();
        let mut bond = None;
        let parent = shared_atoms_with_drawn_ring(&g, rings[1], &mut fusion, &mut bond);
        assert_eq!(parent, Some(rings[0]));
        assert_eq!(fusion.len(), 2);
        let ordered = order_ring(&g, rings[1]);
        let coordinates = regular_polygon(&ordered);
        place_ring_coordinates(
            &mut g,
            rings[1],
            &ordered,
            coordinates,
            parent,
            &fusion,
            bond,
        );
        let new_center = g.rings[rings[1]].find_center(&g.atoms);
        assert_eq!((new_center - old_center).square_length(), 2500.0);
        assert!(g.rings[rings[1]].coordinates_generated);
    }

    #[test]
    fn chain_queue_propagates_real_scale_dofs() {
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let atoms: Vec<_> = (0..3).map(|_| g.add_atom(c)).collect();
        for &a in &atoms {
            g.add_atom_to_fragment(f, a);
        }
        for i in 0..2 {
            let b = g.add_bond(c, atoms[i], atoms[i + 1]);
            g.add_bond_to_fragment(f, b);
        }
        g.update_component(c);
        build_non_ring_atoms(&mut g, f, false);
        assert_eq!(g.atoms[atoms[0].0].coordinates, Point::new(0.0, 0.0));
        assert_eq!(g.atoms[atoms[1].0].coordinates, Point::new(-50.0, 0.0));
        assert_eq!(g.atoms[atoms[2].0].coordinates, Point::new(-75.0, -43.3));
        assert_eq!(g.fragments[f].dofs.len(), 7);
        let first_scale = g.fragments[f].dofs[3];
        assert_eq!(g.dofs[first_scale].atoms, vec![atoms[1], atoms[2]]);
    }

    #[test]
    fn embedded_ring_template_restores_atom_indices() {
        let template = &super::super::templates::load_templates()[0];
        let tc = &template.graph.components[template.component.0];
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let mut map = BTreeMap::new();
        for &ta in &tc.atoms {
            let a = g.add_atom(c);
            g.atoms[a.0].atomic_number = template.graph.atoms[ta.0].atomic_number;
            g.atoms[a.0].general_n = 100 + a.0 as i32;
            g.add_atom_to_fragment(f, a);
            map.insert(ta, a);
        }
        for &tb in &tc.bonds {
            let old = &template.graph.bonds[tb.0];
            let b = g.add_bond(c, map[&old.start], map[&old.end]);
            g.bonds[b.0].order = old.order;
            g.add_bond_to_fragment(f, b);
        }
        g.update_component(c);
        let rings = g.components[c.0].rings.clone();
        for &r in &rings {
            g.add_ring_to_fragment(f, r);
        }
        assert!(find_template(&mut g, &rings));
        assert!(g.fragments[f].templated);
        for &a in &g.components[c.0].atoms {
            assert_eq!(g.atoms[a.0].general_n, 100 + a.0 as i32);
            assert!(g.atoms[a.0].rigid);
        }
        for r in rings {
            assert!(g.rings[r].coordinates_generated);
        }
    }

    #[test]
    fn disconnected_chain_repeats_source_current_atom() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        assert_eq!(order_chain(&g, &[a, b], a), vec![a, a]);
        let coordinates = regular_polygon(&[a, b, a, b]);
        assert_eq!(coordinates[0], Point::new(0.0, 0.0));
        assert_eq!(coordinates[1], Point::new(50.0, 0.0));
    }

    #[test]
    fn side_rings_strip_in_source_iteration_order() {
        let mut g = Graph::default();
        let r: Vec<_> = (0..3).map(|_| g.rings.insert(Ring::default())).collect();
        for (a, b) in [(r[0], r[1]), (r[1], r[2])] {
            g.rings[a].fused_with.push(b);
            g.rings[a].fusion_atoms.push(Vec::new());
            g.rings[b].fused_with.push(a);
            g.rings[b].fusion_atoms.push(Vec::new());
        }
        let mut side = Vec::new();
        let mut central = Vec::new();
        simplify_ring_system(&mut g, &r, &mut side, &mut central);
        assert_eq!(side, vec![r[0], r[1]]);
        assert_eq!(central, vec![r[2]]);
        assert!(g.rings[r[0]].side);
    }

    #[test]
    fn neighbor_angles_keep_unsaturated_linear_override() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        let d = g.add_atom(c);
        let ab = g.add_bond(c, a, b);
        let ad = g.add_bond(c, a, d);
        g.bonds[ab.0].order = 2;
        g.bonds[ad.0].order = 2;
        g.update_component(c);
        assert_eq!(
            neighbors_angles(&g, a, false),
            vec![std::f64::consts::PI as f32; 2]
        );
        g.bonds[ad.0].order = 1;
        assert_eq!(
            neighbors_angles(&g, a, false),
            vec![(2.0 * std::f64::consts::PI / 3.0) as f32; 2]
        );
        assert_eq!(
            neighbors_angles(&g, a, true),
            vec![std::f64::consts::PI as f32; 2]
        );
    }
}

pub(super) fn maybe_add_macrocycle_dof(g: &mut Graph, atom: AtomIndex) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::maybeAddMacrocycleDOF(
    // CoordGen✔️✔️:     sketcherMinimizerAtom* atom) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (atom->getRings().size() == 1 &&
    // CoordGen✔️✔️:         atom->getRings().at(0)->isMacrocycle() && atom->neighbors.size() == 3) {
    // CoordGen✔️✔️:         for (auto& bond : atom->getBonds()) {
    // CoordGen✔️✔️:             if (bond->isStereo() && !bond->isTerminal()) {
    // CoordGen✔️✔️:                 return;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (auto& neighbor : atom->neighbors) {
    // CoordGen✔️✔️:             if (!sketcherMinimizerAtom::shareARing(atom, neighbor)) {
    // CoordGen✔️✔️:                 auto* dof = new CoordgenInvertBondDOF(atom, neighbor);
    // CoordGen✔️✔️:                 atom->fragment->addDof(dof);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same stereo-terminal early return and neighbor/DOF append order; direct arena mutation avoids source-independent buffering.
    if g.atoms[atom.0].rings.len() == 1
        && g.rings[g.atoms[atom.0].rings[0]].is_macrocycle()
        && g.atoms[atom.0].neighbors.len() == 3
    {
        for &b in &g.atoms[atom.0].bonds {
            if g.is_stereo(b) && !g.is_terminal(b) {
                return;
            }
        }
        for i in 0..g.atoms[atom.0].neighbors.len() {
            let neighbor = g.atoms[atom.0].neighbors[i];
            if super::atom::share_a_ring(atom, neighbor, &g.atoms, &g.rings).is_none() {
                let dof = g.new_invert_bond_dof(atom, neighbor);
                let fragment = g.atoms[atom.0].fragment.expect("source atom fragment");
                g.add_dof_to_fragment(fragment, dof);
            }
        }
    }
}

pub(super) fn avoid_ze_inversions(g: &mut Graph, atom: AtomIndex, visited: &BTreeSet<AtomIndex>) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::avoidZEInversions(
    // CoordGen✔️✔️:     const sketcherMinimizerAtom* at,
    // CoordGen✔️✔️:     set<sketcherMinimizerAtom*>& isAtomVisited) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (!at->getRings().empty()) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     sketcherMinimizerBond* doubleBond = nullptr;
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> atomsToMirror;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < at->bonds.size(); i++) {
    // CoordGen✔️✔️:         if (at->bonds[i]->isStereo() &&
    // CoordGen✔️✔️:             isAtomVisited.find(at->neighbors[i]) != isAtomVisited.end()) {
    // CoordGen✔️✔️:             doubleBond = at->bonds[i];
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             atomsToMirror.push_back(at->neighbors[i]);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (doubleBond == nullptr) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (!atomsToMirror.empty() && doubleBond) {
    // CoordGen✔️✔️:         sketcherMinimizerAtom* firstCIPNeighborStart =
    // CoordGen✔️✔️:             doubleBond->startAtomCIPFirstNeighbor();
    // CoordGen✔️✔️:         if (firstCIPNeighborStart == nullptr) {
    // CoordGen✔️✔️:             return;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerAtom* firstCIPNeighborEnd =
    // CoordGen✔️✔️:             doubleBond->endAtomCIPFirstNeighbor();
    // CoordGen✔️✔️:         if (firstCIPNeighborEnd == nullptr) {
    // CoordGen✔️✔️:             return;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (!doubleBond->checkStereoChemistry()) {
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* a : atomsToMirror) {
    // CoordGen✔️✔️:                 sketcherMinimizerAtom::mirrorCoordinates(a, doubleBond);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same last eligible double bond, ordered direct-neighbor mirror and CIP call order; visited set only queried, no pointer-order dependence.
    if !g.atoms[atom.0].rings.is_empty() {
        return;
    }
    let mut double_bond = None;
    let mut to_mirror = Vec::new();
    for i in 0..g.atoms[atom.0].bonds.len() {
        let b = g.atoms[atom.0].bonds[i];
        let neighbor = g.atoms[atom.0].neighbors[i];
        if g.is_stereo(b) && visited.contains(&neighbor) {
            double_bond = Some(b);
        } else {
            to_mirror.push(neighbor);
        }
    }
    let Some(b) = double_bond else {
        return;
    };
    if !to_mirror.is_empty() {
        if g.start_cip_first_neighbor(b).is_none() {
            return;
        }
        if g.end_cip_first_neighbor(b).is_none() {
            return;
        }
        if !g.check_stereochemistry(b) {
            for a in to_mirror {
                super::atom::mirror_coordinates(a, b, &mut g.atoms, &g.bonds);
            }
        }
    }
}

pub(super) fn find_template(g: &mut Graph, rings: &[RingIndex]) -> bool {
    // CoordGen✔️✔️: bool CoordgenFragmentBuilder::findTemplate(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerRing*>& rings) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> allAtoms =
    // CoordGen✔️✔️:         rings[0]->_atoms[0]->fragment->getAtoms();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     bool foundTemplate = false;
    // CoordGen✔️✔️:     sketcherMinimizer::loadTemplates();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> atoms;
    // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> bonds;
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, bool> isVisited;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<int> oldIndices;
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* r : rings) {
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* a : r->_atoms) {
    // CoordGen✔️✔️:             if (!isVisited[a]) {
    // CoordGen✔️✔️:                 isVisited[a] = true;
    // CoordGen✔️✔️:                 oldIndices.push_back(a->_generalUseN);
    // CoordGen✔️✔️:                 a->_generalUseN = static_cast<int>(atoms.size());
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 atoms.push_back(a);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* r : rings) {
    // CoordGen✔️✔️:         for (sketcherMinimizerBond* b : r->_bonds) {
    // CoordGen✔️✔️:             bool found = false;
    // CoordGen✔️✔️:             for (sketcherMinimizerBond* b2 : bonds) {
    // CoordGen✔️✔️:                 if (b2 == b) {
    // CoordGen✔️✔️:                     found = true;
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!found) {
    // CoordGen✔️✔️:                 bonds.push_back(b);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     vector<unsigned int> mapping;
    // CoordGen✔️✔️:     for (auto& temp : sketcherMinimizer::m_templates.getTemplates()) {
    // CoordGen✔️✔️:         foundTemplate = sketcherMinimizer::compare(atoms, bonds, temp, mapping);
    // CoordGen✔️✔️:         if (foundTemplate) {
    // CoordGen✔️✔️:             if (!atoms.empty()) {
    // CoordGen✔️✔️:                 atoms[0]->fragment->isTemplated = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
    // CoordGen✔️✔️:                 atoms[i]->setCoordinates(temp->_atoms[mapping[i]]->coordinates *
    // CoordGen✔️✔️:                                          bondLength);
    // CoordGen✔️✔️:                 atoms[i]->rigid = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (sketcherMinimizerRing* r : rings) {
    // CoordGen✔️✔️:                 r->coordinatesGenerated = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < oldIndices.size(); i++) {
    // CoordGen✔️✔️:         atoms[i]->_generalUseN = oldIndices[i];
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return foundTemplate;
    // CoordGen✔️✔️: }
    // Behavior/cost: source first template and ring/atom/bond encounter order,
    // general_n save/restore and rounded coordinate writes; same map/scans.
    // Preserve the source evaluation/preconditions even though allAtoms is
    // otherwise unused: an empty ring input must not become false success.
    let first_atom = g.rings[rings[0]].atoms[0];
    let fragment = g.atoms[first_atom.0]
        .fragment
        .expect("source template fragment");
    let _all_atoms = g.fragments[fragment].atoms.clone();
    let templates = super::templates::load_templates();
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut visited = BTreeMap::new();
    let mut old_indices = Vec::new();
    for &r in rings {
        for &a in &g.rings[r].atoms {
            if !*visited.entry(a).or_insert(false) {
                visited.insert(a, true);
                old_indices.push(g.atoms[a.0].general_n);
                g.atoms[a.0].general_n = atoms.len() as i32;
                atoms.push(a);
            }
        }
    }
    for &r in rings {
        for &b in &g.rings[r].bonds {
            if !bonds.contains(&b) {
                bonds.push(b);
            }
        }
    }
    let mut mapping = Vec::new();
    let mut found = false;
    for template in templates {
        found = super::templates::compare(g, &atoms, &bonds, template, &mut mapping);
        if found {
            if !atoms.is_empty() {
                let f = g.atoms[atoms[0].0].fragment.expect("source ring fragment");
                g.fragments[f].templated = true;
            }
            for (i, &a) in atoms.iter().enumerate() {
                let ta = template.graph.components[template.component.0].atoms[mapping[i] as usize];
                g.atoms[a.0].set_coordinates(template.graph.atoms[ta.0].coordinates * BOND_LENGTH);
                g.atoms[a.0].rigid = true;
            }
            for &r in rings {
                g.rings[r].coordinates_generated = true;
            }
            break;
        }
    }
    for (i, old) in old_indices.into_iter().enumerate() {
        g.atoms[atoms[i].0].general_n = old;
    }
    found
}

pub(super) fn initialize_ring_neighbor_variables(
    g: &Graph,
    atom: AtomIndex,
    start: &mut Point,
    ordered: &mut Vec<AtomIndex>,
    angles: &mut Vec<f32>,
) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::
    // CoordGen✔️✔️:     initializeVariablesForNeighboursCoordinatesRingAtom(
    // CoordGen✔️✔️:         const sketcherMinimizerAtom* atom, set<sketcherMinimizerAtom*>&,
    // CoordGen✔️✔️:         sketcherMinimizerPointF& startCoordinates,
    // CoordGen✔️✔️:         vector<sketcherMinimizerAtom*>& orderedNeighbors,
    // CoordGen✔️✔️:         vector<float>& angles) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<pair<float, sketcherMinimizerAtom*>> ringNeighboursAndAngles;
    // CoordGen✔️✔️:     orderedNeighbors.clear();
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* neigh : atom->neighbors) {
    // CoordGen✔️✔️:         if (sketcherMinimizer::sameRing(neigh, atom)) {
    // CoordGen✔️✔️:             float ang = atan2(neigh->coordinates.y() - atom->coordinates.y(),
    // CoordGen✔️✔️:                               neigh->coordinates.x() - atom->coordinates.x());
    // CoordGen✔️✔️:             if (ang < 0) {
    // CoordGen✔️✔️:                 ang += static_cast<float>(2 * M_PI);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             pair<float, sketcherMinimizerAtom*> pairToAdd(ang, neigh);
    // CoordGen✔️✔️:             ringNeighboursAndAngles.push_back(pairToAdd);
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             orderedNeighbors.push_back(neigh);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen❗✔️:     stable_sort(ringNeighboursAndAngles.begin(), ringNeighboursAndAngles.end());
    // CoordGen✔️✔️:     vector<float> gaps;
    // CoordGen✔️✔️:     vector<float> scaledGaps;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < ringNeighboursAndAngles.size(); i++) {
    // CoordGen✔️✔️:         int next = (i + 1) % ringNeighboursAndAngles.size();
    // CoordGen✔️✔️:         float gap = ringNeighboursAndAngles[next].first -
    // CoordGen✔️✔️:                     ringNeighboursAndAngles[i].first;
    // CoordGen✔️✔️:         if (gap < 0) {
    // CoordGen✔️✔️:             gap += static_cast<float>(2 * M_PI);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         gaps.push_back(gap);
    // CoordGen✔️✔️:         bool rin = false;
    // CoordGen✔️✔️:         float mid = ringNeighboursAndAngles[i].first + gap * 0.5f;
    // CoordGen✔️✔️:         float sine = sin(-mid);
    // CoordGen✔️✔️:         float cosine = cos(-mid);
    // CoordGen✔️✔️:         sketcherMinimizerPointF p(bondLength * 0.1f, 0);
    // CoordGen✔️✔️:         p.rotate(sine, cosine);
    // CoordGen✔️✔️:         sketcherMinimizerPointF point = atom->coordinates + p;
    // CoordGen✔️✔️:         vector<sketcherMinimizerRing*> rings = atom->getFragment()->getRings();
    // CoordGen✔️✔️:         for (sketcherMinimizerRing* r : rings) {
    // CoordGen✔️✔️:             if (r->isMacrocycle()) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (r->contains(point)) {
    // CoordGen✔️✔️:                 rin = true;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float scaledGap = gap;
    // CoordGen✔️✔️:         if (gap > M_PI) {
    // CoordGen✔️✔️:             scaledGap *= 10.f;
    // CoordGen✔️✔️:         } else if (rin) {
    // CoordGen✔️✔️:             scaledGap *= 0.2f;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         scaledGaps.push_back(scaledGap);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     int bestI = 0;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < gaps.size(); i++) {
    // CoordGen✔️✔️:         if (scaledGaps[i] > scaledGaps[bestI]) {
    // CoordGen✔️✔️:             bestI = i;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     angles.clear();
    // CoordGen✔️✔️:     float biggestGap = gaps[bestI];
    // CoordGen✔️✔️:     startCoordinates = ringNeighboursAndAngles[bestI].second->getCoordinates() -
    // CoordGen✔️✔️:                        atom->getCoordinates();
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < orderedNeighbors.size(); i++) {
    // CoordGen✔️✔️:         angles.push_back(-biggestGap / (orderedNeighbors.size() + 1));
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: all source gap scoring/order/strict ties and f32 trig retained with actual stable Atom-address secondary sort keys; same sorting and nested ring geometry scans.
    let mut ring_neighbors = Vec::new();
    ordered.clear();
    for &neighbor in &g.atoms[atom.0].neighbors {
        if super::atom::share_a_ring(neighbor, atom, &g.atoms, &g.rings).is_some() {
            let delta = g.atoms[neighbor.0].coordinates - g.atoms[atom.0].coordinates;
            let mut angle = delta.y.atan2(delta.x);
            if angle < 0.0 {
                angle += (2.0 * std::f64::consts::PI) as f32;
            }
            ring_neighbors.push((angle, neighbor));
        } else {
            ordered.push(neighbor);
        }
    }
    // Source pointer secondary key is the actual stable object address.
    // No allocation-index assumption or additional sorting is used.
    ring_neighbors.sort_by(|a, b| {
        a.0.partial_cmp(&b.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                super::graph::atom_address(a.1, &g.atoms)
                    .cmp(&super::graph::atom_address(b.1, &g.atoms))
            })
    });
    let mut gaps = Vec::new();
    let mut scaled_gaps = Vec::new();
    for i in 0..ring_neighbors.len() {
        let next = (i + 1) % ring_neighbors.len();
        let mut gap = ring_neighbors[next].0 - ring_neighbors[i].0;
        if gap < 0.0 {
            gap += (2.0 * std::f64::consts::PI) as f32;
        }
        gaps.push(gap);
        let mut inside = false;
        let mid = ring_neighbors[i].0 + gap * 0.5_f32;
        let sine = (-mid).sin();
        let cosine = (-mid).cos();
        let mut p = Point::new(BOND_LENGTH * 0.1_f32, 0.0);
        p.rotate(sine, cosine);
        let point = g.atoms[atom.0].coordinates + p;
        let f = g.atoms[atom.0].fragment.expect("source ring atom fragment");
        for &r in &g.fragments[f].rings {
            if g.rings[r].is_macrocycle() {
                continue;
            }
            if g.rings[r].contains(point, &g.atoms, &g.bonds) {
                inside = true;
                break;
            }
        }
        let mut scaled = gap;
        if gap as f64 > std::f64::consts::PI {
            scaled *= 10.0;
        } else if inside {
            scaled *= 0.2_f32;
        }
        scaled_gaps.push(scaled);
    }
    let mut best = 0;
    for i in 0..gaps.len() {
        if scaled_gaps[i] > scaled_gaps[best] {
            best = i;
        }
    }
    angles.clear();
    let biggest = gaps[best];
    *start = g.atoms[ring_neighbors[best].1.0].coordinates - g.atoms[atom.0].coordinates;
    for _ in 0..ordered.len() {
        angles.push(-biggest / (ordered.len() + 1) as f32);
    }
}

pub(super) fn initialize_neighbor_variables(
    g: &mut Graph,
    atom: AtomIndex,
    visited: &BTreeSet<AtomIndex>,
    start: &mut Point,
    ordered: &mut Vec<AtomIndex>,
    angles: &mut Vec<f32>,
    even_angles: bool,
) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::initializeVariablesForNeighboursCoordinates(
    // CoordGen✔️✔️:     sketcherMinimizerAtom* atom, set<sketcherMinimizerAtom*>& isAtomVisited,
    // CoordGen✔️✔️:     sketcherMinimizerPointF& startCoordinates,
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*>& orderedNeighbors,
    // CoordGen✔️✔️:     vector<float>& angles) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (!atom->rings.empty()) {
    // CoordGen✔️✔️:         return initializeVariablesForNeighboursCoordinatesRingAtom(
    // CoordGen✔️✔️:             atom, isAtomVisited, startCoordinates, orderedNeighbors, angles);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     orderedNeighbors.clear();
    // CoordGen✔️✔️:     if (atom->neighbors.size() != 4) {
    // CoordGen✔️✔️:         orderedNeighbors = atom->neighbors;
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         vector<sketcherMinimizerAtomPriority> atomPriorities;
    // CoordGen✔️✔️:         for (auto& neighbor : atom->neighbors) {
    // CoordGen✔️✔️:             sketcherMinimizerAtomPriority p;
    // CoordGen✔️✔️:             p.a = neighbor;
    // CoordGen✔️✔️:             atomPriorities.push_back(p);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerAtom::orderAtomPriorities(atomPriorities, atom);
    // CoordGen✔️✔️:         for (sketcherMinimizerAtomPriority ap : atomPriorities) {
    // CoordGen✔️✔️:             orderedNeighbors.push_back(ap.a);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     unsigned int startN = 0;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < orderedNeighbors.size(); i++) {
    // CoordGen✔️✔️:         if (isAtomVisited.find(orderedNeighbors[i]) != isAtomVisited.end()) {
    // CoordGen✔️✔️:             startCoordinates =
    // CoordGen✔️✔️:                 orderedNeighbors[i]->getCoordinates() - atom->getCoordinates();
    // CoordGen✔️✔️:             startN = i;
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < startN; i++) {
    // CoordGen✔️✔️:         orderedNeighbors.push_back(orderedNeighbors.at(0));
    // CoordGen✔️✔️:         orderedNeighbors.erase(orderedNeighbors.begin());
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     angles = neighborsAnglesAtCenter(atom);
    // CoordGen✔️✔️: }
    // Behavior/cost: same source four-neighbor priority routine and queue rotation; ring ties use actual Atom addresses; same bounded buffers and traversal.
    if !g.atoms[atom.0].rings.is_empty() {
        initialize_ring_neighbor_variables(g, atom, start, ordered, angles);
        return;
    }
    ordered.clear();
    if g.atoms[atom.0].neighbors.len() != 4 {
        *ordered = g.atoms[atom.0].neighbors.clone();
    } else {
        let mut priorities = Vec::new();
        for &neighbor in &g.atoms[atom.0].neighbors {
            priorities.push(super::cip::AtomPriority {
                atom: neighbor,
                priority: 0,
            });
        }
        // orderAtomPriorities reads atom identities and sets weights; priority
        // is not read on this source call path.
        g.order_atom_priorities(&mut priorities, atom);
        for p in priorities {
            ordered.push(p.atom);
        }
    }
    let mut start_n = 0;
    for i in 0..ordered.len() {
        if visited.contains(&ordered[i]) {
            *start = g.atoms[ordered[i].0].coordinates - g.atoms[atom.0].coordinates;
            start_n = i;
            break;
        }
    }
    for _ in 0..start_n {
        ordered.push(ordered[0]);
        ordered.remove(0);
    }
    *angles = neighbors_angles(g, atom, even_angles);
}

pub(super) fn generate_neighbor_coordinates(
    g: &mut Graph,
    queue: &mut std::collections::VecDeque<AtomIndex>,
    visited: &mut BTreeSet<AtomIndex>,
    fragment: FragmentIndex,
    even_angles: bool,
) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::generateCoordinatesNeighborsOfFirstAtomInQueue(
    // CoordGen✔️✔️:     queue<sketcherMinimizerAtom*>& atomQueue,
    // CoordGen✔️✔️:     set<sketcherMinimizerAtom*>& isAtomVisited,
    // CoordGen✔️✔️:     const sketcherMinimizerFragment* fragment) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     sketcherMinimizerAtom* at = atomQueue.front();
    // CoordGen✔️✔️:     atomQueue.pop();
    // CoordGen✔️✔️:     sketcherMinimizerPointF initialCoords(-bondLength, 0.f);
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> orderedNeighbors;
    // CoordGen✔️✔️:     vector<float> angles;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     initializeVariablesForNeighboursCoordinates(
    // CoordGen✔️✔️:         at, isAtomVisited, initialCoords, orderedNeighbors, angles);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < orderedNeighbors.size(); i++) {
    // CoordGen✔️✔️:         int n = i;
    // CoordGen✔️✔️:         sketcherMinimizerAtom* neigh = orderedNeighbors[n];
    // CoordGen✔️✔️:         if (isAtomVisited.find(neigh) != isAtomVisited.end()) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float s = sin(angles[n]);
    // CoordGen✔️✔️:         float c = cos(angles[n]);
    // CoordGen✔️✔️:         initialCoords.rotate(s, c);
    // CoordGen✔️✔️:         neigh->setCoordinates(at->coordinates + initialCoords);
    // CoordGen✔️✔️:         if (neigh->fragment == fragment) {
    // CoordGen✔️✔️:             isAtomVisited.insert(neigh);
    // CoordGen✔️✔️:             atomQueue.push(neigh);
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             neigh->coordinatesSet = false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (at->needsCheckForClashes) {
    // CoordGen✔️✔️:             neigh->needsCheckForClashes = true;
    // CoordGen✔️✔️:             CoordgenMinimizer::checkForClashes(neigh);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (auto& dof : at->fragment->getDofsOfAtom(at)) {
    // CoordGen✔️✔️:             if (dof->getFragment() == fragment) {
    // CoordGen✔️✔️:                 dof->addAtom(neigh);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     avoidZEInversions(at, isAtomVisited);
    // CoordGen✔️✔️:     maybeAddMacrocycleDOF(at);
    // CoordGen✔️✔️:     for (auto& neighbor : at->neighbors) {
    // CoordGen✔️✔️:         if (!sketcherMinimizerAtom::shareARing(at, neighbor) &&
    // CoordGen✔️✔️:             at->getFragment() == neighbor->getFragment()) {
    // CoordGen✔️✔️:             auto* dof = new CoordgenScaleAtomsDOF(at);
    // CoordGen✔️✔️:             dof->addAtom(neighbor);
    // CoordGen✔️✔️:             at->fragment->addDof(dof);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same rotation only for unvisited neighbors, actual clash scorer and DOF propagation/creation order; bounded source vectors and direct indexed borrows, inherited ring sort tie open.
    let atom = queue.pop_front().expect("source nonempty atom queue");
    let mut initial = Point::new(-BOND_LENGTH, 0.0);
    let mut ordered = Vec::new();
    let mut angles = Vec::new();
    initialize_neighbor_variables(
        g,
        atom,
        visited,
        &mut initial,
        &mut ordered,
        &mut angles,
        even_angles,
    );
    for i in 0..ordered.len() {
        let neighbor = ordered[i];
        if visited.contains(&neighbor) {
            continue;
        }
        let sine = angles[i].sin();
        let cosine = angles[i].cos();
        initial.rotate(sine, cosine);
        let coordinates = g.atoms[atom.0].coordinates + initial;
        g.atoms[neighbor.0].set_coordinates(coordinates);
        if g.atoms[neighbor.0].fragment == Some(fragment) {
            visited.insert(neighbor);
            queue.push_back(neighbor);
        } else {
            g.atoms[neighbor.0].coordinates_set = false;
        }
        if g.atoms[atom.0].needs_clash_check {
            g.atoms[neighbor.0].needs_clash_check = true;
            super::minimizer::check_for_clashes(g, neighbor);
        }
        let f = g.atoms[atom.0]
            .fragment
            .expect("source queue atom fragment");
        let count = g.fragments[f].dofs_for_atom.entry(atom).or_default().len();
        for di in 0..count {
            let d = g.fragments[f].dofs_for_atom[&atom][di];
            if g.dofs[d].fragment == fragment {
                g.add_atom_to_dof(d, neighbor);
            }
        }
    }
    avoid_ze_inversions(g, atom, visited);
    maybe_add_macrocycle_dof(g, atom);
    for i in 0..g.atoms[atom.0].neighbors.len() {
        let neighbor = g.atoms[atom.0].neighbors[i];
        if super::atom::share_a_ring(atom, neighbor, &g.atoms, &g.rings).is_none()
            && g.atoms[atom.0].fragment == g.atoms[neighbor.0].fragment
        {
            let d = g.new_scale_atoms_dof(atom);
            g.add_atom_to_dof(d, neighbor);
            let f = g.atoms[atom.0]
                .fragment
                .expect("source queue atom fragment");
            g.add_dof_to_fragment(f, d);
        }
    }
}

pub(super) fn build_non_ring_atoms(g: &mut Graph, fragment: FragmentIndex, even_angles: bool) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::buildNonRingAtoms(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     set<sketcherMinimizerAtom*> isAtomVisited;
    // CoordGen✔️✔️:     queue<sketcherMinimizerAtom*> q;
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* atom : fragment->getAtoms()) {
    // CoordGen✔️✔️:         if (!atom->getRings().empty()) {
    // CoordGen✔️✔️:             q.push(atom);
    // CoordGen✔️✔️:             isAtomVisited.insert(atom);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (q.empty()) {
    // CoordGen✔️✔️:         if (fragment->getParent()) {
    // CoordGen✔️✔️:             fragment->_bondToParent->getStartAtom()->setCoordinates(
    // CoordGen✔️✔️:                 sketcherMinimizerPointF(-bondLength, 0));
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerAtom* atomToStartFrom =
    // CoordGen✔️✔️:             (fragment->getParent() ? fragment->_bondToParent->getEndAtom()
    // CoordGen✔️✔️:                                    : fragment->getAtoms()[0]);
    // CoordGen✔️✔️:         atomToStartFrom->setCoordinates(sketcherMinimizerPointF(0, 0));
    // CoordGen✔️✔️:         q.push(atomToStartFrom);
    // CoordGen✔️✔️:         isAtomVisited.insert(atomToStartFrom);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     while (!q.empty()) {
    // CoordGen✔️✔️:         generateCoordinatesNeighborsOfFirstAtomInQueue(q, isAtomVisited,
    // CoordGen✔️✔️:                                                        fragment);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same initial ring queue/parent endpoint writes and full queue drain; set queried only for membership, ring-angle ties use actual Atom addresses.
    let mut visited = BTreeSet::new();
    let mut queue = std::collections::VecDeque::new();
    for &a in &g.fragments[fragment].atoms {
        if !g.atoms[a.0].rings.is_empty() {
            queue.push_back(a);
            visited.insert(a);
        }
    }
    if queue.is_empty() {
        if g.fragments[fragment].parent.is_some() {
            let b = g.fragments[fragment]
                .bond_to_parent
                .expect("source parent bond");
            let start = g.bonds[b.0].start;
            g.atoms[start.0].set_coordinates(Point::new(-BOND_LENGTH, 0.0));
        }
        let start = if g.fragments[fragment].parent.is_some() {
            let b = g.fragments[fragment]
                .bond_to_parent
                .expect("source parent bond");
            g.bonds[b.0].end
        } else {
            g.fragments[fragment].atoms[0]
        };
        g.atoms[start.0].set_coordinates(Point::new(0.0, 0.0));
        queue.push_back(start);
        visited.insert(start);
    }
    while !queue.is_empty() {
        generate_neighbor_coordinates(g, &mut queue, &mut visited, fragment, even_angles);
    }
}

pub(super) fn fallback_if_nan_coordinates(g: &mut Graph, fragment: FragmentIndex) {
    // CoordGen✔️✔️: void CoordgenFragmentBuilder::fallbackIfNanCoordinates(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> fragmentAtoms = fragment->getAtoms();
    // CoordGen✔️✔️:     if (CoordgenMinimizer::hasNaNCoordinates(fragmentAtoms) &&
    // CoordGen✔️✔️:         CoordgenMinimizer::hasValid3DCoordinates(fragmentAtoms)) {
    // CoordGen✔️✔️:         CoordgenMinimizer::fallbackOn3DCoordinates(fragmentAtoms);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same copied atom list, conjunction and source fallback helper; no new fallback condition.
    let atoms = g.fragments[fragment].atoms.clone();
    if super::minimizer::has_nan_coordinates(g, &atoms)
        && super::minimizer::has_valid_3d_coordinates(g, &atoms)
    {
        super::minimizer::fallback_on_3d_coordinates(g, &atoms);
    }
}

/// Placement part of source buildRing; coordinate construction is supplied by
/// its regular-polygon or macrocycle branch at the production call site.
pub(super) fn place_ring_coordinates(
    g: &mut Graph,
    ring: RingIndex,
    atoms: &[AtomIndex],
    mut coords: Vec<Point>,
    parent: Option<RingIndex>,
    fusion_atoms: &[AtomIndex],
    fusion_bond: Option<BondIndex>,
) {
    // CoordGen✔️✔️:     if (parent) {
    // CoordGen✔️✔️:         if (fusionAtoms.size() < 2) {
    // CoordGen✔️✔️:             sketcherMinimizerPointF coordinatesOfPivotAtom;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             sketcherMinimizerAtom* pivotAtom = nullptr;
    // CoordGen✔️✔️:             sketcherMinimizerAtom* pivotAtomOnParent = nullptr;
    // CoordGen✔️✔️:             if (!fusionAtoms.empty()) {
    // CoordGen✔️✔️:                 pivotAtom = fusionAtoms.at(0);
    // CoordGen✔️✔️:                 pivotAtomOnParent = fusionAtoms.at(0);
    // CoordGen✔️✔️:             } else {
    // CoordGen✔️✔️:                 assert(fusionBond != nullptr);
    // CoordGen✔️✔️:                 if (find(atoms.begin(), atoms.end(),
    // CoordGen✔️✔️:                          fusionBond->getStartAtom()) != atoms.end()) {
    // CoordGen✔️✔️:                     pivotAtom = fusionBond->getStartAtom();
    // CoordGen✔️✔️:                     pivotAtomOnParent = fusionBond->getEndAtom();
    // CoordGen✔️✔️:                 } else {
    // CoordGen✔️✔️:                     pivotAtom = fusionBond->getEndAtom();
    // CoordGen✔️✔️:                     pivotAtomOnParent = fusionBond->getStartAtom();
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             assert(find(atoms.begin(), atoms.end(), pivotAtom) != atoms.end());
    // CoordGen✔️✔️:             assert(parent->containsAtom(pivotAtomOnParent));
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
    // CoordGen✔️✔️:                 if (atoms[i] == pivotAtom) {
    // CoordGen✔️✔️:                     coordinatesOfPivotAtom = coords[i];
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             for (auto& coord : coords) {
    // CoordGen✔️✔️:                 coord -= coordinatesOfPivotAtom;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             sketcherMinimizerPointF center =
    // CoordGen✔️✔️:                 accumulate(coords.begin(), coords.end(),
    // CoordGen✔️✔️:                            sketcherMinimizerPointF(0, 0)) /
    // CoordGen✔️✔️:                 coords.size();
    // CoordGen✔️✔️:             center.normalize();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             sketcherMinimizerPointF neighborsMean(0.f, 0.f);
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* neighbor :
    // CoordGen✔️✔️:                  pivotAtomOnParent->neighbors) {
    // CoordGen✔️✔️:                 if (parent->containsAtom(neighbor)) {
    // CoordGen✔️✔️:                     neighborsMean += neighbor->getCoordinates();
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             neighborsMean *= 0.5;
    // CoordGen✔️✔️:             sketcherMinimizerPointF pivotAtomCoordinates =
    // CoordGen✔️✔️:                 pivotAtomOnParent->getCoordinates();
    // CoordGen✔️✔️:             sketcherMinimizerPointF direction =
    // CoordGen✔️✔️:                 pivotAtomCoordinates - neighborsMean;
    // CoordGen✔️✔️:             direction.normalize();
    // CoordGen✔️✔️:             sketcherMinimizerPointF bondVector(0.f, 0.f);
    // CoordGen✔️✔️:             if (fusionBond != nullptr) {
    // CoordGen✔️✔️:                 bondVector = direction * bondLength;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (auto& coord : coords) {
    // CoordGen✔️✔️:                 sketcherMinimizerPointF coordinates = coord;
    // CoordGen✔️✔️:                 coordinates.rotate(center.y(), center.x());
    // CoordGen✔️✔️:                 coordinates.rotate(-direction.y(), direction.x());
    // CoordGen✔️✔️:                 coord = coordinates + pivotAtomCoordinates + bondVector;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < coords.size(); i++) {
    // CoordGen✔️✔️:                 atoms[i]->setCoordinates(coords[i]);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (fusionBond) {
    // CoordGen✔️✔️:                 // check ZE inversions
    // CoordGen✔️✔️:                 if (!fusionBond->checkStereoChemistry()) {
    // CoordGen✔️✔️:                     for (sketcherMinimizerAtom* atom : atoms) {
    // CoordGen✔️✔️:                         sketcherMinimizerAtom::mirrorCoordinates(atom,
    // CoordGen✔️✔️:                                                                  fusionBond);
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             // build 2 lists of coordinates, mirror of each other.
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             vector<sketcherMinimizerPointF> coords2 = coords;
    // CoordGen✔️✔️:             for (auto& i : coords2) {
    // CoordGen✔️✔️:                 i = sketcherMinimizerPointF(i.x(), -i.y());
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             map<sketcherMinimizerAtom*, sketcherMinimizerPointF> map1, map2;
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
    // CoordGen✔️✔️:                 map1[atoms[i]] = coords[i];
    // CoordGen✔️✔️:                 map2[atoms[i]] = coords2[i];
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             assert(!fusionAtoms.empty());
    // CoordGen✔️✔️:             size_t lastI = fusionAtoms.size() - 1;
    // CoordGen✔️✔️:             sketcherMinimizerPointF mean = (fusionAtoms[0]->coordinates +
    // CoordGen✔️✔️:                                             fusionAtoms[lastI]->coordinates) *
    // CoordGen✔️✔️:                                            0.5;
    // CoordGen✔️✔️:             sketcherMinimizerPointF newMean =
    // CoordGen✔️✔️:                 (map1[fusionAtoms[0]] + map1[fusionAtoms[lastI]]) * 0.5;
    // CoordGen✔️✔️:             sketcherMinimizerPointF v =
    // CoordGen✔️✔️:                 fusionAtoms[lastI]->coordinates - fusionAtoms[0]->coordinates;
    // CoordGen✔️✔️:             float distance = v.length();
    // CoordGen✔️✔️:             if (distance < SKETCHER_EPSILON) {
    // CoordGen✔️✔️:                 distance = SKETCHER_EPSILON;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             float sine = v.y() / distance;
    // CoordGen✔️✔️:             float cosine = v.x() / distance;
    // CoordGen✔️✔️:             sketcherMinimizerPointF newV =
    // CoordGen✔️✔️:                 (map1[fusionAtoms[lastI]] - map1[fusionAtoms[0]]);
    // CoordGen✔️✔️:             float newDistance = newV.length();
    // CoordGen✔️✔️:             float newSine = newV.y() / newDistance;
    // CoordGen✔️✔️:             float newCosine = newV.x() / newDistance;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < atoms.size();
    // CoordGen✔️✔️:                  i++) { // rotate and translate coords
    // CoordGen✔️✔️:                 sketcherMinimizerPointF d = coords[i] - newMean;
    // CoordGen✔️✔️:                 d.rotate(newSine, newCosine);
    // CoordGen✔️✔️:                 d.rotate(-sine, cosine);
    // CoordGen✔️✔️:                 coords[i] = mean + d;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             newV = (map2[fusionAtoms[lastI]] - map2[fusionAtoms[0]]);
    // CoordGen✔️✔️:             newMean = (map2[fusionAtoms[0]] + map2[fusionAtoms[lastI]]) * 0.5;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             newDistance = newV.length();
    // CoordGen✔️✔️:             newSine = newV.y() / newDistance;
    // CoordGen✔️✔️:             newCosine = newV.x() / newDistance;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < atoms.size();
    // CoordGen✔️✔️:                  i++) { // rotate and translate coords2
    // CoordGen✔️✔️:                 sketcherMinimizerPointF d = coords2[i] - newMean;
    // CoordGen✔️✔️:                 d.rotate(newSine, newCosine);
    // CoordGen✔️✔️:                 d.rotate(-sine, cosine);
    // CoordGen✔️✔️:                 coords2[i] = mean + d;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             // pick the list of coordinates that will place the ring outside the
    // CoordGen✔️✔️:             // parent i.e further away from its center.
    // CoordGen✔️✔️:             sketcherMinimizerPointF center = parent->findCenter();
    // CoordGen✔️✔️:             map<sketcherMinimizerAtom*, bool> fusionMap;
    // CoordGen✔️✔️:             for (auto fusionAtom : fusionAtoms) {
    // CoordGen✔️✔️:                 fusionMap[fusionAtom] = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             float distance1 = 0.f, distance2 = 0.f;
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
    // CoordGen✔️✔️:                 if (fusionMap[atoms[i]]) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 sketcherMinimizerPointF v1 = coords[i] - center;
    // CoordGen✔️✔️:                 sketcherMinimizerPointF v2 = coords2[i] - center;
    // CoordGen✔️✔️:                 distance1 += v1.length();
    // CoordGen✔️✔️:                 distance2 += v2.length();
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             vector<sketcherMinimizerPointF>* targetCoords = &coords;
    // CoordGen✔️✔️:             if (distance1 < distance2) {
    // CoordGen✔️✔️:                 targetCoords = &coords2;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
    // CoordGen✔️✔️:                 atoms[i]->setCoordinates((*targetCoords)[i]);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < coords.size(); i++) {
    // CoordGen✔️✔️:             atoms[i]->setCoordinates(coords[i]);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // Behavior/cost: source two orientation lists and outward distance sum,
    // spiro/bond pivot placement and stereo mirror order. Typed map keys are
    // lookup-only here; vector loops preserve exact atom order and costs.
    if let Some(parent) = parent {
        if fusion_atoms.len() < 2 {
            let (pivot, parent_pivot) = if let Some(&a) = fusion_atoms.first() {
                (a, a)
            } else {
                let b = &g.bonds[fusion_bond.expect("source fusion bond").0];
                if atoms.contains(&b.start) {
                    (b.start, b.end)
                } else {
                    (b.end, b.start)
                }
            };
            assert!(atoms.contains(&pivot));
            assert!(g.rings[parent].contains_atom(parent_pivot));
            let mut pivot_coordinates = Point::new(0.0, 0.0);
            for (i, &a) in atoms.iter().enumerate() {
                if a == pivot {
                    pivot_coordinates = coords[i];
                    break;
                }
            }
            for p in &mut coords {
                *p -= pivot_coordinates;
            }
            let mut center = Point::new(0.0, 0.0);
            for &p in &coords {
                center += p;
            }
            center /= coords.len() as f32;
            center.normalize();
            let mut neighbor_mean = Point::new(0.0, 0.0);
            for &neighbor in &g.atoms[parent_pivot.0].neighbors {
                if g.rings[parent].contains_atom(neighbor) {
                    neighbor_mean += g.atoms[neighbor.0].coordinates;
                }
            }
            neighbor_mean *= 0.5;
            let pivot_coordinates = g.atoms[parent_pivot.0].coordinates;
            let mut direction = pivot_coordinates - neighbor_mean;
            direction.normalize();
            let mut bond_vector = Point::new(0.0, 0.0);
            if fusion_bond.is_some() {
                bond_vector = direction * BOND_LENGTH;
            }
            for p in &mut coords {
                let mut coordinates = *p;
                coordinates.rotate(center.y, center.x);
                coordinates.rotate(-direction.y, direction.x);
                *p = coordinates + pivot_coordinates + bond_vector;
            }
            for (i, &a) in atoms.iter().enumerate() {
                g.atoms[a.0].set_coordinates(coords[i]);
            }
            if let Some(b) = fusion_bond {
                if !g.check_stereochemistry(b) {
                    for &a in atoms {
                        super::atom::mirror_coordinates(a, b, &mut g.atoms, &g.bonds);
                    }
                }
            }
        } else {
            let mut coords2 = coords.clone();
            for p in &mut coords2 {
                *p = Point::new(p.x, -p.y);
            }
            let mut map1 = BTreeMap::new();
            let mut map2 = BTreeMap::new();
            for (i, &a) in atoms.iter().enumerate() {
                map1.insert(a, coords[i]);
                map2.insert(a, coords2[i]);
            }
            assert!(!fusion_atoms.is_empty());
            let last = fusion_atoms.len() - 1;
            let mean = (g.atoms[fusion_atoms[0].0].coordinates
                + g.atoms[fusion_atoms[last].0].coordinates)
                * 0.5;
            let mut new_mean = (map1[&fusion_atoms[0]] + map1[&fusion_atoms[last]]) * 0.5;
            let v =
                g.atoms[fusion_atoms[last].0].coordinates - g.atoms[fusion_atoms[0].0].coordinates;
            let mut distance = v.length();
            if distance < super::maths::EPSILON {
                distance = super::maths::EPSILON;
            }
            let sine = v.y / distance;
            let cosine = v.x / distance;
            let mut new_v = map1[&fusion_atoms[last]] - map1[&fusion_atoms[0]];
            let mut new_distance = new_v.length();
            let mut new_sine = new_v.y / new_distance;
            let mut new_cosine = new_v.x / new_distance;
            for p in &mut coords {
                let mut d = *p - new_mean;
                d.rotate(new_sine, new_cosine);
                d.rotate(-sine, cosine);
                *p = mean + d;
            }
            new_v = map2[&fusion_atoms[last]] - map2[&fusion_atoms[0]];
            new_mean = (map2[&fusion_atoms[0]] + map2[&fusion_atoms[last]]) * 0.5;
            new_distance = new_v.length();
            new_sine = new_v.y / new_distance;
            new_cosine = new_v.x / new_distance;
            for p in &mut coords2 {
                let mut d = *p - new_mean;
                d.rotate(new_sine, new_cosine);
                d.rotate(-sine, cosine);
                *p = mean + d;
            }
            let center = g.rings[parent].find_center(&g.atoms);
            let mut fusion_map = BTreeMap::new();
            for &a in fusion_atoms {
                fusion_map.insert(a, true);
            }
            let mut distance1 = 0.0_f32;
            let mut distance2 = 0.0_f32;
            for (i, &a) in atoms.iter().enumerate() {
                if *fusion_map.entry(a).or_insert(false) {
                    continue;
                }
                distance1 += (coords[i] - center).length();
                distance2 += (coords2[i] - center).length();
            }
            let target = if distance1 < distance2 {
                &coords2
            } else {
                &coords
            };
            for (i, &a) in atoms.iter().enumerate() {
                g.atoms[a.0].set_coordinates(target[i]);
            }
        }
    } else {
        for (i, &a) in atoms.iter().enumerate() {
            g.atoms[a.0].set_coordinates(coords[i]);
        }
    }
    // CoordGen✔️✔️:     ring->coordinatesGenerated = true;
    g.rings[ring].coordinates_generated = true;
}
