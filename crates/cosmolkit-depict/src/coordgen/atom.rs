//! CoordGen atom classification and stereochemical state.
use super::cip::{self, AtomPriority};
use super::graph::{Atom, AtomIndex, Bond, BondIndex, Chirality, Graph, RingArena, RingIndex};
use super::maths::{Point, mirror_point, signed_angle};
use std::collections::{BTreeMap, VecDeque};

pub(super) fn share_a_ring(
    a: AtomIndex,
    b: AtomIndex,
    atoms: &[Box<Atom>],
    rings: &RingArena,
) -> Option<RingIndex> {
    // CoordGen✔️✔️: sketcherMinimizerRing*
    // CoordGen✔️✔️: sketcherMinimizerAtom::shareARing(const sketcherMinimizerAtom* atom1,
    // CoordGen✔️✔️:                                   const sketcherMinimizerAtom* atom2)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     /* return a ring shared by the two atoms. return a non-macrocycle if
    // CoordGen✔️✔️:      * possible */
    // CoordGen✔️✔️:     if (atom1->rings.empty()) {
    // CoordGen✔️✔️:         return nullptr;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atom2->rings.empty()) {
    // CoordGen✔️✔️:         return nullptr;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* ring : atom1->rings) {
    // CoordGen✔️✔️:         if (ring->isMacrocycle()) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (sketcherMinimizerRing* ring2 : atom2->rings) {
    // CoordGen✔️✔️:             if (ring == ring2) {
    // CoordGen✔️✔️:                 return ring;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* ring : atom1->rings) {
    // CoordGen✔️✔️:         for (sketcherMinimizerRing* ring2 : atom2->rings) {
    // CoordGen✔️✔️:             if (ring == ring2) {
    // CoordGen✔️✔️:                 return ring;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return nullptr;
    // CoordGen✔️✔️: }
    // Behavior: prefer first nonmacrocycle, then first shared ring. Cost: same
    // ordered nested scans; typed identities replace source pointer equality.
    if atoms[a.0].rings.is_empty() || atoms[b.0].rings.is_empty() {
        return None;
    }
    for &r in &atoms[a.0].rings {
        if !rings[r].is_macrocycle() {
            for &s in &atoms[b.0].rings {
                if r == s {
                    return Some(r);
                }
            }
        }
    }
    for &r in &atoms[a.0].rings {
        for &s in &atoms[b.0].rings {
            if r == s {
                return Some(r);
            }
        }
    }
    None
}

pub(super) fn same_ring_three(
    a: AtomIndex,
    b: AtomIndex,
    c: AtomIndex,
    atoms: &[Box<Atom>],
    rings: &RingArena,
) -> Option<RingIndex> {
    // CoordGen✔️✔️: sketcherMinimizerRing*
    // CoordGen✔️✔️: sketcherMinimizer::sameRing(const sketcherMinimizerAtom* at1,
    // CoordGen✔️✔️:                             const sketcherMinimizerAtom* at2,
    // CoordGen✔️✔️:                             const sketcherMinimizerAtom* at3)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (at1->rings.empty()) {
    // CoordGen✔️✔️:         return nullptr;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (at2->rings.empty()) {
    // CoordGen✔️✔️:         return nullptr;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (at3->rings.empty()) {
    // CoordGen✔️✔️:         return nullptr;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     sketcherMinimizerRing* r = nullptr;
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* ring : at1->rings) {
    // CoordGen✔️✔️:         if (ring->isMacrocycle()) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (sketcherMinimizerRing* ring2 : at2->rings) {
    // CoordGen✔️✔️:             if (ring != ring2) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (sketcherMinimizerRing* ring3 : at3->rings) {
    // CoordGen✔️✔️:                 if (ring3 == ring2) {
    // CoordGen✔️✔️:                     if (!r) {
    // CoordGen✔️✔️:                         r = ring2;
    // CoordGen✔️✔️:                     } else if (ring2->_atoms.size() < r->_atoms.size()) {
    // CoordGen✔️✔️:                         r = ring2;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (sketcherMinimizerRing* ring : at1->rings) {
    // CoordGen✔️✔️:         for (sketcherMinimizerRing* ring2 : at2->rings) {
    // CoordGen✔️✔️:             if (ring != ring2) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (sketcherMinimizerRing* ring3 : at3->rings) {
    // CoordGen✔️✔️:                 if (ring3 == ring2) {
    // CoordGen✔️✔️:                     if (!r) {
    // CoordGen✔️✔️:                         r = ring2;
    // CoordGen✔️✔️:                     } else if (ring2->_atoms.size() < r->_atoms.size()) {
    // CoordGen✔️✔️:                         r = ring2;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return r;
    // CoordGen✔️✔️: }
    // Behavior: preserve both source passes and strict smallest-size ties.
    // Cost: same ordered triple membership scans, no allocation.
    if atoms[a.0].rings.is_empty() || atoms[b.0].rings.is_empty() || atoms[c.0].rings.is_empty() {
        return None;
    }
    let mut best: Option<RingIndex> = None;
    for only_small in [true, false] {
        for &r in &atoms[a.0].rings {
            if only_small && rings[r].is_macrocycle() {
                continue;
            }
            for &s in &atoms[b.0].rings {
                if r != s {
                    continue;
                }
                for &t in &atoms[c.0].rings {
                    if t == s {
                        if best.is_none_or(|best| rings[s].atoms.len() < rings[best].atoms.len()) {
                            best = Some(s);
                        }
                    }
                }
            }
        }
    }
    best
}

impl Atom {
    pub fn set_coordinates(&mut self, coords: Point) {
        // CoordGen✔️✔️: void sketcherMinimizerAtom::setCoordinates(sketcherMinimizerPointF coords)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     coordinates = std::move(coords);
        // CoordGen✔️✔️:     coordinates.round();
        // CoordGen✔️✔️:     coordinatesSet = true;
        // CoordGen✔️✔️: }
        // Behavior/cost: source assignment, two-digit round and flag, O(1).
        self.coordinates = coords;
        self.coordinates.round(2);
        self.coordinates_set = true;
    }
    pub fn can_be_chiral(&self) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerAtom::canBeChiral() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (atomicNumber == 16) {
        // CoordGen✔️✔️:         if (neighbors.size() == 3) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (atomicNumber == 7) {
        // CoordGen✔️✔️:         if (neighbors.size() == 3 || neighbors.size() == 4) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (neighbors.size() != 3 && neighbors.size() != 4) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if ((neighbors.size() + _implicitHs != 4)) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     return true;
        // CoordGen✔️✔️: }
        // Behavior/cost: source S/N exceptions and unsigned neighbor+H test.
        if self.atomic_number == 16 && self.neighbors.len() == 3 {
            return true;
        }
        if self.atomic_number == 7 && matches!(self.neighbors.len(), 3 | 4) {
            return true;
        }
        if self.neighbors.len() != 3 && self.neighbors.len() != 4 {
            return false;
        }
        self.neighbors.len().wrapping_add(self.implicit_hs as usize) == 4
    }
    pub fn bond_to(&self, atom: AtomIndex) -> Option<BondIndex> {
        // CoordGen✔️✔️: sketcherMinimizerBond*
        // CoordGen✔️✔️: sketcherMinimizerAtom::bondTo(sketcherMinimizerAtom* at) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < neighbors.size(); i++) {
        // CoordGen✔️✔️:         if (neighbors[i] == at) {
        // CoordGen✔️✔️:             return bonds[i];
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return nullptr;
        // CoordGen✔️✔️: }
        // Behavior/cost: same first ordered neighbor match and bond lookup.
        for i in 0..self.neighbors.len() {
            if self.neighbors[i] == atom {
                return Some(self.bonds[i]);
            }
        }
        None
    }
    pub fn has_valid_3d_coordinates(&self) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerAtom::hasValid3DCoordinates() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return (m_x3D < INVALID_COORDINATES && m_y3D < INVALID_COORDINATES &&
        // CoordGen✔️✔️:             m_z3D < INVALID_COORDINATES);
        // CoordGen✔️✔️: }
        // Behavior: strict upper bounds only, including source acceptance of
        // negative infinity. Cost: same three scalar comparisons.
        self.xyz[0] < 10_000_001.0 && self.xyz[1] < 10_000_001.0 && self.xyz[2] < 10_000_001.0
    }
}

pub(super) fn clockwise_ordered_neighbors(a: AtomIndex, atoms: &[Box<Atom>]) -> Vec<AtomIndex> {
    // CoordGen❗✔️: vector<sketcherMinimizerAtom*>
    // CoordGen❗✔️: sketcherMinimizerAtom::clockwiseOrderedNeighbors() const
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     vector<pair<float, sketcherMinimizerAtom*>> rankedNeighbors;
    // CoordGen❗✔️:     rankedNeighbors.reserve(neighbors.size());
    // CoordGen❗✔️:     for (auto&& neighbor : neighbors) {
    // CoordGen❗✔️:         float newAngle = sketcherMinimizerMaths::signedAngle(
    // CoordGen❗✔️:             neighbors[0]->coordinates, coordinates, neighbor->coordinates);
    // CoordGen❗✔️:         if (std::isnan(newAngle)) {
    // CoordGen❗✔️:             newAngle = 361;
    // CoordGen❗✔️:         } else if (newAngle < 0) {
    // CoordGen❗✔️:             newAngle += 360;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         rankedNeighbors.emplace_back(newAngle, neighbor);
    // CoordGen❗✔️:     }
    // CoordGen❗✔️:     std::sort(rankedNeighbors.begin(), rankedNeighbors.end());
    // CoordGen❗✔️:     vector<sketcherMinimizerAtom*> orderedNeighs;
    // CoordGen❗✔️:     orderedNeighs.reserve(neighbors.size());
    // CoordGen❗✔️:     for (const auto& rankedNeighbor : rankedNeighbors) {
    // CoordGen❗✔️:         orderedNeighs.push_back(rankedNeighbor.second);
    // CoordGen❗✔️:     }
    // CoordGen❗✔️:     return orderedNeighs;
    // CoordGen❗✔️: }
    // Behavior: source signed-angle sanitization and pair sorting. Same-angle
    // ties compare the real stable Atom addresses, not handles. Cost: same O(d log d) buffers.
    let atom = &atoms[a.0];
    let mut ranked = Vec::with_capacity(atom.neighbors.len());
    for &n in &atom.neighbors {
        let mut angle = signed_angle(
            atoms[atom.neighbors[0].0].coordinates,
            atom.coordinates,
            atoms[n.0].coordinates,
        );
        if angle.is_nan() {
            angle = 361.0;
        } else if angle < 0.0 {
            angle += 360.0;
        }
        ranked.push((angle, n));
    }
    ranked.sort_unstable_by(|a, b| {
        a.0.partial_cmp(&b.0).expect("NaN replaced").then_with(|| {
            super::graph::atom_address(a.1, atoms).cmp(&super::graph::atom_address(b.1, atoms))
        })
    });
    ranked.into_iter().map(|(_, a)| a).collect()
}

pub(super) fn single_addition_vector(
    a: AtomIndex,
    atoms: &[Box<Atom>],
    rings: &RingArena,
) -> Point {
    // CoordGen✔️✔️: sketcherMinimizerPointF sketcherMinimizerAtom::getSingleAdditionVector() const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     sketcherMinimizerPointF out(0.f, 0.f);
    // CoordGen✔️✔️:     float totalf = 0.f;
    // CoordGen✔️✔️:     if (!neighbors.empty()) {
    // CoordGen✔️✔️:         for (auto neighbor : neighbors) {
    // CoordGen✔️✔️:             float f = 1.f;
    // CoordGen✔️✔️:             if (sketcherMinimizer::sameRing(this, neighbor)) {
    // CoordGen✔️✔️:                 f = 4.f;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             out += f * (neighbor->coordinates - coordinates);
    // CoordGen✔️✔️:             totalf += f;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         out /= totalf;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     out *= -1;
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior: source ring weights and sequential accumulation; empty zero
    // is negated as source, retaining signed zero. Cost: same degree/ring scans.
    let atom = &atoms[a.0];
    let mut out = Point::default();
    let mut total = 0.0;
    if !atom.neighbors.is_empty() {
        for &n in &atom.neighbors {
            let f = if share_a_ring(a, n, atoms, rings).is_some() {
                4.0
            } else {
                1.0
            };
            out += f * (atoms[n.0].coordinates - atom.coordinates);
            total += f;
        }
        out /= total;
    }
    out *= -1;
    out
}

pub(super) fn addition_vector_of_group(group: &[AtomIndex], atoms: &[Box<Atom>]) -> Point {
    // CoordGen✔️✔️: sketcherMinimizerPointF sketcherMinimizerAtom::getSingleAdditionVector(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerAtom*>& ats)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     sketcherMinimizerPointF out(0.f, 0.f);
    // CoordGen✔️✔️:     int n = 0;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < ats.size(); i++) {
    // CoordGen✔️✔️:         sketcherMinimizerAtom* at = ats[i];
    // CoordGen✔️✔️:         for (unsigned int j = 0; j < at->neighbors.size(); j++) {
    // CoordGen✔️✔️:             sketcherMinimizerAtom* ne = at->neighbors[j];
    // CoordGen✔️✔️:             if (ne->neighbors.size() > 1 &&
    // CoordGen✔️✔️:                 find(ats.begin(), ats.end(), ne) == ats.end()) {
    // CoordGen✔️✔️:                 out += ne->coordinates - at->coordinates;
    // CoordGen✔️✔️:                 n++;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (n > 0) {
    // CoordGen✔️✔️:         out /= n;
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         return sketcherMinimizerPointF(50, 0);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     out *= -1;
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior: same external nonterminal neighbors, count and fallback.
    // Cost: same group/degree/membership nested scans, no extra state.
    let mut out = Point::default();
    let mut n = 0;
    for &a in group {
        for &neighbor in &atoms[a.0].neighbors {
            if atoms[neighbor.0].neighbors.len() > 1 && !group.contains(&neighbor) {
                out += atoms[neighbor.0].coordinates - atoms[a.0].coordinates;
                n += 1;
            }
        }
    }
    if n > 0 {
        out /= n;
    } else {
        return Point::new(50.0, 0.0);
    }
    out *= -1;
    out
}

pub(super) fn is_metal(n: u32) -> bool {
    // CoordGen✔️✔️: bool sketcherMinimizerAtom::isMetal(const unsigned int atomicNumber)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (atomicNumber >= 3 && atomicNumber <= 4) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 11 && atomicNumber <= 12) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 19 && atomicNumber <= 20) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 37 && atomicNumber <= 38) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 55 && atomicNumber <= 56) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 87 && atomicNumber <= 88) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (atomicNumber >= 21 && atomicNumber <= 30) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 39 && atomicNumber <= 48) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 72 && atomicNumber <= 80) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 104 && atomicNumber <= 112) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 57 && atomicNumber <= 71) {
    // CoordGen✔️✔️:         return true; // lanthanoids
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber >= 89 && atomicNumber <= 103) {
    // CoordGen✔️✔️:         return true; // actinoids
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 13) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 31) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 49) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 81) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 32) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 50) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 82) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 51) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 83) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomicNumber == 84) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return false;
    // CoordGen✔️✔️: }
    // Behavior/cost: exact source ranges and individual element membership,
    // including source treatment of selected metalloids. Fixed switch.
    matches!(n,3..=4|11..=12|19..=20|37..=38|55..=56|87..=88|21..=30|39..=48|72..=80|104..=112|57..=71|89..=103|13|31|49|81|32|50|82|51|83|84)
}

pub(super) fn mirror_coordinates(
    a: AtomIndex,
    b: BondIndex,
    atoms: &mut [Box<Atom>],
    bonds: &[Bond],
) {
    // CoordGen✔️✔️: void sketcherMinimizerAtom::mirrorCoordinates(sketcherMinimizerAtom* at,
    // CoordGen✔️✔️:                                               const sketcherMinimizerBond* bond)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     at->setCoordinates(sketcherMinimizerMaths::mirrorPoint(
    // CoordGen✔️✔️:         at->getCoordinates(), bond->getStartAtom()->getCoordinates(),
    // CoordGen✔️✔️:         bond->getEndAtom()->getCoordinates()));
    // CoordGen✔️✔️: }
    // Behavior/cost: same mirror helper then rounding setter, constant work.
    let bond = &bonds[b.0];
    let p = mirror_point(
        atoms[a.0].coordinates,
        atoms[bond.start.0].coordinates,
        atoms[bond.end.0].coordinates,
    );
    atoms[a.0].set_coordinates(p);
}

pub(super) fn submolecule(
    a: AtomIndex,
    excluded: AtomIndex,
    atoms: &[Box<Atom>],
) -> Vec<AtomIndex> {
    // CoordGen✔️✔️: vector<sketcherMinimizerAtom*>
    // CoordGen✔️✔️: sketcherMinimizerAtom::getSubmolecule(sketcherMinimizerAtom* excludedAtom)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> subMolecule;
    // CoordGen✔️✔️:     queue<sketcherMinimizerAtom*> q;
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, bool> isVisited;
    // CoordGen✔️✔️:     isVisited[excludedAtom] = true;
    // CoordGen✔️✔️:     q.push(this);
    // CoordGen✔️✔️:     isVisited[this] = true;
    // CoordGen✔️✔️:     while (!q.empty()) {
    // CoordGen✔️✔️:         sketcherMinimizerAtom* atom = q.front();
    // CoordGen✔️✔️:         subMolecule.push_back(atom);
    // CoordGen✔️✔️:         q.pop();
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* neighbor : atom->neighbors) {
    // CoordGen✔️✔️:             if (!isVisited[neighbor]) {
    // CoordGen✔️✔️:                 q.push(neighbor);
    // CoordGen✔️✔️:                 isVisited[neighbor] = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return subMolecule;
    // CoordGen✔️✔️: }
    // Behavior/cost: source BFS first-neighbor order and visited-at-push map,
    // including the root when root==excluded. Same O(visited log visited) map.
    let mut out = Vec::new();
    let mut q = VecDeque::new();
    let mut seen = BTreeMap::new();
    seen.insert(excluded, true);
    q.push_back(a);
    seen.insert(a, true);
    while let Some(atom) = q.pop_front() {
        out.push(atom);
        for &n in &atoms[atom.0].neighbors {
            if !seen.get(&n).copied().unwrap_or(false) {
                q.push_back(n);
                seen.insert(n, true);
            }
        }
    }
    out
}

pub(super) fn match_cip_sequence(v1: &mut Vec<i32>, v2: &mut Vec<i32>) -> bool {
    // CoordGen✔️✔️: bool sketcherMinimizerAtom::matchCIPSequence(vector<int>& v1, vector<int>& v2)
    // CoordGen✔️✔️:
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (v1.size() < v2.size()) {
    // CoordGen✔️✔️:         v1.push_back(3);
    // CoordGen✔️✔️:     } else if (v2.size() < v1.size()) {
    // CoordGen✔️✔️:         v2.push_back(3);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     int outofPlaceNs = 0;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < v1.size(); i++) {
    // CoordGen✔️✔️:         if (v1[i] != v2[i]) {
    // CoordGen✔️✔️:             outofPlaceNs++;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (outofPlaceNs == 2) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     } else if (outofPlaceNs == 4) {
    // CoordGen✔️✔️:         int n1 = v1[0];
    // CoordGen✔️✔️:         int index2 = 0;
    // CoordGen✔️✔️:         for (unsigned int j = 0; j < v2.size(); j++) {
    // CoordGen✔️✔️:             if (v2[j] == n1) {
    // CoordGen✔️✔️:                 index2 = j;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (v1[index2] != v2[0]) {
    // CoordGen✔️✔️:             return false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return true;
    // CoordGen✔️✔️: }
    // Behavior: source single-element padding and permutation checks; no
    // generic parity-algorithm replacement. Cost: same O(sequence) scans.
    if v1.len() < v2.len() {
        v1.push(3);
    } else if v2.len() < v1.len() {
        v2.push(3);
    }
    let mut out = 0;
    for i in 0..v1.len() {
        if v1[i] != v2[i] {
            out += 1;
        }
    }
    if out == 2 {
        return false;
    } else if out == 4 {
        let n1 = v1[0];
        let mut index2 = 0;
        for j in 0..v2.len() {
            if v2[j] == n1 {
                index2 = j;
                break;
            }
        }
        if v1[index2] != v2[0] {
            return false;
        }
    }
    true
}

impl Graph {
    pub fn has_no_stereo_active_bonds(&self, a: AtomIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerAtom::hasNoStereoActiveBonds() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto bond : bonds) {
        // CoordGen✔️✔️:         if (bond->isStereo()) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return true;
        // CoordGen✔️✔️: }
        // Behavior/cost: source early return from degree scan.
        for &b in &self.atoms[a.0].bonds {
            if self.is_stereo(b) {
                return false;
            }
        }
        true
    }
    fn stereo_dummies(&self, center: AtomIndex) -> [Atom; 2] {
        // CoordGen✔️✔️:         sketcherMinimizerAtom dummyH;
        // CoordGen✔️✔️:         dummyH.atomicNumber = 1;
        // CoordGen✔️✔️:         dummyH.molecule = molecule;
        // CoordGen✔️✔️:         sketcherMinimizerAtom dummyLP;
        // CoordGen✔️✔️:         dummyLP.atomicNumber = 0;
        // CoordGen✔️✔️:         dummyLP.molecule = molecule;
        // Behavior/cost: actual two function-local automatic values. Source
        // constructor leaves their neighbors/bonds empty and visited/shared/
        // stereochemistry flags false. No graph insertion or heap allocation.
        let component = self.atoms[center.0].component;
        [
            Atom {
                atomic_number: 1,
                component,
                ..Atom::default()
            },
            Atom {
                atomic_number: 0,
                component,
                ..Atom::default()
            },
        ]
    }
}

// These two source functions use the same clockwise walk (with incremental
// angle anchors, rather than the separately exported absolute-angle sort).
fn ordered_for_stereo(
    a: AtomIndex,
    atoms: &[Box<Atom>],
) -> (Vec<AtomIndex>, Vec<BondIndex>, Vec<f32>) {
    let atom = &atoms[a.0];
    let mut neighbors = atom.neighbors.clone();
    let mut bonds = atom.bonds.clone();
    let mut ordered = Vec::new();
    let mut ordered_bonds = Vec::new();
    let mut angles = Vec::new();
    let mut last_index = 0;
    let mut last = neighbors[last_index];
    ordered.push(last);
    neighbors.remove(last_index);
    ordered_bonds.push(bonds[last_index]);
    bonds.remove(last_index);
    while !neighbors.is_empty() {
        let mut smallest = 361.0;
        for i in 0..neighbors.len() {
            let mut angle = signed_angle(
                atoms[last.0].coordinates,
                atom.coordinates,
                atoms[neighbors[i].0].coordinates,
            );
            if angle < 0.0 {
                angle += 360.0;
            }
            if angle < smallest {
                smallest = angle;
                last_index = i;
            }
        }
        angles.push(smallest);
        last = neighbors[last_index];
        ordered.push(last);
        neighbors.remove(last_index);
        ordered_bonds.push(bonds[last_index]);
        bonds.remove(last_index);
    }
    let mut total = 0.0;
    for &angle in &angles {
        total += angle;
    }
    angles.push(360.0 - total);
    (ordered, ordered_bonds, angles)
}

impl Graph {
    pub(super) fn order_atom_priorities(
        &mut self,
        priorities: &mut Vec<AtomPriority>,
        center: AtomIndex,
    ) {
        self.order_atom_priorities_with_locals(priorities, center, None);
    }

    fn order_atom_priorities_with_locals(
        &mut self,
        priorities: &mut Vec<AtomPriority>,
        center: AtomIndex,
        mut locals: Option<&mut [Atom; 2]>,
    ) {
        // CoordGen✔️✔️: void sketcherMinimizerAtom::orderAtomPriorities(
        // CoordGen✔️✔️:     vector<sketcherMinimizerAtomPriority>& atomPriorities,
        // CoordGen✔️✔️:     sketcherMinimizerAtom* center) // orders trying to keep long chains in
        // CoordGen✔️✔️:                                    // position 2 and 3 and side substituents in
        // CoordGen✔️✔️:                                    // 1 and 4
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     assert(atomPriorities.size() == 4);
        // CoordGen✔️✔️:     vector<float> weights(4);
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < 4; i++) {
        // CoordGen✔️✔️:         queue<sketcherMinimizerAtom*> q;
        // CoordGen✔️✔️:         for (auto& _atom : center->molecule->_atoms) {
        // CoordGen✔️✔️:             _atom->_generalUseVisited = false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         q.push(atomPriorities[i].a);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         center->_generalUseVisited = true;
        // CoordGen✔️✔️:         atomPriorities[i].a->_generalUseVisited = true;
        // CoordGen✔️✔️:         int counter = 0;
        // CoordGen✔️✔️:         while (!q.empty()) {
        // CoordGen✔️✔️:             counter++;
        // CoordGen✔️✔️:             sketcherMinimizerAtom* at = q.front();
        // CoordGen✔️✔️:             q.pop();
        // CoordGen✔️✔️:             for (auto n : at->neighbors) {
        // CoordGen✔️✔️:                 if (!n->_generalUseVisited) {
        // CoordGen✔️✔️:                     q.push(n);
        // CoordGen✔️✔️:                     n->_generalUseVisited = true;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         weights[i] = static_cast<float>(counter);
        // CoordGen✔️✔️:         sketcherMinimizerBond* b = center->bondTo(atomPriorities[i].a);
        // CoordGen✔️✔️:         if (b) {
        // CoordGen✔️✔️:             if (b->bondOrder == 2) {
        // CoordGen✔️✔️:                 weights[i] -=
        // CoordGen✔️✔️:                     0.25; // so that =O get lower priority than -OH in phosphate
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (center->atomicNumber == 16 && b->bondOrder == 2) {
        // CoordGen✔️✔️:                 weights[i] += 2000; // forcing the wedge away from double bond
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             // in sulphoxide
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             if (sketcherMinimizer::sameRing(b->startAtom, b->endAtom)) {
        // CoordGen✔️✔️:                 weights[i] +=
        // CoordGen✔️✔️:                     500; // force same ring atoms to be in position 3 and 4
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (atomPriorities[i].a->atomicNumber == 6) {
        // CoordGen✔️✔️:             weights[i] += 0.5; // carbons get priority over other heavy atoms
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (atomPriorities[i].a->atomicNumber == 1) {
        // CoordGen✔️✔️:             weights[i] -= 0.5;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (atomPriorities[i].a->isSharedAndInner &&
        // CoordGen✔️✔️:             !center->isSharedAndInner) {
        // CoordGen✔️✔️:             weights[i] -= 2000; // forced bond to shared and inner
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if (center->crossLayout) {
        // CoordGen✔️✔️:             if (atomPriorities[i].a->neighbors.size() > 1) {
        // CoordGen✔️✔️:                 weights[i] += 200;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (/* atomPriorities[i].a->isStereogenic && */ atomPriorities[i]
        // CoordGen✔️✔️:                 .a->hasStereochemistrySet) {
        // CoordGen✔️✔️:             weights[i] += 10000; // to avoid problems with wedges when 2
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         // stereocenters are near
        // CoordGen✔️✔️:         for (unsigned int j = 0; j < atomPriorities[i].a->bonds.size(); j++) {
        // CoordGen✔️✔️:             if (atomPriorities[i].a->bonds[j]->bondOrder == 2) {
        // CoordGen✔️✔️:                 weights[i] += 100;
        // CoordGen✔️✔️:                 break;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     float lowestWeight = weights[0];
        // CoordGen✔️✔️:     int index = 0;
        // CoordGen✔️✔️:     sketcherMinimizerAtomPriority firstAtom = atomPriorities[0];
        // CoordGen✔️✔️:     for (unsigned int i = 1; i < 4; i++) {
        // CoordGen✔️✔️:         if (weights[i] < lowestWeight) {
        // CoordGen✔️✔️:             lowestWeight = weights[i];
        // CoordGen✔️✔️:             index = i;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     firstAtom = atomPriorities[index];
        // CoordGen✔️✔️:     atomPriorities.erase(atomPriorities.begin() + index);
        // CoordGen✔️✔️:     weights.erase(weights.begin() + index);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     index = 0;
        // CoordGen✔️✔️:     lowestWeight = weights[0];
        // CoordGen✔️✔️:     sketcherMinimizerAtomPriority secondAtom = atomPriorities[0];
        // CoordGen✔️✔️:     for (unsigned int i = 1; i < 3; i++) {
        // CoordGen✔️✔️:         if (weights[i] < lowestWeight) {
        // CoordGen✔️✔️:             lowestWeight = weights[i];
        // CoordGen✔️✔️:             index = i;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     secondAtom = atomPriorities[index];
        // CoordGen✔️✔️:     atomPriorities.erase(atomPriorities.begin() + index);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if ((center->atomicNumber != 16 && center->atomicNumber != 15) ||
        // CoordGen✔️✔️:         center->neighbors.size() != 4) {
        // CoordGen✔️✔️:         atomPriorities.push_back(secondAtom);
        // CoordGen✔️✔️:         atomPriorities.insert(atomPriorities.begin(), firstAtom);
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         atomPriorities.insert(atomPriorities.begin() + 1, secondAtom);
        // CoordGen✔️✔️:         atomPriorities.insert(atomPriorities.begin(), firstAtom);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source per-substituent BFS and weight adjustments, first
        // strict-lowest erasures and final S/P placement. Cost: same four BFS
        // passes/clears and source vector moves, no whole-graph clones.
        assert_eq!(priorities.len(), 4);
        let mut weights = vec![0.0; 4];
        let component = self.atoms[center.0]
            .component
            .expect("source center molecule");
        for i in 0..4 {
            let a = priorities[i].atom;
            for &a in &self.components[component.0].atoms {
                self.atoms[a.0].general_visited = false;
            }
            self.atoms[center.0].general_visited = true;
            if a.0 >= self.atoms.len() {
                // CoordGen✔️✔️:         q.push(atomPriorities[i].a);
                // CoordGen✔️✔️:         atomPriorities[i].a->_generalUseVisited = true;
                // CoordGen✔️✔️:         int counter = 0;
                // CoordGen✔️✔️:         while (!q.empty()) {
                // CoordGen✔️✔️:             counter++;
                // CoordGen✔️✔️:             sketcherMinimizerAtom* at = q.front();
                // CoordGen✔️✔️:             q.pop();
                // CoordGen✔️✔️:             for (auto n : at->neighbors) {
                // CoordGen✔️✔️:                 if (!n->_generalUseVisited) {
                // CoordGen✔️✔️:                     q.push(n);
                // CoordGen✔️✔️:                     n->_generalUseVisited = true;
                // CoordGen✔️✔️:                 }
                // CoordGen✔️✔️:             }
                // CoordGen✔️✔️:         }
                // CoordGen✔️✔️:         weights[i] = static_cast<float>(counter);
                // CoordGen✔️✔️:         if (atomPriorities[i].a->atomicNumber == 1) {
                // CoordGen✔️✔️:             weights[i] -= 0.5;
                // CoordGen✔️✔️:         }
                // This source automatic dummy has empty neighbors/bonds and
                // unchanged default shared/stereo flags. Exactly one queue
                // pop contributes counter=1; no bond/ring/neighbor/stereo bonus
                // applies. Retain actual local visited write and H subtraction;
                // source priority comparisons and remaining real-atom branches
                // still execute normally, with no hard-coded CIP priority.
                let dummy = &mut locals.as_deref_mut().expect("source local stereo atom")
                    [a.0 - self.atoms.len()];
                dummy.general_visited = true;
                let counter = 1;
                weights[i] = counter as f32;
                if dummy.atomic_number == 1 {
                    weights[i] -= 0.5;
                }
                continue;
            }
            let mut q = VecDeque::new();
            q.push_back(a);
            self.atoms[a.0].general_visited = true;
            let mut counter = 0;
            while let Some(at) = q.pop_front() {
                counter += 1;
                for j in 0..self.atoms[at.0].neighbors.len() {
                    let n = self.atoms[at.0].neighbors[j];
                    if !self.atoms[n.0].general_visited {
                        q.push_back(n);
                        self.atoms[n.0].general_visited = true;
                    }
                }
            }
            weights[i] = counter as f32;
            if let Some(b) = self.atoms[center.0].bond_to(a) {
                if self.bonds[b.0].order == 2 {
                    weights[i] -= 0.25;
                }
                if self.atoms[center.0].atomic_number == 16 && self.bonds[b.0].order == 2 {
                    weights[i] += 2000.0;
                }
                if share_a_ring(
                    self.bonds[b.0].start,
                    self.bonds[b.0].end,
                    &self.atoms,
                    &self.rings,
                )
                .is_some()
                {
                    weights[i] += 500.0;
                }
            }
            if self.atoms[a.0].atomic_number == 6 {
                weights[i] += 0.5;
            }
            if self.atoms[a.0].atomic_number == 1 {
                weights[i] -= 0.5;
            }
            if self.atoms[a.0].shared_and_inner && !self.atoms[center.0].shared_and_inner {
                weights[i] -= 2000.0;
            }
            if self.atoms[center.0].cross_layout && self.atoms[a.0].neighbors.len() > 1 {
                weights[i] += 200.0;
            }
            if self.atoms[a.0].has_stereochemistry_set {
                weights[i] += 10000.0;
            }
            for &b in &self.atoms[a.0].bonds {
                if self.bonds[b.0].order == 2 {
                    weights[i] += 100.0;
                    break;
                }
            }
        }
        let mut lowest = weights[0];
        let mut index = 0;
        for i in 1..4 {
            if weights[i] < lowest {
                lowest = weights[i];
                index = i;
            }
        }
        let first = priorities.remove(index);
        weights.remove(index);
        index = 0;
        lowest = weights[0];
        for i in 1..3 {
            if weights[i] < lowest {
                lowest = weights[i];
                index = i;
            }
        }
        let second = priorities.remove(index);
        if (!matches!(self.atoms[center.0].atomic_number, 16 | 15))
            || self.atoms[center.0].neighbors.len() != 4
        {
            priorities.push(second);
            priorities.insert(0, first);
        } else {
            priorities.insert(1, second);
            priorities.insert(0, first);
        }
    }

    pub fn read_stereochemistry(&mut self, a: AtomIndex, read_only: bool) -> i32 {
        // CoordGen✔️✔️: int sketcherMinimizerAtom::readStereochemistry(
        // CoordGen✔️✔️:     bool readOnly) // 0 if not assigned, 1 if R, -1 if S
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (!readOnly) {
        // CoordGen✔️✔️:         _hasRingChirality = false;
        // CoordGen✔️✔️:         m_isStereogenic = false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (!canBeChiral()) {
        // CoordGen✔️✔️:         return 0;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     //    if (neighbors.size () != 4 && neighbors.size () != 3) return 0;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     sketcherMinimizerAtom dummyH;
        // CoordGen✔️✔️:     dummyH.atomicNumber = 1;
        // CoordGen✔️✔️:     dummyH.molecule = molecule;
        // CoordGen✔️✔️:     sketcherMinimizerAtom dummyLP;
        // CoordGen✔️✔️:     dummyLP.atomicNumber = 0;
        // CoordGen✔️✔️:     dummyLP.molecule = molecule;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> neighs = neighbors;
        // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> orderedNeighs;
        // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> bnds = bonds;
        // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> orderedBonds;
        // CoordGen✔️✔️:     vector<float> angles;
        // CoordGen✔️✔️:     int lastPoppedIndex = 0;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     sketcherMinimizerAtom* lastPoppedAtom = neighs[lastPoppedIndex];
        // CoordGen✔️✔️:     orderedNeighs.push_back(lastPoppedAtom);
        // CoordGen✔️✔️:     neighs.erase(neighs.begin() + lastPoppedIndex);
        // CoordGen✔️✔️:     orderedBonds.push_back(bnds[lastPoppedIndex]);
        // CoordGen✔️✔️:     bnds.erase(bnds.begin() + lastPoppedIndex);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     // TODO: consider using sketcherMinimizerAtom::clockwiseOrderedNeighbors
        // CoordGen✔️✔️:     while (!neighs.empty()) { // order atoms
        // CoordGen✔️✔️:         float smallestAngle = 361;
        // CoordGen✔️✔️:         for (unsigned int i = 0; i < neighs.size(); i++) {
        // CoordGen✔️✔️:             float newAngle = sketcherMinimizerMaths::signedAngle(
        // CoordGen✔️✔️:                 lastPoppedAtom->coordinates, coordinates,
        // CoordGen✔️✔️:                 neighs[i]->coordinates);
        // CoordGen✔️✔️:             if (newAngle < 0) {
        // CoordGen✔️✔️:                 newAngle += 360;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (newAngle < smallestAngle) {
        // CoordGen✔️✔️:                 smallestAngle = newAngle;
        // CoordGen✔️✔️:                 lastPoppedIndex = i;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         angles.push_back(smallestAngle);
        // CoordGen✔️✔️:         lastPoppedAtom = neighs[lastPoppedIndex];
        // CoordGen✔️✔️:         orderedNeighs.push_back(lastPoppedAtom);
        // CoordGen✔️✔️:         neighs.erase(neighs.begin() + lastPoppedIndex);
        // CoordGen✔️✔️:         orderedBonds.push_back(bnds[lastPoppedIndex]);
        // CoordGen✔️✔️:         bnds.erase(bnds.begin() + lastPoppedIndex);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     float totalAngle = 0;
        // CoordGen✔️✔️:     for (float angle : angles) {
        // CoordGen✔️✔️:         totalAngle += angle;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     angles.push_back(360.f - totalAngle);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     bool semiplane = false;
        // CoordGen✔️✔️:     sketcherMinimizerAtom* centralAtom = nullptr;
        // CoordGen✔️✔️:     if (angles.size() == 3) {
        // CoordGen✔️✔️:         for (unsigned int i = 0; i < angles.size(); i++) {
        // CoordGen✔️✔️:             if (angles[i] > 180.f) {
        // CoordGen✔️✔️:                 semiplane = true;
        // CoordGen✔️✔️:                 size_t precI;
        // CoordGen✔️✔️:                 if (i == 0) {
        // CoordGen✔️✔️:                     precI = angles.size() - 1;
        // CoordGen✔️✔️:                 } else {
        // CoordGen✔️✔️:                     precI = i - 1;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 centralAtom = orderedNeighs[precI];
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     int wedgeN = -1;
        // CoordGen✔️✔️:     int dashedN = -1;
        // CoordGen✔️✔️:     bool giveUp = false;
        // CoordGen✔️✔️:     assert(orderedBonds.size() == 4 || orderedBonds.size() == 3);
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < orderedBonds.size(); i++) {
        // CoordGen✔️✔️:         if (orderedBonds[i]->hasStereochemistryDisplay) {
        // CoordGen✔️✔️:             if (!orderedBonds[i]->isReversed &&
        // CoordGen✔️✔️:                 orderedBonds[i]->startAtom != this) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (orderedBonds[i]->isReversed &&
        // CoordGen✔️✔️:                 orderedBonds[i]->endAtom != this) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             bool wedge = orderedBonds[i]->isWedge;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             if (orderedBonds[i]->isReversed) {
        // CoordGen✔️✔️:                 wedge = !wedge;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             if (orderedBonds[i]->startAtom != this) {
        // CoordGen✔️✔️:                 wedge = !wedge;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             if (wedge) {
        // CoordGen✔️✔️:                 if (wedgeN == -1) {
        // CoordGen✔️✔️:                     wedgeN = i;
        // CoordGen✔️✔️:                 } else {
        // CoordGen✔️✔️:                     giveUp = true;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             } else {
        // CoordGen✔️✔️:                 if (dashedN == -1) {
        // CoordGen✔️✔️:                     dashedN = i;
        // CoordGen✔️✔️:                 } else {
        // CoordGen✔️✔️:                     giveUp = true;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     int startIndex = 0;
        // CoordGen✔️✔️:     bool invert = false;
        // CoordGen✔️✔️:     if (dashedN == -1 && wedgeN == -1) {
        // CoordGen✔️✔️:         giveUp = true;
        // CoordGen✔️✔️:     } else if (dashedN == -1) {
        // CoordGen✔️✔️:         startIndex = wedgeN;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     } else if (wedgeN == -1) {
        // CoordGen✔️✔️:         startIndex = dashedN;
        // CoordGen✔️✔️:         invert = true;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         if (orderedBonds.size() == 3) {
        // CoordGen✔️✔️:             return 0;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (wedgeN - dashedN == 1 || wedgeN - dashedN == -3) {
        // CoordGen✔️✔️:             startIndex = wedgeN;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         } else if (wedgeN - dashedN == -1 || wedgeN - dashedN == 3) {
        // CoordGen✔️✔️:             startIndex = dashedN;
        // CoordGen✔️✔️:             invert = true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         else {
        // CoordGen✔️✔️:             giveUp = true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     int nOfHs = _implicitHs;
        // CoordGen✔️✔️:     size_t totalSubstituentsN = neighbors.size() + nOfHs;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (orderedNeighs.size() == 3 && nOfHs == 1) {
        // CoordGen✔️✔️:         if (semiplane) {
        // CoordGen✔️✔️:             if (centralAtom == orderedNeighs[startIndex]) {
        // CoordGen✔️✔️:                 invert = !invert;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         orderedNeighs.insert(orderedNeighs.begin() + startIndex, &dummyH);
        // CoordGen✔️✔️:         invert = !invert;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (orderedNeighs.size() == 3 &&
        // CoordGen✔️✔️:         (atomicNumber == 7 ||
        // CoordGen✔️✔️:          atomicNumber == 16)) { // nitrogen or sulphoxide // should we check for
        // CoordGen✔️✔️:                                 // the =O on the sulphoxide?
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         orderedNeighs.insert(orderedNeighs.begin() + startIndex, &dummyLP);
        // CoordGen✔️✔️:         invert = !invert;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     vector<sketcherMinimizerAtomPriority> atomPriorities;
        // CoordGen✔️✔️:     for (auto& orderedNeigh : orderedNeighs) {
        // CoordGen✔️✔️:         sketcherMinimizerAtomPriority p;
        // CoordGen✔️✔️:         p.a = orderedNeigh;
        // CoordGen✔️✔️:         atomPriorities.push_back(p);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (atomPriorities.size() != 4) {
        // CoordGen✔️✔️:         return 0;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     vector<int> canonical;
        // CoordGen✔️✔️:     canonical.push_back(0);
        // CoordGen✔️✔️:     canonical.push_back(1);
        // CoordGen✔️✔️:     canonical.push_back(2);
        // CoordGen✔️✔️:     canonical.push_back(3);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     m_RSPriorities.clear();
        // CoordGen✔️✔️:     bool isStereocenter = setCIPPriorities(atomPriorities, this);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (!isStereocenter) {
        // CoordGen✔️✔️:         if (!readOnly) {
        // CoordGen✔️✔️:             if (!m_ignoreRingChirality) {
        // CoordGen✔️✔️:                 _hasRingChirality = true;
        // CoordGen✔️✔️:                 isStereocenter = setCIPPriorities(atomPriorities, this);
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (!isStereocenter) {
        // CoordGen✔️✔️:         if (!readOnly) {
        // CoordGen✔️✔️:             _hasRingChirality = false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (!isStereocenter) {
        // CoordGen✔️✔️:         giveUp = true;
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         if (!readOnly) {
        // CoordGen✔️✔️:             m_isStereogenic = true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (totalSubstituentsN < 4 && (atomicNumber != 7 && atomicNumber != 16)) {
        // CoordGen✔️✔️:         if (!readOnly) {
        // CoordGen✔️✔️:             m_isStereogenic = false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (!m_isStereogenic) {
        // CoordGen✔️✔️:         if (!readOnly) {
        // CoordGen✔️✔️:             _hasRingChirality = false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (auto n : neighbors) {
        // CoordGen✔️✔️:         for (auto& atomPrioritie : atomPriorities) {
        // CoordGen✔️✔️:             if (atomPrioritie.a == n) {
        // CoordGen✔️✔️:                 m_RSPriorities.push_back(atomPrioritie.priority);
        // CoordGen✔️✔️:                 break;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (!matchCIPSequence(canonical, m_RSPriorities)) {
        // CoordGen✔️✔️:         m_clockwiseInvert = true;
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         m_clockwiseInvert = false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (!giveUp) {
        // CoordGen✔️✔️:         int outofPlaceAtoms = 0;
        // CoordGen✔️✔️:         for (unsigned int i = 0; i < atomPriorities.size(); i++) {
        // CoordGen✔️✔️:             //  cerr <<i<<"    "<<atomPriorities[i].a->atomicNumber<<endl;
        // CoordGen✔️✔️:             int n = startIndex + i;
        // CoordGen✔️✔️:             if (n > 3) {
        // CoordGen✔️✔️:                 n -= 4;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (atomPriorities[n].priority != i) {
        // CoordGen✔️✔️:                 outofPlaceAtoms++;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (outofPlaceAtoms == 2) {
        // CoordGen✔️✔️:             invert = !invert;
        // CoordGen✔️✔️:         } else if (outofPlaceAtoms == 4) {
        // CoordGen✔️✔️:             int n2 = atomPriorities[startIndex].priority + startIndex;
        // CoordGen✔️✔️:             if (n2 > 3) {
        // CoordGen✔️✔️:                 n2 -= 4;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (atomPriorities[n2].priority != 0) {
        // CoordGen✔️✔️:                 invert = !invert; // if I swapped position 0 with another will
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             // that settle both atoms?
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if (invert) {
        // CoordGen✔️✔️:             return -1;
        // CoordGen✔️✔️:         } else {
        // CoordGen✔️✔️:             return 1;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return 0;
        // Behavior: full source wedge/cyclic-order/CIP/ring-chirality state
        // machine. Dummies are actual call-local stack values, never
        // installed into component topology. Cost: source small local vectors,
        // two dummy values, CIP calls and graph scans, without graph cloning.
        if !read_only {
            self.atoms[a.0].has_ring_chirality = false;
            self.atoms[a.0].is_stereogenic = false;
        }
        if !self.atoms[a.0].can_be_chiral() {
            return 0;
        }
        let locals = self.stereo_dummies(a);
        let h = AtomIndex(self.atoms.len());
        let lp = AtomIndex(self.atoms.len() + 1);
        self.read_stereo_with_dummies(a, read_only, h, lp, &locals)
    }

    fn read_stereo_with_dummies(
        &mut self,
        a: AtomIndex,
        read_only: bool,
        h: AtomIndex,
        lp: AtomIndex,
        locals: &[Atom; 2],
    ) -> i32 {
        let (mut neighbors, bonds, angles) = ordered_for_stereo(a, &self.atoms);
        let mut semiplane = false;
        let mut central = None;
        if angles.len() == 3 {
            for i in 0..angles.len() {
                if angles[i] > 180.0 {
                    semiplane = true;
                    let previous = if i == 0 { angles.len() - 1 } else { i - 1 };
                    central = Some(neighbors[previous]);
                }
            }
        }
        let mut wedge = -1_i32;
        let mut dashed = -1_i32;
        let mut give_up = false;
        assert!(bonds.len() == 4 || bonds.len() == 3);
        for i in 0..bonds.len() {
            let b = &self.bonds[bonds[i].0];
            if b.stereochemistry_display {
                if !b.is_reversed && b.start != a {
                    continue;
                }
                if b.is_reversed && b.end != a {
                    continue;
                }
                let mut w = b.is_wedge;
                if b.is_reversed {
                    w = !w;
                }
                if b.start != a {
                    w = !w;
                }
                if w {
                    if wedge == -1 {
                        wedge = i as i32;
                    } else {
                        give_up = true;
                    }
                } else if dashed == -1 {
                    dashed = i as i32;
                } else {
                    give_up = true;
                }
            }
        }
        let mut start = 0;
        let mut invert = false;
        if dashed == -1 && wedge == -1 {
            give_up = true;
        } else if dashed == -1 {
            start = wedge as usize;
        } else if wedge == -1 {
            start = dashed as usize;
            invert = true;
        } else {
            if bonds.len() == 3 {
                return 0;
            }
            if wedge - dashed == 1 || wedge - dashed == -3 {
                start = wedge as usize;
            } else if wedge - dashed == -1 || wedge - dashed == 3 {
                start = dashed as usize;
                invert = true;
            } else {
                give_up = true;
            }
        }
        let n_hs = self.atoms[a.0].implicit_hs;
        let total = self.atoms[a.0].neighbors.len().wrapping_add(n_hs as usize);
        if neighbors.len() == 3 && n_hs == 1 {
            if semiplane && central == Some(neighbors[start]) {
                invert = !invert;
            }
            neighbors.insert(start, h);
            invert = !invert;
        }
        if neighbors.len() == 3 && matches!(self.atoms[a.0].atomic_number, 7 | 16) {
            neighbors.insert(start, lp);
            invert = !invert;
        }
        let mut priorities: Vec<_> = neighbors
            .into_iter()
            .map(|atom| AtomPriority { atom, priority: 0 })
            .collect();
        if priorities.len() != 4 {
            return 0;
        }
        let mut canonical = vec![0, 1, 2, 3];
        self.atoms[a.0].rs_priorities.clear();
        let mut is_stereo = cip::set_priorities(
            &mut priorities,
            a,
            &self.atoms,
            locals,
            &self.bonds,
            &self.rings,
        );
        if !is_stereo && !read_only && !self.atoms[a.0].ignore_ring_chirality {
            self.atoms[a.0].has_ring_chirality = true;
            is_stereo = cip::set_priorities(
                &mut priorities,
                a,
                &self.atoms,
                locals,
                &self.bonds,
                &self.rings,
            );
        }
        if !is_stereo && !read_only {
            self.atoms[a.0].has_ring_chirality = false;
        }
        if !is_stereo {
            give_up = true;
        } else if !read_only {
            self.atoms[a.0].is_stereogenic = true;
        }
        if total < 4 && !matches!(self.atoms[a.0].atomic_number, 7 | 16) && !read_only {
            self.atoms[a.0].is_stereogenic = false;
        }
        if !self.atoms[a.0].is_stereogenic && !read_only {
            self.atoms[a.0].has_ring_chirality = false;
        }
        for n in 0..self.atoms[a.0].neighbors.len() {
            let neighbor = self.atoms[a.0].neighbors[n];
            for p in &priorities {
                if p.atom == neighbor {
                    self.atoms[a.0].rs_priorities.push(p.priority as i32);
                    break;
                }
            }
        }
        self.atoms[a.0].clockwise_invert =
            !match_cip_sequence(&mut canonical, &mut self.atoms[a.0].rs_priorities);
        if !give_up {
            let mut out = 0;
            for i in 0..priorities.len() {
                let mut n = start + i;
                if n > 3 {
                    n -= 4;
                }
                if priorities[n].priority != i as u32 {
                    out += 1;
                }
            }
            if out == 2 {
                invert = !invert;
            } else if out == 4 {
                let mut n = priorities[start].priority as usize + start;
                if n > 3 {
                    n -= 4;
                }
                if priorities[n].priority != 0 {
                    invert = !invert;
                }
            }
            if invert { -1 } else { 1 }
        } else {
            0
        }
    }

    pub fn relative_stereo(
        &mut self,
        a: AtomIndex,
        looking_from: AtomIndex,
        atom1: AtomIndex,
        atom2: AtomIndex,
    ) -> Chirality {
        // CoordGen✔️✔️: sketcherMinimizerAtomChiralityInfo::sketcherMinimizerChirality
        // CoordGen✔️✔️: sketcherMinimizerAtom::getRelativeStereo(sketcherMinimizerAtom* lookingFrom,
        // CoordGen✔️✔️:                                          sketcherMinimizerAtom* atom1,
        // CoordGen✔️✔️:                                          sketcherMinimizerAtom* atom2)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     readStereochemistry(); // to set m_RSPriorities
        // CoordGen✔️✔️:     auto RSpriorities = m_RSPriorities;
        // CoordGen✔️✔️:     if (RSpriorities.size() < 3) {
        // CoordGen✔️✔️:         return sketcherMinimizerAtomChiralityInfo::unspecified;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     vector<int> priorities(4, 3);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     /* order the CIP priority of the atoms in the following order
        // CoordGen✔️✔️:      atom1 - atom2 - atom3 - atomLookingFrom
        // CoordGen✔️✔️:      */
        // CoordGen✔️✔️:     for (unsigned int nn = 0; nn < neighbors.size(); nn++) {
        // CoordGen✔️✔️:         sketcherMinimizerAtom* n = neighbors[nn];
        // CoordGen✔️✔️:         if (n == atom1) {
        // CoordGen✔️✔️:             priorities[0] = RSpriorities[nn];
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         } else if (n == atom2) {
        // CoordGen✔️✔️:             priorities[1] = RSpriorities[nn];
        // CoordGen✔️✔️:         } else if (n == lookingFrom) {
        // CoordGen✔️✔️:             priorities[3] = RSpriorities[nn];
        // CoordGen✔️✔️:         } else {
        // CoordGen✔️✔️:             priorities[2] = RSpriorities[nn];
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     vector<int> can(4);
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < 4; i++) {
        // CoordGen✔️✔️:         can[i] = i;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     /*
        // CoordGen✔️✔️:      this represents a molecule with
        // CoordGen✔️✔️:      atom1 (priority 0 - highest)
        // CoordGen✔️✔️:      atom2 (priority 1)
        // CoordGen✔️✔️:      atom3 (priority 2)
        // CoordGen✔️✔️:      atomLookingFrom (priority 3 -lowest)
        // CoordGen✔️✔️:      which is the opposite of the CIP rules, where the the lowest priority atom
        // CoordGen✔️✔️:      is AWAY from the observer. This is the reason why we return CCW for R and
        // CoordGen✔️✔️:      CW for S.
        // CoordGen✔️✔️:      */
        // CoordGen✔️✔️:     bool match = sketcherMinimizerAtom::matchCIPSequence(priorities, can);
        // CoordGen✔️✔️:     bool isClockWise = (match ? !isR : isR);
        // CoordGen✔️✔️:     if (isClockWise) {
        // CoordGen✔️✔️:         return sketcherMinimizerAtomChiralityInfo::clockwise;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return sketcherMinimizerAtomChiralityInfo::counterClockwise;
        // CoordGen✔️✔️: }
        // Behavior: source RS-priority refresh, neighbor precedence and CIP
        // permutation rule. Cost: same fixed vectors after source reader.
        self.read_stereochemistry(a, false);
        let rs = self.atoms[a.0].rs_priorities.clone();
        if rs.len() < 3 {
            return Chirality::Unspecified;
        }
        let mut priorities = vec![3; 4];
        for (nn, &n) in self.atoms[a.0].neighbors.iter().enumerate() {
            if n == atom1 {
                priorities[0] = rs[nn];
            } else if n == atom2 {
                priorities[1] = rs[nn];
            } else if n == looking_from {
                priorities[3] = rs[nn];
            } else {
                priorities[2] = rs[nn];
            }
        }
        let matched = match_cip_sequence(&mut priorities, &mut vec![0, 1, 2, 3]);
        let clockwise = if matched {
            !self.atoms[a.0].is_r
        } else {
            self.atoms[a.0].is_r
        };
        if clockwise {
            Chirality::Clockwise
        } else {
            Chirality::CounterClockwise
        }
    }

    pub fn set_absolute_stereo_from_chirality(&mut self, a: AtomIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerAtom::setAbsoluteStereoFromChiralityInfo()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     auto info = m_chiralityInfo;
        // CoordGen✔️✔️:     if (info.direction == sketcherMinimizerAtomChiralityInfo::unspecified) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     readStereochemistry(); // to set m_RSPriorities
        // CoordGen✔️✔️:     auto RSpriorities = m_RSPriorities;
        // CoordGen✔️✔️:     if (RSpriorities.size() < 3) {
        // CoordGen✔️✔️:         cerr << "CHMMol-> sketcher stereo error: wrong number for RSpriorities"
        // CoordGen✔️✔️:              << endl;
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     vector<int> priorities(4, 5);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     bool at3 = false;
        // CoordGen✔️✔️:     for (unsigned int nn = 0; nn < neighbors.size(); nn++) {
        // CoordGen✔️✔️:         sketcherMinimizerAtom* n = neighbors[nn];
        // CoordGen✔️✔️:         if (n == info.atom1) {
        // CoordGen✔️✔️:             priorities[0] = RSpriorities[nn];
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         } else if (n == info.atom2) {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             priorities[1] = RSpriorities[nn];
        // CoordGen✔️✔️:         } else if (n == info.lookingFrom) {
        // CoordGen✔️✔️:             priorities[3] = RSpriorities[nn];
        // CoordGen✔️✔️:         } else {
        // CoordGen✔️✔️:             if (at3) {
        // CoordGen✔️✔️:                 cerr << "CHMMol-> sketcher stereo error: more than 1 atom not "
        // CoordGen✔️✔️:                         "matching"
        // CoordGen✔️✔️:                      << endl;
        // CoordGen✔️✔️:                 return false;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             } else {
        // CoordGen✔️✔️:                 at3 = true;
        // CoordGen✔️✔️:                 priorities[2] = RSpriorities[nn];
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     int addingHN = 0;
        // CoordGen✔️✔️:     if (priorities[0] == 5) {
        // CoordGen✔️✔️:         priorities[0] = 3;
        // CoordGen✔️✔️:         addingHN++;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (priorities[1] == 5) {
        // CoordGen✔️✔️:         priorities[1] = 3;
        // CoordGen✔️✔️:         addingHN++;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (priorities[2] == 5) {
        // CoordGen✔️✔️:         priorities[2] = 3;
        // CoordGen✔️✔️:         addingHN++;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (priorities[3] == 5) {
        // CoordGen✔️✔️:         priorities[3] = 3;
        // CoordGen✔️✔️:         addingHN++;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (addingHN > 1) {
        // CoordGen✔️✔️:         cerr << "CHMMol-> sketcher stereo error: more than 1 H on chiral center"
        // CoordGen✔️✔️:              << endl;
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     bool invert = false;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     vector<int> can(4);
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < 4; i++) {
        // CoordGen✔️✔️:         can[i] = i;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (!sketcherMinimizerAtom::matchCIPSequence(priorities, can)) {
        // CoordGen✔️✔️:         invert = !invert;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     bool isRBool = true;
        // CoordGen✔️✔️:     if (info.direction == sketcherMinimizerAtomChiralityInfo::clockwise) {
        // CoordGen✔️✔️:         isRBool = false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (invert) {
        // CoordGen✔️✔️:         isRBool = !isRBool;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     isR = isRBool;
        // CoordGen✔️✔️:     hasStereochemistrySet = true;
        // CoordGen✔️✔️:     return true;
        // CoordGen✔️✔️: }
        // Behavior: source missing-reference count, error returns and isR
        // assignment; no guessed stereo. Cost: same bounded vectors/scans.
        let info = self.atoms[a.0].chirality;
        if info.direction == Chirality::Unspecified {
            return true;
        }
        self.read_stereochemistry(a, false);
        let rs = self.atoms[a.0].rs_priorities.clone();
        if rs.len() < 3 {
            return false;
        }
        let mut priorities = vec![5; 4];
        let mut third = false;
        for (nn, &n) in self.atoms[a.0].neighbors.iter().enumerate() {
            if Some(n) == info.atom1 {
                priorities[0] = rs[nn];
            } else if Some(n) == info.atom2 {
                priorities[1] = rs[nn];
            } else if Some(n) == info.looking_from {
                priorities[3] = rs[nn];
            } else {
                if third {
                    return false;
                }
                third = true;
                priorities[2] = rs[nn];
            }
        }
        let mut adding = 0;
        for p in &mut priorities {
            if *p == 5 {
                *p = 3;
                adding += 1;
            }
        }
        if adding > 1 {
            return false;
        }
        let invert = !match_cip_sequence(&mut priorities, &mut vec![0, 1, 2, 3]);
        let mut is_r = info.direction != Chirality::Clockwise;
        if invert {
            is_r = !is_r;
        }
        self.atoms[a.0].is_r = is_r;
        self.atoms[a.0].has_stereochemistry_set = true;
        true
    }

    pub fn write_stereochemistry(&mut self, a: AtomIndex) {
        // CoordGen✔️✔️: void sketcherMinimizerAtom::writeStereoChemistry() // sets stereochemistry for
        // CoordGen✔️✔️:                                                    // this atom and from
        // CoordGen✔️✔️:                                                    // hasStereochemistrySet and
        // CoordGen✔️✔️:                                                    // isR
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     assert(neighbors.size() == bonds.size());
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (!hasStereochemistrySet) {
        // CoordGen✔️✔️:         return;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (!canBeChiral()) {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         hasStereochemistrySet = false;
        // CoordGen✔️✔️:         return;
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         sketcherMinimizerAtom dummyH;
        // CoordGen✔️✔️:         dummyH.atomicNumber = 1;
        // CoordGen✔️✔️:         dummyH.molecule = molecule;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         sketcherMinimizerAtom dummyLP;
        // CoordGen✔️✔️:         dummyLP.atomicNumber = 0;
        // CoordGen✔️✔️:         dummyLP.molecule = molecule;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         sketcherMinimizerAtom* dummy = &dummyH;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         vector<sketcherMinimizerAtom*> neighs = neighbors;
        // CoordGen✔️✔️:         vector<sketcherMinimizerAtom*> orderedNeighs;
        // CoordGen✔️✔️:         vector<sketcherMinimizerBond*> bbonds = bonds;
        // CoordGen✔️✔️:         vector<sketcherMinimizerBond*> orderedBonds;
        // CoordGen✔️✔️:         vector<float> angles;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         int lastPoppedIndex = 0;
        // CoordGen✔️✔️:         sketcherMinimizerAtom* lastPoppedAtom = neighs[lastPoppedIndex];
        // CoordGen✔️✔️:         orderedNeighs.push_back(lastPoppedAtom);
        // CoordGen✔️✔️:         neighs.erase(neighs.begin() + lastPoppedIndex);
        // CoordGen✔️✔️:         orderedBonds.push_back(bbonds[lastPoppedIndex]);
        // CoordGen✔️✔️:         bbonds.erase(bbonds.begin() + lastPoppedIndex);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         // TODO: consider using sketcherMinimizerAtom::clockwiseOrderedNeighbors
        // CoordGen✔️✔️:         while (!neighs.empty()) { // order atoms
        // CoordGen✔️✔️:             float smallestAngle = 361;
        // CoordGen✔️✔️:             for (unsigned int i = 0; i < neighs.size(); i++) {
        // CoordGen✔️✔️:                 float newAngle = sketcherMinimizerMaths::signedAngle(
        // CoordGen✔️✔️:                     sketcherMinimizerPointF(lastPoppedAtom->coordinates.x(),
        // CoordGen✔️✔️:                                             lastPoppedAtom->coordinates.y()),
        // CoordGen✔️✔️:                     sketcherMinimizerPointF(coordinates.x(), coordinates.y()),
        // CoordGen✔️✔️:                     sketcherMinimizerPointF(neighs[i]->coordinates.x(),
        // CoordGen✔️✔️:                                             neighs[i]->coordinates.y()));
        // CoordGen✔️✔️:                 if (newAngle < 0) {
        // CoordGen✔️✔️:                     newAngle += 360;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (newAngle < smallestAngle) {
        // CoordGen✔️✔️:                     smallestAngle = newAngle;
        // CoordGen✔️✔️:                     lastPoppedIndex = i;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             angles.push_back(smallestAngle);
        // CoordGen✔️✔️:             lastPoppedAtom = neighs[lastPoppedIndex];
        // CoordGen✔️✔️:             orderedNeighs.push_back(lastPoppedAtom);
        // CoordGen✔️✔️:             neighs.erase(neighs.begin() + lastPoppedIndex);
        // CoordGen✔️✔️:             orderedBonds.push_back(bbonds[lastPoppedIndex]);
        // CoordGen✔️✔️:             bbonds.erase(bbonds.begin() + lastPoppedIndex);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if ((atomicNumber == 7 || atomicNumber == 16) && _implicitHs == 0 &&
        // CoordGen✔️✔️:             orderedBonds.size() == 3) {
        // CoordGen✔️✔️:             dummy = &dummyLP;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         bool four = true;
        // CoordGen✔️✔️:         float totalAngle = std::accumulate(angles.begin(), angles.end(), 0.f);
        // CoordGen✔️✔️:         angles.push_back(360.f - totalAngle);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         vector<sketcherMinimizerAtomPriority> atomPriorities,
        // CoordGen✔️✔️:             orderedAtomPriorities;
        // CoordGen✔️✔️:         for (auto& orderedNeigh : orderedNeighs) {
        // CoordGen✔️✔️:             sketcherMinimizerAtomPriority p;
        // CoordGen✔️✔️:             p.a = orderedNeigh;
        // CoordGen✔️✔️:             atomPriorities.push_back(p);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (atomPriorities.size() == 3) {
        // CoordGen✔️✔️:             four = false;
        // CoordGen✔️✔️:             sketcherMinimizerAtomPriority p;
        // CoordGen✔️✔️:             p.a = dummy;
        // CoordGen✔️✔️:             atomPriorities.push_back(p);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         bool isStereocenter = setCIPPriorities(atomPriorities, this);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if (!isStereocenter) {
        // CoordGen✔️✔️:             if (!m_ignoreRingChirality) {
        // CoordGen✔️✔️:                 _hasRingChirality = true;
        // CoordGen✔️✔️:                 isStereocenter = setCIPPriorities(atomPriorities, this);
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (!isStereocenter) {
        // CoordGen✔️✔️:             _hasRingChirality = false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         orderedAtomPriorities = atomPriorities;
        // CoordGen✔️✔️:         orderAtomPriorities(orderedAtomPriorities, this);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if (isStereocenter) {
        // CoordGen✔️✔️:             if (!four) {
        // CoordGen✔️✔️:                 if (orderedAtomPriorities[0].a == dummy) {
        // CoordGen✔️✔️:                     orderedAtomPriorities.push_back(orderedAtomPriorities[0]);
        // CoordGen✔️✔️:                     orderedAtomPriorities.insert(orderedAtomPriorities.begin(),
        // CoordGen✔️✔️:                                                  orderedAtomPriorities[3]);
        // CoordGen✔️✔️:                     orderedAtomPriorities.erase(orderedAtomPriorities.begin() +
        // CoordGen✔️✔️:                                                 1);
        // CoordGen✔️✔️:                     orderedAtomPriorities.erase(orderedAtomPriorities.begin() +
        // CoordGen✔️✔️:                                                 3);
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             unsigned int startIndex = 0;
        // CoordGen✔️✔️:             for (unsigned int i = 0; i < atomPriorities.size(); i++) {
        // CoordGen✔️✔️:                 if (atomPriorities[i].a == orderedAtomPriorities[0].a) {
        // CoordGen✔️✔️:                     startIndex = i;
        // CoordGen✔️✔️:                     break;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             for (unsigned int i = 0; i < startIndex; i++) {
        // CoordGen✔️✔️:                 atomPriorities.push_back(atomPriorities[0]);
        // CoordGen✔️✔️:                 atomPriorities.erase(atomPriorities.begin());
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             if (four) {
        // CoordGen✔️✔️:                 if (atomPriorities[1].a == orderedAtomPriorities[3].a) {
        // CoordGen✔️✔️:                     atomPriorities.push_back(atomPriorities[0]);
        // CoordGen✔️✔️:                     atomPriorities.erase(atomPriorities.begin());
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             sketcherMinimizerAtom* mainAtom = nullptr;
        // CoordGen✔️✔️:             if (four) {
        // CoordGen✔️✔️:                 if (atomPriorities[0].a == orderedAtomPriorities[0].a) {
        // CoordGen✔️✔️:                     mainAtom = atomPriorities[0].a;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (atomPriorities[3].a == orderedAtomPriorities[0].a) {
        // CoordGen✔️✔️:                     mainAtom = atomPriorities[3].a;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             bool invert = false;
        // CoordGen✔️✔️:             sketcherMinimizerBond* b1 = bondTo(atomPriorities[0].a);
        // CoordGen✔️✔️:             if (b1) {
        // CoordGen✔️✔️:                 if (!four || mainAtom == atomPriorities[0].a ||
        // CoordGen✔️✔️:                     (!sketcherMinimizer::sameRing(this, atomPriorities[0].a) &&
        // CoordGen✔️✔️:                      !atomPriorities[0].a->hasStereochemistrySet)) {
        // CoordGen✔️✔️:                     bool reverse = false;
        // CoordGen✔️✔️:                     if (b1->startAtom != this) {
        // CoordGen✔️✔️:                         reverse = true;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                     b1->isWedge = !invert;
        // CoordGen✔️✔️:                     b1->hasStereochemistryDisplay = true;
        // CoordGen✔️✔️:                     b1->isReversed = reverse;
        // CoordGen✔️✔️:                 } else {
        // CoordGen✔️✔️:                     b1->hasStereochemistryDisplay = false;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (four) {
        // CoordGen✔️✔️:                 sketcherMinimizerBond* b2 = bondTo(atomPriorities[3].a);
        // CoordGen✔️✔️:                 if (b2) {
        // CoordGen✔️✔️:                     if (mainAtom == atomPriorities[3].a ||
        // CoordGen✔️✔️:                         (!sketcherMinimizer::sameRing(this,
        // CoordGen✔️✔️:                                                       atomPriorities[3].a) &&
        // CoordGen✔️✔️:                          !atomPriorities[3].a->hasStereochemistrySet)) {
        // CoordGen✔️✔️:                         bool reverse = false;
        // CoordGen✔️✔️:                         if (b2->startAtom != this) {
        // CoordGen✔️✔️:                             reverse = true;
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                         b2->isWedge = invert;
        // CoordGen✔️✔️:                         b2->hasStereochemistryDisplay = true;
        // CoordGen✔️✔️:                         b2->isReversed = reverse;
        // CoordGen✔️✔️:                     } else {
        // CoordGen✔️✔️:                         b2->hasStereochemistryDisplay = false;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             sketcherMinimizerBond* b3 = bondTo(atomPriorities[1].a);
        // CoordGen✔️✔️:             if (b3) {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 b3->hasStereochemistryDisplay = false;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             sketcherMinimizerBond* b4 = bondTo(atomPriorities[2].a);
        // CoordGen✔️✔️:             if (b4) {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 b4->hasStereochemistryDisplay = false;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             int readS = readStereochemistry(true);
        // CoordGen✔️✔️:             readS = -readS; // inverting stereochemistry cause isR is in
        // CoordGen✔️✔️:                             // sketcher coords and readStereo in coordgen coords
        // CoordGen✔️✔️:                             // (flipped y)
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             if ((readS == -1 && isR) || (readS == 1 && !isR)) { // inverting
        // CoordGen✔️✔️:                 invert = true;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 if (b1) {
        // CoordGen✔️✔️:                     if (!four || mainAtom == atomPriorities[0].a ||
        // CoordGen✔️✔️:                         (!sketcherMinimizer::sameRing(this,
        // CoordGen✔️✔️:                                                       atomPriorities[0].a) &&
        // CoordGen✔️✔️:                          !atomPriorities[0].a->hasStereochemistrySet)) {
        // CoordGen✔️✔️:                         //          cerr << "and setting it "<<endl;
        // CoordGen✔️✔️:                         bool reverse = false;
        // CoordGen✔️✔️:                         if (b1->startAtom != this) {
        // CoordGen✔️✔️:                             reverse = true;
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                         b1->isWedge = !invert;
        // CoordGen✔️✔️:                         b1->hasStereochemistryDisplay = true;
        // CoordGen✔️✔️:                         b1->isReversed = reverse;
        // CoordGen✔️✔️:                     } else {
        // CoordGen✔️✔️:                         b1->hasStereochemistryDisplay = false;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 if (four) {
        // CoordGen✔️✔️:                     sketcherMinimizerBond* b2 = bondTo(atomPriorities[3].a);
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                     if (b2) {
        // CoordGen✔️✔️:                         if (mainAtom == atomPriorities[3].a ||
        // CoordGen✔️✔️:                             (!sketcherMinimizer::sameRing(
        // CoordGen✔️✔️:                                  this, atomPriorities[3].a) &&
        // CoordGen✔️✔️:                              !atomPriorities[3].a->hasStereochemistrySet)) {
        // CoordGen✔️✔️:                             bool reverse = false;
        // CoordGen✔️✔️:                             if (b2->startAtom != this) {
        // CoordGen✔️✔️:                                 reverse = true;
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                             b2->isWedge = invert;
        // CoordGen✔️✔️:                             b2->hasStereochemistryDisplay = true;
        // CoordGen✔️✔️:                             b2->isReversed = reverse;
        // CoordGen✔️✔️:                         } else {
        // CoordGen✔️✔️:                             b2->hasStereochemistryDisplay = false;
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         else {
        // CoordGen✔️✔️:             for (auto b : bonds) {
        // CoordGen✔️✔️:                 b->hasStereochemistryDisplay = false;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source clockwise substituent ordering, CIP/ring fallback,
        // wedge choice and read-back inversion. Helpers preserve repeated
        // source branch conditions. Cost: source local vectors/graph scans;
        // two actual stack dummy values, no dummy heap/graph allocation or runtime owner.
        assert_eq!(self.atoms[a.0].neighbors.len(), self.atoms[a.0].bonds.len());
        if !self.atoms[a.0].has_stereochemistry_set {
            return;
        }
        if !self.atoms[a.0].can_be_chiral() {
            self.atoms[a.0].has_stereochemistry_set = false;
            return;
        }
        let mut locals = self.stereo_dummies(a);
        let h = AtomIndex(self.atoms.len());
        let lp = AtomIndex(self.atoms.len() + 1);
        self.write_stereo_with_dummies(a, h, lp, &mut locals);
    }
    fn write_stereo_with_dummies(
        &mut self,
        a: AtomIndex,
        h: AtomIndex,
        lp: AtomIndex,
        locals: &mut [Atom; 2],
    ) {
        let (neighbors, bonds, _angles) = ordered_for_stereo(a, &self.atoms);
        let dummy = if matches!(self.atoms[a.0].atomic_number, 7 | 16)
            && self.atoms[a.0].implicit_hs == 0
            && bonds.len() == 3
        {
            lp
        } else {
            h
        };
        let mut priorities: Vec<_> = neighbors
            .into_iter()
            .map(|atom| AtomPriority { atom, priority: 0 })
            .collect();
        let mut four = true;
        if priorities.len() == 3 {
            four = false;
            priorities.push(AtomPriority {
                atom: dummy,
                priority: 0,
            });
        }
        let mut is_stereo = cip::set_priorities(
            &mut priorities,
            a,
            &self.atoms,
            locals,
            &self.bonds,
            &self.rings,
        );
        if !is_stereo && !self.atoms[a.0].ignore_ring_chirality {
            self.atoms[a.0].has_ring_chirality = true;
            is_stereo = cip::set_priorities(
                &mut priorities,
                a,
                &self.atoms,
                locals,
                &self.bonds,
                &self.rings,
            );
        }
        if !is_stereo {
            self.atoms[a.0].has_ring_chirality = false;
        }
        let mut ordered = priorities.clone();
        self.order_atom_priorities_with_locals(&mut ordered, a, Some(locals));
        if is_stereo {
            if !four && ordered[0].atom == dummy {
                ordered.push(ordered[0]);
                ordered.insert(0, ordered[3]);
                ordered.remove(1);
                ordered.remove(3);
            }
            let mut start = 0;
            for i in 0..priorities.len() {
                if priorities[i].atom == ordered[0].atom {
                    start = i;
                    break;
                }
            }
            for _ in 0..start {
                priorities.push(priorities[0]);
                priorities.remove(0);
            }
            if four && priorities[1].atom == ordered[3].atom {
                priorities.push(priorities[0]);
                priorities.remove(0);
            }
            let mut main = None;
            if four {
                if priorities[0].atom == ordered[0].atom {
                    main = Some(priorities[0].atom);
                }
                if priorities[3].atom == ordered[0].atom {
                    main = Some(priorities[3].atom);
                }
            }
            self.write_wedge_pair(a, &priorities, four, main, false);
            if let Some(b) = self.atoms[a.0].bond_to(priorities[1].atom) {
                self.bonds[b.0].stereochemistry_display = false;
            }
            if let Some(b) = self.atoms[a.0].bond_to(priorities[2].atom) {
                self.bonds[b.0].stereochemistry_display = false;
            }
            let read = -self.read_stereochemistry(a, true);
            if (read == -1 && self.atoms[a.0].is_r) || (read == 1 && !self.atoms[a.0].is_r) {
                self.write_wedge_pair(a, &priorities, four, main, true);
            }
        } else {
            for &b in &self.atoms[a.0].bonds {
                self.bonds[b.0].stereochemistry_display = false;
            }
        }
    }
    fn write_wedge_pair(
        &mut self,
        a: AtomIndex,
        priorities: &[AtomPriority],
        four: bool,
        main: Option<AtomIndex>,
        invert: bool,
    ) {
        let n = priorities[0].atom;
        if let Some(b) = self.atoms[a.0].bond_to(n) {
            if !four
                || main == Some(n)
                || (share_a_ring(a, n, &self.atoms, &self.rings).is_none()
                    && !self.atoms[n.0].has_stereochemistry_set)
            {
                self.bonds[b.0].is_wedge = !invert;
                self.bonds[b.0].stereochemistry_display = true;
                self.bonds[b.0].is_reversed = self.bonds[b.0].start != a;
            } else {
                self.bonds[b.0].stereochemistry_display = false;
            }
        }
        if four {
            let n = priorities[3].atom;
            if let Some(b) = self.atoms[a.0].bond_to(n) {
                if main == Some(n)
                    || (share_a_ring(a, n, &self.atoms, &self.rings).is_none()
                        && !self.atoms[n.0].has_stereochemistry_set)
                {
                    self.bonds[b.0].is_wedge = invert;
                    self.bonds[b.0].stereochemistry_display = true;
                    self.bonds[b.0].is_reversed = self.bonds[b.0].start != a;
                } else {
                    self.bonds[b.0].stereochemistry_display = false;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_wedge_reader_sets_priorities_and_keeps_dummy_atoms_local() {
        let mut g = Graph::default();
        let c = g.add_component();
        let center = g.add_atom(c);
        let f = g.add_atom(c);
        let o = g.add_atom(c);
        let n = g.add_atom(c);
        g.atoms[f.0].atomic_number = 9;
        g.atoms[o.0].atomic_number = 8;
        g.atoms[n.0].atomic_number = 7;
        let cf = g.add_bond(c, center, f);
        g.add_bond(c, center, o);
        g.add_bond(c, center, n);
        g.update_component(c);
        g.atoms[f.0].coordinates = Point::new(1.0, 0.0);
        g.atoms[o.0].coordinates = Point::new(0.0, 1.0);
        g.atoms[n.0].coordinates = Point::new(-1.0, 0.0);
        g.bonds[cf.0].stereochemistry_display = true;
        g.bonds[cf.0].is_wedge = true;
        assert_eq!(g.atoms[center.0].implicit_hs, 1);
        assert_eq!(g.read_stereochemistry(center, false), 1);
        assert_eq!(g.atoms[center.0].rs_priorities, vec![0, 1, 2, 3]);
        assert!(g.atoms[center.0].is_stereogenic);
        assert!(!g.atoms[center.0].clockwise_invert);
        assert_eq!(g.atoms.len(), 4);
        assert_eq!(g.components[c.0].atoms.len(), 4);
        g.atoms[center.0].has_stereochemistry_set = true;
        g.atoms[center.0].is_r = true;
        g.write_stereochemistry(center);
        assert_eq!(g.atoms.len(), 4);
        assert_eq!(-g.read_stereochemistry(center, true), 1);
    }

    #[test]
    fn source_atom_boundaries_include_metal_metalloids_and_upper_only_3d_check() {
        assert!(is_metal(32));
        assert!(is_metal(84));
        assert!(!is_metal(33));
        assert!(!is_metal(113));
        let mut a = Atom::default();
        assert!(!a.has_valid_3d_coordinates());
        a.xyz = [f32::NEG_INFINITY, 0.0, 0.0];
        assert!(a.has_valid_3d_coordinates());
        a.xyz[1] = f32::NAN;
        assert!(!a.has_valid_3d_coordinates());
        let mut sequence = vec![0, 1, 2];
        assert!(match_cip_sequence(&mut sequence, &mut vec![0, 1, 2, 3]));
        assert_eq!(sequence, vec![0, 1, 2, 3]);
        assert!(!match_cip_sequence(
            &mut vec![1, 0, 2, 3],
            &mut vec![0, 1, 2, 3]
        ));
        let mut g = Graph::default();
        let c = g.add_component();
        let root = g.add_atom(c);
        let vector = single_addition_vector(root, &g.atoms, &g.rings);
        assert_eq!(vector.x.to_bits(), (-0.0_f32).to_bits());
        assert_eq!(
            addition_vector_of_group(&[root], &g.atoms),
            Point::new(50.0, 0.0)
        );
    }
}
