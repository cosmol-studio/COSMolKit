//! Source macrocycle geometry and constraints. Search integration is completed with the ring builders.
use super::graph::{AtomIndex, BondIndex, Graph, RingIndex};
use super::maths::{BOND_LENGTH, MACROCYCLE, Point, same_side};
use super::polyomino::{HexCoord, Polyomino, Vertex};
use std::collections::{BTreeMap, VecDeque};

#[derive(Debug, Clone)]
pub(super) struct DoubleBondConstraint {
    pub trans: bool,
    pub previous: usize,
    pub atom1: usize,
    pub atom2: usize,
    pub following: usize,
}
#[derive(Debug, Clone)]
pub(super) struct RingConstraint {
    pub force_outside: bool,
    pub atom: usize,
    pub ring: RingIndex,
}
#[derive(Debug, Clone, Default)]
pub(super) struct PathRestraints {
    pub hetero_atoms: Vec<usize>,
    pub substituted_atoms: Vec<(usize, i32)>,
}
#[derive(Debug, Clone, Default)]
pub(super) struct PathConstraints {
    pub double_bonds: Vec<DoubleBondConstraint>,
    pub rings: Vec<RingConstraint>,
    pub force_outside: Vec<usize>,
}

pub(super) fn find_bond_to_open(g: &Graph, ring: RingIndex) -> Option<BondIndex> {
    // CoordGen✔️✔️: sketcherMinimizerBond*
    // CoordGen✔️✔️: CoordgenMacrocycleBuilder::findBondToOpen(sketcherMinimizerRing* ring) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     sketcherMinimizerBond* bestBond = nullptr;
    // CoordGen✔️✔️:     float bestScore = 0.f;
    // CoordGen✔️✔️:     for (sketcherMinimizerBond* bond : ring->_bonds) {
    // CoordGen✔️✔️:         float score = 0.f;
    // CoordGen✔️✔️:         if (ring->isMacrocycle()) {
    // CoordGen✔️✔️:             if (bond->getBondOrder() != 1) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             bool nextToMultipleBond = false;
    // CoordGen✔️✔️:             for (auto otherBond : bond->getStartAtom()->bonds) {
    // CoordGen✔️✔️:                 if (otherBond->isStereo()) {
    // CoordGen✔️✔️:                     nextToMultipleBond = true;
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (auto otherBond : bond->getEndAtom()->bonds) {
    // CoordGen✔️✔️:                 if (otherBond->isStereo()) {
    // CoordGen✔️✔️:                     nextToMultipleBond = true;
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (nextToMultipleBond) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         score += bond->rings.size() * 10;
    // CoordGen✔️✔️:         score += bond->getStartAtom()->neighbors.size();
    // CoordGen✔️✔️:         score += bond->getEndAtom()->neighbors.size();
    // CoordGen✔️✔️:         score /= bond->crossingBondPenaltyMultiplier;
    // CoordGen✔️✔️:         if (bestBond == nullptr || score < bestScore) {
    // CoordGen✔️✔️:             bestScore = score;
    // CoordGen✔️✔️:             bestBond = bond;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return bestBond;
    // CoordGen✔️✔️: }
    // Behavior/cost: same bond order, strict first tie and f32 accumulation; adjacency scans unchanged.
    let mut best = None;
    let mut best_score = 0.0_f32;
    for &b in &g.rings[ring].bonds {
        let bond = &g.bonds[b.0];
        if g.rings[ring].is_macrocycle() {
            if bond.order != 1 {
                continue;
            }
            let mut next_to_multiple = false;
            for &other in &g.atoms[bond.start.0].bonds {
                if g.is_stereo(other) {
                    next_to_multiple = true;
                    break;
                }
            }
            for &other in &g.atoms[bond.end.0].bonds {
                if g.is_stereo(other) {
                    next_to_multiple = true;
                    break;
                }
            }
            if next_to_multiple {
                continue;
            }
        }
        let mut score = 0.0_f32;
        score += (bond.rings.len() * 10) as f32;
        score += g.atoms[bond.start.0].neighbors.len() as f32;
        score += g.atoms[bond.end.0].neighbors.len() as f32;
        score /= bond.crossing_penalty_multiplier;
        if best.is_none() || score < best_score {
            best_score = score;
            best = Some(b);
        }
    }
    best
}

pub(super) fn number_of_children(g: &Graph, atom: AtomIndex, parent: AtomIndex) -> i32 {
    // CoordGen✔️✔️: int CoordgenMacrocycleBuilder::getNumberOfChildren(
    // CoordGen✔️✔️:     sketcherMinimizerAtom* a, sketcherMinimizerAtom* parent) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     int n = 0;
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, bool> visited;
    // CoordGen✔️✔️:     queue<sketcherMinimizerAtom*> q;
    // CoordGen✔️✔️:     q.push(a);
    // CoordGen✔️✔️:     visited[parent] = true;
    // CoordGen✔️✔️:     while (!q.empty()) {
    // CoordGen✔️✔️:         sketcherMinimizerAtom* thisA = q.front();
    // CoordGen✔️✔️:         q.pop();
    // CoordGen✔️✔️:         visited[thisA] = true;
    // CoordGen✔️✔️:         n++;
    // CoordGen✔️✔️:         for (auto n : thisA->neighbors) {
    // CoordGen✔️✔️:             if (visited[n]) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             q.push(n);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return n;
    // CoordGen✔️✔️: }
    // Behavior/cost: same pop-time visitation, duplicate queued pops and ordered-map lookup cost; map traversal is never observed.
    let mut n = 0;
    let mut visited = BTreeMap::new();
    let mut q = VecDeque::from([atom]);
    visited.insert(parent, true);
    while let Some(a) = q.pop_front() {
        visited.insert(a, true);
        n += 1;
        for &neighbor in &g.atoms[a.0].neighbors {
            if *visited.entry(neighbor).or_insert(false) {
                continue;
            }
            q.push_back(neighbor);
        }
    }
    n
}

pub(super) fn path_restraints(g: &Graph, atoms: &[AtomIndex]) -> PathRestraints {
    // CoordGen✔️✔️: pathRestraints CoordgenMacrocycleBuilder::getPathRestraints(
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*>& atoms) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     pathRestraints pr;
    // CoordGen✔️✔️:     vector<int> heteroAtoms;
    // CoordGen✔️✔️:     vector<pair<int, int>> substitutedAtoms;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < atoms.size(); i++) {
    // CoordGen✔️✔️:         if (atoms[i]->atomicNumber != 6) {
    // CoordGen✔️✔️:             heteroAtoms.push_back(i);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (atoms[i]->neighbors.size() != 2) {
    // CoordGen✔️✔️:             int totN = 0;
    // CoordGen✔️✔️:             int prevI = static_cast<int>((i + atoms.size() - 1) % atoms.size());
    // CoordGen✔️✔️:             int postI = (i + 1) % atoms.size();
    // CoordGen✔️✔️:             for (unsigned int j = 0; j < atoms[i]->neighbors.size(); j++) {
    // CoordGen✔️✔️:                 sketcherMinimizerAtom* n = atoms[i]->neighbors[j];
    // CoordGen✔️✔️:                 if (n == atoms[prevI]) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (n == atoms[postI]) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 totN += getNumberOfChildren(n, atoms[i]);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             substitutedAtoms.emplace_back(i, totN);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     pr.heteroAtoms = heteroAtoms;
    // CoordGen✔️✔️:     pr.substitutedAtoms = substitutedAtoms;
    // CoordGen✔️✔️:     return pr;
    // CoordGen✔️✔️: }
    // Behavior/cost: same source atom/neighbor ordering and child counts; buffers and traversal unchanged.
    let mut pr = PathRestraints::default();
    for (i, &a) in atoms.iter().enumerate() {
        if g.atoms[a.0].atomic_number != 6 {
            pr.hetero_atoms.push(i);
        }
        if g.atoms[a.0].neighbors.len() != 2 {
            let mut total = 0;
            let previous = (i + atoms.len() - 1) % atoms.len();
            let following = (i + 1) % atoms.len();
            for &neighbor in &g.atoms[a.0].neighbors {
                if neighbor == atoms[previous] {
                    continue;
                }
                if neighbor == atoms[following] {
                    continue;
                }
                total += number_of_children(g, neighbor, a);
            }
            pr.substituted_atoms.push((i, total));
        }
    }
    pr
}

pub(super) fn ring_constraints(g: &Graph, atoms: &[AtomIndex]) -> Vec<RingConstraint> {
    // CoordGen✔️✔️: vector<ringConstraint> CoordgenMacrocycleBuilder::getRingConstraints(
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*>& atoms) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<ringConstraint> out;
    // CoordGen✔️✔️:     for (int i = 0; i < static_cast<int>(atoms.size()); i++) {
    // CoordGen✔️✔️:         sketcherMinimizerAtom* a = atoms[i];
    // CoordGen✔️✔️:         if (a->rings.size() > 1) {
    // CoordGen✔️✔️:             for (unsigned int rr = 0; rr < a->rings.size(); rr++) {
    // CoordGen✔️✔️:                 sketcherMinimizerRing* r = a->rings[rr];
    // CoordGen✔️✔️:                 if (r->_atoms.size() < MACROCYCLE) { // this excludes the
    // CoordGen✔️✔️:                                                      // current cycle and all
    // CoordGen✔️✔️:                                                      // fused macrocycles
    // CoordGen✔️✔️:                     bool forceOutside = false;
    // CoordGen✔️✔️:                     for (auto n : a->neighbors) {
    // CoordGen✔️✔️:                         if (find(atoms.begin(), atoms.end(), n) ==
    // CoordGen✔️✔️:                             atoms.end()) {
    // CoordGen✔️✔️:                             if (r->containsAtom(n)) {
    // CoordGen✔️✔️:                                 forceOutside = true;
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                             break;
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     out.emplace_back(i, r, forceOutside);
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior/cost: same first external-neighbor break including a neighbor outside this small ring; same nested scans.
    let mut out = Vec::new();
    for (i, &a) in atoms.iter().enumerate() {
        if g.atoms[a.0].rings.len() > 1 {
            for &r in &g.atoms[a.0].rings {
                if g.rings[r].atoms.len() < MACROCYCLE {
                    let mut force_outside = false;
                    for &neighbor in &g.atoms[a.0].neighbors {
                        if !atoms.contains(&neighbor) {
                            if g.rings[r].atoms.contains(&neighbor) {
                                force_outside = true;
                            }
                            break;
                        }
                    }
                    out.push(RingConstraint {
                        atom: i,
                        ring: r,
                        force_outside,
                    });
                }
            }
        }
    }
    out
}

pub(super) fn double_bond_constraints(g: &Graph, atoms: &[AtomIndex]) -> Vec<DoubleBondConstraint> {
    // CoordGen✔️✔️: vector<doubleBondConstraint>
    // CoordGen✔️✔️: CoordgenMacrocycleBuilder::getDoubleBondConstraints(
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*>& atoms) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<doubleBondConstraint> out;
    // CoordGen✔️✔️:     if (atoms.size() >= MACROCYCLE) {
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < atoms.size(); i++) {
    // CoordGen✔️✔️:             unsigned int index = i;
    // CoordGen✔️✔️:             unsigned int index2 = (i + 1) % atoms.size();
    // CoordGen✔️✔️:             sketcherMinimizerBond* b =
    // CoordGen✔️✔️:                 sketcherMinimizer::getBond(atoms[i], atoms[index2]);
    // CoordGen✔️✔️:             if (!b) {
    // CoordGen✔️✔️:                 cerr << "bad input to get double bond constraints" << endl;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (b->bondOrder != 2) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             bool smallRingBond = false;
    // CoordGen✔️✔️:             if (b->rings.size() > 1) {
    // CoordGen✔️✔️:                 for (auto& ring : b->rings) {
    // CoordGen✔️✔️:                     if (ring->_atoms.size() < MACROCYCLE) {
    // CoordGen✔️✔️:                         smallRingBond = true;
    // CoordGen✔️✔️:                         break;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (smallRingBond) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             int previousI =
    // CoordGen✔️✔️:                 static_cast<int>((i + atoms.size() - 1) % atoms.size());
    // CoordGen✔️✔️:             int followingI = (i + 2) % atoms.size();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             bool isTrans = !b->isZ; // is the atom trans in the ring? (isZ
    // CoordGen✔️✔️:                                     // stores the absolute chirality)
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             if (b->startAtom !=
    // CoordGen✔️✔️:                 atoms[i]) { // atoms[i] could be the end atom of b
    // CoordGen✔️✔️:                 int swap = previousI;
    // CoordGen✔️✔️:                 previousI = followingI;
    // CoordGen✔️✔️:                 followingI = swap;
    // CoordGen✔️✔️:                 index = index2;
    // CoordGen✔️✔️:                 index2 = i;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (b->startAtomCIPFirstNeighbor() != atoms[previousI]) {
    // CoordGen✔️✔️:                 isTrans = !isTrans;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (b->endAtomCIPFirstNeighbor() != atoms[followingI]) {
    // CoordGen✔️✔️:                 isTrans = !isTrans;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             doubleBondConstraint constraint;
    // CoordGen✔️✔️:             constraint.trans = isTrans;
    // CoordGen✔️✔️:             constraint.atom1 = index;
    // CoordGen✔️✔️:             constraint.atom2 = index2;
    // CoordGen✔️✔️:             constraint.previousAtom = previousI;
    // CoordGen✔️✔️:             constraint.followingAtom = followingI;
    // CoordGen✔️✔️:             out.push_back(constraint);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior/cost: same bond lookup, endpoint/CIP flips and partial output on missing ring edge; same adjacency/ring cost.
    let mut out = Vec::new();
    if atoms.len() >= MACROCYCLE {
        for i in 0..atoms.len() {
            let mut index = i;
            let mut index2 = (i + 1) % atoms.len();
            let Some(b) = g.atoms[atoms[i].0].bond_to(atoms[index2]) else {
                eprintln!("bad input to get double bond constraints");
                break;
            };
            let bond = &g.bonds[b.0];
            if bond.order != 2 {
                continue;
            }
            let mut small_ring_bond = false;
            if bond.rings.len() > 1 {
                for &r in &bond.rings {
                    if g.rings[r].atoms.len() < MACROCYCLE {
                        small_ring_bond = true;
                        break;
                    }
                }
            }
            if small_ring_bond {
                continue;
            }
            let mut previous = (i + atoms.len() - 1) % atoms.len();
            let mut following = (i + 2) % atoms.len();
            let mut trans = !bond.is_z;
            if bond.start != atoms[i] {
                std::mem::swap(&mut previous, &mut following);
                index = index2;
                index2 = i;
            }
            if g.start_cip_first_neighbor(b) != Some(atoms[previous]) {
                trans = !trans;
            }
            if g.end_cip_first_neighbor(b) != Some(atoms[following]) {
                trans = !trans;
            }
            out.push(DoubleBondConstraint {
                trans,
                atom1: index,
                atom2: index2,
                previous,
                following,
            });
        }
    }
    out
}

pub(super) fn path_constraints(g: &Graph, atoms: &[AtomIndex]) -> PathConstraints {
    // CoordGen✔️✔️: pathConstraints CoordgenMacrocycleBuilder::getPathConstraints(
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*>& atoms) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     pathConstraints pc;
    // CoordGen✔️✔️:     pc.doubleBonds = getDoubleBondConstraints(atoms);
    // CoordGen✔️✔️:     pc.ringConstraints = getRingConstraints(atoms);
    // CoordGen✔️✔️:     return pc;
    // CoordGen✔️✔️: }
    // Behavior/cost: same helper order and empty forceOutside vector; no additional traversal.
    PathConstraints {
        double_bonds: double_bond_constraints(g, atoms),
        rings: ring_constraints(g, atoms),
        force_outside: Vec::new(),
    }
}

pub(super) fn coords_of_vertex(v: Vertex) -> Point {
    // CoordGen✔️✔️: sketcherMinimizerPointF
    // CoordGen✔️✔️: CoordgenMacrocycleBuilder::coordsOfVertex(vertexCoords& v) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     return sketcherMinimizerPointF(
    // CoordGen✔️✔️:         static_cast<float>(BONDLENGTH * SQRT3HALF * v.x -
    // CoordGen✔️✔️:                            BONDLENGTH * SQRT3HALF * v.z),
    // CoordGen✔️✔️:         static_cast<float>(-BONDLENGTH * 0.5 * v.x + BONDLENGTH * v.y +
    // CoordGen✔️✔️:                            -BONDLENGTH * 0.5 * v.z));
    // CoordGen✔️✔️: }
    // Behavior/cost: preserves double products and the integral BONDLENGTH*v.y subexpression before conversion; constant work.
    Point::new(
        (BOND_LENGTH as f64 * 0.8660254037844386 * v.x as f64
            - BOND_LENGTH as f64 * 0.8660254037844386 * v.z as f64) as f32,
        (-(BOND_LENGTH as f64) * 0.5 * v.x as f64
            + (BOND_LENGTH as i32 * v.y) as f64
            + -(BOND_LENGTH as f64) * 0.5 * v.z as f64) as f32,
    )
}

pub(super) fn check_double_bond_constraints(
    constraints: &[DoubleBondConstraint],
    vertices: &[Vertex],
    start: usize,
) -> bool {
    // CoordGen✔️✔️: bool CoordgenMacrocycleBuilder::checkDoubleBoundConstraints(
    // CoordGen✔️✔️:     vector<doubleBondConstraint>& dbConstraints, vector<vertexCoords>& vertices,
    // CoordGen✔️✔️:     int& startI) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (auto& dbConstraint : dbConstraints) {
    // CoordGen✔️✔️:         size_t counter = (startI + dbConstraint.previousAtom) % vertices.size();
    // CoordGen✔️✔️:         sketcherMinimizerPointF p1 = coordsOfVertex(vertices[counter]);
    // CoordGen✔️✔️:         counter = (startI + dbConstraint.atom1) % vertices.size();
    // CoordGen✔️✔️:         sketcherMinimizerPointF p2 = coordsOfVertex(vertices[counter]);
    // CoordGen✔️✔️:         counter = startI + dbConstraint.atom2;
    // CoordGen✔️✔️:         if (counter >= vertices.size()) {
    // CoordGen✔️✔️:             counter -= vertices.size();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerPointF p3 = coordsOfVertex(vertices[counter]);
    // CoordGen✔️✔️:         counter = startI + dbConstraint.followingAtom;
    // CoordGen✔️✔️:         if (counter >= vertices.size()) {
    // CoordGen✔️✔️:             counter -= vertices.size();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerPointF p4 = coordsOfVertex(vertices[counter]);
    // CoordGen✔️✔️:         if (sketcherMinimizerMaths::sameSide(p1, p4, p2, p3) ==
    // CoordGen✔️✔️:             dbConstraint.trans) {
    // CoordGen✔️✔️:             return false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return true;
    // CoordGen✔️✔️: }
    // Behavior/cost: same modulo versus one-subtraction cases and strict geometry result; linear constraint work.
    for db in constraints {
        let counter = (start + db.previous) % vertices.len();
        let p1 = coords_of_vertex(vertices[counter]);
        let counter = (start + db.atom1) % vertices.len();
        let p2 = coords_of_vertex(vertices[counter]);
        let mut counter = start + db.atom2;
        if counter >= vertices.len() {
            counter -= vertices.len();
        }
        let p3 = coords_of_vertex(vertices[counter]);
        let mut counter = start + db.following;
        if counter >= vertices.len() {
            counter -= vertices.len();
        }
        let p4 = coords_of_vertex(vertices[counter]);
        if same_side(p1, p4, p2, p3) == db.trans {
            return false;
        }
    }
    true
}

pub(super) fn vertex_neighbor_ns(p: &mut Polyomino, path: &[Vertex]) -> Vec<i32> {
    // CoordGen✔️✔️: bool CoordgenMacrocycleBuilder::checkRingConstraints(
    // CoordGen✔️✔️:     vector<ringConstraint>& ringConstraints, Polyomino& p,
    // CoordGen✔️✔️:     vector<vertexCoords>& path, vector<int>& neighborNs,
    // CoordGen✔️✔️:     int& startI) const // make sure that all shared atoms with a fused small
    // CoordGen✔️✔️:                        // ring map to the same hexagon
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     std::map<sketcherMinimizerRing*, vector<hexCoords>> allowedHexs;
    // CoordGen✔️✔️:     for (auto& ringConstraint : ringConstraints) {
    // CoordGen✔️✔️:         unsigned int counter = (ringConstraint.atom + startI) % path.size();
    // CoordGen✔️✔️:         if (ringConstraint.forceOutside) {
    // CoordGen✔️✔️:             if (neighborNs[counter] != 1) {
    // CoordGen✔️✔️:                 return false;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerRing* r = ringConstraint.ring;
    // CoordGen✔️✔️:         vector<hexCoords> newPos = p.freeVertexNeighborPositions(path[counter]);
    // CoordGen✔️✔️:         vector<hexCoords> oldPos = allowedHexs[r];
    // CoordGen✔️✔️:         vector<hexCoords> nextPos;
    // CoordGen✔️✔️:         if (oldPos.empty()) {
    // CoordGen✔️✔️:             nextPos = newPos;
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             for (auto toCheck : newPos) {
    // CoordGen✔️✔️:                 if (find(oldPos.begin(), oldPos.end(), toCheck) !=
    // CoordGen✔️✔️:                     oldPos.end()) {
    // CoordGen✔️✔️:                     // hexCoords was already marked as allowed and is now
    // CoordGen✔️✔️:                     // confirmed
    // CoordGen✔️✔️:                     nextPos.push_back(toCheck);
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (nextPos.empty()) {
    // CoordGen✔️✔️:             return false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         allowedHexs[r] = nextPos;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return true;
    // CoordGen✔️✔️: }
    // CoordGen✔️✔️: vector<int>
    // CoordGen✔️✔️: CoordgenMacrocycleBuilder::getVertexNeighborNs(Polyomino& p,
    // CoordGen✔️✔️:                                                vector<vertexCoords>& path) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<int> out;
    // CoordGen✔️✔️:     out.reserve(path.size());
    // CoordGen✔️✔️:     for (auto i : path) {
    // CoordGen✔️✔️:         out.push_back(static_cast<int>(p.hexagonsAtVertex(i)));
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior/cost: same contour order, reserved output and constant lattice queries per vertex.
    let mut out = Vec::with_capacity(path.len());
    for &v in path {
        out.push(p.hexagons_at_vertex(v) as i32);
    }
    out
}

pub(super) fn lowest_period(neighbors: &[i32]) -> usize {
    // CoordGen✔️✔️: int CoordgenMacrocycleBuilder::getLowestPeriod(
    // CoordGen✔️✔️:     std::vector<int>& neighbors) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (unsigned int period = 1; period < neighbors.size(); period++) {
    // CoordGen✔️✔️:         bool hasDifference = false;
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < neighbors.size(); i++) {
    // CoordGen✔️✔️:             unsigned int i2 = (i + period) % neighbors.size();
    // CoordGen✔️✔️:             if (neighbors[i] != neighbors[i2]) {
    // CoordGen✔️✔️:                 hasDifference = true;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (!hasDifference) {
    // CoordGen✔️✔️:             return period;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return static_cast<int>(neighbors.size());
    // CoordGen✔️✔️: }
    // Behavior/cost: same period search and first difference, quadratic worst case without extra buffers.
    for period in 1..neighbors.len() {
        let mut difference = false;
        for i in 0..neighbors.len() {
            let i2 = (i + period) % neighbors.len();
            if neighbors[i] != neighbors[i2] {
                difference = true;
                break;
            }
        }
        if !difference {
            return period;
        }
    }
    neighbors.len()
}

pub(super) fn write_polyomino_coordinates(
    g: &mut Graph,
    path: &[Vertex],
    atoms: &[AtomIndex],
    start: usize,
) {
    // CoordGen✔️✔️: void CoordgenMacrocycleBuilder::writePolyominoCoordinates(
    // CoordGen✔️✔️:     vector<vertexCoords>& path, const vector<sketcherMinimizerAtom*>& atoms,
    // CoordGen✔️✔️:     int startI) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (unsigned int n = 0; n < atoms.size(); n++) {
    // CoordGen✔️✔️:         unsigned int counter = (n + startI) % path.size();
    // CoordGen✔️✔️:         vertexCoords hCoords = path[counter];
    // CoordGen✔️✔️:         if (!atoms[n]->coordinatesSet) {
    // CoordGen✔️✔️:             atoms[n]->setCoordinates(coordsOfVertex(hCoords));
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same source coordinatesSet guard and rounded setter, linear atom work.
    for (n, &atom) in atoms.iter().enumerate() {
        let counter = (n + start) % path.len();
        let v = path[counter];
        if !g.atoms[atom.0].coordinates_set {
            g.atoms[atom.0].set_coordinates(coords_of_vertex(v));
        }
    }
}

pub(super) fn check_ring_constraints(
    constraints: &[RingConstraint],
    p: &mut Polyomino,
    path: &[Vertex],
    neighbor_ns: &[i32],
    start: usize,
) -> bool {
    // CoordGen✔️✔️: bool CoordgenMacrocycleBuilder::checkRingConstraints(
    // CoordGen✔️✔️:     vector<ringConstraint>& ringConstraints, Polyomino& p,
    // CoordGen✔️✔️:     vector<vertexCoords>& path, vector<int>& neighborNs,
    // CoordGen✔️✔️:     int& startI) const // make sure that all shared atoms with a fused small
    // CoordGen✔️✔️:                        // ring map to the same hexagon
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     std::map<sketcherMinimizerRing*, vector<hexCoords>> allowedHexs;
    // CoordGen✔️✔️:     for (auto& ringConstraint : ringConstraints) {
    // CoordGen✔️✔️:         unsigned int counter = (ringConstraint.atom + startI) % path.size();
    // CoordGen✔️✔️:         if (ringConstraint.forceOutside) {
    // CoordGen✔️✔️:             if (neighborNs[counter] != 1) {
    // CoordGen✔️✔️:                 return false;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerRing* r = ringConstraint.ring;
    // CoordGen✔️✔️:         vector<hexCoords> newPos = p.freeVertexNeighborPositions(path[counter]);
    // CoordGen✔️✔️:         vector<hexCoords> oldPos = allowedHexs[r];
    // CoordGen✔️✔️:         vector<hexCoords> nextPos;
    // CoordGen✔️✔️:         if (oldPos.empty()) {
    // CoordGen✔️✔️:             nextPos = newPos;
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             for (auto toCheck : newPos) {
    // CoordGen✔️✔️:                 if (find(oldPos.begin(), oldPos.end(), toCheck) !=
    // CoordGen✔️✔️:                     oldPos.end()) {
    // CoordGen✔️✔️:                     // hexCoords was already marked as allowed and is now
    // CoordGen✔️✔️:                     // confirmed
    // CoordGen✔️✔️:                     nextPos.push_back(toCheck);
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (nextPos.empty()) {
    // CoordGen✔️✔️:             return false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         allowedHexs[r] = nextPos;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return true;
    // CoordGen✔️✔️: }
    // Behavior/cost: same ordered constraints and new-position intersection order; map key order is unobserved, logarithmic lookup and bounded lists retained.
    let mut allowed: BTreeMap<RingIndex, Vec<HexCoord>> = BTreeMap::new();
    for constraint in constraints {
        let counter = (constraint.atom + start) % path.len();
        if constraint.force_outside && neighbor_ns[counter] != 1 {
            return false;
        }
        let positions = p.free_vertex_neighbor_positions(path[counter]);
        let old = allowed.entry(constraint.ring).or_default();
        let next = if old.is_empty() {
            positions
        } else {
            positions.into_iter().filter(|v| old.contains(v)).collect()
        };
        if next.is_empty() {
            return false;
        }
        *old = next;
    }
    true
}

pub(super) fn acceptable_shape_score(atom_count: i32) -> i32 {
    // CoordGen✔️✔️: int CoordgenMacrocycleBuilder::acceptableShapeScore(int numberOfAtoms) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (numberOfAtoms < 10) {
    // CoordGen✔️✔️:         return 0;
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         return numberOfAtoms * SUBSTITUTED_ATOM_RESTRAINT / 2;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same positive integer threshold arithmetic, constant work.
    if atom_count < 10 {
        0
    } else {
        atom_count * 10 / 2
    }
}

pub(super) fn remove_duplicates(pols: &mut [Polyomino]) -> Vec<Polyomino> {
    // CoordGen✔️✔️: vector<Polyomino>
    // CoordGen✔️✔️: CoordgenMacrocycleBuilder::removeDuplicates(vector<Polyomino>& pols) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     // This algorithm has potential to be n^2 Could be a potential bottleneck
    // CoordGen✔️✔️:     // for performance
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<Polyomino> out;
    // CoordGen✔️✔️:     for (auto& pol : pols) {
    // CoordGen✔️✔️:         bool duplicate = false;
    // CoordGen✔️✔️:         for (auto& j : out) {
    // CoordGen✔️✔️:             if (pol.isTheSameAs(j)) {
    // CoordGen✔️✔️:                 duplicate = true;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (!duplicate) {
    // CoordGen✔️✔️:             out.push_back(pol);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior/cost: same quadratic comparison, first representative and explicit source deep-copy cost.
    let mut out = Vec::new();
    for pol in pols {
        let mut duplicate = false;
        for other in &out {
            if pol.is_the_same_as(other) {
                duplicate = true;
                break;
            }
        }
        if !duplicate {
            out.push(pol.clone());
        }
    }
    out
}

pub(super) fn list_of_equivalent(p: &mut Polyomino) -> Vec<Polyomino> {
    // CoordGen✔️✔️: vector<Polyomino>
    // CoordGen✔️✔️: CoordgenMacrocycleBuilder::listOfEquivalent(const Polyomino& p)
    // CoordGen✔️✔️:     const // build a list of polyominoes with the same number of
    // CoordGen✔️✔️:           // vertices by removing hexagons with 3 neighbors
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<Polyomino> out;
    // CoordGen✔️✔️:     vector<Hex*> l = p.m_list;
    // CoordGen✔️✔️:     size_t pentagonVs = p.pentagonVertices.size();
    // CoordGen✔️✔️:     for (auto& i : l) {
    // CoordGen✔️✔️:         hexCoords c = i->coords();
    // CoordGen✔️✔️:         if (p.isEquivalentWithout(c)) {
    // CoordGen✔️✔️:             Polyomino newP = p;
    // CoordGen✔️✔️:             newP.pentagonVertices.clear();
    // CoordGen✔️✔️:             newP.removeHex(c);
    // CoordGen✔️✔️:             for (size_t i = 0; i < pentagonVs; i++) {
    // CoordGen✔️✔️:                 newP.markOneVertexAsPentagon();
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             out.push_back(newP);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior/cost: same list copy, candidate order, deep copies and repeated pentagon marking; no whole working-graph clone.
    let mut out = Vec::new();
    let list = p.list.clone();
    let pentagons = p.pentagon_vertices.len();
    for h in list {
        let c = p.hex(h).coord;
        if p.is_equivalent_without(c) {
            let mut new_p = p.clone();
            new_p.pentagon_vertices.clear();
            new_p.remove_hex(c);
            for _ in 0..pentagons {
                new_p.mark_one_vertex_as_pentagon();
            }
            out.push(new_p);
        }
    }
    out
}

pub(super) fn list_of_equivalents(pols: &mut [Polyomino]) -> Vec<Polyomino> {
    // CoordGen✔️✔️: vector<Polyomino>
    // CoordGen✔️✔️: CoordgenMacrocycleBuilder::listOfEquivalents(const vector<Polyomino>& l) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<Polyomino> out;
    // CoordGen✔️✔️:     for (const auto& i : l) {
    // CoordGen✔️✔️:         vector<Polyomino> newV = listOfEquivalent(i);
    // CoordGen✔️✔️:         out.reserve(out.size() + newV.size());
    // CoordGen✔️✔️:         out.insert(out.end(), newV.begin(), newV.end());
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior/cost: same candidate concatenation order and reserved output; Rust moves candidates instead of redundant source value copies.
    let mut out = Vec::new();
    for p in pols {
        let new = list_of_equivalent(p);
        out.reserve(new.len());
        out.extend(new);
    }
    out
}

pub(super) fn build_squared_shapes(mut total: i32) -> Vec<Polyomino> {
    // CoordGen✔️✔️: vector<Polyomino>
    // CoordGen✔️✔️: CoordgenMacrocycleBuilder::buildSquaredShapes(int totVertices) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     // a square like this has 4x + 4 y - 2 vertices. Only do if number of
    // CoordGen✔️✔️:     // vertices (or number of vertices+1) is divisible by 2 but not by 4.  x + y
    // CoordGen✔️✔️:     // = (N + 2)/ 4
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<Polyomino> out;
    // CoordGen✔️✔️:     bool pentagon = false;
    // CoordGen✔️✔️:     if ((totVertices % 2) > 0) {
    // CoordGen✔️✔️:         pentagon = true;
    // CoordGen✔️✔️:         totVertices++;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (totVertices % 4 == 0) {
    // CoordGen✔️✔️:         if (totVertices >= 12) {
    // CoordGen✔️✔️:             // we can build one with ragged borders and even number of y. We'll
    // CoordGen✔️✔️:             // only build the ones alternating rows with length x, x+1, because
    // CoordGen✔️✔️:             // the x, x-1 one is equivant
    // CoordGen✔️✔️:             int xandy = totVertices / 4;
    // CoordGen✔️✔️:             int mid = xandy / 2; // truncate
    // CoordGen✔️✔️:             for (int i = 1; i < mid; ++i) {
    // CoordGen✔️✔️:                 int i2 = xandy - i;
    // CoordGen✔️✔️:                 if ((i2 % 2) == 0 && i > 1) {
    // CoordGen✔️✔️:                     Polyomino p;
    // CoordGen✔️✔️:                     p.buildRaggedBiggerBoxShape(i, i2, pentagon);
    // CoordGen✔️✔️:                     out.insert(out.begin(), p);
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if ((i % 2) == 0 && i2 > 1) {
    // CoordGen✔️✔️:                     Polyomino p;
    // CoordGen✔️✔️:                     p.buildRaggedBiggerBoxShape(i2, i, pentagon);
    // CoordGen✔️✔️:                     out.insert(out.begin(), p);
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         // we'll build the skewed box, the ragged box, the boxes with odd y
    // CoordGen✔️✔️:         // alternating x and x+1, and the boxes with odd y alternating x and x-1
    // CoordGen✔️✔️:         int xandy = (totVertices + 2) / 4;
    // CoordGen✔️✔️:         int mid = xandy / 2; // truncate
    // CoordGen✔️✔️:         for (int i = 1; i < mid + 1;
    // CoordGen✔️✔️:              i++) { // build all possible combinations of shapes
    // CoordGen✔️✔️:             Polyomino p;
    // CoordGen✔️✔️:             p.buildSkewedBoxShape(i, xandy - i, pentagon);
    // CoordGen✔️✔️:             out.insert(out.begin(),
    // CoordGen✔️✔️:                        p); // add at the beginning because we want rounder
    // CoordGen✔️✔️:                            // shapes to be evaluated first (they have more space
    // CoordGen✔️✔️:                            // inside and less risk of substituents clashes
    // CoordGen✔️✔️:             int i2 = xandy - i;
    // CoordGen✔️✔️:             if (i < 2 || i2 < 2) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             {
    // CoordGen✔️✔️:                 Polyomino p;
    // CoordGen✔️✔️:                 p.buildRaggedBoxShape(i, i2, pentagon);
    // CoordGen✔️✔️:                 out.insert(out.begin(), p);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             {
    // CoordGen✔️✔️:                 Polyomino p;
    // CoordGen✔️✔️:                 p.buildRaggedBoxShape(i2, i, pentagon);
    // CoordGen✔️✔️:                 out.insert(out.begin(), p);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (i2 % 2 > 0) {
    // CoordGen✔️✔️:                 Polyomino p;
    // CoordGen✔️✔️:                 p.buildRaggedBiggerBoxShape(i, i2, pentagon);
    // CoordGen✔️✔️:                 out.insert(out.begin(), p);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (i % 2 > 0) {
    // CoordGen✔️✔️:                 Polyomino p;
    // CoordGen✔️✔️:                 p.buildRaggedBiggerBoxShape(i2, i, pentagon);
    // CoordGen✔️✔️:                 out.insert(out.begin(), p);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (i > 2 && i2 % 2 > 0) {
    // CoordGen✔️✔️:                 Polyomino p;
    // CoordGen✔️✔️:                 p.buildRaggedSmallerBoxShape(i, i2, pentagon);
    // CoordGen✔️✔️:                 out.insert(out.begin(), p);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (i2 > 2 && i % 2 > 0) {
    // CoordGen✔️✔️:                 Polyomino p;
    // CoordGen✔️✔️:                 p.buildRaggedSmallerBoxShape(i2, i, pentagon);
    // CoordGen✔️✔️:                 out.insert(out.begin(), p);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return out;
    // CoordGen✔️✔️: }
    // Behavior/cost: same integer branches, fresh Polyomino lifecycle, front insertion ordering and cost; no shape reuse after clear.
    let mut out = Vec::new();
    let mut pentagon = false;
    if total % 2 > 0 {
        pentagon = true;
        total += 1;
    }
    if total % 4 == 0 {
        if total >= 12 {
            let sum = total / 4;
            let mid = sum / 2;
            for i in 1..mid {
                let i2 = sum - i;
                if i2 % 2 == 0 && i > 1 {
                    let mut p = Polyomino::default();
                    p.build_ragged_bigger_box_shape(i, i2, pentagon);
                    out.insert(0, p);
                }
                if i % 2 == 0 && i2 > 1 {
                    let mut p = Polyomino::default();
                    p.build_ragged_bigger_box_shape(i2, i, pentagon);
                    out.insert(0, p);
                }
            }
        }
    } else {
        let sum = (total + 2) / 4;
        let mid = sum / 2;
        for i in 1..mid + 1 {
            let mut p = Polyomino::default();
            p.build_skewed_box_shape(i, sum - i, pentagon);
            out.insert(0, p);
            let i2 = sum - i;
            if i < 2 || i2 < 2 {
                continue;
            }
            let mut p = Polyomino::default();
            p.build_ragged_box_shape(i, i2, pentagon);
            out.insert(0, p);
            let mut p = Polyomino::default();
            p.build_ragged_box_shape(i2, i, pentagon);
            out.insert(0, p);
            if i2 % 2 > 0 {
                let mut p = Polyomino::default();
                p.build_ragged_bigger_box_shape(i, i2, pentagon);
                out.insert(0, p);
            }
            if i % 2 > 0 {
                let mut p = Polyomino::default();
                p.build_ragged_bigger_box_shape(i2, i, pentagon);
                out.insert(0, p);
            }
            if i > 2 && i2 % 2 > 0 {
                let mut p = Polyomino::default();
                p.build_ragged_smaller_box_shape(i, i2, pentagon);
                out.insert(0, p);
            }
            if i2 > 2 && i % 2 > 0 {
                let mut p = Polyomino::default();
                p.build_ragged_smaller_box_shape(i2, i, pentagon);
                out.insert(0, p);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn queued_child_duplicates_are_counted() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a: Vec<_> = (0..5).map(|_| g.add_atom(c)).collect();
        g.atoms[a[0].0].neighbors = vec![a[1], a[2]];
        g.atoms[a[1].0].neighbors = vec![a[0], a[3]];
        g.atoms[a[2].0].neighbors = vec![a[0], a[3]];
        g.atoms[a[3].0].neighbors = vec![a[1], a[2]];
        assert_eq!(number_of_children(&g, a[0], a[4]), 5);
    }

    #[test]
    fn shape_candidates_keep_source_contour_sizes_and_first_copy() {
        for total in [9, 10, 12, 17, 18, 24] {
            let mut shapes = build_squared_shapes(total);
            for p in &mut shapes {
                assert_eq!(p.get_path().len(), total as usize);
            }
        }
        let mut p = Polyomino::default();
        p.build_skewed_box_shape(2, 3, false);
        let mut copies = vec![p.clone(), p];
        assert_eq!(remove_duplicates(&mut copies).len(), 1);
        assert_eq!(lowest_period(&[1, 2, 1, 2]), 2);
        assert_eq!(lowest_period(&[1, 1, 1]), 1);
        assert_eq!(lowest_period(&[]), 0);
    }

    #[test]
    fn double_bond_ring_endpoint_order_is_retained() {
        let mut g = Graph::default();
        let c = g.add_component();
        let atoms: Vec<_> = (0..9).map(|_| g.add_atom(c)).collect();
        for i in 0..9 {
            let b = g.add_bond(c, atoms[i], atoms[(i + 1) % 9]);
            g.bonds[b.0].order = if i == 0 { 2 } else { 1 };
        }
        g.update_component(c);
        g.bonds[0].is_z = true;
        let normal = double_bond_constraints(&g, &atoms);
        assert_eq!(normal.len(), 1);
        assert!(!normal[0].trans);
        assert_eq!(
            (
                normal[0].previous,
                normal[0].atom1,
                normal[0].atom2,
                normal[0].following
            ),
            (8, 0, 1, 2)
        );
        (g.bonds[0].start, g.bonds[0].end) = (atoms[1], atoms[0]);
        let reverse = double_bond_constraints(&g, &atoms);
        assert!(!reverse[0].trans);
        assert_eq!(
            (
                reverse[0].previous,
                reverse[0].atom1,
                reverse[0].atom2,
                reverse[0].following
            ),
            (2, 1, 0, 8)
        );
    }
}

pub(super) fn score_path_constraints(
    pc: &PathConstraints,
    p: &mut Polyomino,
    path: &[Vertex],
    neighbor_ns: &[i32],
    start: usize,
) -> bool {
    // CoordGen✔️✔️: bool CoordgenMacrocycleBuilder::scorePathConstraints(pathConstraints& pc,
    // CoordGen✔️✔️:                                                      Polyomino& p,
    // CoordGen✔️✔️:                                                      vector<vertexCoords>& path,
    // CoordGen✔️✔️:                                                      vector<int>& neighborNs,
    // CoordGen✔️✔️:                                                      int& startI) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (!checkRingConstraints(pc.ringConstraints, p, path, neighborNs,
    // CoordGen✔️✔️:                               startI)) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (!checkDoubleBoundConstraints(pc.doubleBonds, path, startI)) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return true;
    // CoordGen✔️✔️: }
    // Behavior/cost: same ordered early-return constraint checks and work.
    if !check_ring_constraints(&pc.rings, p, path, neighbor_ns, start) {
        return false;
    }
    if !check_double_bond_constraints(&pc.double_bonds, path, start) {
        return false;
    }
    true
}
