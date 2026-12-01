//! Source disconnected and proximity placement helpers.
use super::graph::{AtomIndex, ComponentIndex, Graph};
use super::maths::{self, BOND_LENGTH, EPSILON, Point};
use std::collections::BTreeMap;

pub(super) struct ProximityData {
    pub addition_vectors: Vec<Point>,
    pub centers: Vec<Point>,
    pub counters: Vec<i32>,
}

fn grid_candidates(center: Point, level: u32, step: f32) -> Vec<Point> {
    // CoordGen✔️✔️:         vector<sketcherMinimizerPointF> pointstoTest;
    // CoordGen✔️✔️:         sketcherMinimizerPointF top =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF(0.f, (1 + i) * gridD);
    // CoordGen✔️✔️:         sketcherMinimizerPointF bottom =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF(0.f, -((1 + i) * gridD));
    // CoordGen✔️✔️:         sketcherMinimizerPointF right =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF((1 + i) * gridD, 0.f);
    // CoordGen✔️✔️:         sketcherMinimizerPointF left =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF(-((1 + i) * gridD), 0.f);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         pointstoTest.push_back(centerOfGrid);
    // CoordGen✔️✔️:         pointstoTest.push_back(right);
    // CoordGen✔️✔️:         pointstoTest.push_back(left);
    // CoordGen✔️✔️:         pointstoTest.push_back(bottom);
    // CoordGen✔️✔️:         pointstoTest.push_back(top);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (unsigned int j = 0; j < i; j++) {
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 right + sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 right - sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 left + sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 left - sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 bottom + sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 bottom - sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 top + sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 top - sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF((1 + i) * gridD, (1 + i) * gridD));
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF((1 + i) * gridD, -((1 + i) * gridD)));
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF(-((1 + i) * gridD), (1 + i) * gridD));
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF(-((1 + i) * gridD), -((1 + i) * gridD)));
    // Behavior/cost: identical source candidate block in exploreMolPosition
    // and exploreGridAround; same vector, push order and per-level length.
    let radius = level.wrapping_add(1) as f32 * step;
    let top = center + Point::new(0.0, radius);
    let bottom = center + Point::new(0.0, -radius);
    let right = center + Point::new(radius, 0.0);
    let left = center + Point::new(-radius, 0.0);
    let mut points = Vec::new();
    points.push(center);
    points.push(right);
    points.push(left);
    points.push(bottom);
    points.push(top);
    for j in 0..level {
        let d = step * j.wrapping_add(1) as f32;
        points.push(right + Point::new(0.0, d));
        points.push(right - Point::new(0.0, d));
        points.push(left + Point::new(0.0, d));
        points.push(left - Point::new(0.0, d));
        points.push(bottom + Point::new(d, 0.0));
        points.push(bottom - Point::new(d, 0.0));
        points.push(top + Point::new(d, 0.0));
        points.push(top - Point::new(d, 0.0));
    }
    points.push(center + Point::new(radius, radius));
    points.push(center + Point::new(radius, -radius));
    points.push(center + Point::new(-radius, radius));
    points.push(center + Point::new(-radius, -radius));
    points
}

pub(super) fn explore_molecule_position(
    g: &Graph,
    components: &[ComponentIndex],
    c: ComponentIndex,
    levels: u32,
    step: f32,
    mut distance: f32,
) -> Point {
    // CoordGen✔️✔️: sketcherMinimizerPointF
    // CoordGen✔️✔️: sketcherMinimizer::exploreMolPosition(sketcherMinimizerMolecule* mol,
    // CoordGen✔️✔️:                                       unsigned int levels, float gridD,
    // CoordGen✔️✔️:                                       float distanceFromAtoms)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     sketcherMinimizerPointF v(0, 0), centerOfGrid(0, 0);
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < levels; i++) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         vector<sketcherMinimizerPointF> pointstoTest;
    // CoordGen✔️✔️:         sketcherMinimizerPointF top =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF(0.f, (1 + i) * gridD);
    // CoordGen✔️✔️:         sketcherMinimizerPointF bottom =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF(0.f, -((1 + i) * gridD));
    // CoordGen✔️✔️:         sketcherMinimizerPointF right =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF((1 + i) * gridD, 0.f);
    // CoordGen✔️✔️:         sketcherMinimizerPointF left =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF(-((1 + i) * gridD), 0.f);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         pointstoTest.push_back(centerOfGrid);
    // CoordGen✔️✔️:         pointstoTest.push_back(right);
    // CoordGen✔️✔️:         pointstoTest.push_back(left);
    // CoordGen✔️✔️:         pointstoTest.push_back(bottom);
    // CoordGen✔️✔️:         pointstoTest.push_back(top);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (unsigned int j = 0; j < i; j++) {
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 right + sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 right - sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 left + sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 left - sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 bottom + sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 bottom - sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 top + sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 top - sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF((1 + i) * gridD, (1 + i) * gridD));
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF((1 + i) * gridD, -((1 + i) * gridD)));
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF(-((1 + i) * gridD), (1 + i) * gridD));
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF(-((1 + i) * gridD), -((1 + i) * gridD)));
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         bool noClash = true;
    // CoordGen✔️✔️:         if (distanceFromAtoms < 0) {
    // CoordGen✔️✔️:             distanceFromAtoms = bondLength * 1.8;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float dist = distanceFromAtoms;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (const auto& pc : pointstoTest) {
    // CoordGen✔️✔️:             noClash = true;
    // CoordGen✔️✔️:             v = pc;
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* at : mol->_atoms) {
    // CoordGen✔️✔️:                 sketcherMinimizerPointF placeNextTo = at->coordinates + v;
    // CoordGen✔️✔️:                 for (sketcherMinimizerMolecule* m : m_molecules) {
    // CoordGen✔️✔️:                     if (!m->isPlaced) {
    // CoordGen✔️✔️:                         continue;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     if (m == mol) {
    // CoordGen✔️✔️:                         continue;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     for (sketcherMinimizerAtom* a : m->_atoms) {
    // CoordGen✔️✔️:                         dist = distanceFromAtoms;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                         if (((a->coordinates.x() < placeNextTo.x() + dist) &&
    // CoordGen✔️✔️:                              (a->coordinates.x() > placeNextTo.x() - dist)) &&
    // CoordGen✔️✔️:                             ((a->coordinates.y() < placeNextTo.y() + dist) &&
    // CoordGen✔️✔️:                              (a->coordinates.y() > placeNextTo.y() - dist))) {
    // CoordGen✔️✔️:                             noClash = false;
    // CoordGen✔️✔️:                             break;
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     if (!noClash) {
    // CoordGen✔️✔️:                         break;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 if (!noClash) {
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (noClash) {
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (noClash) {
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return v;
    // CoordGen✔️✔️: }
    // Behavior/cost: same source candidate helper, placed/self guards, axis-aligned strict rejection and final rejected candidate fallback; same O(levels^2 * targetAtoms * placedAtoms) cost.
    let mut v = Point::new(0.0, 0.0);
    let center = Point::new(0.0, 0.0);
    for level in 0..levels {
        let points = grid_candidates(center, level, step);
        let mut clear = true;
        if distance < 0.0 {
            distance = (50.0_f64 * 1.8) as f32;
        }
        for p in points {
            clear = true;
            v = p;
            for &at in &g.components[c.0].atoms {
                let target = g.atoms[at.0].coordinates + v;
                for &other in components {
                    if !g.components[other.0].placed {
                        continue;
                    }
                    if other == c {
                        continue;
                    }
                    for &a in &g.components[other.0].atoms {
                        let coordinates = g.atoms[a.0].coordinates;
                        if coordinates.x < target.x + distance
                            && coordinates.x > target.x - distance
                            && coordinates.y < target.y + distance
                            && coordinates.y > target.y - distance
                        {
                            clear = false;
                            break;
                        }
                    }
                    if !clear {
                        break;
                    }
                }
                if !clear {
                    break;
                }
            }
            if clear {
                break;
            }
        }
        if clear {
            break;
        }
    }
    v
}

pub(super) fn explore_grid_around(
    g: &Graph,
    components: &[ComponentIndex],
    center: Point,
    levels: u32,
    step: f32,
    dx: f32,
    dy: f32,
    mut distance: f32,
    watermap: bool,
    direction: Point,
) -> Point {
    // CoordGen✔️✔️: sketcherMinimizerPointF sketcherMinimizer::exploreGridAround(
    // CoordGen✔️✔️:     const sketcherMinimizerPointF& centerOfGrid, unsigned int levels,
    // CoordGen✔️✔️:     float gridD, float dx, float dy, float distanceFromAtoms, bool watermap,
    // CoordGen✔️✔️:     sketcherMinimizerResidue* residueForInteractions,
    // CoordGen✔️✔️:     const sketcherMinimizerPointF& direction)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     sketcherMinimizerPointF placeNextTo = centerOfGrid;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < levels; i++) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         vector<sketcherMinimizerPointF> pointstoTest;
    // CoordGen✔️✔️:         sketcherMinimizerPointF top =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF(0.f, (1 + i) * gridD);
    // CoordGen✔️✔️:         sketcherMinimizerPointF bottom =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF(0.f, -((1 + i) * gridD));
    // CoordGen✔️✔️:         sketcherMinimizerPointF right =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF((1 + i) * gridD, 0.f);
    // CoordGen✔️✔️:         sketcherMinimizerPointF left =
    // CoordGen✔️✔️:             centerOfGrid + sketcherMinimizerPointF(-((1 + i) * gridD), 0.f);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         pointstoTest.push_back(centerOfGrid);
    // CoordGen✔️✔️:         pointstoTest.push_back(right);
    // CoordGen✔️✔️:         pointstoTest.push_back(left);
    // CoordGen✔️✔️:         pointstoTest.push_back(bottom);
    // CoordGen✔️✔️:         pointstoTest.push_back(top);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (unsigned int j = 0; j < i; j++) {
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 right + sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 right - sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 left + sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 left - sketcherMinimizerPointF(0.f, gridD * (j + 1)));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 bottom + sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 bottom - sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 top + sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:             pointstoTest.push_back(
    // CoordGen✔️✔️:                 top - sketcherMinimizerPointF(gridD * (j + 1), 0.f));
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF((1 + i) * gridD, (1 + i) * gridD));
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF((1 + i) * gridD, -((1 + i) * gridD)));
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF(-((1 + i) * gridD), (1 + i) * gridD));
    // CoordGen✔️✔️:         pointstoTest.push_back(
    // CoordGen✔️✔️:             centerOfGrid +
    // CoordGen✔️✔️:             sketcherMinimizerPointF(-((1 + i) * gridD), -((1 + i) * gridD)));
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         bool noClash = true;
    // CoordGen✔️✔️:         if (distanceFromAtoms < 0) {
    // CoordGen✔️✔️:             distanceFromAtoms = bondLength * 1.8;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float distanceFromResidues = bondLength * 1.3;
    // CoordGen✔️✔️:         float watermapDistance = 10;
    // CoordGen✔️✔️:         float dist = distanceFromAtoms;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         sketcherMinimizerPointF directionNormal(-direction.y(), direction.x());
    // CoordGen✔️✔️:         directionNormal.normalize();
    // CoordGen✔️✔️:         for (const auto& pc : pointstoTest) {
    // CoordGen✔️✔️:             noClash = true;
    // CoordGen✔️✔️:             sketcherMinimizerPointF point = pc - centerOfGrid;
    // CoordGen✔️✔️:             placeNextTo = point.y() * direction + point.x() * directionNormal +
    // CoordGen✔️✔️:                           centerOfGrid;
    // CoordGen✔️✔️:             for (sketcherMinimizerMolecule* m : m_molecules) {
    // CoordGen✔️✔️:                 if (!m->isPlaced) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 for (sketcherMinimizerAtom* a : m->_atoms) {
    // CoordGen✔️✔️:                     if (a->isResidue()) {
    // CoordGen✔️✔️:                         dist = distanceFromResidues;
    // CoordGen✔️✔️:                     } else {
    // CoordGen✔️✔️:                         dist = distanceFromAtoms;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     if (watermap) {
    // CoordGen✔️✔️:                         if (!a->isResidue()) {
    // CoordGen✔️✔️:                             continue;
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                         dist = watermapDistance;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     if (((a->coordinates.x() < placeNextTo.x() + dist + dx) &&
    // CoordGen✔️✔️:                          (a->coordinates.x() > placeNextTo.x() - dist - dx)) &&
    // CoordGen✔️✔️:                         ((a->coordinates.y() < placeNextTo.y() + dist + dy) &&
    // CoordGen✔️✔️:                          (a->coordinates.y() > placeNextTo.y() - dist - dy))) {
    // CoordGen✔️✔️:                         noClash = false;
    // CoordGen✔️✔️:                         break;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     if (residueForInteractions) {
    // CoordGen✔️✔️:                         for (auto partnerOfA : a->residueInteractionPartners) {
    // CoordGen✔️✔️:                             if (a == residueForInteractions ||
    // CoordGen✔️✔️:                                 partnerOfA == residueForInteractions ||
    // CoordGen✔️✔️:                                 !a->coordinatesSet ||
    // CoordGen✔️✔️:                                 !partnerOfA->coordinatesSet) {
    // CoordGen✔️✔️:                                 continue;
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                             float squareD = sketcherMinimizerMaths::
    // CoordGen✔️✔️:                                 squaredDistancePointSegment(
    // CoordGen✔️✔️:                                     placeNextTo, a->coordinates,
    // CoordGen✔️✔️:                                     partnerOfA->coordinates);
    // CoordGen✔️✔️:                             if (squareD <
    // CoordGen✔️✔️:                                 distanceFromResidues * distanceFromResidues) {
    // CoordGen✔️✔️:                                 noClash = false;
    // CoordGen✔️✔️:                                 break;
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                             for (auto partner :
    // CoordGen✔️✔️:                                  residueForInteractions
    // CoordGen✔️✔️:                                      ->residueInteractionPartners) {
    // CoordGen✔️✔️:                                 if (!partner->coordinatesSet) {
    // CoordGen✔️✔️:                                     continue;
    // CoordGen✔️✔️:                                 }
    // CoordGen✔️✔️:                                 if (sketcherMinimizerMaths::
    // CoordGen✔️✔️:                                         intersectionOfSegments(
    // CoordGen✔️✔️:                                             placeNextTo, partner->coordinates,
    // CoordGen✔️✔️:                                             a->coordinates,
    // CoordGen✔️✔️:                                             partnerOfA->coordinates)) {
    // CoordGen✔️✔️:                                     noClash = false;
    // CoordGen✔️✔️:                                     break;
    // CoordGen✔️✔️:                                 }
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 if (!noClash) {
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             if (noClash) {
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (noClash) {
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return placeNextTo;
    // CoordGen✔️✔️: }
    // Behavior/cost: same source transformed candidate order, strict rectangular extents and final rejected fallback. Residue branches excluded by actual adapter state; same grid/vector and placed-atom loops.
    let mut target = center;
    for level in 0..levels {
        let points = grid_candidates(center, level, step);
        let mut clear = true;
        if distance < 0.0 {
            distance = (50.0_f64 * 1.8) as f32;
        }
        let mut normal = Point::new(-direction.y, direction.x);
        normal.normalize();
        for p in points {
            clear = true;
            let point = p - center;
            target = point.y * direction + point.x * normal + center;
            for &c in components {
                if !g.components[c.0].placed {
                    continue;
                }
                for &a in &g.components[c.0].atoms {
                    // Adapter closure has no residues. watermap therefore
                    // skips every atom; residueForInteractions is always null.
                    if watermap {
                        continue;
                    }
                    let coordinates = g.atoms[a.0].coordinates;
                    if coordinates.x < target.x + distance + dx
                        && coordinates.x > target.x - distance - dx
                        && coordinates.y < target.y + distance + dy
                        && coordinates.y > target.y - distance - dy
                    {
                        clear = false;
                        break;
                    }
                }
                if !clear {
                    break;
                }
            }
            if clear {
                break;
            }
        }
        if clear {
            break;
        }
    }
    target
}

pub(super) fn build_proximity_data(
    g: &Graph,
    components: &[ComponentIndex],
    meta: &Graph,
    mapping: &BTreeMap<ComponentIndex, AtomIndex>,
) -> Vec<ProximityData> {
    // CoordGen✔️✔️: vector<proximityData> sketcherMinimizer::buildProximityDataVector(
    // CoordGen✔️✔️:     vector<sketcherMinimizerMolecule*>& proximityMols,
    // CoordGen✔️✔️:     map<sketcherMinimizerMolecule*, sketcherMinimizerAtom*>& molMap)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<proximityData> proximityDataVector;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (sketcherMinimizerMolecule* mol : proximityMols) {
    // CoordGen✔️✔️:         proximityData data;
    // CoordGen✔️✔️:         sketcherMinimizerAtom* metaAtom = molMap[mol];
    // CoordGen✔️✔️:         vector<sketcherMinimizerPointF> additionVectors(
    // CoordGen✔️✔️:             metaAtom->neighbors.size(), sketcherMinimizerPointF(0.f, 0.f));
    // CoordGen✔️✔️:         vector<sketcherMinimizerPointF> centers(
    // CoordGen✔️✔️:             metaAtom->neighbors.size(), sketcherMinimizerPointF(0.f, 0.f));
    // CoordGen✔️✔️:         vector<int> counters(metaAtom->neighbors.size(), 0);
    // CoordGen✔️✔️:         for (sketcherMinimizerBond* pr : mol->m_proximityRelations) {
    // CoordGen✔️✔️:             sketcherMinimizerAtom* otherMetaAtom = nullptr;
    // CoordGen✔️✔️:             sketcherMinimizerAtom* targetAtom = nullptr;
    // CoordGen✔️✔️:             if (pr->startAtom->molecule == mol &&
    // CoordGen✔️✔️:                 !(pr->endAtom->molecule == mol)) {
    // CoordGen✔️✔️:                 otherMetaAtom = molMap[pr->endAtom->molecule];
    // CoordGen✔️✔️:                 targetAtom = pr->startAtom;
    // CoordGen✔️✔️:             } else if (pr->endAtom->molecule == mol &&
    // CoordGen✔️✔️:                        !(pr->startAtom->molecule == mol)) {
    // CoordGen✔️✔️:                 otherMetaAtom = molMap[pr->startAtom->molecule];
    // CoordGen✔️✔️:                 targetAtom = pr->endAtom;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (otherMetaAtom) {
    // CoordGen✔️✔️:                 for (unsigned int i = 0; i < metaAtom->neighbors.size(); i++) {
    // CoordGen✔️✔️:                     if (metaAtom->neighbors[i] == otherMetaAtom) {
    // CoordGen✔️✔️:                         additionVectors[i] +=
    // CoordGen✔️✔️:                             targetAtom->getSingleAdditionVector();
    // CoordGen✔️✔️:                         centers[i] += targetAtom->coordinates;
    // CoordGen✔️✔️:                         counters[i]++;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < centers.size(); i++) {
    // CoordGen✔️✔️:             if (counters[i] > 0) {
    // CoordGen✔️✔️:                 centers[i] /= counters[i];
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             additionVectors[i].normalize();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         data.additionVectors = additionVectors;
    // CoordGen✔️✔️:         data.centers = centers;
    // CoordGen✔️✔️:         data.counters = counters;
    // CoordGen✔️✔️:         proximityDataVector.push_back(data);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return proximityDataVector;
    // CoordGen✔️✔️: }
    // Behavior/cost: same actual source meta-neighbor and endpoint matching, vector sums/counters/normalization; maps are lookup-only, no pointer-order substitution and same nested cost.
    let mut out = Vec::new();
    for &c in components {
        let atom = mapping[&c];
        let neighbors = &meta.atoms[atom.0].neighbors;
        let mut additions = vec![Point::new(0.0, 0.0); neighbors.len()];
        let mut centers = vec![Point::new(0.0, 0.0); neighbors.len()];
        let mut counters = vec![0_i32; neighbors.len()];
        for &b in &g.components[c.0].proximity_relations {
            let bond = &g.bonds[b.0];
            let mut other = None;
            let mut target = None;
            if g.atoms[bond.start.0].component == Some(c)
                && g.atoms[bond.end.0].component != Some(c)
            {
                other = Some(
                    mapping[&g.atoms[bond.end.0]
                        .component
                        .expect("source proximity end component")],
                );
                target = Some(bond.start);
            } else if g.atoms[bond.end.0].component == Some(c)
                && g.atoms[bond.start.0].component != Some(c)
            {
                other = Some(
                    mapping[&g.atoms[bond.start.0]
                        .component
                        .expect("source proximity start component")],
                );
                target = Some(bond.end);
            }
            if let Some(other) = other {
                let target = target.expect("source proximity target atom");
                for i in 0..neighbors.len() {
                    if neighbors[i] == other {
                        additions[i] +=
                            super::atom::single_addition_vector(target, &g.atoms, &g.rings);
                        centers[i] += g.atoms[target.0].coordinates;
                        counters[i] += 1;
                    }
                }
            }
        }
        for i in 0..centers.len() {
            if counters[i] > 0 {
                centers[i] /= counters[i] as f32;
            }
            additions[i].normalize();
        }
        out.push(ProximityData {
            addition_vectors: additions,
            centers,
            counters,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn neutral_then_counterion_grid_placement_keeps_source_spacing() {
        for (charge, expected_x) in [(0, -100.0), (-1, -50.0)] {
            let mut g = Graph::default();
            let c0 = g.add_component();
            let a0 = g.add_atom(c0);
            let c1 = g.add_component();
            let a1 = g.add_atom(c1);
            g.atoms[a0.0].charge = -charge;
            g.atoms[a1.0].charge = charge;
            let center = place_central_component(&mut g, &[c0, c1], &[a0, a1]);
            place_remaining_components(&mut g, &[c0, c1], center);
            assert_eq!(g.atoms[a0.0].coordinates, Point::new(0.0, 0.0));
            assert_eq!(g.atoms[a1.0].coordinates, Point::new(expected_x, 0.0));
            assert!(g.components[c0.0].placed && g.components[c1.0].placed);
            if charge != 0 {
                assert!(g.atoms[a0.0].general_visited);
            }
        }
    }

    #[test]
    fn clever_singleton_phase_retains_source_fixed_component_behavior() {
        let mut g = Graph::default();
        let parent = g.add_component();
        let a0 = g.add_atom(parent);
        let a1 = g.add_atom(parent);
        g.add_bond(parent, a0, a1);
        g.update_component(parent);
        g.atoms[a1.0].coordinates = Point::new(50.0, 0.0);
        let child = g.add_component();
        let a2 = g.add_atom(child);
        g.atoms[a2.0].coordinates = Point::new(200.0, 0.0);
        g.atoms[a2.0].fixed = true;
        g.components[child.0].has_fixed_fragments = true;
        let proximity = g.add_bond(child, a2, a1);
        g.components[child.0].bonds.clear();
        g.bonds[proximity.0].order = 0;
        g.components[parent.0].proximity_relations.push(proximity);
        g.components[child.0].proximity_relations.push(proximity);
        let mut meta = Graph::default();
        let mc = meta.add_component();
        let mp = meta.add_atom(mc);
        let ms = meta.add_atom(mc);
        meta.add_bond(mc, mp, ms);
        meta.update_component(mc);
        let mapping = BTreeMap::from([(parent, mp), (child, ms)]);
        let data = build_proximity_data(&g, &[parent, child], &meta, &mapping);
        assert_eq!(data[0].counters, vec![1]);
        assert_eq!(data[0].centers, vec![Point::new(50.0, 0.0)]);
        let mut centers = BTreeMap::from([
            (parent, Point::new(0.0, 0.0)),
            (child, Point::new(100.0, 0.0)),
        ]);
        translate_proximity_components(&mut g, &[parent, child], &meta, &mapping, &mut centers);
        assert_eq!(g.atoms[a2.0].coordinates, Point::new(50.0, 0.0));
        assert!(g.atoms[a2.0].fixed);
    }

    #[test]
    fn exhausted_grid_returns_source_last_rejected_candidate() {
        let mut g = Graph::default();
        let placed = g.add_component();
        g.add_atom(placed);
        g.components[placed.0].placed = true;
        let moving = g.add_component();
        g.add_atom(moving);
        let all = [placed, moving];
        assert_eq!(
            explore_grid_around(
                &g,
                &all,
                Point::new(0.0, 0.0),
                1,
                10.0,
                0.0,
                0.0,
                -1.0,
                false,
                Point::new(0.0, 1.0)
            ),
            Point::new(10.0, -10.0)
        );
        assert_eq!(
            explore_molecule_position(&g, &all, moving, 1, 10.0, -1.0),
            Point::new(-10.0, -10.0)
        );
        assert_eq!(
            explore_grid_around(
                &g,
                &all,
                Point::new(1.0, 2.0),
                0,
                10.0,
                0.0,
                0.0,
                -1.0,
                false,
                Point::new(0.0, 1.0)
            ),
            Point::new(1.0, 2.0)
        );
        assert_eq!(
            explore_molecule_position(&g, &all, moving, 0, 10.0, -1.0),
            Point::new(0.0, 0.0)
        );
    }
}

pub(super) fn rotate_proximity_components(
    g: &mut Graph,
    components: &[ComponentIndex],
    meta: &Graph,
    mapping: &BTreeMap<ComponentIndex, AtomIndex>,
    data: &[ProximityData],
) {
    // CoordGen✔️✔️: void sketcherMinimizer::rotateMoleculesWithProximityRelations(
    // CoordGen✔️✔️:     vector<sketcherMinimizerMolecule*>& proximityMols,
    // CoordGen✔️✔️:     map<sketcherMinimizerMolecule*, sketcherMinimizerAtom*>& molMap,
    // CoordGen✔️✔️:     vector<proximityData>& proximityDataVector)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (unsigned int m = 0; m < proximityMols.size(); m++) {
    // CoordGen✔️✔️:         sketcherMinimizerMolecule* mol = proximityMols[m];
    // CoordGen✔️✔️:         sketcherMinimizerAtom* metaAtom = molMap[mol];
    // CoordGen✔️✔️:         vector<sketcherMinimizerPointF> additionVectors =
    // CoordGen✔️✔️:             proximityDataVector[m].additionVectors;
    // CoordGen✔️✔️:         vector<sketcherMinimizerPointF> centers =
    // CoordGen✔️✔️:             proximityDataVector[m].centers;
    // CoordGen✔️✔️:         if (mol->_atoms.size() < 2) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         sketcherMinimizerPointF direction(1, 0);
    // CoordGen✔️✔️:         if (metaAtom->bonds.size() == 1) {
    // CoordGen✔️✔️:             direction =
    // CoordGen✔️✔️:                 metaAtom->coordinates - metaAtom->neighbors[0]->coordinates;
    // CoordGen✔️✔️:             sketcherMinimizerPointF p1 = additionVectors[0];
    // CoordGen✔️✔️:             p1 *= -1;
    // CoordGen✔️✔️:             sketcherMinimizerPointF p3 = direction;
    // CoordGen✔️✔️:             float rotationAngle = sketcherMinimizerMaths::signedAngle(
    // CoordGen✔️✔️:                 p1, sketcherMinimizerPointF(0, 0), p3);
    // CoordGen✔️✔️:             rotationAngle *= static_cast<float>(-M_PI / 180.f);
    // CoordGen✔️✔️:             float s = sin(rotationAngle);
    // CoordGen✔️✔️:             float c = cos(rotationAngle);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:                 sketcherMinimizerPointF coords = a->coordinates - centers[0];
    // CoordGen✔️✔️:                 coords.rotate(s, c);
    // CoordGen✔️✔️:                 a->coordinates = coords + centers[0];
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         } else if (metaAtom->bonds.size() > 1) {
    // CoordGen✔️✔️:             vector<sketcherMinimizerPointF> v1, v2;
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* n : metaAtom->neighbors) {
    // CoordGen✔️✔️:                 v1.push_back(n->coordinates - metaAtom->coordinates);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             v2 = additionVectors;
    // CoordGen✔️✔️:             float rotMat[4];
    // CoordGen✔️✔️:             alignmentMatrix(v1, v2, rotMat);
    // CoordGen✔️✔️:             sketcherMinimizerPointF center = mol->center();
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:                 sketcherMinimizerPointF coords = a->coordinates - center;
    // CoordGen✔️✔️:                 float x = coords.x();
    // CoordGen✔️✔️:                 float y = coords.y();
    // CoordGen✔️✔️:                 sketcherMinimizerPointF newCoords(x * rotMat[0] + y * rotMat[1],
    // CoordGen✔️✔️:                                                   x * rotMat[2] +
    // CoordGen✔️✔️:                                                       y * rotMat[3]);
    // CoordGen✔️✔️:                 a->coordinates = center + newCoords;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same source singleton skip, degree-specific signed-angle or actual alignment matrix, raw writes and centering; dead local direction and copied input vectors omitted without new scans.
    for (i, &c) in components.iter().enumerate() {
        let atom = mapping[&c];
        let m = &g.components[c.0];
        if m.atoms.len() < 2 {
            continue;
        }
        let meta_atom = &meta.atoms[atom.0];
        if meta_atom.bonds.len() == 1 {
            let direction =
                meta_atom.coordinates - meta.atoms[meta_atom.neighbors[0].0].coordinates;
            let p1 = data[i].addition_vectors[0] * -1.0;
            let mut angle = maths::signed_angle(p1, Point::new(0.0, 0.0), direction);
            angle *= (-std::f64::consts::PI / 180.0_f32 as f64) as f32;
            let sine = angle.sin();
            let cosine = angle.cos();
            for &a in &m.atoms {
                let mut coordinates = g.atoms[a.0].coordinates - data[i].centers[0];
                coordinates.rotate(sine, cosine);
                g.atoms[a.0].coordinates = coordinates + data[i].centers[0];
            }
        } else if meta_atom.bonds.len() > 1 {
            let mut v1 = Vec::new();
            for &n in &meta_atom.neighbors {
                v1.push(meta.atoms[n.0].coordinates - meta_atom.coordinates);
            }
            let rotation = super::alignment::alignment_matrix(&v1, &data[i].addition_vectors);
            let center = m.center(&g.atoms);
            for &a in &m.atoms {
                let p = g.atoms[a.0].coordinates - center;
                let rotated = Point::new(
                    p.x * rotation[0] + p.y * rotation[1],
                    p.x * rotation[2] + p.y * rotation[3],
                );
                g.atoms[a.0].coordinates = center + rotated;
            }
        }
    }
}

pub(super) fn translate_proximity_components(
    g: &mut Graph,
    components: &[ComponentIndex],
    meta: &Graph,
    mapping: &BTreeMap<ComponentIndex, AtomIndex>,
    centers: &mut BTreeMap<ComponentIndex, Point>,
) {
    // CoordGen✔️✔️: void sketcherMinimizer::translateMoleculesWithProximityRelations(
    // CoordGen✔️✔️:     vector<sketcherMinimizerMolecule*>& proximityMols,
    // CoordGen✔️✔️:     map<sketcherMinimizerMolecule*, sketcherMinimizerAtom*>& molMap,
    // CoordGen✔️✔️:     map<sketcherMinimizerMolecule*, sketcherMinimizerPointF>& templateCenters,
    // CoordGen✔️✔️:     vector<proximityData>&)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     // placing
    // CoordGen✔️✔️:     int counterN = 1;
    // CoordGen✔️✔️:     bool cleverPlacing = false;
    // CoordGen✔️✔️:     do {
    // CoordGen✔️✔️:         cleverPlacing = !cleverPlacing; // alternatively try to be smart aboout
    // CoordGen✔️✔️:                                         // single atom mols
    // CoordGen✔️✔️:         if (!cleverPlacing) {
    // CoordGen✔️✔️:             counterN++;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (auto mol : proximityMols) {
    // CoordGen✔️✔️:             bool residue = false;
    // CoordGen✔️✔️:             if (mol->_atoms.size() == 1) {
    // CoordGen✔️✔️:                 if (mol->_atoms[0]->isResidue()) {
    // CoordGen✔️✔️:                     residue = true;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!residue) {
    // CoordGen✔️✔️:                 if (mol->hasConstrainedFragments) {
    // CoordGen✔️✔️:                     mol->isPlaced = true;
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (mol->hasFixedFragments) {
    // CoordGen✔️✔️:                 mol->isPlaced = true;
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!mol->m_proximityRelations.empty()) {
    // CoordGen✔️✔️:                 sketcherMinimizerPointF atomsCenter =
    // CoordGen✔️✔️:                     sketcherMinimizerPointF(0, 0);
    // CoordGen✔️✔️:                 int atomsN = 0;
    // CoordGen✔️✔️:                 for (sketcherMinimizerBond* pr : mol->m_proximityRelations) {
    // CoordGen✔️✔️:                     if (pr->startAtom->molecule == mol &&
    // CoordGen✔️✔️:                         pr->endAtom->molecule != mol) {
    // CoordGen✔️✔️:                         atomsCenter += pr->startAtom->coordinates;
    // CoordGen✔️✔️:                         atomsN++;
    // CoordGen✔️✔️:                     } else if (pr->endAtom->molecule == mol &&
    // CoordGen✔️✔️:                                pr->startAtom->molecule != mol) {
    // CoordGen✔️✔️:                         atomsCenter += pr->endAtom->coordinates;
    // CoordGen✔️✔️:                         atomsN++;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (atomsN > 0) {
    // CoordGen✔️✔️:                     atomsCenter /= atomsN;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 /* positioning */
    // CoordGen✔️✔️:                 sketcherMinimizerPointF placeNextTo = templateCenters[mol];
    // CoordGen✔️✔️:                 placeNextTo *= counterN;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:                     a->coordinates += placeNextTo - atomsCenter;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 mol->isPlaced = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (cleverPlacing) { // replace single terminal atoms
    // CoordGen✔️✔️:             for (auto mol : proximityMols) {
    // CoordGen✔️✔️:                 if (mol->_atoms.size() == 1) {
    // CoordGen✔️✔️:                     sketcherMinimizerAtom* metaAtom = molMap[mol];
    // CoordGen✔️✔️:                     if (metaAtom->neighbors.size() == 1) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                         int bondsN = 0;
    // CoordGen✔️✔️:                         sketcherMinimizerPointF coords(0, 0);
    // CoordGen✔️✔️:                         for (sketcherMinimizerBond* pr :
    // CoordGen✔️✔️:                              mol->m_proximityRelations) {
    // CoordGen✔️✔️:                             if (pr->startAtom->molecule == mol &&
    // CoordGen✔️✔️:                                 pr->endAtom->molecule != mol) {
    // CoordGen✔️✔️:                                 sketcherMinimizerPointF addV =
    // CoordGen✔️✔️:                                     pr->endAtom->getSingleAdditionVector();
    // CoordGen✔️✔️:                                 if (addV.length() < SKETCHER_EPSILON) {
    // CoordGen✔️✔️:                                     continue;
    // CoordGen✔️✔️:                                 }
    // CoordGen✔️✔️:                                 addV.normalize();
    // CoordGen✔️✔️:                                 addV *= bondLength * counterN;
    // CoordGen✔️✔️:                                 coords += pr->endAtom->coordinates + addV;
    // CoordGen✔️✔️:                                 bondsN++;
    // CoordGen✔️✔️:                             } else if (pr->endAtom->molecule == mol &&
    // CoordGen✔️✔️:                                        pr->startAtom->molecule != mol) {
    // CoordGen✔️✔️:                                 sketcherMinimizerPointF addV =
    // CoordGen✔️✔️:                                     pr->startAtom->getSingleAdditionVector();
    // CoordGen✔️✔️:                                 if (addV.length() < SKETCHER_EPSILON) {
    // CoordGen✔️✔️:                                     continue;
    // CoordGen✔️✔️:                                 }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 addV.normalize();
    // CoordGen✔️✔️:                                 addV *= bondLength * counterN;
    // CoordGen✔️✔️:                                 coords += pr->startAtom->coordinates + addV;
    // CoordGen✔️✔️:                                 bondsN++;
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                         if (bondsN > 0) {
    // CoordGen✔️✔️:                             coords /= bondsN;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                             mol->_atoms[0]->coordinates = coords;
    // CoordGen✔️✔️:                         } else { // a suitable addition Vector could not be
    // CoordGen✔️✔️:                                  // found, try positionings a bondlength to the
    // CoordGen✔️✔️:                                  // right of a proximity partner
    // CoordGen✔️✔️:                             for (sketcherMinimizerBond* pr :
    // CoordGen✔️✔️:                                  mol->m_proximityRelations) {
    // CoordGen✔️✔️:                                 if (pr->startAtom->molecule == mol &&
    // CoordGen✔️✔️:                                     pr->endAtom->molecule != mol) {
    // CoordGen✔️✔️:                                     mol->_atoms[0]->coordinates =
    // CoordGen✔️✔️:                                         pr->endAtom->coordinates;
    // CoordGen✔️✔️:                                     break;
    // CoordGen✔️✔️:                                 } else if (pr->endAtom->molecule == mol &&
    // CoordGen✔️✔️:                                            pr->startAtom->molecule != mol) {
    // CoordGen✔️✔️:                                     mol->_atoms[0]->coordinates =
    // CoordGen✔️✔️:                                         pr->startAtom->coordinates;
    // CoordGen✔️✔️:                                     break;
    // CoordGen✔️✔️:                                 }
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     } while (m_minimizer.findIntermolecularClashes(proximityMols,
    // CoordGen✔️✔️:                                                    bondLength * 0.5) &&
    // CoordGen✔️✔️:              counterN < 10);
    // CoordGen✔️✔️: }
    // Behavior/cost: same alternating clever phase/counter and source whole-component flags; clever singleton replacement intentionally does not add a fixed/constrained skip. Source fallback copies partner position without comment-implied offset. Same actual clash-loop order and limit10.
    let mut counter = 1_i32;
    let mut clever = false;
    loop {
        clever = !clever;
        if !clever {
            counter += 1;
        }
        for &c in components {
            if g.components[c.0].has_constrained_fragments {
                g.components[c.0].placed = true;
                continue;
            }
            if g.components[c.0].has_fixed_fragments {
                g.components[c.0].placed = true;
                continue;
            }
            if !g.components[c.0].proximity_relations.is_empty() {
                let mut atom_center = Point::new(0.0, 0.0);
                let mut count = 0_i32;
                for &b in &g.components[c.0].proximity_relations {
                    let bond = &g.bonds[b.0];
                    if g.atoms[bond.start.0].component == Some(c)
                        && g.atoms[bond.end.0].component != Some(c)
                    {
                        atom_center += g.atoms[bond.start.0].coordinates;
                        count += 1;
                    } else if g.atoms[bond.end.0].component == Some(c)
                        && g.atoms[bond.start.0].component != Some(c)
                    {
                        atom_center += g.atoms[bond.end.0].coordinates;
                        count += 1;
                    }
                }
                if count > 0 {
                    atom_center /= count as f32;
                }
                let target = *centers.entry(c).or_default() * counter as f32;
                for &a in &g.components[c.0].atoms {
                    g.atoms[a.0].coordinates += target - atom_center;
                }
                g.components[c.0].placed = true;
            }
        }
        if clever {
            for &c in components {
                if g.components[c.0].atoms.len() == 1 {
                    let meta_atom = mapping[&c];
                    if meta.atoms[meta_atom.0].neighbors.len() == 1 {
                        let mut count = 0_i32;
                        let mut coordinates = Point::new(0.0, 0.0);
                        for &b in &g.components[c.0].proximity_relations {
                            let bond = &g.bonds[b.0];
                            let partner = if g.atoms[bond.start.0].component == Some(c)
                                && g.atoms[bond.end.0].component != Some(c)
                            {
                                Some(bond.end)
                            } else if g.atoms[bond.end.0].component == Some(c)
                                && g.atoms[bond.start.0].component != Some(c)
                            {
                                Some(bond.start)
                            } else {
                                None
                            };
                            if let Some(partner) = partner {
                                let mut addition = super::atom::single_addition_vector(
                                    partner, &g.atoms, &g.rings,
                                );
                                if addition.length() < EPSILON {
                                    continue;
                                }
                                addition.normalize();
                                addition *= BOND_LENGTH * counter as f32;
                                coordinates += g.atoms[partner.0].coordinates + addition;
                                count += 1;
                            }
                        }
                        let a = g.components[c.0].atoms[0];
                        if count > 0 {
                            coordinates /= count as f32;
                            g.atoms[a.0].coordinates = coordinates;
                        } else {
                            for j in 0..g.components[c.0].proximity_relations.len() {
                                let b = &g.bonds[g.components[c.0].proximity_relations[j].0];
                                if g.atoms[b.start.0].component == Some(c)
                                    && g.atoms[b.end.0].component != Some(c)
                                {
                                    g.atoms[a.0].coordinates = g.atoms[b.end.0].coordinates;
                                    break;
                                } else if g.atoms[b.end.0].component == Some(c)
                                    && g.atoms[b.start.0].component != Some(c)
                                {
                                    g.atoms[a.0].coordinates = g.atoms[b.start.0].coordinates;
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
        if !(super::minimizer::any_intermolecular_clashes(g, components, BOND_LENGTH * 0.5)
            && counter < 10)
        {
            break;
        }
    }
}

pub(super) fn flip_crossing_interactions(g: &mut Graph, c: ComponentIndex) {
    // CoordGen✔️✔️: void sketcherMinimizer::flipIfCrossingInteractions(
    // CoordGen✔️✔️:     sketcherMinimizerMolecule* mol)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (unsigned int bb = 0; bb < mol->m_proximityRelations.size() - 1; bb++) {
    // CoordGen✔️✔️:         bool out = false;
    // CoordGen✔️✔️:         sketcherMinimizerBond* pr1 = mol->m_proximityRelations[bb];
    // CoordGen✔️✔️:         if (pr1->startAtom->molecule == pr1->endAtom->molecule) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (!(pr1->startAtom->molecule->isPlaced ||
    // CoordGen✔️✔️:               pr1->startAtom->molecule == mol)) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (!(pr1->endAtom->molecule->isPlaced ||
    // CoordGen✔️✔️:               pr1->endAtom->molecule == mol)) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (unsigned int bb2 = bb + 1; bb2 < mol->m_proximityRelations.size();
    // CoordGen✔️✔️:              bb2++) {
    // CoordGen✔️✔️:             sketcherMinimizerBond* pr2 = mol->m_proximityRelations[bb2];
    // CoordGen✔️✔️:             if (pr2->startAtom->molecule == pr2->endAtom->molecule) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!(pr2->startAtom->molecule->isPlaced ||
    // CoordGen✔️✔️:                   pr2->startAtom->molecule == mol)) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!(pr2->endAtom->molecule->isPlaced ||
    // CoordGen✔️✔️:                   pr2->endAtom->molecule == mol)) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             if (sketcherMinimizerMaths::intersectionOfSegments(
    // CoordGen✔️✔️:                     pr1->startAtom->coordinates, pr1->endAtom->coordinates,
    // CoordGen✔️✔️:                     pr2->startAtom->coordinates, pr2->endAtom->coordinates)) {
    // CoordGen✔️✔️:                 /* mirror the coordinates */
    // CoordGen✔️✔️:                 sketcherMinimizerAtom* p1 = nullptr;
    // CoordGen✔️✔️:                 sketcherMinimizerAtom* p2 = nullptr;
    // CoordGen✔️✔️:                 if (pr1->startAtom->molecule == mol) {
    // CoordGen✔️✔️:                     p1 = pr1->startAtom;
    // CoordGen✔️✔️:                 } else if (pr1->endAtom->molecule == mol) {
    // CoordGen✔️✔️:                     p1 = pr1->endAtom;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 if (pr2->startAtom->molecule == mol) {
    // CoordGen✔️✔️:                     p2 = pr2->startAtom;
    // CoordGen✔️✔️:                 } else if (pr2->endAtom->molecule == mol) {
    // CoordGen✔️✔️:                     p2 = pr2->endAtom;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (p1 && p2) {
    // CoordGen✔️✔️:                     sketcherMinimizerPointF middleP =
    // CoordGen✔️✔️:                         p1->coordinates + p2->coordinates;
    // CoordGen✔️✔️:                     middleP *= 0.5;
    // CoordGen✔️✔️:                     sketcherMinimizerPointF p1p2V =
    // CoordGen✔️✔️:                         p1->coordinates - p2->coordinates;
    // CoordGen✔️✔️:                     p1p2V.normalize();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                         sketcherMinimizerPointF v2 = a->coordinates - middleP;
    // CoordGen✔️✔️:                         float dot =
    // CoordGen✔️✔️:                             sketcherMinimizerMaths::dotProduct(p1p2V, v2);
    // CoordGen✔️✔️:                         sketcherMinimizerPointF parallel = p1p2V;
    // CoordGen✔️✔️:                         parallel *= dot; // parallel component of v2
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                         a->coordinates -= 2 * parallel;
    // CoordGen✔️✔️:                         a->coordinates.round();
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     out = true;
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (out) {
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same first eligible crossing, source axis-parallel subtraction (not intuitively repaired), rounded writes and source unsigned size-minus-one modeled for actual nonempty caller. Same pair scan.
    // Production caller has nonempty proximity relations. Source unsigned
    // size()-1 is invalid for an empty list; no empty-success fallback is added.
    for i in 0..g.components[c.0].proximity_relations.len().wrapping_sub(1) {
        let mut out = false;
        let p1 = g.components[c.0].proximity_relations[i];
        let b1 = &g.bonds[p1.0];
        let s1 = g.atoms[b1.start.0]
            .component
            .expect("source proximity component");
        let e1 = g.atoms[b1.end.0]
            .component
            .expect("source proximity component");
        if s1 == e1 {
            continue;
        }
        if !(g.components[s1.0].placed || s1 == c) {
            continue;
        }
        if !(g.components[e1.0].placed || e1 == c) {
            continue;
        }
        for j in i + 1..g.components[c.0].proximity_relations.len() {
            let p2 = g.components[c.0].proximity_relations[j];
            let b2 = &g.bonds[p2.0];
            let s2 = g.atoms[b2.start.0]
                .component
                .expect("source proximity component");
            let e2 = g.atoms[b2.end.0]
                .component
                .expect("source proximity component");
            if s2 == e2 {
                continue;
            }
            if !(g.components[s2.0].placed || s2 == c) {
                continue;
            }
            if !(g.components[e2.0].placed || e2 == c) {
                continue;
            }
            if maths::intersection_of_segments(
                g.atoms[b1.start.0].coordinates,
                g.atoms[b1.end.0].coordinates,
                g.atoms[b2.start.0].coordinates,
                g.atoms[b2.end.0].coordinates,
                None,
            ) {
                let a1 = if s1 == c {
                    Some(b1.start)
                } else if e1 == c {
                    Some(b1.end)
                } else {
                    None
                };
                let a2 = if s2 == c {
                    Some(b2.start)
                } else if e2 == c {
                    Some(b2.end)
                } else {
                    None
                };
                if let (Some(a1), Some(a2)) = (a1, a2) {
                    let middle = (g.atoms[a1.0].coordinates + g.atoms[a2.0].coordinates) * 0.5;
                    let mut axis = g.atoms[a1.0].coordinates - g.atoms[a2.0].coordinates;
                    axis.normalize();
                    for &a in &g.components[c.0].atoms {
                        let v = g.atoms[a.0].coordinates - middle;
                        let dot = maths::dot(axis, v);
                        let mut parallel = axis;
                        parallel *= dot;
                        g.atoms[a.0].coordinates -= 2.0 * parallel;
                        g.atoms[a.0].coordinates.round(2);
                    }
                    out = true;
                    break;
                }
            }
        }
        if out {
            break;
        }
    }
}

pub(super) fn place_ligand_style(
    g: &mut Graph,
    components: &[ComponentIndex],
    c: ComponentIndex,
    parent: ComponentIndex,
) {
    // CoordGen✔️✔️: void sketcherMinimizer::placeMolResidueLigandStyle(
    // CoordGen✔️✔️:     sketcherMinimizerMolecule* mol, sketcherMinimizerMolecule* parent)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     int n = 0;
    // CoordGen✔️✔️:     sketcherMinimizerPointF parentV(0, 0);
    // CoordGen✔️✔️:     sketcherMinimizerPointF parentAdditionV(0, 0);
    // CoordGen✔️✔️:     sketcherMinimizerPointF v(0, 0);
    // CoordGen✔️✔️:     sketcherMinimizerPointF additionV(0,
    // CoordGen✔️✔️:                                       0); // actually using line to centroid, to
    // CoordGen✔️✔️:                                           // orient the molecule away from the
    // CoordGen✔️✔️:                                           // ligand
    // CoordGen✔️✔️:     sketcherMinimizerPointF cent = mol->center();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (sketcherMinimizerBond* b : mol->m_proximityRelations) {
    // CoordGen✔️✔️:         sketcherMinimizerAtom *at = nullptr, *parentAt = nullptr;
    // CoordGen✔️✔️:         if (b->startAtom->molecule == parent) {
    // CoordGen✔️✔️:             parentAt = b->startAtom;
    // CoordGen✔️✔️:             at = b->endAtom;
    // CoordGen✔️✔️:         } else if (b->endAtom->molecule == parent) {
    // CoordGen✔️✔️:             at = b->startAtom;
    // CoordGen✔️✔️:             parentAt = b->endAtom;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (at == nullptr || parentAt == nullptr) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         n++;
    // CoordGen✔️✔️:         sketcherMinimizerPointF paddV = parentAt->getSingleAdditionVector();
    // CoordGen✔️✔️:         if (b->isResidueInteraction()) {
    // CoordGen✔️✔️:             auto* ri = static_cast<sketcherMinimizerResidueInteraction*>(b);
    // CoordGen✔️✔️:             if (ri->startAtom->molecule == parent &&
    // CoordGen✔️✔️:                 !ri->m_otherStartAtoms.empty()) {
    // CoordGen✔️✔️:                 paddV = sketcherMinimizerAtom::getSingleAdditionVector(
    // CoordGen✔️✔️:                     ri->getAllStartAtoms());
    // CoordGen✔️✔️:             } else if (ri->endAtom->molecule == parent &&
    // CoordGen✔️✔️:                        !ri->m_otherEndAtoms.empty()) {
    // CoordGen✔️✔️:                 paddV = sketcherMinimizerAtom::getSingleAdditionVector(
    // CoordGen✔️✔️:                     ri->getAllEndAtoms());
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         paddV.normalize();
    // CoordGen✔️✔️:         paddV *= bondLength * 3;
    // CoordGen✔️✔️:         parentV += parentAt->coordinates;
    // CoordGen✔️✔️:         parentAdditionV += paddV;
    // CoordGen✔️✔️:         additionV += at->coordinates - cent;
    // CoordGen✔️✔️:         v += at->coordinates;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (n > 0) {
    // CoordGen✔️✔️:         v /= n;
    // CoordGen✔️✔️:         parentV /= n;
    // CoordGen✔️✔️:         parentAdditionV /= n;
    // CoordGen✔️✔️:         additionV /= n;
    // CoordGen✔️✔️:         sketcherMinimizerPointF startingPos = parentV + parentAdditionV;
    // CoordGen✔️✔️:         startingPos = exploreGridAround(startingPos, 15, 10);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         auto signedAngle = sketcherMinimizerMaths::signedAngle(
    // CoordGen✔️✔️:             startingPos - parentV, sketcherMinimizerPointF(0, 0), -additionV);
    // CoordGen✔️✔️:         auto angle = static_cast<float>(signedAngle / 180 * M_PI);
    // CoordGen✔️✔️:         float s = sin(angle);
    // CoordGen✔️✔️:         float c = cos(angle);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:             a->coordinates -= v;
    // CoordGen✔️✔️:             a->coordinates.rotate(s, c);
    // CoordGen✔️✔️:             a->coordinates += startingPos;
    // CoordGen✔️✔️:             a->coordinates.round();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         flipIfCrossingInteractions(mol);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         sketcherMinimizerPointF avoidClashV = exploreMolPosition(
    // CoordGen✔️✔️:             mol, 15,
    // CoordGen✔️✔️:             bondLength *
    // CoordGen✔️✔️:                 0.5); // explore positions on a grid of points to solve clashes
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:             a->coordinates += avoidClashV;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     mol->isPlaced = true;
    // CoordGen✔️✔️: }
    // Behavior/cost: same ordinary endpoint selection, source averages, actual grid/crossing/molecule-position helpers and raw final translation. Residue interaction special addition vectors excluded by adapter concrete bond types; same loops/cost.
    let mut count = 0_i32;
    let mut parent_center = Point::new(0.0, 0.0);
    let mut parent_addition = Point::new(0.0, 0.0);
    let mut center = Point::new(0.0, 0.0);
    let mut addition = Point::new(0.0, 0.0);
    let centroid = g.components[c.0].center(&g.atoms);
    for &b in &g.components[c.0].proximity_relations {
        let bond = &g.bonds[b.0];
        let (a, p) = if g.atoms[bond.start.0].component == Some(parent) {
            (Some(bond.end), Some(bond.start))
        } else if g.atoms[bond.end.0].component == Some(parent) {
            (Some(bond.start), Some(bond.end))
        } else {
            (None, None)
        };
        let (Some(a), Some(p)) = (a, p) else {
            continue;
        };
        count += 1;
        let mut parent_v = super::atom::single_addition_vector(p, &g.atoms, &g.rings);
        parent_v.normalize();
        parent_v *= BOND_LENGTH * 3.0;
        parent_center += g.atoms[p.0].coordinates;
        parent_addition += parent_v;
        addition += g.atoms[a.0].coordinates - centroid;
        center += g.atoms[a.0].coordinates;
    }
    if count > 0 {
        center /= count as f32;
        parent_center /= count as f32;
        parent_addition /= count as f32;
        addition /= count as f32;
        let mut start = parent_center + parent_addition;
        start = explore_grid_around(
            g,
            components,
            start,
            15,
            10.0,
            0.0,
            0.0,
            -1.0,
            false,
            Point::new(0.0, 1.0),
        );
        let signed = maths::signed_angle(start - parent_center, Point::new(0.0, 0.0), -addition);
        let angle = ((signed / 180.0_f32) as f64 * std::f64::consts::PI) as f32;
        let sine = angle.sin();
        let cosine = angle.cos();
        for &a in &g.components[c.0].atoms {
            g.atoms[a.0].coordinates -= center;
            g.atoms[a.0].coordinates.rotate(sine, cosine);
            g.atoms[a.0].coordinates += start;
            g.atoms[a.0].coordinates.round(2);
        }
        flip_crossing_interactions(g, c);
        let displacement = explore_molecule_position(g, components, c, 15, BOND_LENGTH * 0.5, -1.0);
        for &a in &g.components[c.0].atoms {
            g.atoms[a.0].coordinates += displacement;
        }
    }
    g.components[c.0].placed = true;
}

/// Source arrangeMultipleMolecules non-proximity central-component branch.
pub(super) fn place_central_component(
    g: &mut Graph,
    components: &[ComponentIndex],
    atoms: &[AtomIndex],
) -> Point {
    // CoordGen✔️✔️:             int maxI = 0;
    // CoordGen✔️✔️:             size_t maxSize = m_molecules[0]->_atoms.size();
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < m_molecules.size(); i++) {
    // CoordGen✔️✔️:                 sketcherMinimizerMolecule* m = m_molecules[i];
    // CoordGen✔️✔️:                 size_t size = m->_atoms.size();
    // CoordGen✔️✔️:                 if (size > maxSize) {
    // CoordGen✔️✔️:                     maxI = i;
    // CoordGen✔️✔️:                     maxSize = size;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             sketcherMinimizerMolecule* centralMol = m_molecules[maxI];
    // CoordGen✔️✔️:             centralMol->isPlaced = true;
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* a : m_atoms)
    // CoordGen✔️✔️:                 a->_generalUseVisited =
    // CoordGen✔️✔️:                     false; // using _generalUseVisited to keep track of charged
    // CoordGen✔️✔️:                            // atoms that have already been used for counterions
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             center = centralMol->center();
    // Behavior/cost: same first size maximum, placed flag, exact m_atoms
    // visited reset and source center; no flags are reset on proximity branch.
    let mut maximum = 0;
    let mut size = g.components[components[0].0].atoms.len();
    for (i, &c) in components.iter().enumerate() {
        let next_size = g.components[c.0].atoms.len();
        if next_size > size {
            maximum = i;
            size = next_size;
        }
    }
    let central = components[maximum];
    g.components[central.0].placed = true;
    for &a in atoms {
        g.atoms[a.0].general_visited = false;
    }
    g.components[central.0].center(&g.atoms)
}

/// Source arrangeMultipleMolecules tail shared by proximity and ordinary layout.
pub(super) fn place_remaining_components(
    g: &mut Graph,
    components: &[ComponentIndex],
    center: Point,
) {
    // CoordGen✔️✔️:         // placing non counterions
    // CoordGen✔️✔️:         bool foundCounterion = true;
    // CoordGen✔️✔️:         while (foundCounterion) {
    // CoordGen✔️✔️:             foundCounterion = false;
    // CoordGen✔️✔️:             for (sketcherMinimizerMolecule* mol : m_molecules) {
    // CoordGen✔️✔️:                 bool residue = false;
    // CoordGen✔️✔️:                 if (mol->_atoms.size() == 1) {
    // CoordGen✔️✔️:                     if (mol->_atoms[0]->isResidue()) {
    // CoordGen✔️✔️:                         residue = true;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (!residue) {
    // CoordGen✔️✔️:                     if (mol->hasConstrainedFragments) {
    // CoordGen✔️✔️:                         mol->isPlaced = true;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (mol->hasFixedFragments) {
    // CoordGen✔️✔️:                     mol->isPlaced = true;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 if (mol->isPlaced) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (residue) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 int charge = mol->totalCharge();
    // CoordGen✔️✔️:                 if (charge == 0) {
    // CoordGen✔️✔️:                     sketcherMinimizerPointF counterionMin, counterionMax;
    // CoordGen✔️✔️:                     sketcherMinimizerPointF placeNextTo = center;
    // CoordGen✔️✔️:                     mol->boundingBox(counterionMin, counterionMax);
    // CoordGen✔️✔️:                     float counteriondx =
    // CoordGen✔️✔️:                         (counterionMax.x() - counterionMin.x()) * .5f;
    // CoordGen✔️✔️:                     float counteriondy =
    // CoordGen✔️✔️:                         (counterionMax.y() - counterionMin.y()) * .5f;
    // CoordGen✔️✔️:                     sketcherMinimizerPointF counterionCenter =
    // CoordGen✔️✔️:                         (counterionMax + counterionMin) * .5f;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     foundCounterion = true;
    // CoordGen✔️✔️:                     // explore a grid around placeNextTo to find a suitable
    // CoordGen✔️✔️:                     // place
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     sketcherMinimizerPointF centerOfGrid = placeNextTo;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     float gridD = bondLength;
    // CoordGen✔️✔️:                     placeNextTo = exploreGridAround(centerOfGrid, 10, gridD,
    // CoordGen✔️✔️:                                                     counteriondx, counteriondy);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:                         a->coordinates += placeNextTo - counterionCenter;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     mol->isPlaced = true;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         // placing counterions
    // CoordGen✔️✔️:         foundCounterion = true;
    // CoordGen✔️✔️:         while (foundCounterion) {
    // CoordGen✔️✔️:             foundCounterion = false;
    // CoordGen✔️✔️:             for (sketcherMinimizerMolecule* mol : m_molecules) {
    // CoordGen✔️✔️:                 if (mol->isPlaced) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 int charge = mol->totalCharge();
    // CoordGen✔️✔️:                 if (charge != 0) {
    // CoordGen✔️✔️:                     sketcherMinimizerPointF counterionMin, counterionMax;
    // CoordGen✔️✔️:                     sketcherMinimizerPointF placeNextTo = center;
    // CoordGen✔️✔️:                     mol->boundingBox(counterionMin, counterionMax);
    // CoordGen✔️✔️:                     float counteriondx =
    // CoordGen✔️✔️:                         (counterionMax.x() - counterionMin.x()) * .5f;
    // CoordGen✔️✔️:                     float counteriondy =
    // CoordGen✔️✔️:                         (counterionMax.y() - counterionMin.y()) * .5f;
    // CoordGen✔️✔️:                     sketcherMinimizerPointF counterionCenter =
    // CoordGen✔️✔️:                         (counterionMax + counterionMin) * .5f;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     foundCounterion = true;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     // find an already placed charged atom to place the
    // CoordGen✔️✔️:                     // counterion next to
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     for (sketcherMinimizerMolecule* m : m_molecules) {
    // CoordGen✔️✔️:                         bool found = false;
    // CoordGen✔️✔️:                         if (!m->isPlaced) {
    // CoordGen✔️✔️:                             continue;
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                         for (sketcherMinimizerAtom* a : m->_atoms) {
    // CoordGen✔️✔️:                             if (a->charge == 0) {
    // CoordGen✔️✔️:                                 continue;
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                             if (a->_generalUseVisited) {
    // CoordGen✔️✔️:                                 continue;
    // CoordGen✔️✔️:                             }
    // CoordGen❗✔️:                             if (a->charge * charge < 0) {
    // CoordGen✔️✔️:                                 a->_generalUseVisited = true;
    // CoordGen✔️✔️:                                 placeNextTo = a->coordinates;
    // CoordGen✔️✔️:                                 found = true;
    // CoordGen✔️✔️:                                 break;
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                         if (found) {
    // CoordGen✔️✔️:                             break;
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     // explore a grid around placeNextTo to find a suitable
    // CoordGen✔️✔️:                     // place
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     sketcherMinimizerPointF centerOfGrid = placeNextTo;
    // CoordGen✔️✔️:                     float gridD = bondLength;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     placeNextTo =
    // CoordGen✔️✔️:                         exploreGridAround(centerOfGrid, 10, gridD, counteriondx,
    // CoordGen✔️✔️:                                           counteriondy, bondLength * 0.8);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:                         a->coordinates += placeNextTo - counterionCenter;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     mol->isPlaced = true;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // Behavior/cost: exact source neutral-then-charged loops and first unused
    // oppositely charged atom, real bbox/grid helpers and raw translations.
    // Residues cannot occur in this adapter Graph. Signed charge multiplication
    // overflow is source-undefined; explicit wrapping is not claimed portable.
    let mut found = true;
    while found {
        found = false;
        for &c in components {
            if g.components[c.0].has_constrained_fragments {
                g.components[c.0].placed = true;
            }
            if g.components[c.0].has_fixed_fragments {
                g.components[c.0].placed = true;
            }
            if g.components[c.0].placed {
                continue;
            }
            if g.components[c.0].total_charge(&g.atoms) == 0 {
                let (minimum, maximum) = g.components[c.0].bounding_box(&g.atoms);
                let dx = (maximum.x - minimum.x) * 0.5_f32;
                let dy = (maximum.y - minimum.y) * 0.5_f32;
                let old_center = (maximum + minimum) * 0.5_f32;
                found = true;
                let target = explore_grid_around(
                    g,
                    components,
                    center,
                    10,
                    BOND_LENGTH,
                    dx,
                    dy,
                    -1.0,
                    false,
                    Point::new(0.0, 1.0),
                );
                for &a in &g.components[c.0].atoms {
                    g.atoms[a.0].coordinates += target - old_center;
                }
                g.components[c.0].placed = true;
            }
        }
    }
    let mut found = true;
    while found {
        found = false;
        for &c in components {
            if g.components[c.0].placed {
                continue;
            }
            let charge = g.components[c.0].total_charge(&g.atoms);
            if charge != 0 {
                let mut target = center;
                let (minimum, maximum) = g.components[c.0].bounding_box(&g.atoms);
                let dx = (maximum.x - minimum.x) * 0.5_f32;
                let dy = (maximum.y - minimum.y) * 0.5_f32;
                let old_center = (maximum + minimum) * 0.5_f32;
                found = true;
                for &placed in components {
                    let mut found_atom = false;
                    if !g.components[placed.0].placed {
                        continue;
                    }
                    for &a in &g.components[placed.0].atoms {
                        if g.atoms[a.0].charge == 0 {
                            continue;
                        }
                        if g.atoms[a.0].general_visited {
                            continue;
                        }
                        if g.atoms[a.0].charge.wrapping_mul(charge) < 0 {
                            g.atoms[a.0].general_visited = true;
                            target = g.atoms[a.0].coordinates;
                            found_atom = true;
                            break;
                        }
                    }
                    if found_atom {
                        break;
                    }
                }
                target = explore_grid_around(
                    g,
                    components,
                    target,
                    10,
                    BOND_LENGTH,
                    dx,
                    dy,
                    (BOND_LENGTH as f64 * 0.8) as f32,
                    false,
                    Point::new(0.0, 1.0),
                );
                for &a in &g.components[c.0].atoms {
                    g.atoms[a.0].coordinates += target - old_center;
                }
                g.components[c.0].placed = true;
            }
        }
    }
    // Source placeResidues(ligandAtoms) immediately returns because the actual
    // adapter has m_residues.empty(); no residue runtime instance is created.
}
