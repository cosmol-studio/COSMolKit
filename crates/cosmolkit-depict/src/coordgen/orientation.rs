//! Source final component rotation/reflection.
use super::graph::{AtomIndex, ComponentIndex, Graph};
use super::maths::{EPSILON, Point, round_two};
use super::minimizer::{alpha_cs, amino_ns, cheto_cs};

pub(super) fn add_to_vector(weight: f32, angle: f32, angles: &mut Vec<(f32, f32)>) {
    // CoordGen✔️✔️: void sketcherMinimizer::addToVector(float weight, float angle,
    // CoordGen✔️✔️:                                     vector<pair<float, float>>& angles)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     angle = roundToTwoDecimalDigits(angle);
    // CoordGen✔️✔️:     while (angle <= 0) {
    // CoordGen✔️✔️:         angle += static_cast<float>(M_PI);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < angles.size(); i++) {
    // CoordGen✔️✔️:         if (angles[i].second < angle - SKETCHER_EPSILON) {
    // CoordGen✔️✔️:             if (i == angles.size() - 1) {
    // CoordGen✔️✔️:                 angles.emplace_back(weight, angle);
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         } else if (angles[i].second - angle < SKETCHER_EPSILON &&
    // CoordGen✔️✔️:                    angles[i].second - angle > -SKETCHER_EPSILON) {
    // CoordGen✔️✔️:             angles[i].first += weight;
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             angles.insert(angles.begin() + i,
    // CoordGen✔️✔️:                           pair<float, float>(weight, angle));
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (angles.empty()) {
    // CoordGen✔️✔️:         angles.emplace_back(weight, angle);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same rounded angle, repeated PI addition and epsilon-near insertion/weight merge, including zero-to-PI; same linear scan/front insertion cost.
    let mut angle = round_two(angle);
    while angle <= 0.0 {
        angle += std::f64::consts::PI as f32;
    }
    for i in 0..angles.len() {
        if angles[i].1 < angle - EPSILON {
            if i == angles.len() - 1 {
                angles.push((weight, angle));
                break;
            }
        } else if angles[i].1 - angle < EPSILON && angles[i].1 - angle > -EPSILON {
            angles[i].0 += weight;
            break;
        } else {
            angles.insert(i, (weight, angle));
            break;
        }
    }
    if angles.is_empty() {
        angles.push((weight, angle));
    }
}

pub(super) fn maybe_flip_peptides(g: &Graph, atoms: &[AtomIndex], score_x: &mut f32) {
    // CoordGen❗✔️: void sketcherMinimizer::maybeFlipPeptides(
    // CoordGen❗✔️:     const std::vector<sketcherMinimizerAtom*>& atoms, float& scoreX)
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     auto chetoCs = m_minimizer.getChetoCs(atoms);
    // CoordGen❗✔️:     auto aminoNs = m_minimizer.getAminoNs(atoms);
    // CoordGen❗✔️:     auto alphaCs = m_minimizer.getAlphaCs(atoms, chetoCs, aminoNs);
    // CoordGen❗✔️:     for (auto alphaC : alphaCs) {
    // CoordGen❗✔️:         sketcherMinimizerAtom* aminoN = nullptr;
    // CoordGen❗✔️:         sketcherMinimizerAtom* chetoC = nullptr;
    // CoordGen❗✔️:         for (auto neighbor : alphaC->neighbors) {
    // CoordGen❗✔️:             if (aminoNs.find(neighbor) != aminoNs.end()) {
    // CoordGen❗✔️:                 aminoN = neighbor;
    // CoordGen❗✔️:             } else if (chetoCs.find(neighbor) != chetoCs.end()) {
    // CoordGen❗✔️:                 chetoC = neighbor;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         if (aminoN && chetoC) {
    // CoordGen❗✔️:             auto direction = aminoN->coordinates - chetoC->coordinates;
    // CoordGen❗✔️:             const float PEPTIDE_SCORE = 100.f;
    // CoordGen❗✔️:             if (direction.x() > 0) {
    // CoordGen❗✔️:                 scoreX -= PEPTIDE_SCORE;
    // CoordGen❗✔️:             } else {
    // CoordGen❗✔️:                 scoreX += PEPTIDE_SCORE;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️: }
    // Behavior/cost: same source last matching neighbors and fixed score contributions; alpha set uses actual stable Atom address traversal, same membership/neighbor costs.
    let cheto = cheto_cs(g, atoms);
    let amino = amino_ns(g, atoms);
    let alpha = alpha_cs(g, atoms, &cheto, &amino);
    for key in alpha {
        let a = key.atom;
        let mut amino_n = None;
        let mut cheto_c = None;
        for &neighbor in &g.atoms[a.0].neighbors {
            if amino.contains(&super::graph::atom_order_key(neighbor, &g.atoms)) {
                amino_n = Some(neighbor);
            } else if cheto.contains(&super::graph::atom_order_key(neighbor, &g.atoms)) {
                cheto_c = Some(neighbor);
            }
        }
        if let (Some(n), Some(c)) = (amino_n, cheto_c) {
            let direction = g.atoms[n.0].coordinates - g.atoms[c.0].coordinates;
            if direction.x > 0.0 {
                *score_x -= 100.0;
            } else {
                *score_x += 100.0;
            }
        }
    }
}

pub(super) fn add_peptide_rotation(g: &Graph, angles: &mut Vec<(f32, f32)>, atoms: &[AtomIndex]) {
    // CoordGen❗✔️: /* if a peptide chain is present rotate the molecule so it's horizontal */
    // CoordGen❗✔️: void sketcherMinimizer::addBestRotationInfoForPeptides(
    // CoordGen❗✔️:     vector<pair<float, float>>& angles,
    // CoordGen❗✔️:     const std::vector<sketcherMinimizerAtom*>& atoms)
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     auto chetoCs = m_minimizer.getChetoCs(atoms);
    // CoordGen❗✔️:     auto aminoNs = m_minimizer.getAminoNs(atoms);
    // CoordGen❗✔️:     auto alphaCs = m_minimizer.getAlphaCs(atoms, chetoCs, aminoNs);
    // CoordGen❗✔️:     for (auto alphaC : alphaCs) {
    // CoordGen❗✔️:         sketcherMinimizerAtom* aminoN = nullptr;
    // CoordGen❗✔️:         sketcherMinimizerAtom* chetoC = nullptr;
    // CoordGen❗✔️:         for (auto neighbor : alphaC->neighbors) {
    // CoordGen❗✔️:             if (aminoNs.find(neighbor) != aminoNs.end()) {
    // CoordGen❗✔️:                 aminoN = neighbor;
    // CoordGen❗✔️:             } else if (chetoCs.find(neighbor) != chetoCs.end()) {
    // CoordGen❗✔️:                 chetoC = neighbor;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         if (aminoN && chetoC) {
    // CoordGen❗✔️:             auto direction = aminoN->coordinates - chetoC->coordinates;
    // CoordGen❗✔️:             float weight = 1000.f;
    // CoordGen❗✔️:             float angle = atan2(-direction.y(), direction.x());
    // CoordGen❗✔️:             addToVector(weight, angle, angles);
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️: }
    // Behavior/cost: same source last neighbors, .cpp float atan2 and weight1000; alpha set uses actual Atom address traversal, same list insertion cost.
    let cheto = cheto_cs(g, atoms);
    let amino = amino_ns(g, atoms);
    let alpha = alpha_cs(g, atoms, &cheto, &amino);
    for key in alpha {
        let a = key.atom;
        let mut amino_n = None;
        let mut cheto_c = None;
        for &neighbor in &g.atoms[a.0].neighbors {
            if amino.contains(&super::graph::atom_order_key(neighbor, &g.atoms)) {
                amino_n = Some(neighbor);
            } else if cheto.contains(&super::graph::atom_order_key(neighbor, &g.atoms)) {
                cheto_c = Some(neighbor);
            }
        }
        if let (Some(n), Some(c)) = (amino_n, cheto_c) {
            let direction = g.atoms[n.0].coordinates - g.atoms[c.0].coordinates;
            let angle = (-direction.y).atan2(direction.x);
            add_to_vector(1000.0, angle, angles);
        }
    }
}

pub(super) fn best_rotation(g: &mut Graph, components: &[ComponentIndex]) {
    // CoordGen❗✔️: void sketcherMinimizer::bestRotation()
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     for (sketcherMinimizerMolecule* mol : m_molecules) {
    // CoordGen❗✔️:         vector<pair<float, float>> angles;
    // CoordGen❗✔️:         if (mol->hasFixedFragments || mol->hasConstrainedFragments) {
    // CoordGen❗✔️:             continue;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         addBestRotationInfoForPeptides(angles, mol->getAtoms());
    // CoordGen❗✔️:         float angle = 0.f;
    // CoordGen❗✔️:         float lastAngle;
    // CoordGen❗✔️:         unsigned int i = 0, j = 0;
    // CoordGen❗✔️:         float weight = 1.f;
    // CoordGen❗✔️:         auto increment = static_cast<float>(M_PI / 6);
    // CoordGen❗✔️:         for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen❗✔️:             if (!a->rings.empty()) {
    // CoordGen❗✔️:                 continue;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:             if (a->neighbors.size() > 1) {
    // CoordGen❗✔️:                 for (i = 0; i < a->neighbors.size() - 1; i++) {
    // CoordGen❗✔️:                     for (j = i + 1; j < a->neighbors.size(); j++) {
    // CoordGen❗✔️:
    // CoordGen❗✔️:                         weight = 6;
    // CoordGen❗✔️:
    // CoordGen❗✔️:                         if (a->neighbors[i]->neighbors.size() != 1) {
    // CoordGen❗✔️:                             weight += 2;
    // CoordGen❗✔️:                         }
    // CoordGen❗✔️:                         if (a->neighbors[j]->neighbors.size() != 1) {
    // CoordGen❗✔️:                             weight += 2;
    // CoordGen❗✔️:                         }
    // CoordGen❗✔️:                         if (a->neighbors[j]->atomicNumber == 6) {
    // CoordGen❗✔️:                             weight += 1;
    // CoordGen❗✔️:                         }
    // CoordGen❗✔️:                         if (a->neighbors[j]->atomicNumber == 6) {
    // CoordGen❗✔️:                             weight += 1;
    // CoordGen❗✔️:                         }
    // CoordGen❗✔️:                         if (a->neighbors[i]->charge == 0) {
    // CoordGen❗✔️:                             weight += 1;
    // CoordGen❗✔️:                         }
    // CoordGen❗✔️:                         if (a->neighbors[j]->charge == 0) {
    // CoordGen❗✔️:                             weight += 1;
    // CoordGen❗✔️:                         }
    // CoordGen❗✔️:
    // CoordGen❗✔️:                         sketcherMinimizerPointF p =
    // CoordGen❗✔️:                             a->neighbors[i]->coordinates -
    // CoordGen❗✔️:                             a->neighbors[j]->coordinates;
    // CoordGen❗✔️:                         angle = atan2(-p.y(), p.x());
    // CoordGen❗✔️:                         addToVector(weight, angle, angles);
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         for (sketcherMinimizerBond* b : mol->_bonds) {
    // CoordGen❗✔️:             sketcherMinimizerPointF p =
    // CoordGen❗✔️:                 b->endAtom->coordinates - b->startAtom->coordinates;
    // CoordGen❗✔️:             weight = 1;
    // CoordGen❗✔️:             angle = atan2(-p.y(), p.x());
    // CoordGen❗✔️:             angle = roundToTwoDecimalDigits(angle);
    // CoordGen❗✔️:
    // CoordGen❗✔️:             while (angle <= 0) {
    // CoordGen❗✔️:                 angle += static_cast<float>(M_PI);
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:             lastAngle = angle;
    // CoordGen❗✔️:             for (unsigned int i = 0; i < 6; i++) {
    // CoordGen❗✔️:                 if (i == 1 || i == 5) {
    // CoordGen❗✔️:                     weight = 5.f;
    // CoordGen❗✔️:                 } else if (i == 0 || i == 3) {
    // CoordGen❗✔️:                     weight = 1.5f;
    // CoordGen❗✔️:                 } else {
    // CoordGen❗✔️:                     weight = 1.f;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:                 if (b->bondOrder == 2 && i == 3 &&
    // CoordGen❗✔️:                     (b->startAtom->neighbors.size() == 1 ||
    // CoordGen❗✔️:                      b->endAtom->neighbors.size() == 1)) {
    // CoordGen❗✔️:                     weight += 1.5;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 if (b->startAtom->neighbors.size() == 1 &&
    // CoordGen❗✔️:                     b->endAtom->neighbors.size() == 1 && i == 0) {
    // CoordGen❗✔️:                     weight += 10;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:                 addToVector(weight, lastAngle, angles);
    // CoordGen❗✔️:                 lastAngle += increment;
    // CoordGen❗✔️:                 if (lastAngle > M_PI) {
    // CoordGen❗✔️:                     lastAngle -= static_cast<float>(M_PI);
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:
    // CoordGen❗✔️:         for (sketcherMinimizerFragment* f : mol->_fragments) {
    // CoordGen❗✔️:
    // CoordGen❗✔️:             vector<sketcherMinimizerRing*> rings = f->getRings();
    // CoordGen❗✔️:             vector<sketcherMinimizerRing*> inPlaneRings = rings;
    // CoordGen❗✔️:
    // CoordGen❗✔️:             size_t ringsN = inPlaneRings.size();
    // CoordGen❗✔️:             if (ringsN == 2) {
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 sketcherMinimizerRing* r1 = inPlaneRings[0];
    // CoordGen❗✔️:                 sketcherMinimizerRing* r2 = inPlaneRings[1];
    // CoordGen❗✔️:                 sketcherMinimizerPointF p = r2->findCenter() - r1->findCenter();
    // CoordGen❗✔️:                 p.normalize();
    // CoordGen❗✔️:                 angle = atan2(-p.y(), p.x());
    // CoordGen❗✔️:                 weight = 25.f;
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 addToVector(weight, angle, angles);
    // CoordGen❗✔️:
    // CoordGen❗✔️:             } else if (ringsN == 3) {
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 sketcherMinimizerPointF r1 = inPlaneRings[0]->findCenter();
    // CoordGen❗✔️:                 sketcherMinimizerPointF r2 = inPlaneRings[1]->findCenter();
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 for (sketcherMinimizerRing* r : inPlaneRings) {
    // CoordGen❗✔️:                     vector<sketcherMinimizerRing*> fusedWith;
    // CoordGen❗✔️:                     vector<vector<sketcherMinimizerAtom*>> fusionAtoms;
    // CoordGen❗✔️:
    // CoordGen❗✔️:                     for (unsigned int fw = 0; fw < r->fusedWith.size(); fw++) {
    // CoordGen❗✔️:                         fusedWith.push_back(r->fusedWith[fw]);
    // CoordGen❗✔️:                         fusionAtoms.push_back(r->fusionAtoms[fw]);
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:                     if (fusedWith.size() == 2) {
    // CoordGen❗✔️:                         if (fusionAtoms[0].size() == 2 &&
    // CoordGen❗✔️:                             fusionAtoms[1].size() == 2) {
    // CoordGen❗✔️:                             r1 = (fusionAtoms[0][0]->coordinates +
    // CoordGen❗✔️:                                   fusionAtoms[0][1]->coordinates) *
    // CoordGen❗✔️:                                  0.5;
    // CoordGen❗✔️:                             r2 = (fusionAtoms[1][0]->coordinates +
    // CoordGen❗✔️:                                   fusionAtoms[1][1]->coordinates) *
    // CoordGen❗✔️:                                  0.5;
    // CoordGen❗✔️:                             break;
    // CoordGen❗✔️:                         }
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 sketcherMinimizerPointF p = r2 - r1;
    // CoordGen❗✔️:                 angle = atan2(-p.y(), p.x());
    // CoordGen❗✔️:                 weight = 50.f;
    // CoordGen❗✔️:                 addToVector(weight, angle, angles);
    // CoordGen❗✔️:
    // CoordGen❗✔️:             } else {
    // CoordGen❗✔️:                 vector<sketcherMinimizerRing*> rings;
    // CoordGen❗✔️:                 for (sketcherMinimizerRing* r : inPlaneRings) {
    // CoordGen❗✔️:                     if (r->_atoms.size() == 6) {
    // CoordGen❗✔️:                         rings.push_back(r);
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:                 for (sketcherMinimizerRing* r : rings) {
    // CoordGen❗✔️:                     for (auto fusionAts : r->fusionAtoms) {
    // CoordGen❗✔️:                         if (fusionAts.size() == 2) {
    // CoordGen❗✔️:                             sketcherMinimizerPointF p =
    // CoordGen❗✔️:                                 fusionAts[0]->coordinates -
    // CoordGen❗✔️:                                 fusionAts[1]->coordinates;
    // CoordGen❗✔️:                             //  if (p.x () != p.x () || p.y () != p.y ()) p =
    // CoordGen❗✔️:                             //  sketcherMinimizerPointF (50.f, 0.f);
    // CoordGen❗✔️:                             sketcherMinimizerPointF rotatedP(p.y(), p.x());
    // CoordGen❗✔️:                             angle = static_cast<float>(atan2(-p.y(), p.x()) -
    // CoordGen❗✔️:                                                        M_PI * 0.5);
    // CoordGen❗✔️:                             weight = 25.f;
    // CoordGen❗✔️:                             addToVector(weight, angle, angles);
    // CoordGen❗✔️:                         }
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         if (angles.size() > 1) {
    // CoordGen❗✔️:             if (angles[angles.size() - 1].second - angles[0].second >=
    // CoordGen❗✔️:                 M_PI - 2 * SKETCHER_EPSILON) {
    // CoordGen❗✔️:                 angles[0].first += angles[angles.size() - 1].first;
    // CoordGen❗✔️:                 angles.erase(angles.begin() + angles.size() - 1);
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:
    // CoordGen❗✔️:         if (!angles.empty()) {
    // CoordGen❗✔️:             int bestI = 0;
    // CoordGen❗✔️:             for (i = 0; i < angles.size(); i++) {
    // CoordGen❗✔️:                 if (angles[i].first > angles[bestI].first) {
    // CoordGen❗✔️:                     bestI = i;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:             float s = -sin(angles[bestI].second);
    // CoordGen❗✔️:             float c = cos(angles[bestI].second);
    // CoordGen❗✔️:             sketcherMinimizerPointF center(0.f, 0.f);
    // CoordGen❗✔️:             for (sketcherMinimizerAtom* at : mol->_atoms)
    // CoordGen❗✔️:                 center += at->coordinates;
    // CoordGen❗✔️:             if (!mol->_atoms.empty()) {
    // CoordGen❗✔️:                 center /= mol->_atoms.size();
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:
    // CoordGen❗✔️:             for (sketcherMinimizerAtom* at : mol->_atoms) {
    // CoordGen❗✔️:                 sketcherMinimizerPointF v = at->coordinates - center;
    // CoordGen❗✔️:                 v.rotate(s, c);
    // CoordGen❗✔️:                 at->setCoordinates(center + v);
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:             sin_flip = s;
    // CoordGen❗✔️:             cos_flip = c;
    // CoordGen❗✔️:             centerX = center.x();
    // CoordGen❗✔️:             centerY = center.y();
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️: }
    // Behavior/cost: same source candidate order and duplicate neighbor-j carbon bonus, rounded angle insertion, six bond directions, ring scores and first weight tie. Unused local fusion-vector copies omitted; peptide traversal uses actual Atom addresses.
    for &c in components {
        let m = &g.components[c.0];
        let mut angles = Vec::new();
        if m.has_fixed_fragments || m.has_constrained_fragments {
            continue;
        }
        add_peptide_rotation(g, &mut angles, &m.atoms);
        let increment = (std::f64::consts::PI / 6.0) as f32;
        for &a in &m.atoms {
            let atom = &g.atoms[a.0];
            if !atom.rings.is_empty() {
                continue;
            }
            if atom.neighbors.len() > 1 {
                for i in 0..atom.neighbors.len() - 1 {
                    for j in i + 1..atom.neighbors.len() {
                        let n1 = &g.atoms[atom.neighbors[i].0];
                        let n2 = &g.atoms[atom.neighbors[j].0];
                        let mut weight = 6.0_f32;
                        if n1.neighbors.len() != 1 {
                            weight += 2.0;
                        }
                        if n2.neighbors.len() != 1 {
                            weight += 2.0;
                        }
                        if n2.atomic_number == 6 {
                            weight += 1.0;
                        }
                        if n2.atomic_number == 6 {
                            weight += 1.0;
                        }
                        if n1.charge == 0 {
                            weight += 1.0;
                        }
                        if n2.charge == 0 {
                            weight += 1.0;
                        }
                        let p = n1.coordinates - n2.coordinates;
                        add_to_vector(weight, (-p.y).atan2(p.x), &mut angles);
                    }
                }
            }
        }
        for &b in &m.bonds {
            let bond = &g.bonds[b.0];
            let start = &g.atoms[bond.start.0];
            let end = &g.atoms[bond.end.0];
            let p = end.coordinates - start.coordinates;
            let mut angle = round_two((-p.y).atan2(p.x));
            while angle <= 0.0 {
                angle += std::f64::consts::PI as f32;
            }
            let mut last_angle = angle;
            for i in 0..6 {
                let mut weight = if i == 1 || i == 5 {
                    5.0_f32
                } else if i == 0 || i == 3 {
                    1.5_f32
                } else {
                    1.0_f32
                };
                if bond.order == 2
                    && i == 3
                    && (start.neighbors.len() == 1 || end.neighbors.len() == 1)
                {
                    weight += 1.5;
                }
                if start.neighbors.len() == 1 && end.neighbors.len() == 1 && i == 0 {
                    weight += 10.0;
                }
                add_to_vector(weight, last_angle, &mut angles);
                last_angle += increment;
                if last_angle as f64 > std::f64::consts::PI {
                    last_angle -= std::f64::consts::PI as f32;
                }
            }
        }
        for &f in &m.fragments {
            let rings = &g.fragments[f].rings;
            if rings.len() == 2 {
                let mut p = g.rings[rings[1]].find_center(&g.atoms)
                    - g.rings[rings[0]].find_center(&g.atoms);
                p.normalize();
                add_to_vector(25.0, (-p.y).atan2(p.x), &mut angles);
            } else if rings.len() == 3 {
                let mut r1 = g.rings[rings[0]].find_center(&g.atoms);
                let mut r2 = g.rings[rings[1]].find_center(&g.atoms);
                for &r in rings {
                    let ring = &g.rings[r];
                    if ring.fused_with.len() == 2
                        && ring.fusion_atoms[0].len() == 2
                        && ring.fusion_atoms[1].len() == 2
                    {
                        r1 = (g.atoms[ring.fusion_atoms[0][0].0].coordinates
                            + g.atoms[ring.fusion_atoms[0][1].0].coordinates)
                            * 0.5;
                        r2 = (g.atoms[ring.fusion_atoms[1][0].0].coordinates
                            + g.atoms[ring.fusion_atoms[1][1].0].coordinates)
                            * 0.5;
                        break;
                    }
                }
                let p = r2 - r1;
                add_to_vector(50.0, (-p.y).atan2(p.x), &mut angles);
            } else {
                for &r in rings {
                    let ring = &g.rings[r];
                    if ring.atoms.len() != 6 {
                        continue;
                    }
                    for fusion in &ring.fusion_atoms {
                        if fusion.len() == 2 {
                            let p =
                                g.atoms[fusion[0].0].coordinates - g.atoms[fusion[1].0].coordinates;
                            let angle =
                                (((-p.y).atan2(p.x)) as f64 - std::f64::consts::PI * 0.5) as f32;
                            add_to_vector(25.0, angle, &mut angles);
                        }
                    }
                }
            }
        }
        if angles.len() > 1
            && (angles[angles.len() - 1].1 - angles[0].1) as f64
                >= std::f64::consts::PI - (2.0_f32 * EPSILON) as f64
        {
            let last_weight = angles[angles.len() - 1].0;
            angles[0].0 += last_weight;
            angles.remove(angles.len() - 1);
        }
        if !angles.is_empty() {
            let mut best = 0;
            for i in 0..angles.len() {
                if angles[i].0 > angles[best].0 {
                    best = i;
                }
            }
            let sine = -angles[best].1.sin();
            let cosine = angles[best].1.cos();
            let mut center = Point::new(0.0, 0.0);
            for &a in &m.atoms {
                center += g.atoms[a.0].coordinates;
            }
            if !m.atoms.is_empty() {
                center /= m.atoms.len() as f32;
            }
            for &a in &m.atoms {
                let mut v = g.atoms[a.0].coordinates - center;
                v.rotate(sine, cosine);
                g.atoms[a.0].set_coordinates(center + v);
            }
            // sin_flip/cos_flip/centerX/centerY are read only by excluded
            // DEBUG_MINIMIZATION_COORDINATES diagnostic output.
        }
    }
}

pub(super) fn maybe_flip(g: &mut Graph, components: &[ComponentIndex]) {
    // CoordGen❗✔️: void sketcherMinimizer::maybeFlip()
    // CoordGen❗✔️: {
    // CoordGen❗✔️:
    // CoordGen❗✔️:     for (sketcherMinimizerMolecule* mol : m_molecules) {
    // CoordGen❗✔️:         if (mol->hasFixedFragments) {
    // CoordGen❗✔️:             continue;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         if (mol->hasConstrainedFragments) {
    // CoordGen❗✔️:             continue;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         if (mol->_atoms.size() < 2) {
    // CoordGen❗✔️:             continue;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:
    // CoordGen❗✔️:         float scoreY = 0.f, scoreX = 0.f;
    // CoordGen❗✔️:         maybeFlipPeptides(mol->getAtoms(), scoreX);
    // CoordGen❗✔️:         sketcherMinimizerPointF cent(0.f, 0.f);
    // CoordGen❗✔️:         for (sketcherMinimizerAtom* a : mol->_atoms)
    // CoordGen❗✔️:             cent += a->coordinates;
    // CoordGen❗✔️:         if (!mol->_atoms.empty()) {
    // CoordGen❗✔️:             cent /= mol->_atoms.size();
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:
    // CoordGen❗✔️:         for (sketcherMinimizerFragment* f : mol->_fragments) {
    // CoordGen❗✔️:             vector<sketcherMinimizerRing*> rings = f->getRings();
    // CoordGen❗✔️:             if (rings.size() == 2) {
    // CoordGen❗✔️:                 sketcherMinimizerRing* r1 = rings[0];
    // CoordGen❗✔️:                 sketcherMinimizerRing* r2 = rings[1];
    // CoordGen❗✔️:                 sketcherMinimizerPointF c1 = r1->findCenter();
    // CoordGen❗✔️:                 sketcherMinimizerPointF c2 = r2->findCenter();
    // CoordGen❗✔️:                 if (c1.x() - c2.x() > SKETCHER_EPSILON) {
    // CoordGen❗✔️:                     sketcherMinimizerPointF swapP = c2;
    // CoordGen❗✔️:                     c2 = c1;
    // CoordGen❗✔️:                     c1 = swapP;
    // CoordGen❗✔️:                     sketcherMinimizerRing* swapR;
    // CoordGen❗✔️:                     swapR = r2;
    // CoordGen❗✔️:                     r2 = r1;
    // CoordGen❗✔️:                     r1 = swapR;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:                 if (r2->isBenzene() && !r1->isBenzene()) {
    // CoordGen❗✔️:                     scoreX -= 20;
    // CoordGen❗✔️:                 } else if (r1->isBenzene() && !r2->isBenzene()) {
    // CoordGen❗✔️:                     scoreX += 20;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:
    // CoordGen❗✔️:             if (rings.size() > 3) {
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 sketcherMinimizerPointF center(0.f, 0.f);
    // CoordGen❗✔️:                 sketcherMinimizerPointF weightedCenter(0.f, 0.f);
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 size_t totalN = 0;
    // CoordGen❗✔️:                 int totalRings = 0;
    // CoordGen❗✔️:                 for (sketcherMinimizerRing* r : rings) {
    // CoordGen❗✔️:                     if (r->_atoms.size() < 4) {
    // CoordGen❗✔️:                         continue;
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:
    // CoordGen❗✔️:                     sketcherMinimizerPointF c = r->findCenter();
    // CoordGen❗✔️:                     center += c;
    // CoordGen❗✔️:                     weightedCenter += c * r->_atoms.size();
    // CoordGen❗✔️:                     totalN += r->_atoms.size();
    // CoordGen❗✔️:                     totalRings++;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:                 if (totalRings && totalN) {
    // CoordGen❗✔️:                     center /= totalRings;
    // CoordGen❗✔️:                     weightedCenter /= totalN;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:                 if (weightedCenter.y() - center.y() < -SKETCHER_EPSILON) {
    // CoordGen❗✔️:                     scoreY += 50.f;
    // CoordGen❗✔️:                 } else if (weightedCenter.y() - center.y() > SKETCHER_EPSILON) {
    // CoordGen❗✔️:                     scoreY -= 50.f;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 if (weightedCenter.x() - center.x() < -SKETCHER_EPSILON) {
    // CoordGen❗✔️:                     scoreX += 50.f;
    // CoordGen❗✔️:                 } else if (weightedCenter.x() - center.x() > SKETCHER_EPSILON) {
    // CoordGen❗✔️:                     scoreX -= 50.f;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:
    // CoordGen❗✔️:         float minx = 9999.f, miny = 9999.f, maxx = -9999.f, maxy = -9999.f;
    // CoordGen❗✔️:
    // CoordGen❗✔️:         for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen❗✔️:             float x = a->coordinates.x();
    // CoordGen❗✔️:             float y = a->coordinates.y();
    // CoordGen❗✔️:             if (x < minx) {
    // CoordGen❗✔️:                 minx = x;
    // CoordGen❗✔️:             } else if (x > maxx) {
    // CoordGen❗✔️:                 maxx = x;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:             if (y < miny) {
    // CoordGen❗✔️:                 miny = y;
    // CoordGen❗✔️:             } else if (y > maxy) {
    // CoordGen❗✔️:                 maxy = y;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:
    // CoordGen❗✔️:         float meanx = (maxx + minx) * 0.5f;
    // CoordGen❗✔️:         float meany = (maxy + miny) * 0.5f;
    // CoordGen❗✔️:
    // CoordGen❗✔️:         if (meanx - cent.x() > SKETCHER_EPSILON) {
    // CoordGen❗✔️:             scoreX -= 0.5f;
    // CoordGen❗✔️:         } else if (meanx - cent.x() < -SKETCHER_EPSILON) {
    // CoordGen❗✔️:             scoreX += 0.5f;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         if (meany - cent.y() > SKETCHER_EPSILON) {
    // CoordGen❗✔️:             scoreY += 0.5f;
    // CoordGen❗✔️:         } else if (meany - cent.y() < -SKETCHER_EPSILON) {
    // CoordGen❗✔️:             scoreY -= 0.5f;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:
    // CoordGen❗✔️:         for (sketcherMinimizerBond* b : mol->_bonds) {
    // CoordGen❗✔️:             if (b->bondOrder == 2) {
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 if (b->startAtom->neighbors.size() == 1 &&
    // CoordGen❗✔️:                     b->endAtom->neighbors.size() > 1) {
    // CoordGen❗✔️:
    // CoordGen❗✔️:                     float diff = b->startAtom->coordinates.y() -
    // CoordGen❗✔️:                                  b->endAtom->coordinates.y();
    // CoordGen❗✔️:                     if (diff > SKETCHER_EPSILON) {
    // CoordGen❗✔️:                         scoreY += 1;
    // CoordGen❗✔️:                     } else if (diff < -SKETCHER_EPSILON) {
    // CoordGen❗✔️:                         scoreY -= 1;
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:                 } else if (b->endAtom->neighbors.size() == 1 &&
    // CoordGen❗✔️:                            b->startAtom->neighbors.size() > 1) {
    // CoordGen❗✔️:
    // CoordGen❗✔️:                     float diff = b->endAtom->coordinates.y() -
    // CoordGen❗✔️:                                  b->startAtom->coordinates.y();
    // CoordGen❗✔️:                     if (diff > SKETCHER_EPSILON) {
    // CoordGen❗✔️:                         scoreY += 1;
    // CoordGen❗✔️:                     } else if (diff < -SKETCHER_EPSILON) {
    // CoordGen❗✔️:                         scoreY -= 1;
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:
    // CoordGen❗✔️:         if (0.f > scoreY) {
    // CoordGen❗✔️:             flipY = -1;
    // CoordGen❗✔️:             for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen❗✔️:                 a->coordinates.setY(-a->coordinates.y());
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         if (0.f > scoreX) {
    // CoordGen❗✔️:             flipX = -1;
    // CoordGen❗✔️:             for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen❗✔️:                 a->coordinates.setX(-a->coordinates.x());
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️: }
    // Behavior/cost: same source score order, sentinel bbox with else-if (not corrected), raw reflection and constrained/fixed skips; peptide set uses actual Atom address traversal; same linear scans.
    for &c in components {
        let m = &g.components[c.0];
        if m.has_fixed_fragments {
            continue;
        }
        if m.has_constrained_fragments {
            continue;
        }
        if m.atoms.len() < 2 {
            continue;
        }
        let mut score_y = 0.0_f32;
        let mut score_x = 0.0_f32;
        maybe_flip_peptides(g, &m.atoms, &mut score_x);
        let mut center = Point::new(0.0, 0.0);
        for &a in &m.atoms {
            center += g.atoms[a.0].coordinates;
        }
        if !m.atoms.is_empty() {
            center /= m.atoms.len() as f32;
        }
        for &f in &m.fragments {
            let rings = &g.fragments[f].rings;
            if rings.len() == 2 {
                let mut r1 = rings[0];
                let mut r2 = rings[1];
                let mut c1 = g.rings[r1].find_center(&g.atoms);
                let mut c2 = g.rings[r2].find_center(&g.atoms);
                if c1.x - c2.x > EPSILON {
                    std::mem::swap(&mut c1, &mut c2);
                    std::mem::swap(&mut r1, &mut r2);
                }
                if g.rings[r2].is_benzene(&g.atoms, &g.bonds)
                    && !g.rings[r1].is_benzene(&g.atoms, &g.bonds)
                {
                    score_x -= 20.0;
                } else if g.rings[r1].is_benzene(&g.atoms, &g.bonds)
                    && !g.rings[r2].is_benzene(&g.atoms, &g.bonds)
                {
                    score_x += 20.0;
                }
            }
            if rings.len() > 3 {
                let mut center = Point::new(0.0, 0.0);
                let mut weighted = Point::new(0.0, 0.0);
                let mut total_n = 0_usize;
                let mut total_rings = 0_i32;
                for &r in rings {
                    let ring = &g.rings[r];
                    if ring.atoms.len() < 4 {
                        continue;
                    }
                    let rc = ring.find_center(&g.atoms);
                    center += rc;
                    weighted += rc * ring.atoms.len() as f32;
                    total_n += ring.atoms.len();
                    total_rings += 1;
                }
                if total_rings != 0 && total_n != 0 {
                    center /= total_rings as f32;
                    weighted /= total_n as f32;
                }
                if weighted.y - center.y < -EPSILON {
                    score_y += 50.0;
                } else if weighted.y - center.y > EPSILON {
                    score_y -= 50.0;
                }
                if weighted.x - center.x < -EPSILON {
                    score_x += 50.0;
                } else if weighted.x - center.x > EPSILON {
                    score_x -= 50.0;
                }
            }
        }
        let (mut min_x, mut min_y, mut max_x, mut max_y) =
            (9999.0_f32, 9999.0_f32, -9999.0_f32, -9999.0_f32);
        for &a in &m.atoms {
            let p = g.atoms[a.0].coordinates;
            if p.x < min_x {
                min_x = p.x;
            } else if p.x > max_x {
                max_x = p.x;
            }
            if p.y < min_y {
                min_y = p.y;
            } else if p.y > max_y {
                max_y = p.y;
            }
        }
        let mean_x = (max_x + min_x) * 0.5_f32;
        let mean_y = (max_y + min_y) * 0.5_f32;
        if mean_x - center.x > EPSILON {
            score_x -= 0.5;
        } else if mean_x - center.x < -EPSILON {
            score_x += 0.5;
        }
        if mean_y - center.y > EPSILON {
            score_y += 0.5;
        } else if mean_y - center.y < -EPSILON {
            score_y -= 0.5;
        }
        for &b in &m.bonds {
            let bond = &g.bonds[b.0];
            if bond.order == 2 {
                let start = &g.atoms[bond.start.0];
                let end = &g.atoms[bond.end.0];
                if start.neighbors.len() == 1 && end.neighbors.len() > 1 {
                    let diff = start.coordinates.y - end.coordinates.y;
                    if diff > EPSILON {
                        score_y += 1.0;
                    } else if diff < -EPSILON {
                        score_y -= 1.0;
                    }
                } else if end.neighbors.len() == 1 && start.neighbors.len() > 1 {
                    let diff = end.coordinates.y - start.coordinates.y;
                    if diff > EPSILON {
                        score_y += 1.0;
                    } else if diff < -EPSILON {
                        score_y -= 1.0;
                    }
                }
            }
        }
        if 0.0 > score_y {
            for &a in &m.atoms {
                g.atoms[a.0].coordinates.y = -g.atoms[a.0].coordinates.y;
            }
        }
        if 0.0 > score_x {
            for &a in &m.atoms {
                g.atoms[a.0].coordinates.x = -g.atoms[a.0].coordinates.x;
            }
        }
        // Source flipX/flipY are only consumed by excluded debug output.
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rounded_zero_angle_maps_to_pi_and_merges_source_weights() {
        let mut angles = Vec::new();
        add_to_vector(1.0, 0.0, &mut angles);
        add_to_vector(2.0, 0.00001, &mut angles);
        add_to_vector(4.0, 1.0, &mut angles);
        assert_eq!(angles, vec![(4.0, 1.0), (3.0, std::f64::consts::PI as f32)]);
    }
    #[test]
    fn terminal_double_bond_reflection_keeps_raw_fractional_coordinates() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a: Vec<_> = (0..3).map(|_| g.add_atom(c)).collect();
        let b = g.add_bond(c, a[0], a[1]);
        g.bonds[b.0].order = 2;
        g.add_bond(c, a[1], a[2]);
        g.update_component(c);
        g.atoms[a[0].0].coordinates = Point::new(0.0, -1.2345);
        g.atoms[a[1].0].coordinates = Point::new(0.0, 0.0);
        g.atoms[a[2].0].coordinates = Point::new(1.0, 0.0);
        maybe_flip(&mut g, &[c]);
        assert_eq!(g.atoms[a[0].0].coordinates.y, 1.2345);
        assert_eq!(g.atoms[a[2].0].coordinates.x, -1.0);
    }
}
