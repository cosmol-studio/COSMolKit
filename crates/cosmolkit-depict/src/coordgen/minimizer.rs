//! Source minimizer helpers used by fragment construction.
use super::graph::{
    AtomIndex, AtomOrderKey, BondIndex, ComponentIndex, DofIndex, FragmentIndex, Graph, RingIndex,
    atom_order_key,
};
use super::interactions::{Interaction, InteractionArena, InteractionIndex};
use super::maths::{BOND_LENGTH, EPSILON, Point};

pub(super) fn has_valid_3d_coordinates(g: &Graph, atoms: &[AtomIndex]) -> bool {
    // CoordGen✔️✔️: bool CoordgenMinimizer::hasValid3DCoordinates(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerAtom*>& atoms)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* atom : atoms) {
    // CoordGen✔️✔️:         if (!atom->hasValid3DCoordinates()) {
    // CoordGen✔️✔️:             return false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return true;
    // CoordGen✔️✔️: }
    // Behavior/cost: same universal test including vacuous empty true; same atom traversal.
    for &a in atoms {
        if !g.atoms[a.0].has_valid_3d_coordinates() {
            return false;
        }
    }
    true
}

pub(super) fn fallback_on_3d_coordinates(g: &mut Graph, atoms: &[AtomIndex]) {
    // CoordGen✔️✔️: void CoordgenMinimizer::fallbackOn3DCoordinates(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerAtom*>& atoms)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     float scale = 35.f; // ratio between average bond length and 2d bond length
    // CoordGen✔️✔️:     /* TODO find best projection */
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* atom : atoms) {
    // CoordGen✔️✔️:         atom->setCoordinates(
    // CoordGen✔️✔️:             sketcherMinimizerPointF(atom->m_x3D * scale, -atom->m_y3D * scale));
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same fixed scale, negated y and rounded setters in order, linear work.
    let scale = 35.0_f32;
    for &a in atoms {
        let xyz = g.atoms[a.0].xyz;
        g.atoms[a.0].set_coordinates(Point::new(xyz[0] * scale, -xyz[1] * scale));
    }
}

pub(super) fn has_nan_coordinates(g: &Graph, atoms: &[AtomIndex]) -> bool {
    // CoordGen✔️✔️: bool CoordgenMinimizer::hasNaNCoordinates(
    // CoordGen✔️✔️:     const std::vector<sketcherMinimizerAtom*>& atoms)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : atoms) {
    // CoordGen✔️✔️:         if (std::isnan(a->coordinates.x()) || std::isnan(a->coordinates.y())) {
    // CoordGen✔️✔️:             return true;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return false;
    // CoordGen✔️✔️: }
    // Behavior/cost: same first NaN test; infinity is not treated as NaN, linear work.
    for &a in atoms {
        if g.atoms[a.0].coordinates.x.is_nan() || g.atoms[a.0].coordinates.y.is_nan() {
            return true;
        }
    }
    false
}

pub(super) fn maybe_minimize_rings(g: &mut Graph, rings: &[RingIndex]) {
    // CoordGen✔️✔️: void CoordgenMinimizer::maybeMinimizeRings(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerRing*>& rings)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     bool found = false;
    // CoordGen✔️✔️:     for (auto r : rings) {
    // CoordGen✔️✔️:         if (r->_atoms.size() == 5) {
    // CoordGen✔️✔️:             for (auto& _atom : r->_atoms) {
    // CoordGen✔️✔️:                 if (_atom->rings.size() > 2) {
    // CoordGen✔️✔️:                     found = true;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (r->isMacrocycle() && r->_atoms.size() % 2 != 0) {
    // CoordGen✔️✔️:             for (auto& _atom : r->_atoms) {
    // CoordGen✔️✔️:                 if (_atom->rings.size() > 2) {
    // CoordGen✔️✔️:                     found = true;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (!found) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     rings.at(0)->getAtoms().at(0)->molecule->requireMinimization();
    // CoordGen✔️✔️: }
    // Behavior/cost: same full scans and first input ring component write; empty vector returns without access.
    let mut found = false;
    for &r in rings {
        let ring = &g.rings[r];
        if ring.atoms.len() == 5 {
            for &a in &ring.atoms {
                if g.atoms[a.0].rings.len() > 2 {
                    found = true;
                }
            }
        }
        if ring.is_macrocycle() && ring.atoms.len() % 2 != 0 {
            for &a in &ring.atoms {
                if g.atoms[a.0].rings.len() > 2 {
                    found = true;
                }
            }
        }
    }
    if !found {
        return;
    }
    let a = g.rings[rings[0]].atoms[0];
    let c = g.atoms[a.0].component.expect("source ring component");
    g.components[c.0].require_minimization = true;
}

pub(super) fn avoid_internal_clashes(g: &mut Graph, fragment: FragmentIndex) {
    // CoordGen✔️✔️: void CoordgenMinimizer::avoidInternalClashes(
    // CoordGen✔️✔️:     sketcherMinimizerFragment* fragment)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     // avoid intraFragmentClashes
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> fragmentAtoms = fragment->getAtoms();
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : fragmentAtoms) {
    // CoordGen✔️✔️:         if (a->neighbors.size() != 1) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (a->needsCheckForClashes) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (a->fixed) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (!fragment->getDofsOfAtom(a).empty()) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* a2 : fragmentAtoms) {
    // CoordGen✔️✔️:             if (a == a2) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!fragment->getDofsOfAtom(a2).empty()) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (sketcherMinimizer::getBond(a, a2)) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             float dx = a2->coordinates.x() - a->coordinates.x();
    // CoordGen✔️✔️:             if (dx > bondLength * 0.5f) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (dx < -bondLength * 0.5f) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             float dy = a2->coordinates.y() - a->coordinates.y();
    // CoordGen✔️✔️:             if (dy > bondLength * 0.5f) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (dy < -bondLength * 0.5f) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             float squareD = dx * dx + dy * dy;
    // CoordGen✔️✔️:             if (squareD > bondLength * 0.5f * bondLength * 0.5f) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             sketcherMinimizerPointF vec =
    // CoordGen✔️✔️:                 a->coordinates - a->neighbors[0]->coordinates;
    // CoordGen✔️✔️:             vec *= 0.3f;
    // CoordGen✔️✔️:             a->coordinates -= vec;
    // CoordGen✔️✔️:             if (a2->neighbors.size() == 1) {
    // CoordGen✔️✔️:                 a2->coordinates += vec;
    // CoordGen✔️✔️:                 a2->coordinates.round();
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same ordered double loop and asymmetric raw writes/rounding; map missing entries inserted as source getDofsOfAtom does, quadratic cost retained.
    for i in 0..g.fragments[fragment].atoms.len() {
        let a = g.fragments[fragment].atoms[i];
        if g.atoms[a.0].neighbors.len() != 1 {
            continue;
        }
        if g.atoms[a.0].needs_clash_check {
            continue;
        }
        if g.atoms[a.0].fixed {
            continue;
        }
        if !g.fragments[fragment]
            .dofs_for_atom
            .entry(a)
            .or_default()
            .is_empty()
        {
            continue;
        }
        for j in 0..g.fragments[fragment].atoms.len() {
            let a2 = g.fragments[fragment].atoms[j];
            if a == a2 {
                continue;
            }
            if !g.fragments[fragment]
                .dofs_for_atom
                .entry(a2)
                .or_default()
                .is_empty()
            {
                continue;
            }
            if g.atoms[a.0].bond_to(a2).is_some() {
                continue;
            }
            let dx = g.atoms[a2.0].coordinates.x - g.atoms[a.0].coordinates.x;
            if dx > BOND_LENGTH * 0.5_f32 {
                continue;
            }
            if dx < -BOND_LENGTH * 0.5_f32 {
                continue;
            }
            let dy = g.atoms[a2.0].coordinates.y - g.atoms[a.0].coordinates.y;
            if dy > BOND_LENGTH * 0.5_f32 {
                continue;
            }
            if dy < -BOND_LENGTH * 0.5_f32 {
                continue;
            }
            let squared = dx * dx + dy * dy;
            if squared > BOND_LENGTH * 0.5_f32 * BOND_LENGTH * 0.5_f32 {
                continue;
            }
            let neighbor = g.atoms[a.0].neighbors[0];
            let mut v = g.atoms[a.0].coordinates - g.atoms[neighbor.0].coordinates;
            v *= 0.3_f32;
            g.atoms[a.0].coordinates -= v;
            if g.atoms[a2.0].neighbors.len() == 1 {
                g.atoms[a2.0].coordinates += v;
                g.atoms[a2.0].coordinates.round(2);
            }
        }
    }
}

pub(super) fn check_for_clashes(g: &mut Graph, a: AtomIndex) {
    // CoordGen✔️✔️: void CoordgenMinimizer::checkForClashes(sketcherMinimizerAtom* a)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (a->fixed) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     sketcherMinimizerPointF oldCoordinates = a->coordinates;
    // CoordGen✔️✔️:     vector<sketcherMinimizerPointF> coordsVect;
    // CoordGen✔️✔️:     coordsVect.push_back(oldCoordinates);
    // CoordGen✔️✔️:     coordsVect.push_back(oldCoordinates +
    // CoordGen✔️✔️:                          sketcherMinimizerPointF(bondLength * 0.25f, 0.f));
    // CoordGen✔️✔️:     coordsVect.push_back(oldCoordinates +
    // CoordGen✔️✔️:                          sketcherMinimizerPointF(-bondLength * 0.25f, 0.f));
    // CoordGen✔️✔️:     coordsVect.push_back(oldCoordinates +
    // CoordGen✔️✔️:                          sketcherMinimizerPointF(0.f, bondLength * 0.25f));
    // CoordGen✔️✔️:     coordsVect.push_back(oldCoordinates +
    // CoordGen✔️✔️:                          sketcherMinimizerPointF(0.f, -bondLength * 0.25f));
    // CoordGen✔️✔️:     coordsVect.push_back(oldCoordinates + sketcherMinimizerPointF(
    // CoordGen✔️✔️:                                               bondLength * 0.25f * 0.7071f,
    // CoordGen✔️✔️:                                               -bondLength * 0.25f * 0.7071f));
    // CoordGen✔️✔️:     coordsVect.push_back(oldCoordinates + sketcherMinimizerPointF(
    // CoordGen✔️✔️:                                               -bondLength * 0.25f * 0.7071f,
    // CoordGen✔️✔️:                                               -bondLength * 0.25f * 0.7071f));
    // CoordGen✔️✔️:     coordsVect.push_back(oldCoordinates +
    // CoordGen✔️✔️:                          sketcherMinimizerPointF(-bondLength * 0.25f * 0.7071f,
    // CoordGen✔️✔️:                                                  bondLength * 0.25f * 0.7071f));
    // CoordGen✔️✔️:     coordsVect.push_back(oldCoordinates +
    // CoordGen✔️✔️:                          sketcherMinimizerPointF(bondLength * 0.25f * 0.7071f,
    // CoordGen✔️✔️:                                                  bondLength * 0.25f * 0.7071f));
    // CoordGen✔️✔️:     float bestE = 999999.f;
    // CoordGen✔️✔️:     int bestI = 0;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < coordsVect.size(); i++) {
    // CoordGen✔️✔️:         a->coordinates = coordsVect[i];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         // solves intrafragment clashes by shifting the atomic coordinates up
    // CoordGen✔️✔️:         // down left right or diagonally
    // CoordGen✔️✔️:         sketcherMinimizerClashInteraction clashI(a, a, a);
    // CoordGen✔️✔️:         clashI.restV = 300;
    // CoordGen✔️✔️:         float clashE = 0;
    // CoordGen✔️✔️:         vector<sketcherMinimizerBond*> bonds = a->getFragment()->getBonds();
    // CoordGen✔️✔️:         for (sketcherMinimizerBond* b : bonds) {
    // CoordGen✔️✔️:             if (!b->startAtom->coordinatesSet) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!b->endAtom->coordinatesSet) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (b->startAtom == a) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (b->endAtom == a) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             clashI.atom1 = b->startAtom;
    // CoordGen✔️✔️:             clashI.atom2 = a;
    // CoordGen✔️✔️:             clashI.atom3 = b->endAtom;
    // CoordGen✔️✔️:             clashI.energy(clashE);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (sketcherMinimizerBond* b : a->bonds) {
    // CoordGen✔️✔️:             vector<sketcherMinimizerAtom*> atoms = a->getFragment()->getAtoms();
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* atom : atoms) {
    // CoordGen✔️✔️:                 if (atom == a) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (!b->startAtom->coordinatesSet) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (!b->endAtom->coordinatesSet) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (b->startAtom == atom) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (b->endAtom == atom) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 clashI.atom1 = b->startAtom;
    // CoordGen✔️✔️:                 clashI.atom2 = atom;
    // CoordGen✔️✔️:                 clashI.atom3 = b->endAtom;
    // CoordGen✔️✔️:                 clashI.energy(clashE);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         if (clashE < SKETCHER_EPSILON) {
    // CoordGen✔️✔️:             return;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (i == 0) {
    // CoordGen✔️✔️:             bestE = clashE;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (clashE < bestE) {
    // CoordGen✔️✔️:             bestE = clashE;
    // CoordGen✔️✔️:             bestI = i;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     a->setCoordinates(coordsVect[bestI]);
    // CoordGen✔️✔️: }
    // Behavior/cost: same nine candidate order, strict first tie, energy order and raw early return versus rounded final setter; exact source nested scans without dead copied vectors.
    if g.atoms[a.0].fixed {
        return;
    }
    let old = g.atoms[a.0].coordinates;
    let mut candidates = Vec::new();
    candidates.push(old);
    candidates.push(old + Point::new(BOND_LENGTH * 0.25_f32, 0.0));
    candidates.push(old + Point::new(-BOND_LENGTH * 0.25_f32, 0.0));
    candidates.push(old + Point::new(0.0, BOND_LENGTH * 0.25_f32));
    candidates.push(old + Point::new(0.0, -BOND_LENGTH * 0.25_f32));
    candidates.push(
        old + Point::new(
            BOND_LENGTH * 0.25_f32 * 0.7071_f32,
            -BOND_LENGTH * 0.25_f32 * 0.7071_f32,
        ),
    );
    candidates.push(
        old + Point::new(
            -BOND_LENGTH * 0.25_f32 * 0.7071_f32,
            -BOND_LENGTH * 0.25_f32 * 0.7071_f32,
        ),
    );
    candidates.push(
        old + Point::new(
            -BOND_LENGTH * 0.25_f32 * 0.7071_f32,
            BOND_LENGTH * 0.25_f32 * 0.7071_f32,
        ),
    );
    candidates.push(
        old + Point::new(
            BOND_LENGTH * 0.25_f32 * 0.7071_f32,
            BOND_LENGTH * 0.25_f32 * 0.7071_f32,
        ),
    );
    let mut best_e = 999999.0_f32;
    let mut best_i = 0;
    for i in 0..candidates.len() {
        g.atoms[a.0].coordinates = candidates[i];
        let mut clash = Interaction::clash(a, a, a);
        clash.rest = 300.0;
        let mut energy = 0.0_f32;
        let fragment = g.atoms[a.0].fragment.expect("source clash atom fragment");
        for &b in &g.fragments[fragment].bonds {
            let bond = &g.bonds[b.0];
            if !g.atoms[bond.start.0].coordinates_set {
                continue;
            }
            if !g.atoms[bond.end.0].coordinates_set {
                continue;
            }
            if bond.start == a {
                continue;
            }
            if bond.end == a {
                continue;
            }
            clash.atom1 = bond.start;
            clash.atom2 = a;
            if let super::interactions::Kind::Clash { atom3, .. } = &mut clash.kind {
                *atom3 = bond.end;
            }
            clash.energy(&g.atoms, &mut energy);
        }
        for &b in &g.atoms[a.0].bonds {
            let bond = &g.bonds[b.0];
            for &atom in &g.fragments[fragment].atoms {
                if atom == a {
                    continue;
                }
                if !g.atoms[bond.start.0].coordinates_set {
                    continue;
                }
                if !g.atoms[bond.end.0].coordinates_set {
                    continue;
                }
                if bond.start == atom {
                    continue;
                }
                if bond.end == atom {
                    continue;
                }
                clash.atom1 = bond.start;
                clash.atom2 = atom;
                if let super::interactions::Kind::Clash { atom3, .. } = &mut clash.kind {
                    *atom3 = bond.end;
                }
                clash.energy(&g.atoms, &mut energy);
            }
        }
        if energy < EPSILON {
            return;
        }
        if i == 0 {
            best_e = energy;
        }
        if energy < best_e {
            best_e = energy;
            best_i = i;
        }
    }
    g.atoms[a.0].set_coordinates(candidates[best_i]);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fixed_reference_precision_conversion_keeps_cvttss2si_boundaries() {
        for value in [f32::NAN, f32::INFINITY, f32::NEG_INFINITY, 2147483648.0_f32] {
            assert_eq!(Minimizer::fixed_reference_precision_cast(value), i32::MIN);
            assert_eq!(Minimizer::fixed_reference_precision_cast(value).max(1), 1);
        }
        assert_eq!(
            Minimizer::fixed_reference_precision_cast(2147483520.0),
            2147483520
        );
        assert_eq!(
            Minimizer::fixed_reference_precision_cast(-2147483648.0),
            i32::MIN
        );
        assert_eq!(Minimizer::fixed_reference_precision_cast(1.9), 1);
        assert_eq!(Minimizer::fixed_reference_precision_cast(-1.9), -1);
    }

    #[test]
    fn temporary_extra_allocated_before_clear_keeps_its_live_identity() {
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        g.add_bond(c, a, b);
        g.update_component(c);
        g.add_atom_to_fragment(f, a);
        g.add_atom_to_fragment(f, b);
        g.components[c.0].fragments.push(f);
        g.atoms[b.0].coordinates = Point::new(50.0, 0.0);
        let mut minimizer = Minimizer::new();
        minimizer.components.push(c);
        minimizer.atoms = vec![a, b];
        minimizer.push_interaction(Interaction::constraint(a, Point::new(0.0, 0.0)));
        let extra = minimizer.allocate_interaction(Interaction::stretch(a, b));
        assert!(minimizer.avoid_clashes_of_molecule(&mut g, c, &[extra]));
        assert_eq!(minimizer.interaction_arena[extra].rest, 50.0);
        assert!(minimizer.interactions.contains(&extra));
    }

    #[test]
    fn real_search_scores_rebuilt_parent_length_states_and_keeps_clash_argument() {
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let a = g.add_atom(c);
        g.add_atom_to_fragment(f, a);
        g.components[c.0].fragments.push(f);
        g.atoms[a.0].constrained = true;
        g.atoms[a.0].template_coordinates = Point::new(30.0, 0.0);
        g.store_fragment_coordinates(f);
        let length = g.fragments[f].dofs[1];
        let mut minimizer = Minimizer::new();
        minimizer.components.push(c);
        minimizer.add_constrained_interactions(&g, c);
        let mut clash = 450.0;
        assert!(!minimizer.flip_fragments(&mut g, c, &mut clash));
        assert_eq!(g.dofs[length].current, 1);
        assert_eq!(g.atoms[a.0].coordinates, Point::new(30.0, 0.0));
        assert_eq!(clash, 450.0);
        assert_eq!(minimizer.score_clashes(&mut g, c, true, true), 200.0);
    }

    #[test]
    fn solution_cache_uses_real_rebuild_then_actual_clash_score() {
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let a = g.add_atom(c);
        g.add_atom_to_fragment(f, a);
        g.components[c.0].fragments.push(f);
        g.atoms[a.0].constrained = true;
        g.atoms[a.0].template_coordinates = Point::new(10.0, 0.0);
        g.store_fragment_coordinates(f);
        let mut minimizer = Minimizer::new();
        minimizer.components.push(c);
        minimizer.add_constrained_interactions(&g, c);
        let mut solutions = super::super::fragment::DofSolutions::new(c, Vec::new());
        g.atoms[a.0].coordinates = Point::new(99.0, 0.0);
        assert_eq!(minimizer.score_solution(&mut g, &mut solutions), 50.0);
        assert_eq!(g.atoms[a.0].coordinates, Point::new(0.0, 0.0));
        g.atoms[a.0].coordinates = Point::new(99.0, 0.0);
        assert_eq!(minimizer.score_solution(&mut g, &mut solutions), 50.0);
        assert_eq!(g.atoms[a.0].coordinates, Point::new(99.0, 0.0));
    }

    #[test]
    fn crossing_score_retains_more_than_two_bonds_guard() {
        let mut g = Graph::default();
        let c = g.add_component();
        let points = [
            Point::new(-1.0, -1.0),
            Point::new(1.0, 1.0),
            Point::new(-1.0, 1.0),
            Point::new(1.0, -1.0),
            Point::new(10.0, 10.0),
            Point::new(20.0, 20.0),
        ];
        let atoms: Vec<_> = points
            .iter()
            .map(|&p| {
                let a = g.add_atom(c);
                g.atoms[a.0].coordinates = p;
                a
            })
            .collect();
        let b0 = g.add_bond(c, atoms[0], atoms[1]);
        let b1 = g.add_bond(c, atoms[2], atoms[3]);
        g.update_component(c);
        let m = Minimizer::new();
        assert!(bonds_clash(&g, b0, b1));
        assert_eq!(m.score_cross_bonds(&g, c, false), 0.0);
        g.add_bond(c, atoms[4], atoms[5]);
        g.update_component(c);
        assert_eq!(m.score_cross_bonds(&g, c, false), 1250.0);
        g.bonds[b0.0].crossing_penalty_multiplier = 2.0;
        assert_eq!(m.score_cross_bonds(&g, c, false), 2500.0);
    }

    #[test]
    fn forcefield_run_keeps_source_unassigned_minimum_sentinel() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        g.atoms[b.0].coordinates = Point::new(100.0, 0.0);
        let mut minimizer = Minimizer::new();
        minimizer.atoms = vec![a, b];
        minimizer.max_iterations = 1;
        minimizer.push_interaction(Interaction::stretch(a, b));
        minimizer.run(&mut g);
        assert_eq!(g.atoms[a.0].coordinates, Point::new(0.1, 0.0));
        assert_eq!(g.atoms[b.0].coordinates, Point::new(99.9, 0.0));
    }

    #[test]
    fn ordinary_forcefield_setup_uses_real_stretch_and_bend_owners() {
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let a: Vec<_> = (0..3).map(|_| g.add_atom(c)).collect();
        for &a in &a {
            g.add_atom_to_fragment(f, a);
        }
        g.add_bond(c, a[0], a[1]);
        g.add_bond(c, a[1], a[2]);
        g.update_component(c);
        g.atoms[a[0].0].coordinates = Point::new(0.0, 50.0);
        g.atoms[a[2].0].coordinates = Point::new(50.0, 0.0);
        let mut minimizer = Minimizer::new();
        minimizer.atoms = a;
        minimizer.components = vec![c];
        minimizer.even_angles = Some(false);
        minimizer.setup_interactions(&mut g, true);
        assert_eq!(minimizer.interactions.len(), 3);
        assert_eq!(minimizer.stretches.len(), 2);
        assert_eq!(minimizer.bends.len(), 1);
        let bend = &minimizer.interaction_arena[minimizer.bends[0]];
        assert_eq!(bend.rest, 120.0);
        assert!(minimizer.score_interactions(&mut g) > 0.0);
    }

    #[test]
    fn clash_setup_retains_source_ineffective_distance_two_continues() {
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let atoms: Vec<_> = (0..4).map(|_| g.add_atom(c)).collect();
        for &a in &atoms {
            g.add_atom_to_fragment(f, a);
        }
        for i in 0..3 {
            g.add_bond(c, atoms[i], atoms[i + 1]);
        }
        g.update_component(c);
        let mut minimizer = Minimizer::new();
        minimizer.add_clash_interactions(&mut g, c, true);
        assert_eq!(minimizer.intramolecular_clashes.len(), 2);
        assert_eq!(
            (
                minimizer.interaction_arena[minimizer.interactions[0]].atom1,
                minimizer.interaction_arena[minimizer.interactions[0]].atom2
            ),
            (atoms[2], atoms[0])
        );
        assert_eq!(
            (
                minimizer.interaction_arena[minimizer.interactions[1]].atom1,
                minimizer.interaction_arena[minimizer.interactions[1]].atom2
            ),
            (atoms[0], atoms[3])
        );
    }

    #[test]
    fn force_step_preserves_fixed_forces_and_resets_nan_displacement() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a: Vec<_> = (0..3).map(|_| g.add_atom(c)).collect();
        g.atoms[a[0].0].force = Point::new(100.0, 0.0);
        g.atoms[a[1].0].force = Point::new(100.0, 0.0);
        g.atoms[a[1].0].fixed = true;
        g.atoms[a[2].0].force = Point::new(f32::NAN, 1.0);
        assert!(apply_forces(&mut g, &a, 0.1));
        assert_eq!(g.atoms[a[0].0].coordinates, Point::new(0.1, 0.0));
        assert_eq!(g.atoms[a[0].0].force, Point::new(0.0, 0.0));
        assert_eq!(g.atoms[a[1].0].coordinates, Point::new(0.0, 0.0));
        assert_eq!(g.atoms[a[1].0].force, Point::new(100.0, 0.0));
        assert_eq!(g.atoms[a[2].0].coordinates, Point::new(0.0, 0.0));
        assert_eq!(g.atoms[a[2].0].force, Point::new(0.0, 0.0));
    }

    #[test]
    fn clash_free_first_candidate_keeps_raw_coordinates() {
        let mut g = Graph::default();
        let c = g.add_component();
        let f = g.add_fragment();
        let a = g.add_atom(c);
        g.add_atom_to_fragment(f, a);
        let raw = Point::new(0.123456, -0.543219);
        g.atoms[a.0].coordinates = raw;
        check_for_clashes(&mut g, a);
        assert_eq!(g.atoms[a.0].coordinates, raw);
    }
    #[test]
    fn fallback_uses_source_xy_scale_and_nan_boundary() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a = g.add_atom(c);
        g.atoms[a.0].xyz = [1.0, 2.0, 3.0];
        g.atoms[a.0].coordinates = Point::new(f32::NAN, 0.0);
        assert!(has_nan_coordinates(&g, &[a]));
        assert!(has_valid_3d_coordinates(&g, &[a]));
        fallback_on_3d_coordinates(&mut g, &[a]);
        assert_eq!(g.atoms[a.0].coordinates, Point::new(35.0, -70.0));
        g.atoms[a.0].coordinates.x = f32::INFINITY;
        assert!(!has_nan_coordinates(&g, &[a]));
    }
}

pub(super) fn apply_forces(g: &mut Graph, atoms: &[AtomIndex], max_displacement: f32) -> bool {
    // CoordGen✔️✔️: bool CoordgenMinimizer::applyForces(float maxd)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     float delta = 0.001f; // minimum squared displacement
    // CoordGen✔️✔️:     float distance = 0.f;
    // CoordGen✔️✔️:     for (auto atom : m_atoms) {
    // CoordGen✔️✔️:         if (atom->fixed) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerPointF displacement = atom->force * FORCE_MULTIPLIER;
    // CoordGen✔️✔️:         if (displacement.x() != displacement.x() ||
    // CoordGen✔️✔️:             displacement.y() != displacement.y()) {
    // CoordGen✔️✔️:             displacement = sketcherMinimizerPointF(0.f, 0.f);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float dsquare = displacement.x() * displacement.x() +
    // CoordGen✔️✔️:                         displacement.y() * displacement.y();
    // CoordGen✔️✔️:         if (dsquare < SKETCHER_EPSILON) {
    // CoordGen✔️✔️:             dsquare = SKETCHER_EPSILON;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (dsquare > maxd * maxd) {
    // CoordGen✔️✔️:             displacement *= maxd / sqrt(dsquare);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         atom->coordinates += displacement;
    // CoordGen✔️✔️:         distance += displacement.squareLength();
    // CoordGen✔️✔️:         atom->force = sketcherMinimizerPointF(0, 0);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return distance >= delta;
    // CoordGen✔️✔️: }
    // Behavior/cost: same fixed-atom skip preserving forces, NaN-only reset,
    // .cpp float sqrt for the cap and raw coordinate mutation; linear work.
    let delta = 0.001_f32;
    let mut distance = 0.0_f32;
    for &a in atoms {
        if g.atoms[a.0].fixed {
            continue;
        }
        let mut displacement = g.atoms[a.0].force * 0.3_f32;
        if displacement.x.is_nan() || displacement.y.is_nan() {
            displacement = Point::new(0.0, 0.0);
        }
        let mut squared = displacement.x * displacement.x + displacement.y * displacement.y;
        if squared < EPSILON {
            squared = EPSILON;
        }
        if squared > max_displacement * max_displacement {
            displacement *= max_displacement / squared.sqrt();
        }
        g.atoms[a.0].coordinates += displacement;
        distance += displacement.square_length();
        g.atoms[a.0].force = Point::new(0.0, 0.0);
    }
    distance >= delta
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct BendCandidateIndex(usize);

/// Local owner for force-field interactions; graph selections remain detached indices.
pub(super) struct Minimizer {
    pub atoms: Vec<AtomIndex>,
    pub bonds: Vec<BondIndex>,
    pub fragments: Vec<FragmentIndex>,
    pub components: Vec<ComponentIndex>,
    pub even_angles: Option<bool>,
    pub skip_minimization: bool,
    pub skip_flip_fragments: bool,
    pub skip_avoid_clashes: bool,
    pub score_residue_interactions: bool,
    pub precision: f32,
    max_iterations: u32,
    interaction_arena: InteractionArena,
    interactions: Vec<InteractionIndex>,
    extra_by_component: std::collections::BTreeMap<ComponentIndex, Vec<InteractionIndex>>,
    intramolecular_clashes: Vec<InteractionIndex>,
    extra_interactions: Vec<InteractionIndex>,
    stretches: Vec<InteractionIndex>,
    bends: Vec<InteractionIndex>,
}
impl Minimizer {
    pub fn new() -> Self {
        // CoordGen✔️✔️: CoordgenMinimizer::CoordgenMinimizer()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_maxIterations = 1000;
        // CoordGen✔️✔️:     skipMinimization = false;
        // CoordGen✔️✔️:     skipFlipFragments = false;
        // CoordGen✔️✔️:     skipAvoidClashes = false;
        // CoordGen✔️✔️:     m_scoreResidueInteractions = true;
        // CoordGen✔️✔️:     m_precision = 1.f;
        // CoordGen✔️✔️:     energy_list = {};
        // CoordGen✔️✔️:     all_coordinates = {};
        // CoordGen✔️✔️: }
        // Behavior/cost: source default vectors and flags; evenAngles remains explicitly unset until outer constructor writes it; debug-only history is omitted.
        Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
            fragments: Vec::new(),
            components: Vec::new(),
            even_angles: None,
            skip_minimization: false,
            skip_flip_fragments: false,
            skip_avoid_clashes: false,
            score_residue_interactions: true,
            precision: 1.0,
            max_iterations: 1000,
            interaction_arena: InteractionArena::default(),
            interactions: Vec::new(),
            extra_by_component: std::collections::BTreeMap::new(),
            intramolecular_clashes: Vec::new(),
            extra_interactions: Vec::new(),
            stretches: Vec::new(),
            bends: Vec::new(),
        }
    }
    pub fn clear_interactions(&mut self) {
        // CoordGen❗✔️: void CoordgenMinimizer::clearInteractions()
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     for (auto& _interaction : _interactions) {
        // CoordGen❗✔️:         delete _interaction;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     _interactions.clear();
        // CoordGen❗✔️:     _intramolecularClashInteractions.clear();
        // CoordGen❗✔️:     _extraInteractions.clear();
        // CoordGen❗✔️:     _stretchInteractions.clear();
        // CoordGen❗✔️:     _bendInteractions.clear();
        // CoordGen❗✔️: }
        // Behavior/cost: same registered deletion/subset clear order. Source extra-map refs are retained, including dangling refs after deletion; typed stale-slot behavior is explicitly unresolved for that lifecycle.
        for &i in &self.interactions {
            self.interaction_arena.remove(i);
        }
        self.interactions.clear();
        self.intramolecular_clashes.clear();
        self.extra_interactions.clear();
        self.stretches.clear();
        self.bends.clear();
    }
    pub fn add_stretch_interactions(&mut self, g: &Graph, c: ComponentIndex) {
        // CoordGen✔️✔️: void CoordgenMinimizer::addStretchInteractionsOfMolecule(
        // CoordGen✔️✔️:                                 sketcherMinimizerMolecule* molecule)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> bonds = molecule->getBonds();
        // CoordGen✔️✔️:     for (sketcherMinimizerBond* bo : bonds) {
        // CoordGen✔️✔️:         if (bo->isResidueInteraction()) {
        // CoordGen✔️✔️:             continue;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         sketcherMinimizerAtom* at1 = bo->startAtom;
        // CoordGen✔️✔️:         sketcherMinimizerAtom* at2 = bo->endAtom;
        // CoordGen✔️✔️:         auto* interaction = new sketcherMinimizerStretchInteraction(at1, at2);
        // CoordGen✔️✔️:         interaction->k *= 0.1f;
        // CoordGen✔️✔️:         interaction->restV = bondLength;
        // CoordGen✔️✔️:         if (at1->rigid && at2->rigid) {
        // CoordGen✔️✔️:             sketcherMinimizerPointF v = at2->coordinates - at1->coordinates;
        // CoordGen✔️✔️:             interaction->restV = v.length();
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         auto sharedRing = sketcherMinimizer::sameRing(at1, at2);
        // CoordGen✔️✔️:         if (sharedRing && !sharedRing->isMacrocycle()) {
        // CoordGen✔️✔️:             interaction->k *= 50;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         _interactions.push_back(interaction);
        // CoordGen✔️✔️:         _stretchInteractions.push_back(interaction);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same source bond order, rigid length and small-ring multiplier; no residues exist in this ordinary adapter graph, one allocation-equivalent append per bond.
        for &b in &g.components[c.0].bonds {
            let bond = &g.bonds[b.0];
            let a1 = bond.start;
            let a2 = bond.end;
            let mut interaction = Interaction::stretch(a1, a2);
            interaction.k *= 0.1_f32;
            interaction.rest = BOND_LENGTH;
            if g.atoms[a1.0].rigid && g.atoms[a2.0].rigid {
                interaction.rest = (g.atoms[a2.0].coordinates - g.atoms[a1.0].coordinates).length();
            }
            if let Some(r) = super::atom::share_a_ring(a1, a2, &g.atoms, &g.rings) {
                if !g.rings[r].is_macrocycle() {
                    interaction.k *= 50.0;
                }
            }
            let index = self.push_interaction(interaction);
            self.stretches.push(index);
        }
    }
    pub fn add_constrained_interactions(&mut self, g: &Graph, c: ComponentIndex) {
        // CoordGen✔️✔️: void CoordgenMinimizer::addConstrainedInteractionsOfMolecule(
        // CoordGen✔️✔️:     sketcherMinimizerMolecule* molecule)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto atom : molecule->getAtoms()) {
        // CoordGen✔️✔️:         if (atom->constrained) {
        // CoordGen✔️✔️:             auto interaction = new sketcherMinimizerConstraintInteraction(
        // CoordGen✔️✔️:                 atom, atom->templateCoordinates);
        // CoordGen✔️✔️:             _intramolecularClashInteractions.push_back(interaction);
        // CoordGen✔️✔️:             _interactions.push_back(interaction);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same constraints deliberately classified with intramolecular clash list; same atom order and append cost.
        for &a in &g.components[c.0].atoms {
            if g.atoms[a.0].constrained {
                let interaction = Interaction::constraint(a, g.atoms[a.0].template_coordinates);
                let index = self.push_interaction(interaction);
                self.intramolecular_clashes.push(index);
            }
        }
    }
    pub fn add_chiral_inversion_constraints(&mut self, g: &Graph, c: ComponentIndex) {
        // CoordGen✔️✔️: void CoordgenMinimizer::addChiralInversionConstraintsOfMolecule(
        // CoordGen✔️✔️:     sketcherMinimizerMolecule* molecule)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto ring : molecule->getRings()) {
        // CoordGen✔️✔️:         if (ring->isMacrocycle()) {
        // CoordGen✔️✔️:             vector<sketcherMinimizerAtom*> atoms =
        // CoordGen✔️✔️:                 CoordgenFragmentBuilder::orderRingAtoms(ring);
        // CoordGen✔️✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
        // CoordGen✔️✔️:                 int size = static_cast<int>(atoms.size());
        // CoordGen✔️✔️:                 int a1 = (i - 1 + size) % size;
        // CoordGen✔️✔️:                 int a11 = (i - 2 + size) % size;
        // CoordGen✔️✔️:                 int a2 = (i + 1) % size;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 sketcherMinimizerBond* bond =
        // CoordGen✔️✔️:                     sketcherMinimizer::getBond(atoms[a1], atoms[i]);
        // CoordGen✔️✔️:                 if (bond->isStereo()) {
        // CoordGen✔️✔️:                     bool cis = bond->markedAsCis(atoms[a11], atoms[a2]);
        // CoordGen✔️✔️:                     auto* ezint = new sketcherMinimizerEZConstrainInteraction(
        // CoordGen✔️✔️:                         atoms[a11], atoms[a1], atoms[i], atoms[a2], cis);
        // CoordGen✔️✔️:                     _interactions.push_back(ezint);
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same ordered macrocycle edges and markedAsCis call, source unsigned wrap reduces to these nonnegative modular indices for size>=9; same traversal.
        for &r in &g.components[c.0].rings {
            if g.rings[r].is_macrocycle() {
                let atoms = super::fragment_builder::order_ring(g, r);
                for i in 0..atoms.len() {
                    let previous = (i + atoms.len() - 1) % atoms.len();
                    let previous2 = (i + atoms.len() - 2) % atoms.len();
                    let next = (i + 1) % atoms.len();
                    let b = g.atoms[atoms[previous].0]
                        .bond_to(atoms[i])
                        .expect("source macrocycle edge");
                    if g.is_stereo(b) {
                        let cis = g.marked_as_cis(b, atoms[previous2], atoms[next]);
                        self.push_interaction(Interaction::ez(
                            atoms[previous2],
                            atoms[previous],
                            atoms[i],
                            atoms[next],
                            cis,
                        ));
                    }
                }
            }
        }
    }
    pub fn add_clash_interactions(
        &mut self,
        g: &mut Graph,
        c: ComponentIndex,
        intra_fragment: bool,
    ) {
        // CoordGen✔️✔️: void CoordgenMinimizer::addClashInteractionsOfMolecule(
        // CoordGen✔️✔️:     sketcherMinimizerMolecule* molecule, bool intrafragmentClashes)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> atoms = molecule->getAtoms();
        // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> bonds = molecule->getBonds();
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     if (atoms.size() > 1) {
        // CoordGen✔️✔️:         for (sketcherMinimizerAtom* atom : atoms) {
        // CoordGen✔️✔️:             if (atom->isResidue()) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             for (sketcherMinimizerBond* bond : bonds) {
        // CoordGen✔️✔️:                 if (bond->isResidueInteraction()) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 sketcherMinimizerAtom* at2 = atom;
        // CoordGen✔️✔️:                 sketcherMinimizerAtom* at1 = bond->startAtom;
        // CoordGen✔️✔️:                 sketcherMinimizerAtom* at3 = bond->endAtom;
        // CoordGen✔️✔️:                 if (at1 == at2 || at1 == at3 || at2 == at3) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (at1->fragment->getDofsOfAtom(at1).empty() &&
        // CoordGen✔️✔️:                     at2->fragment->getDofsOfAtom(at2).empty() &&
        // CoordGen✔️✔️:                     at3->fragment->getDofsOfAtom(at3).empty() &&
        // CoordGen✔️✔️:                     !intrafragmentClashes) {
        // CoordGen✔️✔️:                     if (at1->fragment == at2->fragment) {
        // CoordGen✔️✔️:                         continue;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                     if (at3->fragment == at2->fragment) {
        // CoordGen✔️✔️:                         continue;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (at2->fixed && at1->fixed && at3->fixed) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 if (at1->isNeighborOf(at2)) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 for (sketcherMinimizerAtom* n : at1->neighbors) {
        // CoordGen✔️✔️:                     if (n->isNeighborOf(at2)) {
        // CoordGen✔️✔️:                         continue;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (at3->isNeighborOf(at2)) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 for (sketcherMinimizerAtom* n : at3->neighbors) {
        // CoordGen✔️✔️:                     if (n->isNeighborOf(at2)) {
        // CoordGen✔️✔️:                         continue;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 if (!(at1->rigid && at2->rigid && at3->rigid)) {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                     //                }
        // CoordGen✔️✔️:                     auto* interaction =
        // CoordGen✔️✔️:                         new sketcherMinimizerClashInteraction(at1, at2, at3);
        // CoordGen✔️✔️:                     float restVK = 0.8f;
        // CoordGen✔️✔️:                     if (at2->atomicNumber == 6 && at2->charge == 0) {
        // CoordGen✔️✔️:                         restVK -= 0.1f;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                     if (at1->atomicNumber == 6 && at1->charge == 0 &&
        // CoordGen✔️✔️:                         at3->atomicNumber == 6 && at3->charge == 0) {
        // CoordGen✔️✔️:                         restVK -= 0.1f;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                     interaction->restV =
        // CoordGen✔️✔️:                         (bondLength * restVK) * (bondLength * restVK);
        // CoordGen✔️✔️:                     _intramolecularClashInteractions.push_back(interaction);
        // CoordGen✔️✔️:                     _interactions.push_back(interaction);
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // Behavior/cost: same atom/bond and short-circuit map order, including ineffectual inner continue loops; same O(A*B) traversal and source f32 rest arithmetic.
        if g.components[c.0].atoms.len() > 1 {
            for ai in 0..g.components[c.0].atoms.len() {
                let a2 = g.components[c.0].atoms[ai];
                for bi in 0..g.components[c.0].bonds.len() {
                    let b = g.components[c.0].bonds[bi];
                    let a1 = g.bonds[b.0].start;
                    let a3 = g.bonds[b.0].end;
                    if a1 == a2 || a1 == a3 || a2 == a3 {
                        continue;
                    }
                    let f1 = g.atoms[a1.0].fragment.expect("source bond start fragment");
                    let f2 = g.atoms[a2.0].fragment.expect("source atom fragment");
                    let f3 = g.atoms[a3.0].fragment.expect("source bond end fragment");
                    if g.fragments[f1]
                        .dofs_for_atom
                        .entry(a1)
                        .or_default()
                        .is_empty()
                        && g.fragments[f2]
                            .dofs_for_atom
                            .entry(a2)
                            .or_default()
                            .is_empty()
                        && g.fragments[f3]
                            .dofs_for_atom
                            .entry(a3)
                            .or_default()
                            .is_empty()
                        && !intra_fragment
                    {
                        if f1 == f2 {
                            continue;
                        }
                        if f3 == f2 {
                            continue;
                        }
                    }
                    if g.atoms[a2.0].fixed && g.atoms[a1.0].fixed && g.atoms[a3.0].fixed {
                        continue;
                    }
                    if g.atoms[a1.0].neighbors.contains(&a2) {
                        continue;
                    }
                    // Source inner continues only advance their inner loops;
                    // distance-two neighbors are not excluded by these loops.
                    for &n in &g.atoms[a1.0].neighbors {
                        if g.atoms[n.0].neighbors.contains(&a2) {
                            continue;
                        }
                    }
                    if g.atoms[a3.0].neighbors.contains(&a2) {
                        continue;
                    }
                    for &n in &g.atoms[a3.0].neighbors {
                        if g.atoms[n.0].neighbors.contains(&a2) {
                            continue;
                        }
                    }
                    if !(g.atoms[a1.0].rigid && g.atoms[a2.0].rigid && g.atoms[a3.0].rigid) {
                        let mut interaction = Interaction::clash(a1, a2, a3);
                        let mut rest_k = 0.8_f32;
                        if g.atoms[a2.0].atomic_number == 6 && g.atoms[a2.0].charge == 0 {
                            rest_k -= 0.1_f32;
                        }
                        if g.atoms[a1.0].atomic_number == 6
                            && g.atoms[a1.0].charge == 0
                            && g.atoms[a3.0].atomic_number == 6
                            && g.atoms[a3.0].charge == 0
                        {
                            rest_k -= 0.1_f32;
                        }
                        interaction.rest = (BOND_LENGTH * rest_k) * (BOND_LENGTH * rest_k);
                        let index = self.push_interaction(interaction);
                        self.intramolecular_clashes.push(index);
                    }
                }
            }
        }
    }
    pub fn score_interactions(&mut self, g: &mut Graph) -> f32 {
        // CoordGen✔️✔️: float CoordgenMinimizer::scoreInteractions()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     float totalEnergy = 0.f;
        // CoordGen✔️✔️:     for (auto interaction : _interactions) {
        // CoordGen✔️✔️:         interaction->score(totalEnergy);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return totalEnergy;
        // CoordGen✔️✔️: }
        // Behavior/cost: same interaction order, virtual target semantics and sequential f32 accumulation; linear cost.
        let mut energy = 0.0_f32;
        for &i in &self.interactions {
            self.interaction_arena[i].score(&mut g.atoms, &mut energy, false);
        }
        energy
    }
    pub fn precision(&self) -> f32 {
        // CoordGen✔️✔️: float CoordgenMinimizer::getPrecision() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return m_precision;
        // CoordGen✔️✔️: }
        // Behavior/cost: same scalar read, constant cost.
        self.precision
    }
    pub fn set_precision(&mut self, precision: f32) {
        // CoordGen✔️✔️: void CoordgenMinimizer::setPrecision(float f)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     m_precision = f;
        // CoordGen✔️✔️: }
        // Behavior/cost: same unchecked scalar store, constant cost.
        self.precision = precision;
    }
}

impl Minimizer {
    pub fn add_bend_interactions(&mut self, g: &Graph, c: ComponentIndex) {
        // CoordGen✔️✔️: void CoordgenMinimizer::addBendInteractionsOfMolecule(
        // CoordGen✔️✔️:     sketcherMinimizerMolecule* molecule)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> atoms = molecule->getAtoms();
        // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> bonds = molecule->getBonds();
        // CoordGen✔️✔️:     for (sketcherMinimizerAtom* at : atoms) {
        // CoordGen✔️✔️:         vector<sketcherMinimizerBendInteraction*> interactions;
        // CoordGen✔️✔️:         vector<sketcherMinimizerBendInteraction*> ringInteractions;
        // CoordGen✔️✔️:         vector<sketcherMinimizerBendInteraction*> nonRingInteractions;
        // CoordGen✔️✔️:         int nbonds = static_cast<int>(at->neighbors.size());
        // CoordGen✔️✔️:         bool invertedMacrocycleBond = false;
        // CoordGen✔️✔️:         if (nbonds > 1) {
        // CoordGen✔️✔️:             // order bonds so that they appear in clockwise order.
        // CoordGen✔️✔️:             vector<sketcherMinimizerAtom*> orderedNeighs =
        // CoordGen❗✔️:                 at->clockwiseOrderedNeighbors();
        // CoordGen✔️✔️:             float angle = 120.f;
        // CoordGen✔️✔️:             if (nbonds == 2) {
        // CoordGen✔️✔️:                 if (at->bonds[0]->bondOrder + at->bonds[1]->bondOrder > 3) {
        // CoordGen✔️✔️:                     angle = 180.f;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (nbonds > 2) {
        // CoordGen✔️✔️:                 angle = 360.f / nbonds;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             for (int i = 0; i < nbonds; i++) {
        // CoordGen✔️✔️:                 int j = (i - 1 + nbonds) % nbonds;
        // CoordGen✔️✔️:                 if (nbonds == 2 && i == 1) {
        // CoordGen✔️✔️:                     continue; // first and last interaction are the same if
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 // there is just one interaction
        // CoordGen✔️✔️:                 sketcherMinimizerAtom* at1 = orderedNeighs[i];
        // CoordGen✔️✔️:                 sketcherMinimizerAtom* at2 = at;
        // CoordGen✔️✔️:                 sketcherMinimizerAtom* at3 = orderedNeighs[j];
        // CoordGen✔️✔️:                 auto* interaction =
        // CoordGen✔️✔️:                     new sketcherMinimizerBendInteraction(at1, at2, at3);
        // CoordGen✔️✔️:                 interactions.push_back(interaction);
        // CoordGen✔️✔️:                 interaction->restV = angle;
        // CoordGen✔️✔️:                 sketcherMinimizerRing* r = sketcherMinimizer::sameRing(
        // CoordGen✔️✔️:                     at, orderedNeighs[i], orderedNeighs[j]);
        // CoordGen✔️✔️:                 if (r) {
        // CoordGen✔️✔️:                     if (!r->isMacrocycle()) {
        // CoordGen✔️✔️:                         int extraAtoms = 0;
        // CoordGen✔️✔️:                         /* if the rings are to be drawn as fused, they will
        // CoordGen✔️✔️:                          * result in a bigger ring */
        // CoordGen✔️✔️:                         for (unsigned int i = 0; i < r->fusedWith.size(); i++) {
        // CoordGen✔️✔️:                             if (r->fusedWith[i]->isMacrocycle()) {
        // CoordGen✔️✔️:                                 continue;
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                             if (r->fusionAtoms[i].size() > 2) {
        // CoordGen✔️✔️:                                 extraAtoms += static_cast<int>(
        // CoordGen✔️✔️:                                     r->fusedWith[i]->_atoms.size() -
        // CoordGen✔️✔️:                                     r->fusionAtoms[i].size());
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                         interaction->isRing = true;
        // CoordGen✔️✔️:                         interaction->k *= 100;
        // CoordGen✔️✔️:                         interaction->restV = static_cast<float>(
        // CoordGen✔️✔️:                             180. - (360. / (r->size() + extraAtoms)));
        // CoordGen✔️✔️:                         ringInteractions.push_back(interaction);
        // CoordGen✔️✔️:                     } else {
        // CoordGen✔️✔️:                         if (nbonds == 3) {
        // CoordGen✔️✔️:                             sketcherMinimizerAtom* otherAtom = nullptr;
        // CoordGen✔️✔️:                             for (auto atom : orderedNeighs) {
        // CoordGen✔️✔️:                                 if (atom != at1 && atom != at3) {
        // CoordGen✔️✔️:                                     otherAtom = atom;
        // CoordGen✔️✔️:                                     break;
        // CoordGen✔️✔️:                                 }
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                             if (otherAtom) {
        // CoordGen✔️✔️:                                 if (sketcherMinimizerMaths::sameSide(
        // CoordGen✔️✔️:                                         at3->coordinates,
        // CoordGen✔️✔️:                                         otherAtom->coordinates,
        // CoordGen✔️✔️:                                         at1->coordinates, at2->coordinates)) {
        // CoordGen✔️✔️:                                     invertedMacrocycleBond = true;
        // CoordGen✔️✔️:                                 }
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                         bool fusedToRing = false;
        // CoordGen✔️✔️:                         if (orderedNeighs.size() > 2) {
        // CoordGen✔️✔️:                             fusedToRing = true;
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                         for (auto atom : orderedNeighs) {
        // CoordGen✔️✔️:                             if (!sketcherMinimizer::sameRing(at, atom)) {
        // CoordGen✔️✔️:                                 fusedToRing = false;
        // CoordGen✔️✔️:                                 break;
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                         if (fusedToRing || invertedMacrocycleBond) {
        // CoordGen✔️✔️:                             ringInteractions.push_back(interaction);
        // CoordGen✔️✔️:                         } else {
        // CoordGen✔️✔️:                             /* macrocycles are treated as non rings */
        // CoordGen✔️✔️:                             nonRingInteractions.push_back(interaction);
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 } else {
        // CoordGen✔️✔️:                     nonRingInteractions.push_back(interaction);
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (interaction->atom1->rigid && interaction->atom2->rigid &&
        // CoordGen✔️✔️:                     interaction->atom3->rigid) {
        // CoordGen✔️✔️:                     interaction->restV = sketcherMinimizerMaths::unsignedAngle(
        // CoordGen✔️✔️:                         interaction->atom1->coordinates,
        // CoordGen✔️✔️:                         interaction->atom2->coordinates,
        // CoordGen✔️✔️:                         interaction->atom3->coordinates);
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (ringInteractions.size() != 1 || nonRingInteractions.size() != 2) {
        // CoordGen✔️✔️:             invertedMacrocycleBond = false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (!ringInteractions.empty()) { // subtract all the ring angles from 360
        // CoordGen✔️✔️:                                        // and divide the remaining equally
        // CoordGen✔️✔️:                                        // between the other interactions
        // CoordGen✔️✔️:             float totalAngleInRings = 0;
        // CoordGen✔️✔️:             for (sketcherMinimizerBendInteraction* i : ringInteractions) {
        // CoordGen✔️✔️:                 totalAngleInRings += i->restV;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (invertedMacrocycleBond) {
        // CoordGen✔️✔️:                 totalAngleInRings = 360 - totalAngleInRings;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             for (sketcherMinimizerBendInteraction* i : nonRingInteractions) {
        // CoordGen✔️✔️:                 i->restV =
        // CoordGen✔️✔️:                     (360 - totalAngleInRings) / nonRingInteractions.size();
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         } else { // do nothing if 1 or 3 interactions (defaults to 120 degrees)
        // CoordGen✔️✔️:                  // if 4 or more set angles accordingly
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             if (nonRingInteractions.size() == 4) {
        // CoordGen✔️✔️:                 if (at->crossLayout || m_evenAngles) {
        // CoordGen✔️✔️:                     nonRingInteractions[0]->restV = 90;
        // CoordGen✔️✔️:                     nonRingInteractions[1]->restV = 90;
        // CoordGen✔️✔️:                     nonRingInteractions[2]->restV = 90;
        // CoordGen✔️✔️:                     nonRingInteractions[3]->restV = 90;
        // CoordGen✔️✔️:                 } else {
        // CoordGen✔️✔️:                     int indexOfBiggestAngle = 0;
        // CoordGen✔️✔️:                     float biggestAngle = 0;
        // CoordGen✔️✔️:                     int counter = 0;
        // CoordGen✔️✔️:                     for (auto interaction : nonRingInteractions) {
        // CoordGen✔️✔️:                         float angle = sketcherMinimizerMaths::unsignedAngle(
        // CoordGen✔️✔️:                             interaction->atom1->coordinates,
        // CoordGen✔️✔️:                             interaction->atom2->coordinates,
        // CoordGen✔️✔️:                             interaction->atom3->coordinates);
        // CoordGen✔️✔️:                         if (angle > biggestAngle) {
        // CoordGen✔️✔️:                             biggestAngle = angle;
        // CoordGen✔️✔️:                             indexOfBiggestAngle = counter;
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                         counter++;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                     nonRingInteractions[indexOfBiggestAngle]->restV = 120;
        // CoordGen✔️✔️:                     nonRingInteractions[(indexOfBiggestAngle + 1) % 4]->restV =
        // CoordGen✔️✔️:                         90;
        // CoordGen✔️✔️:                     nonRingInteractions[(indexOfBiggestAngle + 2) % 4]->restV =
        // CoordGen✔️✔️:                         60;
        // CoordGen✔️✔️:                     nonRingInteractions[(indexOfBiggestAngle + 3) % 4]->restV =
        // CoordGen✔️✔️:                         90;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             } else if (nonRingInteractions.size() > 4) {
        // CoordGen✔️✔️:                 for (sketcherMinimizerBendInteraction* i :
        // CoordGen✔️✔️:                      nonRingInteractions) {
        // CoordGen✔️✔️:                     i->restV =
        // CoordGen✔️✔️:                         static_cast<float>(360. / nonRingInteractions.size());
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         for (auto interaction : interactions) {
        // CoordGen✔️✔️:             if (!(interaction->atom1->fixed && interaction->atom2->fixed &&
        // CoordGen✔️✔️:                   interaction->atom3->fixed)) {
        // CoordGen✔️✔️:                 _interactions.push_back(interaction);
        // CoordGen✔️✔️:                 _bendInteractions.push_back(interaction);
        // CoordGen✔️✔️:             } else {
        // CoordGen✔️✔️:                 delete interaction;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: source per-atom interaction order, sticky inversion
        // flag and rest-angle redistribution retained; same local lists and
        // bounded neighbor/ring scans. Clockwise ties now compare actual stable Atom addresses.
        for &at in &g.components[c.0].atoms {
            let mut interactions: Vec<Interaction> = Vec::new();
            let mut ring_interactions = Vec::new();
            let mut non_ring_interactions = Vec::new();
            let n = g.atoms[at.0].neighbors.len();
            let mut inverted = false;
            if n > 1 {
                let ordered = super::atom::clockwise_ordered_neighbors(at, &g.atoms);
                let mut angle = 120.0_f32;
                if n == 2
                    && g.bonds[g.atoms[at.0].bonds[0].0].order
                        + g.bonds[g.atoms[at.0].bonds[1].0].order
                        > 3
                {
                    angle = 180.0;
                }
                if n > 2 {
                    angle = 360.0_f32 / n as f32;
                }
                for i in 0..n {
                    let j = (i + n - 1) % n;
                    if n == 2 && i == 1 {
                        continue;
                    }
                    let at1 = ordered[i];
                    let at3 = ordered[j];
                    let mut interaction = Interaction::bend(at1, at, at3);
                    interaction.rest = angle;
                    let index = BendCandidateIndex(interactions.len());
                    if let Some(r) = super::atom::same_ring_three(at, at1, at3, &g.atoms, &g.rings)
                    {
                        let ring = &g.rings[r];
                        if !ring.is_macrocycle() {
                            let mut extra = 0_i32;
                            for i in 0..ring.fused_with.len() {
                                let fused = ring.fused_with[i];
                                if g.rings[fused].is_macrocycle() {
                                    continue;
                                }
                                if ring.fusion_atoms[i].len() > 2 {
                                    extra += (g.rings[fused].atoms.len()
                                        - ring.fusion_atoms[i].len())
                                        as i32;
                                }
                            }
                            if let super::interactions::Kind::Bend { is_ring, .. } =
                                &mut interaction.kind
                            {
                                *is_ring = true;
                            }
                            interaction.k *= 100.0;
                            interaction.rest =
                                (180.0 - 360.0 / (ring.atoms.len() + extra as usize) as f64) as f32;
                            ring_interactions.push(index);
                        } else {
                            if n == 3 {
                                let other = ordered.iter().copied().find(|&a| a != at1 && a != at3);
                                if let Some(other) = other {
                                    if super::maths::same_side(
                                        g.atoms[at3.0].coordinates,
                                        g.atoms[other.0].coordinates,
                                        g.atoms[at1.0].coordinates,
                                        g.atoms[at.0].coordinates,
                                    ) {
                                        inverted = true;
                                    }
                                }
                            }
                            let mut fused_to_ring = ordered.len() > 2;
                            for &a in &ordered {
                                if super::atom::share_a_ring(at, a, &g.atoms, &g.rings).is_none() {
                                    fused_to_ring = false;
                                    break;
                                }
                            }
                            if fused_to_ring || inverted {
                                ring_interactions.push(index);
                            } else {
                                non_ring_interactions.push(index);
                            }
                        }
                    } else {
                        non_ring_interactions.push(index);
                    }
                    if g.atoms[at1.0].rigid && g.atoms[at.0].rigid && g.atoms[at3.0].rigid {
                        interaction.rest = super::maths::unsigned_angle(
                            g.atoms[at1.0].coordinates,
                            g.atoms[at.0].coordinates,
                            g.atoms[at3.0].coordinates,
                        );
                    }
                    interactions.push(interaction);
                }
            }
            if ring_interactions.len() != 1 || non_ring_interactions.len() != 2 {
                inverted = false;
            }
            if !ring_interactions.is_empty() {
                let mut total = 0.0_f32;
                for &i in &ring_interactions {
                    total += interactions[i.0].rest;
                }
                if inverted {
                    total = 360.0 - total;
                }
                for &i in &non_ring_interactions {
                    interactions[i.0].rest = (360.0 - total) / non_ring_interactions.len() as f32;
                }
            } else if non_ring_interactions.len() == 4 {
                if g.atoms[at.0].cross_layout
                    || self
                        .even_angles
                        .expect("source outer setEvenAngles initialization")
                {
                    for &i in &non_ring_interactions {
                        interactions[i.0].rest = 90.0;
                    }
                } else {
                    let mut biggest_index = 0;
                    let mut biggest = 0.0_f32;
                    for (counter, &i) in non_ring_interactions.iter().enumerate() {
                        let interaction = &interactions[i.0];
                        let super::interactions::Kind::Bend { atom3, .. } = interaction.kind else {
                            unreachable!("source bend list")
                        };
                        let angle = super::maths::unsigned_angle(
                            g.atoms[interaction.atom1.0].coordinates,
                            g.atoms[interaction.atom2.0].coordinates,
                            g.atoms[atom3.0].coordinates,
                        );
                        if angle > biggest {
                            biggest = angle;
                            biggest_index = counter;
                        }
                    }
                    interactions[non_ring_interactions[biggest_index].0].rest = 120.0;
                    interactions[non_ring_interactions[(biggest_index + 1) % 4].0].rest = 90.0;
                    interactions[non_ring_interactions[(biggest_index + 2) % 4].0].rest = 60.0;
                    interactions[non_ring_interactions[(biggest_index + 3) % 4].0].rest = 90.0;
                }
            } else if non_ring_interactions.len() > 4 {
                for &i in &non_ring_interactions {
                    interactions[i.0].rest = (360.0 / non_ring_interactions.len() as f64) as f32;
                }
            }
            for interaction in interactions {
                let super::interactions::Kind::Bend { atom3, .. } = interaction.kind else {
                    unreachable!("source bend list")
                };
                if !(g.atoms[interaction.atom1.0].fixed
                    && g.atoms[interaction.atom2.0].fixed
                    && g.atoms[atom3.0].fixed)
                {
                    let index = self.push_interaction(interaction);
                    self.bends.push(index);
                }
            }
        }
    }
}

impl Minimizer {
    pub fn add_interactions(&mut self, g: &mut Graph, c: ComponentIndex, intra_fragment: bool) {
        // CoordGen✔️✔️: void CoordgenMinimizer::addInteractionsOfMolecule(
        // CoordGen✔️✔️:                                                   sketcherMinimizerMolecule* molecule, bool intrafragmentClashes)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     addClashInteractionsOfMolecule(molecule, intrafragmentClashes);
        // CoordGen✔️✔️:     addStretchInteractionsOfMolecule(molecule);
        // CoordGen✔️✔️:     addBendInteractionsOfMolecule(molecule);
        // CoordGen✔️✔️:     addChiralInversionConstraintsOfMolecule(molecule);
        // CoordGen✔️✔️: }
        // Behavior/cost: same helper order and actual complete owners, no added constraint or peptide call; clockwise ties use actual Atom addresses.
        self.add_clash_interactions(g, c, intra_fragment);
        self.add_stretch_interactions(g, c);
        self.add_bend_interactions(g, c);
        self.add_chiral_inversion_constraints(g, c);
    }
    pub fn setup_interactions(&mut self, g: &mut Graph, intra_fragment: bool) {
        // CoordGen✔️✔️: void CoordgenMinimizer::setupInteractions(bool intrafragmentClashes)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     clearInteractions();
        // CoordGen✔️✔️:     for (sketcherMinimizerMolecule* molecule : m_molecules) {
        // CoordGen✔️✔️:         addInteractionsOfMolecule(molecule, intrafragmentClashes);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same clear and component order, no collection copy.
        self.clear_interactions();
        for i in 0..self.components.len() {
            let c = self.components[i];
            self.add_interactions(g, c, intra_fragment);
        }
    }
    pub fn run(&mut self, g: &mut Graph) {
        // CoordGen✔️✔️: void CoordgenMinimizer::run()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (skipMinimization) {
        // CoordGen✔️✔️:         return;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (_interactions.empty()) {
        // CoordGen✔️✔️:         setupInteractions();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️: #ifdef DEBUG_MINIMIZATION_COORDINATES
        // CoordGen✔️✔️:     // to seperate energy and DOF minimization
        // CoordGen✔️✔️:     energy_list.push_back(-1.f);
        // CoordGen✔️✔️:     all_coordinates.push_back({sketcherMinimizerPointF(0,0)});
        // CoordGen✔️✔️: #endif
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     std::vector<float> local_energy_list(m_maxIterations);
        // CoordGen✔️✔️:     std::vector<sketcherMinimizerPointF> lowest_energy_coords(m_atoms.size());
        // CoordGen✔️✔️:     float min_energy = std::numeric_limits<float>::max();
        // CoordGen✔️✔️:     for (unsigned int iterations = 0; iterations < m_maxIterations; ++iterations) {
        // CoordGen✔️✔️:         local_energy_list[iterations] = scoreInteractions();
        // CoordGen✔️✔️:         // track coordinates with lowest energy
        // CoordGen✔️✔️:         if (local_energy_list[iterations] < min_energy) {
        // CoordGen✔️✔️:             for (size_t i = 0; i < m_atoms.size(); ++i) {
        // CoordGen✔️✔️:                 lowest_energy_coords[i] = m_atoms[i]->coordinates;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️: #ifdef DEBUG_MINIMIZATION_COORDINATES
        // CoordGen✔️✔️:         // store data from this minimization step to be written to a file later
        // CoordGen✔️✔️:         energy_list.push_back(local_energy_list[iterations]);
        // CoordGen✔️✔️:         std::vector<sketcherMinimizerPointF> these_coordinates;
        // CoordGen✔️✔️:         for (auto atom : m_atoms) {
        // CoordGen✔️✔️:             these_coordinates.push_back(atom->coordinates);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         all_coordinates.push_back(these_coordinates);
        // CoordGen✔️✔️: #endif
        // CoordGen✔️✔️:         if (!applyForces(0.1f)) {
        // CoordGen✔️✔️:             break;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (iterations < 2 * ITERATION_HISTORY_SIZE) {
        // CoordGen✔️✔️:             continue;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (local_energy_list[iterations - ITERATION_HISTORY_SIZE] - local_energy_list[iterations] < MAX_NET_ENERGY_CHANGE) {
        // CoordGen✔️✔️:             break;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     // set coordinates back to lowest energy state
        // CoordGen✔️✔️:     if (min_energy < std::numeric_limits<float>::max()) {
        // CoordGen✔️✔️:         for (size_t i = 0; i < m_atoms.size(); ++i) {
        // CoordGen✔️✔️:             m_atoms[i]->coordinates = lowest_energy_coords[i];
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same max1000 loop, source unmodified minimum sentinel, score/apply order, history threshold and raw writes; same two local buffers. DEBUG_MINIMIZATION_COORDINATES is absent from reference build.
        if self.skip_minimization {
            return;
        }
        if self.interactions.is_empty() {
            self.setup_interactions(g, false);
        }
        let mut local_energy = vec![0.0_f32; self.max_iterations as usize];
        let mut lowest_coordinates = vec![Point::new(0.0, 0.0); self.atoms.len()];
        let min_energy = f32::MAX;
        for iteration in 0..self.max_iterations as usize {
            local_energy[iteration] = self.score_interactions(g);
            if local_energy[iteration] < min_energy {
                for i in 0..self.atoms.len() {
                    lowest_coordinates[i] = g.atoms[self.atoms[i].0].coordinates;
                }
            }
            if !apply_forces(g, &self.atoms, 0.1_f32) {
                break;
            }
            if iteration < 2 * 100 {
                continue;
            }
            if local_energy[iteration - 100] - local_energy[iteration] < 20.0 {
                break;
            }
        }
        // Upstream never assigns min_energy. Keep its actual condition and
        // resulting lack of rollback; do not repair the apparent intent.
        if min_energy < f32::MAX {
            for i in 0..self.atoms.len() {
                g.atoms[self.atoms[i].0].coordinates = lowest_coordinates[i];
            }
        }
    }
    pub fn minimize_molecule(&mut self, g: &mut Graph, c: ComponentIndex) {
        // CoordGen✔️✔️: void CoordgenMinimizer::minimizeMolecule(sketcherMinimizerMolecule* molecule)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     std::map<sketcherMinimizerAtom*, sketcherMinimizerPointF>
        // CoordGen✔️✔️:         previousCoordinates;
        // CoordGen✔️✔️:     for (auto atom : molecule->getAtoms()) {
        // CoordGen✔️✔️:         previousCoordinates[atom] = atom->getCoordinates();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     clearInteractions();
        // CoordGen✔️✔️:     addInteractionsOfMolecule(molecule, true);
        // CoordGen✔️✔️:     run();
        // CoordGen✔️✔️:     for (auto bond : molecule->getBonds()) {
        // CoordGen✔️✔️:         if (!bond->checkStereoChemistry()) {
        // CoordGen✔️✔️:             for (auto atom : molecule->getAtoms()) {
        // CoordGen✔️✔️:                 atom->setCoordinates(previousCoordinates[atom]);
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             break;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same source coordinate snapshot, full run and first bad-stereo rollback via rounded setters; map order not traversed, O(A log A) snapshot as source.
        let mut previous = std::collections::BTreeMap::new();
        for &a in &g.components[c.0].atoms {
            previous.insert(a, g.atoms[a.0].coordinates);
        }
        self.clear_interactions();
        self.add_interactions(g, c, true);
        self.run(g);
        for &b in &g.components[c.0].bonds {
            if !g.check_stereochemistry(b) {
                for &a in &g.components[c.0].atoms {
                    g.atoms[a.0].set_coordinates(previous[&a]);
                }
                break;
            }
        }
    }
    pub fn minimize_all(&mut self, g: &mut Graph) {
        // CoordGen✔️✔️: void CoordgenMinimizer::minimizeAll()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     setupInteractions(true);
        // CoordGen✔️✔️:     run();
        // CoordGen✔️✔️: }
        // Behavior/cost: same setup true then actual run, inherited source behavior and costs.
        self.setup_interactions(g, true);
        self.run(g);
    }
}

pub(super) fn cheto_cs(g: &Graph, atoms: &[AtomIndex]) -> std::collections::BTreeSet<AtomOrderKey> {
    // CoordGen❗✔️: /* return a set of all carbons part of a carbonyl group, i.e. doubly bonded to
    // CoordGen❗✔️:  * an oxygen. */
    // CoordGen❗✔️: std::set<sketcherMinimizerAtom*> CoordgenMinimizer::getChetoCs(
    // CoordGen❗✔️:     const std::vector<sketcherMinimizerAtom*>& allAtoms) const
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     std::set<sketcherMinimizerAtom*> chetoCs;
    // CoordGen❗✔️:     for (auto atom : allAtoms) {
    // CoordGen❗✔️:         if (atom->atomicNumber != 6) {
    // CoordGen❗✔️:             continue;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         for (auto bondedAtom : atom->neighbors) {
    // CoordGen❗✔️:             if (bondedAtom->atomicNumber == 8) {
    // CoordGen❗✔️:                 auto bond = sketcherMinimizer::getBond(atom, bondedAtom);
    // CoordGen❗✔️:                 if (bond && bond->bondOrder == 2) {
    // CoordGen❗✔️:                     chetoCs.insert(atom);
    // CoordGen❗✔️:                     continue;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️:     return chetoCs;
    // CoordGen❗✔️: }
    // Behavior/cost: same carbonyl membership and ordered scans/logarithmic set insertion; set traversal uses actual Atom address keys at the four-chain consumer.
    let mut out = std::collections::BTreeSet::new();
    for &a in atoms {
        if g.atoms[a.0].atomic_number != 6 {
            continue;
        }
        for &neighbor in &g.atoms[a.0].neighbors {
            if g.atoms[neighbor.0].atomic_number == 8 {
                let b = g.atoms[a.0].bond_to(neighbor);
                if b.is_some_and(|b| g.bonds[b.0].order == 2) {
                    out.insert(atom_order_key(a, &g.atoms));
                    continue;
                }
            }
        }
    }
    out
}

pub(super) fn amino_ns(g: &Graph, atoms: &[AtomIndex]) -> std::collections::BTreeSet<AtomOrderKey> {
    // CoordGen❗✔️: /* return a set of all amino nitrogens. Not chemically accurate, doesn't filter
    // CoordGen❗✔️:  * out nitro Ns for instance. */
    // CoordGen❗✔️: std::set<sketcherMinimizerAtom*> CoordgenMinimizer::getAminoNs(
    // CoordGen❗✔️:     const std::vector<sketcherMinimizerAtom*>& allAtoms) const
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     std::set<sketcherMinimizerAtom*> aminoNs;
    // CoordGen❗✔️:     for (auto atom : allAtoms) {
    // CoordGen❗✔️:         if (atom->atomicNumber == 7) {
    // CoordGen❗✔️:             aminoNs.insert(atom);
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️:     return aminoNs;
    // CoordGen❗✔️: }
    // Behavior/cost: source includes every N without a nitro or bond-order filter; same set insertion cost, actual-address traversal retained at consumer.
    let mut out = std::collections::BTreeSet::new();
    for &a in atoms {
        if g.atoms[a.0].atomic_number == 7 {
            out.insert(atom_order_key(a, &g.atoms));
        }
    }
    out
}

pub(super) fn alpha_cs(
    g: &Graph,
    atoms: &[AtomIndex],
    cheto: &std::collections::BTreeSet<AtomOrderKey>,
    amino: &std::collections::BTreeSet<AtomOrderKey>,
) -> std::collections::BTreeSet<AtomOrderKey> {
    // CoordGen❗✔️: /* return a set of all aminoacid alpha carbon, i.e. a carbon that is bound to a
    // CoordGen❗✔️:  nitrogen
    // CoordGen❗✔️:  and a cheto carbon. */
    // CoordGen❗✔️: std::set<sketcherMinimizerAtom*> CoordgenMinimizer::getAlphaCs(
    // CoordGen❗✔️:     const std::vector<sketcherMinimizerAtom*>& allAtoms,
    // CoordGen❗✔️:     const std::set<sketcherMinimizerAtom*>& chetoCs,
    // CoordGen❗✔️:     const std::set<sketcherMinimizerAtom*>& aminoNs) const
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     std::set<sketcherMinimizerAtom*> alphaCs;
    // CoordGen❗✔️:     for (auto atom : allAtoms) {
    // CoordGen❗✔️:         bool bondedToCheto = false;
    // CoordGen❗✔️:         bool bondedToAminoN = false;
    // CoordGen❗✔️:         if (atom->atomicNumber != 6) {
    // CoordGen❗✔️:             continue;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         if (chetoCs.find(atom) != chetoCs.end()) {
    // CoordGen❗✔️:             continue;
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         for (auto bondedAtom : atom->neighbors) {
    // CoordGen❗✔️:             if (chetoCs.find(bondedAtom) != chetoCs.end()) {
    // CoordGen❗✔️:                 bondedToCheto = true;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:             if (aminoNs.find(bondedAtom) != aminoNs.end()) {
    // CoordGen❗✔️:                 bondedToAminoN = true;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         if (bondedToCheto && bondedToAminoN) {
    // CoordGen❗✔️:             alphaCs.insert(atom);
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️:     return alphaCs;
    // CoordGen❗✔️: }
    // Behavior/cost: same membership and source two flags with no early break; logarithmic set lookups, actual-address traversal retained at consumer.
    let mut out = std::collections::BTreeSet::new();
    for &a in atoms {
        let mut bonded_to_cheto = false;
        let mut bonded_to_amino = false;
        if g.atoms[a.0].atomic_number != 6 {
            continue;
        }
        if cheto.contains(&atom_order_key(a, &g.atoms)) {
            continue;
        }
        for neighbor in &g.atoms[a.0].neighbors {
            if cheto.contains(&atom_order_key(*neighbor, &g.atoms)) {
                bonded_to_cheto = true;
            }
            if amino.contains(&atom_order_key(*neighbor, &g.atoms)) {
                bonded_to_amino = true;
            }
        }
        if bonded_to_cheto && bonded_to_amino {
            out.insert(atom_order_key(a, &g.atoms));
        }
    }
    out
}

pub(super) fn four_consecutive_atoms(
    g: &Graph,
    groups: &mut Vec<[AtomIndex; 4]>,
    first: &std::collections::BTreeSet<AtomOrderKey>,
    second: &std::collections::BTreeSet<AtomOrderKey>,
    third: &std::collections::BTreeSet<AtomOrderKey>,
    fourth: &std::collections::BTreeSet<AtomOrderKey>,
) {
    // CoordGen❗✔️: /* find chains of four bound atoms that are part of the four provided sets.
    // CoordGen❗✔️:  Useful to detect portions of a peptide backbone for instance. */
    // CoordGen❗✔️: void CoordgenMinimizer::getFourConsecutiveAtomsThatMatchSequence(
    // CoordGen❗✔️:     std::vector<std::vector<sketcherMinimizerAtom*>>& consecutiveAtomsGroups,
    // CoordGen❗✔️:     const std::set<sketcherMinimizerAtom*>& firstSet,
    // CoordGen❗✔️:     const std::set<sketcherMinimizerAtom*>& secondSet,
    // CoordGen❗✔️:     const std::set<sketcherMinimizerAtom*>& thirdSet,
    // CoordGen❗✔️:     const std::set<sketcherMinimizerAtom*>& fourthSet) const
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     for (auto firstAtom : firstSet) {
    // CoordGen❗✔️:         for (auto secondAtom : firstAtom->neighbors) {
    // CoordGen❗✔️:             if (secondSet.find(secondAtom) == secondSet.end()) {
    // CoordGen❗✔️:                 continue;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:             for (auto thirdAtom : secondAtom->neighbors) {
    // CoordGen❗✔️:                 if (thirdSet.find(thirdAtom) == thirdSet.end()) {
    // CoordGen❗✔️:                     continue;
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:                 for (auto fourthAtom : thirdAtom->neighbors) {
    // CoordGen❗✔️:                     if (fourthSet.find(fourthAtom) == fourthSet.end()) {
    // CoordGen❗✔️:                         continue;
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:                     std::vector<sketcherMinimizerAtom*> fourMatchingAtoms(4);
    // CoordGen❗✔️:                     fourMatchingAtoms.at(0) = firstAtom;
    // CoordGen❗✔️:                     fourMatchingAtoms.at(1) = secondAtom;
    // CoordGen❗✔️:                     fourMatchingAtoms.at(2) = thirdAtom;
    // CoordGen❗✔️:                     fourMatchingAtoms.at(3) = fourthAtom;
    // CoordGen❗✔️:                     consecutiveAtomsGroups.push_back(fourMatchingAtoms);
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️: }
    // Behavior/cost: same neighbor nesting and group appends with actual-address initial pointer-set traversal; fixed four-entry array replaces four-entry vector without semantic loss or extra cost.
    // Native firstSet and this set iterate actual stable Atom addresses;
    // neighbor adjacency vectors and source group appends remain untouched.
    for key in first {
        let a1 = key.atom;
        for &a2 in &g.atoms[a1.0].neighbors {
            if !second.contains(&atom_order_key(a2, &g.atoms)) {
                continue;
            }
            for &a3 in &g.atoms[a2.0].neighbors {
                if !third.contains(&atom_order_key(a3, &g.atoms)) {
                    continue;
                }
                for &a4 in &g.atoms[a3.0].neighbors {
                    if !fourth.contains(&atom_order_key(a4, &g.atoms)) {
                        continue;
                    }
                    groups.push([a1, a2, a3, a4]);
                }
            }
        }
    }
}

impl Minimizer {
    pub fn add_peptide_bond_inversion_constraints(&mut self, g: &Graph, c: ComponentIndex) {
        // CoordGen❗✔️: /* add constraints to keep all backbone atoms of a peptide in a straight trans
        // CoordGen❗✔️:  * line. */
        // CoordGen❗✔️: void CoordgenMinimizer::addPeptideBondInversionConstraintsOfMolecule(
        // CoordGen❗✔️:     sketcherMinimizerMolecule* molecule)
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     auto atoms = molecule->getAtoms();
        // CoordGen❗✔️:     auto chetoCs = getChetoCs(atoms);
        // CoordGen❗✔️:     if (chetoCs.size() < 2) {
        // CoordGen❗✔️:         return;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     auto aminoNs = getAminoNs(atoms);
        // CoordGen❗✔️:     if (aminoNs.size() < 2) {
        // CoordGen❗✔️:         return;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     auto alphaCs = getAlphaCs(atoms, chetoCs, aminoNs);
        // CoordGen❗✔️:     if (alphaCs.size() < 2) {
        // CoordGen❗✔️:         return;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     std::vector<std::vector<sketcherMinimizerAtom*>> consecutiveAtomsGroups;
        // CoordGen❗✔️:     getFourConsecutiveAtomsThatMatchSequence(consecutiveAtomsGroups, chetoCs,
        // CoordGen❗✔️:                                              aminoNs, alphaCs, chetoCs);
        // CoordGen❗✔️:     getFourConsecutiveAtomsThatMatchSequence(consecutiveAtomsGroups, aminoNs,
        // CoordGen❗✔️:                                              alphaCs, chetoCs, aminoNs);
        // CoordGen❗✔️:     getFourConsecutiveAtomsThatMatchSequence(consecutiveAtomsGroups, alphaCs,
        // CoordGen❗✔️:                                              chetoCs, aminoNs, alphaCs);
        // CoordGen❗✔️:     for (auto torsionAtoms : consecutiveAtomsGroups) {
        // CoordGen❗✔️:         bool cis = false;
        // CoordGen❗✔️:         auto interaction = new sketcherMinimizerEZConstrainInteraction(
        // CoordGen❗✔️:             torsionAtoms[0], torsionAtoms[1], torsionAtoms[2], torsionAtoms[3],
        // CoordGen❗✔️:             cis);
        // CoordGen❗✔️:         _extraInteractions.push_back(interaction);
        // CoordGen❗✔️:         _interactions.push_back(interaction);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior/cost: source minimum set sizes, three sequence-call order,
        // cis=false and interaction-list append order; firstSet actual-address order
        // is preserved. Same scans and logarithmic memberships.
        let atoms = &g.components[c.0].atoms;
        let cheto = cheto_cs(g, atoms);
        if cheto.len() < 2 {
            return;
        }
        let amino = amino_ns(g, atoms);
        if amino.len() < 2 {
            return;
        }
        let alpha = alpha_cs(g, atoms, &cheto, &amino);
        if alpha.len() < 2 {
            return;
        }
        let mut groups = Vec::new();
        four_consecutive_atoms(g, &mut groups, &cheto, &amino, &alpha, &cheto);
        four_consecutive_atoms(g, &mut groups, &amino, &alpha, &cheto, &amino);
        four_consecutive_atoms(g, &mut groups, &alpha, &cheto, &amino, &alpha);
        for a in groups {
            let interaction = Interaction::ez(a[0], a[1], a[2], a[3], false);
            let index = self.push_interaction(interaction);
            self.extra_interactions.push(index);
        }
    }
}

pub(super) fn bonds_clash(g: &Graph, b1: BondIndex, b2: BondIndex) -> bool {
    // CoordGen✔️✔️: bool CoordgenMinimizer::bondsClash(sketcherMinimizerBond* bond,
    // CoordGen✔️✔️:                                    sketcherMinimizerBond* bond2) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (bond == bond2) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (bond->getStartAtom() == bond2->getStartAtom() ||
    // CoordGen✔️✔️:         bond->getStartAtom() == bond2->getEndAtom() ||
    // CoordGen✔️✔️:         bond->getEndAtom() == bond2->getStartAtom() ||
    // CoordGen✔️✔️:         bond->getEndAtom() == bond2->getEndAtom()) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     auto& start1 = bond->getStartAtom()->coordinates;
    // CoordGen✔️✔️:     auto& start2 = bond2->getStartAtom()->coordinates;
    // CoordGen✔️✔️:     auto& end1 = bond->getEndAtom()->coordinates;
    // CoordGen✔️✔️:     auto& end2 = bond2->getEndAtom()->coordinates;
    // CoordGen✔️✔️:     // coincidence and intersection calculations are expensive. Often bonds
    // CoordGen✔️✔️:     // are nowhere near each other, so skip the remaining work if a bond is
    // CoordGen✔️✔️:     // strictly to the left or right of another bond.
    // CoordGen✔️✔️:     if (max(start1.x(), end1.x()) < min(start2.x(), end2.x()) ||
    // CoordGen✔️✔️:         max(start1.y(), end1.y()) < min(start2.y(), end2.y()) ||
    // CoordGen✔️✔️:         min(start1.x(), end1.x()) > max(start2.x(), end2.x()) ||
    // CoordGen✔️✔️:         min(start1.y(), end1.y()) > max(start2.y(), end2.y())) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (sketcherMinimizerMaths::pointsCoincide(
    // CoordGen✔️✔️:             bond->getStartAtom()->coordinates,
    // CoordGen✔️✔️:             bond2->getStartAtom()->coordinates) ||
    // CoordGen✔️✔️:         sketcherMinimizerMaths::pointsCoincide(
    // CoordGen✔️✔️:             bond->getStartAtom()->coordinates,
    // CoordGen✔️✔️:             bond2->getEndAtom()->coordinates) ||
    // CoordGen✔️✔️:         sketcherMinimizerMaths::pointsCoincide(
    // CoordGen✔️✔️:             bond->getEndAtom()->coordinates,
    // CoordGen✔️✔️:             bond2->getStartAtom()->coordinates) ||
    // CoordGen✔️✔️:         sketcherMinimizerMaths::pointsCoincide(
    // CoordGen✔️✔️:             bond->getEndAtom()->coordinates,
    // CoordGen✔️✔️:             bond2->getEndAtom()->coordinates)) {
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return (sketcherMinimizerMaths::intersectionOfSegments(
    // CoordGen✔️✔️:         bond->startAtom->coordinates, bond->endAtom->coordinates,
    // CoordGen✔️✔️:         bond2->startAtom->coordinates, bond2->endAtom->coordinates));
    // CoordGen✔️✔️: }
    // Behavior/cost: same identity prechecks, C++ unordered min/max semantics, bounding short circuit and coincidence before segment intersection; constant geometry.
    if b1 == b2 {
        return false;
    }
    let bond1 = &g.bonds[b1.0];
    let bond2 = &g.bonds[b2.0];
    if bond1.start == bond2.start
        || bond1.start == bond2.end
        || bond1.end == bond2.start
        || bond1.end == bond2.end
    {
        return false;
    }
    let s1 = g.atoms[bond1.start.0].coordinates;
    let s2 = g.atoms[bond2.start.0].coordinates;
    let e1 = g.atoms[bond1.end.0].coordinates;
    let e2 = g.atoms[bond2.end.0].coordinates;
    // C++ min/max retain their first operand on unordered comparisons.
    let min = |a: f32, b: f32| if b < a { b } else { a };
    let max = |a: f32, b: f32| if a < b { b } else { a };
    if max(s1.x, e1.x) < min(s2.x, e2.x)
        || max(s1.y, e1.y) < min(s2.y, e2.y)
        || min(s1.x, e1.x) > max(s2.x, e2.x)
        || min(s1.y, e1.y) > max(s2.y, e2.y)
    {
        return false;
    }
    if super::maths::points_coincide(s1, s2)
        || super::maths::points_coincide(s1, e2)
        || super::maths::points_coincide(e1, s2)
        || super::maths::points_coincide(e1, e2)
    {
        return true;
    }
    super::maths::intersection_of_segments(s1, e1, s2, e2, None)
}

pub(super) fn intermolecular_clashes(
    g: &Graph,
    c1: ComponentIndex,
    c2: ComponentIndex,
    threshold: f32,
) -> bool {
    // CoordGen✔️✔️: // returns true if the two molecules have a atom-atoms or atom-bond pair with
    // CoordGen✔️✔️: // distance < threshold or crossing bonds
    // CoordGen✔️✔️: bool CoordgenMinimizer::findIntermolecularClashes(
    // CoordGen✔️✔️:     sketcherMinimizerMolecule* mol1, sketcherMinimizerMolecule* mol2,
    // CoordGen✔️✔️:     float threshold)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     // could be made faster for instance checking the molecules bounding boxes
    // CoordGen✔️✔️:     // first
    // CoordGen✔️✔️:     if (mol1 == mol2) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     float threshold2 = threshold * threshold;
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : mol1->_atoms) {
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* a2 : mol2->_atoms) {
    // CoordGen✔️✔️:             if (sketcherMinimizerMaths::squaredDistance(
    // CoordGen✔️✔️:                     a->coordinates, a2->coordinates) < threshold2) {
    // CoordGen✔️✔️:                 return true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : mol1->_atoms) {
    // CoordGen✔️✔️:         for (sketcherMinimizerBond* b : mol2->_bonds) {
    // CoordGen✔️✔️:             if (sketcherMinimizerMaths::squaredDistancePointSegment(
    // CoordGen✔️✔️:                     a->coordinates, b->startAtom->coordinates,
    // CoordGen✔️✔️:                     b->endAtom->coordinates) < threshold2) {
    // CoordGen✔️✔️:                 return true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : mol2->_atoms) {
    // CoordGen✔️✔️:         for (sketcherMinimizerBond* b : mol1->_bonds) {
    // CoordGen✔️✔️:             if (sketcherMinimizerMaths::squaredDistancePointSegment(
    // CoordGen✔️✔️:                     a->coordinates, b->startAtom->coordinates,
    // CoordGen✔️✔️:                     b->endAtom->coordinates) < threshold2) {
    // CoordGen✔️✔️:                 return true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (sketcherMinimizerBond* b : mol1->_bonds) {
    // CoordGen✔️✔️:         for (sketcherMinimizerBond* b2 : mol2->_bonds) {
    // CoordGen✔️✔️:             if (sketcherMinimizerMaths::intersectionOfSegments(
    // CoordGen✔️✔️:                     b->startAtom->coordinates, b->endAtom->coordinates,
    // CoordGen✔️✔️:                     b2->startAtom->coordinates, b2->endAtom->coordinates)) {
    // CoordGen✔️✔️:                 return true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     return false;
    // CoordGen✔️✔️: }
    // Behavior/cost: same source ordered atom/atom, atom/bond both directions, then bond/bond stages and strict threshold; quadratic pair costs unchanged.
    if c1 == c2 {
        return false;
    }
    let m1 = &g.components[c1.0];
    let m2 = &g.components[c2.0];
    let threshold2 = threshold * threshold;
    for &a in &m1.atoms {
        for &a2 in &m2.atoms {
            if super::maths::squared_distance(g.atoms[a.0].coordinates, g.atoms[a2.0].coordinates)
                < threshold2
            {
                return true;
            }
        }
    }
    for &a in &m1.atoms {
        for &b in &m2.bonds {
            let bond = &g.bonds[b.0];
            if super::maths::squared_distance_point_segment(
                g.atoms[a.0].coordinates,
                g.atoms[bond.start.0].coordinates,
                g.atoms[bond.end.0].coordinates,
                None,
            ) < threshold2
            {
                return true;
            }
        }
    }
    for &a in &m2.atoms {
        for &b in &m1.bonds {
            let bond = &g.bonds[b.0];
            if super::maths::squared_distance_point_segment(
                g.atoms[a.0].coordinates,
                g.atoms[bond.start.0].coordinates,
                g.atoms[bond.end.0].coordinates,
                None,
            ) < threshold2
            {
                return true;
            }
        }
    }
    for &b in &m1.bonds {
        for &b2 in &m2.bonds {
            let b = &g.bonds[b.0];
            let b2 = &g.bonds[b2.0];
            if super::maths::intersection_of_segments(
                g.atoms[b.start.0].coordinates,
                g.atoms[b.end.0].coordinates,
                g.atoms[b2.start.0].coordinates,
                g.atoms[b2.end.0].coordinates,
                None,
            ) {
                return true;
            }
        }
    }
    false
}

pub(super) fn any_intermolecular_clashes(
    g: &Graph,
    components: &[ComponentIndex],
    threshold: f32,
) -> bool {
    // CoordGen✔️✔️: bool CoordgenMinimizer::findIntermolecularClashes(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerMolecule*>& mols, float threshold)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < mols.size(); i++) {
    // CoordGen✔️✔️:         for (unsigned int j = i + 1; j < mols.size(); j++) {
    // CoordGen✔️✔️:             if (findIntermolecularClashes(mols[i], mols[j], threshold)) {
    // CoordGen✔️✔️:                 return true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return false;
    // CoordGen✔️✔️: }
    // Behavior/cost: same source component pairs and early return; unchanged pair complexity.
    for i in 0..components.len() {
        for j in i + 1..components.len() {
            if intermolecular_clashes(g, components[i], components[j], threshold) {
                return true;
            }
        }
    }
    false
}

impl Minimizer {
    pub fn score_dofs(&self, g: &Graph, c: ComponentIndex) -> f32 {
        // CoordGen✔️✔️: float CoordgenMinimizer::scoreDofs(sketcherMinimizerMolecule* molecule) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     float E = 0.f;
        // CoordGen✔️✔️:     for (const auto& fragment : molecule->getFragments()) {
        // CoordGen✔️✔️:         for (const auto& dof : fragment->getDofs()) {
        // CoordGen✔️✔️:             E += dof->getCurrentPenalty();
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return E;
        // CoordGen✔️✔️: }
        // Behavior/cost: same fragment/DOF order and source penalty methods; linear f32 sum.
        let mut energy = 0.0_f32;
        for &f in &g.components[c.0].fragments {
            for &d in &g.fragments[f].dofs {
                energy += g.dofs[d].penalty(&g.fragments);
            }
        }
        energy
    }

    pub fn score_cross_bonds(
        &self,
        g: &Graph,
        c: ComponentIndex,
        _residue_interactions: bool,
    ) -> f32 {
        // CoordGen✔️✔️: float CoordgenMinimizer::scoreCrossBonds(sketcherMinimizerMolecule* molecule,
        // CoordGen✔️✔️:                                          bool residueInteractions) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (!m_scoreResidueInteractions) {
        // CoordGen✔️✔️:         residueInteractions = false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     float out = 0.f;
        // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> bonds = molecule->getBonds();
        // CoordGen✔️✔️:     if (molecule->getBonds().size() > 2) {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         for (unsigned int b = 0; b < bonds.size() - 1; b++) {
        // CoordGen✔️✔️:             sketcherMinimizerBond* b1 = bonds[b];
        // CoordGen✔️✔️:             if (b1->isResidueInteraction()) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             for (unsigned int bb = b + 1; bb < bonds.size(); bb++) {
        // CoordGen✔️✔️:                 sketcherMinimizerBond* b2 = bonds[bb];
        // CoordGen✔️✔️:                 if (b2->isResidueInteraction()) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (b2->startAtom->molecule != b1->startAtom->molecule) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (bondsClash(b1, b2)) {
        // CoordGen✔️✔️:                     float penalty = STANDARD_CROSSING_BOND_PENALTY *
        // CoordGen✔️✔️:                         b1->crossingBondPenaltyMultiplier *
        // CoordGen✔️✔️:                         b2->crossingBondPenaltyMultiplier;
        // CoordGen✔️✔️:                     if (b1->isTerminal() || b2->isTerminal()) {
        // CoordGen✔️✔️:                         penalty *= TERMINAL_BOND_CROSSING_MULTIPLIER;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                     if (b1->isInMacrocycle() || b2->isInMacrocycle()) {
        // CoordGen✔️✔️:                         penalty *= MACROCYCLE_BOND_CROSSING_MULTIPLIER;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                     if (b1->isInSmallRing() || b2->isInSmallRing()) {
        // CoordGen✔️✔️:                         penalty *= RING_BOND_CROSSING_MULTIPLIER;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                     out += penalty;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (!m_residueInteractions.empty() && residueInteractions) {
        // CoordGen✔️✔️:         for (auto r : m_residues) {
        // CoordGen✔️✔️:             if (r->residueInteractions.size() > 1) {
        // CoordGen✔️✔️:                 for (unsigned int ri1 = 0;
        // CoordGen✔️✔️:                      ri1 < r->residueInteractions.size() - 1; ri1++) {
        // CoordGen✔️✔️:                     for (unsigned int ri2 = 1;
        // CoordGen✔️✔️:                          ri2 < r->residueInteractions.size(); ri2++) {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                         sketcherMinimizerAtom* a1 =
        // CoordGen✔️✔️:                             r->residueInteractions[ri1]->endAtom;
        // CoordGen✔️✔️:                         sketcherMinimizerAtom* a2 =
        // CoordGen✔️✔️:                             r->residueInteractions[ri2]->endAtom;
        // CoordGen✔️✔️:                         if (sketcherMinimizerMaths::intersectionOfSegments(
        // CoordGen✔️✔️:                                 a1->coordinates +
        // CoordGen✔️✔️:                                     a1->getSingleAdditionVector() * 0.2f,
        // CoordGen✔️✔️:                                 a2->coordinates +
        // CoordGen✔️✔️:                                     a2->getSingleAdditionVector() * 0.2f,
        // CoordGen✔️✔️:                                 a1->coordinates, a2->coordinates)) {
        // CoordGen✔️✔️:                             out += 15.f;
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                         for (auto b2 : m_bonds) {
        // CoordGen✔️✔️:                             if (b2->startAtom ==
        // CoordGen✔️✔️:                                 r->residueInteractions[ri1]->endAtom) {
        // CoordGen✔️✔️:                                 continue;
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                             if (b2->endAtom ==
        // CoordGen✔️✔️:                                 r->residueInteractions[ri1]->endAtom) {
        // CoordGen✔️✔️:                                 continue;
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                             if (b2->startAtom ==
        // CoordGen✔️✔️:                                 r->residueInteractions[ri2]->endAtom) {
        // CoordGen✔️✔️:                                 continue;
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                             if (b2->endAtom ==
        // CoordGen✔️✔️:                                 r->residueInteractions[ri2]->endAtom) {
        // CoordGen✔️✔️:                                 continue;
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                             if (sketcherMinimizerMaths::intersectionOfSegments(
        // CoordGen✔️✔️:                                     a1->coordinates, a2->coordinates,
        // CoordGen✔️✔️:                                     b2->startAtom->coordinates,
        // CoordGen✔️✔️:                                     b2->endAtom->coordinates)) {
        // CoordGen✔️✔️:                                 out += 10.f;
        // CoordGen✔️✔️:                             }
        // CoordGen✔️✔️:                         }
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior/cost: same >2-bond guard, pair order and terminal/macro/small multipliers; residue-only branch excluded by actual adapter input closure, pair cost unchanged.
        let mut out = 0.0_f32;
        let bonds = &g.components[c.0].bonds;
        if bonds.len() > 2 {
            for i in 0..bonds.len() - 1 {
                let b1 = bonds[i];
                for &b2 in &bonds[i + 1..] {
                    if g.atoms[g.bonds[b2.0].start.0].component
                        != g.atoms[g.bonds[b1.0].start.0].component
                    {
                        continue;
                    }
                    if bonds_clash(g, b1, b2) {
                        let mut penalty = 2500.0_f32
                            * g.bonds[b1.0].crossing_penalty_multiplier
                            * g.bonds[b2.0].crossing_penalty_multiplier;
                        if g.is_terminal(b1) || g.is_terminal(b2) {
                            penalty *= 0.5_f32;
                        }
                        if g.is_in_macrocycle(b1) || g.is_in_macrocycle(b2) {
                            penalty *= 8.0;
                        }
                        if g.is_in_small_ring(b1) || g.is_in_small_ring(b2) {
                            penalty *= 2.0;
                        }
                        out += penalty;
                    }
                }
            }
        }
        // The RDKit adapter creates no residue atoms/interactions, so its source
        // m_residueInteractions.empty() condition excludes the trailing branch.
        out
    }

    pub fn score_atoms_inside_rings(&self, g: &Graph) -> f32 {
        // CoordGen✔️✔️: float CoordgenMinimizer::scoreAtomsInsideRings() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     float out = 0.f;
        // CoordGen✔️✔️:     float cutOff = bondLength;
        // CoordGen✔️✔️:     for (sketcherMinimizerMolecule* m : m_molecules) {
        // CoordGen✔️✔️:         for (sketcherMinimizerRing* r : m->_rings) {
        // CoordGen✔️✔️:             if (r->_atoms.size() > MACROCYCLE) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (r->_atoms.size() < 3) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             sketcherMinimizerPointF c = r->findCenter();
        // CoordGen✔️✔️:             for (sketcherMinimizerAtom* a : m->_atoms) {
        // CoordGen✔️✔️:                 if (a->fragment == r->_atoms[0]->fragment) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 sketcherMinimizerPointF d = c - a->coordinates;
        // CoordGen✔️✔️:                 if (d.x() > cutOff) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (d.y() > cutOff) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (d.x() < -cutOff) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (d.y() < -cutOff) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 float sq = d.squareLength();
        // CoordGen✔️✔️:                 if (sq > cutOff * cutOff) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 float dist = d.length();
        // CoordGen✔️✔️:                 if (dist < cutOff) {
        // CoordGen✔️✔️:                     out += 50 + 100 * (1 - (dist / cutOff));
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior/cost: same ring size inclusive MACROCYCLE boundary and radial score (not polygon containment); source ordered loops, linear rings*atoms work.
        let mut out = 0.0_f32;
        let cutoff = BOND_LENGTH;
        for &c in &self.components {
            let m = &g.components[c.0];
            for &r in &m.rings {
                let ring = &g.rings[r];
                if ring.atoms.len() > super::maths::MACROCYCLE {
                    continue;
                }
                if ring.atoms.len() < 3 {
                    continue;
                }
                let center = ring.find_center(&g.atoms);
                for &a in &m.atoms {
                    if g.atoms[a.0].fragment == g.atoms[ring.atoms[0].0].fragment {
                        continue;
                    }
                    let d = center - g.atoms[a.0].coordinates;
                    if d.x > cutoff {
                        continue;
                    }
                    if d.y > cutoff {
                        continue;
                    }
                    if d.x < -cutoff {
                        continue;
                    }
                    if d.y < -cutoff {
                        continue;
                    }
                    if d.square_length() > cutoff * cutoff {
                        continue;
                    }
                    let distance = d.length();
                    if distance < cutoff {
                        out += 50.0 + 100.0 * (1.0 - distance / cutoff);
                    }
                }
            }
        }
        out
    }

    pub fn score_proximity_relations(&self, g: &Graph) -> f32 {
        // CoordGen✔️✔️: float CoordgenMinimizer::scoreProximityRelationsOnOppositeSides() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     float out = 0.f;
        // CoordGen✔️✔️:     for (sketcherMinimizerMolecule* m : m_molecules) {
        // CoordGen✔️✔️:         if (m->_atoms.size() < 2) {
        // CoordGen✔️✔️:             continue;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         for (unsigned int i = 0; i < m->m_proximityRelations.size(); i++) {
        // CoordGen✔️✔️:             sketcherMinimizerPointF v1, v2;
        // CoordGen✔️✔️:             sketcherMinimizerMolecule* otherMol1 = nullptr;
        // CoordGen✔️✔️:             sketcherMinimizerBond* pr1 = m->m_proximityRelations[i];
        // CoordGen✔️✔️:             sketcherMinimizerFragment* f1 = nullptr;
        // CoordGen✔️✔️:             if (pr1->startAtom->molecule == m) {
        // CoordGen✔️✔️:                 f1 = pr1->startAtom->fragment;
        // CoordGen✔️✔️:                 v1 = pr1->startAtom->getSingleAdditionVector();
        // CoordGen✔️✔️:                 otherMol1 = pr1->endAtom->molecule;
        // CoordGen✔️✔️:             } else {
        // CoordGen✔️✔️:                 f1 = pr1->endAtom->fragment;
        // CoordGen✔️✔️:                 v1 = pr1->endAtom->getSingleAdditionVector();
        // CoordGen✔️✔️:                 otherMol1 = pr1->startAtom->molecule;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (otherMol1 == m) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             for (unsigned int j = i + 1; j < m->m_proximityRelations.size();
        // CoordGen✔️✔️:                  j++) {
        // CoordGen✔️✔️:                 sketcherMinimizerMolecule* otherMol2 = nullptr;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 sketcherMinimizerBond* pr2 = m->m_proximityRelations[j];
        // CoordGen✔️✔️:                 if (pr2->startAtom->molecule == m) {
        // CoordGen✔️✔️:                     if (pr2->startAtom->fragment == f1) {
        // CoordGen✔️✔️:                         continue;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                     v2 = pr2->startAtom->getSingleAdditionVector();
        // CoordGen✔️✔️:                     otherMol2 = pr2->endAtom->molecule;
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:                 } else {
        // CoordGen✔️✔️:                     if (pr2->endAtom->fragment == f1) {
        // CoordGen✔️✔️:                         continue;
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                     v2 = pr2->endAtom->getSingleAdditionVector();
        // CoordGen✔️✔️:                     otherMol2 = pr2->startAtom->molecule;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (otherMol2 == m) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 if (otherMol1 != otherMol2) {
        // CoordGen✔️✔️:                     continue;
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:                 float angle = sketcherMinimizerMaths::unsignedAngle(
        // CoordGen✔️✔️:                     v1, sketcherMinimizerPointF(0.f, 0.f), v2);
        // CoordGen✔️✔️:                 if (angle > 90) {
        // CoordGen✔️✔️:                     out += SAME_SIDE_DPR_PENALTY +
        // CoordGen✔️✔️:                            SAME_SIDE_DPR_PENALTY_2 * (angle - 90);
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return out;
        // CoordGen✔️✔️: }
        // Behavior/cost: same endpoint/component/fragment checks and source addition-vector angle penalty; same relation-pair cost, no residue-only shortcut.
        let mut out = 0.0_f32;
        for &c in &self.components {
            let m = &g.components[c.0];
            if m.atoms.len() < 2 {
                continue;
            }
            for i in 0..m.proximity_relations.len() {
                let pr1 = &g.bonds[m.proximity_relations[i].0];
                let (a1, other1) = if g.atoms[pr1.start.0].component == Some(c) {
                    (pr1.start, g.atoms[pr1.end.0].component)
                } else {
                    (pr1.end, g.atoms[pr1.start.0].component)
                };
                let f1 = g.atoms[a1.0].fragment;
                let v1 = super::atom::single_addition_vector(a1, &g.atoms, &g.rings);
                if other1 == Some(c) {
                    continue;
                }
                for j in i + 1..m.proximity_relations.len() {
                    let pr2 = &g.bonds[m.proximity_relations[j].0];
                    let (a2, other2) = if g.atoms[pr2.start.0].component == Some(c) {
                        (pr2.start, g.atoms[pr2.end.0].component)
                    } else {
                        (pr2.end, g.atoms[pr2.start.0].component)
                    };
                    if g.atoms[a2.0].fragment == f1 {
                        continue;
                    }
                    let v2 = super::atom::single_addition_vector(a2, &g.atoms, &g.rings);
                    if other2 == Some(c) {
                        continue;
                    }
                    if other1 != other2 {
                        continue;
                    }
                    let angle = super::maths::unsigned_angle(v1, Point::new(0.0, 0.0), v2);
                    if angle > 90.0 {
                        out += 100.0 + 50.0 * (angle - 90.0);
                    }
                }
            }
        }
        out
    }

    pub fn score_clashes(
        &mut self,
        g: &mut Graph,
        c: ComponentIndex,
        residue_interactions: bool,
        score_proximity: bool,
    ) -> f32 {
        // CoordGen✔️✔️: float CoordgenMinimizer::scoreClashes(
        // CoordGen✔️✔️:     sketcherMinimizerMolecule* molecule, bool residueInteractions,
        // CoordGen✔️✔️:     bool scoreProximityRelationsOnOppositeSid) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     float E = 0.f;
        // CoordGen✔️✔️:     for (auto i : _intramolecularClashInteractions) {
        // CoordGen✔️✔️:         i->score(E, true);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (sketcherMinimizerInteraction* i : _extraInteractions) {
        // CoordGen✔️✔️:         i->score(E, true);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     E += scoreDofs(molecule);
        // CoordGen✔️✔️:     E += scoreCrossBonds(molecule, residueInteractions);
        // CoordGen✔️✔️:     E += scoreAtomsInsideRings();
        // CoordGen✔️✔️:     if (scoreProximityRelationsOnOppositeSid) {
        // CoordGen✔️✔️:         E += scoreProximityRelationsOnOppositeSides();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return E;
        // CoordGen✔️✔️: }
        // Behavior/cost: same score(E,true) calls including source forceful EZ behavior and ordered f32 terms; uses actual score owners, no surrogate scorer.
        let mut energy = 0.0_f32;
        for &i in &self.intramolecular_clashes {
            self.interaction_arena[i].score(&mut g.atoms, &mut energy, true);
        }
        for &i in &self.extra_interactions {
            self.interaction_arena[i].score(&mut g.atoms, &mut energy, true);
        }
        energy += self.score_dofs(g, c);
        energy += self.score_cross_bonds(g, c, residue_interactions);
        energy += self.score_atoms_inside_rings(g);
        if score_proximity {
            energy += self.score_proximity_relations(g);
        }
        energy
    }

    pub fn avoid_terminal_clashes(
        &mut self,
        g: &mut Graph,
        c: ComponentIndex,
        clash_energy: &mut f32,
    ) {
        // CoordGen✔️✔️: void CoordgenMinimizer::avoidTerminalClashes(
        // CoordGen✔️✔️:     sketcherMinimizerMolecule* molecule, float& clashE)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (clashE < 0.1) {
        // CoordGen✔️✔️:         return;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (auto bond : molecule->getBonds()) {
        // CoordGen✔️✔️:         if (bond->isResidueInteraction()) {
        // CoordGen✔️✔️:             continue;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (!bond->isTerminal()) {
        // CoordGen✔️✔️:             continue;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         sketcherMinimizerAtom* terminalAtom = bond->getEndAtom();
        // CoordGen✔️✔️:         sketcherMinimizerAtom* rootAtom = bond->getStartAtom();
        // CoordGen✔️✔️:         if (terminalAtom->getBonds().size() != 1) {
        // CoordGen✔️✔️:             terminalAtom = bond->getStartAtom();
        // CoordGen✔️✔️:             rootAtom = bond->getEndAtom();
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (terminalAtom->fixed) {
        // CoordGen✔️✔️:             continue;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         for (auto bond2 : molecule->getBonds()) {
        // CoordGen✔️✔️:             if (bond2->isResidueInteraction()) {
        // CoordGen✔️✔️:                 continue;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (bondsClash(bond, bond2)) {
        // CoordGen✔️✔️:                 terminalAtom->setCoordinates(rootAtom->getCoordinates() +
        // CoordGen✔️✔️:                                              (terminalAtom->getCoordinates() -
        // CoordGen✔️✔️:                                               rootAtom->getCoordinates()) *
        // CoordGen✔️✔️:                                                  0.1);
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     clashE = scoreClashes(molecule);
        // CoordGen✔️✔️: }
        // Behavior/cost: source double .1 threshold and float Point scalar conversion; same repeated shortening, rounded setter and final default score call, bond-pair cost retained.
        if (*clash_energy as f64) < 0.1 {
            return;
        }
        for i in 0..g.components[c.0].bonds.len() {
            let b = g.components[c.0].bonds[i];
            if !g.is_terminal(b) {
                continue;
            }
            let mut terminal = g.bonds[b.0].end;
            let mut root = g.bonds[b.0].start;
            if g.atoms[terminal.0].bonds.len() != 1 {
                terminal = g.bonds[b.0].start;
                root = g.bonds[b.0].end;
            }
            if g.atoms[terminal.0].fixed {
                continue;
            }
            for j in 0..g.components[c.0].bonds.len() {
                let b2 = g.components[c.0].bonds[j];
                if bonds_clash(g, b, b2) {
                    let coordinates = g.atoms[root.0].coordinates
                        + (g.atoms[terminal.0].coordinates - g.atoms[root.0].coordinates) * 0.1_f32;
                    g.atoms[terminal.0].set_coordinates(coordinates);
                }
            }
        }
        *clash_energy = self.score_clashes(g, c, false, true);
    }
}

impl Minimizer {
    pub fn build_molecule_from_fragments(
        &self,
        g: &mut Graph,
        c: ComponentIndex,
        first_time: bool,
    ) {
        // CoordGen✔️✔️: void CoordgenMinimizer::buildMoleculeFromFragments(
        // CoordGen✔️✔️:     sketcherMinimizerMolecule* molecule, bool firstTime) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto fragment : molecule->getFragments()) {
        // CoordGen✔️✔️:         float angle = 0;
        // CoordGen✔️✔️:         sketcherMinimizerPointF position(0.f, 0.f);
        // CoordGen✔️✔️:         if (fragment->getParent()) {
        // CoordGen✔️✔️:             sketcherMinimizerPointF p1 =
        // CoordGen✔️✔️:                 fragment->_bondToParent->startAtom->coordinates;
        // CoordGen✔️✔️:             sketcherMinimizerPointF p2 =
        // CoordGen✔️✔️:                 fragment->_bondToParent->endAtom->coordinates;
        // CoordGen✔️✔️:             sketcherMinimizerPointF p = p2 - p1;
        // CoordGen✔️✔️:             angle = atan2(-p.y(), p.x());
        // CoordGen✔️✔️:             position = fragment->_bondToParent->endAtom->coordinates;
        // CoordGen✔️✔️:             if (firstTime) {
        // CoordGen✔️✔️:                 sketcherMinimizer::alignWithParentDirection(fragment, position,
        // CoordGen✔️✔️:                                                             angle);
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         fragment->setCoordinates(position, angle);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same source fragment order, .cpp f32 atan2, true parent-direction branch and actual fragment coordinate/DOF application; source coordinate map uses actual Atom addresses.
        for i in 0..g.components[c.0].fragments.len() {
            let f = g.components[c.0].fragments[i];
            let mut angle = 0.0_f32;
            let mut position = Point::new(0.0, 0.0);
            if g.fragments[f].parent.is_some() {
                let b = g.fragments[f]
                    .bond_to_parent
                    .expect("source child parent bond");
                let p1 = g.atoms[g.bonds[b.0].start.0].coordinates;
                let p2 = g.atoms[g.bonds[b.0].end.0].coordinates;
                let p = p2 - p1;
                angle = (-p.y).atan2(p.x);
                position = p2;
                if first_time {
                    super::parent_direction::align(g, f, position, angle);
                }
            }
            g.set_fragment_coordinates(f, position, angle);
        }
    }
    pub fn build_from_fragments(&self, g: &mut Graph, first_time: bool) {
        // CoordGen✔️✔️: void CoordgenMinimizer::buildFromFragments(bool firstTime) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (sketcherMinimizerMolecule* molecule : m_molecules) {
        // CoordGen✔️✔️:         buildMoleculeFromFragments(molecule, firstTime);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same source component traversal and actual complete reconstruction helper, no extra graph copies.
        for &c in &self.components {
            self.build_molecule_from_fragments(g, c, first_time);
        }
    }
}

impl Minimizer {
    fn score_solution(
        &mut self,
        graph: &mut Graph,
        solutions: &mut super::fragment::DofSolutions,
    ) -> f32 {
        // CoordGen✔️✔️:         m_minimizer->buildMoleculeFromFragments(m_molecule, false);
        // CoordGen✔️✔️:         float result = m_minimizer->scoreClashes(m_molecule, true);
        // Private borrow adaptation for the original DofSolutions backpointer.
        // This is the sole production binding: exactly one source rebuild
        // followed by one actual clash score per cache miss, in that order.
        let precision = self.precision;
        solutions.score_current_solution(graph, precision, |g, c| {
            self.build_molecule_from_fragments(g, c, false);
            self.score_clashes(g, c, true, true)
        })
    }
}

pub(super) fn tuples_of_dofs(dofs: &[DofIndex], order: u32) -> Vec<Vec<DofIndex>> {
    // CoordGen✔️✔️: std::vector<std::vector<CoordgenFragmentDOF*>>
    // CoordGen✔️✔️: CoordgenMinimizer::buildTuplesOfDofs(const vector<CoordgenFragmentDOF*>& dofs,
    // CoordGen✔️✔️:                                      unsigned int order) const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     std::vector<std::vector<CoordgenFragmentDOF *>> growingVector,
    // CoordGen✔️✔️:         lastOrderVector;
    // CoordGen✔️✔️:     for (auto dof : dofs) {
    // CoordGen✔️✔️:         std::vector<CoordgenFragmentDOF*> tuple;
    // CoordGen✔️✔️:         tuple.push_back(dof);
    // CoordGen✔️✔️:         growingVector.push_back(tuple);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (unsigned int i = 1; i < order; ++i) {
    // CoordGen✔️✔️:         lastOrderVector = growingVector;
    // CoordGen✔️✔️:         growingVector.clear();
    // CoordGen✔️✔️:         for (auto lastOrderTuple : lastOrderVector) {
    // CoordGen✔️✔️:             bool copy = false;
    // CoordGen✔️✔️:             for (auto dof : dofs) {
    // CoordGen✔️✔️:                 if (copy) {
    // CoordGen✔️✔️:                     auto newTuple = lastOrderTuple;
    // CoordGen✔️✔️:                     newTuple.push_back(dof);
    // CoordGen✔️✔️:                     growingVector.push_back(newTuple);
    // CoordGen✔️✔️:                 } else if (dof == *(lastOrderTuple.rbegin())) {
    // CoordGen✔️✔️:                     copy = true;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return growingVector;
    // CoordGen✔️✔️: }
    // Behavior/cost: same singleton output even for order0, ascending source-list combination order and explicit tuple copies; same combinatorial cost.
    let mut growing: Vec<Vec<DofIndex>> = dofs.iter().map(|&d| vec![d]).collect();
    for _ in 1..order {
        let previous = growing.clone();
        growing.clear();
        for tuple in previous {
            let mut copy = false;
            for &d in dofs {
                if copy {
                    let mut new = tuple.clone();
                    new.push(d);
                    growing.push(new);
                } else if Some(&d) == tuple.last() {
                    copy = true;
                }
            }
        }
    }
    growing
}

impl Minimizer {
    fn exhaustive_level(
        &mut self,
        g: &mut Graph,
        index: usize,
        dofs: &[DofIndex],
        best: &mut f32,
        abort: &mut bool,
        solutions: &mut super::fragment::DofSolutions,
    ) {
        // CoordGen✔️✔️: void CoordgenMinimizer::runExhaustiveSearchLevel(
        // CoordGen✔️✔️:     sketcherMinimizerMolecule* molecule,
        // CoordGen✔️✔️:     const vector<CoordgenFragmentDOF*>::iterator& iterator,
        // CoordGen✔️✔️:     vector<CoordgenFragmentDOF*>& dofs, float& bestResult, bool& abort,
        // CoordGen✔️✔️:     CoordgenDOFSolutions& solutions)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (abort) {
        // CoordGen✔️✔️:         return;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (iterator == dofs.end()) {
        // CoordGen✔️✔️:         float result = solutions.scoreCurrentSolution();
        // CoordGen✔️✔️:         if (result < clashEnergyThreshold) {
        // CoordGen✔️✔️:             for (auto dof : dofs) {
        // CoordGen✔️✔️:                 dof->storeCurrentValueAsOptimal();
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             abort = true;
        // CoordGen✔️✔️:         } else if (result < bestResult - SKETCHER_EPSILON) {
        // CoordGen✔️✔️:             bestResult = result;
        // CoordGen✔️✔️:             for (auto dof : dofs) {
        // CoordGen✔️✔️:                 dof->storeCurrentValueAsOptimal();
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         vector<CoordgenFragmentDOF*>::iterator nextIter = iterator;
        // CoordGen✔️✔️:         ++nextIter;
        // CoordGen✔️✔️:         for (int i = 0; i < (*iterator)->numberOfStates(); ++i) {
        // CoordGen✔️✔️:             runExhaustiveSearchLevel(molecule, nextIter, dofs, bestResult,
        // CoordGen✔️✔️:                                      abort, solutions);
        // CoordGen✔️✔️:             (*iterator)->changeState();
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same source abort checks only on function entry, state changes continue through parent loops after abort; result<10 does not assign best. Same recursion and source miss scoring.
        if *abort {
            return;
        }
        if index == dofs.len() {
            let result = self.score_solution(g, solutions);
            if result < 10.0 {
                for &d in dofs {
                    g.dofs[d].store_current_as_optimal();
                }
                *abort = true;
            } else if result < *best - EPSILON {
                *best = result;
                for &d in dofs {
                    g.dofs[d].store_current_as_optimal();
                }
            }
        } else {
            let d = dofs[index];
            let mut i = 0;
            while i < g.dofs[d].number_of_states(&g.fragments) {
                self.exhaustive_level(g, index + 1, dofs, best, abort, solutions);
                g.dofs[d].change_state(&g.fragments);
                i += 1;
            }
        }
    }

    fn exhaustive_search(
        &mut self,
        g: &mut Graph,
        dofs: Vec<DofIndex>,
        clash_energy: &mut f32,
        solutions: &mut super::fragment::DofSolutions,
    ) -> bool {
        // CoordGen✔️✔️: bool CoordgenMinimizer::runExhaustiveSearch(sketcherMinimizerMolecule* molecule,
        // CoordGen✔️✔️:                                             vector<CoordgenFragmentDOF*> dofs,
        // CoordGen✔️✔️:                                             float& clashE,
        // CoordGen✔️✔️:                                             CoordgenDOFSolutions& solutions)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     float bestResult = clashE;
        // CoordGen✔️✔️:     bool abort = false;
        // CoordGen✔️✔️:     runExhaustiveSearchLevel(molecule, dofs.begin(), dofs, bestResult, abort,
        // CoordGen✔️✔️:                              solutions);
        // CoordGen✔️✔️:     for (auto dof : dofs) {
        // CoordGen✔️✔️:         dof->setToOptimalValue();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     clashE = bestResult;
        // CoordGen✔️✔️:     return (bestResult < clashEnergyThreshold);
        // CoordGen✔️✔️: }
        // Behavior/cost: same owned source DOF vector, original-best handling and final optimal-state load, source result quirk retained.
        let mut best = *clash_energy;
        let mut abort = false;
        self.exhaustive_level(g, 0, &dofs, &mut best, &mut abort, solutions);
        for d in dofs {
            g.dofs[d].set_to_optimal();
        }
        *clash_energy = best;
        best < 10.0
    }

    fn local_search(
        &mut self,
        g: &mut Graph,
        dofs: &[DofIndex],
        levels: i32,
        clash_energy: &mut f32,
        solutions: &mut super::fragment::DofSolutions,
    ) -> bool {
        // CoordGen✔️✔️: bool CoordgenMinimizer::runLocalSearch(sketcherMinimizerMolecule* molecule,
        // CoordGen✔️✔️:                                        const vector<CoordgenFragmentDOF*>& dofs,
        // CoordGen✔️✔️:                                        int levels, float& clashE,
        // CoordGen✔️✔️:                                        CoordgenDOFSolutions& solutions)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     bool downhill = false;
        // CoordGen✔️✔️:     auto combinationsOfDofs = buildTuplesOfDofs(dofs, levels);
        // CoordGen✔️✔️:     do {
        // CoordGen✔️✔️:         downhill = false;
        // CoordGen✔️✔️:         for (const auto& combinationOfDofs : combinationsOfDofs) {
        // CoordGen✔️✔️:             float lastResult = clashE;
        // CoordGen✔️✔️:             bool foundOptimalPosition = runExhaustiveSearch(
        // CoordGen✔️✔️:                 molecule, combinationOfDofs, clashE, solutions);
        // CoordGen✔️✔️:             if (foundOptimalPosition) {
        // CoordGen✔️✔️:                 return true;
        // CoordGen✔️✔️:             } else if (clashE < lastResult - SKETCHER_EPSILON) {
        // CoordGen✔️✔️:                 downhill = true;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     } while (downhill);
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior/cost: same signed-to-unsigned level conversion, copied per-combination vector and uncapped downhill loop; real exhaustive/scoring owners.
        let combinations = tuples_of_dofs(dofs, levels as u32);
        loop {
            let mut downhill = false;
            for combination in &combinations {
                let last = *clash_energy;
                if self.exhaustive_search(g, combination.clone(), clash_energy, solutions) {
                    return true;
                } else if *clash_energy < last - EPSILON {
                    downhill = true;
                }
            }
            if !downhill {
                break;
            }
        }
        false
    }

    fn fixed_reference_precision_cast(value: f32) -> i32 {
        // CoordGen❗✔️: int maxN = static_cast<int>(6 * getPrecision());
        // Behavior: fixed reference GCC14/x86-64 growSolutions at 0x3eb4f uses
        // mulss 6.0f, then 0x3eb5c cvttss2si32. Its indefinite result is INT_MIN
        // for NaN and values outside [-2^31,2^31); all other values truncate toward
        // zero. The caller retains the source maxN<1 clamp. This explicitly models
        // that pinned machine profile; C++ undefined conversions on other builds
        // remain qualified. Cost: constant-time conversion, no search policy change.
        if !value.is_finite() || !(-2147483648.0_f32..2147483648.0_f32).contains(&value) {
            i32::MIN
        } else {
            value as i32
        }
    }

    fn grow_solutions(
        &mut self,
        g: &mut Graph,
        all_scored: &mut std::collections::BTreeSet<Vec<u16>>,
        tier: &mut i32,
        growing: &mut std::collections::BTreeMap<Vec<u16>, f32>,
        solutions: &mut super::fragment::DofSolutions,
        best: &mut f32,
    ) -> bool {
        // CoordGen❗✔️: bool CoordgenMinimizer::growSolutions(
        // CoordGen❗✔️:     std::set<std::vector<short unsigned int>>& allScoredSolutions,
        // CoordGen❗✔️:     int& currentTier,
        // CoordGen❗✔️:     std::map<std::vector<short unsigned int>, float>& growingSolutions,
        // CoordGen❗✔️:     CoordgenDOFSolutions& solutions, float& bestScore)
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     std::map<std::vector<short unsigned int>, float> oldGrowingSolutions =
        // CoordGen❗✔️:         growingSolutions;
        // CoordGen❗✔️:     float bestScoreForRun = bestScore;
        // CoordGen❗✔️:     std::vector<std::pair<float, std::vector<short unsigned int>>>
        // CoordGen❗✔️:         bestSolutions;
        // CoordGen❗✔️:     bestSolutions.reserve(growingSolutions.size());
        // CoordGen❗✔️:     for (const auto& solution : growingSolutions) {
        // CoordGen❗✔️:         bestSolutions.emplace_back(solution.second, solution.first);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     sort(bestSolutions.begin(), bestSolutions.end());
        // CoordGen❗✔️:     growingSolutions.clear();
        // CoordGen❗✔️:     int maxN = static_cast<int>(6 * getPrecision());
        // CoordGen❗✔️:     if (maxN < 1) {
        // CoordGen❗✔️:         maxN = 1;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     int n = 0;
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (const auto& solution : bestSolutions) {
        // CoordGen❗✔️:         if (n > maxN) {
        // CoordGen❗✔️:             break;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         for (auto dof : solutions.getAllDofs()) {
        // CoordGen❗✔️:             if (dof->tier() > currentTier) {
        // CoordGen❗✔️:                 continue;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             solutions.loadSolution(solution.second);
        // CoordGen❗✔️:             for (int i = 1; i < dof->numberOfStates(); ++i) {
        // CoordGen❗✔️:                 dof->changeState();
        // CoordGen❗✔️:
        // CoordGen❗✔️:                 auto newSolution = solutions.getCurrentSolution();
        // CoordGen❗✔️:                 if (allScoredSolutions.find(newSolution) ==
        // CoordGen❗✔️:                     allScoredSolutions.end()) {
        // CoordGen❗✔️:                     float score = solutions.scoreCurrentSolution();
        // CoordGen❗✔️:                     if (score == REJECTED_SOLUTION_SCORE) {
        // CoordGen❗✔️:                         return false;
        // CoordGen❗✔️:                     }
        // CoordGen❗✔️:                     allScoredSolutions.insert(newSolution);
        // CoordGen❗✔️:                     if (score < bestScore) {
        // CoordGen❗✔️:                         bestScore = score;
        // CoordGen❗✔️:                     }
        // CoordGen❗✔️:                     if (score < bestScoreForRun &&
        // CoordGen❗✔️:                         score < REJECTED_SOLUTION_SCORE) {
        // CoordGen❗✔️:                         growingSolutions[newSolution] = score;
        // CoordGen❗✔️:                     }
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         n++;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     if (growingSolutions.empty() && currentTier < 5) {
        // CoordGen❗✔️:         currentTier += 3;
        // CoordGen❗✔️:         growingSolutions = oldGrowingSolutions;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     return true;
        // CoordGen❗✔️: }
        // Behavior/cost: same lexicographic state maps/set and score/state ranking, strict n>maxN, thresholds and tier+=3. Fixed-reference precision conversion is explicit below; arbitrary C++ undefined conversions and the independently callable NaN-sort domain remain qualified. Adapter production ranking is reviewed below. Same buffers and search cost.
        let previous = growing.clone();
        let best_for_run = *best;
        let mut ranked: Vec<(f32, Vec<u16>)> = Vec::with_capacity(growing.len());
        for (solution, &score) in growing.iter() {
            ranked.push((score, solution.clone()));
        }
        // Source pair<float, vector<ushort>> order. Reviewed adapter invariant:
        // search seeds a singleton; both strict score< tests guard every new
        // insertion, excluding NaN; empty-map restore retains the old invariant.
        // Thus a production ranked vector is non-NaN or singleton NaN, never a
        // mixed NaN comparison. Arbitrary independent private inputs have no
        // such proof; this is not a generic guarantee for invalid comparators.
        ranked.sort_unstable_by(|a, b| {
            if a.0 < b.0 {
                std::cmp::Ordering::Less
            } else if b.0 < a.0 {
                std::cmp::Ordering::Greater
            } else {
                a.1.cmp(&b.1)
            }
        });
        growing.clear();
        let mut max_n = Self::fixed_reference_precision_cast(6.0_f32 * self.precision);
        if max_n < 1 {
            max_n = 1;
        }
        let mut n = 0;
        for (_, solution) in ranked {
            if n > max_n {
                break;
            }
            for di in 0..solutions.all_dofs.len() {
                let d = solutions.all_dofs[di];
                if g.dofs[d].tier() > *tier {
                    continue;
                }
                solutions.load_solution(&solution, &mut g.dofs);
                let mut i = 1;
                while i < g.dofs[d].number_of_states(&g.fragments) {
                    g.dofs[d].change_state(&g.fragments);
                    let new = solutions.current_solution(&g.dofs);
                    if !all_scored.contains(&new) {
                        let score = self.score_solution(g, solutions);
                        if score == super::fragment::REJECTED_SOLUTION_SCORE {
                            return false;
                        }
                        all_scored.insert(new.clone());
                        if score < *best {
                            *best = score;
                        }
                        if score < best_for_run && score < super::fragment::REJECTED_SOLUTION_SCORE
                        {
                            growing.insert(new, score);
                        }
                    }
                    i += 1;
                }
            }
            n += 1;
        }
        if growing.is_empty() && *tier < 5 {
            *tier += 3;
            *growing = previous;
        }
        true
    }

    fn search(
        &mut self,
        g: &mut Graph,
        mut tier: i32,
        solutions: &mut super::fragment::DofSolutions,
    ) -> bool {
        // CoordGen✔️✔️: bool CoordgenMinimizer::runSearch(int tier, CoordgenDOFSolutions& solutions)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     std::map<std::vector<short unsigned int>, float> growingSolutions;
        // CoordGen✔️✔️:     std::set<std::vector<short unsigned int>> allScoredSolutions;
        // CoordGen✔️✔️:     float bestScore = solutions.scoreCurrentSolution();
        // CoordGen✔️✔️:     growingSolutions[solutions.getCurrentSolution()] = bestScore;
        // CoordGen✔️✔️:     int i = 0;
        // CoordGen✔️✔️:     bool hasValidSolution = true;
        // CoordGen✔️✔️:     do {
        // CoordGen✔️✔️: #ifdef DEBUG_MINIMIZATION_COORDINATES
        // CoordGen✔️✔️:         // store data from this minimization step to be written to a file later
        // CoordGen✔️✔️:         energy_list.push_back(solutions.scoreCurrentSolution());
        // CoordGen✔️✔️:         std::vector<sketcherMinimizerPointF> these_coordinates;
        // CoordGen✔️✔️:         for (auto atom : _atoms) {
        // CoordGen✔️✔️:             these_coordinates.push_back(atom->coordinates);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         all_coordinates.push_back(these_coordinates);
        // CoordGen✔️✔️: #endif
        // CoordGen✔️✔️:         ++i;
        // CoordGen✔️✔️:         hasValidSolution = growSolutions(
        // CoordGen✔️✔️:             allScoredSolutions, tier, growingSolutions, solutions, bestScore);
        // CoordGen✔️✔️:     } while ((hasValidSolution && !growingSolutions.empty()) && i < 100);
        // CoordGen✔️✔️:     std::pair<std::vector<short unsigned int>, float> bestSolution =
        // CoordGen✔️✔️:         solutions.findBestSolution();
        // CoordGen✔️✔️:     solutions.loadSolution(bestSolution.first);
        // CoordGen✔️✔️:     return bestSolution.second < clashEnergyThreshold;
        // CoordGen✔️✔️: }
        // Behavior/cost: same do-while first expansion even for initial good score, source limit100 and actual best cached solution load; inherits growSolutions qualifications.
        let mut growing = std::collections::BTreeMap::new();
        let mut all_scored = std::collections::BTreeSet::new();
        let mut best = self.score_solution(g, solutions);
        growing.insert(solutions.current_solution(&g.dofs), best);
        let mut i = 0;
        loop {
            i += 1;
            let valid = self.grow_solutions(
                g,
                &mut all_scored,
                &mut tier,
                &mut growing,
                solutions,
                &mut best,
            );
            if !(valid && !growing.is_empty() && i < 100) {
                break;
            }
        }
        let (solution, score) = solutions.find_best_solution();
        solutions.load_solution(&solution, &mut g.dofs);
        score < 10.0
    }

    fn flip_fragments(&mut self, g: &mut Graph, c: ComponentIndex, clash_energy: &mut f32) -> bool {
        // CoordGen✔️✔️: bool CoordgenMinimizer::flipFragments(sketcherMinimizerMolecule* molecule,
        // CoordGen✔️✔️:                                       float& clashE)
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     float bestResult = clashE;
        // CoordGen✔️✔️:     if (skipFlipFragments) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (bestResult < clashEnergyThreshold) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     vector<CoordgenFragmentDOF *> dofs, onlyFlipDofs;
        // CoordGen✔️✔️:     vector<sketcherMinimizerFragment*> fragments = molecule->getFragments();
        // CoordGen✔️✔️:     reverse(fragments.begin(), fragments.end());
        // CoordGen✔️✔️:     for (auto fragment : fragments) {
        // CoordGen✔️✔️:         if (!fragment->fixed) {
        // CoordGen✔️✔️:             for (auto dof : fragment->getDofs()) {
        // CoordGen✔️✔️:                 if (dof->numberOfStates() > 1) {
        // CoordGen✔️✔️:                     dofs.push_back(dof);
        // CoordGen✔️✔️:                     if (dof == *(fragment->getDofs().begin())) {
        // CoordGen✔️✔️:                         onlyFlipDofs.push_back(dof);
        // CoordGen✔️✔️:                     }
        // CoordGen✔️✔️:                 }
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     CoordgenDOFSolutions solutions(this, molecule, dofs);
        // CoordGen✔️✔️:     bool cleanPose = runSearch(0, solutions);
        // CoordGen✔️✔️:     //  if (!cleanPose) cleanPose = runSearch(6, solutions);
        // CoordGen✔️✔️:     buildMoleculeFromFragments(molecule, false);
        // CoordGen✔️✔️:     return cleanPose;
        // CoordGen✔️✔️: }
        // Behavior/cost: same reversed fragment list, source DOF tiers and unused onlyFlip collection, source clashEnergy reference is not updated by this body; actual search+rebuild.
        let best = *clash_energy;
        if self.skip_flip_fragments {
            return true;
        }
        if best < 10.0 {
            return true;
        }
        let mut dofs = Vec::new();
        let mut only_flip_dofs = Vec::new();
        let mut fragments = g.components[c.0].fragments.clone();
        fragments.reverse();
        for f in fragments {
            if !g.fragments[f].fixed {
                for &d in &g.fragments[f].dofs {
                    if g.dofs[d].number_of_states(&g.fragments) > 1 {
                        dofs.push(d);
                        if Some(&d) == g.fragments[f].dofs.first() {
                            only_flip_dofs.push(d);
                        }
                    }
                }
            }
        }
        let mut solutions = super::fragment::DofSolutions::new(c, dofs);
        let clean = self.search(g, 0, &mut solutions);
        self.build_molecule_from_fragments(g, c, false);
        clean
    }
}

impl Minimizer {
    fn push_interaction(&mut self, interaction: Interaction) -> InteractionIndex {
        let index = self.interaction_arena.insert(interaction);
        self.interactions.push(index);
        index
    }
}

impl Minimizer {
    pub fn add_extra_interaction(&mut self, c: ComponentIndex, interaction: Interaction) {
        // CoordGen❗✔️: /* store extra interaction to be used when minimizing molecule.
        // CoordGen❗✔️:  cis amides constraints are an example as they need 3d coordinates
        // CoordGen❗✔️:  to be detected */
        // CoordGen❗✔️: void CoordgenMinimizer::addExtraInteraction(
        // CoordGen❗✔️:     sketcherMinimizerMolecule* molecule,
        // CoordGen❗✔️:     sketcherMinimizerInteraction* interaction)
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     _extraInteractionsOfMolecule[molecule].push_back(interaction);
        // CoordGen❗✔️: }
        // Behavior/cost: same extra-map ownership reference and append, no immediate registration. Source later clear leaves dangling map pointers; typed stale-slot behavior remains open beyond adapter-reachable lifecycle.
        let i = self.interaction_arena.insert(interaction);
        self.extra_by_component.entry(c).or_default().push(i);
    }
    pub fn avoid_clashes_of_molecule(
        &mut self,
        g: &mut Graph,
        c: ComponentIndex,
        extra: &[InteractionIndex],
    ) -> bool {
        // CoordGen❗✔️: bool CoordgenMinimizer::avoidClashesOfMolecule(
        // CoordGen❗✔️:     sketcherMinimizerMolecule* molecule,
        // CoordGen❗✔️:     const std::vector<sketcherMinimizerInteraction*>& extraInteractions)
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     clearInteractions();
        // CoordGen❗✔️:     addClashInteractionsOfMolecule(molecule, false);
        // CoordGen❗✔️:     addPeptideBondInversionConstraintsOfMolecule(molecule);
        // CoordGen❗✔️:     for (sketcherMinimizerInteraction* interaction : extraInteractions) {
        // CoordGen❗✔️:         _interactions.push_back(interaction);
        // CoordGen❗✔️:         _extraInteractions.push_back(interaction);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     for (auto interaction : _extraInteractionsOfMolecule[molecule]) {
        // CoordGen❗✔️:         _extraInteractions.push_back(interaction);
        // CoordGen❗✔️:         _interactions.push_back(interaction);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     bool scoreResidueInteractions = true;
        // CoordGen❗✔️:     bool doNotComputeForces = true;
        // CoordGen❗✔️:     float clashE =
        // CoordGen❗✔️:         scoreClashes(molecule, scoreResidueInteractions, doNotComputeForces);
        // CoordGen❗✔️:     bool cleanPose = flipFragments(molecule, clashE);
        // CoordGen❗✔️:     if (!cleanPose) {
        // CoordGen❗✔️:         avoidTerminalClashes(molecule, clashE);
        // CoordGen❗✔️:         molecule->requireMinimization();
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     if (molecule->minimizationIsRequired()) {
        // CoordGen❗✔️:         minimizeMolecule(molecule);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     return cleanPose;
        // CoordGen❗✔️: }
        // Behavior/cost: same clear/setup/extra ordering, actual scoring/search/terminal/minimize bodies, and cleanPose returned independently. Peptide order uses actual Atom addresses; cross-build undefined precision conversion and retained extra-map stale refs remain qualified.
        self.clear_interactions();
        self.add_clash_interactions(g, c, false);
        self.add_peptide_bond_inversion_constraints(g, c);
        for &i in extra {
            self.interactions.push(i);
            self.extra_interactions.push(i);
        }
        let count = self.extra_by_component.entry(c).or_default().len();
        for j in 0..count {
            let i = self.extra_by_component[&c][j];
            self.extra_interactions.push(i);
            self.interactions.push(i);
        }
        let mut clash = self.score_clashes(g, c, true, true);
        let clean = self.flip_fragments(g, c, &mut clash);
        if !clean {
            self.avoid_terminal_clashes(g, c, &mut clash);
            g.components[c.0].require_minimization = true;
        }
        if g.components[c.0].require_minimization {
            self.minimize_molecule(g, c);
        }
        clean
    }
    pub fn avoid_clashes(&mut self, g: &mut Graph) -> bool {
        // CoordGen✔️✔️: bool CoordgenMinimizer::avoidClashes()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     bool allCleanPoses = true;
        // CoordGen✔️✔️:     if (skipAvoidClashes) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (sketcherMinimizerMolecule* molecule : m_molecules) {
        // CoordGen✔️✔️:         auto cleanPose = avoidClashesOfMolecule(molecule);
        // CoordGen✔️✔️:         allCleanPoses = allCleanPoses && cleanPose;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return allCleanPoses;
        // CoordGen✔️✔️: }
        // Behavior/cost: same skip flag and every component call despite prior false; actual per-component owner, inherited qualifiers and traversal cost.
        let mut all_clean = true;
        if self.skip_avoid_clashes {
            return true;
        }
        for j in 0..self.components.len() {
            let c = self.components[j];
            let clean = self.avoid_clashes_of_molecule(g, c, &[]);
            all_clean = all_clean && clean;
        }
        all_clean
    }
    pub fn allocate_interaction(&mut self, interaction: Interaction) -> InteractionIndex {
        // Source new-expressions allocate extras before avoidClashes clears
        // registered interactions. This private owner preserves that lifetime.
        self.interaction_arena.insert(interaction)
    }
}
impl Drop for Minimizer {
    fn drop(&mut self) {
        // CoordGen✔️✔️: CoordgenMinimizer::~CoordgenMinimizer()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     clearInteractions();
        // CoordGen✔️✔️: }
        // Behavior/cost: same registered interaction destruction. Detached
        // arenas naturally release their backing storage on owner destruction.
        self.clear_interactions();
    }
}
