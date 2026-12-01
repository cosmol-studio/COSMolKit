//! Source final stereo display and pseudo-Z traversal.
use super::graph::{AtomIndex, ComponentIndex, Graph};
use std::collections::VecDeque;

pub(super) fn assign_pseudo_z(g: &mut Graph, components: &[ComponentIndex]) {
    // CoordGen✔️✔️: void sketcherMinimizer::assignPseudoZ()
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (sketcherMinimizerMolecule* mol : m_molecules) {
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:             a->_generalUseVisited = false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerAtom* lastAtom = nullptr;
    // CoordGen✔️✔️:         bool finished = false;
    // CoordGen✔️✔️:         while (!finished) {
    // CoordGen✔️✔️:             lastAtom = nullptr;
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:                 if (!a->_generalUseVisited) {
    // CoordGen✔️✔️:                     lastAtom = a;
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (lastAtom) {
    // CoordGen✔️✔️:                 queue<sketcherMinimizerAtom*> q;
    // CoordGen✔️✔️:                 q.push(lastAtom);
    // CoordGen✔️✔️:                 while (!q.empty()) {
    // CoordGen✔️✔️:                     lastAtom = q.front();
    // CoordGen✔️✔️:                     q.pop();
    // CoordGen✔️✔️:                     lastAtom->_generalUseVisited = true;
    // CoordGen✔️✔️:                     for (unsigned int i = 0; i < lastAtom->neighbors.size();
    // CoordGen✔️✔️:                          i++) {
    // CoordGen✔️✔️:                         if (lastAtom->neighbors[i]->_generalUseVisited) {
    // CoordGen✔️✔️:                             continue;
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                         float Z = lastAtom->m_pseudoZ;
    // CoordGen✔️✔️:                         sketcherMinimizerBond* b = lastAtom->bonds[i];
    // CoordGen✔️✔️:                         if (b->hasStereochemistryDisplay) {
    // CoordGen✔️✔️:                             if (b->isWedge) {
    // CoordGen✔️✔️:                                 if ((b->startAtom == lastAtom &&
    // CoordGen✔️✔️:                                      !b->isReversed) ||
    // CoordGen✔️✔️:                                     (b->endAtom == lastAtom && b->isReversed)) {
    // CoordGen✔️✔️:                                     Z += 1.f;
    // CoordGen✔️✔️:                                 } else if ((b->startAtom == lastAtom &&
    // CoordGen✔️✔️:                                             b->isReversed) ||
    // CoordGen✔️✔️:                                            (b->endAtom == lastAtom &&
    // CoordGen✔️✔️:                                             !b->isReversed)) {
    // CoordGen✔️✔️:                                     Z -= 1.f;
    // CoordGen✔️✔️:                                 }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                             } else {
    // CoordGen✔️✔️:                                 if ((b->startAtom == lastAtom &&
    // CoordGen✔️✔️:                                      !b->isReversed) ||
    // CoordGen✔️✔️:                                     (b->endAtom == lastAtom && b->isReversed)) {
    // CoordGen✔️✔️:                                     Z -= 1.f;
    // CoordGen✔️✔️:                                 } else if ((b->startAtom == lastAtom &&
    // CoordGen✔️✔️:                                             b->isReversed) ||
    // CoordGen✔️✔️:                                            (b->endAtom == lastAtom &&
    // CoordGen✔️✔️:                                             !b->isReversed)) {
    // CoordGen✔️✔️:                                     Z += 1.f;
    // CoordGen✔️✔️:                                 }
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                         lastAtom->neighbors[i]->m_pseudoZ = Z;
    // CoordGen✔️✔️:                         q.push(lastAtom->neighbors[i]);
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             } else {
    // CoordGen✔️✔️:                 finished = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same first unvisited seed, pop-time visited writes, per-neighbor pseudo-Z read and duplicate queue behavior; no graph clone, same queue and source traversal.
    for &c in components {
        for &a in &g.components[c.0].atoms {
            g.atoms[a.0].general_visited = false;
        }
        loop {
            let start = g.components[c.0]
                .atoms
                .iter()
                .copied()
                .find(|a| !g.atoms[a.0].general_visited);
            let Some(start) = start else {
                break;
            };
            let mut q = VecDeque::from([start]);
            while let Some(a) = q.pop_front() {
                g.atoms[a.0].general_visited = true;
                for i in 0..g.atoms[a.0].neighbors.len() {
                    let n = g.atoms[a.0].neighbors[i];
                    if g.atoms[n.0].general_visited {
                        continue;
                    }
                    let mut z = g.atoms[a.0].pseudo_z;
                    let bond = &g.bonds[g.atoms[a.0].bonds[i].0];
                    if bond.stereochemistry_display {
                        if bond.is_wedge {
                            if (bond.start == a && !bond.is_reversed)
                                || (bond.end == a && bond.is_reversed)
                            {
                                z += 1.0;
                            } else if (bond.start == a && bond.is_reversed)
                                || (bond.end == a && !bond.is_reversed)
                            {
                                z -= 1.0;
                            }
                        } else {
                            if (bond.start == a && !bond.is_reversed)
                                || (bond.end == a && bond.is_reversed)
                            {
                                z -= 1.0;
                            } else if (bond.start == a && bond.is_reversed)
                                || (bond.end == a && !bond.is_reversed)
                            {
                                z += 1.0;
                            }
                        }
                    }
                    g.atoms[n.0].pseudo_z = z;
                    q.push_back(n);
                }
            }
        }
    }
}

pub(super) fn write_stereochemistry(
    g: &mut Graph,
    atoms: &[AtomIndex],
    components: &[ComponentIndex],
) {
    // CoordGen✔️✔️: void sketcherMinimizer::writeStereoChemistry()
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : m_atoms) {
    // CoordGen✔️✔️:         if (a->hasStereochemistrySet) {
    // CoordGen✔️✔️:             a->writeStereoChemistry();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     assignPseudoZ();
    // CoordGen✔️✔️: }
    // Behavior/cost: same actual atom stereo owner then pseudo-Z helper; atom/CIP comparisons use actual stable object addresses, same source call order.
    for &a in atoms {
        if g.atoms[a.0].has_stereochemistry_set {
            g.write_stereochemistry(a);
        }
    }
    assign_pseudo_z(g, components);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn wedge_pseudo_z_follows_endpoint_and_reversal() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        let bond = g.add_bond(c, a, b);
        g.update_component(c);
        g.bonds[bond.0].stereochemistry_display = true;
        g.bonds[bond.0].is_wedge = true;
        assign_pseudo_z(&mut g, &[c]);
        assert_eq!(g.atoms[b.0].pseudo_z, 1.0);
        g.bonds[bond.0].is_reversed = true;
        assign_pseudo_z(&mut g, &[c]);
        assert_eq!(g.atoms[b.0].pseudo_z, -1.0);
    }
}
