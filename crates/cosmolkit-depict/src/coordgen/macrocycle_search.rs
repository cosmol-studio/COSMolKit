//! Cyclic macrocycle search/recursive engine group; not yet exposed.
use super::graph::{AtomIndex, Graph, RingIndex};
use super::macrocycle::{self, PathConstraints, PathRestraints};
use super::maths::Point;
use super::polyomino::{Polyomino, Vertex};
use std::collections::BTreeMap;

pub(super) struct MacrocycleBuilder {
    pub precision: f32,
    pub force_open: bool,
    pub legacy_search: bool,
}
impl MacrocycleBuilder {
    pub fn score_path_restraints(
        &self,
        restraints: &PathRestraints,
        p: &mut Polyomino,
        path: &[Vertex],
        neighbors: &[i32],
        start: usize,
    ) -> i32 {
        // CoordGen✔️✔️: int CoordgenMacrocycleBuilder::scorePathRestraints(pathRestraints& pr,
        // CoordGen✔️✔️:                                                    Polyomino& p,
        // CoordGen✔️✔️:                                                    vector<vertexCoords>& path,
        // CoordGen✔️✔️:                                                    vector<int>& neighborNs,
        // CoordGen✔️✔️:                                                    int& startI) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     int score = 0;
        // CoordGen✔️✔️:     set<vertexCoords> usedSubstituentCoordinates;
        // CoordGen✔️✔️:     for (int heteroAtom : pr.heteroAtoms) {
        // CoordGen✔️✔️:         int counter = (heteroAtom + startI) % neighborNs.size();
        // CoordGen✔️✔️:         if (neighborNs[counter] == 1) {
        // CoordGen✔️✔️:             score -= HETEROATOM_RESTRAINT; // heteroatom placed towards outside
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (unsigned int i = 0; i < pr.substitutedAtoms.size(); i++) {
        // CoordGen✔️✔️:         int counter =
        // CoordGen✔️✔️:             (pr.substitutedAtoms[i].first + startI) % neighborNs.size();
        // CoordGen✔️✔️:         if (neighborNs[counter] == 2) {
        // CoordGen❗✔️:             score -= SUBSTITUTED_ATOM_RESTRAINT *
        // CoordGen✔️✔️:                      pr.substitutedAtoms[i]
        // CoordGen✔️✔️:                          .second; // substituted atoms placed towards inside
        // CoordGen✔️✔️:             vertexCoords substituentsCoordinates =
        // CoordGen✔️✔️:                 p.coordinatesOfSubstituent(path[i]);
        // CoordGen✔️✔️:             if (usedSubstituentCoordinates.find(substituentsCoordinates) !=
        // CoordGen✔️✔️:                 usedSubstituentCoordinates.end()) {
        // CoordGen✔️✔️:                 score -= SUBSTITUENTS_TO_SAME_VERTEX_RESTRAINT;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (find(path.begin(), path.end(), substituentsCoordinates) !=
        // CoordGen✔️✔️:                 path.end()) {
        // CoordGen✔️✔️:                 // substituent would clash with path
        // CoordGen✔️✔️:                 score -= SUBSTITUENT_CLASH_WITH_PATH_RESTRAINT;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             usedSubstituentCoordinates.insert(substituentsCoordinates);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return score;
        // CoordGen✔️✔️: }
        // Behavior: exact source index i (not counter), order and broken-set walks.
        // Signed overflow remains source-undefined; wrapping is qualified there.
        // Cost: source linear contour search and logarithmic source-shaped tree.
        let mut score = 0i32;
        let mut used = super::vertex_scoring::UsedSubstituents::new();
        for &hetero in &restraints.hetero_atoms {
            let counter = (hetero + start) % neighbors.len();
            if neighbors[counter] == 1 {
                score = score.wrapping_sub(1);
            }
        }
        for (i, &(atom, count)) in restraints.substituted_atoms.iter().enumerate() {
            let counter = (atom + start) % neighbors.len();
            if neighbors[counter] == 2 {
                score = score.wrapping_sub(10i32.wrapping_mul(count));
                let point = p.coordinates_of_substituent(path[i]);
                if used.contains(point) {
                    score = score.wrapping_sub(200);
                }
                if path.contains(&point) {
                    score = score.wrapping_sub(400);
                }
                used.insert(point);
            }
        }
        score
    }

    pub fn new_macrocycle(
        &self,
        g: &mut Graph,
        ring: RingIndex,
        atoms: &[AtomIndex],
    ) -> Vec<Point> {
        // CoordGen❗✔️: vector<sketcherMinimizerPointF> CoordgenMacrocycleBuilder::newMacrocycle(
        // CoordGen❗✔️:     sketcherMinimizerRing* ring, vector<sketcherMinimizerAtom*> atoms) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     // TODO the coordinates should be built on the returned vector, never saved
        // CoordGen❗✔️:     // to the atoms in atoms.
        // CoordGen❗✔️:     int natoms = static_cast<int>(atoms.size());
        // CoordGen❗✔️:     Polyomino p;
        // CoordGen❗✔️:     p.buildWithVerticesN(natoms);
        // CoordGen❗✔️:     vector<Polyomino> pols;
        // CoordGen❗✔️:     pols.push_back(p);
        // CoordGen❗✔️:     vector<Polyomino> squarePols = buildSquaredShapes(natoms);
        // CoordGen❗✔️:     for (unsigned int i = 0; i < squarePols.size(); i++) {
        // CoordGen❗✔️:         assert(squarePols[i].getPath().size() == atoms.size());
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     pols.reserve(pols.size() + squarePols.size());
        // CoordGen❗✔️:     pols.insert(pols.end(), squarePols.begin(), squarePols.end());
        // CoordGen❗✔️:     pols = removeDuplicates(pols);
        // CoordGen❗✔️:     bool found = false;
        // CoordGen❗✔️:     pathRestraints pr = getPathRestraints(atoms);
        // CoordGen❗✔️:     pathConstraints pc = getPathConstraints(atoms);
        // CoordGen❗✔️:     int scoreOfChosen = PATH_FAILED;
        // CoordGen❗✔️:     int startOfChosen = 0;
        // CoordGen❗✔️:     int bestStart = 0;
        // CoordGen❗✔️:     int bestScore = PATH_FAILED;
        // CoordGen❗✔️:     Polyomino chosenP = pols[0];
        // CoordGen❗✔️:     int acceptableScore = acceptableShapeScore(natoms);
        // CoordGen❗✔️:     int checkedMacrocycles = 0;
        // CoordGen❗✔️:     if (!m_forceOpenMacrocycles) {
        // CoordGen❗✔️:         do {
        // CoordGen❗✔️:             int bestP = 0;
        // CoordGen❗✔️:             found = matchPolyominoes(pols, pc, pr, bestP, bestScore, bestStart,
        // CoordGen❗✔️:                                      checkedMacrocycles);
        // CoordGen❗✔️:             if (bestScore > scoreOfChosen) {
        // CoordGen❗✔️:                 startOfChosen = bestStart;
        // CoordGen❗✔️:                 scoreOfChosen = bestScore;
        // CoordGen❗✔️:                 chosenP = pols[bestP];
        // CoordGen❗✔️:                 if (bestScore > acceptableScore) {
        // CoordGen❗✔️:                     break;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             if (checkedMacrocycles > MAX_MACROCYCLES) {
        // CoordGen❗✔️:                 break;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:
        // CoordGen❗✔️:             pols = listOfEquivalents(pols);
        // CoordGen❗✔️:             pols = removeDuplicates(pols);
        // CoordGen❗✔️:
        // CoordGen❗✔️:         } while (!pols.empty());
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     if (found) {
        // CoordGen❗✔️:         vector<vertexCoords> path = chosenP.getPath();
        // CoordGen❗✔️:
        // CoordGen❗✔️:         writePolyominoCoordinates(path, atoms, startOfChosen);
        // CoordGen❗✔️:         if (!chosenP.pentagonVertices.empty()) {
        // CoordGen❗✔️:             atoms.at(0)->molecule->requireMinimization();
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     } else { // could not find a shape. fallback methods
        // CoordGen❗✔️:
        // CoordGen❗✔️:         if (!openCycleAndGenerateCoords(ring)) {
        // CoordGen❗✔️:             vector<sketcherMinimizerPointF> coords =
        // CoordGen❗✔️:                 CoordgenFragmentBuilder::listOfCoordinatesFromListofRingAtoms(
        // CoordGen❗✔️:                     atoms);
        // CoordGen❗✔️:             int i = 0;
        // CoordGen❗✔️:             for (sketcherMinimizerAtom* atom : atoms) {
        // CoordGen❗✔️:                 atom->setCoordinates(coords[i]);
        // CoordGen❗✔️:                 ++i;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         atoms.at(0)->molecule->requireMinimization();
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     vector<sketcherMinimizerPointF> coordinates;
        // CoordGen❗✔️:     coordinates.reserve(atoms.size());
        // CoordGen❗✔️:     for (sketcherMinimizerAtom* atom : atoms) {
        // CoordGen❗✔️:         coordinates.push_back(atom->getCoordinates());
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     return coordinates;
        // CoordGen❗✔️: }
        // CoordGen 3.0.2 search order, thresholds and last-batch fallback are
        // preserved in legacy mode. Both modes share scoring and placement.
        let count = atoms.len() as i32;
        let mut p = Polyomino::default();
        p.build_with_vertices_n(count);
        let mut pols = vec![p];
        let mut square = macrocycle::build_squared_shapes(count);
        for p in &mut square {
            assert_eq!(p.get_path().len(), atoms.len());
        }
        pols.reserve(square.len());
        pols.extend(square);
        pols = macrocycle::remove_duplicates(&mut pols);
        let mut found = false;
        let restraints = macrocycle::path_restraints(g, atoms);
        let constraints = macrocycle::path_constraints(g, atoms);
        let mut chosen_score = -1000;
        let mut chosen_start = 0;
        let mut best_start = 0;
        let mut best_score = -1000;
        let mut chosen = pols[0].clone();
        let acceptable = macrocycle::acceptable_shape_score(count);
        let mut checked = 0;
        if !self.force_open {
            loop {
                let mut best_p = 0;
                found = self.match_polyominoes(
                    &mut pols,
                    &constraints,
                    &restraints,
                    &mut best_p,
                    &mut best_score,
                    &mut best_start,
                    &mut checked,
                );
                if best_score > chosen_score {
                    chosen_start = best_start;
                    chosen_score = best_score;
                    chosen = pols[best_p].clone();
                    // Intentional CK improvement (Ameyanagi/COSMolKit c753835e).
                    // A valid path only incurs penalties. Zero cannot be beaten,
                    // and ties never replace the chosen shape. Upstream returns
                    // before counting this match, so equivalent batches can bypass
                    // the budget. A later failed batch can also overwrite found.
                    if best_score > acceptable || (!self.legacy_search && best_score == 0) {
                        break;
                    }
                }
                if checked > 40 {
                    break;
                }
                pols = macrocycle::list_of_equivalents(&mut pols);
                pols = macrocycle::remove_duplicates(&mut pols);
                if pols.is_empty() {
                    break;
                }
            }
        }
        if found {
            let path = chosen.get_path();
            macrocycle::write_polyomino_coordinates(g, &path, atoms, chosen_start as usize);
            if !chosen.pentagon_vertices.is_empty() {
                let c = g.atoms[atoms[0].0]
                    .component
                    .expect("source macrocycle component");
                g.components[c.0].require_minimization = true;
            }
        } else {
            if !self.open_cycle_and_generate_coordinates(g, ring) {
                let coordinates = super::fragment_builder::regular_polygon(atoms);
                for (i, &a) in atoms.iter().enumerate() {
                    g.atoms[a.0].set_coordinates(coordinates[i]);
                }
            }
            let c = g.atoms[atoms[0].0]
                .component
                .expect("source macrocycle component");
            g.components[c.0].require_minimization = true;
        }
        let mut coordinates = Vec::with_capacity(atoms.len());
        for &a in atoms {
            coordinates.push(g.atoms[a.0].coordinates);
        }
        coordinates
    }
    pub fn open_cycle_and_generate_coordinates(&self, g: &mut Graph, ring: RingIndex) -> bool {
        // CoordGen❗✔️: bool CoordgenMacrocycleBuilder::openCycleAndGenerateCoords(
        // CoordGen❗✔️:     sketcherMinimizerRing* ring) const // generate coordinates of whole fragment
        // CoordGen❗✔️:                                        // by opening one bond of the macrocycle
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     map<sketcherMinimizerAtom*, sketcherMinimizerAtom*> atomMap;
        // CoordGen❗✔️:     sketcherMinimizer min(getPrecision());
        // CoordGen❗✔️:     min.setSkipMinimization(true);
        // CoordGen❗✔️:     min.setForceOpenMacrocycles(true);
        // CoordGen❗✔️:     sketcherMinimizerBond* bondToBreak = findBondToOpen(ring);
        // CoordGen❗✔️:     if (!bondToBreak) {
        // CoordGen❗✔️:         return false;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     auto* minMol = new sketcherMinimizerMolecule;
        // CoordGen❗✔️:     sketcherMinimizerAtom* a = ring->_atoms[0];
        // CoordGen❗✔️:     // vector<sketcherMinimizerAtom*> atoms = a->getFragment()->getAtoms();
        // CoordGen❗✔️:     vector<sketcherMinimizerAtom*> atoms = a->molecule->getAtoms();
        // CoordGen❗✔️:     for (sketcherMinimizerAtom* at : atoms) {
        // CoordGen❗✔️:         if (at->isResidue()) {
        // CoordGen❗✔️:             continue;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         auto* new_at = new sketcherMinimizerAtom;
        // CoordGen❗✔️:         atomMap[at] = new_at;
        // CoordGen❗✔️:         new_at->templateCoordinates = at->coordinates;
        // CoordGen❗✔️:         new_at->coordinates = at->coordinates;
        // CoordGen❗✔️:         new_at->atomicNumber = at->atomicNumber;
        // CoordGen❗✔️:         new_at->_generalUseN = at->_generalUseN;
        // CoordGen❗✔️:         new_at->molecule = minMol;
        // CoordGen❗✔️:         new_at->_implicitHs = at->_implicitHs;
        // CoordGen❗✔️:         minMol->_atoms.push_back(new_at);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     //  vector<sketcherMinimizerBond*> bonds = a->getFragment()->getBonds();
        // CoordGen❗✔️:     vector<sketcherMinimizerBond*> bonds = a->molecule->getBonds();
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (sketcherMinimizerBond* bo : bonds) {
        // CoordGen❗✔️:         if (bo == bondToBreak || bo->isResidueInteraction()) {
        // CoordGen❗✔️:             continue;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         auto* new_bo = new sketcherMinimizerBond;
        // CoordGen❗✔️:         new_bo->bondOrder = bo->bondOrder;
        // CoordGen❗✔️:         new_bo->startAtom = atomMap[bo->startAtom];
        // CoordGen❗✔️:         new_bo->endAtom = atomMap[bo->endAtom];
        // CoordGen❗✔️:         new_bo->isZ = bo->isZ;
        // CoordGen❗✔️:         new_bo->m_ignoreZE = bo->m_ignoreZE;
        // CoordGen❗✔️:         minMol->_bonds.push_back(new_bo);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     min.initialize(minMol);
        // CoordGen❗✔️:     min.findFragments();
        // CoordGen❗✔️:     min.buildFromFragments(true);
        // CoordGen❗✔️:     auto* brokenBond = new sketcherMinimizerBond;
        // CoordGen❗✔️:     brokenBond->bondOrder = bondToBreak->bondOrder;
        // CoordGen❗✔️:     brokenBond->startAtom = atomMap[bondToBreak->startAtom];
        // CoordGen❗✔️:     brokenBond->endAtom = atomMap[bondToBreak->endAtom];
        // CoordGen❗✔️:     brokenBond->isZ = bondToBreak->isZ;
        // CoordGen❗✔️:     minMol->_bonds.push_back(brokenBond);
        // CoordGen❗✔️:     minMol->forceUpdateStruct(minMol->_atoms, minMol->_bonds, minMol->_rings);
        // CoordGen❗✔️:     std::vector<sketcherMinimizerInteraction*> extraInteractions;
        // CoordGen❗✔️:     extraInteractions.push_back(new sketcherMinimizerStretchInteraction(
        // CoordGen❗✔️:         brokenBond->startAtom, brokenBond->endAtom));
        // CoordGen❗✔️:     min.avoidClashesOfMolecule(minMol, extraInteractions);
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (sketcherMinimizerAtom* atom : atoms) {
        // CoordGen❗✔️:         sketcherMinimizerAtom* otherAtom = atomMap[atom];
        // CoordGen❗✔️:         if (otherAtom->rigid) {
        // CoordGen❗✔️:             atom->rigid = true;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         atom->setCoordinates(otherAtom->getCoordinates());
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     for (auto r : ring->getAtoms()[0]->fragment->getRings()) {
        // CoordGen❗✔️:         r->coordinatesGenerated = true;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     for (auto bondRing : bondToBreak->rings) {
        // CoordGen❗✔️:         if (!bondRing->isMacrocycle() && bondRing != ring) {
        // CoordGen❗✔️:             bondRing->coordinatesGenerated = false;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     delete brokenBond;
        // CoordGen❗✔️:     return true;
        // CoordGen❗✔️: }
        // Behavior/cost: actual source clone of selected component fields only (not whole Graph or borrowing workaround), recursive force-open/skip-minimization engine, re-added bond field quirk, true extra stretch/clash owner and original-order copyback/flags. No source-unlisted charge/fixed/3D fields are copied.
        let mut mapping = BTreeMap::new();
        let Some(break_bond) = macrocycle::find_bond_to_open(g, ring) else {
            return false;
        };
        let a = g.rings[ring].atoms[0];
        let c = g.atoms[a.0].component.expect("source ring component");
        let atoms = g.components[c.0].atoms.clone();
        let bonds = g.components[c.0].bonds.clone();
        let mut graph = Graph::default();
        let input = graph.add_component();
        for &old in &atoms {
            let new = graph.add_atom(input);
            mapping.insert(old, new);
            graph.atoms[new.0].template_coordinates = g.atoms[old.0].coordinates;
            graph.atoms[new.0].coordinates = g.atoms[old.0].coordinates;
            graph.atoms[new.0].atomic_number = g.atoms[old.0].atomic_number;
            graph.atoms[new.0].general_n = g.atoms[old.0].general_n;
            graph.atoms[new.0].implicit_hs = g.atoms[old.0].implicit_hs;
        }
        for b in bonds {
            if b == break_bond {
                continue;
            }
            let old = &g.bonds[b.0];
            let new = graph.add_bond(input, mapping[&old.start], mapping[&old.end]);
            graph.bonds[new.0].order = old.order;
            graph.bonds[new.0].is_z = old.is_z;
            graph.bonds[new.0].ignore_ze = old.ignore_ze;
        }
        let mut layout = super::engine::Engine::initialize(
            graph,
            input,
            self.precision,
            true,
            true,
            false,
            false,
        );
        layout.builder.macrocycles.legacy_search = self.legacy_search;
        layout.find_fragments();
        layout.build_from_fragments(true);
        let old = &g.bonds[break_bond.0];
        let broken = layout
            .graph
            .add_bond(input, mapping[&old.start], mapping[&old.end]);
        layout.graph.bonds[broken.0].order = old.order;
        layout.graph.bonds[broken.0].is_z = old.is_z;
        // Source deliberately does not copy m_ignoreZE onto the re-added bond.
        layout.graph.update_component(input);
        let start = layout.graph.bonds[broken.0].start;
        let end = layout.graph.bonds[broken.0].end;
        let extra = layout
            .minimizer
            .allocate_interaction(super::interactions::Interaction::stretch(start, end));
        layout
            .minimizer
            .avoid_clashes_of_molecule(&mut layout.graph, input, &[extra]);
        for &a in &atoms {
            let other = mapping[&a];
            if layout.graph.atoms[other.0].rigid {
                g.atoms[a.0].rigid = true;
            }
            g.atoms[a.0].set_coordinates(layout.graph.atoms[other.0].coordinates);
        }
        let f = g.atoms[g.rings[ring].atoms[0].0]
            .fragment
            .expect("source original ring fragment");
        for &r in &g.fragments[f].rings {
            g.rings[r].coordinates_generated = true;
        }
        for &r in &g.bonds[break_bond.0].rings {
            if !g.rings[r].is_macrocycle() && r != ring {
                g.rings[r].coordinates_generated = false;
            }
        }
        // Engine-owned detached bond payloads have no graph-dereferencing
        // destructor. The temporary broken bond is released with that local
        // owner at this return, after its last source use.
        true
    }
    fn score_path(
        &self,
        p: &mut Polyomino,
        path: &[Vertex],
        neighbors: &[i32],
        start: usize,
        constraints: &PathConstraints,
        restraints: &PathRestraints,
    ) -> i32 {
        // CoordGen❗✔️: int CoordgenMacrocycleBuilder::scorePath(Polyomino& p,
        // CoordGen❗✔️:                                          vector<vertexCoords>& path,
        // CoordGen❗✔️:                                          vector<int>& neighborNs, int& startI,
        // CoordGen❗✔️:                                          pathConstraints& pc,
        // CoordGen❗✔️:                                          pathRestraints& pr) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (!scorePathConstraints(pc, p, path, neighborNs, startI)) {
        // CoordGen❗✔️:         return PATH_FAILED;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     return scorePathRestraints(pr, p, path, neighborNs, startI);
        // CoordGen❗✔️: }
        // Behavior/cost: source constraint check followed by the implemented
        // restraint scorer, using the private source-shaped vertex tree.
        if !macrocycle::score_path_constraints(constraints, p, path, neighbors, start) {
            return -1000;
        }
        self.score_path_restraints(restraints, p, path, neighbors, start)
    }
    fn match_polyomino(
        &self,
        p: &mut Polyomino,
        constraints: &PathConstraints,
        restraints: &PathRestraints,
        best_start: &mut i32,
        best_score: &mut i32,
    ) -> bool {
        // CoordGen❗✔️: bool CoordgenMacrocycleBuilder::matchPolyomino(Polyomino& p,
        // CoordGen❗✔️:                                                pathConstraints& pc,
        // CoordGen❗✔️:                                                pathRestraints& pr,
        // CoordGen❗✔️:                                                int& bestStart,
        // CoordGen❗✔️:                                                int& bestScore) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     vector<vertexCoords> path = p.getPath();
        // CoordGen❗✔️:     vector<int> neighborNs = getVertexNeighborNs(p, path);
        // CoordGen❗✔️:     bestStart = 0;
        // CoordGen❗✔️:     bestScore = PATH_FAILED;
        // CoordGen❗✔️:     for (int startI = 0; startI < getLowestPeriod(neighborNs);
        // CoordGen❗✔️:          startI++) { // test starting from every vertex.
        // CoordGen❗✔️:         int score = scorePath(p, path, neighborNs, startI, pc, pr);
        // CoordGen❗✔️:         if (score > bestScore) {
        // CoordGen❗✔️:             bestScore = score;
        // CoordGen❗✔️:             bestStart = startI;
        // CoordGen❗✔️:             if (bestScore == 0) {
        // CoordGen❗✔️:                 break;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     return bestScore > PATH_FAILED;
        // CoordGen❗✔️: }
        // Behavior/cost: same repeated getLowestPeriod loop condition, strict first-score tie and zero shortcut; actual score path, no cached-period or scoring shortcut.
        let path = p.get_path();
        let neighbors = macrocycle::vertex_neighbor_ns(p, &path);
        *best_start = 0;
        *best_score = -1000;
        let mut start = 0;
        while start < macrocycle::lowest_period(&neighbors) {
            let score = self.score_path(p, &path, &neighbors, start, constraints, restraints);
            if score > *best_score {
                *best_score = score;
                *best_start = start as i32;
                if *best_score == 0 {
                    break;
                }
            }
            start += 1;
        }
        *best_score > -1000
    }
    fn match_polyominoes(
        &self,
        pols: &mut [Polyomino],
        constraints: &PathConstraints,
        restraints: &PathRestraints,
        best_p: &mut usize,
        best_score: &mut i32,
        best_start: &mut i32,
        checked: &mut i32,
    ) -> bool {
        // CoordGen❗✔️: bool CoordgenMacrocycleBuilder::matchPolyominoes(vector<Polyomino>& pols,
        // CoordGen❗✔️:                                                  pathConstraints& pc,
        // CoordGen❗✔️:                                                  pathRestraints& pr, int& bestP,
        // CoordGen❗✔️:                                                  int& bestScore, int& bestStart,
        // CoordGen❗✔️:                                                  int& checkedMacrocycles) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     bestStart = 0;
        // CoordGen❗✔️:     bestP = 0;
        // CoordGen❗✔️:     bestScore = PATH_FAILED;
        // CoordGen❗✔️:     int bestScoreOfThis = PATH_FAILED;
        // CoordGen❗✔️:     int bestStartOfThis = 0;
        // CoordGen❗✔️:     bool matched = false;
        // CoordGen❗✔️:     for (unsigned int i = 0; i < pols.size(); i++) {
        // CoordGen❗✔️:         if (matchPolyomino(pols[i], pc, pr, bestStartOfThis, bestScoreOfThis)) {
        // CoordGen❗✔️:             matched = true;
        // CoordGen❗✔️:             if (bestScoreOfThis > bestScore) {
        // CoordGen❗✔️:                 bestScore = bestScoreOfThis;
        // CoordGen❗✔️:                 bestStart = bestStartOfThis;
        // CoordGen❗✔️:                 bestP = i;
        // CoordGen❗✔️:                 if (bestScore == 0) {
        // CoordGen❗✔️:                     return true;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         if (checkedMacrocycles++ > MAX_MACROCYCLES) {
        // CoordGen❗✔️:             break;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     return matched;
        // CoordGen❗✔️: }
        // Behavior/cost: same source reset, candidate order, zero early return before counter increment and postincrement >40 guard; not a new cutoff.
        *best_start = 0;
        *best_p = 0;
        *best_score = -1000;
        let mut this_score = -1000;
        let mut this_start = 0;
        let mut matched = false;
        for (i, p) in pols.iter_mut().enumerate() {
            if self.match_polyomino(p, constraints, restraints, &mut this_start, &mut this_score) {
                matched = true;
                if this_score > *best_score {
                    *best_score = this_score;
                    *best_start = this_start;
                    *best_p = i;
                    if *best_score == 0 {
                        return true;
                    }
                }
            }
            let before = *checked;
            *checked += 1;
            if before > 40 {
                break;
            }
        }
        matched
    }
    pub fn precision(&self) -> f32 {
        // CoordGen❗✔️: float CoordgenMacrocycleBuilder::getPrecision() const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     return m_precision;
        // CoordGen❗✔️: }
        // Behavior/cost: same scalar read, constant cost.
        self.precision
    }
    pub fn set_precision(&mut self, precision: f32) {
        // CoordGen❗✔️: void CoordgenMacrocycleBuilder::setPrecision(float f)
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     m_precision = f;
        // CoordGen❗✔️: }
        // Behavior/cost: same unchecked scalar store, constant cost.
        self.precision = precision;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn actual_eighteen_vertex_restraint_scoring_uses_source_tree() {
        let mut p = Polyomino::default();
        p.build_skewed_box_shape(2, 3, false);
        let path = p.get_path();
        assert_eq!(path.len(), 18);
        let neighbors = macrocycle::vertex_neighbor_ns(&mut p, &path);
        let restraints = PathRestraints {
            hetero_atoms: Vec::new(),
            substituted_atoms: (0..18).map(|i| (i, 1)).collect(),
        };
        let inward: Vec<_> = path
            .iter()
            .zip(&neighbors)
            .filter(|(_, n)| **n == 2)
            .map(|(&v, _)| p.coordinates_of_substituent(v))
            .collect();
        let a = Vertex::new(0, 0, -1);
        let b = Vertex::new(0, 1, -2);
        let c = Vertex::new(1, 2, -2);
        let d = Vertex::new(1, 1, -1);
        assert_eq!(inward, [a, a, b, c, c, d]);
        assert_eq!(
            MacrocycleBuilder {
                precision: 0.01,
                force_open: false,
                legacy_search: false,
            }
            .score_path_restraints(&restraints, &mut p, &path, &neighbors, 0),
            -460
        );
    }
}
