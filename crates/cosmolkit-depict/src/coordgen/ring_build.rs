//! Source ring construction and its recursive macrocycle/engine integration.
use super::fragment_builder as helpers;
use super::graph::{FragmentIndex, Graph, RingIndex};
use super::macrocycle_search::MacrocycleBuilder;

pub(super) struct FragmentBuilder {
    pub even_angles: bool,
    pub macrocycles: MacrocycleBuilder,
}
impl FragmentBuilder {
    pub fn new(precision: f32, force_open: bool, even_angles: bool) -> Self {
        // The source outer constructor initializes all three values before
        // invoking the fragment or macrocycle builder.
        Self {
            even_angles,
            macrocycles: MacrocycleBuilder {
                precision,
                force_open,
                legacy_search: false,
            },
        }
    }
    pub fn initialize_coordinates(&self, g: &mut Graph, f: FragmentIndex) {
        // CoordGen❗✔️: void CoordgenFragmentBuilder::initializeCoordinates(
        // CoordGen❗✔️:     sketcherMinimizerFragment* fragment) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     assert(!fragment->getAtoms().empty());
        // CoordGen❗✔️:     buildFragment(fragment);
        // CoordGen❗✔️:     fragment->storeCoordinateInformation();
        // CoordGen❗✔️: }
        // Behavior/cost: same precondition, actual whole fragment build and source coordinate storage; no placeholder result.
        assert!(!g.fragments[f].atoms.is_empty());
        self.build_fragment(g, f);
        g.store_fragment_coordinates(f);
    }
    fn build_fragment(&self, g: &mut Graph, f: FragmentIndex) {
        // CoordGen❗✔️: void CoordgenFragmentBuilder::buildFragment(
        // CoordGen❗✔️:     sketcherMinimizerFragment* fragment) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     buildRings(fragment);
        // CoordGen❗✔️:     buildNonRingAtoms(fragment);
        // CoordGen❗✔️:     CoordgenMinimizer::avoidInternalClashes(fragment);
        // CoordGen❗✔️:     fallbackIfNanCoordinates(fragment);
        // CoordGen❗✔️:     if (!fragment->getParent() && fragment->constrained) {
        // CoordGen❗✔️:         rotateMainFragment(fragment);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     // reset coordinates for fixed fragments:
        // CoordGen❗✔️:     if (fragment->fixed) {
        // CoordGen❗✔️:         fragment->setAllCoordinatesToTemplate();
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior/cost: same rings/nonring/clash/NaN/root rotation/fixed-reset order; all calls bind to actual implementing owners, inherited qualifications remain open.
        self.build_rings(g, f);
        helpers::build_non_ring_atoms(g, f, self.even_angles);
        super::minimizer::avoid_internal_clashes(g, f);
        helpers::fallback_if_nan_coordinates(g, f);
        if g.fragments[f].parent.is_none() && g.fragments[f].constrained {
            helpers::rotate_main_fragment(g, f);
        }
        if g.fragments[f].fixed {
            g.fragment_coordinates_to_template(f);
        }
    }
    fn build_rings(&self, g: &mut Graph, f: FragmentIndex) {
        // CoordGen❗✔️: void CoordgenFragmentBuilder::buildRings(
        // CoordGen❗✔️:     sketcherMinimizerFragment* fragment) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (fragment->getRings().empty()) {
        // CoordGen❗✔️:         return;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     initializeFusedRingInformation(fragment);
        // CoordGen❗✔️:     vector<sketcherMinimizerRing*> fragmentRings = fragment->getRings();
        // CoordGen❗✔️:     if (fragmentRings.size() == 1) {
        // CoordGen❗✔️:         buildRing(fragmentRings[0]);
        // CoordGen❗✔️:     } else { // more than 1 ring
        // CoordGen❗✔️:         stack<sketcherMinimizerRing*> sideRings;
        // CoordGen❗✔️:         vector<sketcherMinimizerRing*> centralRings;
        // CoordGen❗✔️:         simplifyRingSystem(fragmentRings, sideRings, centralRings);
        // CoordGen❗✔️:         generateCoordinatesCentralRings(centralRings);
        // CoordGen❗✔️:         generateCoordinatesSideRings(sideRings);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior/cost: same fragment-ring snapshot and source central-before-LIFO-side calls; actual source fused/simplify functions, unchanged traversal cost.
        if g.fragments[f].rings.is_empty() {
            return;
        }
        helpers::initialize_fused_ring_information(g, f);
        let rings = g.fragments[f].rings.clone();
        if rings.len() == 1 {
            self.build_ring(g, rings[0]);
        } else {
            let mut side = Vec::new();
            let mut central = Vec::new();
            helpers::simplify_ring_system(g, &rings, &mut side, &mut central);
            self.generate_central_rings(g, central);
            self.generate_side_rings(g, side);
        }
    }
    fn generate_central_rings(&self, g: &mut Graph, mut rings: Vec<RingIndex>) {
        // CoordGen❗✔️: void CoordgenFragmentBuilder::generateCoordinatesCentralRings(
        // CoordGen❗✔️:     vector<sketcherMinimizerRing*> rings) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (rings.size() == 1) { // linearfusedRings
        // CoordGen❗✔️:         buildRing(rings[0]);
        // CoordGen❗✔️:     } else {
        // CoordGen❗✔️:         bool foundTemplate = findTemplate(rings);
        // CoordGen❗✔️:         if (!foundTemplate) {
        // CoordGen❗✔️:             float planarityScore = newScorePlanarity(rings);
        // CoordGen❗✔️:             if (planarityScore < NON_PLANAR_SYSTEM_SCORE) {
        // CoordGen❗✔️:                 bool needsTemplate =
        // CoordGen❗✔️:                     planarityScore > PERFECTLY_PLANAR_SYSTEM_SCORE;
        // CoordGen❗✔️:                 if (needsTemplate) {
        // CoordGen❗✔️:                     findTemplate(rings);
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:                 while (!rings.empty()) {
        // CoordGen❗✔️:                     auto centralRing = findCentralRingOfSystem(rings);
        // CoordGen❗✔️:                     buildRing(centralRing);
        // CoordGen❗✔️:                     rings.erase(
        // CoordGen❗✔️:                         std::remove(rings.begin(), rings.end(), centralRing),
        // CoordGen❗✔️:                         rings.end());
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:                 CoordgenMinimizer::maybeMinimizeRings(rings);
        // CoordGen❗✔️:             } else if (planarityScore > UNTREATABLE_SYSTEM_PLANARITY_SCORE) {
        // CoordGen❗✔️:                 return;
        // CoordGen❗✔️:             } else {
        // CoordGen❗✔️:                 sketcherMinimizerRing* firstRing =
        // CoordGen❗✔️:                     findCentralRingOfSystem(rings);
        // CoordGen❗✔️:                 m_macrocycleBuilder.openCycleAndGenerateCoords(firstRing);
        // CoordGen❗✔️:                 firstRing->getAtoms()
        // CoordGen❗✔️:                     .at(0)
        // CoordGen❗✔️:                     ->getMolecule()
        // CoordGen❗✔️:                     ->requireMinimization();
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior/cost: same repeated template call, strict score boundaries, source empty-vector maybeMinimize call and ignored open-cycle return; actual source fallback, no new error or cutoff.
        if rings.len() == 1 {
            self.build_ring(g, rings[0]);
        } else {
            if !helpers::find_template(g, &rings) {
                let score = helpers::score_planarity(g, &rings);
                if score < 1000.0 {
                    let needs_template = score > 50.0;
                    if needs_template {
                        helpers::find_template(g, &rings);
                    }
                    while !rings.is_empty() {
                        let central = helpers::central_ring(g, &rings);
                        self.build_ring(g, central);
                        rings.retain(|&r| r != central);
                    }
                    // Source deliberately passes the erased/empty vector.
                    super::minimizer::maybe_minimize_rings(g, &rings);
                } else if score > 200000.0 {
                    return;
                } else {
                    let first = helpers::central_ring(g, &rings);
                    self.macrocycles
                        .open_cycle_and_generate_coordinates(g, first);
                    let a = g.rings[first].atoms[0];
                    let c = g.atoms[a.0].component.expect("source first-ring component");
                    g.components[c.0].require_minimization = true;
                }
            }
        }
    }
    fn generate_side_rings(&self, g: &mut Graph, mut side: Vec<RingIndex>) {
        // CoordGen❗✔️: void CoordgenFragmentBuilder::generateCoordinatesSideRings(
        // CoordGen❗✔️:     stack<sketcherMinimizerRing*> sideRings) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     while (!sideRings.empty()) {
        // CoordGen❗✔️:         sketcherMinimizerRing* ring = sideRings.top();
        // CoordGen❗✔️:         sideRings.pop();
        // CoordGen❗✔️:         buildRing(ring);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior/cost: same stack pop order and actual ring builder, linear source stack drain.
        while let Some(r) = side.pop() {
            self.build_ring(g, r);
        }
    }
    fn build_ring(&self, g: &mut Graph, ring: RingIndex) {
        // CoordGen❗✔️: void CoordgenFragmentBuilder::buildRing(sketcherMinimizerRing* ring) const
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     if (ring->coordinatesGenerated) {
        // CoordGen❗✔️:         return;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     vector<sketcherMinimizerAtom*> atoms;
        // CoordGen❗✔️:
        // CoordGen❗✔️:     sketcherMinimizerRing* parent = nullptr;
        // CoordGen❗✔️:     sketcherMinimizerBond* fusionBond = nullptr;
        // CoordGen❗✔️:     vector<sketcherMinimizerAtom*> fusionAtoms;
        // CoordGen❗✔️:     parent = getSharedAtomsWithAlreadyDrawnRing(ring, fusionAtoms, fusionBond);
        // CoordGen❗✔️:     atoms = orderRingAtoms(ring);
        // CoordGen❗✔️:
        // CoordGen❗✔️:     vector<sketcherMinimizerPointF> coords;
        // CoordGen❗✔️:     if (atoms.size() >= MACROCYCLE) {
        // CoordGen❗✔️:         coords = m_macrocycleBuilder.newMacrocycle(ring, atoms);
        // CoordGen❗✔️:     } else {
        // CoordGen❗✔️:         coords = listOfCoordinatesFromListofRingAtoms(atoms);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     if (parent) {
        // CoordGen❗✔️:         if (fusionAtoms.size() < 2) {
        // CoordGen❗✔️:             sketcherMinimizerPointF coordinatesOfPivotAtom;
        // CoordGen❗✔️:
        // CoordGen❗✔️:             sketcherMinimizerAtom* pivotAtom = nullptr;
        // CoordGen❗✔️:             sketcherMinimizerAtom* pivotAtomOnParent = nullptr;
        // CoordGen❗✔️:             if (!fusionAtoms.empty()) {
        // CoordGen❗✔️:                 pivotAtom = fusionAtoms.at(0);
        // CoordGen❗✔️:                 pivotAtomOnParent = fusionAtoms.at(0);
        // CoordGen❗✔️:             } else {
        // CoordGen❗✔️:                 assert(fusionBond != nullptr);
        // CoordGen❗✔️:                 if (find(atoms.begin(), atoms.end(),
        // CoordGen❗✔️:                          fusionBond->getStartAtom()) != atoms.end()) {
        // CoordGen❗✔️:                     pivotAtom = fusionBond->getStartAtom();
        // CoordGen❗✔️:                     pivotAtomOnParent = fusionBond->getEndAtom();
        // CoordGen❗✔️:                 } else {
        // CoordGen❗✔️:                     pivotAtom = fusionBond->getEndAtom();
        // CoordGen❗✔️:                     pivotAtomOnParent = fusionBond->getStartAtom();
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             assert(find(atoms.begin(), atoms.end(), pivotAtom) != atoms.end());
        // CoordGen❗✔️:             assert(parent->containsAtom(pivotAtomOnParent));
        // CoordGen❗✔️:
        // CoordGen❗✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
        // CoordGen❗✔️:                 if (atoms[i] == pivotAtom) {
        // CoordGen❗✔️:                     coordinatesOfPivotAtom = coords[i];
        // CoordGen❗✔️:                     break;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:
        // CoordGen❗✔️:             for (auto& coord : coords) {
        // CoordGen❗✔️:                 coord -= coordinatesOfPivotAtom;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             sketcherMinimizerPointF center =
        // CoordGen❗✔️:                 accumulate(coords.begin(), coords.end(),
        // CoordGen❗✔️:                            sketcherMinimizerPointF(0, 0)) /
        // CoordGen❗✔️:                 coords.size();
        // CoordGen❗✔️:             center.normalize();
        // CoordGen❗✔️:
        // CoordGen❗✔️:             sketcherMinimizerPointF neighborsMean(0.f, 0.f);
        // CoordGen❗✔️:             for (sketcherMinimizerAtom* neighbor :
        // CoordGen❗✔️:                  pivotAtomOnParent->neighbors) {
        // CoordGen❗✔️:                 if (parent->containsAtom(neighbor)) {
        // CoordGen❗✔️:                     neighborsMean += neighbor->getCoordinates();
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             neighborsMean *= 0.5;
        // CoordGen❗✔️:             sketcherMinimizerPointF pivotAtomCoordinates =
        // CoordGen❗✔️:                 pivotAtomOnParent->getCoordinates();
        // CoordGen❗✔️:             sketcherMinimizerPointF direction =
        // CoordGen❗✔️:                 pivotAtomCoordinates - neighborsMean;
        // CoordGen❗✔️:             direction.normalize();
        // CoordGen❗✔️:             sketcherMinimizerPointF bondVector(0.f, 0.f);
        // CoordGen❗✔️:             if (fusionBond != nullptr) {
        // CoordGen❗✔️:                 bondVector = direction * bondLength;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             for (auto& coord : coords) {
        // CoordGen❗✔️:                 sketcherMinimizerPointF coordinates = coord;
        // CoordGen❗✔️:                 coordinates.rotate(center.y(), center.x());
        // CoordGen❗✔️:                 coordinates.rotate(-direction.y(), direction.x());
        // CoordGen❗✔️:                 coord = coordinates + pivotAtomCoordinates + bondVector;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             for (unsigned int i = 0; i < coords.size(); i++) {
        // CoordGen❗✔️:                 atoms[i]->setCoordinates(coords[i]);
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             if (fusionBond) {
        // CoordGen❗✔️:                 // check ZE inversions
        // CoordGen❗✔️:                 if (!fusionBond->checkStereoChemistry()) {
        // CoordGen❗✔️:                     for (sketcherMinimizerAtom* atom : atoms) {
        // CoordGen❗✔️:                         sketcherMinimizerAtom::mirrorCoordinates(atom,
        // CoordGen❗✔️:                                                                  fusionBond);
        // CoordGen❗✔️:                     }
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:
        // CoordGen❗✔️:         } else {
        // CoordGen❗✔️:             // build 2 lists of coordinates, mirror of each other.
        // CoordGen❗✔️:
        // CoordGen❗✔️:             vector<sketcherMinimizerPointF> coords2 = coords;
        // CoordGen❗✔️:             for (auto& i : coords2) {
        // CoordGen❗✔️:                 i = sketcherMinimizerPointF(i.x(), -i.y());
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             map<sketcherMinimizerAtom*, sketcherMinimizerPointF> map1, map2;
        // CoordGen❗✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
        // CoordGen❗✔️:                 map1[atoms[i]] = coords[i];
        // CoordGen❗✔️:                 map2[atoms[i]] = coords2[i];
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             assert(!fusionAtoms.empty());
        // CoordGen❗✔️:             size_t lastI = fusionAtoms.size() - 1;
        // CoordGen❗✔️:             sketcherMinimizerPointF mean = (fusionAtoms[0]->coordinates +
        // CoordGen❗✔️:                                             fusionAtoms[lastI]->coordinates) *
        // CoordGen❗✔️:                                            0.5;
        // CoordGen❗✔️:             sketcherMinimizerPointF newMean =
        // CoordGen❗✔️:                 (map1[fusionAtoms[0]] + map1[fusionAtoms[lastI]]) * 0.5;
        // CoordGen❗✔️:             sketcherMinimizerPointF v =
        // CoordGen❗✔️:                 fusionAtoms[lastI]->coordinates - fusionAtoms[0]->coordinates;
        // CoordGen❗✔️:             float distance = v.length();
        // CoordGen❗✔️:             if (distance < SKETCHER_EPSILON) {
        // CoordGen❗✔️:                 distance = SKETCHER_EPSILON;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             float sine = v.y() / distance;
        // CoordGen❗✔️:             float cosine = v.x() / distance;
        // CoordGen❗✔️:             sketcherMinimizerPointF newV =
        // CoordGen❗✔️:                 (map1[fusionAtoms[lastI]] - map1[fusionAtoms[0]]);
        // CoordGen❗✔️:             float newDistance = newV.length();
        // CoordGen❗✔️:             float newSine = newV.y() / newDistance;
        // CoordGen❗✔️:             float newCosine = newV.x() / newDistance;
        // CoordGen❗✔️:
        // CoordGen❗✔️:             for (unsigned int i = 0; i < atoms.size();
        // CoordGen❗✔️:                  i++) { // rotate and translate coords
        // CoordGen❗✔️:                 sketcherMinimizerPointF d = coords[i] - newMean;
        // CoordGen❗✔️:                 d.rotate(newSine, newCosine);
        // CoordGen❗✔️:                 d.rotate(-sine, cosine);
        // CoordGen❗✔️:                 coords[i] = mean + d;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             newV = (map2[fusionAtoms[lastI]] - map2[fusionAtoms[0]]);
        // CoordGen❗✔️:             newMean = (map2[fusionAtoms[0]] + map2[fusionAtoms[lastI]]) * 0.5;
        // CoordGen❗✔️:
        // CoordGen❗✔️:             newDistance = newV.length();
        // CoordGen❗✔️:             newSine = newV.y() / newDistance;
        // CoordGen❗✔️:             newCosine = newV.x() / newDistance;
        // CoordGen❗✔️:
        // CoordGen❗✔️:             for (unsigned int i = 0; i < atoms.size();
        // CoordGen❗✔️:                  i++) { // rotate and translate coords2
        // CoordGen❗✔️:                 sketcherMinimizerPointF d = coords2[i] - newMean;
        // CoordGen❗✔️:                 d.rotate(newSine, newCosine);
        // CoordGen❗✔️:                 d.rotate(-sine, cosine);
        // CoordGen❗✔️:                 coords2[i] = mean + d;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             // pick the list of coordinates that will place the ring outside the
        // CoordGen❗✔️:             // parent i.e further away from its center.
        // CoordGen❗✔️:             sketcherMinimizerPointF center = parent->findCenter();
        // CoordGen❗✔️:             map<sketcherMinimizerAtom*, bool> fusionMap;
        // CoordGen❗✔️:             for (auto fusionAtom : fusionAtoms) {
        // CoordGen❗✔️:                 fusionMap[fusionAtom] = true;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             float distance1 = 0.f, distance2 = 0.f;
        // CoordGen❗✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
        // CoordGen❗✔️:                 if (fusionMap[atoms[i]]) {
        // CoordGen❗✔️:                     continue;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:                 sketcherMinimizerPointF v1 = coords[i] - center;
        // CoordGen❗✔️:                 sketcherMinimizerPointF v2 = coords2[i] - center;
        // CoordGen❗✔️:                 distance1 += v1.length();
        // CoordGen❗✔️:                 distance2 += v2.length();
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             vector<sketcherMinimizerPointF>* targetCoords = &coords;
        // CoordGen❗✔️:             if (distance1 < distance2) {
        // CoordGen❗✔️:                 targetCoords = &coords2;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             for (unsigned int i = 0; i < atoms.size(); i++) {
        // CoordGen❗✔️:                 atoms[i]->setCoordinates((*targetCoords)[i]);
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     } else {
        // CoordGen❗✔️:         for (unsigned int i = 0; i < coords.size(); i++) {
        // CoordGen❗✔️:             atoms[i]->setCoordinates(coords[i]);
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     ring->coordinatesGenerated = true;
        // CoordGen❗✔️: }
        // Behavior/cost: same early generated guard, source parent/fusion-before-ring-order, exact macrocycle threshold and actual complete placement core; macrocycle-dependent group is not yet exposed/validated.
        if g.rings[ring].coordinates_generated {
            return;
        }
        let mut fusion = Vec::new();
        let mut fusion_bond = None;
        let parent = helpers::shared_atoms_with_drawn_ring(g, ring, &mut fusion, &mut fusion_bond);
        let atoms = helpers::order_ring(g, ring);
        let coordinates = if atoms.len() >= super::maths::MACROCYCLE {
            self.macrocycles.new_macrocycle(g, ring, &atoms)
        } else {
            helpers::regular_polygon(&atoms)
        };
        helpers::place_ring_coordinates(g, ring, &atoms, coordinates, parent, &fusion, fusion_bond);
    }
}
