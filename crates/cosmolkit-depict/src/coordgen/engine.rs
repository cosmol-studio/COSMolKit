//! Cyclic source engine integration; exposed only after ring search is complete.
use super::graph::{AtomIndex, ComponentIndex, FragmentIndex, Graph};
use super::initialization::{self, Prepared};
use super::maths::Point;
use super::minimizer::Minimizer;
use super::ring_build::FragmentBuilder;
use std::collections::{BTreeMap, VecDeque};

pub(super) struct Engine {
    pub graph: Graph,
    pub prepared: Prepared,
    pub minimizer: Minimizer,
    pub builder: FragmentBuilder,
    fragments: Vec<FragmentIndex>,
    independent: Vec<FragmentIndex>,
}
impl Engine {
    pub fn initialize(
        mut graph: Graph,
        input: ComponentIndex,
        precision: f32,
        skip_minimization: bool,
        force_open: bool,
        even_angles: bool,
        treat_metal: bool,
    ) -> Self {
        // CoordGen❗✔️: sketcherMinimizer::sketcherMinimizer(float precision)
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     setEvenAngles(false);
        // CoordGen❗✔️:     m_minimizer.setPrecision(precision);
        // CoordGen❗✔️:     m_fragmentBuilder.setPrecision(precision);
        // CoordGen❗✔️: }
        // Behavior/cost: source fresh outer-constructor/setter/initialize lifecycle. Sole detached working Graph is moved into the owner, never cloned; actual initialization sets the actual minimizer vectors. Adapter and recursive call sites provide exact source flags.
        let mut minimizer = Minimizer::new();
        minimizer.set_precision(precision);
        minimizer.even_angles = Some(even_angles);
        minimizer.skip_minimization = skip_minimization;
        let prepared =
            initialization::initialize(&mut graph, input, treat_metal, &[], &mut minimizer);
        let builder = FragmentBuilder::new(precision, force_open, even_angles);
        Self {
            graph,
            prepared,
            minimizer,
            builder,
            fragments: Vec::new(),
            independent: Vec::new(),
        }
    }
    pub fn find_fragments(&mut self) {
        // CoordGen❗✔️: void sketcherMinimizer::findFragments()
        // CoordGen❗✔️: {
        // CoordGen❗✔️:
        // CoordGen❗✔️:     assert(!m_molecules.empty());
        // CoordGen❗✔️:     for (sketcherMinimizerMolecule* mol : m_molecules) {
        // CoordGen❗✔️:         CoordgenFragmenter::splitIntoFragments(mol);
        // CoordGen❗✔️:         if (mol->_fragments.empty()) {
        // CoordGen❗✔️:             continue;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         vector<sketcherMinimizerFragment*> fragments = mol->_fragments;
        // CoordGen❗✔️:         _fragments.reserve(_fragments.size() + fragments.size());
        // CoordGen❗✔️:         _fragments.insert(_fragments.end(), fragments.begin(), fragments.end());
        // CoordGen❗✔️:         m_independentFragments.push_back(mol->getMainFragment());
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     m_minimizer.m_fragments = _fragments;
        // CoordGen❗✔️:
        // CoordGen❗✔️:     initializeFragments();
        // CoordGen❗✔️: }
        // Behavior/cost: same component order, actual fragmenter, append/reserve and independent roots; exact source minimizer vector assignment then true initialization.
        assert!(!self.prepared.components.is_empty());
        for &c in &self.prepared.components {
            self.graph.split_into_fragments(c);
            if self.graph.components[c.0].fragments.is_empty() {
                continue;
            }
            let fragments = &self.graph.components[c.0].fragments;
            self.fragments.reserve(fragments.len());
            self.fragments.extend_from_slice(fragments);
            self.independent.push(
                self.graph.components[c.0]
                    .main_fragment
                    .expect("source main fragment"),
            );
        }
        self.minimizer.fragments = self.fragments.clone();
        self.initialize_fragments();
    }
    fn initialize_fragments(&mut self) {
        // CoordGen❗✔️: void sketcherMinimizer::initializeFragments()
        // CoordGen❗✔️: {
        // CoordGen❗✔️:
        // CoordGen❗✔️:     if (_fragments.empty()) {
        // CoordGen❗✔️:         cerr << "Sketcherlibs warning: no fragments to initialize" << endl;
        // CoordGen❗✔️:         return;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (sketcherMinimizerFragment* indf : m_independentFragments) {
        // CoordGen❗✔️:         // recursively assign it to children
        // CoordGen❗✔️:         assignNumberOfChildrenAtomsFromHere(indf);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (sketcherMinimizerFragment* f : _fragments) {
        // CoordGen❗✔️:         m_fragmentBuilder.initializeCoordinates(f);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (sketcherMinimizerFragment* indf : m_independentFragments) {
        // CoordGen❗✔️:         // recursively assign it to children
        // CoordGen❗✔️:         assignLongestChainFromHere(indf);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior/cost: same warning, source root postorder counts, complete builder order then longest-chain pass. Cyclic group is still unexposed until all dependencies close.
        if self.fragments.is_empty() {
            eprintln!("Sketcherlibs warning: no fragments to initialize");
            return;
        }
        for &f in &self.independent {
            super::parent_direction::assign_child_counts(&mut self.graph, f);
        }
        for &f in &self.fragments {
            self.builder.initialize_coordinates(&mut self.graph, f);
        }
        for &f in &self.independent {
            super::parent_direction::assign_longest_chain(&mut self.graph, f);
        }
    }
    pub fn build_from_fragments(&mut self, first: bool) {
        // CoordGen❗✔️: void sketcherMinimizer::buildFromFragments(bool b)
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     m_minimizer.buildFromFragments(b);
        // CoordGen❗✔️: }
        // Behavior/cost: same forwarding to actual minimizer reconstruction, no alternate placement path.
        self.minimizer.build_from_fragments(&mut self.graph, first);
    }
    pub fn run_generate_coordinates(&mut self) -> bool {
        // CoordGen❗✔️: bool sketcherMinimizer::runGenerateCoordinates()
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     bool cleanPose = true;
        // CoordGen❗✔️:     if (structurePassSanityCheck()) {
        // CoordGen❗✔️:         findFragments();
        // CoordGen❗✔️:         buildFromFragments(true);
        // CoordGen❗✔️:         cleanPose = m_minimizer.avoidClashes();
        // CoordGen❗✔️:         bestRotation();
        // CoordGen❗✔️:         maybeFlip();
        // CoordGen❗✔️:         arrangeMultipleMolecules();
        // CoordGen❗✔️:         writeStereoChemistry();
        // CoordGen❗✔️: #ifdef DEBUG_MINIMIZATION_COORDINATES
        // CoordGen❗✔️:         // write minimization data and atom mapping to file
        // CoordGen❗✔️:         writeMinimizationData();
        // CoordGen❗✔️: #endif
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     return cleanPose;
        // CoordGen❗✔️: }
        // Behavior/cost: same source sanity gate, ordered actual owners and cleanPose, including source true/no-generation on failed sanity. DEBUG_MINIMIZATION_COORDINATES is absent in reference; no source-false conversion into an error.
        let mut clean = true;
        if initialization::structure_passes_sanity_check(&self.graph, &self.prepared) {
            self.find_fragments();
            self.build_from_fragments(true);
            clean = self.minimizer.avoid_clashes(&mut self.graph);
            super::orientation::best_rotation(&mut self.graph, &self.prepared.components);
            super::orientation::maybe_flip(&mut self.graph, &self.prepared.components);
            self.arrange_components();
            super::stereo_output::write_stereochemistry(
                &mut self.graph,
                &self.prepared.atoms,
                &self.prepared.components,
            );
        }
        clean
    }
    pub fn arrange_components(&mut self) {
        // CoordGen❗✔️: void sketcherMinimizer::arrangeMultipleMolecules()
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     for (auto& _residue : m_residues) { // replace residues
        // CoordGen❗✔️:         _residue->coordinatesSet = false;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     if (m_molecules.size() > 1) {
        // CoordGen❗✔️:         // find centers for molecules bound by proximity relations
        // CoordGen❗✔️:         vector<sketcherMinimizerMolecule*> proximityMols;
        // CoordGen❗✔️:         for (sketcherMinimizerMolecule* mol : m_molecules) {
        // CoordGen❗✔️:             if (!mol->m_proximityRelations.empty()) {
        // CoordGen❗✔️:                 proximityMols.push_back(mol);
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         sketcherMinimizerPointF center(0.f, 0.f);
        // CoordGen❗✔️:         if (!proximityMols.empty()) {
        // CoordGen❗✔️:             placeMoleculesWithProximityRelations(proximityMols);
        // CoordGen❗✔️:         } else {
        // CoordGen❗✔️:             int maxI = 0;
        // CoordGen❗✔️:             size_t maxSize = m_molecules[0]->_atoms.size();
        // CoordGen❗✔️:             for (unsigned int i = 0; i < m_molecules.size(); i++) {
        // CoordGen❗✔️:                 sketcherMinimizerMolecule* m = m_molecules[i];
        // CoordGen❗✔️:                 size_t size = m->_atoms.size();
        // CoordGen❗✔️:                 if (size > maxSize) {
        // CoordGen❗✔️:                     maxI = i;
        // CoordGen❗✔️:                     maxSize = size;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:
        // CoordGen❗✔️:             sketcherMinimizerMolecule* centralMol = m_molecules[maxI];
        // CoordGen❗✔️:             centralMol->isPlaced = true;
        // CoordGen❗✔️:             for (sketcherMinimizerAtom* a : m_atoms)
        // CoordGen❗✔️:                 a->_generalUseVisited =
        // CoordGen❗✔️:                     false; // using _generalUseVisited to keep track of charged
        // CoordGen❗✔️:                            // atoms that have already been used for counterions
        // CoordGen❗✔️:
        // CoordGen❗✔️:             center = centralMol->center();
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:
        // CoordGen❗✔️:         // placing non counterions
        // CoordGen❗✔️:         bool foundCounterion = true;
        // CoordGen❗✔️:         while (foundCounterion) {
        // CoordGen❗✔️:             foundCounterion = false;
        // CoordGen❗✔️:             for (sketcherMinimizerMolecule* mol : m_molecules) {
        // CoordGen❗✔️:                 bool residue = false;
        // CoordGen❗✔️:                 if (mol->_atoms.size() == 1) {
        // CoordGen❗✔️:                     if (mol->_atoms[0]->isResidue()) {
        // CoordGen❗✔️:                         residue = true;
        // CoordGen❗✔️:                     }
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:                 if (!residue) {
        // CoordGen❗✔️:                     if (mol->hasConstrainedFragments) {
        // CoordGen❗✔️:                         mol->isPlaced = true;
        // CoordGen❗✔️:                     }
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:                 if (mol->hasFixedFragments) {
        // CoordGen❗✔️:                     mol->isPlaced = true;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:
        // CoordGen❗✔️:                 if (mol->isPlaced) {
        // CoordGen❗✔️:                     continue;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:                 if (residue) {
        // CoordGen❗✔️:                     continue;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:                 int charge = mol->totalCharge();
        // CoordGen❗✔️:                 if (charge == 0) {
        // CoordGen❗✔️:                     sketcherMinimizerPointF counterionMin, counterionMax;
        // CoordGen❗✔️:                     sketcherMinimizerPointF placeNextTo = center;
        // CoordGen❗✔️:                     mol->boundingBox(counterionMin, counterionMax);
        // CoordGen❗✔️:                     float counteriondx =
        // CoordGen❗✔️:                         (counterionMax.x() - counterionMin.x()) * .5f;
        // CoordGen❗✔️:                     float counteriondy =
        // CoordGen❗✔️:                         (counterionMax.y() - counterionMin.y()) * .5f;
        // CoordGen❗✔️:                     sketcherMinimizerPointF counterionCenter =
        // CoordGen❗✔️:                         (counterionMax + counterionMin) * .5f;
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     foundCounterion = true;
        // CoordGen❗✔️:                     // explore a grid around placeNextTo to find a suitable
        // CoordGen❗✔️:                     // place
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     sketcherMinimizerPointF centerOfGrid = placeNextTo;
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     float gridD = bondLength;
        // CoordGen❗✔️:                     placeNextTo = exploreGridAround(centerOfGrid, 10, gridD,
        // CoordGen❗✔️:                                                     counteriondx, counteriondy);
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     for (sketcherMinimizerAtom* a : mol->_atoms) {
        // CoordGen❗✔️:                         a->coordinates += placeNextTo - counterionCenter;
        // CoordGen❗✔️:                     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     mol->isPlaced = true;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:
        // CoordGen❗✔️:         // placing counterions
        // CoordGen❗✔️:         foundCounterion = true;
        // CoordGen❗✔️:         while (foundCounterion) {
        // CoordGen❗✔️:             foundCounterion = false;
        // CoordGen❗✔️:             for (sketcherMinimizerMolecule* mol : m_molecules) {
        // CoordGen❗✔️:                 if (mol->isPlaced) {
        // CoordGen❗✔️:                     continue;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:                 int charge = mol->totalCharge();
        // CoordGen❗✔️:                 if (charge != 0) {
        // CoordGen❗✔️:                     sketcherMinimizerPointF counterionMin, counterionMax;
        // CoordGen❗✔️:                     sketcherMinimizerPointF placeNextTo = center;
        // CoordGen❗✔️:                     mol->boundingBox(counterionMin, counterionMax);
        // CoordGen❗✔️:                     float counteriondx =
        // CoordGen❗✔️:                         (counterionMax.x() - counterionMin.x()) * .5f;
        // CoordGen❗✔️:                     float counteriondy =
        // CoordGen❗✔️:                         (counterionMax.y() - counterionMin.y()) * .5f;
        // CoordGen❗✔️:                     sketcherMinimizerPointF counterionCenter =
        // CoordGen❗✔️:                         (counterionMax + counterionMin) * .5f;
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     foundCounterion = true;
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     // find an already placed charged atom to place the
        // CoordGen❗✔️:                     // counterion next to
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     for (sketcherMinimizerMolecule* m : m_molecules) {
        // CoordGen❗✔️:                         bool found = false;
        // CoordGen❗✔️:                         if (!m->isPlaced) {
        // CoordGen❗✔️:                             continue;
        // CoordGen❗✔️:                         }
        // CoordGen❗✔️:                         for (sketcherMinimizerAtom* a : m->_atoms) {
        // CoordGen❗✔️:                             if (a->charge == 0) {
        // CoordGen❗✔️:                                 continue;
        // CoordGen❗✔️:                             }
        // CoordGen❗✔️:                             if (a->_generalUseVisited) {
        // CoordGen❗✔️:                                 continue;
        // CoordGen❗✔️:                             }
        // CoordGen❗✔️:                             if (a->charge * charge < 0) {
        // CoordGen❗✔️:                                 a->_generalUseVisited = true;
        // CoordGen❗✔️:                                 placeNextTo = a->coordinates;
        // CoordGen❗✔️:                                 found = true;
        // CoordGen❗✔️:                                 break;
        // CoordGen❗✔️:                             }
        // CoordGen❗✔️:                         }
        // CoordGen❗✔️:                         if (found) {
        // CoordGen❗✔️:                             break;
        // CoordGen❗✔️:                         }
        // CoordGen❗✔️:                     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     // explore a grid around placeNextTo to find a suitable
        // CoordGen❗✔️:                     // place
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     sketcherMinimizerPointF centerOfGrid = placeNextTo;
        // CoordGen❗✔️:                     float gridD = bondLength;
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     placeNextTo =
        // CoordGen❗✔️:                         exploreGridAround(centerOfGrid, 10, gridD, counteriondx,
        // CoordGen❗✔️:                                           counteriondy, bondLength * 0.8);
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     for (sketcherMinimizerAtom* a : mol->_atoms) {
        // CoordGen❗✔️:                         a->coordinates += placeNextTo - counterionCenter;
        // CoordGen❗✔️:                     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:                     mol->isPlaced = true;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         vector<sketcherMinimizerAtom*> ligandAtoms;
        // CoordGen❗✔️:         for (sketcherMinimizerAtom* a : m_atoms)
        // CoordGen❗✔️:             if (a->m_isLigand) {
        // CoordGen❗✔️:                 ligandAtoms.push_back(a);
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         placeResidues(ligandAtoms);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior/cost: same source >1 gate, proximity list order, zero center after proximity branch and actual ordinary tail. Source empty residue lists remove only residue work, not ordinary proximity behavior.
        if self.prepared.components.len() > 1 {
            let mut proximity = Vec::new();
            for &c in &self.prepared.components {
                if !self.graph.components[c.0].proximity_relations.is_empty() {
                    proximity.push(c);
                }
            }
            let center = if !proximity.is_empty() {
                self.place_proximity_components(&proximity);
                Point::new(0.0, 0.0)
            } else {
                super::placement::place_central_component(
                    &mut self.graph,
                    &self.prepared.components,
                    &self.prepared.atoms,
                )
            };
            super::placement::place_remaining_components(
                &mut self.graph,
                &self.prepared.components,
                center,
            );
        }
        // Source residue list is empty at the entry and placeResidues guard.
    }
    fn place_proximity_components(&mut self, proximity: &[ComponentIndex]) {
        // CoordGen❗✔️: void sketcherMinimizer::placeMoleculesWithProximityRelations(
        // CoordGen❗✔️:     vector<sketcherMinimizerMolecule*> proximityMols)
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     map<sketcherMinimizerMolecule*, sketcherMinimizerAtom*> molMap;
        // CoordGen❗✔️:
        // CoordGen❗✔️:     auto* metaMol = new sketcherMinimizerMolecule;
        // CoordGen❗✔️:     for (sketcherMinimizerMolecule* mol : m_molecules) {
        // CoordGen❗✔️:         if (!mol->m_proximityRelations.empty()) {
        // CoordGen❗✔️:             auto* a = new sketcherMinimizerAtom;
        // CoordGen❗✔️:             a->molecule = metaMol;
        // CoordGen❗✔️:             metaMol->_atoms.push_back(a);
        // CoordGen❗✔️:             molMap[mol] = a;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (sketcherMinimizerBond* b : m_proximityRelations) {
        // CoordGen❗✔️:         if (b->startAtom->molecule == b->endAtom->molecule) {
        // CoordGen❗✔️:             continue;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         sketcherMinimizerAtom* at1 = molMap[b->startAtom->molecule];
        // CoordGen❗✔️:         sketcherMinimizerAtom* at2 = molMap[b->endAtom->molecule];
        // CoordGen❗✔️:         bool found = false;
        // CoordGen❗✔️:         for (sketcherMinimizerBond* b : metaMol->_bonds) {
        // CoordGen❗✔️:             if ((b->startAtom == at1 && b->endAtom == at2) ||
        // CoordGen❗✔️:                 (b->startAtom == at2 && b->endAtom == at1)) {
        // CoordGen❗✔️:                 found = true;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         if (!found) {
        // CoordGen❗✔️:             auto* newBond = new sketcherMinimizerBond;
        // CoordGen❗✔️:             newBond->startAtom = at1;
        // CoordGen❗✔️:             newBond->endAtom = at2;
        // CoordGen❗✔️:
        // CoordGen❗✔️:             metaMol->_bonds.push_back(newBond);
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     sketcherMinimizer min(m_minimizer.getPrecision());
        // CoordGen❗✔️:
        // CoordGen❗✔️:     if (!metaMol->_atoms.empty()) {
        // CoordGen❗✔️:         min.setEvenAngles(true);
        // CoordGen❗✔️:
        // CoordGen❗✔️:         min.initialize(metaMol);
        // CoordGen❗✔️:         min.findFragments();
        // CoordGen❗✔️:         min.buildFromFragments(true);
        // CoordGen❗✔️:         min.m_minimizer.avoidClashes();
        // CoordGen❗✔️:         min.bestRotation();
        // CoordGen❗✔️:         min.maybeFlip();
        // CoordGen❗✔️:         min.arrangeMultipleMolecules();
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     bool ligandResidueStyle = true; // positions of molecules are determined
        // CoordGen❗✔️:                                     // more by a bigger central molecule than by
        // CoordGen❗✔️:                                     // a bonding pattern
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (auto molecule : min.m_molecules) {
        // CoordGen❗✔️:         if (!molecule->_rings.empty()) {
        // CoordGen❗✔️:             // if at least three molecules are connected to each other
        // CoordGen❗✔️:             // (i.e. two residues are connected to each other and both to
        // CoordGen❗✔️:             // the ligand) abort the ligandResidue display style)
        // CoordGen❗✔️:             ligandResidueStyle = false;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     sketcherMinimizerMolecule* centralMol = proximityMols[0];
        // CoordGen❗✔️:     for (sketcherMinimizerMolecule* mol : proximityMols) {
        // CoordGen❗✔️:         if (mol->m_proximityRelations.size() >
        // CoordGen❗✔️:             centralMol->m_proximityRelations.size()) {
        // CoordGen❗✔️:             centralMol = mol;
        // CoordGen❗✔️:         } else if (mol->m_proximityRelations.size() ==
        // CoordGen❗✔️:                        centralMol->m_proximityRelations.size() &&
        // CoordGen❗✔️:                    mol->_atoms.size() > centralMol->_atoms.size()) {
        // CoordGen❗✔️:             centralMol = mol;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     if (centralMol->_atoms.size() < MINIMUM_LIGAND_ATOMS) {
        // CoordGen❗✔️:         ligandResidueStyle = false;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     map<sketcherMinimizerMolecule*, sketcherMinimizerPointF> templateCenters;
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (sketcherMinimizerMolecule* mol : proximityMols) {
        // CoordGen❗✔️:         sketcherMinimizerPointF point(0, 0);
        // CoordGen❗✔️:
        // CoordGen❗✔️:         sketcherMinimizerAtom* at = molMap[mol];
        // CoordGen❗✔️:         if (at) {
        // CoordGen❗✔️:             point = at->coordinates;
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:         templateCenters[mol] = point;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     if (ligandResidueStyle) {
        // CoordGen❗✔️:         queue<sketcherMinimizerMolecule*> q;
        // CoordGen❗✔️:         map<sketcherMinimizerMolecule*, sketcherMinimizerMolecule*> getParent;
        // CoordGen❗✔️:
        // CoordGen❗✔️:         q.push(centralMol);
        // CoordGen❗✔️:         while (!q.empty()) {
        // CoordGen❗✔️:             sketcherMinimizerMolecule* mol = q.front();
        // CoordGen❗✔️:             q.pop();
        // CoordGen❗✔️:             if (mol->isPlaced) {
        // CoordGen❗✔️:                 continue;
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             if (mol == centralMol) {
        // CoordGen❗✔️:                 mol->isPlaced = true;
        // CoordGen❗✔️:             } else {
        // CoordGen❗✔️:                 sketcherMinimizerMolecule* parent = getParent[mol];
        // CoordGen❗✔️:                 if (parent != nullptr) {
        // CoordGen❗✔️:                     placeMolResidueLigandStyle(mol, parent);
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:             for (sketcherMinimizerBond* b : mol->m_proximityRelations) {
        // CoordGen❗✔️:                 if (!b->startAtom->molecule
        // CoordGen❗✔️:                          ->isPlaced) { // will place a molecule twice if it has
        // CoordGen❗✔️:                                        // two relations with mol. This is safe
        // CoordGen❗✔️:                                        // cause of the continue for mol->isPlace
        // CoordGen❗✔️:                                        // when looping the second time
        // CoordGen❗✔️:                     q.push(b->startAtom->molecule);
        // CoordGen❗✔️:                     getParent[b->startAtom->molecule] = mol;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:                 if (!b->endAtom->molecule->isPlaced) {
        // CoordGen❗✔️:                     q.push(b->endAtom->molecule);
        // CoordGen❗✔️:                     getParent[b->endAtom->molecule] = mol;
        // CoordGen❗✔️:                 }
        // CoordGen❗✔️:             }
        // CoordGen❗✔️:         }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     } else {
        // CoordGen❗✔️:
        // CoordGen❗✔️:         vector<proximityData> proximityDataVector =
        // CoordGen❗✔️:             buildProximityDataVector(proximityMols, molMap);
        // CoordGen❗✔️:
        // CoordGen❗✔️:         rotateMoleculesWithProximityRelations(proximityMols, molMap,
        // CoordGen❗✔️:                                               proximityDataVector);
        // CoordGen❗✔️:
        // CoordGen❗✔️:         translateMoleculesWithProximityRelations(
        // CoordGen❗✔️:             proximityMols, molMap, templateCenters, proximityDataVector);
        // CoordGen❗✔️:     }
        // CoordGen❗✔️: }
        // Behavior/cost: same actual source meta-graph construction and recursive whole layout, central ties, queue duplicate/parent overwrite order, source two styles and actual helpers. New meta graph is algorithm-required fresh data, not a clone to evade borrowing; no solver placeholder.
        let mut mapping: BTreeMap<ComponentIndex, AtomIndex> = BTreeMap::new();
        let mut meta = Graph::default();
        let mc = meta.add_component();
        for &c in &self.prepared.components {
            if !self.graph.components[c.0].proximity_relations.is_empty() {
                let a = meta.add_atom(mc);
                mapping.insert(c, a);
            }
        }
        for &b in &self.prepared.proximity_relations {
            let bond = &self.graph.bonds[b.0];
            let c1 = self.graph.atoms[bond.start.0]
                .component
                .expect("source proximity start component");
            let c2 = self.graph.atoms[bond.end.0]
                .component
                .expect("source proximity end component");
            if c1 == c2 {
                continue;
            }
            let a1 = mapping[&c1];
            let a2 = mapping[&c2];
            let mut found = false;
            for &b in &meta.components[mc.0].bonds {
                let bond = &meta.bonds[b.0];
                if (bond.start == a1 && bond.end == a2) || (bond.start == a2 && bond.end == a1) {
                    found = true;
                }
            }
            if !found {
                meta.add_bond(mc, a1, a2);
            }
        }
        let has_atoms = !meta.components[mc.0].atoms.is_empty();
        let mut layout = Self::initialize(
            meta,
            mc,
            self.minimizer.precision(),
            false,
            false,
            true,
            false,
        );
        if has_atoms {
            layout.find_fragments();
            layout.build_from_fragments(true);
            layout.minimizer.avoid_clashes(&mut layout.graph);
            super::orientation::best_rotation(&mut layout.graph, &layout.prepared.components);
            super::orientation::maybe_flip(&mut layout.graph, &layout.prepared.components);
            layout.arrange_components();
        }
        let mut ligand_style = true;
        for &c in &layout.prepared.components {
            if !layout.graph.components[c.0].rings.is_empty() {
                ligand_style = false;
            }
        }
        let mut central = proximity[0];
        for &c in proximity {
            if self.graph.components[c.0].proximity_relations.len()
                > self.graph.components[central.0].proximity_relations.len()
            {
                central = c;
            } else if self.graph.components[c.0].proximity_relations.len()
                == self.graph.components[central.0].proximity_relations.len()
                && self.graph.components[c.0].atoms.len()
                    > self.graph.components[central.0].atoms.len()
            {
                central = c;
            }
        }
        if self.graph.components[central.0].atoms.len() < 8 {
            ligand_style = false;
        }
        let mut centers = BTreeMap::new();
        for &c in proximity {
            let mut point = Point::new(0.0, 0.0);
            if let Some(&a) = mapping.get(&c) {
                point = layout.graph.atoms[a.0].coordinates;
            }
            centers.insert(c, point);
        }
        if ligand_style {
            let mut q = VecDeque::from([central]);
            let mut parents = BTreeMap::new();
            while let Some(c) = q.pop_front() {
                if self.graph.components[c.0].placed {
                    continue;
                }
                if c == central {
                    self.graph.components[c.0].placed = true;
                } else {
                    if let Some(parent) = *parents.entry(c).or_insert(None) {
                        super::placement::place_ligand_style(
                            &mut self.graph,
                            &self.prepared.components,
                            c,
                            parent,
                        );
                    }
                }
                for &b in &self.graph.components[c.0].proximity_relations {
                    let bond = &self.graph.bonds[b.0];
                    let start = self.graph.atoms[bond.start.0]
                        .component
                        .expect("source proximity start component");
                    let end = self.graph.atoms[bond.end.0]
                        .component
                        .expect("source proximity end component");
                    if !self.graph.components[start.0].placed {
                        q.push_back(start);
                        parents.insert(start, Some(c));
                    }
                    if !self.graph.components[end.0].placed {
                        q.push_back(end);
                        parents.insert(end, Some(c));
                    }
                }
            }
        } else {
            let data = super::placement::build_proximity_data(
                &self.graph,
                proximity,
                &layout.graph,
                &mapping,
            );
            super::placement::rotate_proximity_components(
                &mut self.graph,
                proximity,
                &layout.graph,
                &mapping,
                &data,
            );
            super::placement::translate_proximity_components(
                &mut self.graph,
                proximity,
                &layout.graph,
                &mapping,
                &mut centers,
            );
        }
    }
}

impl Drop for Engine {
    fn drop(&mut self) {
        // CoordGen❗✔️: void sketcherMinimizer::clear()
        // CoordGen❗✔️: {
        // CoordGen❗✔️:     for (auto& _referenceAtom : m_referenceAtoms) {
        // CoordGen❗✔️:         delete _referenceAtom;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:     m_referenceAtoms.clear();
        // CoordGen❗✔️:     m_residues.clear();
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (auto& _referenceBond : m_referenceBonds) {
        // CoordGen❗✔️:         delete _referenceBond;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     m_referenceBonds.clear();
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (auto& m_extraBond : m_extraBonds) {
        // CoordGen❗✔️:         delete m_extraBond;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     m_extraBonds.clear();
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (auto& _fragment : _fragments) {
        // CoordGen❗✔️:         delete _fragment;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     _fragments.clear();
        // CoordGen❗✔️:
        // CoordGen❗✔️:     for (auto& _molecule : m_molecules) {
        // CoordGen❗✔️:
        // CoordGen❗✔️:         delete _molecule;
        // CoordGen❗✔️:     }
        // CoordGen❗✔️:
        // CoordGen❗✔️:     m_molecules.clear();
        // CoordGen❗✔️: }
        // Sole typed working-graph arenas implement source deletion. Their
        // payload destructors do not dereference neighboring atom/bond handles.
        self.graph = Graph::default();
        self.prepared.reference_atoms.clear();
        self.prepared.reference_bonds.clear();
        self.fragments.clear();
        self.prepared.components.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn ring(n: usize) -> (Graph, ComponentIndex) {
        let mut g = Graph::default();
        let c = g.add_component();
        let atoms: Vec<_> = (0..n)
            .map(|_| {
                let a = g.add_atom(c);
                g.atoms[a.0].atomic_number = 6;
                a
            })
            .collect();
        for i in 0..n {
            g.add_bond(c, atoms[i], atoms[(i + 1) % n]);
        }
        (g, c)
    }
    #[test]
    fn complete_regular_ring_engine_preserves_source_bond_length() {
        let (g, c) = ring(6);
        let mut e = Engine::initialize(g, c, 0.01, false, false, false, false);
        assert!(e.run_generate_coordinates());
        assert_eq!(e.prepared.reference_atoms.len(), 6);
        assert_eq!(
            e.graph.components[e.prepared.components[0].0].rings.len(),
            1
        );
        for b in &e.graph.bonds {
            let d = e.graph.atoms[b.start.0].coordinates - e.graph.atoms[b.end.0].coordinates;
            assert!((d.length() - 50.0).abs() < 0.02);
        }
    }
    #[test]
    fn perfect_macrocycle_fit_finishes_on_a_sixty_membered_ring() {
        // ReShiki regression (Ameyanagi/COSMolKit c753835e). The first shape
        // fits in every batch, leaving the upstream candidate counter at zero.
        let (graph, component) = ring(60);
        let mut engine = Engine::initialize(graph, component, 0.01, false, false, false, false);
        assert!(engine.run_generate_coordinates());
        assert_eq!(engine.prepared.reference_atoms.len(), 60);
        for bond in &engine.graph.bonds {
            let a = engine.graph.atoms[bond.start.0].coordinates;
            let b = engine.graph.atoms[bond.end.0].coordinates;
            assert!(((a - b).length() - super::super::maths::BOND_LENGTH).abs() < 0.02);
        }
    }
    #[test]
    fn complete_macrocycle_and_recursive_forced_open_lifecycle() {
        for force_open in [false, true] {
            let (g, c) = ring(12);
            let mut e = Engine::initialize(g, c, 0.01, false, force_open, false, false);
            let _clean = e.run_generate_coordinates();
            assert_eq!(e.prepared.reference_atoms.len(), 12);
            for &a in &e.prepared.reference_atoms {
                let p = e.graph.atoms[a.0].coordinates;
                assert!(p.x.is_finite() && p.y.is_finite());
            }
            let c = e.prepared.components[0];
            assert_eq!(e.graph.components[c.0].rings.len(), 1);
            for &r in &e.graph.components[c.0].rings {
                assert_eq!(e.graph.rings[r].atoms.len(), 12);
            }
        }
    }
}

#[cfg(test)]
mod lifecycle_tests {
    use super::*;
    #[test]
    fn empty_sanity_and_zero_order_meta_engine() {
        let mut g = Graph::default();
        let c = g.add_component();
        let mut e = Engine::initialize(g, c, 0.01, false, false, false, false);
        assert!(e.run_generate_coordinates());
        assert!(e.prepared.reference_atoms.is_empty());
        let mut g = Graph::default();
        let c = g.add_component();
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        g.atoms[a.0].atomic_number = 6;
        g.atoms[b.0].atomic_number = 7;
        let bond = g.add_bond(c, a, b);
        g.bonds[bond.0].order = 0;
        let mut e = Engine::initialize(g, c, 0.01, false, false, false, false);
        let _clean = e.run_generate_coordinates();
        assert_eq!(e.prepared.components.len(), 2);
        assert_eq!(e.prepared.proximity_relations.len(), 1);
        assert!((e.graph.atoms[a.0].coordinates - e.graph.atoms[b.0].coordinates).length() > 0.0);
    }
    #[test]
    fn fully_fixed_fragment_retains_template_coordinates() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        g.atoms[a.0].atomic_number = 6;
        g.atoms[b.0].atomic_number = 6;
        g.add_bond(c, a, b);
        for (atom, x) in [(a, 10.0), (b, 60.0)] {
            g.atoms[atom.0].fixed = true;
            g.atoms[atom.0].constrained = true;
            g.atoms[atom.0].template_coordinates = Point::new(x, 20.0);
        }
        let mut e = Engine::initialize(g, c, 0.01, false, false, false, false);
        let _clean = e.run_generate_coordinates();
        assert_eq!(e.graph.atoms[a.0].coordinates, Point::new(10.0, 20.0));
        assert_eq!(e.graph.atoms[b.0].coordinates, Point::new(60.0, 20.0));
    }
}

#[cfg(test)]
mod stereo_tests {
    use super::super::graph::{BondStereo, BondStereoInfo};
    use super::*;
    #[test]
    fn full_engine_preserves_both_double_bond_stereo_states() {
        for stereo in [BondStereo::Cis, BondStereo::Trans] {
            let mut g = Graph::default();
            let c = g.add_component();
            let atoms: Vec<_> = (0..4)
                .map(|_| {
                    let a = g.add_atom(c);
                    g.atoms[a.0].atomic_number = 6;
                    a
                })
                .collect();
            g.add_bond(c, atoms[0], atoms[1]);
            let double = g.add_bond(c, atoms[1], atoms[2]);
            g.bonds[double.0].order = 2;
            g.add_bond(c, atoms[2], atoms[3]);
            g.update_component(c);
            g.bonds[double.0].stereo = BondStereoInfo {
                atom1: Some(atoms[0]),
                atom2: Some(atoms[3]),
                stereo,
            };
            g.set_absolute_stereo_from_stereo_info(double);
            let mut e = Engine::initialize(g, c, 0.01, false, false, false, false);
            let _clean = e.run_generate_coordinates();
            assert!(e.graph.check_stereochemistry(double));
        }
    }
}
