//! Original template normalization, ranking, canonical traversal and matcher.
use super::graph::{Atom, AtomIndex, Bond, BondIndex, Component, Graph};
use super::maths::{MACROCYCLE, Point, same_side};
use super::template_data::{Template, coordgen_templates};
use std::collections::VecDeque;
use std::sync::OnceLock;

pub(super) fn load_templates() -> &'static [Template] {
    // CoordGen✔️✔️: void sketcherMinimizer::loadTemplates()
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     static bool loaded = false;
    // CoordGen✔️✔️:     if (loaded || !m_templates.getTemplates().empty()) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     m_templates.getTemplates() = coordgen_templates();
    // CoordGen✔️✔️:     for (auto* m : m_templates.getTemplates()) {
    // CoordGen✔️✔️:         normalizeTemplate(m);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: #ifdef USE_MAEPARSER
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     string filename = getUserTemplateFileName();
    // CoordGen✔️✔️:     loadTemplate(filename, m_templates.getTemplates());
    // CoordGen✔️✔️:
    // CoordGen✔️✔️: #endif
    // CoordGen✔️✔️:     loaded = true;
    // CoordGen✔️✔️: }
    // Behavior: same compiled 82-template list then per-template normalization;
    // no USE_MAEPARSER path exists. Immutable OnceLock prevents cross-call
    // mutations and source lazy-load race without changing template order.
    // Cost: once-only O(template data) construction/normalization, O(1) reuse.
    static TEMPLATES: OnceLock<Vec<Template>> = OnceLock::new();
    TEMPLATES.get_or_init(|| {
        let mut templates = coordgen_templates();
        for t in &mut templates {
            normalize_template(
                &mut t.graph.atoms,
                &t.graph.bonds,
                &t.graph.components[t.component.0],
            );
        }
        templates
    })
}

pub(super) fn normalize_template(atoms: &mut [Box<Atom>], bonds: &[Bond], component: &Component) {
    // CoordGen✔️✔️: static void normalizeTemplate(sketcherMinimizerMolecule* mol)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     // normalize bond length and set _generalUseN on atoms.
    // CoordGen✔️✔️:     vector<float> dds;
    // CoordGen✔️✔️:     vector<int> ns;
    // CoordGen✔️✔️:     for (auto& _bond : mol->_bonds) {
    // CoordGen✔️✔️:         sketcherMinimizerPointF v =
    // CoordGen✔️✔️:             _bond->startAtom->coordinates - _bond->endAtom->coordinates;
    // CoordGen✔️✔️:         float dd = v.x() * v.x() + v.y() * v.y();
    // CoordGen✔️✔️:         bool found = false;
    // CoordGen✔️✔️:         for (unsigned int j = 0; j < dds.size(); ++j) {
    // CoordGen✔️✔️:             if (dd * 0.9 < dds[j] && dd * 1.1 > dds[j]) {
    // CoordGen✔️✔️:                 ++ns[j];
    // CoordGen✔️✔️:                 found = true;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (!found) {
    // CoordGen✔️✔️:             dds.push_back(dd);
    // CoordGen✔️✔️:             ns.push_back(1);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (!dds.empty()) {
    // CoordGen✔️✔️:         int maxI = 0;
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < ns.size(); ++i) {
    // CoordGen✔️✔️:             if (ns[i] > ns[maxI]) {
    // CoordGen✔️✔️:                 maxI = i;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         float f = sqrt(dds[maxI]);
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < mol->_atoms.size(); ++i) {
    // CoordGen✔️✔️:             mol->_atoms[i]->coordinates /= f;
    // CoordGen✔️✔️:             mol->_atoms[i]->_generalUseN = i;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: source first-within-10%-bin and first-largest-frequency tie,
    // f64 comparisons, f32 sqrt and direct coordinate division without setter
    // re-rounding. Cost: same nested bin scans and vectors, one atom pass.
    let mut dds = Vec::<f32>::new();
    let mut counts = Vec::<i32>::new();
    for &b in &component.bonds {
        let b = &bonds[b.0];
        let v = atoms[b.start.0].coordinates - atoms[b.end.0].coordinates;
        let dd = v.x * v.x + v.y * v.y;
        let mut found = false;
        for j in 0..dds.len() {
            if dd as f64 * 0.9 < dds[j] as f64 && dd as f64 * 1.1 > dds[j] as f64 {
                counts[j] += 1;
                found = true;
                break;
            }
        }
        if !found {
            dds.push(dd);
            counts.push(1);
        }
    }
    if !dds.is_empty() {
        let mut max = 0;
        for i in 0..counts.len() {
            if counts[i] > counts[max] {
                max = i;
            }
        }
        let f = dds[max].sqrt();
        for (i, &a) in component.atoms.iter().enumerate() {
            atoms[a.0].coordinates /= f;
            atoms[a.0].general_n = i as i32;
        }
    }
}

pub(super) fn morgan_scores(
    atoms: &[Box<Atom>],
    bonds: &[Bond],
    atom_order: &[AtomIndex],
    bond_order: &[BondIndex],
    old: &mut Vec<i32>,
) -> i32 {
    // CoordGen✔️✔️: int sketcherMinimizer::morganScores(const vector<sketcherMinimizerAtom*>& atoms,
    // CoordGen✔️✔️:                                     const vector<sketcherMinimizerBond*>& bonds,
    // CoordGen✔️✔️:                                     vector<int>& oldScores)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     // assumes that atom[i]->_generalUseN = i
    // CoordGen✔️✔️:     if (atoms.size() < 2) {
    // CoordGen✔️✔️:         return 0;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     oldScores = vector<int>(atoms.size(), 1);
    // CoordGen✔️✔️:     vector<int> newScores(atoms.size(), 0);
    // CoordGen✔️✔️:     vector<int> orderedScores;
    // CoordGen✔️✔️:     bool goOn = false;
    // CoordGen✔️✔️:     int n = 0;
    // CoordGen✔️✔️:     size_t idx1, idx2;
    // CoordGen✔️✔️:     size_t oldTies = atoms.size();
    // CoordGen✔️✔️:     unsigned int i = 0, j = 0;
    // CoordGen✔️✔️:     do {
    // CoordGen✔️✔️:         ++n;
    // CoordGen✔️✔️:         for (i = 0; i < bonds.size(); ++i) {
    // CoordGen✔️✔️:             idx1 = bonds[i]->startAtom->_generalUseN;
    // CoordGen✔️✔️:             idx2 = bonds[i]->endAtom->_generalUseN;
    // CoordGen❗✔️:             newScores[idx1] += oldScores[idx2];
    // CoordGen❗✔️:             newScores[idx2] += oldScores[idx1];
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         orderedScores = newScores;
    // CoordGen✔️✔️:         stable_sort(orderedScores.begin(), orderedScores.end());
    // CoordGen✔️✔️:         size_t newTies = 0;
    // CoordGen✔️✔️:         for (j = 1; j < orderedScores.size(); j++) {
    // CoordGen✔️✔️:             if (orderedScores[j] == orderedScores[j - 1]) {
    // CoordGen✔️✔️:                 newTies++;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (newTies < oldTies) {
    // CoordGen✔️✔️:             goOn = true;
    // CoordGen✔️✔️:             oldTies = newTies;
    // CoordGen✔️✔️:             oldScores = newScores;
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             goOn = false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     } while (goOn);
    // CoordGen✔️✔️:     return n;
    // CoordGen✔️✔️: }
    // CoordGen✔️✔️:
    // Behavior: source cumulative newScores (deliberately NOT zeroed between
    // iterations), last-improving oldScores and tie-count stop. Signed native
    // accumulator arithmetic is explicit wrapping in both debug/release.
    // Source signed overflow is undefined and occurs on ordinary long paths;
    // that domain is not claimed equivalent until fixed-reference review.
    // Cost: same three O(A) vectors and per-round bonds/stable sort/copies.
    if atom_order.len() < 2 {
        return 0;
    }
    old.clear();
    old.resize(atom_order.len(), 1);
    let mut new = vec![0_i32; atom_order.len()];
    let mut ordered = Vec::new();
    let mut old_ties = atom_order.len();
    let mut n = 0;
    loop {
        n += 1;
        for &b in bond_order {
            let b = &bonds[b.0];
            let i = atoms[b.start.0].general_n as usize;
            let j = atoms[b.end.0].general_n as usize;
            // Independently reviewed fixed GCC14/x86-64 reference:
            // 0x6d594/59c load oldScores as 32-bit; 0x6d598/59f add into
            // newScores as 32-bit memory destinations. These two cumulative
            // additions therefore correspond to wrapping_add in this build.
            // C++ signed overflow on arbitrary builds remains qualified.
            new[i] = new[i].wrapping_add(old[j]);
            new[j] = new[j].wrapping_add(old[i]);
        }
        ordered.clone_from(&new);
        ordered.sort();
        let mut new_ties = 0;
        for j in 1..ordered.len() {
            if ordered[j] == ordered[j - 1] {
                new_ties += 1;
            }
        }
        if new_ties < old_ties {
            old_ties = new_ties;
            old.clone_from(&new);
        } else {
            break;
        }
    }
    n
}

pub(super) fn canonical_ordering(
    atoms: &mut [Box<Atom>],
    bonds: &mut [Bond],
    component: &mut Component,
) {
    // CoordGen✔️✔️: void sketcherMinimizer::canonicalOrdering(sketcherMinimizerMolecule* minMol)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     vector<int> scores;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < minMol->_atoms.size(); i++) {
    // CoordGen✔️✔️:         minMol->_atoms[i]->_generalUseN = i;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     sketcherMinimizer::morganScores(minMol->_atoms, minMol->_bonds, scores);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (scores.size() == minMol->_atoms.size()) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < scores.size(); i++) {
    // CoordGen❗✔️:             scores[i] *= 100;
    // CoordGen❗✔️:             scores[i] += minMol->_atoms[i]->atomicNumber;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* at : minMol->_atoms) {
    // CoordGen✔️✔️:             at->neighbors.clear();
    // CoordGen✔️✔️:             at->bonds.clear();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (sketcherMinimizerBond* bo : minMol->_bonds) {
    // CoordGen✔️✔️:             bo->startAtom->neighbors.push_back(bo->endAtom);
    // CoordGen✔️✔️:             bo->endAtom->neighbors.push_back(bo->startAtom);
    // CoordGen✔️✔️:             bo->startAtom->bonds.push_back(bo);
    // CoordGen✔️✔️:             bo->endAtom->bonds.push_back(bo);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         vector<sketcherMinimizerAtom*> newAtoms;
    // CoordGen✔️✔️:         vector<sketcherMinimizerBond*> newBonds;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < minMol->_atoms.size(); i++) {
    // CoordGen✔️✔️:             minMol->_atoms[i]->_generalUseN = i;
    // CoordGen✔️✔️:             minMol->_atoms[i]->_generalUseVisited = false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (auto& _bond : minMol->_bonds) {
    // CoordGen✔️✔️:             _bond->_SSSRVisited = false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         bool found = true;
    // CoordGen✔️✔️:         do {
    // CoordGen✔️✔️:             int scoreMaxI = -1;
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < scores.size(); i++) {
    // CoordGen✔️✔️:                 if (minMol->_atoms[i]->_generalUseVisited) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (scoreMaxI == -1) {
    // CoordGen✔️✔️:                     scoreMaxI = i;
    // CoordGen✔️✔️:                 } else if (scores[i] > scores[scoreMaxI]) {
    // CoordGen✔️✔️:                     scoreMaxI = i;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (scoreMaxI > -1) {
    // CoordGen✔️✔️:                 queue<sketcherMinimizerAtom*> q;
    // CoordGen✔️✔️:                 q.push(minMol->_atoms[scoreMaxI]);
    // CoordGen✔️✔️:                 minMol->_atoms[scoreMaxI]->_generalUseVisited = true;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 while (!q.empty()) {
    // CoordGen✔️✔️:                     sketcherMinimizerAtom* at = q.front();
    // CoordGen✔️✔️:                     newAtoms.push_back(at);
    // CoordGen✔️✔️:                     q.pop();
    // CoordGen✔️✔️:                     int neighI = -1;
    // CoordGen✔️✔️:                     do {
    // CoordGen✔️✔️:                         neighI = -1;
    // CoordGen✔️✔️:                         for (unsigned int i = 0; i < at->neighbors.size();
    // CoordGen✔️✔️:                              i++) {
    // CoordGen✔️✔️:                             if (at->bonds[i]->_SSSRVisited) {
    // CoordGen✔️✔️:                                 continue;
    // CoordGen✔️✔️:                             } else {
    // CoordGen✔️✔️:                                 if (neighI == -1) {
    // CoordGen✔️✔️:                                     neighI = i;
    // CoordGen✔️✔️:                                 } else {
    // CoordGen✔️✔️:                                     if (scores[at->neighbors[neighI]
    // CoordGen✔️✔️:                                                    ->_generalUseN] <
    // CoordGen✔️✔️:                                         scores[at->neighbors[i]
    // CoordGen✔️✔️:                                                    ->_generalUseN]) {
    // CoordGen✔️✔️:                                         neighI = i;
    // CoordGen✔️✔️:                                     }
    // CoordGen✔️✔️:                                 }
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                         if (neighI > -1) {
    // CoordGen✔️✔️:                             if (!at->neighbors[neighI]->_generalUseVisited) {
    // CoordGen✔️✔️:                                 at->neighbors[neighI]->_generalUseVisited =
    // CoordGen✔️✔️:                                     true;
    // CoordGen✔️✔️:                                 q.push(at->neighbors[neighI]);
    // CoordGen✔️✔️:                             }
    // CoordGen✔️✔️:                             at->bonds[neighI]->_SSSRVisited = true;
    // CoordGen✔️✔️:                             newBonds.push_back(at->bonds[neighI]);
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                     } while (neighI > -1);
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             } else {
    // CoordGen✔️✔️:                 found = false;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         } while (found);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         minMol->_atoms = newAtoms;
    // CoordGen✔️✔️:         minMol->_bonds = newBonds;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: exact source first-highest score/neighbor ties and breadth-first
    // append ordering, without rewriting source general_n after reordering.
    // Cost: same source repeated maximum-neighbor scans and two output vectors.
    for (i, &a) in component.atoms.iter().enumerate() {
        atoms[a.0].general_n = i as i32;
    }
    let mut scores = Vec::new();
    morgan_scores(
        atoms,
        bonds,
        &component.atoms,
        &component.bonds,
        &mut scores,
    );
    if scores.len() != component.atoms.len() {
        return;
    }
    // Source signed multiply/add can overflow on an ordinary C34 path.
    // Wrapping target behavior remains explicitly under fixed-reference review.
    for i in 0..scores.len() {
        scores[i] = scores[i]
            .wrapping_mul(100)
            .wrapping_add(atoms[component.atoms[i].0].atomic_number);
    }
    for &a in &component.atoms {
        atoms[a.0].neighbors.clear();
        atoms[a.0].bonds.clear();
    }
    for &b in &component.bonds {
        let bond = &bonds[b.0];
        atoms[bond.start.0].neighbors.push(bond.end);
        atoms[bond.end.0].neighbors.push(bond.start);
        atoms[bond.start.0].bonds.push(b);
        atoms[bond.end.0].bonds.push(b);
    }
    let mut new_atoms = Vec::new();
    let mut new_bonds = Vec::new();
    for (i, &a) in component.atoms.iter().enumerate() {
        atoms[a.0].general_n = i as i32;
        atoms[a.0].general_visited = false;
    }
    for &b in &component.bonds {
        bonds[b.0].sssr_visited = false;
    }
    loop {
        let mut best = None;
        for i in 0..scores.len() {
            if atoms[component.atoms[i].0].general_visited {
                continue;
            }
            if best.is_none_or(|b| scores[i] > scores[b]) {
                best = Some(i);
            }
        }
        let Some(best) = best else {
            break;
        };
        let seed = component.atoms[best];
        let mut q = VecDeque::new();
        q.push_back(seed);
        atoms[seed.0].general_visited = true;
        while let Some(a) = q.pop_front() {
            new_atoms.push(a);
            loop {
                let mut neighbor = None;
                for i in 0..atoms[a.0].neighbors.len() {
                    if bonds[atoms[a.0].bonds[i].0].sssr_visited {
                        continue;
                    }
                    if neighbor.is_none_or(|n: usize| {
                        scores[atoms[atoms[a.0].neighbors[n].0].general_n as usize]
                            < scores[atoms[atoms[a.0].neighbors[i].0].general_n as usize]
                    }) {
                        neighbor = Some(i);
                    }
                }
                let Some(n) = neighbor else {
                    break;
                };
                let next = atoms[a.0].neighbors[n];
                if !atoms[next.0].general_visited {
                    atoms[next.0].general_visited = true;
                    q.push_back(next);
                }
                let b = atoms[a.0].bonds[n];
                bonds[b.0].sssr_visited = true;
                new_bonds.push(b);
            }
        }
    }
    component.atoms = new_atoms;
    component.bonds = new_bonds;
}

pub(super) fn compare(
    graph: &Graph,
    atoms: &[AtomIndex],
    bonds: &[BondIndex],
    template: &Template,
    mapping: &mut Vec<u32>,
) -> bool {
    // CoordGen✔️✔️: bool sketcherMinimizer::compare(const vector<sketcherMinimizerAtom*>& atoms,
    // CoordGen✔️✔️:                                 const vector<sketcherMinimizerBond*>& bonds,
    // CoordGen✔️✔️:                                 sketcherMinimizerMolecule* templ,
    // CoordGen✔️✔️:                                 vector<unsigned int>& mapping)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (atoms.size() != templ->_atoms.size()) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     vector<int> molScores, tempScores;
    // CoordGen✔️✔️:     int molIter = morganScores(atoms, bonds, molScores);
    // CoordGen✔️✔️:     int templateIter = morganScores(templ->_atoms, templ->_bonds, tempScores);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (molIter != templateIter) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     size_t size = atoms.size();
    // CoordGen✔️✔️:     vector<bool> matrix(size * size, false);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<sketcherMinimizerPointF> templateCoordinates;
    // CoordGen✔️✔️:     vector<vector<size_t>> molBonds;
    // CoordGen✔️✔️:     vector<vector<size_t>> templateBonds;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     // for double bond chirality
    // CoordGen✔️✔️:     //   vector < vector < int > > templateAllowedZChains;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<vector<size_t>> molCisTransChains;
    // CoordGen✔️✔️:     vector<bool> molIsCis;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (unsigned int ma = 0; ma < size; ma++) {
    // CoordGen✔️✔️:         vector<size_t> vec;
    // CoordGen✔️✔️:         molBonds.push_back(vec);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (unsigned int ta = 0; ta < size; ta++) {
    // CoordGen✔️✔️:         vector<size_t> vec;
    // CoordGen✔️✔️:         templateBonds.push_back(vec);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (unsigned int ta = 0; ta < size; ta++) {
    // CoordGen✔️✔️:         templateCoordinates.push_back(templ->_atoms[ta]->coordinates);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (auto bond : bonds) {
    // CoordGen✔️✔️:         if (bond->bondOrder == 2) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             sketcherMinimizerBond* b = bond;
    // CoordGen✔️✔️:             if (b->m_ignoreZE) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             bool ok = false;
    // CoordGen✔️✔️:             if (b->rings.empty()) {
    // CoordGen✔️✔️:                 ok = true;
    // CoordGen✔️✔️:             } else {
    // CoordGen✔️✔️:                 ok = true;
    // CoordGen✔️✔️:                 for (auto& ring : b->rings) {
    // CoordGen✔️✔️:                     if (ring->_atoms.size() < MACROCYCLE) {
    // CoordGen✔️✔️:                         ok = false;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!ok) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             sketcherMinimizerAtom* startA = b->startAtomCIPFirstNeighbor();
    // CoordGen✔️✔️:             sketcherMinimizerAtom* endA = b->endAtomCIPFirstNeighbor();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             sketcherMinimizerAtom* startN = nullptr;
    // CoordGen✔️✔️:             sketcherMinimizerAtom* endN = nullptr;
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < b->startAtom->neighbors.size(); i++) {
    // CoordGen✔️✔️:                 if (b->startAtom->neighbors[i] == b->endAtom) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 bool found = false;
    // CoordGen✔️✔️:                 for (auto atom : atoms) {
    // CoordGen✔️✔️:                     if (atom == b->startAtom->neighbors[i]) {
    // CoordGen✔️✔️:                         startN = b->startAtom->neighbors[i];
    // CoordGen✔️✔️:                         found = true;
    // CoordGen✔️✔️:                         break;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (found) {
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             for (unsigned int i = 0; i < b->endAtom->neighbors.size(); i++) {
    // CoordGen✔️✔️:                 if (b->endAtom->neighbors[i] == b->startAtom) {
    // CoordGen✔️✔️:                     continue;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 bool found = false;
    // CoordGen✔️✔️:                 for (auto atom : atoms) {
    // CoordGen✔️✔️:                     if (atom == b->endAtom->neighbors[i]) {
    // CoordGen✔️✔️:                         endN = b->endAtom->neighbors[i];
    // CoordGen✔️✔️:                         found = true;
    // CoordGen✔️✔️:                         break;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (found) {
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             if (startN && endN && startA && endA) {
    // CoordGen✔️✔️:                 bool isCis = b->isZ;
    // CoordGen✔️✔️:                 if (startN != startA) {
    // CoordGen✔️✔️:                     isCis = !isCis;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 if (endN != endA) {
    // CoordGen✔️✔️:                     isCis = !isCis;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:                 vector<size_t> chain;
    // CoordGen✔️✔️:                 chain.push_back(startN->_generalUseN);
    // CoordGen✔️✔️:                 chain.push_back(b->startAtom->_generalUseN);
    // CoordGen✔️✔️:                 chain.push_back(b->endAtom->_generalUseN);
    // CoordGen✔️✔️:                 chain.push_back(endN->_generalUseN);
    // CoordGen✔️✔️:                 molCisTransChains.push_back(chain);
    // CoordGen✔️✔️:                 molIsCis.push_back(isCis);
    // CoordGen✔️✔️:                 // cerr << "chiral double bond" <<isCis<<"    "<<b->isZ<<endl;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     // assuming that _generalUseN is set as the index of each atom
    // CoordGen✔️✔️:     for (auto bond : bonds) {
    // CoordGen✔️✔️:         size_t in1 = bond->startAtom->_generalUseN;
    // CoordGen✔️✔️:         size_t in2 = bond->endAtom->_generalUseN;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         if (in1 < in2) {
    // CoordGen✔️✔️:             molBonds[in2].push_back(in1);
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             molBonds[in1].push_back(in2);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (auto& _bond : templ->_bonds) {
    // CoordGen✔️✔️:         size_t in1 = _bond->startAtom->_generalUseN;
    // CoordGen✔️✔️:         size_t in2 = _bond->endAtom->_generalUseN;
    // CoordGen✔️✔️:         if (in1 < in2) {
    // CoordGen✔️✔️:             templateBonds[in2].push_back(in1);
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             templateBonds[in1].push_back(in2);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (unsigned int ma = 0; ma < atoms.size(); ma++) {
    // CoordGen✔️✔️:         for (unsigned int ta = 0; ta < templ->_atoms.size(); ta++) {
    // CoordGen✔️✔️:             if (molScores[ma] == tempScores[ta]) {
    // CoordGen✔️✔️:                 matrix[ma * size + ta] = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     bool found = false;
    // CoordGen✔️✔️:     vector<unsigned int> solution;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < size; i++) {
    // CoordGen✔️✔️:         if (!matrix[i]) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         checkIdentity(solution, i, matrix, templateCoordinates, molBonds,
    // CoordGen✔️✔️:                       templateBonds, molCisTransChains, molIsCis, size, found,
    // CoordGen✔️✔️:                       mapping);
    // CoordGen✔️✔️:         if (found) {
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return found;
    // CoordGen✔️✔️: }
    // Behavior: source Morgan iterations/equality matrix and connectivity-only
    // mapping with double-bond geometric constraints; no chemical matcher.
    // Atomic number and bond order are not added to source template matching.
    // Cost: same score/matrix/adjacency buffers and recursive candidate order.
    let t = &template.graph;
    let tc = &t.components[template.component.0];
    if atoms.len() != tc.atoms.len() {
        return false;
    }
    let mut mol_scores = Vec::new();
    let mut template_scores = Vec::new();
    let mol_iter = morgan_scores(&graph.atoms, &graph.bonds, atoms, bonds, &mut mol_scores);
    let temp_iter = morgan_scores(
        &t.atoms,
        &t.bonds,
        &tc.atoms,
        &tc.bonds,
        &mut template_scores,
    );
    if mol_iter != temp_iter {
        return false;
    }
    let size = atoms.len();
    let mut matrix = vec![false; size * size];
    let coordinates: Vec<_> = tc.atoms.iter().map(|a| t.atoms[a.0].coordinates).collect();
    let mut mol_bonds = vec![Vec::new(); size];
    let mut template_bonds = vec![Vec::new(); size];
    let mut chains = Vec::new();
    let mut is_cis = Vec::new();
    for &b in bonds {
        let bond = &graph.bonds[b.0];
        if bond.order == 2 {
            if bond.ignore_ze {
                continue;
            }
            let mut ok = true;
            for &r in &bond.rings {
                if graph.rings[r].atoms.len() < MACROCYCLE {
                    ok = false;
                }
            }
            if !ok {
                continue;
            }
            let start_a = graph.start_cip_first_neighbor(b);
            let end_a = graph.end_cip_first_neighbor(b);
            let mut start_n = None;
            let mut end_n = None;
            for &n in &graph.atoms[bond.start.0].neighbors {
                if n == bond.end {
                    continue;
                }
                if atoms.contains(&n) {
                    start_n = Some(n);
                    break;
                }
            }
            for &n in &graph.atoms[bond.end.0].neighbors {
                if n == bond.start {
                    continue;
                }
                if atoms.contains(&n) {
                    end_n = Some(n);
                    break;
                }
            }
            if let (Some(start_n), Some(end_n), Some(start_a), Some(end_a)) =
                (start_n, end_n, start_a, end_a)
            {
                let mut cis = bond.is_z;
                if start_n != start_a {
                    cis = !cis;
                }
                if end_n != end_a {
                    cis = !cis;
                }
                chains.push([
                    graph.atoms[start_n.0].general_n as usize,
                    graph.atoms[bond.start.0].general_n as usize,
                    graph.atoms[bond.end.0].general_n as usize,
                    graph.atoms[end_n.0].general_n as usize,
                ]);
                is_cis.push(cis);
            }
        }
    }
    for &b in bonds {
        let b = &graph.bonds[b.0];
        let i = graph.atoms[b.start.0].general_n as usize;
        let j = graph.atoms[b.end.0].general_n as usize;
        if i < j {
            mol_bonds[j].push(i);
        } else {
            mol_bonds[i].push(j);
        }
    }
    for &b in &tc.bonds {
        let b = &t.bonds[b.0];
        let i = t.atoms[b.start.0].general_n as usize;
        let j = t.atoms[b.end.0].general_n as usize;
        if i < j {
            template_bonds[j].push(i);
        } else {
            template_bonds[i].push(j);
        }
    }
    for ma in 0..atoms.len() {
        for ta in 0..tc.atoms.len() {
            if mol_scores[ma] == template_scores[ta] {
                matrix[ma * size + ta] = true;
            }
        }
    }
    let mut found = false;
    for i in 0..size {
        if !matrix[i] {
            continue;
        }
        check_identity(
            Vec::new(),
            i as u32,
            &matrix,
            &coordinates,
            &mol_bonds,
            &template_bonds,
            &chains,
            &is_cis,
            size,
            &mut found,
            mapping,
        );
        if found {
            break;
        }
    }
    found
}

#[allow(clippy::too_many_arguments)]
fn check_identity(
    mut solution: Vec<u32>,
    new_sol: u32,
    matrix: &[bool],
    coordinates: &[Point],
    mol_bonds: &[Vec<usize>],
    template_bonds: &[Vec<usize>],
    chains: &[[usize; 4]],
    is_cis: &[bool],
    size: usize,
    found: &mut bool,
    mapping: &mut Vec<u32>,
) {
    // CoordGen✔️✔️: void sketcherMinimizer::checkIdentity(
    // CoordGen✔️✔️:     vector<unsigned int> solution, int newSol, vector<bool>& matrix,
    // CoordGen✔️✔️:     vector<sketcherMinimizerPointF>& templateCoordinates,
    // CoordGen✔️✔️:     vector<vector<size_t>>& molBonds, vector<vector<size_t>>& templateBonds,
    // CoordGen✔️✔️:     vector<vector<size_t>>& molCisTransChains, vector<bool>& molIsCis,
    // CoordGen✔️✔️:     size_t size, bool& found, vector<unsigned int>& mapping)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     solution.push_back(newSol);
    // CoordGen✔️✔️:     if (solution.size() == size) {
    // CoordGen✔️✔️:         // check double bonds stereo
    // CoordGen✔️✔️:         bool doubleBondsStereoOk = true;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (size_t i = 0; i < molCisTransChains.size(); i++) {
    // CoordGen✔️✔️:             sketcherMinimizerPointF p1 =
    // CoordGen✔️✔️:                 templateCoordinates[solution[molCisTransChains[i][0]]];
    // CoordGen✔️✔️:             sketcherMinimizerPointF p2 =
    // CoordGen✔️✔️:                 templateCoordinates[solution[molCisTransChains[i][1]]];
    // CoordGen✔️✔️:             sketcherMinimizerPointF p3 =
    // CoordGen✔️✔️:                 templateCoordinates[solution[molCisTransChains[i][2]]];
    // CoordGen✔️✔️:             sketcherMinimizerPointF p4 =
    // CoordGen✔️✔️:                 templateCoordinates[solution[molCisTransChains[i][3]]];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             if (molIsCis[i] !=
    // CoordGen✔️✔️:                 sketcherMinimizerMaths::sameSide(p1, p4, p2, p3)) {
    // CoordGen✔️✔️:                 doubleBondsStereoOk = false;
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         if (doubleBondsStereoOk) {
    // CoordGen✔️✔️:             found = true;
    // CoordGen✔️✔️:             mapping = solution;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < size; i++) {
    // CoordGen✔️✔️:             if (found) {
    // CoordGen✔️✔️:                 break;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (!(matrix[solution.size() * size + i])) {
    // CoordGen✔️✔️:                 continue;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             bool check = true;
    // CoordGen✔️✔️:             for (unsigned int ss : solution) {
    // CoordGen✔️✔️:                 if (ss == i) {
    // CoordGen✔️✔️:                     check = false;
    // CoordGen✔️✔️:                     break;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (check) {
    // CoordGen✔️✔️:                 for (const auto& molBond : molBonds[solution.size()]) {
    // CoordGen✔️✔️:                     check = false;
    // CoordGen✔️✔️:                     unsigned int high = i;
    // CoordGen✔️✔️:                     unsigned int low = solution[molBond];
    // CoordGen✔️✔️:                     if (low > high) {
    // CoordGen✔️✔️:                         std::swap(low, high);
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     for (auto ch : templateBonds[high]) {
    // CoordGen✔️✔️:                         if (ch == low) {
    // CoordGen✔️✔️:                             check = true;
    // CoordGen✔️✔️:                             break;
    // CoordGen✔️✔️:                         }
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                     if (!check) {
    // CoordGen✔️✔️:                         break;
    // CoordGen✔️✔️:                     }
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             if (check) {
    // CoordGen✔️✔️:                 checkIdentity(solution, i, matrix, templateCoordinates,
    // CoordGen✔️✔️:                               molBonds, templateBonds, molCisTransChains,
    // CoordGen✔️✔️:                               molIsCis, size, found, mapping);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: source by-value solution recursion, exact candidate order,
    // injectivity/connectivity and final source sameSide stereo constraint.
    // Cost: same search tree, per-recursion vector copy and ordered scans.
    solution.push(new_sol);
    if solution.len() == size {
        let mut stereo_ok = true;
        for i in 0..chains.len() {
            let p1 = coordinates[solution[chains[i][0]] as usize];
            let p2 = coordinates[solution[chains[i][1]] as usize];
            let p3 = coordinates[solution[chains[i][2]] as usize];
            let p4 = coordinates[solution[chains[i][3]] as usize];
            if is_cis[i] != same_side(p1, p4, p2, p3) {
                stereo_ok = false;
                break;
            }
        }
        if stereo_ok {
            *found = true;
            *mapping = solution;
        }
    } else {
        for i in 0..size {
            if *found {
                break;
            }
            if !matrix[solution.len() * size + i] {
                continue;
            }
            let mut check = true;
            for &s in &solution {
                if s == i as u32 {
                    check = false;
                    break;
                }
            }
            if check {
                for &bond in &mol_bonds[solution.len()] {
                    check = false;
                    let mut high = i as u32;
                    let mut low = solution[bond];
                    if low > high {
                        std::mem::swap(&mut low, &mut high);
                    }
                    for &ch in &template_bonds[high as usize] {
                        if ch == low as usize {
                            check = true;
                            break;
                        }
                    }
                    if !check {
                        break;
                    }
                }
            }
            if check {
                check_identity(
                    solution.clone(),
                    i as u32,
                    matrix,
                    coordinates,
                    mol_bonds,
                    template_bonds,
                    chains,
                    is_cis,
                    size,
                    found,
                    mapping,
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chain(size: usize) -> (Graph, super::super::graph::ComponentIndex) {
        let mut g = Graph::default();
        let c = g.add_component();
        let atoms: Vec<_> = (0..size).map(|_| g.add_atom(c)).collect();
        for i in 1..size {
            g.add_bond(c, atoms[i - 1], atoms[i]);
        }
        for (i, &a) in atoms.iter().enumerate() {
            g.atoms[a.0].general_n = i as i32;
        }
        (g, c)
    }

    #[test]
    fn source_cumulative_morgan_scores_and_first_tie_canonical_bfs() {
        let (mut g, c) = chain(5);
        let mut scores = vec![999];
        let component = &g.components[c.0];
        assert_eq!(
            morgan_scores(
                &g.atoms,
                &g.bonds,
                &component.atoms,
                &component.bonds,
                &mut scores
            ),
            3
        );
        assert_eq!(scores, vec![3, 5, 6, 5, 3]);
        canonical_ordering(&mut g.atoms, &mut g.bonds, &mut g.components[c.0]);
        assert_eq!(
            g.components[c.0].atoms,
            vec![
                AtomIndex(2),
                AtomIndex(1),
                AtomIndex(3),
                AtomIndex(0),
                AtomIndex(4)
            ]
        );
        assert_eq!(
            g.components[c.0].bonds,
            vec![BondIndex(1), BondIndex(2), BondIndex(0), BondIndex(3)]
        );
        assert_eq!(g.atoms[2].general_n, 2);
        let (one, c) = chain(1);
        let mut retained = vec![123];
        assert_eq!(
            morgan_scores(
                &one.atoms,
                &one.bonds,
                &one.components[c.0].atoms,
                &one.components[c.0].bonds,
                &mut retained
            ),
            0
        );
        assert_eq!(retained, vec![123]); // source returns before replacing output
    }

    #[test]
    fn source_normalization_uses_first_dominant_bin_and_no_second_round() {
        let (mut g, c) = chain(4);
        for (i, x) in [0.0, 2.0, 4.0, 14.0].into_iter().enumerate() {
            g.atoms[i].coordinates = Point::new(x, 0.0);
        }
        normalize_template(&mut g.atoms, &g.bonds, &g.components[c.0]);
        assert_eq!(
            g.atoms.iter().map(|a| a.coordinates.x).collect::<Vec<_>>(),
            vec![0.0, 1.0, 2.0, 7.0]
        );
        let (mut empty, c) = chain(1);
        empty.atoms[0].general_n = -1;
        normalize_template(&mut empty.atoms, &empty.bonds, &empty.components[c.0]);
        assert_eq!(empty.atoms[0].general_n, -1);
    }

    #[test]
    fn source_template_identity_uses_connectivity_and_keeps_failed_mapping() {
        let (mut template, c) = chain(3);
        template.add_bond(c, AtomIndex(2), AtomIndex(0));
        let t = Template {
            graph: template,
            component: c,
        };
        let (mut g, c) = chain(3);
        let mut mapping = vec![99];
        assert!(!compare(
            &g,
            &g.components[c.0].atoms,
            &g.components[c.0].bonds,
            &t,
            &mut mapping
        ));
        assert_eq!(mapping, vec![99]);
        g.add_bond(c, AtomIndex(2), AtomIndex(0));
        g.atoms[0].atomic_number = 8;
        for b in &mut g.bonds {
            b.order = 3;
        }
        assert!(compare(
            &g,
            &g.components[c.0].atoms,
            &g.components[c.0].bonds,
            &t,
            &mut mapping
        ));
        assert_eq!(mapping, vec![0, 1, 2]);
    }

    #[test]
    fn all_embedded_templates_preserve_source_table_counts_and_endpoint_rows() {
        let raw = coordgen_templates();
        assert_eq!(raw.len(), 82);
        assert_eq!(raw.iter().map(|t| t.graph.atoms.len()).sum::<usize>(), 1704);
        assert_eq!(raw.iter().map(|t| t.graph.bonds.len()).sum::<usize>(), 1963);
        assert_eq!(raw[0].graph.atoms.len(), 36);
        assert_eq!(raw[0].graph.atoms[0].coordinates, Point::new(5.43, -6.0));
        assert_eq!(raw[81].graph.atoms.len(), 9);
        assert_eq!(raw[81].graph.bonds.len(), 11);
        assert_eq!(raw[81].graph.atoms[0].coordinates, Point::new(-6.0, 7.81));
        for t in &raw {
            for b in &t.graph.bonds {
                assert!(b.start.0 < t.graph.atoms.len());
                assert!(b.end.0 < t.graph.atoms.len());
            }
        }
        let defaults = load_templates();
        assert_eq!(defaults.len(), 82);
        assert!(std::ptr::eq(defaults, load_templates()));
        assert_eq!(defaults[0].graph.atoms[0].general_n, 0);
    }
}
