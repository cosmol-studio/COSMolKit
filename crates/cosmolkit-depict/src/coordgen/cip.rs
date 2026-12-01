//! CoordGen's own grouped-parent CIP priority traversal.
use super::atom::same_ring_three;
use super::graph::{Atom, AtomIndex, Bond, RingArena};
use std::cmp::Ordering;
use std::collections::BTreeMap;

/// Only the ordinary CIP graph and the two source stereo stack locals.
/// This bounded borrow never escapes a priority call or owns/allocates atoms.
enum CipAtomSources<'a> {
    Graph(&'a [Box<Atom>]),
    Stereo {
        graph: &'a [Box<Atom>],
        locals: &'a [Atom; 2],
    },
}
impl CipAtomSources<'_> {
    fn graph(&self) -> &[Box<Atom>] {
        match self {
            Self::Graph(graph) | Self::Stereo { graph, .. } => graph,
        }
    }
    fn address(&self, atom: AtomIndex) -> usize {
        &self[atom.0] as *const Atom as usize
    }
}
impl std::ops::Index<usize> for CipAtomSources<'_> {
    type Output = Atom;
    fn index(&self, index: usize) -> &Atom {
        let graph = self.graph();
        if index < graph.len() {
            return &graph[index];
        }
        match self {
            Self::Stereo { locals, .. } => &locals[index - graph.len()],
            Self::Graph(_) => panic!("source live CIP atom"),
        }
    }
}

#[derive(Debug, Clone)]
struct Entry {
    these: Vec<(i32, Option<AtomIndex>)>,
    parent: AtomIndex,
    parents: Vec<AtomIndex>,
}
#[derive(Default)]
struct Scores {
    scores: BTreeMap<AtomIndex, i32>,
    medals: BTreeMap<AtomIndex, Vec<i32>>,
    visited: BTreeMap<AtomIndex, i32>,
}

impl Entry {
    fn new(
        these: Vec<(i32, Option<AtomIndex>)>,
        parent: AtomIndex,
        parents: Vec<AtomIndex>,
    ) -> Self {
        // CoordGen✔️✔️:     CIPAtom(std::vector<std::pair<int, sketcherMinimizerAtom*>> us,
        // CoordGen✔️✔️:             sketcherMinimizerAtom* dad,
        // CoordGen✔️✔️:             std::vector<sketcherMinimizerAtom*> allPars,
        // CoordGen✔️✔️:             std::map<sketcherMinimizerAtom*, int>* scors,
        // CoordGen✔️✔️:             std::map<sketcherMinimizerAtom*, std::vector<int>>* meds,
        // CoordGen✔️✔️:             std::map<sketcherMinimizerAtom*, int>* visits
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:             )
        // CoordGen✔️✔️:         : theseAtoms(std::move(us)), parent(dad),
        // CoordGen✔️✔️:           allParents(std::move(allPars)), scores(scors), visited(visits),
        // CoordGen✔️✔️:           medals(meds)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:     }
        // Behavior: source per-entry groups/parent chain, with score maps owned
        // once by the traversal instead of shared raw pointers. Cost: moves only.
        Self {
            these,
            parent,
            parents,
        }
    }
    fn less(&self, rhs: &Self, left: &Scores, right: &Scores, atoms: &CipAtomSources<'_>) -> bool {
        // CoordGen✔️✔️: bool CIPAtom::operator<(const CIPAtom& rhs) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     /* check if this has priority over rhs. An atom is better than another if it
        // CoordGen✔️✔️:        has a parent in the chain that gets priority. Parents are evaluated
        // CoordGen✔️✔️:        starting from the furthest to the closest.
        // CoordGen✔️✔️:        Priority is assigned to the atom with highest atomic number, or has been
        // CoordGen✔️✔️:        found to have priority due to its children in previous iterations of the
        // CoordGen✔️✔️:        algorithm (scores) or in the present iteration (medals)
        // CoordGen✔️✔️:     */
        // CoordGen✔️✔️:     assert(allParents.size() == rhs.allParents.size());
        // CoordGen✔️✔️:     for (size_t i = 0; i < allParents.size(); i++) {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if (allParents[i]->atomicNumber > rhs.allParents[i]->atomicNumber) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (allParents[i]->atomicNumber < rhs.allParents[i]->atomicNumber) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if ((*scores)[allParents[i]] < (*rhs.scores)[rhs.allParents[i]]) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if ((*scores)[allParents[i]] > (*rhs.scores)[rhs.allParents[i]]) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         vector<int> meds = (*medals)[allParents[i]];
        // CoordGen✔️✔️:         vector<int> meds2 = (*rhs.medals)[rhs.allParents[i]];
        // CoordGen✔️✔️:         size_t s = (meds.size() < meds2.size()) ? meds.size() : meds2.size();
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         for (size_t mm = 0; mm < s; mm++) {
        // CoordGen✔️✔️:             if (meds[mm] > meds2[mm]) {
        // CoordGen✔️✔️:                 return true;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (meds[mm] < meds2[mm]) {
        // CoordGen✔️✔️:                 return false;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (meds.size() > meds2.size()) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (meds2.size() > meds.size()) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     size_t siz = theseAtoms.size();
        // CoordGen✔️✔️:     if (rhs.theseAtoms.size() < siz) {
        // CoordGen✔️✔️:         siz = rhs.theseAtoms.size();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (size_t i = 0; i < siz; i++) {
        // CoordGen✔️✔️:         if (theseAtoms[i].first > rhs.theseAtoms[i].first) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (theseAtoms[i].first < rhs.theseAtoms[i].first) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (theseAtoms.size() > rhs.theseAtoms.size()) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (theseAtoms.size() < rhs.theseAtoms.size()) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior: source priority order; missing map values are zero/empty.
        // Cost: same parent/group scans and logarithmic map access. Borrow medal
        // rows instead of copying them: no intervening writes observe copies.
        assert_eq!(self.parents.len(), rhs.parents.len());
        for i in 0..self.parents.len() {
            let a = self.parents[i];
            let b = rhs.parents[i];
            if atoms[a.0].atomic_number > atoms[b.0].atomic_number {
                return true;
            }
            if atoms[a.0].atomic_number < atoms[b.0].atomic_number {
                return false;
            }
            let s1 = *left.scores.get(&a).unwrap_or(&0);
            let s2 = *right.scores.get(&b).unwrap_or(&0);
            if s1 < s2 {
                return true;
            }
            if s1 > s2 {
                return false;
            }
            let m1 = left.medals.get(&a).map(Vec::as_slice).unwrap_or(&[]);
            let m2 = right.medals.get(&b).map(Vec::as_slice).unwrap_or(&[]);
            for i in 0..m1.len().min(m2.len()) {
                if m1[i] > m2[i] {
                    return true;
                }
                if m1[i] < m2[i] {
                    return false;
                }
            }
            if m1.len() > m2.len() {
                return true;
            }
            if m2.len() > m1.len() {
                return false;
            }
        }
        for i in 0..self.these.len().min(rhs.these.len()) {
            if self.these[i].0 > rhs.these[i].0 {
                return true;
            }
            if self.these[i].0 < rhs.these[i].0 {
                return false;
            }
        }
        self.these.len() > rhs.these.len()
    }
    fn equal(&self, rhs: &Self, left: &Scores, right: &Scores, atoms: &CipAtomSources<'_>) -> bool {
        // CoordGen✔️✔️: bool CIPAtom::operator==(const CIPAtom& rhs) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     assert(allParents.size() == rhs.allParents.size());
        // CoordGen✔️✔️:     for (size_t i = 0; i < allParents.size(); i++) {
        // CoordGen✔️✔️:         if (allParents[i]->atomicNumber != rhs.allParents[i]->atomicNumber) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if ((*scores)[allParents[i]] != (*rhs.scores)[rhs.allParents[i]]) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (theseAtoms.size() != rhs.theseAtoms.size()) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (size_t i = 0; i < theseAtoms.size(); i++) {
        // CoordGen✔️✔️:         if (theseAtoms[i].first != rhs.theseAtoms[i].first) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return true;
        // CoordGen✔️✔️: }
        // Behavior: source equality intentionally ignores medals and pointer
        // identity in theseAtoms. Cost: same linear parent/group map scans.
        assert_eq!(self.parents.len(), rhs.parents.len());
        for i in 0..self.parents.len() {
            let a = self.parents[i];
            let b = rhs.parents[i];
            if atoms[a.0].atomic_number != atoms[b.0].atomic_number {
                return false;
            }
            if left.scores.get(&a).copied().unwrap_or(0)
                != right.scores.get(&b).copied().unwrap_or(0)
            {
                return false;
            }
        }
        if self.these.len() != rhs.these.len() {
            return false;
        }
        for i in 0..self.these.len() {
            if self.these[i].0 != rhs.these[i].0 {
                return false;
            }
        }
        true
    }
    fn is_better(
        &self,
        rhs: &Self,
        state: &Scores,
        mask: &BTreeMap<AtomIndex, u32>,
        atoms: &CipAtomSources<'_>,
    ) -> bool {
        // CoordGen✔️✔️: bool CIPAtom::isBetter(CIPAtom& rhs,
        // CoordGen✔️✔️:                        map<sketcherMinimizerAtom*, unsigned int>* m) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     /*
        // CoordGen✔️✔️:      Similar to the < operator, but in estabilishing priorities also considers
        // CoordGen✔️✔️:      scores stored in m
        // CoordGen✔️✔️:      */
        // CoordGen✔️✔️:     assert(allParents.size() == rhs.allParents.size());
        // CoordGen✔️✔️:     for (size_t i = 0; i < allParents.size(); i++) {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if ((*m)[allParents[i]] > (*m)[rhs.allParents[i]]) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if ((*m)[allParents[i]] < (*m)[rhs.allParents[i]]) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if (allParents[i]->atomicNumber > rhs.allParents[i]->atomicNumber) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (allParents[i]->atomicNumber < rhs.allParents[i]->atomicNumber) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         if ((*scores)[allParents[i]] < (*rhs.scores)[rhs.allParents[i]]) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if ((*scores)[allParents[i]] > (*rhs.scores)[rhs.allParents[i]]) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         vector<int> meds = (*medals)[allParents[i]];
        // CoordGen✔️✔️:         vector<int> meds2 = (*rhs.medals)[rhs.allParents[i]];
        // CoordGen✔️✔️:         size_t s = (meds.size() < meds2.size()) ? meds.size() : meds2.size();
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:         for (size_t mm = 0; mm < s; mm++) {
        // CoordGen✔️✔️:             if (meds[mm] > meds2[mm]) {
        // CoordGen✔️✔️:                 return true;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (meds[mm] < meds2[mm]) {
        // CoordGen✔️✔️:                 return false;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (meds.size() > meds2.size()) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (meds2.size() > meds.size()) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     size_t siz = theseAtoms.size();
        // CoordGen✔️✔️:     if (rhs.theseAtoms.size() < siz) {
        // CoordGen✔️✔️:         siz = rhs.theseAtoms.size();
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (size_t i = 0; i < siz; i++) {
        // CoordGen✔️✔️:         if (theseAtoms[i].first > rhs.theseAtoms[i].first) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (theseAtoms[i].first < rhs.theseAtoms[i].first) {
        // CoordGen✔️✔️:             return false;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (theseAtoms.size() > rhs.theseAtoms.size()) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (theseAtoms.size() < rhs.theseAtoms.size()) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior: friends-mask priority precedes each parent's atomic number,
        // score and medals, exactly as source. Cost: same linear/map scans;
        // immutable medal rows avoid source temporary vector copies.
        assert_eq!(self.parents.len(), rhs.parents.len());
        for i in 0..self.parents.len() {
            let a = self.parents[i];
            let b = rhs.parents[i];
            let ma = *mask.get(&a).unwrap_or(&0);
            let mb = *mask.get(&b).unwrap_or(&0);
            if ma > mb {
                return true;
            }
            if ma < mb {
                return false;
            }
            if atoms[a.0].atomic_number > atoms[b.0].atomic_number {
                return true;
            }
            if atoms[a.0].atomic_number < atoms[b.0].atomic_number {
                return false;
            }
            let s1 = *state.scores.get(&a).unwrap_or(&0);
            let s2 = *state.scores.get(&b).unwrap_or(&0);
            if s1 < s2 {
                return true;
            }
            if s1 > s2 {
                return false;
            }
            let m1 = state.medals.get(&a).map(Vec::as_slice).unwrap_or(&[]);
            let m2 = state.medals.get(&b).map(Vec::as_slice).unwrap_or(&[]);
            for i in 0..m1.len().min(m2.len()) {
                if m1[i] > m2[i] {
                    return true;
                }
                if m1[i] < m2[i] {
                    return false;
                }
            }
            if m1.len() > m2.len() {
                return true;
            }
            if m2.len() > m1.len() {
                return false;
            }
        }
        for i in 0..self.these.len().min(rhs.these.len()) {
            if self.these[i].0 > rhs.these[i].0 {
                return true;
            }
            if self.these[i].0 < rhs.these[i].0 {
                return false;
            }
        }
        self.these.len() > rhs.these.len()
    }
}

fn ordering(a: &Entry, b: &Entry, state: &Scores, atoms: &CipAtomSources<'_>) -> Ordering {
    if a.less(b, state, state, atoms) {
        Ordering::Less
    } else if b.less(a, state, state, atoms) {
        Ordering::Greater
    } else {
        Ordering::Equal
    }
}

fn assign_medals(v: &[Entry], state: &mut Scores, atoms: &CipAtomSources<'_>) {
    // CoordGen✔️✔️: void sketcherMinimizerAtom::assignMedals(vector<CIPAtom>& v)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (v.empty()) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, vector<int>>* medals = v[0].medals;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<bool> isEqualToPrevious(v.size());
    // CoordGen✔️✔️:     for (unsigned int i = 1; i < v.size();
    // CoordGen✔️✔️:          i++) { // need to be done before assigning the medals because they are
    // CoordGen✔️✔️:                 // considered in the == operator
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         isEqualToPrevious[i] = (v[i] == v[i - 1]);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     unsigned int medalLvl = 0;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < v.size(); i++) {
    // CoordGen✔️✔️:         if (i > 0) {
    // CoordGen✔️✔️:             if (isEqualToPrevious[i]) {
    // CoordGen✔️✔️:                 assert(medalLvl > 0);
    // CoordGen✔️✔️:                 medalLvl--;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (auto allParent : v[i].allParents) {
    // CoordGen✔️✔️:             vector<int> medalsV = (*medals)[allParent];
    // CoordGen✔️✔️:             while (medalsV.size() < medalLvl) {
    // CoordGen✔️✔️:                 medalsV.push_back(0);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (medalsV.size() > medalLvl) {
    // CoordGen✔️✔️:                 medalsV[medalLvl] = medalsV[medalLvl] + 1;
    // CoordGen✔️✔️:             } else {
    // CoordGen✔️✔️:                 medalsV.push_back(1);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             (*medals)[allParent] = medalsV;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         medalLvl++;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior: equality snapshot precedes all medal writes, then source parent
    // order accumulates repeated parents. Cost: O(entries*parents*log visited),
    // same equality buffer; mutate the selected owned row without extra copies.
    if v.is_empty() {
        return;
    }
    let mut equal = vec![false; v.len()];
    for i in 1..v.len() {
        equal[i] = v[i].equal(&v[i - 1], state, state, atoms);
    }
    let mut level = 0_usize;
    for i in 0..v.len() {
        if i > 0 && equal[i] {
            assert!(level > 0);
            level -= 1;
        }
        for &parent in &v[i].parents {
            let medals = state.medals.entry(parent).or_default();
            while medals.len() < level {
                medals.push(0);
            }
            if medals.len() > level {
                medals[level] += 1;
            } else {
                medals.push(1);
            }
        }
        level += 1;
    }
}

fn finalize_scores(v: &[Entry], state: &mut Scores, atoms: &CipAtomSources<'_>) {
    // CoordGen✔️✔️: void sketcherMinimizerAtom::finalizeScores(vector<CIPAtom>& v)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (v.empty()) {
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     vector<bool> isEqualToPrevious(v.size());
    // CoordGen✔️✔️:     for (unsigned int i = 1; i < v.size();
    // CoordGen✔️✔️:          i++) { // need to be done before assigning the scores because they are
    // CoordGen✔️✔️:                 // considered in the == operator
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         isEqualToPrevious[i] = (v[i] == v[i - 1]);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, vector<int>>* medals = v[0].medals;
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, int>* scores = v[0].scores;
    // CoordGen✔️✔️:     scores->clear();
    // CoordGen✔️✔️:     int score = 1;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < v.size(); i++) {
    // CoordGen✔️✔️:         if (i > 0) {
    // CoordGen✔️✔️:             if (isEqualToPrevious[i]) {
    // CoordGen✔️✔️:                 score--;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         /* write the score */
    // CoordGen✔️✔️:         for (auto allParent : v[i].allParents) {
    // CoordGen✔️✔️:             if ((*scores)[allParent] == 0) {
    // CoordGen✔️✔️:                 (*scores)[allParent] = score;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         score++;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     medals->clear();
    // CoordGen✔️✔️: }
    // Behavior: snapshot equality before clearing scores, first parent score
    // assignment and final medal clear. Cost: same equality buffer/map scans.
    if v.is_empty() {
        return;
    }
    let mut equal = vec![false; v.len()];
    for i in 1..v.len() {
        equal[i] = v[i].equal(&v[i - 1], state, state, atoms);
    }
    state.scores.clear();
    let mut score = 1;
    for i in 0..v.len() {
        if i > 0 && equal[i] {
            score -= 1;
        }
        for &parent in &v[i].parents {
            let s = state.scores.entry(parent).or_default();
            if *s == 0 {
                *s = score;
            }
        }
        score += 1;
    }
    state.medals.clear();
}

fn choose_first(v: &mut Vec<Entry>, state: &Scores, atoms: &CipAtomSources<'_>) {
    // CoordGen❗✔️: void sketcherMinimizerAtom::chooseFirstAndSortAccordingly(vector<CIPAtom>& V)
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     if (V.size() < 2) {
    // CoordGen❗✔️:         return;
    // CoordGen❗✔️:     }
    // CoordGen❗✔️:     vector<CIPAtom> copyV = V;
    // CoordGen❗✔️:     V.clear();
    // CoordGen❗✔️:     map<sketcherMinimizerAtom*, unsigned int> friendsMask;
    // CoordGen❗✔️:     while (!copyV.empty()) {
    // CoordGen❗✔️:         int bestI = 0;
    // CoordGen❗✔️:         for (unsigned int i = 1; i < copyV.size(); i++) {
    // CoordGen❗✔️:             if (copyV[i].isBetter(copyV[bestI], &friendsMask)) {
    // CoordGen❗✔️:                 bestI = i;
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:         CIPAtom newBest = copyV[bestI];
    // CoordGen❗✔️:         copyV.erase(copyV.begin() + bestI);
    // CoordGen❗✔️:         V.push_back(newBest);
    // CoordGen❗✔️:
    // CoordGen❗✔️:         for (auto allParent : newBest.allParents) {
    // CoordGen❗✔️:             friendsMask[allParent] |= (1 << copyV.size());
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️: }
    // Behavior: same first-best selection and mask update after erasure. Source
    // shifts with counts >=32 are C++ undefined; wrapping_shl models the pinned
    // x86 dynamic shift, pending independent instruction-level review.
    // Cost: preserve source clone/erase/selection map structure and O(n^2) scan.
    if v.len() < 2 {
        return;
    }
    let mut copy = v.clone();
    v.clear();
    let mut mask = BTreeMap::<AtomIndex, u32>::new();
    while !copy.is_empty() {
        let mut best = 0;
        for i in 1..copy.len() {
            if copy[i].is_better(&copy[best], state, &mask, atoms) {
                best = i;
            }
        }
        let entry = copy.remove(best);
        for &parent in &entry.parents {
            *mask.entry(parent).or_default() |= 1_u32.wrapping_shl(copy.len() as u32);
        }
        v.push(entry);
    }
}

fn expand(
    old: &[Entry],
    state: &mut Scores,
    atoms: &CipAtomSources<'_>,
    bonds: &[Bond],
) -> Vec<Entry> {
    // CoordGen❗✔️: vector<CIPAtom> sketcherMinimizerAtom::expandOneLevel(vector<CIPAtom>& oldV)
    // CoordGen❗✔️: {
    // CoordGen❗✔️:     // we need to keep the bound atoms together, one by one will not work.
    // CoordGen❗✔️:
    // CoordGen❗✔️:     map<sketcherMinimizerAtom*, bool> visitedThisRound;
    // CoordGen❗✔️:     vector<CIPAtom> newV;
    // CoordGen❗✔️:     for (auto& an : oldV) {
    // CoordGen❗✔️:         for (unsigned int aa = 0; aa < an.theseAtoms.size(); aa++) {
    // CoordGen❗✔️:             sketcherMinimizerAtom* a = an.theseAtoms[aa].second;
    // CoordGen❗✔️:             if (a == nullptr) {
    // CoordGen❗✔️:                 continue; // dummy atom
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:             //    if (visitedThisRound[a]) continue; // a is present twice
    // CoordGen❗✔️:             //    because closing a ring and has already been dealt with
    // CoordGen❗✔️:             visitedThisRound[a] = true;
    // CoordGen❗✔️:             map<sketcherMinimizerAtom*, int>* visited = an.visited;
    // CoordGen❗✔️:             map<sketcherMinimizerAtom*, vector<int>>* medals = an.medals;
    // CoordGen❗✔️:             map<sketcherMinimizerAtom*, int>* scores = an.scores;
    // CoordGen❗✔️:
    // CoordGen❗✔️:             vector<sketcherMinimizerAtom*> allParents = an.allParents;
    // CoordGen❗✔️:             allParents.push_back(a);
    // CoordGen❗✔️:             vector<pair<int, sketcherMinimizerAtom*>> theseAts;
    // CoordGen❗✔️:
    // CoordGen❗✔️:             for (unsigned int n = 0; n < a->bonds.size(); n++) {
    // CoordGen❗✔️:                 sketcherMinimizerAtom* neigh = a->neighbors[n];
    // CoordGen❗✔️:                 if (neigh != an.parent) { // if n is not the direct parent of a
    // CoordGen❗✔️:                     bool ghost =
    // CoordGen❗✔️:                         (neigh->atomicNumber == 1 ||
    // CoordGen❗✔️:                          ((*visited)[neigh] &&
    // CoordGen❗✔️:                           (*visited)[neigh] !=
    // CoordGen❗✔️:                               (*visited)[a] + 1) // closing a ring to an atom
    // CoordGen❗✔️:                                                  // already visited in a
    // CoordGen❗✔️:                                                  // previous cycle
    // CoordGen❗✔️:                         );
    // CoordGen❗✔️:                     theseAts.emplace_back(
    // CoordGen❗✔️:                         neigh->atomicNumber,
    // CoordGen❗✔️:                         ghost ? ((sketcherMinimizerAtom*) nullptr)
    // CoordGen❗✔️:                               : neigh); // put a ghost for hydrogens and atoms
    // CoordGen❗✔️:                                         // closing a ring
    // CoordGen❗✔️:                     if (!ghost) {
    // CoordGen❗✔️:                         (*visited)[neigh] = (*visited)[a] + 1;
    // CoordGen❗✔️:                     }
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:                 if (a->bonds[n]->bondOrder == 2) { // put ghosts for multiple
    // CoordGen❗✔️:                                                    // order bonds, even to the
    // CoordGen❗✔️:                                                    // parent
    // CoordGen❗✔️:                     theseAts.emplace_back(neigh->atomicNumber,
    // CoordGen❗✔️:                                           (sketcherMinimizerAtom*) nullptr);
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:
    // CoordGen❗✔️:                 else if (a->bonds[n]->bondOrder == 3) {
    // CoordGen❗✔️:                     theseAts.emplace_back(neigh->atomicNumber,
    // CoordGen❗✔️:                                           (sketcherMinimizerAtom*) nullptr);
    // CoordGen❗✔️:                     theseAts.emplace_back(neigh->atomicNumber,
    // CoordGen❗✔️:                                           (sketcherMinimizerAtom*) nullptr);
    // CoordGen❗✔️:                 }
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:
    // CoordGen❗✔️:             for (int counter = 0; counter < a->_implicitHs;
    // CoordGen❗✔️:                  counter++) { // put ghosts for implicit Hs
    // CoordGen❗✔️:                 theseAts.emplace_back(1, (sketcherMinimizerAtom*) nullptr);
    // CoordGen❗✔️:             }
    // CoordGen❗✔️:             stable_sort(theseAts.begin(), theseAts.end());
    // CoordGen❗✔️:             reverse(theseAts.begin(), theseAts.end());
    // CoordGen❗✔️:             newV.emplace_back(theseAts, a, allParents, scores, medals, visited);
    // CoordGen❗✔️:         }
    // CoordGen❗✔️:     }
    // CoordGen❗✔️:     return newV;
    // CoordGen❗✔️: }
    // Behavior: source grouped expansion, visited levels, multiple-bond/H
    // ghosts, stable pair sort then reverse. Same-number ties compare actual
    // resolved Atom addresses; null ghost stays0. Cost: same expansion
    // vectors and logarithmic visited lookups; unused visitedThisRound omitted.
    let mut new = Vec::new();
    for entry in old {
        for &(_, a) in &entry.these {
            let Some(a) = a else {
                continue;
            };
            let mut parents = entry.parents.clone();
            parents.push(a);
            let mut these = Vec::new();
            for n in 0..atoms[a.0].bonds.len() {
                let neighbor = atoms[a.0].neighbors[n];
                if neighbor != entry.parent {
                    let vn = state.visited.get(&neighbor).copied().unwrap_or(0);
                    let va = state.visited.get(&a).copied().unwrap_or(0);
                    let ghost = atoms[neighbor.0].atomic_number == 1 || (vn != 0 && vn != va + 1);
                    these.push((
                        atoms[neighbor.0].atomic_number,
                        if ghost { None } else { Some(neighbor) },
                    ));
                    if !ghost {
                        state.visited.insert(neighbor, va + 1);
                    }
                }
                match bonds[atoms[a.0].bonds[n].0].order {
                    2 => these.push((atoms[neighbor.0].atomic_number, None)),
                    3 => {
                        these.push((atoms[neighbor.0].atomic_number, None));
                        these.push((atoms[neighbor.0].atomic_number, None));
                    }
                    _ => {}
                }
            }
            for _ in 0..atoms[a.0].implicit_hs {
                these.push((1, None));
            }
            these.sort_by_key(|&(number, atom)| (number, atom.map_or(0, |a| atoms.address(a))));
            these.reverse();
            new.push(Entry::new(these, a, parents));
        }
    }
    new
}

pub(super) fn priority(
    a: AtomIndex,
    b: AtomIndex,
    center: AtomIndex,
    atoms: &[Box<Atom>],
    bonds: &[Bond],
    rings: &RingArena,
) -> Option<AtomIndex> {
    priority_with_sources(a, b, center, &CipAtomSources::Graph(atoms), bonds, rings)
}

fn priority_with_sources(
    a: AtomIndex,
    b: AtomIndex,
    center: AtomIndex,
    atoms: &CipAtomSources<'_>,
    bonds: &[Bond],
    rings: &RingArena,
) -> Option<AtomIndex> {
    // CoordGen✔️✔️: sketcherMinimizerAtom*
    // CoordGen✔️✔️: sketcherMinimizerAtom::CIPPriority(sketcherMinimizerAtom* at1,
    // CoordGen✔️✔️:                                    sketcherMinimizerAtom* at2,
    // CoordGen✔️✔️:                                    sketcherMinimizerAtom* center)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     assert(center->molecule);
    // CoordGen✔️✔️:     assert(at1->molecule == center->molecule);
    // CoordGen✔️✔️:     assert(at2->molecule == center->molecule);
    // CoordGen✔️✔️:     assert(!center->molecule->_atoms.empty());
    // CoordGen✔️✔️:     assert(at1);
    // CoordGen✔️✔️:     assert(at2);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (at1->atomicNumber > at2->atomicNumber) {
    // CoordGen✔️✔️:         return at1;
    // CoordGen✔️✔️:     } else if (at2->atomicNumber > at1->atomicNumber) {
    // CoordGen✔️✔️:         return at2;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (center->_hasRingChirality && !center->m_ignoreRingChirality) {
    // CoordGen✔️✔️:         if (sketcherMinimizer::sameRing(center, at1, at2)) {
    // CoordGen✔️✔️:             if (at1->_generalUseN > at2->_generalUseN) {
    // CoordGen✔️✔️:                 return at1;
    // CoordGen✔️✔️:             } else {
    // CoordGen✔️✔️:                 return at2;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<CIPAtom> AN1, AN2;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, int> score1,
    // CoordGen✔️✔️:         score2; // used to keep track if a parent atom has been found to have
    // CoordGen✔️✔️:                 // priority over another
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, vector<int>> medals1,
    // CoordGen✔️✔️:         medals2; // marks if an atom is a parent of the atoms being evaluated in
    // CoordGen✔️✔️:                  // the current iteration
    // CoordGen✔️✔️:     map<sketcherMinimizerAtom*, int> visited1,
    // CoordGen✔️✔️:         visited2; // marks at which iteration this atom was evaluated
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     visited1[center] = 1;
    // CoordGen✔️✔️:     visited2[center] = 1;
    // CoordGen✔️✔️:     visited1[at1] = 2;
    // CoordGen✔️✔️:     visited2[at2] = 2;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<pair<int, sketcherMinimizerAtom*>> v1, v2;
    // CoordGen✔️✔️:     v1.emplace_back(at1->atomicNumber, at1);
    // CoordGen✔️✔️:     v2.emplace_back(at2->atomicNumber, at2);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> parents1, parents2;
    // CoordGen✔️✔️:     parents1.push_back(center);
    // CoordGen✔️✔️:     parents1.push_back(at1);
    // CoordGen✔️✔️:     parents2.push_back(center);
    // CoordGen✔️✔️:     parents2.push_back(at2);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     AN1.emplace_back(v1, center, parents1, &score1, &medals1, &visited1);
    // CoordGen✔️✔️:     AN2.emplace_back(v2, center, parents2, &score2, &medals2, &visited2);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     while (!AN1.empty() || !AN2.empty()) {
    // CoordGen✔️✔️:         stable_sort(AN1.begin(), AN1.end());
    // CoordGen✔️✔️:         stable_sort(AN2.begin(), AN2.end());
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         sketcherMinimizerAtom::assignMedals(AN1);
    // CoordGen✔️✔️:         sketcherMinimizerAtom::assignMedals(AN2);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         sketcherMinimizerAtom::chooseFirstAndSortAccordingly(AN1);
    // CoordGen✔️✔️:         sketcherMinimizerAtom::chooseFirstAndSortAccordingly(AN2);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         sketcherMinimizerAtom::finalizeScores(AN1);
    // CoordGen✔️✔️:         sketcherMinimizerAtom::finalizeScores(AN2);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         size_t nn = AN1.size();
    // CoordGen✔️✔️:         if (AN2.size() < nn) {
    // CoordGen✔️✔️:             nn = AN2.size();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (size_t i = 0; i < nn; ++i) {
    // CoordGen✔️✔️:             if (AN1[i] < AN2[i]) {
    // CoordGen✔️✔️:                 return at1;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:             if (AN2[i] < AN1[i]) {
    // CoordGen✔️✔️:                 return at2;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         if (AN1.size() > AN2.size()) {
    // CoordGen✔️✔️:             return at1;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (AN2.size() > AN1.size()) {
    // CoordGen✔️✔️:             return at2;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         AN1 = sketcherMinimizerAtom::expandOneLevel(AN1);
    // CoordGen✔️✔️:         AN2 = sketcherMinimizerAtom::expandOneLevel(AN2);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return nullptr;
    // CoordGen✔️✔️: }
    // Behavior: source grouped CIP traversal/medals/masks, without CK CIP.
    // Cost: same two map states and entry layers, sorts and source comparisons.
    assert!(atoms[center.0].component.is_some());
    assert_eq!(atoms[a.0].component, atoms[center.0].component);
    assert_eq!(atoms[b.0].component, atoms[center.0].component);
    if atoms[a.0].atomic_number > atoms[b.0].atomic_number {
        return Some(a);
    }
    if atoms[b.0].atomic_number > atoms[a.0].atomic_number {
        return Some(b);
    }
    if atoms[center.0].has_ring_chirality && !atoms[center.0].ignore_ring_chirality {
        // Source automatic H/LP has no rings, so sameRing with either local
        // is false. For two real atoms retain the actual graph ring helper.
        if a.0 < atoms.graph().len()
            && b.0 < atoms.graph().len()
            && same_ring_three(center, a, b, atoms.graph(), rings).is_some()
        {
            return Some(if atoms[a.0].general_n > atoms[b.0].general_n {
                a
            } else {
                b
            });
        }
    }
    let mut left = Scores::default();
    let mut right = Scores::default();
    left.visited.insert(center, 1);
    right.visited.insert(center, 1);
    left.visited.insert(a, 2);
    right.visited.insert(b, 2);
    let mut v1 = vec![Entry::new(
        vec![(atoms[a.0].atomic_number, Some(a))],
        center,
        vec![center, a],
    )];
    let mut v2 = vec![Entry::new(
        vec![(atoms[b.0].atomic_number, Some(b))],
        center,
        vec![center, b],
    )];
    while !v1.is_empty() || !v2.is_empty() {
        v1.sort_by(|a, b| ordering(a, b, &left, atoms));
        v2.sort_by(|a, b| ordering(a, b, &right, atoms));
        assign_medals(&v1, &mut left, atoms);
        assign_medals(&v2, &mut right, atoms);
        choose_first(&mut v1, &left, atoms);
        choose_first(&mut v2, &right, atoms);
        finalize_scores(&v1, &mut left, atoms);
        finalize_scores(&v2, &mut right, atoms);
        for i in 0..v1.len().min(v2.len()) {
            if v1[i].less(&v2[i], &left, &right, atoms) {
                return Some(a);
            }
            if v2[i].less(&v1[i], &right, &left, atoms) {
                return Some(b);
            }
        }
        if v1.len() > v2.len() {
            return Some(a);
        }
        if v2.len() > v1.len() {
            return Some(b);
        }
        v1 = expand(&v1, &mut left, atoms, bonds);
        v2 = expand(&v2, &mut right, atoms, bonds);
    }
    None
}

#[derive(Debug, Clone, Copy)]
pub(super) struct AtomPriority {
    pub atom: AtomIndex,
    pub priority: u32,
}
pub(super) fn set_priorities(
    priorities: &mut [AtomPriority],
    center: AtomIndex,
    atoms: &[Box<Atom>],
    locals: &[Atom; 2],
    bonds: &[Bond],
    rings: &RingArena,
) -> bool {
    // CoordGen✔️✔️: bool sketcherMinimizerAtom::setCIPPriorities(
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtomPriority>& atomPriorities,
    // CoordGen✔️✔️:     sketcherMinimizerAtom* center)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (auto& atomPrioritie : atomPriorities) {
    // CoordGen✔️✔️:         atomPrioritie.priority = 3;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (atomPriorities.size() != 4) {
    // CoordGen✔️✔️:         //    cerr << "coordgen: stereo error. (wrong number of atom priorities:
    // CoordGen✔️✔️:         //    "<< atomPriorities.size () << ")"<<endl; // commented for
    // CoordGen✔️✔️:         //    Ev:134037
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < atomPriorities.size() - 1; i++) {
    // CoordGen✔️✔️:         for (unsigned int j = i + 1; j < atomPriorities.size(); j++) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             sketcherMinimizerAtom* res =
    // CoordGen✔️✔️:                 CIPPriority(atomPriorities[i].a, atomPriorities[j].a, center);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             if (res == atomPriorities[i].a) {
    // CoordGen✔️✔️:                 atomPriorities[i].priority--;
    // CoordGen✔️✔️:             } else if (res == atomPriorities[j].a) {
    // CoordGen✔️✔️:                 atomPriorities[j].priority--;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     vector<bool> found(4, false);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (auto& atomPrioritie : atomPriorities) {
    // CoordGen✔️✔️:         if (found[atomPrioritie.priority]) {
    // CoordGen✔️✔️:             return false; // two atoms have the same priority
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         found[atomPrioritie.priority] = true;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return true;
    // Behavior: source initial priorities, unordered pair order and duplicate
    // detection. Cost: fixed-size pair scan and four-element seen buffer.
    let sources = CipAtomSources::Stereo {
        graph: atoms,
        locals,
    };
    for p in priorities.iter_mut() {
        p.priority = 3;
    }
    if priorities.len() != 4 {
        return false;
    }
    for i in 0..priorities.len() - 1 {
        for j in i + 1..priorities.len() {
            let result = priority_with_sources(
                priorities[i].atom,
                priorities[j].atom,
                center,
                &sources,
                bonds,
                rings,
            );
            if result == Some(priorities[i].atom) {
                priorities[i].priority -= 1;
            } else if result == Some(priorities[j].atom) {
                priorities[j].priority -= 1;
            }
        }
    }
    let mut found = [false; 4];
    for p in priorities {
        if found[p.priority as usize] {
            return false;
        }
        found[p.priority as usize] = true;
    }
    true
}

#[cfg(test)]
mod tests {
    #[test]
    fn real_address_expansion_and_stack_stereo_sources_keep_null_ghosts_distinct() {
        let mut g = Graph::default();
        g.atoms = (0..4).map(|_| Box::new(Atom::default())).collect();
        g.atoms
            .sort_by_key(|a| std::cmp::Reverse(a.as_ref() as *const Atom as usize));
        let c = g.add_component();
        for i in 0..4 {
            g.atoms[i].component = Some(c);
            g.components[c.0].atoms.push(AtomIndex(i));
        }
        for i in 1..4 {
            g.add_bond(c, AtomIndex(0), AtomIndex(i));
        }
        g.update_component(c);
        g.atoms[0].implicit_hs = 1;
        let mut state = Scores::default();
        state.visited.insert(AtomIndex(0), 1);
        let expanded = expand(
            &[Entry::new(
                vec![(6, Some(AtomIndex(0)))],
                AtomIndex(0),
                vec![AtomIndex(0)],
            )],
            &mut state,
            &CipAtomSources::Graph(&g.atoms),
            &g.bonds,
        );
        assert_eq!(
            expanded[0].these,
            vec![
                (6, Some(AtomIndex(1))),
                (6, Some(AtomIndex(2))),
                (6, Some(AtomIndex(3))),
                (1, None)
            ]
        );
        let mut locals = [Atom::default(), Atom::default()];
        locals[0].atomic_number = 1;
        locals[1].atomic_number = 0;
        for atom in &mut locals {
            atom.component = Some(c);
        }
        g.atoms[1].atomic_number = 1;
        g.atoms[1].implicit_hs = 0;
        let sources = CipAtomSources::Stereo {
            graph: &g.atoms,
            locals: &locals,
        };
        let hydrogen = AtomIndex(g.atoms.len());
        let lone_pair = AtomIndex(g.atoms.len() + 1);
        assert_eq!(
            sources.address(hydrogen),
            &locals[0] as *const Atom as usize
        );
        assert_eq!(
            sources.address(lone_pair),
            &locals[1] as *const Atom as usize
        );
        assert_eq!(
            priority_with_sources(
                AtomIndex(1),
                hydrogen,
                AtomIndex(0),
                &sources,
                &g.bonds,
                &g.rings
            ),
            None
        );
        assert_eq!(
            priority_with_sources(
                hydrogen,
                lone_pair,
                AtomIndex(0),
                &sources,
                &g.bonds,
                &g.rings
            ),
            Some(hydrogen)
        );
        assert_eq!(g.atoms.len(), 4);
    }
    use super::super::graph::Graph;
    use super::*;

    #[test]
    fn source_grouped_cip_compares_multiple_bond_ghosts_and_ties() {
        let mut g = Graph::default();
        let c = g.add_component();
        let center = g.add_atom(c);
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        g.add_bond(c, center, a);
        g.add_bond(c, center, b);
        g.update_component(c);
        assert_eq!(priority(a, b, center, &g.atoms, &g.bonds, &g.rings), None);
        let oxygen = g.add_atom(c);
        g.atoms[oxygen.0].atomic_number = 8;
        let nitrogen = g.add_atom(c);
        g.atoms[nitrogen.0].atomic_number = 7;
        let ao = g.add_bond(c, a, oxygen);
        g.bonds[ao.0].order = 2;
        let bn = g.add_bond(c, b, nitrogen);
        g.bonds[bn.0].order = 3;
        for atom in &mut g.atoms {
            atom.implicit_hs = -1;
        }
        g.update_component(c);
        assert_eq!(
            priority(a, b, center, &g.atoms, &g.bonds, &g.rings),
            Some(a)
        );
        assert_eq!(
            priority(b, a, center, &g.atoms, &g.bonds, &g.rings),
            Some(a)
        );
        let mut state = Scores::default();
        state.visited.insert(center, 1);
        state.visited.insert(a, 2);
        let expanded = expand(
            &[Entry::new(vec![(6, Some(a))], center, vec![center, a])],
            &mut state,
            &CipAtomSources::Graph(&g.atoms),
            &g.bonds,
        );
        assert_eq!(expanded.len(), 1);
        assert_eq!(
            expanded[0].these,
            vec![(8, Some(oxygen)), (8, None), (1, None)]
        );
    }

    #[test]
    fn source_medal_and_score_snapshots_keep_equal_entries_tied() {
        let mut g = Graph::default();
        let c = g.add_component();
        let center = g.add_atom(c);
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        let entries = vec![
            Entry::new(vec![(6, Some(a))], center, vec![center, a]),
            Entry::new(vec![(6, Some(b))], center, vec![center, b]),
        ];
        let mut state = Scores::default();
        assign_medals(&entries, &mut state, &CipAtomSources::Graph(&g.atoms));
        assert_eq!(state.medals[&center], vec![2]);
        assert_eq!(state.medals[&a], vec![1]);
        assert_eq!(state.medals[&b], vec![1]);
        finalize_scores(&entries, &mut state, &CipAtomSources::Graph(&g.atoms));
        assert_eq!(state.scores[&center], 1);
        assert_eq!(state.scores[&a], 1);
        assert_eq!(state.scores[&b], 1);
        assert!(state.medals.is_empty());
        let mut mask = BTreeMap::new();
        mask.insert(b, 2);
        assert!(entries[1].is_better(&entries[0], &state, &mask, &CipAtomSources::Graph(&g.atoms)));
    }
}
