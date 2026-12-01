//! Source bond stereo and fragment classification.
use super::atom::{mirror_coordinates, share_a_ring, submolecule};
use super::cip;
use super::graph::{AtomIndex, BondIndex, BondStereo, Graph};
use super::maths::same_side;

impl Graph {
    pub fn start_cip_first_neighbor(&self, b: BondIndex) -> Option<AtomIndex> {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️: sketcherMinimizerAtom* sketcherMinimizerBond::startAtomCIPFirstNeighbor() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (bondOrder != 2) {
        // CoordGen✔️✔️:         return nullptr;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     sketcherMinimizerAtom* a = startAtom;
        // CoordGen✔️✔️:     if (a->neighbors.size() == 2) {
        // CoordGen✔️✔️:         if (a->neighbors[0] == endAtom) {
        // CoordGen✔️✔️:             return a->neighbors[1];
        // CoordGen✔️✔️:         } else {
        // CoordGen✔️✔️:             return a->neighbors[0];
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     } else if (a->neighbors.size() == 3) {
        // CoordGen✔️✔️:         std::vector<sketcherMinimizerAtom*> ats;
        // CoordGen✔️✔️:         for (sketcherMinimizerAtom* n : a->neighbors) {
        // CoordGen✔️✔️:             if (n != endAtom) {
        // CoordGen✔️✔️:                 ats.push_back(n);
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (ats.size() == 2) {
        // CoordGen✔️✔️:             return sketcherMinimizerAtom::CIPPriority(ats[0], ats[1],
        // CoordGen✔️✔️:                                                       startAtom);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         return nullptr;
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         return nullptr;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: exact source degree cases/filter order and local CIP call.
        // Cost: same bounded-neighbor buffer; helper adds no graph copy.
        self.cip_first_neighbor(b, true)
    }
    pub fn end_cip_first_neighbor(&self, b: BondIndex) -> Option<AtomIndex> {
        // CoordGen✔️✔️:
        // CoordGen✔️✔️: sketcherMinimizerAtom* sketcherMinimizerBond::endAtomCIPFirstNeighbor() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (bondOrder != 2) {
        // CoordGen✔️✔️:         return nullptr;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     sketcherMinimizerAtom* a = endAtom;
        // CoordGen✔️✔️:     if (a->neighbors.size() == 2) {
        // CoordGen✔️✔️:         if (a->neighbors[0] == startAtom) {
        // CoordGen✔️✔️:             return a->neighbors[1];
        // CoordGen✔️✔️:         } else {
        // CoordGen✔️✔️:             return a->neighbors[0];
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     } else if (a->neighbors.size() == 3) {
        // CoordGen✔️✔️:         std::vector<sketcherMinimizerAtom*> ats;
        // CoordGen✔️✔️:         for (sketcherMinimizerAtom* n : a->neighbors) {
        // CoordGen✔️✔️:             if (n != startAtom) {
        // CoordGen✔️✔️:                 ats.push_back(n);
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         if (ats.size() == 2) {
        // CoordGen✔️✔️:             return sketcherMinimizerAtom::CIPPriority(ats[0], ats[1], endAtom);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:         return nullptr;
        // CoordGen✔️✔️:     } else {
        // CoordGen✔️✔️:         return nullptr;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior/cost: same source rule with endpoint roles reversed.
        self.cip_first_neighbor(b, false)
    }
    fn cip_first_neighbor(&self, b: BondIndex, start: bool) -> Option<AtomIndex> {
        let bond = &self.bonds[b.0];
        if bond.order != 2 {
            return None;
        }
        let (a, other) = if start {
            (bond.start, bond.end)
        } else {
            (bond.end, bond.start)
        };
        let neighbors = &self.atoms[a.0].neighbors;
        if neighbors.len() == 2 {
            Some(if neighbors[0] == other {
                neighbors[1]
            } else {
                neighbors[0]
            })
        } else if neighbors.len() == 3 {
            let mut ats = Vec::new();
            for &n in neighbors {
                if n != other {
                    ats.push(n);
                }
            }
            if ats.len() == 2 {
                cip::priority(ats[0], ats[1], a, &self.atoms, &self.bonds, &self.rings)
            } else {
                None
            }
        } else {
            None
        }
    }
    pub fn set_absolute_stereo_from_stereo_info(&mut self, b: BondIndex) {
        // CoordGen✔️✔️: void sketcherMinimizerBond::setAbsoluteStereoFromStereoInfo()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (isStereo() && m_stereo.atom1 != nullptr && m_stereo.atom2 != nullptr) {
        // CoordGen✔️✔️:         auto firstCIPNeighborStart = startAtomCIPFirstNeighbor();
        // CoordGen✔️✔️:         auto firstCIPNeighborEnd = endAtomCIPFirstNeighbor();
        // CoordGen✔️✔️:         if (firstCIPNeighborStart != nullptr && firstCIPNeighborEnd) {
        // CoordGen✔️✔️:             bool invert = false;
        // CoordGen✔️✔️:             if (m_stereo.atom1 != firstCIPNeighborStart &&
        // CoordGen✔️✔️:                 m_stereo.atom1 != firstCIPNeighborEnd) {
        // CoordGen✔️✔️:                 invert = !invert;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             if (m_stereo.atom2 != firstCIPNeighborStart &&
        // CoordGen✔️✔️:                 m_stereo.atom2 != firstCIPNeighborEnd) {
        // CoordGen✔️✔️:                 invert = !invert;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             bool settingIsZ =
        // CoordGen✔️✔️:                 (m_stereo.stereo == sketcherMinimizerBondStereoInfo::cis);
        // CoordGen✔️✔️:             if (invert) {
        // CoordGen✔️✔️:                 settingIsZ = !settingIsZ;
        // CoordGen✔️✔️:             }
        // CoordGen✔️✔️:             isZ = settingIsZ;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (m_stereo.stereo == sketcherMinimizerBondStereoInfo::unspecified) {
        // CoordGen✔️✔️:         m_ignoreZE = true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source isStereo before unspecified-ignore write, with same
        // membership/inversion order. Cost: same two CIP lookups, fixed state.
        let stereo = self.bonds[b.0].stereo;
        if self.is_stereo(b) && stereo.atom1.is_some() && stereo.atom2.is_some() {
            let start = self.start_cip_first_neighbor(b);
            let end = self.end_cip_first_neighbor(b);
            if start.is_some() && end.is_some() {
                let mut invert = false;
                if stereo.atom1 != start && stereo.atom1 != end {
                    invert = !invert;
                }
                if stereo.atom2 != start && stereo.atom2 != end {
                    invert = !invert;
                }
                let mut is_z = stereo.stereo == BondStereo::Cis;
                if invert {
                    is_z = !is_z;
                }
                self.bonds[b.0].is_z = is_z;
            }
        }
        if stereo.stereo == BondStereo::Unspecified {
            self.bonds[b.0].ignore_ze = true;
        }
    }
    pub fn check_stereochemistry(&self, b: BondIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerBond::checkStereoChemistry() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (!isStereo()) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (isInSmallRing()) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     sketcherMinimizerAtom* firstCIPNeighborStart = startAtomCIPFirstNeighbor();
        // CoordGen✔️✔️:     if (firstCIPNeighborStart == nullptr) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     sketcherMinimizerAtom* firstCIPNeighborEnd = endAtomCIPFirstNeighbor();
        // CoordGen✔️✔️:     if (firstCIPNeighborEnd == nullptr) {
        // CoordGen✔️✔️:         return true;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return (sketcherMinimizerMaths::sameSide(
        // CoordGen✔️✔️:                 firstCIPNeighborStart->getCoordinates(),
        // CoordGen✔️✔️:                 firstCIPNeighborEnd->getCoordinates(),
        // CoordGen✔️✔️:                 getStartAtom()->getCoordinates(),
        // CoordGen✔️✔️:                 getEndAtom()->getCoordinates()) == isZ);
        // CoordGen✔️✔️: }
        // Behavior: source early returns and strict semiplane check; same CIP
        // neighbor queries and no coordinate corrections. Cost: same scans.
        if !self.is_stereo(b) {
            return true;
        }
        if self.is_in_small_ring(b) {
            return true;
        }
        let Some(start) = self.start_cip_first_neighbor(b) else {
            return true;
        };
        let Some(end) = self.end_cip_first_neighbor(b) else {
            return true;
        };
        let bond = &self.bonds[b.0];
        same_side(
            self.atoms[start.0].coordinates,
            self.atoms[end.0].coordinates,
            self.atoms[bond.start.0].coordinates,
            self.atoms[bond.end.0].coordinates,
        ) == bond.is_z
    }
    pub fn is_in_small_ring(&self, b: BondIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerBond::isInSmallRing() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto ring : rings) {
        // CoordGen✔️✔️:         if (!ring->isMacrocycle()) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior/cost: same source ring-order linear early-return scan.
        for &r in &self.bonds[b.0].rings {
            if !self.rings[r].is_macrocycle() {
                return true;
            }
        }
        false
    }
    pub fn is_in_macrocycle(&self, b: BondIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerBond::isInMacrocycle() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     for (auto ring : rings) {
        // CoordGen✔️✔️:         if (ring->isMacrocycle()) {
        // CoordGen✔️✔️:             return true;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return false;
        // CoordGen✔️✔️: }
        // Behavior/cost: same source ring-order linear early-return scan.
        for &r in &self.bonds[b.0].rings {
            if self.rings[r].is_macrocycle() {
                return true;
            }
        }
        false
    }
    pub fn is_terminal(&self, b: BondIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerBond::isTerminal() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     return (getStartAtom()->getBonds().size() == 1 ||
        // CoordGen✔️✔️:             getEndAtom()->getBonds().size() == 1);
        // CoordGen✔️✔️: }
        // Behavior/cost: source endpoint degree checks, constant work.
        let b = &self.bonds[b.0];
        self.atoms[b.start.0].bonds.len() == 1 || self.atoms[b.end.0].bonds.len() == 1
    }
    pub fn is_inter_fragment(&self, b: BondIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerBond::isInterFragment() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (getStartAtom()->getBonds().size() == 1) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (getEndAtom()->getBonds().size() == 1) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (sketcherMinimizerAtom::shareARing(getStartAtom(), getEndAtom())) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (isStereo()) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return true;
        // CoordGen✔️✔️: }
        // Behavior: source degree/ring/stereo criteria, with no added bond-
        // order rule despite the upstream comment. Cost: same ring scan.
        let bond = &self.bonds[b.0];
        if self.atoms[bond.start.0].bonds.len() == 1 {
            return false;
        }
        if self.atoms[bond.end.0].bonds.len() == 1 {
            return false;
        }
        if share_a_ring(bond.start, bond.end, &self.atoms, &self.rings).is_some() {
            return false;
        }
        if self.is_stereo(b) {
            return false;
        }
        true
    }
    pub fn marked_as_cis(&self, b: BondIndex, a1: AtomIndex, a2: AtomIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerBond::markedAsCis(sketcherMinimizerAtom* atom1,
        // CoordGen✔️✔️:                                         sketcherMinimizerAtom* atom2) const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     sketcherMinimizerAtom* firstCIPNeighbor1 = startAtomCIPFirstNeighbor();
        // CoordGen✔️✔️:     sketcherMinimizerAtom* firstCIPNeighbor2 = endAtomCIPFirstNeighbor();
        // CoordGen✔️✔️:     bool cis = isZ;
        // CoordGen✔️✔️:     if (atom1 != firstCIPNeighbor1 && atom1 != firstCIPNeighbor2) {
        // CoordGen✔️✔️:         cis = !cis;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (atom2 != firstCIPNeighbor1 && atom2 != firstCIPNeighbor2) {
        // CoordGen✔️✔️:         cis = !cis;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     return cis;
        // CoordGen✔️✔️: }
        // Behavior/cost: source CIP membership flips, retaining None neighbors.
        let n1 = self.start_cip_first_neighbor(b);
        let n2 = self.end_cip_first_neighbor(b);
        let mut cis = self.bonds[b.0].is_z;
        if Some(a1) != n1 && Some(a1) != n2 {
            cis = !cis;
        }
        if Some(a2) != n1 && Some(a2) != n2 {
            cis = !cis;
        }
        cis
    }
    pub fn is_stereo(&self, b: BondIndex) -> bool {
        // CoordGen✔️✔️: bool sketcherMinimizerBond::isStereo() const
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     if (bondOrder != 2) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     if (m_ignoreZE) {
        // CoordGen✔️✔️:         return false;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     sketcherMinimizerRing* ring =
        // CoordGen✔️✔️:         sketcherMinimizerAtom::shareARing(getStartAtom(), getEndAtom());
        // CoordGen✔️✔️:     return !(ring && !ring->isMacrocycle());
        // CoordGen✔️✔️: }
        // Behavior: source non-double/ignore and preferred-shared-ring rule.
        // Cost: same ring membership scans, with no chemistry preparation.
        let b = &self.bonds[b.0];
        if b.order != 2 {
            return false;
        }
        if b.ignore_ze {
            return false;
        }
        !share_a_ring(b.start, b.end, &self.atoms, &self.rings)
            .is_some_and(|r| !self.rings[r].is_macrocycle())
    }
    pub fn flip_bond(&mut self, b: BondIndex) {
        // CoordGen✔️✔️: void sketcherMinimizerBond::flip()
        // CoordGen✔️✔️: {
        // CoordGen✔️✔️:     size_t totalAtomsNumber = getStartAtom()->getMolecule()->getAtoms().size();
        // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> atoms =
        // CoordGen✔️✔️:         getStartAtom()->getSubmolecule(getEndAtom());
        // CoordGen✔️✔️:     if (atoms.size() > totalAtomsNumber / 2) {
        // CoordGen✔️✔️:         atoms = getEndAtom()->getSubmolecule(getStartAtom());
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     vector<sketcherMinimizerBond*> allBonds =
        // CoordGen✔️✔️:         getStartAtom()->getMolecule()->getBonds();
        // CoordGen✔️✔️:
        // CoordGen✔️✔️:     for (sketcherMinimizerAtom* atom : atoms) {
        // CoordGen✔️✔️:         sketcherMinimizerAtom::mirrorCoordinates(atom, this);
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:     for (sketcherMinimizerBond* bond : allBonds) {
        // CoordGen✔️✔️:         if (find(atoms.begin(), atoms.end(), bond->getStartAtom()) !=
        // CoordGen✔️✔️:                 atoms.end() &&
        // CoordGen✔️✔️:             find(atoms.begin(), atoms.end(), bond->getEndAtom()) !=
        // CoordGen✔️✔️:                 atoms.end()) {
        // CoordGen✔️✔️:             bond->isWedge = !bond->isWedge;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️: }
        // Behavior: source strictly-smaller-half selection, rounded mirrors and
        // all internal wedge toggles. Cost: same BFS/map/membership loops;
        // borrow the component's bond vector because no branch mutates it.
        let start = self.bonds[b.0].start;
        let end = self.bonds[b.0].end;
        let c = self.atoms[start.0].component.expect("source molecule");
        let total = self.components[c.0].atoms.len();
        let mut atoms = submolecule(start, end, &self.atoms);
        if atoms.len() > total / 2 {
            atoms = submolecule(end, start, &self.atoms);
        }
        for &a in &atoms {
            mirror_coordinates(a, b, &mut self.atoms, &self.bonds);
        }
        for &b in &self.components[c.0].bonds {
            if atoms.contains(&self.bonds[b.0].start) && atoms.contains(&self.bonds[b.0].end) {
                self.bonds[b.0].is_wedge = !self.bonds[b.0].is_wedge;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::graph::BondStereoInfo;
    use super::super::maths::Point;
    use super::*;

    #[test]
    fn source_double_bond_stereo_uses_explicit_cis_and_unspecified_ignore_state() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a = g.add_atom(c);
        let b = g.add_atom(c);
        let l = g.add_atom(c);
        let r = g.add_atom(c);
        let double = g.add_bond(c, a, b);
        g.bonds[double.0].order = 2;
        g.add_bond(c, a, l);
        g.add_bond(c, b, r);
        g.update_component(c);
        for (i, p) in [
            Point::new(0.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(0.0, 1.0),
            Point::new(2.0, 1.0),
        ]
        .into_iter()
        .enumerate()
        {
            g.atoms[i].coordinates = p;
        }
        g.bonds[double.0].stereo = BondStereoInfo {
            atom1: Some(l),
            atom2: Some(r),
            stereo: BondStereo::Cis,
        };
        g.set_absolute_stereo_from_stereo_info(double);
        assert!(g.bonds[double.0].is_z);
        assert!(g.check_stereochemistry(double));
        assert!(g.marked_as_cis(double, l, r));
        g.atoms[r.0].coordinates.y = -1.0;
        assert!(!g.check_stereochemistry(double));
        g.bonds[double.0].stereo.stereo = BondStereo::Unspecified;
        g.set_absolute_stereo_from_stereo_info(double);
        assert!(g.bonds[double.0].ignore_ze);
        assert!(!g.is_stereo(double));
        assert!(g.check_stereochemistry(double));
    }

    #[test]
    fn source_flip_mirrors_start_half_on_equal_sizes_and_toggles_internal_wedges() {
        let mut g = Graph::default();
        let c = g.add_component();
        let atoms: Vec<_> = (0..4).map(|_| g.add_atom(c)).collect();
        for i in 0..3 {
            g.add_bond(c, atoms[i], atoms[i + 1]);
        }
        g.update_component(c);
        for (i, p) in [
            Point::new(0.0, 1.0),
            Point::new(0.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(2.0, 1.0),
        ]
        .into_iter()
        .enumerate()
        {
            g.atoms[i].coordinates = p;
        }
        assert!(g.is_inter_fragment(BondIndex(1)));
        assert!(g.is_terminal(BondIndex(0)));
        g.flip_bond(BondIndex(1));
        assert_eq!(g.atoms[0].coordinates, Point::new(0.0, -1.0));
        assert_eq!(g.atoms[3].coordinates, Point::new(2.0, 1.0));
        assert!(g.bonds[0].is_wedge);
        assert!(!g.bonds[1].is_wedge);
        assert!(!g.bonds[2].is_wedge);
    }
}
