//! Source initialization and connected-component partitioning.
use super::graph::{AtomIndex, BondIndex, ComponentIndex, Graph};
use std::collections::{BTreeMap, VecDeque};

pub(super) struct Prepared {
    pub reference_atoms: Vec<AtomIndex>,
    pub reference_bonds: Vec<BondIndex>,
    pub atoms: Vec<AtomIndex>,
    pub bonds: Vec<BondIndex>,
    pub components: Vec<ComponentIndex>,
    pub proximity_relations: Vec<BondIndex>,
}

pub(super) fn split_into_components(
    g: &mut Graph,
    c: ComponentIndex,
    components: &mut Vec<ComponentIndex>,
) {
    // CoordGen✔️✔️: void sketcherMinimizer::splitIntoMolecules(
    // CoordGen✔️✔️:     sketcherMinimizerMolecule* mol, vector<sketcherMinimizerMolecule*>& mols)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     if (mol->_atoms.empty()) {
    // CoordGen✔️✔️:         mols.push_back(mol);
    // CoordGen✔️✔️:         return;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:         a->_generalUseVisited = false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     queue<sketcherMinimizerAtom*> q;
    // CoordGen✔️✔️:     q.push(mol->_atoms[0]);
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:         if (!a->hidden) {
    // CoordGen✔️✔️:             q.push(a);
    // CoordGen✔️✔️:             break;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     while (!q.empty()) {
    // CoordGen✔️✔️:         sketcherMinimizerAtom* a = q.front();
    // CoordGen✔️✔️:         q.pop();
    // CoordGen✔️✔️:         a->_generalUseVisited = true;
    // CoordGen✔️✔️:         for (sketcherMinimizerAtom* n : a->neighbors) {
    // CoordGen✔️✔️:             if (!n->_generalUseVisited && !n->hidden) {
    // CoordGen✔️✔️:                 q.push(n);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     vector<sketcherMinimizerAtom*> newAtoms;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : mol->_atoms) {
    // CoordGen✔️✔️:         if (!a->_generalUseVisited && !a->hidden) {
    // CoordGen✔️✔️:             newAtoms.push_back(a);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (newAtoms.empty()) {
    // CoordGen✔️✔️:         mols.push_back(mol);
    // CoordGen✔️✔️:         for (sketcherMinimizerMolecule* m : mols) {
    // CoordGen✔️✔️:             for (sketcherMinimizerAtom* a : m->_atoms) {
    // CoordGen✔️✔️:                 a->_generalUseVisited = false;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         auto* newMol = new sketcherMinimizerMolecule;
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < mol->_rings.size(); i++) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             if (!mol->_rings[i]->_atoms[0]->_generalUseVisited) {
    // CoordGen✔️✔️:                 newMol->_rings.push_back(mol->_rings[i]);
    // CoordGen✔️✔️:                 mol->_rings.erase(mol->_rings.begin() + i);
    // CoordGen✔️✔️:                 i--;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < mol->_bonds.size(); i++) {
    // CoordGen✔️✔️:             if (!mol->_bonds[i]->startAtom->_generalUseVisited) {
    // CoordGen✔️✔️:                 newMol->_bonds.push_back(mol->_bonds[i]);
    // CoordGen✔️✔️:                 mol->_bonds.erase(mol->_bonds.begin() + i);
    // CoordGen✔️✔️:                 i--;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < mol->_atoms.size(); i++) {
    // CoordGen✔️✔️:             if (!mol->_atoms[i]->_generalUseVisited) {
    // CoordGen✔️✔️:                 mol->_atoms[i]->molecule = newMol;
    // CoordGen✔️✔️:                 newMol->_atoms.push_back(mol->_atoms[i]);
    // CoordGen✔️✔️:                 mol->_atoms.erase(mol->_atoms.begin() + i);
    // CoordGen✔️✔️:                 i--;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         mols.push_back(mol);
    // CoordGen✔️✔️:         splitIntoMolecules(newMol, mols);
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same duplicate initial seed, pop-time visitation and ordered erase/move, new component defaults and recursive output/reset order; vector erase costs match source.
    if g.components[c.0].atoms.is_empty() {
        components.push(c);
        return;
    }
    for &a in &g.components[c.0].atoms {
        g.atoms[a.0].general_visited = false;
    }
    let mut q = VecDeque::new();
    q.push_back(g.components[c.0].atoms[0]);
    for &a in &g.components[c.0].atoms {
        if !g.atoms[a.0].hidden {
            q.push_back(a);
            break;
        }
    }
    while let Some(a) = q.pop_front() {
        g.atoms[a.0].general_visited = true;
        for &n in &g.atoms[a.0].neighbors {
            if !g.atoms[n.0].general_visited && !g.atoms[n.0].hidden {
                q.push_back(n);
            }
        }
    }
    let mut new_atoms = Vec::new();
    for &a in &g.components[c.0].atoms {
        if !g.atoms[a.0].general_visited && !g.atoms[a.0].hidden {
            new_atoms.push(a);
        }
    }
    if new_atoms.is_empty() {
        components.push(c);
        for &component in components.iter() {
            for &a in &g.components[component.0].atoms {
                g.atoms[a.0].general_visited = false;
            }
        }
    } else {
        let new = g.add_component();
        let mut i = 0;
        while i < g.components[c.0].rings.len() {
            let r = g.components[c.0].rings[i];
            if !g.atoms[g.rings[r].atoms[0].0].general_visited {
                g.components[new.0].rings.push(r);
                g.components[c.0].rings.remove(i);
            } else {
                i += 1;
            }
        }
        let mut i = 0;
        while i < g.components[c.0].bonds.len() {
            let b = g.components[c.0].bonds[i];
            if !g.atoms[g.bonds[b.0].start.0].general_visited {
                g.components[new.0].bonds.push(b);
                g.components[c.0].bonds.remove(i);
            } else {
                i += 1;
            }
        }
        let mut i = 0;
        while i < g.components[c.0].atoms.len() {
            let a = g.components[c.0].atoms[i];
            if !g.atoms[a.0].general_visited {
                g.atoms[a.0].component = Some(new);
                g.components[new.0].atoms.push(a);
                g.components[c.0].atoms.remove(i);
            } else {
                i += 1;
            }
        }
        components.push(c);
        split_into_components(g, new, components);
    }
}

pub(super) fn flag_cross_atoms(g: &mut Graph, atoms: &[AtomIndex]) {
    // CoordGen✔️✔️: void sketcherMinimizer::flagCrossAtoms()
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     for (auto at : m_atoms) {
    // CoordGen✔️✔️:         if (at->atomicNumber == 16 || at->atomicNumber == 15) {
    // CoordGen✔️✔️:             at->crossLayout = true;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (auto at : m_atoms) {
    // CoordGen✔️✔️:         if (at->crossLayout) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         int cross = 0;
    // CoordGen✔️✔️:         for (auto n : at->neighbors) {
    // CoordGen✔️✔️:             if (n->neighbors.size() > 3) {
    // CoordGen✔️✔️:                 cross++;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (cross > 2) {
    // CoordGen✔️✔️:             at->crossLayout = true;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same two passes and degree criteria (not neighboring cross flags); adjacency scans unchanged.
    for &a in atoms {
        if g.atoms[a.0].atomic_number == 16 || g.atoms[a.0].atomic_number == 15 {
            g.atoms[a.0].cross_layout = true;
        }
    }
    for &a in atoms {
        if g.atoms[a.0].cross_layout {
            continue;
        }
        let mut cross = 0;
        for &n in &g.atoms[a.0].neighbors {
            if g.atoms[n.0].neighbors.len() > 3 {
                cross += 1;
            }
        }
        if cross > 2 {
            g.atoms[a.0].cross_layout = true;
        }
    }
}

pub(super) fn initialize(
    g: &mut Graph,
    c: ComponentIndex,
    treat_metal: bool,
    extra_bonds: &[BondIndex],
    minimizer: &mut super::minimizer::Minimizer,
) -> Prepared {
    // CoordGen✔️✔️: void sketcherMinimizer::initialize(
    // CoordGen✔️✔️:     sketcherMinimizerMolecule* minMol) // min mol is split into molecules if
    // CoordGen✔️✔️:                                        // needed and then added to the minimizer
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     clear();
    // CoordGen✔️✔️:     m_referenceAtoms = minMol->_atoms;
    // CoordGen✔️✔️:     m_referenceBonds = minMol->_bonds;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     std::map<sketcherMinimizerAtom*, int> bondsToAtom;
    // CoordGen✔️✔️:     for (auto& _bond : minMol->_bonds) {
    // CoordGen✔️✔️:         bondsToAtom[_bond->startAtom]++;
    // CoordGen✔️✔️:         bondsToAtom[_bond->endAtom]++;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (auto& _bond : minMol->_bonds) {
    // CoordGen✔️✔️:         if (_bond->skip) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (getTreatNonterminalBondsToMetalAsZOBs()) {
    // CoordGen✔️✔️:             if (_bond->bondOrder == 1 || _bond->bondOrder == 2) {
    // CoordGen✔️✔️:                 bool terminalBond = bondsToAtom[_bond->startAtom] == 1 ||
    // CoordGen✔️✔️:                                     bondsToAtom[_bond->endAtom] == 1;
    // CoordGen✔️✔️:                 if (!terminalBond && (sketcherMinimizerAtom::isMetal(
    // CoordGen✔️✔️:                                           _bond->startAtom->atomicNumber) ||
    // CoordGen✔️✔️:                                       sketcherMinimizerAtom::isMetal(
    // CoordGen✔️✔️:                                           _bond->endAtom->atomicNumber))) {
    // CoordGen✔️✔️:                     _bond->bondOrder = 0;
    // CoordGen✔️✔️:                 }
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (auto& _bond : minMol->_bonds) {
    // CoordGen✔️✔️:         if (_bond->skip) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (_bond->bondOrder == 0) {
    // CoordGen✔️✔️:             m_proximityRelations.push_back(_bond);
    // CoordGen✔️✔️:         } else if (_bond->isResidueInteraction()) {
    // CoordGen✔️✔️:             if (!_bond->startAtom->isResidue() &&
    // CoordGen✔️✔️:                 !_bond->endAtom->isResidue()) {
    // CoordGen✔️✔️:                 m_proximityRelations.push_back(_bond);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (auto& m_extraBond : m_extraBonds) {
    // CoordGen✔️✔️:         if (m_extraBond->skip) {
    // CoordGen✔️✔️:             continue;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (m_extraBond->bondOrder == 0) {
    // CoordGen✔️✔️:             m_proximityRelations.push_back(m_extraBond);
    // CoordGen✔️✔️:         } else if (m_extraBond->isResidueInteraction()) {
    // CoordGen✔️✔️:             if (!m_extraBond->startAtom->isResidue() &&
    // CoordGen✔️✔️:                 !m_extraBond->endAtom->isResidue()) {
    // CoordGen✔️✔️:                 m_proximityRelations.push_back(m_extraBond);
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         // remove skipped and hidden bonds
    // CoordGen✔️✔️:         auto new_end = std::remove_if(
    // CoordGen✔️✔️:             minMol->_bonds.begin(), minMol->_bonds.end(),
    // CoordGen✔️✔️:             [](sketcherMinimizerBond* b) {
    // CoordGen✔️✔️:                 return (b->skip || b->bondOrder == 0 || b->startAtom->hidden ||
    // CoordGen✔️✔️:                         b->endAtom->hidden);
    // CoordGen✔️✔️:             });
    // CoordGen✔️✔️:         minMol->_bonds.erase(new_end, minMol->_bonds.end());
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         // remove hidden atoms atoms
    // CoordGen✔️✔️:         auto new_end = std::remove_if(
    // CoordGen✔️✔️:             minMol->_atoms.begin(), minMol->_atoms.end(),
    // CoordGen✔️✔️:             [](sketcherMinimizerAtom* a) { return (a->hidden); });
    // CoordGen✔️✔️:         minMol->_atoms.erase(new_end, minMol->_atoms.end());
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     // order atoms and bonds using morgan indices to make the result input
    // CoordGen✔️✔️:     // order independent
    // CoordGen✔️✔️:     canonicalOrdering(minMol);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (auto a : minMol->_atoms) {
    // CoordGen✔️✔️:         if (!a->hidden) {
    // CoordGen✔️✔️:             m_atoms.push_back(a);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (a->isResidue()) {
    // CoordGen✔️✔️:             m_residues.push_back(static_cast<sketcherMinimizerResidue*>(a));
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (auto b : minMol->_bonds) {
    // CoordGen✔️✔️:         if (!b->startAtom->hidden && !b->endAtom->hidden) {
    // CoordGen✔️✔️:             m_bonds.push_back(b);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (b->isResidueInteraction()) {
    // CoordGen✔️✔️:             m_residueInteractions.push_back(
    // CoordGen✔️✔️:                 static_cast<sketcherMinimizerResidueInteraction*>(b));
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     minMol->forceUpdateStruct(minMol->_atoms, minMol->_bonds, minMol->_rings);
    // CoordGen✔️✔️:     splitIntoMolecules(minMol, m_molecules);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     for (auto& b : m_proximityRelations) {
    // CoordGen✔️✔️:         b->startAtom->molecule->m_proximityRelations.push_back(b);
    // CoordGen✔️✔️:         if (b->endAtom != b->startAtom) {
    // CoordGen✔️✔️:             b->endAtom->molecule->m_proximityRelations.push_back(b);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     flagCrossAtoms();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     m_minimizer.m_atoms = m_atoms;
    // CoordGen✔️✔️:     m_minimizer.m_bonds = m_bonds;
    // CoordGen✔️✔️:     m_minimizer.m_molecules = m_molecules;
    // CoordGen✔️✔️:     m_minimizer.m_residues = m_residues;
    // CoordGen✔️✔️:     m_minimizer.m_residueInteractions = m_residueInteractions;
    // CoordGen✔️✔️: }
    // Behavior/cost: same reference order, all-bond degree count, metal conversion, zero-order extraction before removal, Morgan ordering, actual ring finder, partition and duplicate endpoint relation registration. Source residue-only lists are empty in the adapter closure; same loops/maps/vector copies.
    // This function constructs fresh per-call selection state. The source
    // clear() has no previous owner state to delete on that lifecycle. Graph
    // atoms/bonds remain the single detached algorithm arena.
    let reference_atoms = g.components[c.0].atoms.clone();
    let reference_bonds = g.components[c.0].bonds.clone();
    let mut counts: BTreeMap<AtomIndex, i32> = BTreeMap::new();
    for &b in &g.components[c.0].bonds {
        *counts.entry(g.bonds[b.0].start).or_default() += 1;
        *counts.entry(g.bonds[b.0].end).or_default() += 1;
    }
    for &b in &g.components[c.0].bonds {
        let bond = &mut g.bonds[b.0];
        if bond.skip {
            continue;
        }
        if treat_metal && (bond.order == 1 || bond.order == 2) {
            let terminal = counts[&bond.start] == 1 || counts[&bond.end] == 1;
            if !terminal
                && (super::atom::is_metal(g.atoms[bond.start.0].atomic_number as u32)
                    || super::atom::is_metal(g.atoms[bond.end.0].atomic_number as u32))
            {
                bond.order = 0;
            }
        }
    }
    let mut proximity = Vec::new();
    for &b in &g.components[c.0].bonds {
        if g.bonds[b.0].skip {
            continue;
        }
        if g.bonds[b.0].order == 0 {
            proximity.push(b);
        }
    }
    for &b in extra_bonds {
        if g.bonds[b.0].skip {
            continue;
        }
        if g.bonds[b.0].order == 0 {
            proximity.push(b);
        }
    }
    {
        let atoms = &g.atoms;
        let bonds = &g.bonds;
        g.components[c.0].bonds.retain(|b| {
            let b = &bonds[b.0];
            !(b.skip || b.order == 0 || atoms[b.start.0].hidden || atoms[b.end.0].hidden)
        });
        g.components[c.0].atoms.retain(|a| !atoms[a.0].hidden);
    }
    super::templates::canonical_ordering(&mut g.atoms, &mut g.bonds, &mut g.components[c.0]);
    let mut atoms = Vec::new();
    for &a in &g.components[c.0].atoms {
        if !g.atoms[a.0].hidden {
            atoms.push(a);
        }
    }
    let mut bonds = Vec::new();
    for &b in &g.components[c.0].bonds {
        if !g.atoms[g.bonds[b.0].start.0].hidden && !g.atoms[g.bonds[b.0].end.0].hidden {
            bonds.push(b);
        }
    }
    g.update_component(c);
    let mut components = Vec::new();
    split_into_components(g, c, &mut components);
    for &b in &proximity {
        let bond = &g.bonds[b.0];
        let start = g.atoms[bond.start.0]
            .component
            .expect("source proximity start component");
        g.components[start.0].proximity_relations.push(b);
        if bond.end != bond.start {
            let end = g.atoms[bond.end.0]
                .component
                .expect("source proximity end component");
            g.components[end.0].proximity_relations.push(b);
        }
    }
    flag_cross_atoms(g, &atoms);
    minimizer.atoms = atoms.clone();
    minimizer.bonds = bonds.clone();
    minimizer.components = components.clone();
    // Source residue vectors are empty in this ordinary adapter closure.
    Prepared {
        reference_atoms,
        reference_bonds,
        atoms,
        bonds,
        components,
        proximity_relations: proximity,
    }
}

pub(super) fn structure_passes_sanity_check(g: &Graph, prepared: &Prepared) -> bool {
    // CoordGen✔️✔️: bool sketcherMinimizer::structurePassSanityCheck() const
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (m_atoms.empty()) {
    // CoordGen✔️✔️:         return false;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     for (auto molecule : m_molecules) {
    // CoordGen✔️✔️:         if (molecule->_rings.size() > MAX_NUMBER_OF_RINGS) {
    // CoordGen✔️✔️:             return false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return true;
    // CoordGen✔️✔️: }
    // Behavior/cost: same source empty false and per-component >40 rings cutoff; linear component scan.
    if prepared.atoms.is_empty() {
        return false;
    }
    for &c in &prepared.components {
        if g.components[c.0].rings.len() > 40 {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn nonterminal_metal_conversion_precedes_actual_component_split() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a: Vec<_> = (0..5).map(|_| g.add_atom(c)).collect();
        g.atoms[a[2].0].atomic_number = 29;
        for (start, end) in [(0, 1), (1, 2), (2, 3), (3, 4)] {
            g.add_bond(c, a[start], a[end]);
        }
        let mut m = super::super::minimizer::Minimizer::new();
        let p = initialize(&mut g, c, true, &[], &mut m);
        assert_eq!(p.reference_atoms, a);
        assert_eq!(p.proximity_relations.len(), 2);
        assert_eq!(m.bonds.len(), 2);
        let mut sizes: Vec<_> = p
            .components
            .iter()
            .map(|c| g.components[c.0].atoms.len())
            .collect();
        sizes.sort();
        assert_eq!(sizes, vec![1, 2, 2]);
        for b in p.proximity_relations {
            assert_eq!(g.bonds[b.0].order, 0);
        }
    }
    #[test]
    fn internal_zero_order_relation_registers_each_distinct_endpoint() {
        let mut g = Graph::default();
        let c = g.add_component();
        let a: Vec<_> = (0..3).map(|_| g.add_atom(c)).collect();
        g.add_bond(c, a[0], a[1]);
        g.add_bond(c, a[1], a[2]);
        let proximity = g.add_bond(c, a[0], a[2]);
        g.bonds[proximity.0].order = 0;
        let mut m = super::super::minimizer::Minimizer::new();
        let p = initialize(&mut g, c, false, &[], &mut m);
        assert_eq!(p.components, vec![c]);
        assert_eq!(
            g.components[c.0].proximity_relations,
            vec![proximity, proximity]
        );
        assert_eq!(p.reference_bonds.len(), 3);
        assert_eq!(p.bonds.len(), 2);
    }
}

pub(super) fn constrain_all_atoms(g: &mut Graph, prepared: &Prepared) {
    // CoordGen✔️✔️: void sketcherMinimizer::constrainAllAtoms()
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     //   cerr << "sketcherMinimizer::constrainAllAtoms ()"<<endl;
    // CoordGen✔️✔️:     for (sketcherMinimizerAtom* a : m_atoms)
    // CoordGen✔️✔️:         a->constrained = true;
    // CoordGen✔️✔️: }
    // Behavior/cost: same m_atoms-order flag store, no clearing or coordinate changes, linear work.
    for &a in &prepared.atoms {
        g.atoms[a.0].constrained = true;
    }
}

pub(super) fn constrain_atoms(g: &mut Graph, prepared: &Prepared, constrained: &[bool]) {
    // CoordGen✔️✔️: void sketcherMinimizer::constrainAtoms(const vector<bool>& constrained)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (constrained.size() == m_referenceAtoms.size()) {
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < constrained.size(); i++) {
    // CoordGen✔️✔️:             if (constrained[i]) {
    // CoordGen✔️✔️:                 m_referenceAtoms[i]->constrained = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         cerr << "warning, wrong size of vector for constrained atoms. Ignoring"
    // CoordGen✔️✔️:              << endl;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same original reference order, true-only flag writes and source warning/ignore on size mismatch, linear work.
    if constrained.len() == prepared.reference_atoms.len() {
        for (i, &constrained) in constrained.iter().enumerate() {
            if constrained {
                g.atoms[prepared.reference_atoms[i].0].constrained = true;
            }
        }
    } else {
        eprintln!("warning, wrong size of vector for constrained atoms. Ignoring");
    }
}

pub(super) fn fix_atoms(g: &mut Graph, prepared: &Prepared, fixed: &[bool]) {
    // CoordGen✔️✔️: void sketcherMinimizer::fixAtoms(const vector<bool>& fixed)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     if (fixed.size() == m_referenceAtoms.size()) {
    // CoordGen✔️✔️:         for (unsigned int i = 0; i < fixed.size(); i++) {
    // CoordGen✔️✔️:             if (fixed[i]) {
    // CoordGen✔️✔️:                 m_referenceAtoms[i]->fixed = true;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     } else {
    // CoordGen✔️✔️:         cerr << "warning, wrong size of vector for fixed atoms. Ignoring"
    // CoordGen✔️✔️:              << endl;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️: }
    // Behavior/cost: same source true-only fixed flags, reference order and warning/ignore, linear work.
    if fixed.len() == prepared.reference_atoms.len() {
        for (i, &fixed) in fixed.iter().enumerate() {
            if fixed {
                g.atoms[prepared.reference_atoms[i].0].fixed = true;
            }
        }
    } else {
        eprintln!("warning, wrong size of vector for fixed atoms. Ignoring");
    }
}
