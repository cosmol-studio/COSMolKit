//! Fixed-H main-group resonance on indexed atoms and bonds. Each region
//! conserves net charge and unpaired electron count. Both policies select
//! integral assignments before projecting them onto aromatic drawings.
//! Policies select sets, not a canonical order or a physically weighted ensemble.

mod projection;
mod rdkit_like;
mod rmg_like;
mod search;

use crate::graph::{self, ORDERS, Region};
use crate::{Error, Prepared, limits::Limits, plan::SearchOptions};
use cosmolkit_core as ck;
use cosmolkit_model::{AtomId, BondId, BondOrder, TopologyBlock};
use std::sync::Arc;

/// Native contributor selection, independent of supplier ordering and limits.
#[derive(Clone, Copy, Debug)]
pub enum Policy {
    /// RDKit-style constraints on conjugated bonds, with fixed radical sites.
    /// Prefer complete octets, then no charge separation, then no cations
    /// to the right of nitrogen. Keep all ties within a mobile region.
    RdkitLike,
    /// RMG-inspired selection on a fixed-H graph, including radical shifts.
    /// Minimize octet deviation and charge span, then consider one additional
    /// ion pair only for new radical or multiple-bond sites. Stabilize charges
    /// by electronegativity and graph distance within each layer and, when
    /// even the minimum span has both charge signs, across the survivors.
    RmgLike,
}

#[cfg(test)]
/// Passing a [Policy] alone uses aromatic bond orders.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub policy: Policy,
    /// Expose every selected single/double placement on mobile aromatic
    /// bonds. With either setting the atom and bond indices stay fixed.
    pub kekule_all: bool,
}

#[cfg(test)]
impl From<Policy> for Options {
    fn from(policy: Policy) -> Self {
        Self {
            policy,
            kekule_all: false,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Label {
    increment: i32,
    charge: i32,
    radicals: i32,
}

#[derive(Clone, Copy)]
struct Site {
    element: u8,
    aromatic: bool,
    outer: i32,
    // Valence with each mobile bond reduced to a single bond.
    sigma: i32,
    // Maximum bond order sum + lone pairs + unpaired electrons.
    capacity: i32,
    seed: Label,
}

#[derive(Clone)]
struct Form {
    labels: Vec<Label>,
    increments: Vec<u8>,
}

impl Form {
    fn cumulated_aromatic(&self, region: &Region, sites: &[Site]) -> bool {
        sites.iter().enumerate().any(|(i, s)| {
            s.aromatic
                && self.labels[i].increment > 1
                && region.adjacent[i]
                    .iter()
                    .filter(|p| self.increments[p.edge] > 0)
                    .count()
                    > 1
        })
    }
}

struct Block {
    // Indexed atoms and their fixed contribution to the valence.
    sites: Vec<(AtomId, i32)>,
    bonds: Vec<BondId>,
    forms: Vec<Form>,
    seed: Option<usize>,
}

impl Block {
    fn apply(&self, form: &Form, graph: &mut TopologyBlock) -> Result<(), Error> {
        for ((id, _), label) in self.sites.iter().zip(&form.labels) {
            let atom = &mut graph.atoms[id.index()];
            atom.set_formal_charge(
                label
                    .charge
                    .try_into()
                    .map_err(|_| Error::Range("charge"))?,
            );
            atom.set_radical_electrons(
                label
                    .radicals
                    .try_into()
                    .map_err(|_| Error::Range("radical count"))?,
            );
        }
        for (id, &d) in self.bonds.iter().zip(&form.increments) {
            graph.bonds[id.index()].set_order(ORDERS[usize::from(d)]);
        }
        Ok(())
    }
}

/// A product of independently solved mobile regions. The input is shared
/// so that a retained seed can be returned without changing its representation.
pub struct Family {
    original: Arc<TopologyBlock>,
    prepared: Prepared,
    blocks: Vec<Block>,
    drawings: projection::Drawings,
    preserve_seed: bool,
    kekule_all: bool,
    sanitizer: ck::SanitizeWorkspace,
}

#[cfg(test)]
/// Select formal drawings independently in each mobile region of a sanitized
/// molecule. By default, merge assignments with identical indexed atom states
/// and bond orders after aromaticity perception. Set [Options::kekule_all]
/// to distinguish the selected Kekulé placements instead.
///
/// Aromatic systems crossing the policy's element or valence boundary are
/// not enumerated. A region with no admissible drawing returns [Error::Infeasible].
pub fn enumerate(input: &TopologyBlock, options: impl Into<Options>) -> Result<Family, Error> {
    let Options { policy, kekule_all } = options.into();
    let options = SearchOptions {
        kekule_all,
        max_structures: usize::MAX,
        ..crate::ResonanceParams::default().search_options()?
    };
    let family = search(Arc::new(input.clone()), policy, options, &Limits::new(0))?;
    if family.truncated() {
        return Err(Error::Range("fixed-H product"));
    }
    Ok(family)
}

pub(crate) fn search(
    input: Arc<TopologyBlock>,
    policy: Policy,
    options: SearchOptions,
    limits: &Limits,
) -> Result<Family, Error> {
    let kekule_all = options.kekule_all;
    let (mut prepared, rings) = Prepared::kekulize(&input, ck::KekulizeParams::default())?;
    limits.check()?;
    let (mobile, capacities) = mobile_bonds(&input, &prepared, policy);
    let mut blocks = Vec::new();
    for region in graph::regions(&prepared.graph, &mobile) {
        limits.check()?;
        let increments = region
            .edges
            .iter()
            .map(|e| {
                graph::increment(prepared.graph.bonds[e.bond.index()].order())
                    .expect("mobile order")
            })
            .collect::<Vec<_>>();
        let mut sites = Vec::with_capacity(region.atoms.len());
        for (i, id) in region.atoms.iter().enumerate() {
            let atom = &prepared.graph.atoms[id.index()];
            let facts = &prepared.atoms[id.index()];
            let increment = region.adjacent[i]
                .iter()
                .map(|p| i32::from(increments[p.edge]))
                .sum();
            sites.push(Site {
                element: atom.atomic_number(),
                aromatic: input.atoms[id.index()].is_aromatic(),
                sigma: facts.valence - increment,
                outer: facts.outer,
                capacity: capacities[id.index()],
                seed: Label {
                    increment,
                    charge: i32::from(atom.formal_charge()),
                    radicals: i32::from(atom.radical_electrons()),
                },
            });
        }
        let forms = match policy {
            Policy::RdkitLike => rdkit_like::select(&region, &sites, options, limits)?,
            Policy::RmgLike => rmg_like::select(&prepared.graph, &region, &sites, limits)?,
        };
        if forms.is_empty() {
            return Err(Error::Infeasible);
        }
        let seed = forms.iter().position(|f| {
            f.increments == increments && f.labels.iter().zip(&sites).all(|(&l, s)| l == s.seed)
        });
        blocks.push(Block {
            sites: region
                .atoms
                .into_iter()
                .zip(sites.into_iter().map(|s| s.sigma))
                .collect(),
            bonds: region.edges.into_iter().map(|e| e.bond).collect(),
            forms,
            seed,
        });
    }
    for (a, f) in prepared.graph.atoms.iter_mut().zip(&prepared.atoms) {
        a.set_explicit_hydrogens(f.hydrogens);
        a.set_no_implicit(true);
    }
    // Ordinary Kekulé replacements leave the ring graph unchanged. For
    // other bond types let the core decide ring membership from scratch.
    let rings = rings.filter(|_| {
        !kekule_all
            && input.bonds.iter().all(|b| {
                matches!(
                    b.order(),
                    BondOrder::Aromatic | BondOrder::Single | BondOrder::Double | BondOrder::Triple
                )
            })
    });
    limits.check()?;
    let drawings = projection::Drawings::new(
        &prepared.graph,
        &blocks,
        rings,
        kekule_all,
        options.max_structures,
        limits,
    )?;
    prepared.trim_for_copies(drawings.count);
    let preserve_seed = !input.bonds.iter().any(|b| {
        b.is_aromatic()
            && (mobile[b.id().index()]
                || (!kekule_all && matches!(b.order(), BondOrder::Single | BondOrder::Double)))
    });
    Ok(Family {
        original: input,
        prepared,
        blocks,
        drawings,
        preserve_seed,
        kekule_all,
        sanitizer: ck::SanitizeWorkspace::default(),
    })
}

fn mobile_bonds(
    input: &TopologyBlock,
    molecule: &Prepared,
    policy: Policy,
) -> (Vec<bool>, Vec<i32>) {
    let graph = &molecule.graph;
    let mut capacities = vec![0; graph.atoms.len()];
    for (i, atom) in graph.atoms.iter().enumerate() {
        let z = atom.atomic_number();
        let max = match policy {
            Policy::RdkitLike if matches!(z, 5..=9 | 13..=17 | 31..=35 | 49..=53 | 81..=85) => 4,
            Policy::RdkitLike => continue,
            Policy::RmgLike => match rmg_like::capacity(z) {
                Some(max) => max,
                None => continue,
            },
        };
        let a = &molecule.atoms[i];
        let charge = i32::from(atom.formal_charge());
        let radicals = i32::from(atom.radical_electrons());
        let nonbonded = a.outer - charge - a.valence - radicals;
        if nonbonded < 0 || nonbonded % 2 != 0 {
            continue;
        }
        let occupied = a.valence + radicals + nonbonded / 2;
        if occupied > max {
            continue;
        }
        // Eligibility tests all potentially mobile bonds. Once both ends
        // are known, recompute sigma using only the bonds that actually move.
        let removable: i32 = graph
            .adjacency
            .neighbors_of(i)
            .iter()
            .filter_map(|p| graph::increment(graph.bonds[p.bond.index()].order()))
            .map(i32::from)
            .sum();
        if a.valence - removable < max {
            capacities[i] = max;
        }
    }
    let mut mobile: Vec<_> = graph
        .bonds
        .iter()
        .map(|b| {
            capacities[b.begin().index()] > 0
                && capacities[b.end().index()] > 0
                && graph::increment(b.order()).is_some()
                && match policy {
                    Policy::RdkitLike => b.is_conjugated(),
                    Policy::RmgLike => true,
                }
        })
        .collect();
    // A fixed aromatic edge has no input single/double order to pin. Using
    // the preparatory Kekulé witness would make even the adjacent mobile
    // sites depend on atom numbering. Keep that aromatic system intact.
    if input
        .bonds
        .iter()
        .any(|b| b.is_aromatic() && !mobile[b.id().index()])
    {
        let aromatic: Vec<_> = input.bonds.iter().map(|b| b.is_aromatic()).collect();
        for system in graph::regions(input, &aromatic) {
            if system.edges.iter().any(|e| !mobile[e.bond.index()]) {
                for id in system.atoms {
                    for p in input.adjacency.neighbors_of(id.index()) {
                        mobile[p.bond.index()] = false;
                    }
                }
            }
        }
    }
    (mobile, capacities)
}

impl Family {
    pub(crate) fn truncated(&self) -> bool {
        self.drawings.truncated
    }

    /// Number of indexed drawings under the requested representation.
    /// Materialization can still fail for an individual drawing.
    pub fn formal_count(&self) -> usize {
        self.drawings.count
    }

    /// Materialize an indexed formal assignment, rejecting sanitization
    /// failures and changes to the requested chemical state.
    pub fn get(&self, index: usize) -> Result<TopologyBlock, Error> {
        if index >= self.formal_count() {
            return Err(Error::Index(index));
        }
        if self.preserve_seed
            && self
                .drawings
                .assignment(index)
                .all(|(b, i)| self.blocks[b].seed == Some(i))
        {
            return Ok(self.original.as_ref().clone());
        }
        let mut graph = self.prepared.graph.clone();
        let mut expected = Vec::with_capacity(graph.atoms.len());
        for (a, f) in graph.atoms.iter().zip(&self.prepared.atoms) {
            expected.push((a.formal_charge(), a.radical_electrons(), f.valence));
        }
        let mut requested: Vec<_> = self.original.bonds.iter().map(|b| b.order()).collect();
        for (b, i) in self.drawings.assignment(index) {
            let block = &self.blocks[b];
            let form = &block.forms[i];
            block.apply(form, &mut graph)?;
            for ((id, sigma), label) in block.sites.iter().zip(&form.labels) {
                let atom = &graph.atoms[id.index()];
                expected[id.index()] = (
                    atom.formal_charge(),
                    atom.radical_electrons(),
                    sigma + label.increment,
                );
            }
            for id in &block.bonds {
                requested[id.index()] = graph.bonds[id.index()].order();
            }
        }
        use ck::SanitizeOperations as S;
        let operations = S::PROPERTIES
            | S::SYMM_RINGS
            | S::KEKULIZE
            | S::FIND_RADICALS
            | S::SET_AROMATICITY
            | S::SET_CONJUGATION
            | S::SET_HYBRIDIZATION
            | S::CLEANUP_CHIRALITY
            | S::ADJUST_HS
            | S::CLEANUP_ORGANOMETALLICS
            | S::CLEANUP_ATROPISOMERS;
        let result = self
            .sanitizer
            .sanitize(graph, &ck::SanitizeParams { operations })?;
        let mut g = result.topology;
        if g.atoms.len() != self.original.atoms.len() || g.bonds.len() != self.original.bonds.len()
        {
            return Err(Error::Drift("graph size"));
        }
        let valence = result.final_valence.as_ref();
        for (i, a) in g.atoms.iter().enumerate() {
            let state = (
                a.formal_charge(),
                a.radical_electrons(),
                ck::cached_total_valence_from_assignment(a, valence)?,
            );
            let h = ck::implicit_hydrogen_count_from_cache(a, valence)?
                + u32::from(a.explicit_hydrogens());
            if state != expected[i]
                || h != u32::from(self.prepared.atoms[i].hydrogens)
                || a.atomic_number() != self.original.atoms[i].atomic_number()
            {
                return Err(Error::Drift("atom state"));
            }
        }
        for (i, b) in g.bonds.iter_mut().enumerate() {
            let original = &self.original.bonds[i];
            if b.begin() != original.begin() || b.end() != original.end() {
                return Err(Error::Drift("connectivity"));
            }
            if b.order() == BondOrder::Aromatic
                && matches!(requested[i], BondOrder::Single | BondOrder::Double)
            {
                if self.kekule_all {
                    b.set_order(requested[i]);
                }
            } else if b.order() != requested[i] {
                return Err(Error::Drift("bond order"));
            }
        }
        Ok(g)
    }
}
