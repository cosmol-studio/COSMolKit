//! Project selected assignments onto indexed aromatic drawings.
//!
//! An aromaticity class fixes the inputs to perception, not the output
//! drawing: some cyclic bonds can remain localized. After perception,
//! each region need only distinguish orders on those visible bonds.

use super::{Block, Error};
use crate::graph::increment;
use crate::limits::Limits;
use cosmolkit_core as ck;
use cosmolkit_model::{AtomId, BondOrder, TopologyBlock};
use std::borrow::Cow;
use std::collections::{BTreeMap, HashSet};

pub(super) struct Drawings {
    factors: Vec<Factor>,
    pub count: usize,
    pub truncated: bool,
}

// Independent ring systems multiply. Within one system, different
// combinations of donor states contribute disjoint sets of drawings.
// Each such set is itself a product, never a list of complete molecules.
struct Factor {
    regions: Vec<usize>,
    products: Vec<Product>,
    count: u128,
}

struct Product {
    start: usize,
    choices: Vec<Vec<usize>>,
}

// Both direct products and aromatic projections own their index rows, even
// when the output limit exposes only a prefix of the product.
fn product_choices<I: ExactSizeIterator<Item = usize>>(
    rows: impl ExactSizeIterator<Item = I>,
    limits: &Limits,
) -> Result<Vec<Vec<usize>>, Error> {
    limits.charge(
        size_of::<Product>() + rows.len() * size_of::<Vec<usize>>(),
        "aromatic projection",
    )?;
    rows.map(|row| {
        limits.charge(row.len() * size_of::<usize>(), "aromatic projection")?;
        Ok(row.collect())
    })
    .collect()
}

// A saturated radix still exceeds every addressable index, even on wasm32.
fn product(sizes: impl Iterator<Item = usize>) -> u128 {
    sizes.fold(1u128, |n, m| n.saturating_mul(m as u128))
}

impl Drawings {
    pub(super) fn new(
        graph: &TopologyBlock,
        blocks: &[Block],
        rings: Option<ck::RingInfo>,
        kekule_all: bool,
        limit: usize,
        limits: &Limits,
    ) -> Result<Self, Error> {
        let finish = |factors: Vec<Factor>| {
            let total = factors
                .iter()
                .fold(1u128, |n, factor| n.saturating_mul(factor.count));
            Ok(Self {
                factors,
                count: total.min(limit as u128) as usize,
                truncated: total > limit as u128,
            })
        };
        let all = || {
            let choices = product_choices(blocks.iter().map(|b| 0..b.forms.len()), limits)?;
            finish(vec![Factor {
                count: product(choices.iter().map(Vec::len)),
                regions: (0..blocks.len()).collect(),
                products: vec![Product { start: 0, choices }],
            }])
        };
        if kekule_all {
            return all();
        }
        let varying = alternative_placements(graph, blocks);
        if !varying.contains(&true) {
            return all();
        }
        // Reuse only the decomposition. Perception needs symmetrized
        // rows, not the SSSR rows used for Kekulization.
        let mut rings = rings.unwrap_or_else(|| {
            ck::RingInfo::new(
                ck::RingFindType::OtherOrUnknown,
                graph.atoms.len(),
                graph.bonds.len(),
            )
        });
        if ck::symmetrized_sssr_with_existing(graph, &mut rings, false, &Default::default())
            .is_err()
        {
            // Do not merge on failed perception. Materialization reports
            // sanitization errors at the ordinary per-drawing boundary.
            return all();
        }
        let mut factors = Vec::new();
        for regions in interacting_regions(graph, blocks, &rings, &varying) {
            factors.push(project(graph, blocks, &rings, regions, limit, limits)?);
        }
        finish(factors)
    }

    /// Decode an in-range index to one selected form per mobile region.
    pub(super) fn assignment(&self, mut index: usize) -> impl Iterator<Item = (usize, usize)> {
        self.factors.iter().flat_map(move |factor| {
            let radix = usize::try_from(factor.count).unwrap_or(usize::MAX);
            let local = index % radix;
            index /= radix;
            let end = factor.products.partition_point(|p| p.start <= local);
            let product = &factor.products[end - 1];
            let mut ordinal = local - product.start;
            factor
                .regions
                .iter()
                .zip(&product.choices)
                .map(move |(&region, choices)| {
                    let form = choices[ordinal % choices.len()];
                    ordinal /= choices.len();
                    (region, form)
                })
        })
    }
}

// Only bonds varying at identical atom states can disappear under projection.
fn alternative_placements(graph: &TopologyBlock, blocks: &[Block]) -> Vec<bool> {
    let mut varying = vec![false; graph.bonds.len()];
    for block in blocks.iter().filter(|b| b.forms.len() > 1) {
        let mut previous = BTreeMap::new();
        for form in &block.forms {
            if let Some(other) = previous.insert(&form.labels, &form.increments) {
                for ((id, x), y) in block.bonds.iter().zip(&form.increments).zip(other) {
                    varying[id.index()] |= x != y;
                }
            }
        }
    }
    varying
}

// Donors anywhere in a fused ring system can affect its aromaticity.
// Couple only the regions touching a system with alternative placements.
fn interacting_regions(
    graph: &TopologyBlock,
    blocks: &[Block],
    rings: &ck::RingInfo,
    varying: &[bool],
) -> Vec<Vec<usize>> {
    if blocks.len() == 1 {
        return vec![vec![0]];
    }
    // A ring crossing a saturated bridge cannot participate in a fused
    // circuit. Count only permanent sigma bonds: four already exclude a
    // non-dummy donor in the core model regardless of the selected form.
    let blocked = |id: &AtomId| {
        let atom = &graph.atoms[id.index()];
        let sigma = graph
            .adjacency
            .neighbors_of(id.index())
            .iter()
            .filter(|p| increment(graph.bonds[p.bond.index()].order()).is_some())
            .count()
            + usize::from(atom.explicit_hydrogens());
        atom.atomic_number() != 0 && sigma >= 4
    };
    let eligible: Vec<_> = rings
        .atom_rings()
        .iter()
        .enumerate()
        .filter_map(|(i, atoms)| (!atoms.iter().any(blocked)).then_some(i))
        .collect();
    let systems = ck::find_fused_ring_systems(
        eligible
            .iter()
            .map(|&r| rings.bond_rings()[r].iter().map(|b| b.index())),
    );
    let mut owner = vec![None; graph.atoms.len()];
    let mut changes = vec![false; graph.atoms.len()];
    for (i, block) in blocks.iter().enumerate() {
        for (j, (id, _)) in block.sites.iter().enumerate() {
            owner[id.index()] = Some(i);
            changes[id.index()] = block.seed.is_none_or(|seed| {
                block
                    .forms
                    .iter()
                    .any(|f| f.labels[j] != block.forms[seed].labels[j])
            });
        }
        if let Some(seed) = block.seed {
            for (j, &id) in block.bonds.iter().enumerate() {
                let cyclic = rings.num_bond_rings(id) != 0;
                let original = donor_order(block.forms[seed].increments[j], cyclic);
                if block
                    .forms
                    .iter()
                    .any(|f| donor_order(f.increments[j], cyclic) != original)
                {
                    let bond = &graph.bonds[id.index()];
                    changes[bond.begin().index()] = true;
                    changes[bond.end().index()] = true;
                }
            }
        }
    }
    let mut dependencies = vec![Vec::new(); blocks.len()];
    for (i, system) in systems.iter().enumerate() {
        // A substituent can have many charge assignments without changing
        // a single donor in the shared ring. In that case each region can
        // be projected independently against the input context.
        if !system.iter().any(|&r| {
            rings.atom_rings()[eligible[r]]
                .iter()
                .any(|a| changes[a.index()])
        }) {
            continue;
        }
        if !system.iter().any(|&r| {
            rings.bond_rings()[eligible[r]]
                .iter()
                .any(|b| varying[b.index()])
        }) {
            continue;
        }
        for &r in system {
            for atom in &rings.atom_rings()[eligible[r]] {
                if let Some(block) = owner[atom.index()] {
                    dependencies[block].push(i);
                }
            }
        }
    }
    ck::find_fused_ring_systems(dependencies.into_iter())
}

// A shift among cyclic single/double bonds at fixed atom valences
// preserves each atom's cyclic multiple-bond count. Holding triples and
// exocyclic orders fixed therefore preserves all donor and candidate
// inputs to the default aromaticity model.
fn donor_order(increment: u8, cyclic: bool) -> u8 {
    if cyclic && increment == 1 {
        0
    } else {
        increment
    }
}

fn donor_classes(block: &Block, rings: &ck::RingInfo) -> Vec<Vec<usize>> {
    let cyclic: Vec<_> = block
        .bonds
        .iter()
        .map(|&b| rings.num_bond_rings(b) != 0)
        .collect();
    let mut classes: Vec<Vec<usize>> = Vec::new();
    let mut index = BTreeMap::new();
    for (i, form) in block.forms.iter().enumerate() {
        let fixed: Vec<_> = form
            .increments
            .iter()
            .zip(&cyclic)
            .map(|(&d, &ring)| donor_order(d, ring))
            .collect();
        let class = *index.entry((&form.labels, fixed)).or_insert_with(|| {
            classes.push(Vec::new());
            classes.len() - 1
        });
        classes[class].push(i);
    }
    classes
}

fn project(
    graph: &TopologyBlock,
    blocks: &[Block],
    rings: &ck::RingInfo,
    regions: Vec<usize>,
    limit: usize,
    limits: &Limits,
) -> Result<Factor, Error> {
    let classes: Vec<_> = regions
        .iter()
        .map(|&r| donor_classes(&blocks[r], rings))
        .collect();
    let mut count = 0u128;
    let mut products = Vec::new();
    let mut candidate = Cow::Borrowed(graph);
    for ordinal in 0..product(classes.iter().map(Vec::len)) {
        // Each remaining donor combination contributes at least one drawing.
        // Once the prefix is full its exact length cannot affect decoding.
        if count >= limit as u128 {
            count = limit as u128 + 1;
            break;
        }
        limits.check()?;
        let mut index = ordinal as usize;
        let rows = classes.iter().map(|rows| {
            let row = &rows[index % rows.len()];
            index /= rows.len();
            row.iter().copied()
        });
        let mut choices = product_choices(rows, limits)?;
        if choices.iter().any(|row| row.len() > 1) {
            collapse(&mut candidate, blocks, rings, &regions, &mut choices);
        }
        let size = product(choices.iter().map(Vec::len));
        products.push(Product {
            start: count as usize,
            choices,
        });
        count = count.saturating_add(size);
    }
    Ok(Factor {
        regions,
        products,
        count,
    })
}

fn collapse(
    candidate: &mut Cow<'_, TopologyBlock>,
    blocks: &[Block],
    rings: &ck::RingInfo,
    regions: &[usize],
    choices: &mut [Vec<usize>],
) {
    for (&r, row) in regions.iter().zip(choices.iter()) {
        let block = &blocks[r];
        // Only the borrowed graph is guaranteed to still match the seed.
        if matches!(candidate, Cow::Borrowed(_)) && block.seed == Some(row[0]) {
            continue;
        }
        if block
            .apply(&block.forms[row[0]], candidate.to_mut())
            .is_err()
        {
            return;
        }
    }
    let Ok(perceived) = ck::assign_aromaticity(candidate, rings, &Default::default()) else {
        return;
    };
    for (&r, row) in regions.iter().zip(choices) {
        if row.len() == 1 {
            continue;
        }
        let block = &blocks[r];
        let visible: Vec<_> = block
            .bonds
            .iter()
            .enumerate()
            .filter_map(|(i, b)| {
                (perceived.topology.bonds[b.index()].order() != BondOrder::Aromatic).then_some(i)
            })
            .collect();
        let mut seen = HashSet::new();
        row.retain(|&i| {
            let orders: Vec<_> = visible
                .iter()
                .map(|&j| block.forms[i].increments[j])
                .collect();
            seen.insert(orders)
        });
    }
}
