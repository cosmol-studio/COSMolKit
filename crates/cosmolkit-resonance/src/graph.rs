use crate::{
    Error,
    limits::{Limits, Workspace},
};
use cosmolkit_model::{AtomId, BondId, BondOrder, TopologyBlock};
use std::{cell::OnceCell, rc::Rc};

pub(crate) const ORDERS: [BondOrder; 3] = [BondOrder::Single, BondOrder::Double, BondOrder::Triple];

pub(crate) fn increment(order: BondOrder) -> Option<u8> {
    ORDERS.iter().position(|&o| o == order).map(|i| i as u8)
}

// Each policy supplies a mobile-bond mask. Only the region boundary maps
// local indices back to molecule IDs.
#[derive(Default)]
pub(crate) struct Region {
    pub atoms: Vec<AtomId>,
    pub edges: Vec<Edge>,
    pub adjacent: Vec<Vec<Port>>,
}

pub(crate) struct Edge {
    pub bond: BondId,
    pub ends: [usize; 2],
}

#[derive(Clone, Copy)]
pub(crate) struct Port {
    pub edge: usize,
    pub other: usize,
}

pub(crate) fn regions(graph: &TopologyBlock, mobile: &[bool]) -> Vec<Region> {
    let mut membership = vec![None; graph.atoms.len()];
    let mut groups = Vec::new();
    let mut stack = Vec::new();
    for atom in &graph.atoms {
        let root = atom.id().index();
        if membership[root].is_some()
            || !graph
                .adjacency
                .neighbors_of(root)
                .iter()
                .any(|p| mobile[p.bond.index()])
        {
            continue;
        }
        let group = groups.len();
        groups.push(Region::default());
        membership[root] = Some(group);
        stack.push(root);
        while let Some(i) = stack.pop() {
            for p in graph.adjacency.neighbors_of(i) {
                if mobile[p.bond.index()] && membership[p.atom_index].is_none() {
                    membership[p.atom_index] = Some(group);
                    stack.push(p.atom_index);
                }
            }
        }
    }
    let mut local = vec![0; graph.atoms.len()];
    for (i, group) in membership.iter().enumerate() {
        if let Some(g) = group {
            local[i] = groups[*g].atoms.len();
            groups[*g].atoms.push(graph.atoms[i].id());
        }
    }
    let mut edge_index = vec![0; graph.bonds.len()];
    for b in &graph.bonds {
        if mobile[b.id().index()] {
            let i = b.begin().index();
            let region = &mut groups[membership[i].expect("mobile endpoint")];
            edge_index[b.id().index()] = region.edges.len();
            region.edges.push(Edge {
                bond: b.id(),
                ends: [local[i], local[b.end().index()]],
            });
        }
    }
    for region in &mut groups {
        region.adjacent = region
            .atoms
            .iter()
            .map(|id| {
                graph
                    .adjacency
                    .neighbors_of(id.index())
                    .iter()
                    .filter(|p| mobile[p.bond.index()])
                    .map(|p| Port {
                        edge: edge_index[p.bond.index()],
                        other: local[p.atom_index],
                    })
                    .collect()
            })
            .collect();
    }
    groups
}

struct DistanceRow<'a> {
    values: Vec<u32>,
    _storage: Workspace<'a>,
}

// Clones share populated rows and their reservations. A miss fills only
// the requesting cache, so discarded replay cannot grow the DFS cache.
#[derive(Clone)]
pub(crate) struct ChargeDistances<'a> {
    graph: &'a TopologyBlock,
    atoms: &'a [AtomId],
    limits: &'a Limits,
    rows: Vec<OnceCell<Rc<DistanceRow<'a>>>>,
}

impl<'a> ChargeDistances<'a> {
    pub(crate) fn new(graph: &'a TopologyBlock, region: &'a Region, limits: &'a Limits) -> Self {
        Self {
            graph,
            atoms: &region.atoms,
            limits,
            rows: vec![OnceCell::new(); region.atoms.len()],
        }
    }

    fn row(&self, i: usize) -> Result<&[u32], Error> {
        let cell = &self.rows[i];
        if let Some(row) = cell.get() {
            return Ok(&row.values);
        }
        let storage = self.limits.reserve(
            self.graph.atoms.len().saturating_mul(size_of::<u32>()),
            "charge distances",
        )?;
        let row = cell.get_or_init(|| {
            Rc::new(DistanceRow {
                values: distances(self.graph, self.atoms[i].index()),
                _storage: storage,
            })
        });
        Ok(&row.values)
    }

    // Visit each unordered pair of charged sites once, fetching its source
    // row outside the inner loop. Row offsets are molecule IDs, not local IDs.
    pub(crate) fn for_each_pair(
        &self,
        charges: impl Iterator<Item = (usize, i32)>,
        mut visit: impl FnMut(bool, u32),
    ) -> Result<(), Error> {
        let mut targets = Vec::new();
        for (i, q) in charges {
            if q == 0 {
                continue;
            }
            let source = self.atoms[i].index();
            if !targets.is_empty() {
                let row = self.row(i)?;
                for &(target, positive) in &targets {
                    visit(positive == (q > 0), row[target]);
                }
            }
            targets.push((source, q > 0));
        }
        Ok(())
    }
}

// The shortest path can leave the mobile region.
fn distances(graph: &TopologyBlock, source: usize) -> Vec<u32> {
    let mut dist = vec![u32::MAX; graph.atoms.len()];
    let mut queue = vec![source];
    dist[source] = 0;
    let mut cursor = 0;
    while cursor < queue.len() {
        let i = queue[cursor];
        cursor += 1;
        for p in graph.adjacency.neighbors_of(i) {
            if dist[p.atom_index] == u32::MAX {
                dist[p.atom_index] = dist[i] + 1;
                queue.push(p.atom_index);
            }
        }
    }
    dist
}
