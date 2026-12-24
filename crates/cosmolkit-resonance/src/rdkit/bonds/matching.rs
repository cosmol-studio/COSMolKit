//! A flip on an even cycle of unit-capacity sites preserves every incident
//! sum. The supplier visits a single on the earliest edge first. Only use
//! this cut when a single witness suffices and each unit site must match.

use crate::{graph::Region, limits::Workspace};
use std::ops::RangeInclusive;

struct Pattern {
    last: usize,
    active: RangeInclusive<usize>,
    // (position, edge) for each earlier double in this matching.
    prior: Vec<(usize, usize)>,
}

#[derive(Default)]
pub(super) struct Matchings {
    patterns: Vec<Pattern>,
}

impl Matchings {
    pub fn new(
        region: &Region,
        order: &[usize],
        unit: &[bool],
        storage: &mut Workspace<'_>,
    ) -> Self {
        let n = region.atoms.len();
        if order.len() < n {
            return Self::default();
        }
        let mut rank = vec![0; order.len()];
        for (k, &e) in order.iter().enumerate() {
            rank[e] = k;
        }
        let mut patterns = Vec::new();
        let mut parent = vec![None; n];
        let mut queue = Vec::new();
        for (k, &e) in order.iter().enumerate() {
            let [start, end] = region.edges[e].ends;
            if !unit[start] || !unit[end] {
                continue;
            }
            // Seek one path using only later edges. Not finding an odd
            // path just leaves both drawings in the search.
            parent.fill(None);
            queue.clear();
            queue.push(start);
            let mut cursor = 0;
            while cursor < queue.len() && parent[end].is_none() {
                let i = queue[cursor];
                cursor += 1;
                for p in &region.adjacent[i] {
                    if rank[p.edge] > k
                        && p.other != start
                        && parent[p.other].is_none()
                        && unit[p.other]
                    {
                        parent[p.other] = Some((i, p.edge));
                        queue.push(p.other);
                    }
                }
            }
            if parent[end].is_none() {
                continue;
            }
            let mut matched = vec![e];
            let mut sealed = [true; 2];
            let mut length = 0;
            let mut i = end;
            while let Some((j, edge)) = parent[i] {
                if i != end {
                    sealed[length % 2] &= region.adjacent[i].len() == 2;
                }
                if length % 2 == 1 {
                    matched.push(edge);
                }
                length += 1;
                i = j;
            }
            if length % 2 == 0 {
                continue;
            }
            // If one color has no other exits and must be matched, choosing
            // e saturates both colors internally. Otherwise wait until the
            // entire alternating matching has actually been observed.
            if sealed.contains(&true) {
                matched.truncate(1);
            }
            matched.sort_unstable_by_key(|&edge| rank[edge]);
            let last = matched.pop().unwrap();
            // Each pattern is an independent pruning opportunity.
            let bytes = size_of::<Pattern>() + matched.len() * size_of::<(usize, usize)>();
            if storage.try_grow(bytes).is_none() {
                break;
            }
            patterns.push(Pattern {
                last,
                active: k + 1..=rank[last],
                prior: matched.into_iter().map(|edge| (rank[edge], edge)).collect(),
            });
        }
        Self { patterns }
    }

    pub fn excludes_double(&self, edge: usize, is_double: impl Fn(usize) -> bool) -> bool {
        self.patterns
            .iter()
            .any(|p| p.last == edge && p.prior.iter().all(|&(_, e)| is_double(e)))
    }

    // One bit per outstanding pattern suffices: once any required double
    // is absent, no continuation can complete that matching. The position
    // counts assigned edges, including across steps that add none.
    pub fn history(
        &self,
        assigned: usize,
        is_double: impl Fn(usize) -> bool,
    ) -> impl Iterator<Item = bool> {
        self.patterns
            .iter()
            .filter(move |p| p.active.contains(&assigned))
            .map(move |p| {
                p.prior
                    .iter()
                    .take_while(|&&(k, _)| k < assigned)
                    .all(|&(_, e)| is_double(e))
            })
    }
}
