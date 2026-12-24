//! Share ordered suffixes only after ordinary DFS has demonstrated a large
//! search. The checkpoint owns the live ranking and visit history. A failed
//! attempt drops its private state and leaves DFS at exactly the next path.

use super::super::{
    fingerprint::{ORDER_BITS, ORDERS_PER_BYTE, hash_words},
    rank::Ranking,
};
use super::{BondSearch, Probe, Residual, Search, Seed, initial, start};
use crate::limits::Workspace;
use std::collections::{HashMap, HashSet};

// Performance limits only. None of these bounds truncates the supplier.
const CHECKPOINT: u64 = 16_384;
const NODE_LIMIT: usize = 262_144;
const TILE_LIMIT: u64 = 65_536;

const ORDER_WORDS: usize = 4;
const ORDERS_PER_WORD: usize = u64::BITS as usize / ORDER_BITS;
type PackedOrders = [u64; ORDER_WORDS];

pub(super) fn checkpoint(group: &super::Group) -> u64 {
    let options = group.options;
    if options.kekule_all
        && options.max_structures > 1
        && !options.allow_charge_separation
        && !options.allow_incomplete_octets
        && group.region.edges.len() <= ORDER_WORDS * ORDERS_PER_WORD
    {
        CHECKPOINT
    } else {
        0
    }
}

struct Arc {
    order: u8,
    negative: bool,
    child: usize,
}

struct Node {
    arcs: Vec<Arc>,
    count: u64,
    min: u16,
    max: u16,
    without_negative: bool,
}

impl Node {
    fn empty() -> Self {
        Self {
            arcs: vec![],
            count: 0,
            min: u16::MAX,
            max: 0,
            without_negative: false,
        }
    }
}

const EMPTY: usize = 0;
const LEAF: usize = 1;

struct Diagram<'a> {
    total: i32,
    levels: Vec<HashMap<Residual, usize>>,
    edges: Vec<usize>,
    nodes: Vec<Node>,
    widths: Vec<u64>,
    storage: Workspace<'a>,
}

impl<'a> Diagram<'a> {
    fn new(s: &BondSearch, total: i32, mut storage: Workspace<'a>) -> Option<Self> {
        let level_bytes =
            size_of::<HashMap<Residual, usize>>() + size_of::<usize>() + size_of::<u64>();
        storage.try_grow(
            s.plan.steps.len() * level_bytes + size_of::<u64>() + 2 * size_of::<Node>(),
        )?;
        let edges: Vec<_> = s.plan.steps.iter().map(|step| step.edge).collect();
        let mut widths = vec![0; edges.len() + 1];
        widths[edges.len()] = 1;
        Some(Self {
            storage,
            total,
            levels: (0..edges.len()).map(|_| HashMap::new()).collect(),
            edges,
            widths,
            nodes: vec![
                Node::empty(),
                Node {
                    arcs: vec![],
                    count: 1,
                    min: 0,
                    max: 0,
                    without_negative: true,
                },
            ],
        })
    }

    // First visits construct the diagram in supplier order. A residual
    // determines the ordered suffixes, not their effect on the ranking:
    // evaluate that separately under every prefix that reaches the node.
    fn build(
        &mut self,
        s: &mut BondSearch,
        prefix: Prefix,
        counts: &mut Counts,
    ) -> Option<(usize, bool)> {
        s.group.limits.check().ok()?;
        let k = prefix.k;
        if k == self.edges.len() {
            return Some((LEAF, self.select(s, LEAF, prefix, counts)?));
        }
        let key = match s.probe(k, true) {
            Probe::Impossible => return Some((EMPTY, false)),
            Probe::Explore(key) => key?,
        };
        if let Some(&id) = self.levels[k].get(&key) {
            return Some((id, self.select(s, id, prefix, counts)?));
        }
        let mut capped = false;
        let mut choices = vec![];
        s.choices(k, &mut choices);
        let mut node = Node::empty();
        for order in choices {
            let prev = s.apply(k, &order);
            let negative = s.plan.steps[k].ends.into_iter().any(|i| {
                s.plan.last[i] == k && i32::from(s.state.valence[i]) + s.group.outer(i) < 8
            });
            let next = Prefix {
                k: k + 1,
                budget: prefix.budget - i32::from(order),
                negative: prefix.negative || negative,
            };
            let (child, stop) = self.build(s, next, counts)?;
            s.undo(k, prev);
            let down = &self.nodes[child];
            if down.count == 0 {
                continue;
            }
            node.arcs.push(Arc {
                order,
                negative,
                child,
            });
            node.count = node.count.checked_add(down.count)?;
            node.min = node.min.min(u16::from(order) + down.min);
            node.max = node.max.max(u16::from(order) + down.max);
            node.without_negative |= !negative && down.without_negative;
            if stop {
                capped = true;
                break;
            }
        }
        if self.nodes.len() >= NODE_LIMIT {
            return None;
        }
        self.storage
            .try_grow(size_of::<Node>() + size_of_val(node.arcs.as_slice()))?;
        let id = self.nodes.len();
        // A capped prefix is sufficient to replay the keys up to the stop,
        // but its suffix summary may be incomplete.
        if !capped {
            self.storage
                .try_grow(size_of::<(Residual, usize)>() + key.boundary.len())?;
            self.levels[k].insert(key, id);
        }
        self.widths[k] = self.widths[k].checked_add(node.count)?;
        self.nodes.push(node);
        Some((id, capped))
    }

    fn select(
        &self,
        s: &mut BondSearch,
        node_id: usize,
        prefix: Prefix,
        counts: &mut Counts,
    ) -> Option<bool> {
        let node = &self.nodes[node_id];
        let Prefix {
            k,
            budget,
            negative,
        } = prefix;
        if counts.calls & 1023 == 0 {
            s.group.limits.check().ok()?;
        }
        if counts.calls >= 1 << 26 {
            return None;
        }
        counts.calls += 1;
        let end = counts.position.checked_add(node.count)?;
        if end <= CHECKPOINT || node.count == 0 {
            counts.position = end;
            return Some(false);
        }
        let upcoming = end - counts.position.max(CHECKPOINT);
        // For a completed path, p = budget - suffix order sum is half
        // the missing electron count. Negative p cannot be placed. For
        // p > 0, placement requires exactly p negative sites, so
        // total = 2p + sum(q) = p + the number of positive sites.
        let missing = budget - i32::from(node.max);
        if budget < i32::from(node.min)
            || missing > self.total
            || (missing > 0 && s.collector.ranking.dominated(2 * missing as u32))
        {
            counts.position = end;
            counts.skipped += upcoming;
            return Some(false);
        }
        // Once the preferences settle, p > 0 is dominated. For p = 0
        // a negative site implies charge separation at nonnegative total.
        if (negative || !node.without_negative)
            && s.collector.ranking.can_skip_separated(s.group.options)
        {
            counts.position = end;
            counts.skipped += upcoming;
            return Some(false);
        }
        if k == self.edges.len() {
            counts.position += 1;
            counts.last = counts.position;
            counts.checks += 1;
            if counts.checks > 524_288 {
                return None;
            }
            // A resource failure here can be specific to the two live
            // rankings. Only DFS can report a failure for an uncertified
            // prefix; speculative() checks the original deadline on return.
            return s
                .collector
                .visit(
                    s.group,
                    &s.state.valence,
                    &s.state.orders,
                    s.state.available,
                )
                .ok();
        }
        for arc in &node.arcs {
            let prev = s.apply(k, &arc.order);
            let next = Prefix {
                k: k + 1,
                budget: budget - i32::from(arc.order),
                negative: negative || arc.negative,
            };
            let capped = self.select(s, arc.child, next, counts)?;
            s.undo(k, prev);
            if capped {
                return Some(true);
            }
        }
        Some(false)
    }
}

#[derive(Default)]
struct Counts {
    position: u64,
    last: u64,
    calls: u64,
    checks: u64,
    skipped: u64,
}

struct Prefix {
    k: usize,
    budget: i32,
    negative: bool,
}

impl Diagram<'_> {
    fn words(
        &self,
        node_id: usize,
        k: usize,
        stop: usize,
        word: &mut PackedOrders,
        emit: &mut impl FnMut(usize, &PackedOrders) -> bool,
    ) -> bool {
        if k == stop {
            return emit(node_id, word);
        }
        let edge = self.edges[k];
        let lane = edge / ORDERS_PER_WORD;
        let shift = (edge % ORDERS_PER_WORD) * ORDER_BITS;
        let old = word[lane];
        for arc in &self.nodes[node_id].arcs {
            word[lane] = old | (u64::from(arc.order) << shift);
            if self.words(arc.child, k + 1, stop, word, emit) {
                return true;
            }
        }
        word[lane] = old;
        false
    }

    // A cut caches each distinct suffix once, then combines it with
    // every prefix reaching its node. Count prefixes in reverse postorder:
    // each node is at a single depth, and every retained arc can finish.
    // Thus even a whole level has at most root.count prefixes.
    fn tile_cut(&self, root: usize) -> Option<usize> {
        let mut scratch = self.storage.limits().workspace();
        scratch.try_grow(
            size_of_val(self.widths.as_slice()) + self.nodes.len() * size_of::<(usize, u64)>(),
        )?;
        let mut prefixes = vec![0u64; self.widths.len()];
        let mut visits = vec![(0usize, 0u64); self.nodes.len()];
        visits[root].1 = 1;
        for (id, node) in self.nodes.iter().enumerate().rev() {
            let (k, ways) = visits[id];
            prefixes[k] += ways;
            for arc in &node.arcs {
                visits[arc.child].0 = k + 1;
                visits[arc.child].1 += ways;
            }
        }

        // Minimize records under the cache limit. Stopping at the last
        // queried key may need fewer records than this full traversal.
        self.widths
            .iter()
            .enumerate()
            .filter(|&(_, &width)| width <= TILE_LIMIT)
            .min_by_key(|&(k, &width)| prefixes[k].saturating_add(width))
            .map(|(k, _)| k)
    }

    // Every queried key occurs at least once in this prefix. Exactly one
    // hit per distinct key in aggregate proves none was already claimed,
    // even by a rejected path or a path before the checkpoint. Repeated
    // keys outside this set cannot affect any placement we used.
    fn certify(&self, root: usize, last: u64, wanted: &HashSet<u64>) -> Option<()> {
        if last == 0 {
            return wanted.is_empty().then_some(());
        }
        let cut = self.tile_cut(root)?;
        let limits = self.storage.limits();
        const FILTER_WORDS: usize = 16_384;
        // Each cached node has at least one suffix. The level width counts
        // all suffixes, including those beyond the last requested key.
        let per_suffix = size_of::<PackedOrders>() + size_of::<(usize, Vec<PackedOrders>)>();
        let mut scratch = limits.workspace();
        scratch
            .try_grow(FILTER_WORDS * size_of::<u64>() + self.widths[cut] as usize * per_suffix)?;
        let mut tiles = HashMap::new();
        let mut checked = 0u64;
        let mut hits = 0u64;
        // A clear bit proves absence. A set bit still needs an exact lookup.
        let bit = |key: u64| ((key >> 6) as usize % FILTER_WORDS, 1u64 << (key & 63));
        let mut filter = vec![0u64; FILTER_WORDS];
        for &key in wanted {
            let (slot, mask) = bit(key);
            filter[slot] |= mask;
        }
        let n = self.edges.len().div_ceil(ORDERS_PER_BYTE);
        self.words(root, 0, cut, &mut [0; ORDER_WORDS], &mut |id, head| {
            if limits.check().is_err() {
                return true;
            }
            let suffixes = tiles.entry(id).or_insert_with(|| {
                let mut words = Vec::with_capacity(self.nodes[id].count as usize);
                self.words(
                    id,
                    cut,
                    self.edges.len(),
                    &mut [0; ORDER_WORDS],
                    &mut |_, word| {
                        words.push(*word);
                        false
                    },
                );
                words
            });
            let take = (last - checked).min(suffixes.len() as u64);
            checked += take;
            for tail in &suffixes[..take as usize] {
                // The two-bit fields are disjoint. Boost consumes a padded
                // last word even when the byte length is divisible by eight.
                let mut words = [0; ORDER_WORDS + 1];
                for i in 0..ORDER_WORDS {
                    words[i] = head[i] | tail[i];
                }
                let key = hash_words(n, words[..=n / 8].iter().copied());
                let (slot, mask) = bit(key);
                if filter[slot] & mask != 0 && wanted.contains(&key) {
                    hits += 1;
                }
            }
            checked == last
        });
        (checked == last && hits == wanted.len() as u64).then_some(())
    }
}

pub(super) fn attempt(cur: &BondSearch) -> Option<Ranking> {
    let group = cur.group;
    let state = initial(group).ok()?;
    let n = state.valence.len();
    let m = state.orders.len() as i32;
    let base = state.valence.iter().map(|&v| i32::from(v)).sum::<i32>();
    let available = i32::try_from(state.available).ok()?;
    // This balance is local to the region. group.total_charge covers
    // all conjugated regions and cannot be used for these bounds.
    let total = (0..n).map(|i| group.outer(i)).sum::<i32>() - base + 2 * m - available;
    if available % 2 != 0
        || !(0..=32).contains(&total)
        || (0..n).filter(|&i| group.outer(i) > 4).count() > 32
        || state.valence.iter().enumerate().any(|(i, &v)| {
            v > 4
                || !(4..=7).contains(&group.outer(i))
                || (group.outer(i) > 4 && group.outer(i) + i32::from(v) < 7)
        })
    {
        return None;
    }
    // With neutral_left, sites with four outer electrons close at valence
    // four. The remaining sites have provisional q = outer + valence - 8
    // in -1..=1. Thus 2p = total - sum(q) <= 64, with at most 32 active
    // sites: neither the mask range error nor the >32-site case can occur.
    let budget = 4 * n as i32 - base + 2 * m - available / 2;
    // The original search, including its memoized branches, stays live
    // until replay proves it can replace the ranking.
    let mut storage = group.limits.workspace();
    storage.try_grow(cur.collector.ranking.clone_bytes(group))?;
    // New distance rows must be dropped before speculative() refunds
    // this attempt. Reuse the rows already paid for by DFS.
    let replay_group = super::Group {
        distances: group.distances.clone(),
        ..*group
    };
    let mut s = start(
        &replay_group,
        state,
        Seed::General,
        cur.collector.for_replay(),
    );
    if !s.plan.neutral_left || s.plan.steps.len() != group.region.edges.len() {
        return None;
    }
    let mut diagram = Diagram::new(&s, total, storage)?;
    // Keep the ranking, not its visit history. The replay check includes the
    // entire prefix and rejects any new key already seen before the checkpoint.
    let mut counts = Counts::default();
    let (root, capped) = diagram.build(
        &mut s,
        Prefix {
            k: 0,
            budget,
            negative: false,
        },
        &mut counts,
    )?;
    if counts.position < CHECKPOINT
        || counts.position - CHECKPOINT != counts.skipped + counts.checks
        || counts.position > diagram.nodes[root].count
        || (counts.position < diagram.nodes[root].count && !capped)
    {
        return None;
    }
    diagram.certify(root, counts.last, &s.collector.visited)?;
    Some(s.collector.ranking)
}
