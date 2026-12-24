//! Ordered, reversible DFS. A repeated residual shares an ordered list of
//! decisions and their successors. Every complete path reaches its own consumer.

use crate::{
    Error,
    limits::{Limits, Workspace},
};
use std::{collections::HashMap, hash::Hash, ops::ControlFlow};

pub(crate) enum Probe<K> {
    Impossible,
    Explore(Option<K>),
}

pub(crate) trait Search {
    type Choice;
    type Undo;
    type Key: Eq + Hash;

    // At a fixed depth, equal keys must give the same ordered choices
    // and the same residual after each choice, independent of past results.
    fn probe(&mut self, depth: usize, memoize: bool) -> Probe<Self::Key>;
    // Append in visit order. The previous entries belong to ancestors.
    fn choices(&self, depth: usize, out: &mut Vec<Self::Choice>);
    // Heap data owned by one memoized key and its choices, excluding the
    // inline records the traversal accounts for.
    fn cache_payload(key: &Self::Key, choices: &[Self::Choice]) -> usize;
    fn apply(&mut self, depth: usize, choice: &Self::Choice) -> Self::Undo;
    fn undo(&mut self, depth: usize, previous: Self::Undo);
    fn complete(&mut self) -> Result<ControlFlow<()>, Error>;
}

struct Branch<C> {
    choice: C,
    child: Option<usize>,
}

// Uncached alternatives belong to the open path. Cached alternatives
// live in the traversal's arena and can be reached from multiple parents.
#[derive(Clone, Copy)]
enum Cursor {
    Pending { start: usize },
    Shared { node: usize, branch: usize },
}

struct Frame<U> {
    cursor: Cursor,
    previous: U,
    reached_leaf: bool,
}

pub(crate) struct Traversal<'a, K, C> {
    depth: usize,
    index: Vec<HashMap<K, usize>>,
    nodes: Vec<Vec<Branch<C>>>,
    visited: usize,
    retained: usize,
    storage: Workspace<'a>,
}

impl<'a, K: Eq + Hash, C> Traversal<'a, K, C> {
    pub fn new(depth: usize, limits: &'a Limits) -> Self {
        Self {
            depth,
            index: Vec::new(),
            nodes: Vec::new(),
            visited: 0,
            retained: 0,
            storage: limits.workspace(),
        }
    }

    fn reserve_node<S: Search<Key = K, Choice = C>>(&mut self, key: &K, choices: &[C]) -> bool {
        let mut bytes = size_of::<(K, usize)>()
            + size_of::<Vec<Branch<C>>>()
            + choices.len() * size_of::<Branch<C>>()
            + S::cache_payload(key, choices);
        if self.index.is_empty() {
            bytes = bytes.saturating_add(self.depth.saturating_mul(size_of::<HashMap<K, usize>>()));
        }
        self.storage.try_grow(bytes).is_some()
    }

    fn expand<S: Search<Key = K, Choice = C>>(
        &mut self,
        search: &mut S,
        k: usize,
        pending: &mut Vec<C>,
    ) -> Option<Cursor> {
        self.visited += 1;
        let Probe::Explore(key) = search.probe(k, self.visited >= 512) else {
            return None;
        };
        if let Some(key) = &key
            && let Some(&node) = self.index.get(k).and_then(|map| map.get(key))
        {
            return Some(Cursor::Shared { node, branch: 0 });
        }
        let start = pending.len();
        search.choices(k, pending);
        // Charge both keys and branches to the cache. Exhaustion only
        // disables new entries; the stack still visits every choice.
        let cost = 1 + (pending.len() - start);
        if let Some(key) = key
            && self.retained + cost <= 262_144
            && self.reserve_node::<S>(&key, &pending[start..])
        {
            if self.index.is_empty() {
                self.index.resize_with(self.depth, HashMap::new);
            }
            self.retained += cost;
            let node = self.nodes.len();
            self.nodes.push(
                pending
                    .drain(start..)
                    .map(|choice| Branch {
                        choice,
                        child: None,
                    })
                    .collect(),
            );
            self.index[k].insert(key, node);
            Some(Cursor::Shared { node, branch: 0 })
        } else {
            pending[start..].reverse();
            Some(Cursor::Pending { start })
        }
    }

    fn descend<S: Search<Key = K, Choice = C>>(
        &mut self,
        search: &mut S,
        stack: &[Frame<S::Undo>],
        pending: &mut Vec<C>,
    ) -> Option<Cursor> {
        let parent = stack.last().map(|p| p.cursor);
        if let Some(Cursor::Shared { node, branch }) = parent
            && let Some(child) = self.nodes[node][branch].child
        {
            return Some(Cursor::Shared {
                node: child,
                branch: 0,
            });
        }
        let cursor = self.expand(search, stack.len(), pending)?;
        if let (Some(Cursor::Shared { node, branch }), Cursor::Shared { node: child, .. }) =
            (parent, cursor)
        {
            self.nodes[node][branch].child = Some(child);
        }
        Some(cursor)
    }

    fn apply<S: Search<Key = K, Choice = C>>(
        &self,
        search: &mut S,
        k: usize,
        cursor: Cursor,
        pending: &mut Vec<C>,
    ) -> Option<S::Undo> {
        match cursor {
            Cursor::Shared { node, branch } => self.nodes[node]
                .get(branch)
                .map(|edge| search.apply(k, &edge.choice)),
            Cursor::Pending { start } => {
                (pending.len() > start).then(|| search.apply(k, &pending.pop().unwrap()))
            }
        }
    }

    // Prune a shared choice only after exhausting its subtree without reaching
    // a raw leaf. Filtering, early termination and errors cannot prove it dead.
    pub fn run<S: Search<Key = K, Choice = C>>(&mut self, search: &mut S) -> Result<bool, Error> {
        let mut stack = Vec::with_capacity(self.depth);
        let mut pending = Vec::new();
        let mut steps = 0u32;
        loop {
            if steps & 1023 == 0 {
                self.storage.limits().check()?;
            }
            steps = steps.wrapping_add(1);
            let k = stack.len();
            let mut reached = k == self.depth;
            if reached {
                if search.complete()?.is_break() {
                    return Ok(true);
                }
            } else if let Some(cursor) = self.descend(search, &stack, &mut pending)
                && let Some(previous) = self.apply(search, k, cursor, &mut pending)
            {
                stack.push(Frame {
                    cursor,
                    previous,
                    reached_leaf: false,
                });
                continue;
            }
            while let Some(mut parent) = stack.pop() {
                let depth = stack.len();
                search.undo(depth, parent.previous);
                parent.reached_leaf |= reached;
                if let Cursor::Shared { node, branch } = &mut parent.cursor {
                    if reached {
                        *branch += 1;
                    } else {
                        // Preserve visit order: the next choice slides into this slot.
                        self.nodes[*node].remove(*branch);
                    }
                }
                if let Some(previous) = self.apply(search, depth, parent.cursor, &mut pending) {
                    parent.previous = previous;
                    stack.push(parent);
                    break;
                }
                reached = parent.reached_leaf;
            }
            if stack.is_empty() {
                return Ok(reached);
            }
        }
    }
}
