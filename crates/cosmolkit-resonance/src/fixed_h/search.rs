//! Enumerate a single exact layer at a time. A policy assigns each allowed
//! atomic state a nonnegative octet cost; it decides which layers to visit
//! and how to compare complete drawings. No preference enters the DFS cache.

use super::{Error, Form, Label, Region, Site};
use crate::{
    graph::Port,
    limits::{Limits, Workspace},
    traversal::{Probe, Search, Traversal},
};
use std::{cmp::Reverse, ops::ControlFlow};

#[derive(Clone, Copy, Default, PartialEq, Eq, Hash)]
struct Budget {
    deviation: i32,
    positive: i32,
    negative: i32,
    radicals: i32,
}

impl Budget {
    fn zip(self, other: Self, op: impl Fn(i32, i32) -> i32) -> Self {
        Self {
            deviation: op(self.deviation, other.deviation),
            positive: op(self.positive, other.positive),
            negative: op(self.negative, other.negative),
            radicals: op(self.radicals, other.radicals),
        }
    }

    fn covers(self, other: Self) -> bool {
        self.deviation >= other.deviation
            && self.positive >= other.positive
            && self.negative >= other.negative
            && self.radicals >= other.radicals
    }
}

struct State {
    label: Label,
    cost: Budget,
}

struct Step<'a> {
    atom: usize,
    forward: Vec<Port>,
    boundary: Option<(Vec<usize>, Workspace<'a>)>,
    states: Vec<State>,
    // Componentwise bounds including this site. Only necessary conditions:
    // the states attaining the different extrema need not be compatible.
    min: Budget,
    max: Budget,
}

pub(super) struct Layers<'a> {
    search: SiteSearch<'a>,
    traversal: Traversal<'a, (Budget, u64), Choice>,
    charge: i32,
    radicals: i32,
}

impl<'a> Layers<'a> {
    pub fn new(
        region: &Region,
        sites: &[Site],
        limits: &'a Limits,
        cost: impl Fn(Site, Label, i32) -> Option<i32>,
    ) -> Option<Self> {
        let charge = sites.iter().map(|s| s.seed.charge).sum();
        let radicals = sites.iter().map(|s| s.seed.radicals).sum::<i32>();
        let mut steps = plan(region, limits);
        let mut capacity = vec![0; sites.len()];
        let mut min = Budget::default();
        let mut max = Budget::default();
        for step in steps.iter_mut().rev() {
            let i = step.atom;
            let site = sites[i];
            let available = 2 * region.adjacent[i].len() as i32;
            for shell in site.sigma..=site.capacity {
                for r in 0..=radicals.min(shell - site.sigma) {
                    let cap = shell - site.sigma - r;
                    for increment in 0..=cap.min(available) {
                        let label = Label {
                            increment,
                            charge: site.outer + site.sigma + increment + r - 2 * shell,
                            radicals: r,
                        };
                        if let Some(deviation) = cost(site, label, shell) {
                            step.states.push(State {
                                label,
                                cost: Budget {
                                    deviation,
                                    positive: label.charge.max(0),
                                    negative: (-label.charge).max(0),
                                    radicals: r,
                                },
                            });
                            capacity[i] = capacity[i].max(increment);
                        }
                    }
                }
            }
            let costs = step.states.iter().map(|s| s.cost);
            min = min.zip(costs.clone().reduce(|a, b| a.zip(b, i32::min))?, |a, b| {
                a + b
            });
            max = max.zip(costs.reduce(|a, b| a.zip(b, i32::max))?, |a, b| a + b);
            step.min = min;
            step.max = max;
        }
        Some(Self {
            charge,
            radicals,
            search: SiteSearch {
                limits,
                steps,
                capacity,
                current: Form {
                    labels: sites.iter().map(|s| s.seed).collect(),
                    increments: vec![0; region.edges.len()],
                },
                used: vec![0; sites.len()],
                budget: Budget::default(),
                forms: Vec::new(),
            },
            traversal: Traversal::new(sites.len(), limits),
        })
    }

    pub fn deviations(&self) -> std::ops::RangeInclusive<i32> {
        let first = &self.search.steps[0];
        first.min.deviation..=first.max.deviation
    }

    pub fn spans(&self) -> std::ops::RangeInclusive<i32> {
        let first = &self.search.steps[0];
        let pos = self.charge.max(0);
        let neg = (-self.charge).max(0);
        let least = 0
            .max(first.min.positive - pos)
            .max(first.min.negative - neg);
        let most = (first.max.positive - pos).min(first.max.negative - neg);
        least..=most
    }

    // Charge span counts pairs beyond the region's net charge.
    pub fn collect(&mut self, deviation: i32, span: i32) -> Result<Vec<Form>, Error> {
        self.search.budget = Budget {
            deviation,
            positive: self.charge.max(0) + span,
            negative: (-self.charge).max(0) + span,
            radicals: self.radicals,
        };
        self.traversal.run(&mut self.search)?;
        Ok(std::mem::take(&mut self.search.forms))
    }
}

fn plan<'a>(region: &Region, limits: &'a Limits) -> Vec<Step<'a>> {
    let mut remaining: Vec<_> = region.adjacent.iter().map(Vec::len).collect();
    let n = remaining.len();
    let mut steps = Vec::with_capacity(n);
    let mut first = vec![n; n];
    for k in 0..n {
        let atom = (0..n)
            .filter(|&i| remaining[i] != usize::MAX)
            .min_by_key(|&i| (remaining[i], Reverse(region.adjacent[i].len())))
            .unwrap();
        remaining[atom] = usize::MAX;
        let mut forward = Vec::new();
        for &p in &region.adjacent[atom] {
            if remaining[p.other] != usize::MAX {
                first[p.other] = first[p.other].min(k);
                remaining[p.other] -= 1;
                forward.push(p);
            }
        }
        steps.push(Step {
            atom,
            forward,
            boundary: Some((Vec::new(), limits.workspace())),
            states: Vec::new(),
            min: Budget::default(),
            max: Budget::default(),
        });
    }
    for k in 0..n {
        let i = steps[k].atom;
        for step in steps.iter_mut().take(k + 1).skip(first[i] + 1) {
            // Memoization needs the entire frontier, four bits per site.
            // Discard an unusable key rather than keeping a partial one.
            if let Some((boundary, storage)) = &mut step.boundary {
                if boundary.len() < 16 && storage.try_grow(size_of::<usize>()).is_some() {
                    boundary.push(i);
                } else {
                    step.boundary = None;
                }
            }
        }
    }
    steps
}

struct SiteSearch<'a> {
    limits: &'a Limits,
    steps: Vec<Step<'a>>,
    capacity: Vec<i32>,
    used: Vec<i32>,
    current: Form,
    budget: Budget,
    forms: Vec<Form>,
}

struct Choice {
    label: Label,
    remaining: Budget,
    increments: Box<[u8]>,
}

impl SiteSearch<'_> {
    // Recursion is local to the forward bonds of one main-group site.
    fn distribute(
        &self,
        step: &Step<'_>,
        label: Label,
        remaining: Budget,
        need: i32,
        partial: &mut Vec<u8>,
        out: &mut Vec<Choice>,
    ) {
        let j = partial.len();
        let Some(&port) = step.forward.get(j) else {
            if need == 0 {
                out.push(Choice {
                    label,
                    remaining,
                    increments: partial.as_slice().into(),
                });
            }
            return;
        };
        let low = (need - 2 * (step.forward.len() - 1 - j) as i32).max(0);
        let high = 2
            .min(need)
            .min(self.capacity[port.other] - self.used[port.other]);
        for d in low..=high {
            partial.push(d as u8);
            self.distribute(step, label, remaining, need - d, partial, out);
            partial.pop();
        }
    }
}

impl Search for SiteSearch<'_> {
    type Choice = Choice;
    type Undo = Budget;
    type Key = (Budget, u64);

    fn cache_payload(_: &Self::Key, choices: &[Choice]) -> usize {
        choices.iter().map(|choice| choice.increments.len()).sum()
    }

    fn probe(&mut self, k: usize, memoize: bool) -> Probe<Self::Key> {
        let step = &self.steps[k];
        if !self.budget.covers(step.min) || !step.max.covers(self.budget) {
            return Probe::Impossible;
        }
        // At fixed depth, only the remaining budget and the bond-order
        // increments already paid into unassigned sites affect future choices.
        let Some((boundary, _)) = step.boundary.as_ref().filter(|_| memoize) else {
            return Probe::Explore(None);
        };
        let mut key = 0u64;
        for &i in boundary {
            if !(0..16).contains(&self.used[i]) {
                return Probe::Explore(None);
            }
            key = key << 4 | self.used[i] as u64;
        }
        Probe::Explore(Some((self.budget, key)))
    }

    fn choices(&self, k: usize, out: &mut Vec<Choice>) {
        let step = &self.steps[k];
        let used = self.used[step.atom];
        let mut partial = Vec::new();
        for state in &step.states {
            let need = state.label.increment - used;
            if need < 0 || need > 2 * step.forward.len() as i32 || !self.budget.covers(state.cost) {
                continue;
            }
            let rest = self.budget.zip(state.cost, |a, b| a - b);
            if k + 1 == self.steps.len() && rest != Budget::default() {
                continue;
            }
            self.distribute(step, state.label, rest, need, &mut partial, out);
        }
    }

    fn apply(&mut self, k: usize, choice: &Choice) -> Budget {
        let step = &self.steps[k];
        self.current.labels[step.atom] = choice.label;
        for (p, &d) in step.forward.iter().zip(&choice.increments) {
            self.current.increments[p.edge] = d;
            self.used[p.other] += i32::from(d);
        }
        std::mem::replace(&mut self.budget, choice.remaining)
    }

    fn undo(&mut self, k: usize, previous: Budget) {
        for p in &self.steps[k].forward {
            self.used[p.other] -= i32::from(self.current.increments[p.edge]);
        }
        self.budget = previous;
    }

    fn complete(&mut self) -> Result<ControlFlow<()>, Error> {
        // Every edge belongs to just one step. A final charge, increment
        // and radical count determine the shell, so no two paths coincide.
        let bytes = size_of::<Form>()
            + size_of_val(self.current.labels.as_slice())
            + self.current.increments.len();
        self.limits.charge(bytes, "fixed-H candidates")?;
        self.forms.push(self.current.clone());
        Ok(ControlFlow::Continue(()))
    }
}
