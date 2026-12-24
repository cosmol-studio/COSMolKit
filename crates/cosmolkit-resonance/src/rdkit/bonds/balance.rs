//! Necessary conditions on the unassigned edges of a bond prefix.
//! On each bipartite component of those edges, the two color classes
//! receive the same sum of increments. Their demand intervals must overlap.

use super::{Group, Plan};

#[derive(Clone, Copy, Default)]
struct Demand {
    min: i32,
    max: i32,
}

impl Demand {
    fn remaining(self, assigned: u8) -> Self {
        Self {
            min: (self.min - i32::from(assigned)).max(0),
            max: self.max - i32::from(assigned),
        }
    }

    fn add(&mut self, other: Self) {
        self.min += other.min;
        self.max += other.max;
    }
}

#[derive(Default)]
struct Component {
    fixed: [Demand; 2],
    live: Vec<(usize, usize)>,
}

pub(super) struct Balance {
    cuts: Vec<Vec<Component>>,
    limits: Vec<Demand>,
}

impl Balance {
    pub fn new(plan: &Plan, group: &Group, base: &[u8]) -> Self {
        let region = group.region;
        let n = region.atoms.len();
        let limits: Vec<_> = (0..n)
            .map(|i| {
                let outer = group.outer(i);
                let target = if outer > 4 {
                    6
                } else if plan.neutral_left {
                    8
                } else {
                    7
                };
                Demand {
                    min: target - outer,
                    max: 4.min(9 - outer),
                }
            })
            .collect();
        let mut cuts: Vec<Vec<Component>> = (0..plan.steps.len()).map(|_| Vec::new()).collect();
        let mut colors = vec![None; n];
        let mut stack = Vec::new();
        for (k, cut) in cuts.iter_mut().enumerate().skip(1) {
            colors.fill(None);
            // Removing one edge affects only components touching its ends.
            for root in plan.steps[k - 1].ends {
                if plan.last[root] < k || colors[root].is_some() {
                    continue;
                }
                let mut component = Component::default();
                let mut bipartite = true;
                colors[root] = Some(0);
                stack.push((root, 0));
                while let Some((i, side)) = stack.pop() {
                    let mut touched = false;
                    for p in &region.adjacent[i] {
                        if plan.position[p.edge] < k {
                            touched = true;
                            continue;
                        }
                        if let Some(color) = colors[p.other] {
                            bipartite &= color != side;
                        } else {
                            colors[p.other] = Some(1 - side);
                            stack.push((p.other, 1 - side));
                        }
                    }
                    if touched {
                        component.live.push((i, side));
                    } else {
                        component.fixed[side].add(limits[i].remaining(base[i]));
                    }
                }
                if bipartite {
                    cut.push(component);
                }
            }
        }
        Self { cuts, limits }
    }

    pub fn permits(&self, k: usize, valence: &[u8]) -> bool {
        self.cuts[k].iter().all(|part| {
            let mut sums = part.fixed;
            for &(i, side) in &part.live {
                sums[side].add(self.limits[i].remaining(valence[i]));
            }
            sums[0].min <= sums[1].max && sums[1].min <= sums[0].max
        })
    }
}
