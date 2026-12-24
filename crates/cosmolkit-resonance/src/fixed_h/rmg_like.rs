//! Contributor selection inspired by RMG-Py molecule/filtration.py
//! (91884b4d). The inputs are local fixed-H assignments, not RMG reaction
//! paths. Selection needs every indexed Kekulé placement to identify new
//! multiple-bond sites. Aromatic projection follows selection.

use super::{Error, Form, Label, Region, Site, search::Layers};
use crate::graph::ChargeDistances;
use cosmolkit_model::TopologyBlock;
use std::cmp::Reverse;

// Pauling values in hundredths from RMG-Py PeriodicSystem. Only elements
// with a weight can participate; other atoms and their bonds stay fixed.
fn electronegativity(z: u8) -> Option<i32> {
    Some(match z {
        6 => 255,
        7 => 304,
        8 => 344,
        9 => 398,
        14 => 190,
        15 => 219,
        16 => 258,
        17 => 316,
        35 => 296,
        53 => 266,
        _ => return None,
    })
}

pub(super) fn capacity(z: u8) -> Option<i32> {
    electronegativity(z)?;
    Some(match z {
        15 => 5,
        16 => 6,
        _ => 4,
    })
}

fn deviation(site: Site, label: Label, shell: i32) -> Option<i32> {
    let r = label.radicals;
    let pairs = shell - site.sigma - label.increment - r;
    let electrons = 2 * shell - r;
    // Allow sulfur with at most one lone pair to expand. The native
    // main-group model also accepts a ten-electron phosphorus shell.
    let target = match site.element {
        16 if pairs <= 1 => 12,
        15 => 10,
        _ => 8,
    };
    let mut cost = (8..=target)
        .step_by(2)
        .map(|n| (n - electrons).abs())
        .min()?;
    if r >= 2 && matches!((site.element, pairs), (7, 0) | (8 | 16, 0..=2)) {
        cost += 3;
    }
    Some(cost)
}

pub(super) fn select(
    graph: &TopologyBlock,
    region: &Region,
    sites: &[Site],
    limits: &crate::limits::Limits,
) -> Result<Vec<Form>, Error> {
    let mut search = Layers::new(region, sites, limits, deviation).ok_or(Error::Infeasible)?;
    let sulfur_pairs: Vec<_> = region
        .edges
        .iter()
        .enumerate()
        .filter_map(|(i, e)| e.ends.iter().all(|&j| sites[j].element == 16).then_some(i))
        .collect();

    // The site sum bounds the final deviation from below. A sulfur triple
    // costs one more, so a later site layer can still tie or beat the first.
    let mut best = (i32::MAX, i32::MAX);
    let mut candidates = Vec::new();
    for cost in search.deviations() {
        if cost > best.0 {
            break;
        }
        for span in search.spans() {
            if cost == best.0 && span > best.1 + 1 {
                break;
            }
            for form in search.collect(cost, span)? {
                if form.cumulated_aromatic(region, sites) {
                    continue;
                }
                let triples = sulfur_pairs
                    .iter()
                    .filter(|&&i| form.increments[i] == 2)
                    .count();
                let total = cost + triples as i32;
                best = best.min((total, span));
                if total == best.0 {
                    candidates.push((total, span, form));
                }
            }
        }
    }
    // Release the traversal cache before allocating proximity scores.
    drop(search);
    let mut base = Vec::new();
    let mut extra = Vec::new();
    for (cost, span, form) in candidates {
        if cost == best.0 {
            if span == best.1 {
                base.push(form);
            } else if span == best.1 + 1 {
                extra.push(form);
            }
        }
    }
    let stabilization = Stabilization {
        region,
        sites,
        distances: ChargeDistances::new(graph, region, limits),
        limits,
    };
    if !extra.is_empty() {
        // Compare against the union of the entire minimum layer, before
        // either layer is filtered or any extra contributor is admitted.
        let mut radicals = vec![false; sites.len()];
        let mut multiple = vec![false; region.edges.len()];
        for form in &base {
            for (seen, label) in radicals.iter_mut().zip(&form.labels) {
                *seen |= label.radicals > 0;
            }
            for (seen, &d) in multiple.iter_mut().zip(&form.increments) {
                *seen |= d > 0;
            }
        }
        for i in sulfur_pairs {
            multiple[i] = true;
        }
        extra.retain(|f| {
            f.labels
                .iter()
                .zip(&radicals)
                .any(|(l, &seen)| l.radicals > 0 && !seen)
                || f.increments
                    .iter()
                    .zip(&multiple)
                    .any(|(&d, &seen)| d > 0 && !seen)
        });
        stabilization.retain(&mut base, false)?;
        stabilization.retain(&mut extra, true)?;
        base.extend(extra);
    }
    if best.1 > 0 {
        stabilization.retain(&mut base, false)?;
    }
    Ok(base)
}

struct Stabilization<'a> {
    region: &'a Region,
    sites: &'a [Site],
    distances: ChargeDistances<'a>,
    limits: &'a crate::limits::Limits,
}

impl Stabilization<'_> {
    fn retain(&self, forms: &mut Vec<Form>, allow_empty: bool) -> Result<(), Error> {
        self.limits.check()?;
        if allow_empty || forms.iter().any(|f| self.favorable(f)) {
            forms.retain(|f| self.favorable(f));
        }
        if forms.len() < 2 {
            return Ok(());
        }
        let _workspace = self.limits.reserve(
            forms.len() * size_of::<(u64, Reverse<u64>)>(),
            "charge proximity scores",
        )?;
        let mut scores = Vec::with_capacity(forms.len());
        for form in forms.iter() {
            self.limits.check()?;
            scores.push(self.proximity(form)?);
        }
        let best = scores.iter().min().unwrap();
        let mut scores = scores.iter();
        forms.retain(|_| scores.next() == Some(best));
        Ok(())
    }

    fn favorable(&self, form: &Form) -> bool {
        let mut balance = 0;
        for (i, label) in form.labels.iter().enumerate() {
            let q = label.charge;
            if q == 0 {
                continue;
            }
            let z = self.sites[i].element;
            balance += q * electronegativity(z).expect("mobile element");
            if z == 8
                && q > 0
                && !self.region.adjacent[i]
                    .iter()
                    .any(|p| self.sites[p.other].element == 9 && form.labels[p.other].charge < 0)
            {
                balance += 100;
            }
        }
        balance <= 0
    }

    // RMG counts vertices on shortest paths, not just edges. Minimize
    // unlike-charge distances first, then maximize like-charge distances.
    fn proximity(&self, form: &Form) -> Result<(u64, Reverse<u64>), Error> {
        let mut opposite = 0;
        let mut same = 0;
        let charges = form.labels.iter().enumerate().map(|(i, a)| (i, a.charge));
        self.distances.for_each_pair(charges, |same_sign, edges| {
            let distance = u64::from(edges) + 1;
            if same_sign {
                same += distance;
            } else {
                opposite += distance;
            }
        })?;
        Ok((opposite, Reverse(same)))
    }
}
