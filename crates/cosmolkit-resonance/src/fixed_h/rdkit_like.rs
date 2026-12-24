//! An order-independent interpretation of the charge and bond
//! constraints in RDKit Resonance.cpp (2b54009e). The input is subject to
//! the same rules as any other drawing. A separated region need not have
//! minimum charge span: RDKit's preference concerns the presence of both signs.

use super::{Error, Form, Region, Site, search::Layers};

pub(super) fn select(
    region: &Region,
    sites: &[Site],
    options: crate::plan::SearchOptions,
    limits: &crate::limits::Limits,
) -> Result<Vec<Form>, Error> {
    let net = sites.iter().map(|s| s.seed.charge).sum::<i32>();
    let nitrogen = sites.iter().any(|s| s.outer == 5);

    // Within one sign class the restrictions on carbon and incomplete
    // heteroatom octets become local. Keep the caches for the classes disjoint.
    let layers = |separated: bool| {
        Layers::new(region, sites, limits, |site, label, shell| {
            let q = label.charge;
            if shell < 3 || !(-2..=1).contains(&q) || label.radicals != site.seed.radicals {
                return None;
            }
            if site.outer <= 4 {
                if q > 0
                    && (label.increment > 0
                        || !options.permits_left_cation(net, separated, nitrogen))
                {
                    return None;
                }
                if q < 0 && !options.permits_left_anion(net, separated) {
                    return None;
                }
            } else if !options.allow_incomplete_octets
                && (shell != 4 || label.radicals != 0)
                && (separated || net < 0)
            {
                return None;
            }
            Some(4 - shell)
        })
    };
    let mut single_sign = layers(false);
    let mut separated = None;
    let mut selected = Vec::new();
    let mut ions = Vec::new();
    // At most one electron pair can be missing per atom.
    for deficit in 0..=sites.len() as i32 {
        if let Some(search) = &mut single_sign {
            selected.extend(
                search
                    .collect(deficit, 0)?
                    .into_iter()
                    .filter(|f| valid_bonds(region, sites, f)),
            );
        }
        if (selected.is_empty() || options.allow_charge_separation)
            && let Some(search) = separated.get_or_insert_with(|| layers(true))
            && search.deviations().contains(&deficit)
        {
            for pairs in search.spans().filter(|&n| n > 0) {
                ions.extend(
                    search
                        .collect(deficit, pairs)?
                        .into_iter()
                        .filter(|f| valid_bonds(region, sites, f)),
                );
            }
        }
        if !options.allow_incomplete_octets && (!selected.is_empty() || !ions.is_empty()) {
            break;
        }
    }
    if selected.is_empty() || options.allow_charge_separation {
        selected.extend(ions);
    }
    let early = |form: &Form| {
        sites
            .iter()
            .zip(&form.labels)
            .all(|(s, l)| s.outer <= 5 || l.charge <= 0)
    };
    if !options.unconstrained_cations && selected.iter().any(early) {
        selected.retain(early);
    }
    Ok(selected)
}

fn valid_bonds(region: &Region, sites: &[Site], form: &Form) -> bool {
    if form.cumulated_aromatic(region, sites) {
        return false;
    }
    let mut incomplete = false;
    let mut left_anion = false;
    for (i, site) in sites.iter().enumerate() {
        let label = form.labels[i];
        incomplete |=
            site.outer > 4 && site.outer + site.sigma + label.increment - label.charge != 8;
        left_anion |= site.outer <= 4 && label.charge < 0;
        if incomplete && left_anion {
            return false;
        }
        if site.outer <= 4
            && label.charge != 0
            && region.adjacent[i]
                .iter()
                .any(|p| sites[p.other].outer <= 4 && form.labels[p.other].charge != 0)
        {
            return false;
        }
    }
    true
}
