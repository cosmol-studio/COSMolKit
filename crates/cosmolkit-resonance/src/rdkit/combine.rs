use super::Pool;

pub(super) fn ranked_slots(
    groups: &mut [Pool],
    limit: usize,
    limits: &crate::limits::Limits,
) -> Result<Vec<usize>, crate::Error> {
    // RDKit❗✔️: void ResonanceMolSupplier::setResonanceMolSupplierLength() {
    // RDKit❗✔️:   for (unsigned int i = 0; (d_length < d_maxStructs) && (i < d_ceVect3.size());
    // RDKit❗✔️:        ++i) {
    // RDKit❗✔️:     boost::uint64_t p = d_length * d_ceVect3[i]->ceCount();
    // RDKit❗✔️:     d_length =
    // RDKit❗✔️:         ((p < d_maxStructs) ? static_cast<unsigned int>(p) : d_maxStructs);
    // RDKit❗✔️:   }
    // RDKit❗✔️: }
    let count = groups.iter().fold(1.min(limit), |n, g| {
        n.saturating_mul(g.forms.len()).min(limit)
    });
    if count == limit {
        trim(groups, limit);
    }
    // RDKit❗✔️: void ResonanceMolSupplier::prepEnumIdxVect() {
    // RDKit❗✔️:   d_enumIdx.resize(d_length);
    // RDKit❗✔️:   std::vector<CEPerm *> cePermVect(d_length);
    // RDKit❗✔️:   for (size_t i = 0; i < d_length; ++i) {
    // RDKit❗✔️:     cePermVect[i] = new CEPerm;
    // RDKit❗✔️:     cePermVect[i]->idx = i;
    // RDKit❗✔️:     idxToCEPerm(i, cePermVect[i]->v);
    // RDKit❗✔️:   }
    // RDKit❗✔️:   std::sort(cePermVect.begin(), cePermVect.end(), cePermCompare);
    // RDKit❗✔️:   for (unsigned int i = 0; i < d_length; ++i) {
    // RDKit❗✔️:     d_enumIdx[i] = cePermVect[i]->idx;
    // RDKit❗✔️:     delete cePermVect[i];
    // RDKit❗✔️:   }
    limits.check()?;
    let sort = groups.len() > 1 && groups.iter().all(|g| !g.forms.is_empty());
    let words = if sort { 2 * groups.len() + 8 } else { 1 };
    limits.charge(
        count
            .saturating_mul(words)
            .saturating_mul(size_of::<usize>()),
        "supplier rank keys",
    )?;
    let mut slots: Vec<_> = (0..count).collect();
    if sort {
        // RDKit❗✔️: bool ResonanceMolSupplier::cePermCompare(const CEPerm *a, const CEPerm *b) {
        // RDKit❗✔️:   unsigned int aSum = 0;
        // RDKit❗✔️:   unsigned int bSum = 0;
        // RDKit❗✔️:   for (size_t i = 0; i < a->v.size(); i += 2) {
        // RDKit❗✔️:     aSum += a->v[i];
        // RDKit❗✔️:     bSum += b->v[i];
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if (aSum != bSum) {
        // RDKit❗✔️:     return (aSum < bSum);
        // RDKit❗✔️:   }
        // RDKit❗✔️:   unsigned int aMax = 0;
        // RDKit❗✔️:   unsigned int bMax = 0;
        // RDKit❗✔️:   for (size_t i = 0; i < a->v.size(); i += 2) {
        // RDKit❗✔️:     if (!i || (a->v[i] > aMax)) {
        // RDKit❗✔️:       aMax = a->v[i];
        // RDKit❗✔️:     }
        // RDKit❗✔️:     if (!i || (b->v[i] > bMax)) {
        // RDKit❗✔️:       bMax = b->v[i];
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️:   if (aMax != bMax) {
        // RDKit❗✔️:     return (aMax < bMax);
        // RDKit❗✔️:   }
        // RDKit❗✔️:   for (size_t i = 0; i < a->v.size(); i += 2) {
        // RDKit❗✔️:     if (a->v[i] != b->v[i]) {
        // RDKit❗✔️:       return (a->v[i] < b->v[i]);
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️:   // if the other criteria didn't discriminate,
        // RDKit❗✔️:   // sort based on degenerate resonance structures
        // RDKit❗✔️:   for (size_t i = 1; i < a->v.size(); i += 2) {
        // RDKit❗✔️:     if (a->v[i] != b->v[i]) {
        // RDKit❗✔️:       return (a->v[i] < b->v[i]);
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // RDKit❗✔️:   // we'll never get here, this it is just to silence a warning
        // RDKit❗✔️:   return false;
        // RDKit❗✔️: }
        // The rank compares total depth, maximum depth, then every depth
        // before any width. At equal depth ordinals compare like widths.
        slots.sort_by_cached_key(|&ordinal| {
            let mut key = vec![0; 2 * groups.len()];
            let (depths, widths) = key.split_at_mut(groups.len());
            for (k, (group, i)) in indices(groups, ordinal).enumerate() {
                depths[k] = group.forms[i].depth;
                widths[k] = i;
            }
            (
                depths.iter().sum::<usize>(),
                depths.iter().max().copied(),
                key,
            )
        });
    }
    Ok(slots)
}

// Decode only when ranking or requesting a slot. The product order has
// the first group as its least significant digit.
pub(super) fn indices(groups: &[Pool], mut ordinal: usize) -> impl Iterator<Item = (&Pool, usize)> {
    // RDKit❗✔️: void ResonanceMolSupplier::idxToCEPerm(size_t idx,
    // RDKit❗✔️:                                        std::vector<unsigned int> &c) const {
    // RDKit❗✔️:   // the c vector holds a pair of values for each ConjGrp,
    // RDKit❗✔️:   // namely depth and width where the ConjElectrons
    // RDKit❗✔️:   // object lies in the CEVect2 vector
    // RDKit❗✔️:   c.resize(d_nConjGrp * 2);
    // RDKit❗✔️:   unsigned int g = d_nConjGrp;
    // RDKit❗✔️:   while (g) {
    // RDKit❗✔️:     --g;
    // RDKit❗✔️:     unsigned int gt2 = g * 2;
    // RDKit❗✔️:     unsigned int d = 1;
    // RDKit❗✔️:     for (unsigned int j = 0; j < g; ++j) {
    // RDKit❗✔️:       d *= d_ceVect3[j]->ceCount();
    // RDKit❗✔️:     }
    // RDKit❗✔️:     if (d_ceVect3[g]->ceCount()) {
    // RDKit❗✔️:       d_ceVect3[g]->idxToDepthWidth(idx / d, c[gt2], c[gt2 + 1]);
    // RDKit❗✔️:       idx %= d;
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // RDKit❗✔️: }
    groups.iter().map(move |group| {
        // A trimmed-away group still occupies a position. Its missing
        // structure is reported by get(), not while counting the slots.
        let radix = group.forms.len().max(1);
        let index = ordinal % radix;
        ordinal /= radix;
        (group, index)
    })
}

fn trim(groups: &mut [Pool], limit: usize) {
    // RDKit❗✔️: void ResonanceMolSupplier::trimCeVect2() {
    // RDKit❗✔️:   if (d_length == d_maxStructs) {
    // RDKit❗✔️:     std::vector<unsigned int> s(d_nConjGrp, 0);
    // RDKit❗✔️:     std::vector<unsigned int> t(d_nConjGrp, 0);
    // RDKit❗✔️:     unsigned int currSize = 0;
    // RDKit❗✔️:     while (currSize < d_length) {
    // RDKit❗✔️:       currSize = 1;
    // RDKit❗✔️:       for (unsigned int conjGrpIdx = 0;
    // RDKit❗✔️:            (currSize < d_length) && (conjGrpIdx < d_nConjGrp); ++conjGrpIdx) {
    // RDKit❗✔️:         if (s[conjGrpIdx] < d_ceVect3[conjGrpIdx]->depth()) {
    // RDKit❗✔️:           t[conjGrpIdx] += d_ceVect3[conjGrpIdx]->ceCountAtDepth(s[conjGrpIdx]);
    // RDKit❗✔️:           ++s[conjGrpIdx];
    // RDKit❗✔️:         }
    // RDKit❗✔️:         currSize *= t[conjGrpIdx];
    // RDKit❗✔️:       }
    // RDKit❗✔️:     }
    // RDKit❗✔️:     for (unsigned int conjGrpIdx = 0; conjGrpIdx < d_nConjGrp; ++conjGrpIdx) {
    // RDKit❗✔️:       for (unsigned int d = s[conjGrpIdx]; d < d_ceVect3[conjGrpIdx]->depth();
    // RDKit❗✔️:            ++d) {
    // RDKit❗✔️:         for (unsigned int w = 0; w < d_ceVect3[conjGrpIdx]->ceCountAtDepth(d);
    // RDKit❗✔️:              ++w) {
    // RDKit❗✔️:           delete d_ceVect3[conjGrpIdx]->getCE(d, w);
    // RDKit❗✔️:         }
    // RDKit❗✔️:       }
    // RDKit❗✔️:       d_ceVect3[conjGrpIdx]->resize(s[conjGrpIdx]);
    // RDKit❗✔️:     }
    // RDKit❗✔️:   }
    // Stop even in the middle of a layer. In particular, a limit of one
    // leaves zero entries in every group, not one seed in each.
    let mut kept = vec![0; groups.len()];
    let mut product = 0;
    let mut depth = 0;
    while product < limit {
        product = 1;
        for (g, n) in groups.iter().zip(&mut kept) {
            if product >= limit {
                break;
            }
            while *n < g.forms.len() && g.forms[*n].depth <= depth {
                *n += 1;
            }
            product = product.saturating_mul(*n);
        }
        depth += 1;
    }
    for (g, n) in groups.iter_mut().zip(kept) {
        g.forms.truncate(n);
    }
}
