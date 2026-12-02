//! NumPy 2.5.3 X86_V3 float64 value sorting, including equal signed zeros.
//!
//! Intel x86-simd-sort fa944efbea1a33426b3f8a9a21e23794ab8aa300,
//! src/{xss-common-qsort.h,xss-network-qsort.hpp,xss-pivot-selection.hpp}.
//! Copyright (C) 2022 Intel Corporation; Copyright (C) 2021 Serge Sans Paille.
//! SPDX-License-Identifier: BSD-3-Clause. See the Intel notice in LICENSE.
//! Four scalar lanes reproduce the AVX2 dependency graph on native and WASM.
//! Complexity is unchanged; scalar lane operations cost more than native SIMD.

type Register = [f64; 4];

fn exchange(a: &mut Register, b: &mut Register) {
    // NumPy❗❌: mm_t temp = a;
    // NumPy❗❌: a = vtype::min(a, b);
    // NumPy❗❌: b = vtype::max(temp, b);
    // MINPD/MAXPD select the second operand on equality, including signed zero.
    for (a, b) in a.iter_mut().zip(b) {
        let first = *a;
        *a = if first < *b { first } else { *b };
        *b = if first > *b { first } else { *b };
    }
}

fn exchange_at(values: &mut [Register], a: usize, b: usize) {
    let (left, right) = values.split_at_mut(b);
    exchange(&mut left[a], &mut right[0]);
}

fn columns(values: &mut [Register]) {
    // NumPy❗❌: X86_SIMD_SORT_FINLINE void optimal_sort_4(reg_t *vecs)
    // NumPy❗❌: {
    // NumPy❗❌:     comparator::COEX(vecs[0], vecs[2]);
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[3]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[0], vecs[1]);
    // NumPy❗❌:     comparator::COEX(vecs[2], vecs[3]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[2]);
    // NumPy❗❌: }
    // NumPy❗❌: X86_SIMD_SORT_FINLINE void optimal_sort_8(reg_t *vecs)
    // NumPy❗❌: {
    // NumPy❗❌:     comparator::COEX(vecs[0], vecs[2]);
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[3]);
    // NumPy❗❌:     comparator::COEX(vecs[4], vecs[6]);
    // NumPy❗❌:     comparator::COEX(vecs[5], vecs[7]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[0], vecs[4]);
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[5]);
    // NumPy❗❌:     comparator::COEX(vecs[2], vecs[6]);
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[7]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[0], vecs[1]);
    // NumPy❗❌:     comparator::COEX(vecs[2], vecs[3]);
    // NumPy❗❌:     comparator::COEX(vecs[4], vecs[5]);
    // NumPy❗❌:     comparator::COEX(vecs[6], vecs[7]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[2], vecs[4]);
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[5]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[4]);
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[6]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[2]);
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[4]);
    // NumPy❗❌:     comparator::COEX(vecs[5], vecs[6]);
    // NumPy❗❌: }
    // NumPy❗❌: X86_SIMD_SORT_FINLINE void optimal_sort_16(reg_t *vecs)
    // NumPy❗❌: {
    // NumPy❗❌:     comparator::COEX(vecs[0], vecs[13]);
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[12]);
    // NumPy❗❌:     comparator::COEX(vecs[2], vecs[15]);
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[14]);
    // NumPy❗❌:     comparator::COEX(vecs[4], vecs[8]);
    // NumPy❗❌:     comparator::COEX(vecs[5], vecs[6]);
    // NumPy❗❌:     comparator::COEX(vecs[7], vecs[11]);
    // NumPy❗❌:     comparator::COEX(vecs[9], vecs[10]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[0], vecs[5]);
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[7]);
    // NumPy❗❌:     comparator::COEX(vecs[2], vecs[9]);
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[4]);
    // NumPy❗❌:     comparator::COEX(vecs[6], vecs[13]);
    // NumPy❗❌:     comparator::COEX(vecs[8], vecs[14]);
    // NumPy❗❌:     comparator::COEX(vecs[10], vecs[15]);
    // NumPy❗❌:     comparator::COEX(vecs[11], vecs[12]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[0], vecs[1]);
    // NumPy❗❌:     comparator::COEX(vecs[2], vecs[3]);
    // NumPy❗❌:     comparator::COEX(vecs[4], vecs[5]);
    // NumPy❗❌:     comparator::COEX(vecs[6], vecs[8]);
    // NumPy❗❌:     comparator::COEX(vecs[7], vecs[9]);
    // NumPy❗❌:     comparator::COEX(vecs[10], vecs[11]);
    // NumPy❗❌:     comparator::COEX(vecs[12], vecs[13]);
    // NumPy❗❌:     comparator::COEX(vecs[14], vecs[15]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[0], vecs[2]);
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[3]);
    // NumPy❗❌:     comparator::COEX(vecs[4], vecs[10]);
    // NumPy❗❌:     comparator::COEX(vecs[5], vecs[11]);
    // NumPy❗❌:     comparator::COEX(vecs[6], vecs[7]);
    // NumPy❗❌:     comparator::COEX(vecs[8], vecs[9]);
    // NumPy❗❌:     comparator::COEX(vecs[12], vecs[14]);
    // NumPy❗❌:     comparator::COEX(vecs[13], vecs[15]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[2]);
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[12]);
    // NumPy❗❌:     comparator::COEX(vecs[4], vecs[6]);
    // NumPy❗❌:     comparator::COEX(vecs[5], vecs[7]);
    // NumPy❗❌:     comparator::COEX(vecs[8], vecs[10]);
    // NumPy❗❌:     comparator::COEX(vecs[9], vecs[11]);
    // NumPy❗❌:     comparator::COEX(vecs[13], vecs[14]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[1], vecs[4]);
    // NumPy❗❌:     comparator::COEX(vecs[2], vecs[6]);
    // NumPy❗❌:     comparator::COEX(vecs[5], vecs[8]);
    // NumPy❗❌:     comparator::COEX(vecs[7], vecs[10]);
    // NumPy❗❌:     comparator::COEX(vecs[9], vecs[13]);
    // NumPy❗❌:     comparator::COEX(vecs[11], vecs[14]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[2], vecs[4]);
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[6]);
    // NumPy❗❌:     comparator::COEX(vecs[9], vecs[12]);
    // NumPy❗❌:     comparator::COEX(vecs[11], vecs[13]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[5]);
    // NumPy❗❌:     comparator::COEX(vecs[6], vecs[8]);
    // NumPy❗❌:     comparator::COEX(vecs[7], vecs[9]);
    // NumPy❗❌:     comparator::COEX(vecs[10], vecs[12]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[3], vecs[4]);
    // NumPy❗❌:     comparator::COEX(vecs[5], vecs[6]);
    // NumPy❗❌:     comparator::COEX(vecs[7], vecs[8]);
    // NumPy❗❌:     comparator::COEX(vecs[9], vecs[10]);
    // NumPy❗❌:     comparator::COEX(vecs[11], vecs[12]);
    // NumPy❗❌:
    // NumPy❗❌:     comparator::COEX(vecs[6], vecs[7]);
    // NumPy❗❌:     comparator::COEX(vecs[8], vecs[9]);
    // NumPy❗❌: }
    let pairs: &[(usize, usize)] = match values.len() {
        1 => &[],
        2 => &[(0, 1)],
        4 => &[(0, 2), (1, 3), (0, 1), (2, 3), (1, 2)],
        8 => &[
            (0, 2),
            (1, 3),
            (4, 6),
            (5, 7),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
            (0, 1),
            (2, 3),
            (4, 5),
            (6, 7),
            (2, 4),
            (3, 5),
            (1, 4),
            (3, 6),
            (1, 2),
            (3, 4),
            (5, 6),
        ],
        16 => &[
            (0, 13),
            (1, 12),
            (2, 15),
            (3, 14),
            (4, 8),
            (5, 6),
            (7, 11),
            (9, 10),
            (0, 5),
            (1, 7),
            (2, 9),
            (3, 4),
            (6, 13),
            (8, 14),
            (10, 15),
            (11, 12),
            (0, 1),
            (2, 3),
            (4, 5),
            (6, 8),
            (7, 9),
            (10, 11),
            (12, 13),
            (14, 15),
            (0, 2),
            (1, 3),
            (4, 10),
            (5, 11),
            (6, 7),
            (8, 9),
            (12, 14),
            (13, 15),
            (1, 2),
            (3, 12),
            (4, 6),
            (5, 7),
            (8, 10),
            (9, 11),
            (13, 14),
            (1, 4),
            (2, 6),
            (5, 8),
            (7, 10),
            (9, 13),
            (11, 14),
            (2, 4),
            (3, 6),
            (9, 12),
            (11, 13),
            (3, 5),
            (6, 8),
            (7, 9),
            (10, 12),
            (3, 4),
            (5, 6),
            (7, 8),
            (9, 10),
            (11, 12),
            (6, 7),
            (8, 9),
        ],
        _ => unreachable!("source network has at most sixteen four-lane registers"),
    };
    for &(a, b) in pairs {
        exchange_at(values, a, b);
    }
}

fn cross_merge(values: &mut [Register], scale: usize) {
    // NumPy❗❌: X86_SIMD_SORT_FINLINE void merge_substep_n_vec(reg_t *regs)
    // NumPy❗❌: {
    // NumPy❗❌:     using swizzle = typename vtype::swizzle_ops;
    // NumPy❗❌:     if constexpr (numVecs <= 1) {
    // NumPy❗❌:         UNUSED(regs);
    // NumPy❗❌:         return;
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     // Reverse upper half of vectors
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(64)
    // NumPy❗❌:     for (int i = numVecs / 2; i < numVecs; i++) {
    // NumPy❗❌:         regs[i] = swizzle::template reverse_n<vtype, scale>(regs[i]);
    // NumPy❗❌:     }
    // NumPy❗❌:     // Do compare exchanges
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(64)
    // NumPy❗❌:     for (int i = 0; i < numVecs / 2; i++) {
    // NumPy❗❌:         comparator::COEX(regs[i], regs[numVecs - 1 - i]);
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     merge_substep_n_vec<vtype, comparator, numVecs / 2, scale>(regs);
    // NumPy❗❌:     merge_substep_n_vec<vtype, comparator, numVecs / 2, scale>(regs
    // NumPy❗❌:                                                                + numVecs / 2);
    // NumPy❗❌: }
    // NumPy❗❌: for (int i = numVecs / 2; i < numVecs; i++) {
    // NumPy❗❌:     regs[i] = swizzle::template reverse_n<vtype, scale>(regs[i]);
    // NumPy❗❌: }
    // NumPy❗❌: for (int i = 0; i < numVecs / 2; i++) {
    // NumPy❗❌:     comparator::COEX(regs[i], regs[numVecs - 1 - i]);
    // NumPy❗❌: }
    if values.len() == 1 {
        return;
    }
    let half = values.len() / 2;
    for value in &mut values[half..] {
        let previous = *value;
        *value = std::array::from_fn(|i| previous[i ^ (scale - 1)]);
    }
    for i in 0..half {
        exchange_at(values, i, values.len() - i - 1);
    }
    let (left, right) = values.split_at_mut(half);
    cross_merge(left, scale);
    cross_merge(right, scale);
}

fn merge_lanes(values: &mut [Register], mut scale: usize) {
    // NumPy❗❌: X86_SIMD_SORT_FINLINE void internal_merge_n_vec(typename vtype::reg_t *reg)
    // NumPy❗❌: {
    // NumPy❗❌:     using reg_t = typename vtype::reg_t;
    // NumPy❗❌:     using swizzle = typename vtype::swizzle_ops;
    // NumPy❗❌:     if constexpr (scale <= 1) {
    // NumPy❗❌:         UNUSED(reg);
    // NumPy❗❌:         return;
    // NumPy❗❌:     }
    // NumPy❗❌:     else {
    // NumPy❗❌:         if constexpr (first) {
    // NumPy❗❌:             // Use reverse then merge
    // NumPy❗❌:             X86_SIMD_SORT_UNROLL_LOOP(64)
    // NumPy❗❌:             for (int i = 0; i < numVecs; i++) {
    // NumPy❗❌:                 reg_t &v = reg[i];
    // NumPy❗❌:                 reg_t rev = swizzle::template reverse_n<vtype, scale>(v);
    // NumPy❗❌:                 comparator::COEX(rev, v);
    // NumPy❗❌:                 v = swizzle::template merge_n<vtype, scale>(v, rev);
    // NumPy❗❌:             }
    // NumPy❗❌:         }
    // NumPy❗❌:         else {
    // NumPy❗❌:             // Use swap then merge
    // NumPy❗❌:             X86_SIMD_SORT_UNROLL_LOOP(64)
    // NumPy❗❌:             for (int i = 0; i < numVecs; i++) {
    // NumPy❗❌:                 reg_t &v = reg[i];
    // NumPy❗❌:                 reg_t swap = swizzle::template swap_n<vtype, scale>(v);
    // NumPy❗❌:                 comparator::COEX(swap, v);
    // NumPy❗❌:                 v = swizzle::template merge_n<vtype, scale>(v, swap);
    // NumPy❗❌:             }
    // NumPy❗❌:         }
    // NumPy❗❌:         internal_merge_n_vec<vtype, comparator, numVecs, scale / 2, false>(reg);
    // NumPy❗❌:     }
    // NumPy❗❌: }
    let mut first = true;
    while scale > 1 {
        for value in values.iter_mut() {
            let previous = *value;
            let xor = if first { scale - 1 } else { scale / 2 };
            let mut other = std::array::from_fn(|i| previous[i ^ xor]);
            // NumPy❗❌: comparator::COEX(rev, v);
            // NumPy❗❌: v = swizzle::template merge_n<vtype, scale>(v, rev);
            exchange(&mut other, value);
            for i in 0..4 {
                if i % scale < scale / 2 {
                    value[i] = other[i];
                }
            }
        }
        first = false;
        scale /= 2;
    }
}

fn network(values: &mut [f64]) {
    // NumPy❗❌: X86_SIMD_SORT_INLINE void sort_n_vec(typename vtype::type_t *arr, int N)
    // NumPy❗❌: {
    // NumPy❗❌:     static_assert(numVecs > 0, "numVecs should be > 0");
    // NumPy❗❌:     if constexpr (numVecs > 1) {
    // NumPy❗❌:         if (N * 2 <= numVecs * vtype::numlanes) {
    // NumPy❗❌:             sort_n_vec<vtype, comparator, numVecs / 2>(arr, N);
    // NumPy❗❌:             return;
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     reg_t vecs[numVecs];
    // NumPy❗❌:
    // NumPy❗❌:     // Generate masks for loading and storing
    // NumPy❗❌:     typename vtype::opmask_t ioMasks[numVecs - numVecs / 2];
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(64)
    // NumPy❗❌:     for (int i = numVecs / 2, j = 0; i < numVecs; i++, j++) {
    // NumPy❗❌:         uint64_t num_to_read
    // NumPy❗❌:                 = std::min((uint64_t)std::max(0, N - i * vtype::numlanes),
    // NumPy❗❌:                            (uint64_t)vtype::numlanes);
    // NumPy❗❌:         ioMasks[j] = vtype::get_partial_loadmask(num_to_read);
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     // Unmasked part of the load
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(64)
    // NumPy❗❌:     for (int i = 0; i < numVecs / 2; i++) {
    // NumPy❗❌:         vecs[i] = vtype::loadu(arr + i * vtype::numlanes);
    // NumPy❗❌:     }
    // NumPy❗❌:     // Masked part of the load
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(64)
    // NumPy❗❌:     for (int i = numVecs / 2, j = 0; i < numVecs; i++, j++) {
    // NumPy❗❌:         vecs[i] = vtype::mask_loadu(comparator::rightmostPossibleVec(),
    // NumPy❗❌:                                     ioMasks[j],
    // NumPy❗❌:                                     arr + i * vtype::numlanes);
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     sort_vectors<vtype, comparator, numVecs>(vecs);
    // NumPy❗❌:
    // NumPy❗❌:     // Unmasked part of the store
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(64)
    // NumPy❗❌:     for (int i = 0; i < numVecs / 2; i++) {
    // NumPy❗❌:         vtype::storeu(arr + i * vtype::numlanes, vecs[i]);
    // NumPy❗❌:     }
    // NumPy❗❌:     // Masked part of the store
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(64)
    // NumPy❗❌:     for (int i = numVecs / 2, j = 0; i < numVecs; i++, j++) {
    // NumPy❗❌:         vtype::mask_storeu(arr + i * vtype::numlanes, ioMasks[j], vecs[i]);
    // NumPy❗❌:     }
    // NumPy❗❌: }
    // NumPy❗❌: if (N * 2 <= numVecs * vtype::numlanes) {
    // NumPy❗❌:     sort_n_vec<vtype, comparator, numVecs / 2>(arr, N);
    // NumPy❗❌:     return;
    // NumPy❗❌: }
    let count = values.len().div_ceil(4).next_power_of_two();
    let mut registers = [[f64::INFINITY; 4]; 16];
    for (i, &value) in values.iter().enumerate() {
        registers[i / 4][i % 4] = value;
    }
    let registers = &mut registers[..count];
    // NumPy❗❌: bitonic_sort_n_vec<vtype, comparator, numVecs>(vecs);
    // NumPy❗❌: merge_n_vec<vtype, comparator, numVecs>(vecs);
    columns(registers);
    for scale in [2, 4] {
        cross_merge(registers, scale);
        merge_lanes(registers, scale);
    }
    for (i, value) in values.iter_mut().enumerate() {
        *value = registers[i / 4][i % 4];
    }
}

#[derive(PartialEq)]
enum Pivot {
    Normal,
    Sorted,
    TwoValues,
}

fn pivot(values: &[f64]) -> (f64, Pivot) {
    // NumPy❗❌: get_pivot_smart(type_t *arr, const arrsize_t left, const arrsize_t right)
    // NumPy❗❌: {
    // NumPy❗❌:     using reg_t = typename vtype::reg_t;
    // NumPy❗❌:     constexpr int numVecs = 4;
    // NumPy❗❌:
    // NumPy❗❌:     if (right - left + 1 <= 4 * numVecs * vtype::numlanes) {
    // NumPy❗❌:         return pivot_results<type_t>(get_pivot<vtype>(arr, left, right));
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     constexpr int N = numVecs * vtype::numlanes;
    // NumPy❗❌:
    // NumPy❗❌:     arrsize_t width = (right - vtype::numlanes) - left;
    // NumPy❗❌:     arrsize_t delta = width / numVecs;
    // NumPy❗❌:
    // NumPy❗❌:     reg_t vecs[numVecs];
    // NumPy❗❌:     for (int i = 0; i < numVecs; i++) {
    // NumPy❗❌:         vecs[i] = vtype::loadu(arr + left + delta * i);
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     // Sort the samples
    // NumPy❗❌:     // Note that this intentionally uses the AscendingComparator
    // NumPy❗❌:     // instead of the provided comparator
    // NumPy❗❌:     sort_vectors<vtype, Comparator<vtype, false>, numVecs>(vecs);
    // NumPy❗❌:
    // NumPy❗❌:     type_t samples[N];
    // NumPy❗❌:     for (int i = 0; i < numVecs; i++) {
    // NumPy❗❌:         vtype::storeu(samples + vtype::numlanes * i, vecs[i]);
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     type_t smallest = samples[0];
    // NumPy❗❌:     type_t largest = samples[N - 1];
    // NumPy❗❌:     type_t median = samples[N / 2];
    // NumPy❗❌:
    // NumPy❗❌:     if (smallest == largest) {
    // NumPy❗❌:         // We have a very unlucky sample, or the array is constant / near constant
    // NumPy❗❌:         // Run a special function meant to deal with this situation
    // NumPy❗❌:         return get_pivot_near_constant<vtype, comparator, type_t>(
    // NumPy❗❌:                 arr, median, left, right);
    // NumPy❗❌:     }
    // NumPy❗❌:     else if (median != smallest && median != largest) {
    // NumPy❗❌:         // We have a normal sample; use it's median
    // NumPy❗❌:         return pivot_results<type_t>(median);
    // NumPy❗❌:     }
    // NumPy❗❌:     else if (median == smallest) {
    // NumPy❗❌:         // We will either return the median or the next value larger than the median,
    // NumPy❗❌:         // depending on the comparator (see xss-common-comparators.hpp for more details)
    // NumPy❗❌:         return pivot_results<type_t>(
    // NumPy❗❌:                 comparator::choosePivotMedianIsSmallest(median));
    // NumPy❗❌:     }
    // NumPy❗❌:     else if (median == largest) {
    // NumPy❗❌:         // We will either return the median or the next value smaller than the median,
    // NumPy❗❌:         // depending on the comparator (see xss-common-comparators.hpp for more details)
    // NumPy❗❌:         return pivot_results<type_t>(
    // NumPy❗❌:                 comparator::choosePivotMedianIsLargest(median));
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     return pivot_results<type_t>(median);
    // NumPy❗❌: }
    // NumPy❗❌: get_pivot_near_constant(type_t *arr,
    // NumPy❗❌:                         type_t commonValue,
    // NumPy❗❌:                         const arrsize_t left,
    // NumPy❗❌:                         const arrsize_t right)
    // NumPy❗❌: {
    // NumPy❗❌:     using reg_t = typename vtype::reg_t;
    // NumPy❗❌:
    // NumPy❗❌:     arrsize_t index = left;
    // NumPy❗❌:
    // NumPy❗❌:     type_t value1 = 0;
    // NumPy❗❌:     type_t value2 = 0;
    // NumPy❗❌:
    // NumPy❗❌:     // First, search for any value not equal to the common value
    // NumPy❗❌:     // First vectorized
    // NumPy❗❌:     reg_t commonVec = vtype::set1(commonValue);
    // NumPy❗❌:     for (; index <= right - vtype::numlanes; index += vtype::numlanes) {
    // NumPy❗❌:         reg_t data = vtype::loadu(arr + index);
    // NumPy❗❌:         if (!vtype::all_false(vtype::knot_opmask(vtype::eq(data, commonVec)))) {
    // NumPy❗❌:             break;
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     // Than scalar at the end
    // NumPy❗❌:     for (; index <= right; index++) {
    // NumPy❗❌:         if (arr[index] != commonValue) {
    // NumPy❗❌:             value1 = arr[index];
    // NumPy❗❌:             break;
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     if (index == right + 1) {
    // NumPy❗❌:         // The array is completely constant
    // NumPy❗❌:         // Setting the second flag to true skips partitioning, as the array is constant and thus sorted
    // NumPy❗❌:         return pivot_results<type_t>(commonValue, pivot_result_t::Sorted);
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     // Secondly, search for a second value not equal to either of the previous two
    // NumPy❗❌:     // First vectorized
    // NumPy❗❌:     reg_t value1Vec = vtype::set1(value1);
    // NumPy❗❌:     for (; index <= right - vtype::numlanes; index += vtype::numlanes) {
    // NumPy❗❌:         reg_t data = vtype::loadu(arr + index);
    // NumPy❗❌:         if (!vtype::all_false(vtype::knot_opmask(vtype::eq(data, commonVec)))
    // NumPy❗❌:             && !vtype::all_false(
    // NumPy❗❌:                     vtype::knot_opmask(vtype::eq(data, value1Vec)))) {
    // NumPy❗❌:             break;
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     // Then scalar
    // NumPy❗❌:     for (; index <= right; index++) {
    // NumPy❗❌:         if (arr[index] != commonValue && arr[index] != value1) {
    // NumPy❗❌:             value2 = arr[index];
    // NumPy❗❌:             break;
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     if (index == right + 1) {
    // NumPy❗❌:         // The array contains only 2 values
    // NumPy❗❌:         // We must pick the larger one, else the right partition is empty
    // NumPy❗❌:         // (note that larger is determined using the provided comparator, so it might actually be the smaller one)
    // NumPy❗❌:         // We can also skip recursing, as it is guaranteed both partitions are constant after partitioning with the chosen value
    // NumPy❗❌:         // TODO this logic now assumes we use greater than or equal to specifically when partitioning, might be worth noting that somewhere
    // NumPy❗❌:         type_t pivot
    // NumPy❗❌:                 = std::max(value1, commonValue, comparator::STDSortComparator);
    // NumPy❗❌:         return pivot_results<type_t>(pivot, pivot_result_t::Only2Values);
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     // The array has at least 3 distinct values. Use the middle one as the pivot
    // NumPy❗❌:     type_t median = std::max(
    // NumPy❗❌:             std::min(value1, value2, comparison_func<vtype>),
    // NumPy❗❌:             std::min(std::max(value1, value2, comparison_func<vtype>),
    // NumPy❗❌:                      commonValue,
    // NumPy❗❌:                      comparison_func<vtype>),
    // NumPy❗❌:             comparison_func<vtype>);
    // NumPy❗❌:     return pivot_results<type_t>(median);
    // NumPy❗❌: }
    // NumPy❗❌: arrsize_t width = (right - vtype::numlanes) - left;
    // NumPy❗❌: arrsize_t delta = width / numVecs;
    // NumPy❗❌: for (int i = 0; i < numVecs; i++) {
    // NumPy❗❌:     vecs[i] = vtype::loadu(arr + left + delta * i);
    // NumPy❗❌: }
    // qsort_ invokes this path only after the <=64 network dispatch.
    let step = (values.len() - 5) / 4;
    let mut samples: [f64; 16] = std::array::from_fn(|i| values[(i / 4) * step + i % 4]);
    network(&mut samples);
    let (smallest, median, largest) = (samples[0], samples[8], samples[15]);
    if smallest != largest {
        // NumPy❗❌: return next_value<type_t>(median);
        return (
            if median == smallest {
                median.next_up()
            } else {
                median
            },
            Pivot::Normal,
        );
    }
    // get_pivot_near_constant's vector scans skip only constant blocks; scalar
    // iteration finds the same first distinct values without changing storage.
    // NumPy❗❌: if (arr[index] != commonValue) {
    // NumPy❗❌:     value1 = arr[index];
    // NumPy❗❌:     break;
    // NumPy❗❌: }
    let Some(first) = values.iter().position(|&value| value != median) else {
        return (median, Pivot::Sorted);
    };
    let a = values[first];
    // NumPy❗❌: if (arr[index] != commonValue && arr[index] != value1) {
    // NumPy❗❌:     value2 = arr[index];
    // NumPy❗❌:     break;
    // NumPy❗❌: }
    let Some(&b) = values[first..]
        .iter()
        .find(|&&value| value != median && value != a)
    else {
        return (if a < median { median } else { a }, Pivot::TwoValues);
    };
    (a.min(b).max(a.max(b).min(median)), Pivot::Normal)
}

fn partition(values: &mut [f64], pivot: f64) -> (usize, f64, f64) {
    // NumPy❗❌: X86_SIMD_SORT_INLINE arrsize_t partition(type_t *arr,
    // NumPy❗❌:                                          arrsize_t left,
    // NumPy❗❌:                                          arrsize_t right,
    // NumPy❗❌:                                          type_t pivot,
    // NumPy❗❌:                                          type_t *smallest,
    // NumPy❗❌:                                          type_t *biggest)
    // NumPy❗❌: {
    // NumPy❗❌:     /* make array length divisible by vtype::numlanes , shortening the array */
    // NumPy❗❌:     for (int32_t i = (right - left) % vtype::numlanes; i > 0; --i) {
    // NumPy❗❌:         *smallest = std::min(*smallest, arr[left], comparison_func<vtype>);
    // NumPy❗❌:         *biggest = std::max(*biggest, arr[left], comparison_func<vtype>);
    // NumPy❗❌:         if (!comparator::STDSortComparator(arr[left], pivot)) {
    // NumPy❗❌:             std::swap(arr[left], arr[--right]);
    // NumPy❗❌:         }
    // NumPy❗❌:         else {
    // NumPy❗❌:             ++left;
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     if (left == right)
    // NumPy❗❌:         return left; /* less than vtype::numlanes elements in the array */
    // NumPy❗❌:
    // NumPy❗❌:     using reg_t = typename vtype::reg_t;
    // NumPy❗❌:     reg_t pivot_vec = vtype::set1(pivot);
    // NumPy❗❌:     reg_t min_vec = vtype::set1(*smallest);
    // NumPy❗❌:     reg_t max_vec = vtype::set1(*biggest);
    // NumPy❗❌:
    // NumPy❗❌:     if (right - left == vtype::numlanes) {
    // NumPy❗❌:         reg_t vec = vtype::loadu(arr + left);
    // NumPy❗❌:         arrsize_t unpartitioned = right - left - vtype::numlanes;
    // NumPy❗❌:         arrsize_t l_store = left;
    // NumPy❗❌:
    // NumPy❗❌:         arrsize_t amount_ge_pivot = partition_vec<vtype, comparator>(
    // NumPy❗❌:                 arr + l_store,
    // NumPy❗❌:                 arr + l_store + unpartitioned,
    // NumPy❗❌:                 vec,
    // NumPy❗❌:                 pivot_vec,
    // NumPy❗❌:                 min_vec,
    // NumPy❗❌:                 max_vec);
    // NumPy❗❌:         l_store += (vtype::numlanes - amount_ge_pivot);
    // NumPy❗❌:         *smallest = vtype::reducemin(min_vec);
    // NumPy❗❌:         *biggest = vtype::reducemax(max_vec);
    // NumPy❗❌:         return l_store;
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     // first and last vtype::numlanes values are partitioned at the end
    // NumPy❗❌:     reg_t vec_left = vtype::loadu(arr + left);
    // NumPy❗❌:     reg_t vec_right = vtype::loadu(arr + (right - vtype::numlanes));
    // NumPy❗❌:     // store points of the vectors
    // NumPy❗❌:     arrsize_t unpartitioned = right - left - vtype::numlanes;
    // NumPy❗❌:     arrsize_t l_store = left;
    // NumPy❗❌:     // indices for loading the elements
    // NumPy❗❌:     left += vtype::numlanes;
    // NumPy❗❌:     right -= vtype::numlanes;
    // NumPy❗❌:     while (right - left != 0) {
    // NumPy❗❌:         reg_t curr_vec;
    // NumPy❗❌:         /*
    // NumPy❗❌:          * if fewer elements are stored on the right side of the array,
    // NumPy❗❌:          * then next elements are loaded from the right side,
    // NumPy❗❌:          * otherwise from the left side
    // NumPy❗❌:          */
    // NumPy❗❌:         if ((l_store + unpartitioned + vtype::numlanes) - right
    // NumPy❗❌:             < left - l_store) {
    // NumPy❗❌:             right -= vtype::numlanes;
    // NumPy❗❌:             curr_vec = vtype::loadu(arr + right);
    // NumPy❗❌:         }
    // NumPy❗❌:         else {
    // NumPy❗❌:             curr_vec = vtype::loadu(arr + left);
    // NumPy❗❌:             left += vtype::numlanes;
    // NumPy❗❌:         }
    // NumPy❗❌:         // partition the current vector and save it on both sides of the array
    // NumPy❗❌:         arrsize_t amount_ge_pivot = partition_vec<vtype, comparator>(
    // NumPy❗❌:                 arr + l_store,
    // NumPy❗❌:                 arr + l_store + unpartitioned,
    // NumPy❗❌:                 curr_vec,
    // NumPy❗❌:                 pivot_vec,
    // NumPy❗❌:                 min_vec,
    // NumPy❗❌:                 max_vec);
    // NumPy❗❌:         l_store += (vtype::numlanes - amount_ge_pivot);
    // NumPy❗❌:         unpartitioned -= vtype::numlanes;
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     /* partition and save vec_left and vec_right */
    // NumPy❗❌:     arrsize_t amount_ge_pivot
    // NumPy❗❌:             = partition_vec<vtype, comparator>(arr + l_store,
    // NumPy❗❌:                                                arr + l_store + unpartitioned,
    // NumPy❗❌:                                                vec_left,
    // NumPy❗❌:                                                pivot_vec,
    // NumPy❗❌:                                                min_vec,
    // NumPy❗❌:                                                max_vec);
    // NumPy❗❌:     l_store += (vtype::numlanes - amount_ge_pivot);
    // NumPy❗❌:     unpartitioned -= vtype::numlanes;
    // NumPy❗❌:
    // NumPy❗❌:     amount_ge_pivot
    // NumPy❗❌:             = partition_vec<vtype, comparator>(arr + l_store,
    // NumPy❗❌:                                                arr + l_store + unpartitioned,
    // NumPy❗❌:                                                vec_right,
    // NumPy❗❌:                                                pivot_vec,
    // NumPy❗❌:                                                min_vec,
    // NumPy❗❌:                                                max_vec);
    // NumPy❗❌:     l_store += (vtype::numlanes - amount_ge_pivot);
    // NumPy❗❌:     unpartitioned -= vtype::numlanes;
    // NumPy❗❌:
    // NumPy❗❌:     *smallest = vtype::reducemin(min_vec);
    // NumPy❗❌:     *biggest = vtype::reducemax(max_vec);
    // NumPy❗❌:     return l_store;
    // NumPy❗❌: }
    // NumPy❗❌: X86_SIMD_SORT_INLINE arrsize_t partition_unrolled(type_t *arr,
    // NumPy❗❌:                                                   arrsize_t left,
    // NumPy❗❌:                                                   arrsize_t right,
    // NumPy❗❌:                                                   type_t pivot,
    // NumPy❗❌:                                                   type_t *smallest,
    // NumPy❗❌:                                                   type_t *biggest)
    // NumPy❗❌: {
    // NumPy❗❌:     if constexpr (num_unroll == 0) {
    // NumPy❗❌:         return partition<vtype, comparator>(
    // NumPy❗❌:                 arr, left, right, pivot, smallest, biggest);
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     /* Use regular partition for smaller arrays */
    // NumPy❗❌:     if (right - left < 3 * num_unroll * vtype::numlanes) {
    // NumPy❗❌:         return partition<vtype, comparator>(
    // NumPy❗❌:                 arr, left, right, pivot, smallest, biggest);
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     /* make array length divisible by vtype::numlanes, shortening the array */
    // NumPy❗❌:     for (int32_t i = ((right - left) % (vtype::numlanes)); i > 0; --i) {
    // NumPy❗❌:         *smallest = std::min(*smallest, arr[left], comparison_func<vtype>);
    // NumPy❗❌:         *biggest = std::max(*biggest, arr[left], comparison_func<vtype>);
    // NumPy❗❌:         if (!comparator::STDSortComparator(arr[left], pivot)) {
    // NumPy❗❌:             std::swap(arr[left], arr[--right]);
    // NumPy❗❌:         }
    // NumPy❗❌:         else {
    // NumPy❗❌:             ++left;
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     arrsize_t unpartitioned = right - left - vtype::numlanes;
    // NumPy❗❌:     arrsize_t l_store = left;
    // NumPy❗❌:
    // NumPy❗❌:     using reg_t = typename vtype::reg_t;
    // NumPy❗❌:     reg_t pivot_vec = vtype::set1(pivot);
    // NumPy❗❌:     reg_t min_vec = vtype::set1(*smallest);
    // NumPy❗❌:     reg_t max_vec = vtype::set1(*biggest);
    // NumPy❗❌:
    // NumPy❗❌:     /* Calculate and load more registers to make the rest of the array a
    // NumPy❗❌:      * multiple of num_unroll. These registers will be partitioned at the very
    // NumPy❗❌:      * end. */
    // NumPy❗❌:     int vecsToPartition = ((right - left) / vtype::numlanes) % num_unroll;
    // NumPy❗❌:     reg_t vec_align[num_unroll];
    // NumPy❗❌:     for (int i = 0; i < vecsToPartition; i++) {
    // NumPy❗❌:         vec_align[i] = vtype::loadu(arr + left + i * vtype::numlanes);
    // NumPy❗❌:     }
    // NumPy❗❌:     left += vecsToPartition * vtype::numlanes;
    // NumPy❗❌:
    // NumPy❗❌:     /* We will now have atleast 3*num_unroll registers worth of data to
    // NumPy❗❌:      * process. Load left and right vtype::numlanes*num_unroll values into
    // NumPy❗❌:      * registers to make space for in-place parition. The vec_left and
    // NumPy❗❌:      * vec_right registers are partitioned at the end */
    // NumPy❗❌:     reg_t vec_left[num_unroll], vec_right[num_unroll];
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(8)
    // NumPy❗❌:     for (int ii = 0; ii < num_unroll; ++ii) {
    // NumPy❗❌:         vec_left[ii] = vtype::loadu(arr + left + vtype::numlanes * ii);
    // NumPy❗❌:         vec_right[ii] = vtype::loadu(
    // NumPy❗❌:                 arr + (right - vtype::numlanes * (num_unroll - ii)));
    // NumPy❗❌:     }
    // NumPy❗❌:     /* indices for loading the elements */
    // NumPy❗❌:     left += num_unroll * vtype::numlanes;
    // NumPy❗❌:     right -= num_unroll * vtype::numlanes;
    // NumPy❗❌:     while (right - left != 0) {
    // NumPy❗❌:         reg_t curr_vec[num_unroll];
    // NumPy❗❌:         /*
    // NumPy❗❌:          * if fewer elements are stored on the right side of the array,
    // NumPy❗❌:          * then next elements are loaded from the right side,
    // NumPy❗❌:          * otherwise from the left side
    // NumPy❗❌:          */
    // NumPy❗❌:         if ((l_store + unpartitioned + vtype::numlanes) - right
    // NumPy❗❌:             < left - l_store) {
    // NumPy❗❌:             right -= num_unroll * vtype::numlanes;
    // NumPy❗❌:             X86_SIMD_SORT_UNROLL_LOOP(8)
    // NumPy❗❌:             for (int ii = 0; ii < num_unroll; ++ii) {
    // NumPy❗❌:                 curr_vec[ii] = vtype::loadu(arr + right + ii * vtype::numlanes);
    // NumPy❗❌:                 /*
    // NumPy❗❌:                  * error: '_mm_prefetch' needs target feature mmx on clang-cl
    // NumPy❗❌:                  */
    // NumPy❗❌: #if !(defined(_MSC_VER) && defined(__clang__))
    // NumPy❗❌:                 _mm_prefetch((char *)(arr + right + ii * vtype::numlanes
    // NumPy❗❌:                                       - num_unroll * vtype::numlanes),
    // NumPy❗❌:                              _MM_HINT_T0);
    // NumPy❗❌: #endif
    // NumPy❗❌:             }
    // NumPy❗❌:         }
    // NumPy❗❌:         else {
    // NumPy❗❌:             X86_SIMD_SORT_UNROLL_LOOP(8)
    // NumPy❗❌:             for (int ii = 0; ii < num_unroll; ++ii) {
    // NumPy❗❌:                 curr_vec[ii] = vtype::loadu(arr + left + ii * vtype::numlanes);
    // NumPy❗❌:                 /*
    // NumPy❗❌:                  * error: '_mm_prefetch' needs target feature mmx on clang-cl
    // NumPy❗❌:                  */
    // NumPy❗❌: #if !(defined(_MSC_VER) && defined(__clang__))
    // NumPy❗❌:                 _mm_prefetch((char *)(arr + left + ii * vtype::numlanes
    // NumPy❗❌:                                       + num_unroll * vtype::numlanes),
    // NumPy❗❌:                              _MM_HINT_T0);
    // NumPy❗❌: #endif
    // NumPy❗❌:             }
    // NumPy❗❌:             left += num_unroll * vtype::numlanes;
    // NumPy❗❌:         }
    // NumPy❗❌:         /* partition the current vector and save it on both sides of the array
    // NumPy❗❌:          * */
    // NumPy❗❌:         X86_SIMD_SORT_UNROLL_LOOP(8)
    // NumPy❗❌:         for (int ii = 0; ii < num_unroll; ++ii) {
    // NumPy❗❌:             arrsize_t amount_ge_pivot = partition_vec<vtype, comparator>(
    // NumPy❗❌:                     arr + l_store,
    // NumPy❗❌:                     arr + l_store + unpartitioned,
    // NumPy❗❌:                     curr_vec[ii],
    // NumPy❗❌:                     pivot_vec,
    // NumPy❗❌:                     min_vec,
    // NumPy❗❌:                     max_vec);
    // NumPy❗❌:             l_store += (vtype::numlanes - amount_ge_pivot);
    // NumPy❗❌:             unpartitioned -= vtype::numlanes;
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     /* partition and save vec_left[num_unroll] and vec_right[num_unroll] */
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(8)
    // NumPy❗❌:     for (int ii = 0; ii < num_unroll; ++ii) {
    // NumPy❗❌:         arrsize_t amount_ge_pivot = partition_vec<vtype, comparator>(
    // NumPy❗❌:                 arr + l_store,
    // NumPy❗❌:                 arr + l_store + unpartitioned,
    // NumPy❗❌:                 vec_left[ii],
    // NumPy❗❌:                 pivot_vec,
    // NumPy❗❌:                 min_vec,
    // NumPy❗❌:                 max_vec);
    // NumPy❗❌:         l_store += (vtype::numlanes - amount_ge_pivot);
    // NumPy❗❌:         unpartitioned -= vtype::numlanes;
    // NumPy❗❌:     }
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(8)
    // NumPy❗❌:     for (int ii = 0; ii < num_unroll; ++ii) {
    // NumPy❗❌:         arrsize_t amount_ge_pivot = partition_vec<vtype, comparator>(
    // NumPy❗❌:                 arr + l_store,
    // NumPy❗❌:                 arr + l_store + unpartitioned,
    // NumPy❗❌:                 vec_right[ii],
    // NumPy❗❌:                 pivot_vec,
    // NumPy❗❌:                 min_vec,
    // NumPy❗❌:                 max_vec);
    // NumPy❗❌:         l_store += (vtype::numlanes - amount_ge_pivot);
    // NumPy❗❌:         unpartitioned -= vtype::numlanes;
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     /* partition and save vec_align[vecsToPartition] */
    // NumPy❗❌:     X86_SIMD_SORT_UNROLL_LOOP(8)
    // NumPy❗❌:     for (int ii = 0; ii < vecsToPartition; ++ii) {
    // NumPy❗❌:         arrsize_t amount_ge_pivot = partition_vec<vtype, comparator>(
    // NumPy❗❌:                 arr + l_store,
    // NumPy❗❌:                 arr + l_store + unpartitioned,
    // NumPy❗❌:                 vec_align[ii],
    // NumPy❗❌:                 pivot_vec,
    // NumPy❗❌:                 min_vec,
    // NumPy❗❌:                 max_vec);
    // NumPy❗❌:         l_store += (vtype::numlanes - amount_ge_pivot);
    // NumPy❗❌:         unpartitioned -= vtype::numlanes;
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     *smallest = vtype::reducemin(min_vec);
    // NumPy❗❌:     *biggest = vtype::reducemax(max_vec);
    // NumPy❗❌:     return l_store;
    // NumPy❗❌: }
    let (mut left, mut right) = (0, values.len());
    let (mut smallest, mut biggest) = (f64::INFINITY, f64::NEG_INFINITY);
    // NumPy❗❌: for (int32_t i = ((right - left) % (vtype::numlanes)); i > 0; --i) {
    // NumPy❗❌:     *smallest = std::min(*smallest, arr[left], comparison_func<vtype>);
    // NumPy❗❌:     *biggest = std::max(*biggest, arr[left], comparison_func<vtype>);
    // NumPy❗❌:     if (!comparator::STDSortComparator(arr[left], pivot)) {
    // NumPy❗❌:         std::swap(arr[left], arr[--right]);
    // NumPy❗❌:     }
    // NumPy❗❌:     else {
    // NumPy❗❌:         ++left;
    // NumPy❗❌:     }
    // NumPy❗❌: }
    for _ in 0..values.len() % 4 {
        smallest = smallest.min(values[left]);
        biggest = biggest.max(values[left]);
        if values[left] >= pivot {
            right -= 1;
            values.swap(left, right);
        } else {
            left += 1;
        }
    }
    let width = if values.len() < 96 { 1 } else { 8 };
    let aligned = ((right - left) / 4) % width;
    let mut align = [[0.0; 4]; 8];
    let mut held_left = [[0.0; 4]; 8];
    let mut held_right = [[0.0; 4]; 8];
    for (i, register) in align.iter_mut().take(aligned).enumerate() {
        register.copy_from_slice(&values[left + i * 4..left + i * 4 + 4]);
    }
    let (mut store, mut unpartitioned) = (left, right - left - 4);
    left += aligned * 4;
    for i in 0..width {
        held_left[i].copy_from_slice(&values[left + i * 4..left + i * 4 + 4]);
        held_right[i]
            .copy_from_slice(&values[right - (width - i) * 4..right - (width - i - 1) * 4]);
    }
    left += width * 4;
    right -= width * 4;
    while left != right {
        let mut current = [[0.0; 4]; 8];
        // NumPy❗❌: if ((l_store + unpartitioned + vtype::numlanes) - right
        // NumPy❗❌:     < left - l_store) {
        // NumPy❗❌:     right -= num_unroll * vtype::numlanes;
        let load = if store + unpartitioned + 4 - right < left - store {
            right -= width * 4;
            right
        } else {
            let load = left;
            left += width * 4;
            load
        };
        for (i, register) in current.iter_mut().take(width).enumerate() {
            register.copy_from_slice(&values[load + i * 4..load + i * 4 + 4]);
        }
        for &register in &current[..width] {
            store_register(
                values,
                &mut store,
                &mut unpartitioned,
                register,
                pivot,
                &mut smallest,
                &mut biggest,
            );
        }
    }
    // NumPy❗❌: /* partition and save vec_left[num_unroll] and vec_right[num_unroll] */
    // NumPy❗❌: /* partition and save vec_align[vecsToPartition] */
    for &register in held_left[..width]
        .iter()
        .chain(&held_right[..width])
        .chain(&align[..aligned])
    {
        store_register(
            values,
            &mut store,
            &mut unpartitioned,
            register,
            pivot,
            &mut smallest,
            &mut biggest,
        );
    }
    (store, smallest, biggest)
}

fn store_register(
    values: &mut [f64],
    store: &mut usize,
    unpartitioned: &mut usize,
    register: Register,
    pivot: f64,
    smallest: &mut f64,
    biggest: &mut f64,
) {
    // NumPy❗❌: X86_SIMD_SORT_INLINE arrsize_t partition_vec(type_t *l_store,
    // NumPy❗❌:                                              type_t *r_store,
    // NumPy❗❌:                                              const reg_t curr_vec,
    // NumPy❗❌:                                              const reg_t pivot_vec,
    // NumPy❗❌:                                              reg_t &smallest_vec,
    // NumPy❗❌:                                              reg_t &biggest_vec)
    // NumPy❗❌: {
    // NumPy❗❌:     typename vtype::opmask_t right_mask
    // NumPy❗❌:             = comparator::PartitionComparator(curr_vec, pivot_vec);
    // NumPy❗❌:
    // NumPy❗❌:     int amount_ge_pivot = vtype::double_compressstore(
    // NumPy❗❌:             l_store, r_store, right_mask, curr_vec);
    // NumPy❗❌:
    // NumPy❗❌:     smallest_vec = vtype::min(curr_vec, smallest_vec);
    // NumPy❗❌:     biggest_vec = vtype::max(curr_vec, biggest_vec);
    // NumPy❗❌:
    // NumPy❗❌:     return amount_ge_pivot;
    // NumPy❗❌: }
    // AVX2 double_compressstore64 preserves lower lanes and reverses upper lanes.
    let (mut left, mut right) = (*store, *store + *unpartitioned + 4);
    for value in register {
        *smallest = smallest.min(value);
        *biggest = biggest.max(value);
        if value >= pivot {
            right -= 1;
            values[right] = value;
        } else {
            values[left] = value;
            left += 1;
        }
    }
    *store = left;
    // The source's final decrement is unused; avoid unsigned subtraction there.
    *unpartitioned = unpartitioned.saturating_sub(4);
}

fn recurse(values: &mut [f64], depth: u32) {
    // NumPy❗❌: static void qsort_(type_t *arr,
    // NumPy❗❌:                    arrsize_t left,
    // NumPy❗❌:                    arrsize_t right,
    // NumPy❗❌:                    arrsize_t max_iters,
    // NumPy❗❌:                    arrsize_t task_threshold)
    // NumPy❗❌: {
    // NumPy❗❌:     /*
    // NumPy❗❌:      * Resort to std::sort if quicksort isnt making any progress
    // NumPy❗❌:      */
    // NumPy❗❌:     if (max_iters <= 0) {
    // NumPy❗❌:         std::sort(arr + left, arr + right + 1, comparator::STDSortComparator);
    // NumPy❗❌:         return;
    // NumPy❗❌:     }
    // NumPy❗❌:     /*
    // NumPy❗❌:      * Base case: use bitonic networks to sort arrays <= vtype::network_sort_threshold
    // NumPy❗❌:      */
    // NumPy❗❌:     if (right + 1 - left <= vtype::network_sort_threshold) {
    // NumPy❗❌:         sort_n<vtype, comparator, vtype::network_sort_threshold>(
    // NumPy❗❌:                 arr + left, (int32_t)(right + 1 - left));
    // NumPy❗❌:         return;
    // NumPy❗❌:     }
    // NumPy❗❌:
    // NumPy❗❌:     auto pivot_result
    // NumPy❗❌:             = get_pivot_smart<vtype, comparator, type_t>(arr, left, right);
    // NumPy❗❌:     type_t pivot = pivot_result.pivot;
    // NumPy❗❌:
    // NumPy❗❌:     if (pivot_result.result == pivot_result_t::Sorted) { return; }
    // NumPy❗❌:
    // NumPy❗❌:     type_t smallest = vtype::type_max();
    // NumPy❗❌:     type_t biggest = vtype::type_min();
    // NumPy❗❌:
    // NumPy❗❌:     arrsize_t pivot_index = partition_unrolled<vtype,
    // NumPy❗❌:                                                comparator,
    // NumPy❗❌:                                                vtype::partition_unroll_factor>(
    // NumPy❗❌:             arr, left, right + 1, pivot, &smallest, &biggest);
    // NumPy❗❌:
    // NumPy❗❌:     if (pivot_result.result == pivot_result_t::Only2Values) { return; }
    // NumPy❗❌:
    // NumPy❗❌:     type_t leftmostValue = comparator::leftmost(smallest, biggest);
    // NumPy❗❌:     type_t rightmostValue = comparator::rightmost(smallest, biggest);
    // NumPy❗❌:
    // NumPy❗❌: #ifdef XSS_COMPILE_OPENMP
    // NumPy❗❌:     if (pivot != leftmostValue) {
    // NumPy❗❌:         bool parallel_left = (pivot_index - left) > task_threshold;
    // NumPy❗❌:         if (parallel_left) {
    // NumPy❗❌: #pragma omp task
    // NumPy❗❌:             qsort_<vtype, comparator>(
    // NumPy❗❌:                     arr, left, pivot_index - 1, max_iters - 1, task_threshold);
    // NumPy❗❌:         }
    // NumPy❗❌:         else {
    // NumPy❗❌:             qsort_<vtype, comparator>(
    // NumPy❗❌:                     arr, left, pivot_index - 1, max_iters - 1, task_threshold);
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:     if (pivot != rightmostValue) {
    // NumPy❗❌:         bool parallel_right = (right - pivot_index) > task_threshold;
    // NumPy❗❌:
    // NumPy❗❌:         if (parallel_right) {
    // NumPy❗❌: #pragma omp task
    // NumPy❗❌:             qsort_<vtype, comparator>(
    // NumPy❗❌:                     arr, pivot_index, right, max_iters - 1, task_threshold);
    // NumPy❗❌:         }
    // NumPy❗❌:         else {
    // NumPy❗❌:             qsort_<vtype, comparator>(
    // NumPy❗❌:                     arr, pivot_index, right, max_iters - 1, task_threshold);
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌: #else
    // NumPy❗❌:     UNUSED(task_threshold);
    // NumPy❗❌:
    // NumPy❗❌:     if (pivot != leftmostValue)
    // NumPy❗❌:         qsort_<vtype, comparator>(arr, left, pivot_index - 1, max_iters - 1, 0);
    // NumPy❗❌:     if (pivot != rightmostValue)
    // NumPy❗❌:         qsort_<vtype, comparator>(arr, pivot_index, right, max_iters - 1, 0);
    // NumPy❗❌: #endif
    // NumPy❗❌: }
    // NumPy❗❌: if (max_iters <= 0) {
    // NumPy❗❌:     std::sort(arr + left, arr + right + 1, comparator::STDSortComparator);
    // NumPy❗❌:     return;
    // NumPy❗❌: }
    if depth == 0 {
        cosmolkit_core::source_sort_by(values, |a, b| a < b);
        return;
    }
    // NumPy❗❌: if (right + 1 - left <= vtype::network_sort_threshold) {
    // NumPy❗❌:     sort_n<vtype, comparator, vtype::network_sort_threshold>(
    // NumPy❗❌:             arr + left, (int32_t)(right + 1 - left));
    // NumPy❗❌:     return;
    // NumPy❗❌: }
    if values.len() <= 64 {
        network(values);
        return;
    }
    let (pivot, kind) = pivot(values);
    if kind == Pivot::Sorted {
        return;
    }
    let (cut, smallest, biggest) = partition(values, pivot);
    if kind == Pivot::TwoValues {
        return;
    }
    let (left, right) = values.split_at_mut(cut);
    // NumPy❗❌: if (pivot != leftmostValue)
    // NumPy❗❌:     qsort_<vtype, comparator>(arr, left, pivot_index - 1, max_iters - 1, 0);
    // NumPy❗❌: if (pivot != rightmostValue)
    // NumPy❗❌:     qsort_<vtype, comparator>(arr, pivot_index, right, max_iters - 1, 0);
    if pivot != smallest {
        recurse(left, depth - 1);
    }
    if pivot != biggest {
        recurse(right, depth - 1);
    }
}

pub(super) fn sort(values: &mut [f64]) {
    // NumPy❗❌: X86_SIMD_SORT_INLINE arrsize_t move_nans_to_end_of_array(T *arr, arrsize_t size)
    // NumPy❗❌: {
    // NumPy❗❌:     arrsize_t jj = size - 1;
    // NumPy❗❌:     arrsize_t ii = 0;
    // NumPy❗❌:     arrsize_t count = 0;
    // NumPy❗❌:     while (ii < jj) {
    // NumPy❗❌:         if (is_a_nan(arr[ii])) {
    // NumPy❗❌:             std::swap(arr[ii], arr[jj]);
    // NumPy❗❌:             jj -= 1;
    // NumPy❗❌:             count++;
    // NumPy❗❌:         }
    // NumPy❗❌:         else {
    // NumPy❗❌:             ii += 1;
    // NumPy❗❌:         }
    // NumPy❗❌:     }
    // NumPy❗❌:     /* Haven't checked for nan when ii == jj */
    // NumPy❗❌:     if (is_a_nan(arr[ii])) { count++; }
    // NumPy❗❌:     return size - count - 1;
    // NumPy❗❌: }
    if values.len() < 2 {
        return;
    }
    let depth = 2 * values.len().ilog2();
    let mut end = values.len();
    // NumPy❗❌: while (ii < jj) {
    // NumPy❗❌:     if (is_a_nan(arr[ii])) {
    // NumPy❗❌:         std::swap(arr[ii], arr[jj]);
    // NumPy❗❌:         jj -= 1;
    // NumPy❗❌:         count++;
    // NumPy❗❌:     }
    // NumPy❗❌:     else {
    // NumPy❗❌:         ii += 1;
    // NumPy❗❌:     }
    // NumPy❗❌: }
    let mut i = 0;
    while i < end {
        if values[i].is_nan() {
            end -= 1;
            values.swap(i, end);
        } else {
            i += 1;
        }
    }
    if end != 0 {
        recurse(&mut values[..end], depth);
    }
}
