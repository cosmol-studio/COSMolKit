//! Binary64 arithmetic used by the pinned Linux descriptor oracle.
//!
//! The reference uses glibc 2.35's x86-64 FMA path. These reductions select
//! those rounding points explicitly on all targets. The exponential and
//! power use Arm's MIT code in musl v1.2.5 at
//! 0784374d561435f7c787a555aeab8ede699ed298 (src/math/{exp,pow}.c).
//! Copyright (c) 2018, Arm Limited. See LICENSE for the math notices.

mod log;
mod tables;

pub(crate) use log::ln;
use tables::*;

pub(super) fn exp(x: f64) -> f64 {
    exp_with_tail(x, 0.0)
}

/// The power reduction uses a small extra term beyond the rounded exponent.
fn exp_with_tail(x: f64, extra: f64) -> f64 {
    // musl❗✔️: return WANT_ROUNDING ? 1.0 + x : 1.0;
    if x.abs() < f64::from_bits(0x3c90_0000_0000_0000) {
        return 1.0 + x;
    }
    if x.is_nan() {
        return x + x;
    }
    if x.abs() >= 1024.0 {
        return if x < 0.0 { 0.0 } else { f64::INFINITY };
    }

    // musl❗✔️: z = InvLn2N * x;
    // musl❗✔️: kd = eval_as_double(z + Shift);
    // musl❗✔️: ki = asuint64(kd);
    // musl❗✔️: kd -= Shift;
    // musl❗✔️: r = x + kd * NegLn2hiN + kd * NegLn2loN;
    // musl❗✔️: r += xtail;
    let shifted = INV_LN2_N.mul_add(x, EXP_SHIFT);
    let ki = shifted.to_bits();
    let kd = shifted - EXP_SHIFT;
    let r = NEG_LN2_LO_N.mul_add(kd, NEG_LN2_HI_N.mul_add(kd, x)) + extra;

    // musl❗✔️: idx = 2 * (ki % N);
    // musl❗✔️: top = ki << (52 - EXP_TABLE_BITS);
    // musl❗✔️: tail = asdouble(T[idx]);
    // musl❗✔️: sbits = T[idx + 1] + top;
    // musl❗✔️: r2 = r * r;
    // musl❗✔️: tmp = tail + r + r2 * (C2 + r * C3) + r2 * r2 * (C4 + r * C5);
    let (tail, base) = EXP_TABLE[(ki & 127) as usize];
    let scale_bits = base.wrapping_add(ki << 45);
    let r2 = r * r;
    let [c2, c3, c4, c5] = EXP_POLY;
    let low = r2.mul_add(c3.mul_add(r, c2), r + tail);
    let polynomial = (r2 * r2).mul_add(c5.mul_add(r, c4), low);

    // musl❗✔️: return eval_as_double(scale + scale * tmp);
    if x.abs() < 512.0 {
        let scale = f64::from_bits(scale_bits);
        return polynomial.mul_add(scale, scale);
    }
    exp_rescale(polynomial, scale_bits, ki)
}

fn exp_rescale(polynomial: f64, scale_bits: u64, ki: u64) -> f64 {
    // musl❗✔️: sbits -= 1009ull << 52;
    // musl❗✔️: scale = asdouble(sbits);
    // musl❗✔️: y = 0x1p1009 * (scale + scale * tmp);
    if ki & 0x8000_0000 == 0 {
        let scale = f64::from_bits(scale_bits.wrapping_sub(1009_u64 << 52));
        return f64::from_bits((1023_u64 + 1009) << 52) * polynomial.mul_add(scale, scale);
    }

    // Avoid rounding the underflow result twice when scaling to subnormal.
    // musl❗✔️: sbits += 1022ull << 52;
    // musl❗✔️: scale = asdouble(sbits);
    // musl❗✔️: y = scale + scale * tmp;
    // musl❗✔️: lo = scale - y + scale * tmp;
    // musl❗✔️: hi = 1.0 + y;
    // musl❗✔️: lo = 1.0 - hi + y + lo;
    // musl❗✔️: y = eval_as_double(hi + lo) - 1.0;
    let scale = f64::from_bits(scale_bits.wrapping_add(1022_u64 << 52));
    let product = scale * polynomial;
    let mut y = scale + product;
    if y < 1.0 {
        let hi = 1.0 + y;
        let lo = ((1.0 - hi) + y) + ((scale - y) + product);
        y = (hi + lo) - 1.0;
    }
    f64::MIN_POSITIVE * y
}

/// Size-penalty power on the atom count of a nonempty molecule.
pub(super) fn sa_atom_power(atoms: f64) -> f64 {
    debug_assert!(atoms.is_finite() && atoms >= 1.0);
    let ix = atoms.to_bits();

    // musl❗✔️: tmp = ix - OFF;
    // musl❗✔️: i = (tmp >> (52 - POW_LOG_TABLE_BITS)) % N;
    // musl❗✔️: k = (int64_t)tmp >> 52;
    // musl❗✔️: iz = ix - (tmp & 0xfffULL << 52);
    let tmp = ix.wrapping_sub(0x3fe6_9555_0000_0000);
    let k = ((tmp as i64) >> 52) as f64;
    let z = f64::from_bits(ix.wrapping_sub(tmp & (0xfff_u64 << 52)));
    let (invc, logc, logctail) = POW_TABLE[((tmp >> 45) & 127) as usize];
    let [a0, a1, a2, a3, a4, a5, a6] = POW_POLY;

    // musl❗✔️: r = __builtin_fma(z, invc, -1.0);
    // musl❗✔️: t1 = kd * Ln2hi + logc;
    // musl❗✔️: t2 = t1 + r;
    // musl❗✔️: lo1 = kd * Ln2lo + logctail;
    // musl❗✔️: lo2 = t1 - t2 + r;
    let r = z.mul_add(invc, -1.0);
    let t1 = k.mul_add(POW_LN2_HI, logc);
    let t2 = t1 + r;
    let lo1 = k.mul_add(POW_LN2_LO, logctail);
    let lo2 = (t1 - t2) + r;
    let ar = a0 * r;
    let ar2 = r * ar;
    let ar3 = r * ar2;
    let hi = t2 + ar2;
    let lo3 = ar.mul_add(r, -ar2);
    let lo4 = (t2 - hi) + ar2;

    // musl❗✔️: p = (ar3 * (A[1] + r * A[2] +
    // musl❗✔️:       ar2 * (A[3] + r * A[4] + ar2 * (A[5] + r * A[6]))));
    // musl❗✔️: lo = lo1 + lo2 + lo3 + lo4 + p;
    // musl❗✔️: y = hi + lo;
    // musl❗✔️: *tail = hi - y + lo;
    let p1 = r.mul_add(a2, a1);
    let p2 = r.mul_add(a4, a3);
    let p3 = r.mul_add(a6, a5);
    let p = ar2.mul_add(ar2.mul_add(p3, p2), p1);
    let lo = ar3.mul_add(p, ((lo1 + lo2) + lo3) + lo4);
    let ln_atoms = hi + lo;
    let ln_tail = (hi - ln_atoms) + lo;

    // musl❗✔️: ehi = y * hi;
    // musl❗✔️: elo = y * lo + __builtin_fma(y, hi, -ehi);
    let exponent = 1.005_f64;
    let ehi = exponent * ln_atoms;
    let elo = exponent.mul_add(ln_tail, exponent.mul_add(ln_atoms, -ehi));
    exp_with_tail(ehi, elo)
}

/// The positive-input reduction from Sun fdlibm e_log10.c (1.3, 1995/01/18).
/// Used only for SA Score's integer counts plus one.
pub(super) fn log10_positive(x: f64) -> f64 {
    debug_assert!(x.is_finite() && x >= 1.0);

    // fdlibm❗✔️: k += (hx>>20)-1023;
    // fdlibm❗✔️: z  = y*log10_2lo + ivln10*__ieee754_log(x);
    // fdlibm❗✔️: return  z+y*log10_2hi;
    let ix = x.to_bits();
    let exponent = ((ix >> 52) - 1023) as f64;
    let mantissa = f64::from_bits((ix & 0x000f_ffff_ffff_ffff) | (1023_u64 << 52));
    let small = exponent * f64::from_bits(0x3d59_fef3_11f1_2b36)
        + f64::from_bits(0x3fdb_cb7b_1526_e50e) * ln(mantissa);
    small + exponent * f64::from_bits(0x3fd3_4413_509f_6000)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exponential_rounding_matches_the_reference_at_range_boundaries() {
        assert_eq!(exp(-745.0).to_bits(), 1);
        assert_eq!(exp(-750.0), 0.0);
        assert_eq!(exp(709.7).to_bits(), 0x7fed_75ae_7a50_ee14);
        assert_eq!(exp(710.0), f64::INFINITY);
    }

    #[test]
    fn sa_reductions_match_the_binary64_reference() {
        assert_eq!(sa_atom_power(29.0).to_bits(), 0x403d_7e0d_5bbc_acc3);
        assert_eq!(sa_atom_power(10_000_000.0).to_bits(), 0x4164_ac9c_a47c_9de9);
        assert_eq!(log10_positive(2.0).to_bits(), 0x3fd3_4413_509f_79ff);
        assert_eq!(log10_positive(27.0).to_bits(), 0x3ff6_e6dd_b0bb_e07e);
    }
}
