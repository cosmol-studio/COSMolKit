//! Source-specific rounded 2x2 SVD and alignment; no generic solver substitution.
use super::maths::{Point, round_two};

pub(super) fn rmsd(templates: &[Point], points: &[Point]) -> f32 {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️: float sketcherMinimizer::RMSD(const vector<sketcherMinimizerPointF>& templates,
    // CoordGen✔️✔️:                               const vector<sketcherMinimizerPointF>& points)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     assert(templates.size() == points.size());
    // CoordGen✔️✔️:     size_t counter = templates.size();
    // CoordGen✔️✔️:     float total = 0.f;
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < templates.size(); i++) {
    // CoordGen✔️✔️:         //        cerr << templates[i].x () << ", "<< templates[i].y () << "
    // CoordGen✔️✔️:         //        " << points[i].x()<<", "<<points[i].y ()<<endl;
    // CoordGen✔️✔️:         sketcherMinimizerPointF diff = templates[i] - points[i];
    // CoordGen✔️✔️:         total += diff.x() * diff.x() + diff.y() * diff.y();
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (counter > 0) {
    // CoordGen✔️✔️:         total /= counter;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     return sqrt(total);
    // CoordGen✔️✔️: }
    // Behavior: sequential binary32 accumulation/division and source sqrtf.
    // Cost: same O(n) scan without allocation.
    assert_eq!(templates.len(), points.len());
    let mut total = 0.0_f32;
    for i in 0..templates.len() {
        let diff = templates[i] - points[i];
        total += diff.x * diff.x + diff.y * diff.y;
    }
    if !templates.is_empty() {
        total /= templates.len() as f32;
    }
    total.sqrt()
}

pub(super) fn alignment_matrix(reference: &[Point], points: &[Point]) -> [f32; 4] {
    // CoordGen✔️✔️: void sketcherMinimizer::alignmentMatrix(
    // CoordGen✔️✔️:     const vector<sketcherMinimizerPointF>& ref,
    // CoordGen✔️✔️:     const vector<sketcherMinimizerPointF>& points, float* m)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     float U[4];
    // CoordGen✔️✔️:     float Sig[4];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     float V[4];
    // CoordGen✔️✔️:     float a[4];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     a[0] = 0.f;
    // CoordGen✔️✔️:     a[1] = 0.f;
    // CoordGen✔️✔️:     a[2] = 0.f;
    // CoordGen✔️✔️:     a[3] = 0.f;
    // CoordGen✔️✔️:     assert(ref.size() == points.size());
    // CoordGen✔️✔️:     for (unsigned int i = 0; i < ref.size(); i++) {
    // CoordGen✔️✔️:         a[0] += ref[i].x() * points[i].x();
    // CoordGen✔️✔️:         a[1] += ref[i].y() * points[i].x();
    // CoordGen✔️✔️:         a[2] += ref[i].x() * points[i].y();
    // CoordGen✔️✔️:         a[3] += ref[i].y() * points[i].y();
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     svd(a, U, Sig, V);
    // CoordGen✔️✔️:     m[0] = V[0] * U[0] + V[1] * U[1];
    // CoordGen✔️✔️:     m[1] = V[0] * U[2] + V[1] * U[3];
    // CoordGen✔️✔️:     m[2] = V[2] * U[0] + V[3] * U[1];
    // CoordGen✔️✔️:     m[3] = V[2] * U[2] + V[3] * U[3];
    // CoordGen✔️✔️: }
    // Behavior: source covariance accumulation order and U/V projection.
    // Cost: same O(n) scan and fixed stack matrices, no heap solver.
    assert_eq!(reference.len(), points.len());
    let mut a = [0.0_f32; 4];
    for i in 0..reference.len() {
        a[0] += reference[i].x * points[i].x;
        a[1] += reference[i].y * points[i].x;
        a[2] += reference[i].x * points[i].y;
        a[3] += reference[i].y * points[i].y;
    }
    let (u, _sig, v) = svd(a);
    [
        v[0] * u[0] + v[1] * u[1],
        v[0] * u[2] + v[1] * u[3],
        v[2] * u[0] + v[3] * u[1],
        v[2] * u[2] + v[3] * u[3],
    ]
}

pub(super) fn svd(a: [f32; 4]) -> ([f32; 4], [f32; 4], [f32; 4]) {
    // CoordGen✔️✔️: void sketcherMinimizer::svd(float* a, float* U, float* Sig, float* V)
    // CoordGen✔️✔️: {
    // CoordGen✔️✔️:     float a1[4];
    // CoordGen✔️✔️:     a1[0] = a[0];
    // CoordGen✔️✔️:     a1[1] = a[2];
    // CoordGen✔️✔️:     a1[2] = a[1];
    // CoordGen✔️✔️:     a1[3] = a[3];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     float Su[4];
    // CoordGen✔️✔️:     Su[0] = a[0] * a1[0] + a[1] * a1[2];
    // CoordGen✔️✔️:     Su[1] = a[0] * a1[1] + a[1] * a1[3];
    // CoordGen✔️✔️:     Su[2] = a[2] * a1[0] + a[3] * a1[2];
    // CoordGen✔️✔️:     Su[3] = a[2] * a1[1] + a[3] * a1[3];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     auto phi = static_cast<float>(0.5 * atan2(Su[1] + Su[2], Su[0] - Su[3]));
    // CoordGen✔️✔️:     float cphi = cos(phi);
    // CoordGen✔️✔️:     cphi = roundToTwoDecimalDigits(cphi);
    // CoordGen✔️✔️:     float sphi = sin(phi);
    // CoordGen✔️✔️:     sphi = roundToTwoDecimalDigits(sphi);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     U[0] = cphi * (-1);
    // CoordGen✔️✔️:     U[1] = -sphi;
    // CoordGen✔️✔️:     U[2] = sphi * (-1);
    // CoordGen✔️✔️:     U[3] = cphi;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     float Sw[4];
    // CoordGen✔️✔️:     Sw[0] = a1[0] * a[0] + a1[1] * a[2];
    // CoordGen✔️✔️:     Sw[1] = a1[0] * a[1] + a1[1] * a[3];
    // CoordGen✔️✔️:     Sw[2] = a1[2] * a[0] + a1[3] * a[2];
    // CoordGen✔️✔️:     Sw[3] = a1[2] * a[1] + a1[3] * a[3];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     auto theta = static_cast<float>(0.5 * atan2(Sw[1] + Sw[2], Sw[0] - Sw[3]));
    // CoordGen✔️✔️:     float ctheta = cos(theta);
    // CoordGen✔️✔️:     float stheta = sin(theta);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     float W[4];
    // CoordGen✔️✔️:     W[0] = ctheta;
    // CoordGen✔️✔️:     W[1] = -stheta;
    // CoordGen✔️✔️:     W[2] = stheta;
    // CoordGen✔️✔️:     W[3] = ctheta;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     float SUsum = Su[0] + Su[3];
    // CoordGen✔️✔️:     float SUdif = sqrt((Su[0] - Su[3]) * (Su[0] - Su[3]) + 4.f * Su[1] * Su[2]);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     Sig[0] = sqrt((SUsum + SUdif) * 0.5f);
    // CoordGen✔️✔️:     Sig[1] = 0.f;
    // CoordGen✔️✔️:     Sig[2] = 0.f;
    // CoordGen✔️✔️:     Sig[3] = sqrt((SUsum - SUdif) * 0.5f);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     float U1[4];
    // CoordGen✔️✔️:     U1[0] = U[0];
    // CoordGen✔️✔️:     U1[1] = U[2];
    // CoordGen✔️✔️:     U1[2] = U[1];
    // CoordGen✔️✔️:     U1[3] = U[3];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     float U1A[4];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     U1A[0] = U1[0] * a[0] + U1[1] * a[2];
    // CoordGen✔️✔️:     U1A[1] = U1[0] * a[1] + U1[1] * a[3];
    // CoordGen✔️✔️:     U1A[2] = U1[2] * a[0] + U1[3] * a[2];
    // CoordGen✔️✔️:     U1A[3] = U1[2] * a[1] + U1[3] * a[3];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     float S[4];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     S[0] = U1A[0] * W[0] + U1A[1] * W[2];
    // CoordGen✔️✔️:     S[1] = U1A[0] * W[1] + U1A[1] * W[3];
    // CoordGen✔️✔️:     S[2] = U1A[2] * W[0] + U1A[3] * W[2];
    // CoordGen✔️✔️:     S[3] = U1A[2] * W[1] + U1A[3] * W[3];
    // CoordGen✔️✔️:     S[0] = roundToTwoDecimalDigits(S[0]);
    // CoordGen✔️✔️:     S[1] = roundToTwoDecimalDigits(S[1]);
    // CoordGen✔️✔️:     S[2] = roundToTwoDecimalDigits(S[2]);
    // CoordGen✔️✔️:     S[3] = roundToTwoDecimalDigits(S[3]);
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     float sign1 = 1.f, sign2 = 1.f;
    // CoordGen✔️✔️:     if (S[0] < 0.f) {
    // CoordGen✔️✔️:         sign1 = -1.f;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     if (S[3] < 0.f) {
    // CoordGen✔️✔️:         sign2 = -1.f;
    // CoordGen✔️✔️:     }
    // CoordGen✔️✔️:     float C[4];
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     C[0] = sign1;
    // CoordGen✔️✔️:     C[1] = 0.f;
    // CoordGen✔️✔️:     C[2] = 0.f;
    // CoordGen✔️✔️:     C[3] = sign2;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:     V[0] = W[0] * C[0] + W[1] * C[2];
    // CoordGen✔️✔️:     V[1] = W[0] * C[1] + W[1] * C[3];
    // CoordGen✔️✔️:     V[2] = W[2] * C[0] + W[3] * C[2];
    // CoordGen✔️✔️:     V[3] = W[2] * C[1] + W[3] * C[3];
    // CoordGen✔️✔️:     V[0] = roundToTwoDecimalDigits(V[0]);
    // CoordGen✔️✔️:     V[1] = roundToTwoDecimalDigits(V[1]);
    // CoordGen✔️✔️:     V[2] = roundToTwoDecimalDigits(V[2]);
    // CoordGen✔️✔️:     V[3] = roundToTwoDecimalDigits(V[3]);
    // CoordGen✔️✔️: }
    // Behavior: source exact expression/store order and two-digit rounding.
    // This .cpp has using namespace std, selecting float math overloads,
    // unlike the separately defined header helpers. Cost: fixed stack arrays.
    let a1 = [a[0], a[2], a[1], a[3]];
    let su = [
        a[0] * a1[0] + a[1] * a1[2],
        a[0] * a1[1] + a[1] * a1[3],
        a[2] * a1[0] + a[3] * a1[2],
        a[2] * a1[1] + a[3] * a1[3],
    ];
    let phi = (0.5_f64 * ((su[1] + su[2]).atan2(su[0] - su[3]) as f64)) as f32;
    let cphi = round_two(phi.cos());
    let sphi = round_two(phi.sin());
    let u = [cphi * (-1.0), -sphi, sphi * (-1.0), cphi];
    let sw = [
        a1[0] * a[0] + a1[1] * a[2],
        a1[0] * a[1] + a1[1] * a[3],
        a1[2] * a[0] + a1[3] * a[2],
        a1[2] * a[1] + a1[3] * a[3],
    ];
    let theta = (0.5_f64 * ((sw[1] + sw[2]).atan2(sw[0] - sw[3]) as f64)) as f32;
    let ctheta = theta.cos();
    let stheta = theta.sin();
    let w = [ctheta, -stheta, stheta, ctheta];
    let sum = su[0] + su[3];
    let dif = ((su[0] - su[3]) * (su[0] - su[3]) + 4.0_f32 * su[1] * su[2]).sqrt();
    let sig = [
        ((sum + dif) * 0.5_f32).sqrt(),
        0.0,
        0.0,
        ((sum - dif) * 0.5_f32).sqrt(),
    ];
    let u1 = [u[0], u[2], u[1], u[3]];
    let u1a = [
        u1[0] * a[0] + u1[1] * a[2],
        u1[0] * a[1] + u1[1] * a[3],
        u1[2] * a[0] + u1[3] * a[2],
        u1[2] * a[1] + u1[3] * a[3],
    ];
    let mut s = [
        u1a[0] * w[0] + u1a[1] * w[2],
        u1a[0] * w[1] + u1a[1] * w[3],
        u1a[2] * w[0] + u1a[3] * w[2],
        u1a[2] * w[1] + u1a[3] * w[3],
    ];
    for x in &mut s {
        *x = round_two(*x);
    }
    let sign1 = if s[0] < 0.0 { -1.0 } else { 1.0 };
    let sign2 = if s[3] < 0.0 { -1.0 } else { 1.0 };
    let c = [sign1, 0.0, 0.0, sign2];
    let mut v = [
        w[0] * c[0] + w[1] * c[2],
        w[0] * c[1] + w[1] * c[3],
        w[2] * c[0] + w[3] * c[2],
        w[2] * c[1] + w[3] * c[3],
    ];
    for x in &mut v {
        *x = round_two(*x);
    }
    (u, sig, v)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn source_diagonal_svd_preserves_signed_zero_and_rounded_axes() {
        let (u, sig, v) = svd([2.0, 0.0, 0.0, 1.0]);
        assert_eq!(
            u.map(f32::to_bits),
            [0xbf80_0000, 0x8000_0000, 0x8000_0000, 0x3f80_0000]
        );
        assert_eq!(sig, [2.0, 0.0, 0.0, 1.0]);
        assert_eq!(v, [-1.0, 0.0, 0.0, 1.0]);
        let reference = [Point::new(1.0, 0.0), Point::new(0.0, 1.0)];
        assert_eq!(
            alignment_matrix(&reference, &reference),
            [1.0, 0.0, 0.0, 1.0]
        );
    }
    #[test]
    fn source_rmsd_retains_empty_zero_and_nan() {
        assert_eq!(rmsd(&[], &[]).to_bits(), 0);
        assert_eq!(rmsd(&[Point::new(3.0, 4.0)], &[Point::default()]), 5.0);
        assert!(rmsd(&[Point::new(f32::NAN, 0.0)], &[Point::default()]).is_nan());
    }
}
