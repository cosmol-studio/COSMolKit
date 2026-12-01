//! Source scalar arithmetic and 2D geometry from sketcherMinimizerMaths.h.
//!
//! Unqualified C math functions in this header resolve to binary64 overloads.
//! Keep the f32 expressions before promotion, and narrow only at source stores.

use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

pub(super) const EPSILON: f32 = 0.0001;
pub(super) const BOND_LENGTH: f32 = 50.0;
pub(super) const MACROCYCLE: usize = 9;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Point {
    pub x: f32,
    pub y: f32,
}

impl Default for Point {
    fn default() -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerPointF() = default;
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        Self { x: 0.0, y: 0.0 }
    }
}

impl Point {
    pub fn new(x: f32, y: f32) -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerPointF(float xpos, float ypos) : xp(xpos), yp(ypos) {}
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        Self { x, y }
    }

    pub fn x(self) -> f32 {
        // CoordGen✔️✔️:     inline float x() const { return xp; }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        self.x
    }

    pub fn y(self) -> f32 {
        // CoordGen✔️✔️:     inline float y() const { return yp; }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        self.y
    }

    pub fn rx(&mut self) -> &mut f32 {
        // CoordGen✔️✔️:     inline float& rx() { return xp; }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        &mut self.x
    }

    pub fn ry(&mut self) -> &mut f32 {
        // CoordGen✔️✔️:     inline float& ry() { return yp; }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        &mut self.y
    }

    pub fn set_x(&mut self, x: f32) {
        // CoordGen✔️✔️:     void setX(float x) { xp = x; }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        self.x = x;
    }

    pub fn set_y(&mut self, y: f32) {
        // CoordGen✔️✔️:     void setY(float y) { yp = y; }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        self.y = y;
    }

    pub fn square_length(self) -> f32 {
        // CoordGen✔️✔️:     float squareLength() const
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         float dd = x() * x() + y() * y();
        // CoordGen✔️✔️:         return dd;
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        self.x * self.x + self.y * self.y
    }

    pub fn length(self) -> f32 {
        // CoordGen✔️✔️:     float length() const
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         float dd = squareLength();
        // CoordGen✔️✔️:         if (dd > SKETCHER_EPSILON) {
        // CoordGen✔️✔️:             return sqrt(dd);
        // CoordGen✔️✔️:         } else {
        // CoordGen✔️✔️:             return 0;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        let dd = self.square_length();
        if dd > EPSILON {
            (dd as f64).sqrt() as f32
        } else {
            0.0
        }
    }

    pub fn normalize(&mut self) {
        // CoordGen✔️✔️:     void normalize()
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         float q = length();
        // CoordGen✔️✔️:         if (q > SKETCHER_EPSILON) {
        // CoordGen✔️✔️:             xp /= q;
        // CoordGen✔️✔️:             yp /= q;
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        let q = self.length();
        if q > EPSILON {
            self.x /= q;
            self.y /= q;
        }
    }

    pub fn rotate(&mut self, s: f32, c: f32) {
        // CoordGen✔️✔️:     void rotate(float s, float c)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         float x = xp;
        // CoordGen✔️✔️:         float y = yp;
        // CoordGen✔️✔️:         xp = x * c + y * s;
        // CoordGen✔️✔️:         yp = -x * s + y * c;
        // CoordGen✔️✔️:     }
        // CoordGen✔️✔️:
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        let x = self.x;
        let y = self.y;
        self.x = x * c + y * s;
        self.y = -x * s + y * c;
    }

    pub fn parallel_component(self, axis: Self) -> Self {
        // CoordGen✔️✔️:     sketcherMinimizerPointF
        // CoordGen✔️✔️:     parallelComponent(const sketcherMinimizerPointF& axis)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         float dotProduct = x() * axis.x() + y() * axis.y();
        // CoordGen✔️✔️:         return axis * dotProduct / axis.squareLength();
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        let dot_product = self.x * axis.x + self.y * axis.y;
        axis * dot_product / axis.square_length()
    }

    pub fn round(&mut self, precision: i32) {
        // CoordGen✔️✔️:     void round(int precision = 2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         if (precision == 2) {
        // CoordGen✔️✔️:             xp = roundToTwoDecimalDigits(xp);
        // CoordGen✔️✔️:             yp = roundToTwoDecimalDigits(yp);
        // CoordGen✔️✔️:         } else {
        // CoordGen✔️✔️:             xp = roundToPrecision(xp, precision);
        // CoordGen✔️✔️:             yp = roundToPrecision(yp, precision);
        // CoordGen✔️✔️:         }
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        if precision == 2 {
            self.x = round_two(self.x);
            self.y = round_two(self.y);
        } else {
            self.x = round_precision(self.x, precision);
            self.y = round_precision(self.y, precision);
        }
    }
}

// Source template scalar operators narrow their argument before multiplying.
// This private trait is representation adaptation only; no chemistry state.
pub(super) trait Scalar: Copy {
    fn into_float(self) -> f32;
}
macro_rules! scalar {
    ($($ty:ty),*) => { $(impl Scalar for $ty { fn into_float(self) -> f32 { self as f32 } })* };
}
scalar!(f32, f64, i32, u32, usize, u16);

impl Add for Point {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        // CoordGen✔️✔️:     friend inline const sketcherMinimizerPointF
        // CoordGen✔️✔️:     operator+(const sketcherMinimizerPointF& p1,
        // CoordGen✔️✔️:               const sketcherMinimizerPointF& p2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         return sketcherMinimizerPointF(p1.xp + p2.xp, p1.yp + p2.yp);
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        Self::new(self.x + rhs.x, self.y + rhs.y)
    }
}
impl Sub for Point {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        // CoordGen✔️✔️:     friend inline const sketcherMinimizerPointF
        // CoordGen✔️✔️:     operator-(const sketcherMinimizerPointF& p1,
        // CoordGen✔️✔️:               const sketcherMinimizerPointF& p2)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         return sketcherMinimizerPointF(p1.xp - p2.xp, p1.yp - p2.yp);
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        Self::new(self.x - rhs.x, self.y - rhs.y)
    }
}
impl Neg for Point {
    type Output = Self;
    fn neg(self) -> Self {
        // CoordGen✔️✔️:     friend inline const sketcherMinimizerPointF
        // CoordGen✔️✔️:     operator-(const sketcherMinimizerPointF& p1)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         return sketcherMinimizerPointF(-p1.xp, -p1.yp);
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        Self::new(-self.x, -self.y)
    }
}
impl<T: Scalar> Mul<T> for Point {
    type Output = Self;
    fn mul(self, rhs: T) -> Self {
        // CoordGen✔️✔️:     template <typename T>
        // CoordGen✔️✔️:     friend inline const sketcherMinimizerPointF
        // CoordGen✔️✔️:     operator*(const sketcherMinimizerPointF& p1, T c)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         auto cf = static_cast<float>(c);
        // CoordGen✔️✔️:         return sketcherMinimizerPointF(p1.xp * cf, p1.yp * cf);
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        let c = rhs.into_float();
        Self::new(self.x * c, self.y * c)
    }
}
impl Mul<Point> for f32 {
    type Output = Point;
    fn mul(self, rhs: Point) -> Point {
        // CoordGen✔️✔️:     friend inline const sketcherMinimizerPointF
        // CoordGen✔️✔️:     operator*(float c, const sketcherMinimizerPointF& p1)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         return sketcherMinimizerPointF(p1.xp * c, p1.yp * c);
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        Point::new(rhs.x * self, rhs.y * self)
    }
}
impl<T: Scalar> Div<T> for Point {
    type Output = Self;
    fn div(self, rhs: T) -> Self {
        // CoordGen✔️✔️:     template <typename T>
        // CoordGen✔️✔️:     friend inline const sketcherMinimizerPointF
        // CoordGen✔️✔️:     operator/(const sketcherMinimizerPointF& p1, T c)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         auto cf = static_cast<float>(c);
        // CoordGen✔️✔️:         return sketcherMinimizerPointF(p1.xp / cf, p1.yp / cf);
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        let c = rhs.into_float();
        Self::new(self.x / c, self.y / c)
    }
}
impl AddAssign for Point {
    fn add_assign(&mut self, rhs: Self) {
        // CoordGen✔️✔️:     sketcherMinimizerPointF& operator+=(const sketcherMinimizerPointF& p)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         xp += p.xp;
        // CoordGen✔️✔️:         yp += p.yp;
        // CoordGen✔️✔️:         return *this;
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        self.x += rhs.x;
        self.y += rhs.y;
    }
}
impl SubAssign for Point {
    fn sub_assign(&mut self, rhs: Self) {
        // CoordGen✔️✔️:     sketcherMinimizerPointF& operator-=(const sketcherMinimizerPointF& p)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         xp -= p.xp;
        // CoordGen✔️✔️:         yp -= p.yp;
        // CoordGen✔️✔️:         return *this;
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        self.x -= rhs.x;
        self.y -= rhs.y;
    }
}
impl<T: Scalar> MulAssign<T> for Point {
    fn mul_assign(&mut self, rhs: T) {
        // CoordGen✔️✔️:     template <typename T> sketcherMinimizerPointF& operator*=(T c)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         xp *= static_cast<float>(c);
        // CoordGen✔️✔️:         yp *= static_cast<float>(c);
        // CoordGen✔️✔️:         return *this;
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        let c = rhs.into_float();
        self.x *= c;
        self.y *= c;
    }
}
impl<T: Scalar> DivAssign<T> for Point {
    fn div_assign(&mut self, rhs: T) {
        // CoordGen✔️✔️:     template <typename T> sketcherMinimizerPointF& operator/=(T c)
        // CoordGen✔️✔️:     {
        // CoordGen✔️✔️:         xp /= static_cast<float>(c);
        // CoordGen✔️✔️:         yp /= static_cast<float>(c);
        // CoordGen✔️✔️:         return *this;
        // CoordGen✔️✔️:     }
        // Behavior: source expression order, casts and strict branches are preserved.
        // Cost: fixed scalar work; no allocations or graph access.
        let c = rhs.into_float();
        self.x /= c;
        self.y /= c;
    }
}

pub(super) fn round_two(f: f32) -> f32 {
    // CoordGen✔️✔️:     void round(int precision = 2)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         if (precision == 2) {
    // CoordGen✔️✔️:             xp = roundToTwoDecimalDigits(xp);
    // CoordGen✔️✔️:             yp = roundToTwoDecimalDigits(yp);
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             xp = roundToPrecision(xp, precision);
    // CoordGen✔️✔️:             yp = roundToPrecision(yp, precision);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access._two
    (((f * 100.0) as f64 + 0.5).floor() * 0.01) as f32
}

pub(super) fn round_precision(f: f32, precision: i32) -> f32 {
    // CoordGen✔️✔️:     void round(int precision = 2)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         if (precision == 2) {
    // CoordGen✔️✔️:             xp = roundToTwoDecimalDigits(xp);
    // CoordGen✔️✔️:             yp = roundToTwoDecimalDigits(yp);
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             xp = roundToPrecision(xp, precision);
    // CoordGen✔️✔️:             yp = roundToPrecision(yp, precision);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access._precision
    (((f as f64 * 10.0_f64.powf(precision as f64) + 0.5).floor()) * 0.1_f64.powf(precision as f64))
        as f32
}

pub(super) fn dot(a: Point, b: Point) -> f32 {
    // CoordGen✔️✔️:     static float dotProduct(const sketcherMinimizerPointF& a,
    // CoordGen✔️✔️:                             const sketcherMinimizerPointF& b)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         return (a.x() * b.x() + a.y() * b.y());
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    a.x * b.x + a.y * b.y
}

pub(super) fn cross(a: Point, b: Point) -> f32 {
    // CoordGen✔️✔️:     static float crossProduct(const sketcherMinimizerPointF& a,
    // CoordGen✔️✔️:                               const sketcherMinimizerPointF& b)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         return (a.x() * b.y() - a.y() * b.x());
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    a.x * b.y - a.y * b.x
}

pub(super) fn intersection_of_segments(
    p: Point,
    s1p2: Point,
    q: Point,
    s2p2: Point,
    result: Option<&mut Point>,
) -> bool {
    // CoordGen✔️✔️:     static bool
    // CoordGen✔️✔️:     intersectionOfSegments(const sketcherMinimizerPointF& s1p1,
    // CoordGen✔️✔️:                            const sketcherMinimizerPointF& s1p2,
    // CoordGen✔️✔️:                            const sketcherMinimizerPointF& s2p1,
    // CoordGen✔️✔️:                            const sketcherMinimizerPointF& s2p2,
    // CoordGen✔️✔️:                            sketcherMinimizerPointF* result = nullptr)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         /*
    // CoordGen✔️✔️:                 Suppose the two line segments run from p to p + r and from q to
    // CoordGen✔️✔️:            q + s. Then any point on the first line is representable as p + t r
    // CoordGen✔️✔️:            (for a scalar parameter t) and any point on the second line as q + u
    // CoordGen✔️✔️:            s (for a scalar parameter u).
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                 The two lines intersect if we can find t and u such that:
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                     p + t r = q + u s
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                         Cross both sides with s, getting
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                         (p + t r) × s = (q + u s) × s
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                         And since s × s = 0, this means
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                         t (r × s) = (q − p) × s
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                         And therefore, solving for t:
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                             t = (q − p) × s / (r × s)
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                             In the same way, we can solve for u:
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 (p + t r) × r = (q + u s) × r
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 u (s × r) = (p − q) × r
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 u = (p − q) × r / (s × r)
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 To reduce the number of computation steps, it's
    // CoordGen✔️✔️:            convenient to rewrite this as follows (remembering that s × r = − r ×
    // CoordGen✔️✔️:            s):
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 u = (q − p) × r / (r × s)
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 Now there are five cases:
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 If r × s = 0 and (q − p) × r = 0, then the two
    // CoordGen✔️✔️:            lines are collinear. If in addition, either 0 ≤ (q − p) · r ≤ r · r
    // CoordGen✔️✔️:            or 0 ≤ (p − q) · s ≤ s · s, then the two lines are overlapping.
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 If r × s = 0 and (q − p) × r = 0, but neither 0
    // CoordGen✔️✔️:            ≤ (q − p) · r ≤ r · r nor 0 ≤ (p − q) · s ≤ s · s, then the two lines
    // CoordGen✔️✔️:            are collinear but disjoint.
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 If r × s = 0 and (q − p) × r ≠ 0, then the two
    // CoordGen✔️✔️:            lines are parallel and non-intersecting.
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 If r × s ≠ 0 and 0 ≤ t ≤ 1 and 0 ≤ u ≤ 1, the
    // CoordGen✔️✔️:            two line segments meet at the point p + t r = q + u s.
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:                                 Otherwise, the two line segments are not
    // CoordGen✔️✔️:            parallel but do not intersect.
    // CoordGen✔️✔️:         */
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         const sketcherMinimizerPointF& p = s1p1;
    // CoordGen✔️✔️:         sketcherMinimizerPointF r = s1p2 - s1p1;
    // CoordGen✔️✔️:         const sketcherMinimizerPointF& q = s2p1;
    // CoordGen✔️✔️:         sketcherMinimizerPointF s = s2p2 - s2p1;
    // CoordGen✔️✔️:         float rxs = crossProduct(r, s);
    // CoordGen✔️✔️:         if (rxs > -SKETCHER_EPSILON &&
    // CoordGen✔️✔️:             rxs < SKETCHER_EPSILON) { // parallel lines
    // CoordGen✔️✔️:             return false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         sketcherMinimizerPointF qminusp = q - p;
    // CoordGen✔️✔️:         float t = crossProduct(qminusp, s) / rxs;
    // CoordGen✔️✔️:         if (t < 0 || t > 1) {
    // CoordGen✔️✔️:             return false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float u = crossProduct(qminusp, r) / rxs;
    // CoordGen✔️✔️:         if (u < 0 || u > 1) {
    // CoordGen✔️✔️:             return false;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (result) {
    // CoordGen✔️✔️:             *result = p + t * r;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         return true;
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    let r = s1p2 - p;
    let s = s2p2 - q;
    let rxs = cross(r, s);
    if rxs > -EPSILON && rxs < EPSILON {
        return false;
    }
    let q_minus_p = q - p;
    let t = cross(q_minus_p, s) / rxs;
    if t < 0.0 || t > 1.0 {
        return false;
    }
    let u = cross(q_minus_p, r) / rxs;
    if u < 0.0 || u > 1.0 {
        return false;
    }
    if let Some(result) = result {
        *result = p + t * r;
    }
    true
}

pub(super) fn signed_angle(p1: Point, p2: Point, p3: Point) -> f32 {
    // CoordGen✔️✔️:     static float signedAngle(const sketcherMinimizerPointF& p1,
    // CoordGen✔️✔️:                              const sketcherMinimizerPointF& p2,
    // CoordGen✔️✔️:                              const sketcherMinimizerPointF& p3)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         sketcherMinimizerPointF v1 = p1 - p2;
    // CoordGen✔️✔️:         sketcherMinimizerPointF v2 = p3 - p2;
    // CoordGen✔️✔️:         return float(atan2(v1.x() * v2.y() - v1.y() * v2.x(),
    // CoordGen✔️✔️:                            v1.x() * v2.x() + v1.y() * v2.y()) *
    // CoordGen✔️✔️:                      180 / M_PI);
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    let v1 = p1 - p2;
    let v2 = p3 - p2;
    ((cross(v1, v2) as f64).atan2(dot(v1, v2) as f64) * 180.0 / std::f64::consts::PI) as f32
}

pub(super) fn unsigned_angle(p1: Point, p2: Point, p3: Point) -> f32 {
    // CoordGen✔️✔️:     static float unsignedAngle(const sketcherMinimizerPointF& p1,
    // CoordGen✔️✔️:                                const sketcherMinimizerPointF& p2,
    // CoordGen✔️✔️:                                const sketcherMinimizerPointF& p3)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         float x1 = p1.x();
    // CoordGen✔️✔️:         float y1 = p1.y();
    // CoordGen✔️✔️:         float x2 = p2.x();
    // CoordGen✔️✔️:         float y2 = p2.y();
    // CoordGen✔️✔️:         float x3 = p3.x();
    // CoordGen✔️✔️:         float y3 = p3.y();
    // CoordGen✔️✔️:         float v1x = x1 - x2;
    // CoordGen✔️✔️:         float v1y = y1 - y2;
    // CoordGen✔️✔️:         float v2x = x3 - x2;
    // CoordGen✔️✔️:         float v2y = y3 - y2;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         float d = sqrt(v1x * v1x + v1y * v1y) * sqrt(v2x * v2x + v2y * v2y);
    // CoordGen✔️✔️:         if (d < SKETCHER_EPSILON) {
    // CoordGen✔️✔️:             d = SKETCHER_EPSILON;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float cosine = (v1x * v2x + v1y * v2y) / d;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         if (cosine < -1) {
    // CoordGen✔️✔️:             cosine = -1;
    // CoordGen✔️✔️:         } else if (cosine > 1) {
    // CoordGen✔️✔️:             cosine = 1;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         return float((acos(cosine)) * 180 / M_PI);
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    let v1x = p1.x - p2.x;
    let v1y = p1.y - p2.y;
    let v2x = p3.x - p2.x;
    let v2y = p3.y - p2.y;
    let mut d =
        (((v1x * v1x + v1y * v1y) as f64).sqrt() * ((v2x * v2x + v2y * v2y) as f64).sqrt()) as f32;
    if d < EPSILON {
        d = EPSILON;
    }
    let mut cosine = (v1x * v2x + v1y * v2y) / d;
    if cosine < -1.0 {
        cosine = -1.0;
    } else if cosine > 1.0 {
        cosine = 1.0;
    }
    ((cosine as f64).acos() * 180.0 / std::f64::consts::PI) as f32
}

pub(super) fn points_coincide(p1: Point, p2: Point) -> bool {
    // CoordGen✔️✔️:     static bool pointsCoincide(const sketcherMinimizerPointF& p1,
    // CoordGen✔️✔️:                                const sketcherMinimizerPointF& p2)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         return ((p1 - p2).squareLength() < SKETCHER_EPSILON * SKETCHER_EPSILON);
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    (p1 - p2).square_length() < EPSILON * EPSILON
}

pub(super) fn same_side(p1: Point, p2: Point, line_p1: Point, line_p2: Point) -> bool {
    // CoordGen✔️✔️:     static bool sameSide(const sketcherMinimizerPointF& p1,
    // CoordGen✔️✔️:                          const sketcherMinimizerPointF& p2,
    // CoordGen✔️✔️:                          const sketcherMinimizerPointF& lineP1,
    // CoordGen✔️✔️:                          const sketcherMinimizerPointF& lineP2)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         float x = lineP2.x() - lineP1.x();
    // CoordGen✔️✔️:         float y = lineP2.y() - lineP1.y();
    // CoordGen✔️✔️:         //    ///cerr << "("<<p1.x()<<","<<p1.y()<<") ("<<p2.x
    // CoordGen✔️✔️:         //    ()<<","<<p2.y()<<")  ("<<lineP1.x()<<","<<lineP1.y()<<")
    // CoordGen✔️✔️:         //    ("<<lineP2.x ()<<","<<lineP2.y()<<")"<<endl;
    // CoordGen✔️✔️:         if (fabs(float(x)) > fabs((y))) { // what about q?
    // CoordGen✔️✔️:             float m = y / x;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             float d1 = p1.y() - lineP1.y() - m * (p1.x() - lineP1.x());
    // CoordGen✔️✔️:             float d2 = p2.y() - lineP1.y() - m * (p2.x() - lineP1.x());
    // CoordGen✔️✔️:             return (d2 * d1 > 0);
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:             float m = x / y;
    // CoordGen✔️✔️:             float d1 = p1.x() - lineP1.x() - m * (p1.y() - lineP1.y());
    // CoordGen✔️✔️:             float d2 = p2.x() - lineP1.x() - m * (p2.y() - lineP1.y());
    // CoordGen✔️✔️:             return (d2 * d1 > 0);
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    let x = line_p2.x - line_p1.x;
    let y = line_p2.y - line_p1.y;
    if x.abs() > y.abs() {
        let m = y / x;
        let d1 = p1.y - line_p1.y - m * (p1.x - line_p1.x);
        let d2 = p2.y - line_p1.y - m * (p2.x - line_p1.x);
        d2 * d1 > 0.0
    } else {
        let m = x / y;
        let d1 = p1.x - line_p1.x - m * (p1.y - line_p1.y);
        let d2 = p2.x - line_p1.x - m * (p2.y - line_p1.y);
        d2 * d1 > 0.0
    }
}

pub(super) fn project_point_on_line(p: Point, sp1: Point, sp2: Point) -> Point {
    // CoordGen✔️✔️:     static sketcherMinimizerPointF
    // CoordGen✔️✔️:     projectPointOnLine(const sketcherMinimizerPointF& p,
    // CoordGen✔️✔️:                        const sketcherMinimizerPointF& sp1,
    // CoordGen✔️✔️:                        const sketcherMinimizerPointF& sp2)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         sketcherMinimizerPointF l1 = p - sp1;
    // CoordGen✔️✔️:         sketcherMinimizerPointF l3 = sp2 - sp1;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         float segmentl2 = l3.squareLength();
    // CoordGen✔️✔️:         if (segmentl2 < SKETCHER_EPSILON) {
    // CoordGen✔️✔️:             segmentl2 = SKETCHER_EPSILON;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float t = sketcherMinimizerMaths::dotProduct(l1, l3) / segmentl2;
    // CoordGen✔️✔️:         return sp1 + t * l3;
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    let l1 = p - sp1;
    let l3 = sp2 - sp1;
    let mut segment_l2 = l3.square_length();
    if segment_l2 < EPSILON {
        segment_l2 = EPSILON;
    }
    let t = dot(l1, l3) / segment_l2;
    sp1 + t * l3
}

pub(super) fn squared_distance_point_segment(
    p: Point,
    sp1: Point,
    sp2: Point,
    return_t: Option<&mut f32>,
) -> f32 {
    // CoordGen✔️✔️:     static float squaredDistancePointSegment(const sketcherMinimizerPointF& p,
    // CoordGen✔️✔️:                                              const sketcherMinimizerPointF& sp1,
    // CoordGen✔️✔️:                                              const sketcherMinimizerPointF& sp2,
    // CoordGen✔️✔️:                                              float* returnT = nullptr)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         sketcherMinimizerPointF l1 = p - sp1;
    // CoordGen✔️✔️:         sketcherMinimizerPointF l2 = sp2 - p;
    // CoordGen✔️✔️:         sketcherMinimizerPointF l3 = sp2 - sp1;
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         float segmentl2 = l3.x() * l3.x() + l3.y() * l3.y();
    // CoordGen✔️✔️:         // float l1l =  sqrt ( l1.x () * l1.x () + l1.y() * l1.y() );
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         if (segmentl2 < SKETCHER_EPSILON) {
    // CoordGen✔️✔️:             segmentl2 = SKETCHER_EPSILON;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float t = (l1.x() * l3.x() + l1.y() * l3.y()) / segmentl2;
    // CoordGen✔️✔️:         if (returnT != nullptr) {
    // CoordGen✔️✔️:             if (t < 0) {
    // CoordGen✔️✔️:                 *returnT = 0;
    // CoordGen✔️✔️:             } else if (t > 1) {
    // CoordGen✔️✔️:                 *returnT = 1;
    // CoordGen✔️✔️:             } else {
    // CoordGen✔️✔️:                 *returnT = t;
    // CoordGen✔️✔️:             }
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         float squaredistance = 0.f;
    // CoordGen✔️✔️:         if (t < 0.f) {
    // CoordGen✔️✔️:             squaredistance = l1.x() * l1.x() + l1.y() * l1.y();
    // CoordGen✔️✔️:         } else if (t > 1.f) {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             squaredistance = l2.x() * l2.x() + l2.y() * l2.y();
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         } else {
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:             sketcherMinimizerPointF proj = sp1 + t * l3;
    // CoordGen✔️✔️:             sketcherMinimizerPointF l5 = p - proj;
    // CoordGen✔️✔️:             squaredistance = l5.x() * l5.x() + l5.y() * l5.y();
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:         if (squaredistance < SKETCHER_EPSILON) {
    // CoordGen✔️✔️:             squaredistance = SKETCHER_EPSILON;
    // CoordGen✔️✔️:         }
    // CoordGen✔️✔️:
    // CoordGen✔️✔️:         return squaredistance;
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    let l1 = p - sp1;
    let l2 = sp2 - p;
    let l3 = sp2 - sp1;
    let mut segment_l2 = l3.x * l3.x + l3.y * l3.y;
    if segment_l2 < EPSILON {
        segment_l2 = EPSILON;
    }
    let t = (l1.x * l3.x + l1.y * l3.y) / segment_l2;
    if let Some(return_t) = return_t {
        *return_t = if t < 0.0 {
            0.0
        } else if t > 1.0 {
            1.0
        } else {
            t
        };
    }
    let mut distance = if t < 0.0 {
        l1.x * l1.x + l1.y * l1.y
    } else if t > 1.0 {
        l2.x * l2.x + l2.y * l2.y
    } else {
        let proj = sp1 + t * l3;
        let l5 = p - proj;
        l5.x * l5.x + l5.y * l5.y
    };
    if distance < EPSILON {
        distance = EPSILON;
    }
    distance
}

pub(super) fn squared_distance(p1: Point, p2: Point) -> f32 {
    // CoordGen✔️✔️:     static float squaredDistance(const sketcherMinimizerPointF& p1,
    // CoordGen✔️✔️:                                  const sketcherMinimizerPointF& p2)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         return (p1.x() - p2.x()) * (p1.x() - p2.x()) +
    // CoordGen✔️✔️:                (p1.y() - p2.y()) * (p1.y() - p2.y());
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    (p1.x - p2.x) * (p1.x - p2.x) + (p1.y - p2.y) * (p1.y - p2.y)
}

pub(super) fn mirror_point(point: Point, segment_p1: Point, segment_p2: Point) -> Point {
    // CoordGen✔️✔️:     static sketcherMinimizerPointF
    // CoordGen✔️✔️:     mirrorPoint(const sketcherMinimizerPointF& point,
    // CoordGen✔️✔️:                 const sketcherMinimizerPointF& segmentPoint1,
    // CoordGen✔️✔️:                 const sketcherMinimizerPointF& segmentPoint2)
    // CoordGen✔️✔️:     {
    // CoordGen✔️✔️:         sketcherMinimizerPointF segmentV = segmentPoint2 - segmentPoint1;
    // CoordGen✔️✔️:         sketcherMinimizerPointF v2 = point - segmentPoint1;
    // CoordGen✔️✔️:         sketcherMinimizerPointF parallelComponent =
    // CoordGen✔️✔️:             v2.parallelComponent(segmentV);
    // CoordGen✔️✔️:         sketcherMinimizerPointF normalComponent = v2 - parallelComponent;
    // CoordGen✔️✔️:         return segmentPoint1 + parallelComponent - normalComponent;
    // CoordGen✔️✔️:     }
    // Behavior: source expression order, casts and strict branches are preserved.
    // Cost: fixed scalar work; no allocations or graph access.
    let segment_v = segment_p2 - segment_p1;
    let v2 = point - segment_p1;
    let parallel = v2.parallel_component(segment_v);
    let normal = v2 - parallel;
    segment_p1 + parallel - normal
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn source_rounding_preserves_float_product_and_negative_half_ties() {
        // Header: floor(f * 100 + 0.5) * 0.01. f*100 is binary32,
        // then +0.5/floor/*0.01 are binary64. Promoting f first differs here.
        assert_eq!(round_two(0.005).to_bits(), 0x3c23_d70a);
        assert_eq!(round_two(-0.005).to_bits(), 0);
        assert_eq!(round_two(-1.125).to_bits(), (-1.12_f32).to_bits());
        let mut point = Point::new(1.25, -1.25);
        point.round(1);
        assert_eq!(point, Point::new(1.3, -1.2));
    }

    #[test]
    fn source_length_threshold_normalization_and_rotation() {
        let mut tiny = Point::new(0.001, 0.0);
        assert_eq!(tiny.length().to_bits(), 0);
        tiny.normalize();
        assert_eq!(tiny, Point::new(0.001, 0.0));
        assert_eq!(Point::new(0.01, 0.0).length().to_bits(), 0);
        let mut point = Point::new(3.0, 4.0);
        assert_eq!(point.length(), 5.0);
        point.normalize();
        assert_eq!(point, Point::new(0.6, 0.8));
        point.rotate(1.0, 0.0);
        assert_eq!(point, Point::new(0.8, -0.6));
        assert_eq!(Point::new(f32::NAN, 0.0).length().to_bits(), 0);
        // The scalar template narrows before multiplication, including f64.
        assert_eq!(
            Point::new(1.0, 1.0) * (1.0_f64 + 2.0_f64.powi(-25)),
            Point::new(1.0, 1.0)
        );
    }

    #[test]
    fn source_intersections_include_endpoints_but_reject_collinear_segments() {
        let zero = Point::default();
        let x = Point::new(2.0, 0.0);
        let mut result = Point::new(99.0, 99.0);
        assert!(intersection_of_segments(
            zero,
            x,
            Point::new(1.0, -1.0),
            Point::new(1.0, 1.0),
            Some(&mut result)
        ));
        assert_eq!(result, Point::new(1.0, 0.0));
        assert!(intersection_of_segments(
            zero,
            x,
            x,
            Point::new(2.0, 2.0),
            None
        ));
        assert!(!intersection_of_segments(
            zero,
            x,
            Point::new(1.0, 0.0),
            Point::new(3.0, 0.0),
            Some(&mut result)
        ));
        assert_eq!(result, Point::new(1.0, 0.0));
        assert!(!same_side(zero, Point::new(1.0, 1.0), zero, x));
        assert!(!same_side(x, Point::new(1.0, 1.0), zero, zero));
    }

    #[test]
    fn source_distances_projection_angles_and_degenerate_mirror() {
        let zero = Point::default();
        let x = Point::new(2.0, 0.0);
        assert_eq!(
            project_point_on_line(Point::new(3.0, 1.0), zero, x),
            Point::new(3.0, 0.0)
        );
        let mut t = -99.0;
        assert_eq!(
            squared_distance_point_segment(zero, zero, x, Some(&mut t)),
            EPSILON
        );
        assert_eq!(t, 0.0);
        assert_eq!(
            squared_distance_point_segment(Point::new(3.0, 1.0), zero, x, Some(&mut t)),
            2.0
        );
        assert_eq!(t, 1.0);
        assert_eq!(signed_angle(x, zero, Point::new(0.0, 2.0)), 90.0);
        assert_eq!(unsigned_angle(zero, zero, zero), 90.0);
        assert!(!points_coincide(zero, Point::new(EPSILON, 0.0)));
        assert!(points_coincide(zero, Point::new(EPSILON * 0.5, 0.0)));
        assert_eq!(
            mirror_point(Point::new(1.0, 2.0), zero, x),
            Point::new(1.0, -2.0)
        );
        let invalid = mirror_point(x, zero, zero);
        assert!(invalid.x.is_nan() && invalid.y.is_nan());
    }
}
