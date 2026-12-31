// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
//! Double-double arithmetic: an unevaluated sum of two `f64`, about 32 digits.
//!
//! The operations are the ones Joldes, Muller and Popescu prove bounds for
//! (ACM Trans. Math. Softw. 44(2), 2017, doi:10.1145/3121432), on top of the
//! error-free transformations of `rgsafemath-core`. With `u = 2^-53` the
//! relative error is at most `3 u^2` for a sum (also under cancellation),
//! `2 u^2` for a [`Dd`] plus or times an `f64`, `7 u^2` for a product and
//! `15 u^2` for a quotient.
//!
//! [`dot2`] and [`muladd`] renormalise once instead of three times. Their error
//! is a multiple of `u^2` times the sum of the magnitudes of the two terms and
//! not of the result, which is what a recurrence or a Horner step needs.

use std::ops::{Add, Div, Mul, Neg, Sub};

use rgsafemath_core::eft::{fast_two_sum, two_prod_fma as two_prod, two_sum};
use rgsafemath_core::ldexp_f64;

/// Unevaluated sum `hi + lo` with `|lo| <= ulp(hi) / 2`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Dd {
    pub hi: f64,
    pub lo: f64,
}

/// `1/k!` for `k = 3 ..= 6`, and rounded to `f64` for `k = 7 ..= 12`.
const INV_FACT: [Dd; 4] = [
    Dd::new(0.16666666666666666, 9.25185853854297e-18),
    Dd::new(0.041666666666666664, 2.3129646346357427e-18),
    Dd::new(0.008333333333333333, 1.1564823173178714e-19),
    Dd::new(0.001388888888888889, -5.300543954373577e-20),
];
const INV_FACT_HIGH: [f64; 6] = [
    1.0 / 5040.0,
    1.0 / 40320.0,
    1.0 / 362880.0,
    1.0 / 3628800.0,
    1.0 / 39916800.0,
    1.0 / 479001600.0,
];

impl Dd {
    pub const ZERO: Dd = Dd::new(0.0, 0.0);
    pub const HALF: Dd = Dd::new(0.5, 0.0);
    pub const ONE: Dd = Dd::new(1.0, 0.0);
    pub const PI: Dd = Dd::new(std::f64::consts::PI, 1.2246467991473532e-16);
    pub const LN_2: Dd = Dd::new(std::f64::consts::LN_2, 2.3190468138462996e-17);

    #[inline]
    pub const fn new(hi: f64, lo: f64) -> Self {
        Dd { hi, lo }
    }

    /// The exact sum of two `f64`.
    #[inline]
    pub fn sum(a: f64, b: f64) -> Self {
        let (hi, lo) = two_sum(a, b);
        Dd { hi, lo }
    }

    /// `self * f` for a power of two `f`, which is exact.
    #[inline]
    pub fn times_power(self, f: f64) -> Self {
        Dd::new(self.hi * f, self.lo * f)
    }

    /// `self * 2^k`.
    #[inline]
    pub fn scale(self, k: i32) -> Self {
        Dd::new(ldexp_f64(self.hi, k), ldexp_f64(self.lo, k))
    }

    /// Square root of a positive number, to `25/8 u^2` (Lefevre, Louvet, Muller,
    /// Picot and Rideau, ACM Trans. Math. Softw. 49(1), 2023,
    /// doi:10.1145/3568672).
    #[inline]
    pub fn sqrt(self) -> Self {
        let s = self.hi.sqrt();
        fast(s, (self.lo + (-s).mul_add(s, self.hi)) / (2.0 * s))
    }

    /// `(m, k)` with `exp(self) = m * 2^k` and `m` near 1.
    ///
    /// `self - k ln 2` is divided by `2^6` and `expm1` of it, a degree-12 Taylor
    /// sum with remainder below 1e-36 of it, is squared back six times as
    /// `y^2 + 2 y`, which keeps the error of `y` relative. The result is good to
    /// a few units of 1e-32 plus the error of the argument.
    pub fn exp(self) -> (Dd, i32) {
        let k = (self.hi / Dd::LN_2.hi).round();
        let r = (self - Dd::LN_2 * k).times_power(1.0 / 64.0);
        let tail = INV_FACT_HIGH
            .iter()
            .rev()
            .fold(0.0, |tail, &c| tail * r.hi + c);
        let mut y = INV_FACT[3] + tail * r.hi;
        for &c in INV_FACT[..3].iter().rev() {
            y = muladd(y, r, c);
        }
        y = muladd(muladd(y, r, Dd::HALF), r, Dd::ONE) * r;
        for _ in 0..6 {
            y = muladd(y, y, y.times_power(2.0));
        }
        (y + 1.0, k as i32)
    }

    /// Natural logarithm of a positive number: one Newton step on the `f64`
    /// value. The error is below 1e-31 times the larger of 1 and the result.
    pub fn ln(self) -> Dd {
        let y = rgsafemath_core::ln_certified(self.hi);
        let (m, k) = Dd::from(-y).exp();
        let e = self.scale(k) * m - 1.0;
        e - 0.5 * (e.hi * e.hi) + y
    }
}

/// Fast2Sum as a [`Dd`]; `|a| >= |b|` or `a = 0`.
#[inline]
fn fast(a: f64, b: f64) -> Dd {
    let (hi, lo) = fast_two_sum(a, b);
    Dd { hi, lo }
}

/// `x - y` with an error of at most `3 u^2 (|x| + |y|)`.
#[inline]
pub(crate) fn diff(x: Dd, y: Dd) -> Dd {
    let (s, e) = two_sum(x.hi, -y.hi);
    fast(s, e + (x.lo - y.lo))
}

/// `a*x + b*y` with an error of at most `19 u^2 (|a*x| + |b*y|)`.
///
/// Each product contributes `8 u^2` of itself: 1 for the term lo*lo that is
/// left out, 1 for each rounded cross product, 2 for their sum and 3 for its sum
/// with the error of the leading product. The two sums that follow add 3 and 4,
/// and the last step at most 4 when the leading terms cancel.
#[inline]
pub(crate) fn dot2(a: Dd, x: Dd, b: Dd, y: Dd) -> Dd {
    let (p, ep) = two_prod(a.hi, x.hi);
    let (q, eq) = two_prod(b.hi, y.hi);
    let (s, e) = two_sum(p, q);
    let ep = ep + (a.hi * x.lo + a.lo * x.hi);
    let eq = eq + (b.hi * y.lo + b.lo * y.hi);
    fast(s, e + (ep + eq))
}

/// `a*x + b` with an error of at most `19 u^2 |a*x| + 5 u^2 |b|`, counted as in
/// [`dot2`].
#[inline]
pub(crate) fn muladd(a: Dd, x: Dd, b: Dd) -> Dd {
    let (p, ep) = two_prod(a.hi, x.hi);
    let (s, e) = two_sum(b.hi, p);
    let ep = ep + (a.hi * x.lo + a.lo * x.hi);
    fast(s, e + (ep + b.lo))
}

/// [`muladd`] for an `f64` factor.
#[inline]
pub(crate) fn muladd_f64(a: Dd, x: f64, b: Dd) -> Dd {
    let (p, ep) = two_prod(a.hi, x);
    let (s, e) = two_sum(b.hi, p);
    fast(s, e + ((ep + a.lo * x) + b.lo))
}

/// The `e` of `|x| = m * 2^e` with `m` in `[1/2, 1)`, for finite nonzero `x`.
#[inline]
pub(crate) fn exponent(x: f64) -> i32 {
    let biased = |x: f64| ((x.to_bits() >> 52) & 0x7ff) as i32;
    if x.is_subnormal() {
        // 2^54 makes any subnormal number a normal one.
        biased(x * 18014398509481984.0) - 1022 - 54
    } else {
        biased(x) - 1022
    }
}

impl From<f64> for Dd {
    #[inline]
    fn from(x: f64) -> Self {
        Dd::new(x, 0.0)
    }
}

impl Neg for Dd {
    type Output = Dd;
    #[inline]
    fn neg(self) -> Dd {
        Dd::new(-self.hi, -self.lo)
    }
}

// AccurateDWPlusDW, Algorithm 6 of Joldes, Muller and Popescu.
impl Add for Dd {
    type Output = Dd;
    #[inline]
    fn add(self, y: Dd) -> Dd {
        let (sh, sl) = two_sum(self.hi, y.hi);
        let (th, tl) = two_sum(self.lo, y.lo);
        let (vh, vl) = fast_two_sum(sh, sl + th);
        fast(vh, tl + vl)
    }
}

// DWPlusFP, Algorithm 4.
impl Add<f64> for Dd {
    type Output = Dd;
    #[inline]
    fn add(self, y: f64) -> Dd {
        let (sh, sl) = two_sum(self.hi, y);
        fast(sh, self.lo + sl)
    }
}

impl Sub for Dd {
    type Output = Dd;
    #[inline]
    fn sub(self, y: Dd) -> Dd {
        self + (-y)
    }
}

impl Sub<f64> for Dd {
    type Output = Dd;
    #[inline]
    fn sub(self, y: f64) -> Dd {
        self + (-y)
    }
}

impl Sub<Dd> for f64 {
    type Output = Dd;
    #[inline]
    fn sub(self, y: Dd) -> Dd {
        -y + self
    }
}

// DWTimesDW1, Algorithm 10.
impl Mul for Dd {
    type Output = Dd;
    #[inline]
    fn mul(self, y: Dd) -> Dd {
        let (ch, cl) = two_prod(self.hi, y.hi);
        fast(ch, cl + (self.hi * y.lo + self.lo * y.hi))
    }
}

// DWTimesFP3, Algorithm 9.
impl Mul<f64> for Dd {
    type Output = Dd;
    #[inline]
    fn mul(self, y: f64) -> Dd {
        let (ch, cl) = two_prod(self.hi, y);
        fast(ch, self.lo.mul_add(y, cl))
    }
}

// DWDivDW2, Algorithm 17, with the product y * th from DWTimesFP1, Algorithm 7.
impl Div for Dd {
    type Output = Dd;
    #[inline]
    fn div(self, y: Dd) -> Dd {
        let th = self.hi / y.hi;
        let (ch, cl) = two_prod(y.hi, th);
        let (sh, sl) = fast_two_sum(ch, y.lo * th);
        let (rh, rl) = fast_two_sum(sh, sl + cl);
        fast(th, ((self.hi - rh) + (self.lo - rl)) / y.hi)
    }
}

// DWDivFP3, Algorithm 15.
impl Div<f64> for Dd {
    type Output = Dd;
    #[inline]
    fn div(self, y: f64) -> Dd {
        let th = self.hi / y;
        let (ph, pl) = two_prod(th, y);
        fast(th, ((self.hi - ph) - pl + self.lo) / y)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A positive decimal number with a point, digit by digit. That costs a few
    /// units of 1e-32.
    pub(crate) fn decimal(text: &str) -> Dd {
        let (whole, part) = text.split_once('.').expect("a decimal point");
        let digits = |start: Dd, text: &str| {
            text.bytes()
                .fold(start, |z, c| z * 10.0 + f64::from(c - b'0'))
        };
        let power = part.bytes().fold(Dd::ONE, |p, _| p * 10.0);
        digits(digits(Dd::ZERO, whole), part) / power
    }

    #[track_caller]
    fn near(z: Dd, reference: Dd, tol: f64) {
        let gap = (z - reference).hi.abs();
        let size = if reference.hi == 0.0 {
            1.0
        } else {
            reference.hi.abs()
        };
        assert!(gap <= tol * size, "{z:?} against {reference:?}: {gap:e}");
    }

    #[test]
    fn operations_invert_each_other() {
        let a = decimal("1.414213562373095048801688724209698078569672");
        let b = decimal("2.302585092994045684017991454684364207601101");
        near((a + b) - b, a, 4.0e-32);
        near((a * b) / b, a, 4.0e-32);
        near(a * 3.0 - a - a - a, Dd::ZERO, 1.0e-31);
        near((a / 7.0) * 7.0, a, 4.0e-32);
        near(1.0 - (1.0 - a), a, 4.0e-32);
        near(Dd::from(2.0).sqrt(), a, 2.0e-32);
        near((a * a).sqrt(), a, 4.0e-32);
    }

    #[test]
    fn fused_kernels_match_separate_operations() {
        let a = decimal("1.414213562373095048801688724209698078569672");
        let b = decimal("2.302585092994045684017991454684364207601101");
        let c = decimal("0.577215664901532860606512090082402431042159");
        let d = decimal("3.141592653589793238462643383279502884197169");
        near(dot2(a, b, c, d), a * b + c * d, 1.0e-31);
        near(muladd(a, b, -c), a * b - c, 1.0e-31);
        near(muladd_f64(a, -0.7, c), a * (-0.7) + c, 1.0e-31);
        near(diff(a, b), a - b, 1.0e-31);
        // The products cancel, so the bound is relative to one of them.
        let gap = dot2(a, b, -b, a);
        assert!(gap.hi.abs() <= 1.0e-31, "{gap:?}");
    }

    #[test]
    fn exponential_and_logarithm() {
        let (m, k) = Dd::ONE.exp();
        let e = decimal("2.718281828459045235360287471352662497757247");
        near(m.scale(k), e, 1.0e-31);
        let (m, k) = Dd::from(50.0).exp();
        let e50 = decimal("5184705528587072464087.45332293348538482747");
        near(m.scale(k), e50, 1.0e-30);
        let ln10 = decimal("2.302585092994045684017991454684364207601101");
        near(Dd::from(10.0).ln(), ln10, 1.0e-31);
        near(e.ln(), Dd::ONE, 1.0e-31);
    }

    #[test]
    fn exponent_covers_the_whole_range() {
        assert_eq!(exponent(1.0), 1);
        assert_eq!(exponent(-0.75), 0);
        assert_eq!(exponent(f64::MAX), 1024);
        assert_eq!(exponent(f64::MIN_POSITIVE), -1021);
        assert_eq!(exponent(f64::from_bits(1)), -1073);
    }
}
