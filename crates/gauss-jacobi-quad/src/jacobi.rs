// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
//! Monic Jacobi polynomials, their norm and their moments in double-double.
//!
//! Values that can leave the range of an `f64` are pairs `(m, e)` for
//! `m * 2^e`.

use crate::dd::{diff, dot2, exponent, muladd, muladd_f64, Dd};

/// Largest exponent of the weight the recurrence takes: it needs the fourth
/// power of `a + b` as an `f64`.
pub(crate) const MAX_PARAMETER: f64 = 1.0e60;

// Scaled recurrences keep their values between 2^-400 and 2^400.
const RESCALE_BITS: i32 = 400;
const BIG: f64 = f64::from_bits((1023 + RESCALE_BITS as u64) << 52);
const SMALL: f64 = f64::from_bits((1023 - RESCALE_BITS as u64) << 52);

// Series coefficients. The terms that carry a Dd coefficient are the ones whose
// f64 rounding error would be above 1e-33 of the sum.

/// `1/(2k (2k-1))` for `k = 1 ..= 7` and `k = 8 ..= 14`.
const LOG_SERIES: [Dd; 7] = [
    Dd::new(0.5, 0.0),
    Dd::new(0.08333333333333333, 4.625929269271485e-18),
    Dd::new(0.03333333333333333, 4.625929269271486e-19),
    Dd::new(0.017857142857142856, 9.912705577010326e-19),
    Dd::new(0.011111111111111112, -4.2404351634988616e-19),
    Dd::new(0.007575757575757576, -2.1026951223961299e-19),
    Dd::new(0.005494505494505495, -4.2891514515910067e-19),
];
const LOG_SERIES_HIGH: [f64; 7] = [
    1.0 / 240.0,
    1.0 / 306.0,
    1.0 / 380.0,
    1.0 / 462.0,
    1.0 / 552.0,
    1.0 / 650.0,
    1.0 / 756.0,
];

/// Stirling coefficients `B(2k) / (2k (2k-1))` for `k = 1 ..= 5` and
/// `k = 6 ..= 16`.
const STIRLING: [Dd; 5] = [
    Dd::new(0.08333333333333333, 4.625929269271485e-18),
    Dd::new(-0.002777777777777778, 1.0601087908747154e-19),
    Dd::new(0.0007936507936507937, 6.883823317368282e-22),
    Dd::new(-0.0005952380952380953, 5.36938218754726e-20),
    Dd::new(0.0008417508417508417, 3.6870174889237694e-20),
];
const STIRLING_HIGH: [f64; 11] = [
    -0.0019175269175269176,
    0.00641025641025641,
    -0.029550653594771242,
    0.17964437236883057,
    -1.3924322169059011,
    13.402864044168393,
    -156.84828462600203,
    2193.1033333333335,
    -36108.77125372499,
    691472.268851313,
    -15238221.539407415,
];

/// Sum of `head[0] + head[1] x + ... + high[0] x^head.len() + ...`.
fn polynomial(head: &[Dd], high: &[f64], x: Dd) -> Dd {
    let tail = high.iter().rev().fold(0.0, |tail, &c| tail * x.hi + c);
    match head.split_last() {
        Some((&last, rest)) => rest
            .iter()
            .rev()
            .fold(last + tail * x.hi, |y, &c| muladd(y, x, c)),
        None => Dd::from(tail),
    }
}

/// Remainder of the Stirling series, `log G(z) - (z-1/2) log(z) + z -
/// log(2 pi)/2` at `z = 1/inv >= 20`, where 16 terms leave less than 1e-34.
fn stirling_tail(inv: Dd) -> Dd {
    polynomial(&STIRLING, &STIRLING_HIGH, inv * inv) * inv
}

/// Zeroth moment `2^(a+b+1) B(a+1, b+1)` for any `a, b > -1`.
///
/// A finite product gives it when an exponent is a small integer. Otherwise,
/// with `A = a + 1`, `B = b + 1` and `H = (A + B)/2`, both `A` and `B` at least
/// 20, it is
///
/// `sqrt(pi H / (A B)) exp(A log(A/H) + B log(B/H) + c(A) + c(B) - c(2H))`,
///
/// `c` being the Stirling remainder. The two products almost cancel when `A` is
/// close to `B`. They are then summed as the series `2H sum t^(2k) / (2k (2k-1))`
/// in `t = (A - B)/(2H)`, so no term is large unless the moment is. A smaller
/// argument is raised with `mu0(a, b) = mu0(a+1, b) H/A`.
///
/// `None` when the exponent of two would exceed `2^30`.
pub(crate) fn moment(a: Dd, b: Dd) -> Option<(Dd, i32)> {
    if takes_product(a, b) {
        return Some(moment_product(a.hi as i32, b));
    } else if takes_product(b, a) {
        return Some(moment_product(b.hi as i32, a));
    }

    let mut p = a + 1.0;
    let mut q = b + 1.0;
    let mut h = (p + q).times_power(0.5);
    let mut num = Dd::ONE;
    let mut den = Dd::ONE;
    let mut e = 0;
    while p.hi.min(q.hi) < 20.0 {
        num = num * h;
        let least = if p.hi <= q.hi { &mut p } else { &mut q };
        den = den * *least;
        *least = *least + 1.0;
        // At most 40 factors, so only large ones need care.
        if h.hi > 1024.0 {
            let k = exponent(num.hi);
            num = num.scale(-k);
            e += k;
        }
        h = h + 0.5;
    }

    let t = (p - q).times_power(0.5) / h;
    let mut y = if t.hi.abs() < 0.0625 {
        let t2 = t * t;
        (polynomial(&LOG_SERIES, &LOG_SERIES_HIGH, t2) * t2 * h).times_power(2.0)
    } else {
        p * (p / h).ln() + q * (q / h).ln()
    };
    if y.hi.abs() >= 0.69 * f64::from(1 << 30) {
        return None;
    }
    let p = Dd::ONE / p;
    let q = Dd::ONE / q;
    y = y + (stirling_tail(p) + stirling_tail(q) - stirling_tail(Dd::HALF / h));
    let (t, k) = y.exp();
    Some(((num / den) * t * (Dd::PI * h * p * q).sqrt(), e + k))
}

/// True when `a` is an integer and the product of `a + 1` factors up to
/// `a + b + 1` stays below `2^660`.
fn takes_product(a: Dd, b: Dd) -> bool {
    a.lo == 0.0 && a.hi.trunc() == a.hi && (0.0..=64.0).contains(&a.hi) && b.hi <= 1024.0
}

/// The moment for an integer first exponent `j`:
/// `2^(j+b+1) j! / ((b+1) (b+2) ... (b+j+1))`.
fn moment_product(j: i32, b: Dd) -> (Dd, i32) {
    let mut num = Dd::ONE;
    let mut den = b + 1.0;
    for i in 1..=j {
        num = num * f64::from(i);
        den = den * (b + f64::from(i + 1));
    }
    let whole = b.hi.round();
    let e = j + 1 + whole as i32;
    let part = b - whole;
    if part.hi == 0.0 {
        (num / den, e)
    } else {
        let (m, k) = (part * Dd::LN_2).exp();
        ((num / den) * m, e + k)
    }
}

/// Weight of the fixed node -1 next to `n` free nodes.
///
/// With `both` the end +1 is a node as well (Lobatto), otherwise the rule is a
/// Radau rule. With `c = 1` or `c = 0` for the two cases it is
/// `mu0(a+c, b)/2^c` times the product of
/// `k (k+a+c) / ((k+b+1) (k+a+b+c+1))` over `k = 1 ..= n`. Exchange `a` and `b`
/// for the node +1. Gautschi, Math. Comput. Simulation 54, 2000,
/// doi:10.1016/S0378-4754(00)00179-8 and Numer. Algorithms 25, 2000,
/// doi:10.1023/A:1016689830453.
pub(crate) fn end_weight(n: usize, a: Dd, b: Dd, both: bool) -> Option<(Dd, i32)> {
    let ac = if both { a + 1.0 } else { a };
    let abc = ac + b;
    let (mut m, mut e) = moment(ac, b)?;
    e -= i32::from(both);
    for k in 1..=n {
        let k = k as f64;
        m = m * (((ac + k) * k) / ((b + (k + 1.0)) * (abc + (k + 1.0))));
        raise(&mut m, &mut e);
    }
    Some((m, e))
}

/// Bring a positive value that has become small back by a power of two.
fn raise(m: &mut Dd, e: &mut i32) {
    if m.hi < SMALL {
        *m = m.times_power(BIG);
        *e -= RESCALE_BITS;
    }
}

/// Coefficients of `p[k+1] = (x - al[k]) p[k] - be[k-1] p[k-1]`, `n` of each.
///
/// The last `be` does not enter `p[n]`; [`norm`] and [`slope`] use it.
pub(crate) struct Recurrence {
    pub al: Vec<Dd>,
    pub be: Vec<Dd>,
}

pub(crate) fn recurrence(n: usize, a: Dd, b: Dd) -> Recurrence {
    let ab = a + b;
    if a == b {
        // al = 0 and be = k (k+2a) / ((2k+2a)^2 - 1), where 1 + 2a cancels from
        // the first one.
        let be = (1..=n)
            .map(|k| {
                let k = k as f64;
                if k == 1.0 {
                    return Dd::ONE / (ab + 3.0);
                }
                let s = ab + 2.0 * k;
                ((ab + k) * k) / (s * s - 1.0)
            })
            .collect();
        return Recurrence {
            al: vec![Dd::ZERO; n],
            be,
        };
    }
    let mut al = Vec::with_capacity(n);
    let mut be = Vec::with_capacity(n);
    let gap = b - a;
    al.push(gap / (ab + 2.0));
    let gap = gap * ab;
    for k in 1..=n {
        let rk = k as f64;
        let s = ab + 2.0 * rk;
        let s2 = s * s;
        if k < n {
            al.push(gap / (s2 + s.times_power(2.0)));
        }
        be.push(if k == 1 {
            // (1 + a + b) cancels, and it may be zero.
            ((a + 1.0) * (b + 1.0)).times_power(4.0) / (s2 * (s + 1.0))
        } else {
            (((a + rk) * (b + rk)) * ((ab + rk) * (4.0 * rk))) / (s2 * (s2 - 1.0))
        });
    }
    Recurrence { al, be }
}

/// `(2n+a+b+1) mu0 be[0] ... be[n-1]`.
///
/// The weight at a zero `x` is this over `(1 - x^2) p[n]'(x)^2`.
pub(crate) fn norm(n: usize, a: Dd, b: Dd, be: &[Dd]) -> Option<(Dd, i32)> {
    let (mut m, mut e) = moment(a, b)?;
    m = m * (a + b + (2 * n + 1) as f64);
    for &beta in be {
        m = m * beta;
        raise(&mut m, &mut e);
    }
    Some((m, e))
}

/// Monic `p[n] = p * 2^e` and `p[n-1] = pm * 2^e` at a point.
pub(crate) struct Value {
    pub p: Dd,
    pub pm: Dd,
    pub e: i32,
    /// Number of zeros of `p[n]` above the point: the sign changes of
    /// `p[0] ..= p[n]`, or up to `p[n-1]` when `p[n]` is zero.
    pub above: usize,
}

pub(crate) fn eval(rec: &Recurrence, x: Dd) -> Value {
    let mut v = Value {
        p: x - rec.al[0],
        pm: Dd::ONE,
        e: 0,
        above: 0,
    };
    let mut negative = false;
    let mut count = |p: f64| {
        if p != 0.0 && (p < 0.0) != negative {
            negative = !negative;
            v.above += 1;
        }
    };
    count(v.p.hi);
    for (&al, &be) in rec.al[1..].iter().zip(&rec.be) {
        let next = dot2(diff(x, al), v.p, -be, v.pm);
        v.pm = v.p;
        v.p = next;
        count(next.hi);
        let size = v.p.hi.abs().max(v.pm.hi.abs());
        if !(SMALL..=BIG).contains(&size) {
            let (f, shift) = if size < SMALL {
                (BIG, -RESCALE_BITS)
            } else {
                (SMALL, RESCALE_BITS)
            };
            v.p = v.p.times_power(f);
            v.pm = v.pm.times_power(f);
            v.e += shift;
        }
    }
    v
}

/// Derivative of monic `p[n]` at `x`, with the exponent of `v`; `be` is the last
/// coefficient of its [`Recurrence`].
pub(crate) fn slope(n: usize, a: Dd, b: Dd, be: Dd, x: Dd, v: &Value) -> Dd {
    let n = n as f64;
    let s = a + b + 2.0 * n;
    let mut d = (be * (s + 1.0)) * v.pm;
    if v.p.hi != 0.0 {
        d = d + (((a - b) / s - x) * n) * v.p;
    }
    d / ((1.0 - x) * (x + 1.0))
}

/// Taylor terms `t[k] = h^k p^(k) / k!` of a solution of the Jacobi equation.
///
/// `t[k+2] = (c + d u[k]) t[k+1] + f v[k] t[k]`. The sum ends at the degree
/// `deg`, or after two terms in a row for which `k grow^k |t[k]|` is at most `tol`
/// times the largest term. Once two terms in a row are below `2^-40` of the
/// largest one the recurrence goes on in `f64`, whose rounding errors are then
/// below 1e-27 of it.
pub(crate) struct Taylor {
    t: Vec<Dd>,
    /// Last index before the terms continue in `f64`.
    head: usize,
}

/// Coefficients of the recurrence of a [`Taylor`] series.
pub(crate) struct Ode<'a> {
    pub u: &'a [Dd],
    pub v: &'a [Dd],
    pub c: Dd,
    pub d: Dd,
    pub f: Dd,
}

impl Taylor {
    pub fn new(ode: &Ode, t0: Dd, t1: Dd, deg: usize, grow: f64, tol: f64) -> Option<Self> {
        const TAIL: f64 = 1.0 / (1_u64 << 40) as f64;
        let mut t = vec![t0, t1];
        t.truncate(deg + 1);
        let mut head = t.len() - 1;
        let mut largest = t0.hi.abs().max(t1.hi.abs());
        let mut weight = grow;
        let mut small = 0;
        let mut minor = 0;
        for k in 0..deg.saturating_sub(1) {
            let (&u, &v) = (ode.u.get(k)?, ode.v.get(k)?);
            let next = if minor < 2 {
                head = k + 2;
                dot2(muladd(ode.d, u, ode.c), t[k + 1], ode.f * v, t[k])
            } else {
                let c = ode.c.hi + ode.d.hi * u.hi;
                Dd::from(c * t[k + 1].hi + ode.f.hi * v.hi * t[k].hi)
            };
            t.push(next);
            weight *= grow;
            let term = next.hi.abs();
            largest = largest.max(term);
            if minor < 2 {
                minor = if term <= TAIL * largest { minor + 1 } else { 0 };
            }
            if term * weight * (k + 2) as f64 <= tol * largest {
                small += 1;
                if small == 2 {
                    break;
                }
            } else {
                small = 0;
            }
        }
        Some(Taylor { t, head })
    }

    /// Value and derivative with respect to `s` of `sum t[k] s^k` in `f64`.
    pub fn rough(&self, s: f64) -> (f64, f64) {
        self.t.iter().rev().fold((0.0, 0.0), |(p, d), t| {
            let d = d * s + p;
            (p * s + t.hi, d)
        })
    }

    /// The same with the terms up to `head` in double-double.
    pub fn sum(&self, s: f64) -> (Dd, Dd) {
        let (low, high) = self.t.split_at(self.head + 1);
        let (p, d) = high.iter().rev().fold((0.0, 0.0), |(p, d), t| {
            let d = d * s + p;
            (p * s + t.hi, d)
        });
        low.iter()
            .rev()
            .fold((Dd::from(p), Dd::from(d)), |(p, d), &t| {
                let d = muladd_f64(d, s, p);
                (muladd_f64(p, s, t), d)
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[track_caller]
    fn near(got: Option<(Dd, i32)>, reference: Dd, tol: f64) {
        let (m, e) = got.expect("a finite exponent");
        let gap = ((m.scale(e) - reference) / reference).hi.abs();
        assert!(gap <= tol, "{m:?} * 2^{e} against {reference:?}: {gap:e}");
    }

    #[test]
    fn moments_with_closed_forms() {
        let half = Dd::HALF;
        near(moment(-half, -half), Dd::PI, 1.0e-30);
        near(moment(half, half), Dd::PI.times_power(0.5), 1.0e-30);
        near(moment(half, -half), Dd::PI, 1.0e-30);
        near(moment(Dd::ZERO, Dd::ZERO), Dd::from(2.0), 1.0e-31);
        // mu0(a, 0) = 2^(a+1) / (a+1).
        let (m, e) = moment(Dd::ZERO, Dd::from(1.0e8)).unwrap();
        near(
            Some((m, e - 100_000_001)),
            Dd::ONE / (Dd::from(1.0e8) + 1.0),
            1.0e-22,
        );
    }

    #[test]
    fn product_and_stirling_forms_agree() {
        // mu0(a, b) = mu0(a+1, b) (a+b+2) / (2 (a+1)) leads from an integer above
        // the limit of the product form to one below it.
        let b = Dd::from(0.3);
        let above = Dd::from(65.0);
        let (m, e) = moment(above, b).unwrap();
        let a = Dd::from(64.0);
        let lowered = m * ((a + b + 2.0) / ((a + 1.0) * 2.0));
        let (direct, k) = moment(a, b).unwrap();
        near(Some((lowered, e)), direct.scale(k), 1.0e-30);
    }

    #[test]
    fn moment_refuses_huge_exponents() {
        assert!(moment(Dd::from(1.0e30), Dd::from(0.5)).is_none());
        assert!(moment(Dd::from(1.0e30), Dd::from(1.0e30)).is_some());
    }

    #[test]
    fn fixed_nodes_of_the_legendre_weight() {
        for n in [2_usize, 3, 40, 401] {
            let free = n as f64;
            let radau = Dd::from(2.0) / (free * free);
            near(end_weight(n - 1, Dd::ZERO, Dd::ZERO, false), radau, 1.0e-28);
            let lobatto = Dd::from(2.0) / (free * (free - 1.0));
            near(
                end_weight(n - 2, Dd::ZERO, Dd::ZERO, true),
                lobatto,
                1.0e-28,
            );
        }
    }

    #[test]
    fn eval_counts_the_zeros_above_the_point() {
        let rec = recurrence(7, Dd::from(0.5), Dd::from(-0.25));
        let counts: Vec<usize> = (0..=20)
            .map(|i| eval(&rec, Dd::from(-1.0 + 0.1 * f64::from(i))).above)
            .collect();
        assert_eq!((counts[0], counts[20]), (7, 0));
        assert!(counts.windows(2).all(|w| w[0] >= w[1]));
    }
}
