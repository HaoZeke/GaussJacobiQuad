// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
//! Fourth-order globally convergent iteration for Gauss-Jacobi rules.
//!
//! The nodes are found one after the other, outwards from the point where they
//! are densest, with the iteration of Segura (SIAM J. Numer. Anal. 48(2), 2010,
//! doi:10.1137/090747762) in the form Gil, Segura and Temme give for
//! Gauss-Jacobi quadrature (Numer. Algorithms 87, 2021,
//! doi:10.1007/s11075-020-01012-6; SIAM J. Sci. Comput. 48(3), 2026,
//! doi:10.1137/25M1755448). It is the method `gst` of the Fortran library.
//!
//! In the variable `z = artanh(x)` the function
//! `(1-x)^(a/2) (1+x)^(b/2) P_n(x)` satisfies `y'' + Omega y = 0`, where
//!
//! ```text
//! Omega(x) = Omega_max - (L^2 - 1)/4 (x - x_e)^2,    L = 2n + a + b + 1,
//! x_e = (b^2 - a^2)/(L^2 - 1),
//! Omega_max = (4 lam + 2(a+b)) (4 lam + 2(a+b) + 4ab) / (4 (L^2 - 1)),
//! lam = n(n + a + b + 1).
//! ```
//!
//! `Omega` decreases away from `x_e`. The step `-arctan(sqrt(Omega) y/y') /
//! sqrt(Omega)`, with the branch that points outwards, therefore never passes
//! the next zero, needs no starting value and has order four.
//!
//! `P_n` at the iterates comes from its Taylor series about the last node, whose
//! coefficients follow from the Jacobi differential equation. The coefficients,
//! the last correction and the node are double-double: one recurrence at `x_e`
//! fixes `P_n`, and the error of a march over all nodes stays far below one unit
//! in the last place. The iteration itself needs only `f64`.
//!
//! At most one zero lies where `Omega < 0`, the outermost one on a side whose
//! exponent is negative. It is the least zero of the hypergeometric series in
//! `(1-x)/2`, where Newton's method from zero is monotone because every zero is
//! real.

use std::f64::consts::PI;

use rgsafemath_core::eft::two_prod_fma as two_prod;

use crate::dd::{exponent, Dd};
use crate::jacobi::{self, Ode, Taylor};

/// Terms of a Taylor series at most.
const MAX_TERMS: usize = 200;
/// The series is cut where the terms, for a step up to `SERIES_GROW` times the
/// predicted one, are below `SERIES_TOL` of the largest. The error enters every
/// later node, so it has to be small against `1/n` and not against one ulp.
const SERIES_TOL: f64 = 1.0e-28;
const SERIES_GROW: f64 = 1.1;
/// Iterations at one node at most.
const MAX_ITER: usize = 60;

/// One node with its distances from the ends, and the weight `w * 2^e`.
#[derive(Clone, Copy)]
pub(crate) struct Node {
    pub x: Dd,
    /// `1 - x`
    pub q: Dd,
    /// `1 + x`
    pub r: Dd,
    pub w: Dd,
    pub e: i32,
}

impl Node {
    fn mirrored(self) -> Node {
        Node {
            x: -self.x,
            q: self.r,
            r: self.q,
            ..self
        }
    }
}

/// `n`-point rule for the exponents `a` and `b`, nodes ascending.
///
/// `None` when the zeroth moment is above `2^(2^30)` or a step did not converge.
pub(crate) fn rule(n: usize, a: Dd, b: Dd) -> Option<Vec<Node>> {
    let ab = a + b;
    if n == 1 {
        let (w, e) = jacobi::moment(a, b)?;
        let s = ab + 2.0;
        return Some(vec![Node {
            x: (b - a) / s,
            q: (a + 1.0).times_power(2.0) / s,
            r: (b + 1.0).times_power(2.0) / s,
            w,
            e,
        }]);
    }

    let rec = jacobi::recurrence(n, a, b);
    let norm = jacobi::norm(n, a, b, &rec.be)?;
    // 1/(k+2) and (k-n)(k+n+a+b+1)/((k+2)(k+1)), the parts of the Taylor
    // recurrence that do not depend on the point.
    let nf = n as f64;
    let terms = (n - 1).min(MAX_TERMS - 1);
    let (u, v) = (0..terms)
        .map(|k| {
            let k = k as f64;
            (
                Dd::ONE / (k + 2.0),
                (ab + (k + nf + 1.0)) * (k - nf) / ((k + 2.0) * (k + 1.0)),
            )
        })
        .unzip();
    let march = March {
        n,
        ab,
        norm,
        omega: Omega::new(nf, a, b),
        u,
        v,
    };

    let xe = Dd::from(march.omega.centre);
    let value = jacobi::eval(&rec, xe);
    let d = jacobi::slope(n, a, b, rec.be[n - 1], xe, &value);
    let k = exponent(value.p.hi.abs().max(d.hi.abs()));
    let start = Base {
        x: xe,
        q: 1.0 - xe,
        r: xe + 1.0,
        p: value.p.scale(-k),
        d: d.scale(-k),
        dist: 0.0,
        e: value.e + k,
    };

    let right = march.outwards(&Side::right(a, b), start, value.above)?;
    let centre = (start.p.hi == 0.0).then(|| march.node(&start));
    let left = if a == b {
        right.clone()
    } else {
        // P_n for (a, b) at x is, up to its sign, P_n for (b, a) at -x.
        let start = Base {
            x: -xe,
            q: start.r,
            r: start.q,
            d: -start.d,
            ..start
        };
        let count = n - right.len() - usize::from(centre.is_some());
        march.outwards(&Side::right(b, a), start, count)?
    };
    let mut nodes = Vec::with_capacity(n);
    nodes.extend(left.into_iter().rev().map(Node::mirrored));
    nodes.extend(centre);
    nodes.extend(right);
    Some(nodes)
}

/// `Omega(x) = peak - curv (x - centre)^2`.
struct Omega {
    centre: f64,
    peak: f64,
    curv: f64,
}

impl Omega {
    fn new(n: f64, a: Dd, b: Dd) -> Self {
        let ab = a + b;
        let l = ab + (2.0 * n + 1.0);
        let l2 = l * l - 1.0;
        // 4 lam + 2 (a+b), and L^2 - 1 = that + (a+b)^2.
        let lam4 = 4.0 * n * (n + 1.0 + ab.hi) + 2.0 * ab.hi;
        Omega {
            centre: ((b - a) * ab / l2).hi,
            peak: 0.25 * lam4 * ((lam4 + 4.0 * a.hi * b.hi) / l2.hi),
            curv: 0.25 * l2.hi,
        }
    }

    fn at(&self, dist: f64) -> f64 {
        self.peak - self.curv * dist * dist
    }
}

/// Exponents seen from a sweep that runs towards `x = +1`.
struct Side {
    a: Dd,
    /// `a - b` and `a + b - 2`
    amb: Dd,
    abm2: Dd,
    af: f64,
    bf: f64,
}

impl Side {
    fn right(a: Dd, b: Dd) -> Self {
        Side {
            a,
            amb: a - b,
            abm2: a + b - 2.0,
            af: a.hi,
            bf: b.hi,
        }
    }
}

/// `P_n` and its derivative at the point the series is expanded about.
#[derive(Clone, Copy)]
struct Base {
    x: Dd,
    q: Dd,
    r: Dd,
    p: Dd,
    d: Dd,
    /// Distance from the centre of `Omega`.
    dist: f64,
    /// `p` and `d` carry the factor `2^e`.
    e: i32,
}

/// What all steps of one rule share.
struct March {
    n: usize,
    ab: Dd,
    norm: (Dd, i32),
    omega: Omega,
    u: Vec<Dd>,
    v: Vec<Dd>,
}

impl March {
    /// The node at a zero of `P_n`.
    fn node(&self, at: &Base) -> Node {
        Node {
            x: at.x,
            q: at.q,
            r: at.r,
            w: self.norm.0 / ((at.q * at.r) * (at.d * at.d)),
            e: self.norm.1 - 2 * at.e,
        }
    }

    /// The `count` nodes above the start point, ascending.
    fn outwards(&self, side: &Side, start: Base, count: usize) -> Option<Vec<Node>> {
        let mut nodes = Vec::with_capacity(count);
        if count == 0 {
            return Some(nodes);
        }
        let last = if side.af < 0.0 {
            Some(self.outermost(side.a)?)
        } else {
            None
        };
        let marched = count - usize::from(last.is_some());
        let mut at = start;
        for _ in 0..marched {
            at = self.next(side, &at)?;
            nodes.push(self.node(&at));
            let k = exponent(at.d.hi);
            if k.abs() > 200 {
                at.d = at.d.scale(-k);
                at.e += k;
            }
        }
        if let Some(last) = last {
            // The marched nodes must stay inside the node the series gave.
            if at.q.hi <= last.q.hi {
                return None;
            }
            nodes.push(last);
        }
        Some(nodes)
    }

    /// The next zero of `P_n` above `at`.
    fn next(&self, side: &Side, at: &Base) -> Option<Base> {
        let (q, r) = (at.q.hi, at.r.hi);
        let sign = if at.p.hi != 0.0 { at.p.hi } else { at.d.hi };
        let sign = 1.0_f64.copysign(sign);
        let h = self.predict(side, at.dist, q, r, sign * at.p.hi, sign * at.d.hi);
        if !(h > 0.0 && h < q) {
            return None;
        }

        // t[k] = h^k P_n^(k) / k! at the base point.
        let g = Dd::from(h) / (at.q * at.r);
        let ode = Ode {
            u: &self.u,
            v: &self.v,
            c: (at.x * g).times_power(2.0),
            d: (side.abm2 * at.x + side.amb) * g,
            f: g * h,
        };
        let series = Taylor::new(&ode, at.p, at.d * h, self.n, SERIES_GROW, SERIES_TOL)?;

        let mut s = 1.0;
        let mut converged = false;
        for _ in 0..MAX_ITER {
            let (p, d) = series.rough(s);
            let shift = h * s;
            let dx = self.omega.at(at.dist + shift).max(0.0).sqrt();
            let dx = if dx > 0.0 {
                side.phase_step(dx, dx, q - shift, r + shift, sign * p, sign * d / h)
            } else {
                -(p / d) * h
            };
            s += dx / h;
            if s.is_nan() || s <= 0.0 {
                return None;
            }
            if dx.abs() <= 1.0e-4 * shift {
                converged = true;
                break;
            }
        }
        if !converged || s > 1.5 {
            return None;
        }

        // One Newton step in double-double.
        let (p, d) = series.sum(s);
        let (hi, lo) = two_prod(h, s);
        let delta = -h * (p.hi / d.hi);
        let off = Dd::new(hi, lo) + delta;
        let (x, q, r) = (at.x + off, at.q - off, at.r + off);
        let d = d / h;
        let bend = ((self.ab.hi + 2.0) * x.hi + side.amb.hi) / (q.hi * r.hi);
        let next = Base {
            x,
            q,
            r,
            p: Dd::ZERO,
            d: d + (delta * bend) * d.hi,
            dist: at.dist + off.hi,
            e: at.e,
        };
        // P_n' alternates in sign from zero to zero.
        (next.q.hi > 0.0 && sign * next.d.hi < 0.0).then_some(next)
    }

    /// First estimate of the distance to the next zero.
    ///
    /// The step for `Omega` at the base point is short of it, since `Omega`
    /// decreases. The mean of `sqrt(Omega)` over that step is a better frequency.
    fn predict(&self, side: &Side, dist: f64, q: f64, r: f64, p: f64, d: f64) -> f64 {
        let root = self.omega.at(dist).max(0.0).sqrt();
        let h = side.phase_step(root, root, q, r, p, d);
        let ahead = self.omega.at(dist + h);
        if ahead > 0.0 {
            side.phase_step(root, 0.5 * (root + ahead.sqrt()), q, r, p, d)
        } else {
            h
        }
    }

    /// The zero nearest to 1 when its exponent `a` is negative.
    ///
    /// `P_n(x) = P_n(1) F(s)` with `s = (1-x)/2`, the terminating hypergeometric
    /// series `F(s) = sum (-n)_k (n+a+b+1)_k / ((a+1)_k k!) s^k` and, for the
    /// monic polynomial, `P_n(1)` the product over `k = 1 ..= n` of
    /// `2 (a+k)/(n+a+b+k)`. The least zero of `F` lies below about `1.45/lam`, so
    /// 40 terms are enough at every `n`.
    fn outermost(&self, a: Dd) -> Option<Node> {
        const TERMS: usize = 60;
        let n = self.n as f64;
        let ratio: Vec<Dd> = (1..=self.n.min(TERMS))
            .map(|k| {
                let k = k as f64;
                (self.ab + (n + k)) * (k - 1.0 - n) / ((a + k) * k)
            })
            .collect();
        let mut s = Dd::from(-1.0) / ratio[0];
        let mut slope = None;
        for _ in 0..MAX_ITER {
            let (mut term, mut f, mut df) = (Dd::ONE, Dd::ONE, Dd::ZERO);
            for (k, &c) in ratio.iter().enumerate() {
                let k = (k + 1) as f64;
                term = term * c * s;
                f = f + term;
                df = df + term * k;
                if term.hi.abs() * k < 1.0e-34 {
                    break;
                }
            }
            // df is s F'(s). It belongs to the iterate before the step, so the
            // step has to vanish in double-double before df is used.
            let step = f / df;
            s = s - s * step;
            if step.hi.abs() < 1.0e-24 {
                slope = Some(df);
                break;
            }
        }
        let q = s.times_power(2.0);
        let mut d = -slope? / q;
        let mut e = 0;
        for k in 1..=self.n {
            let k = k as f64;
            d = d * ((a + k).times_power(2.0) / (self.ab + (n + k)));
            let shift = exponent(d.hi);
            if shift < -200 {
                d = d.scale(-shift);
                e += shift;
            }
        }
        Some(self.node(&Base {
            x: 1.0 - q,
            q,
            r: 2.0 - q,
            p: Dd::ZERO,
            d,
            dist: 0.0,
            e,
        }))
    }
}

impl Side {
    /// `x(z - F) - x(z)` with `F = arctan(root y/y') / rate`, `y' = dy/dz`.
    ///
    /// `p` and `d` are `P_n` and its derivative times the sign `P_n` has just
    /// before the zero that is looked for. Before the zero (`p >= 0`) the branch
    /// in `[-pi, 0)` is taken, and past it the one in `(0, pi)`. `atan2` with the
    /// sign of `y'` turned gives both without a difference with `pi`, which would
    /// cancel close to the zero.
    fn phase_step(&self, root: f64, rate: f64, q: f64, r: f64, p: f64, d: f64) -> f64 {
        let slope = q * r * d + 0.5 * (self.bf * q - self.af * r) * p;
        let phase = if p == 0.0 {
            if d > 0.0 {
                -PI
            } else {
                0.0
            }
        } else {
            -rgsafemath_core::atan2_certified(root * p, -slope)
        };
        let tau = rgsafemath_core::tanh_certified(phase / rate);
        // 1 - x tau = (1 + tau) - (1 + x) tau, a sum of positive terms.
        -tau * q * r / ((1.0 + tau) - r * tau)
    }
}
