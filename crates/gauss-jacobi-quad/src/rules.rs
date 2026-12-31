// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
//! Gauss, Radau and Lobatto rules and barycentric interpolation in pure Rust.
//!
//! The rules are the ones of the Fortran method `gst`: every node, weight and
//! distance from an end is a double-double value rounded once, for any number of
//! nodes and any exponents above -1. They need the `spectral` feature and not the
//! native library.
//!
//! # Example
//!
//! ```
//! use gauss_jacobi_quad::rules::{gauss_lobatto, lagrange_cardinals};
//!
//! let rule = gauss_lobatto(9, 0.0, 0.0)?;
//! let integral: f64 = rule.nodes.iter().zip(&rule.weights).map(|(x, w)| w * x.exp()).sum();
//! assert!((integral - 2.0 * 1.0_f64.sinh()).abs() < 1.0e-14);
//!
//! // The same nodes interpolate, with weights that come with the rule.
//! let c = lagrange_cardinals(&rule.nodes, &rule.barycentric_weights, 0.3)?;
//! let value: f64 = rule.nodes.iter().zip(&c).map(|(x, c)| c * x.exp()).sum();
//! assert!((value - 0.3_f64.exp()).abs() < 1.0e-8);
//! # Ok::<(), gauss_jacobi_quad::rules::RuleError>(())
//! ```

use rgsafemath_core::eft::{two_prod_fma as two_prod, two_sum};
use rgsafemath_core::ldexp_f64;

use crate::dd::{exponent, Dd};
use crate::gst::{self, Node};
use crate::jacobi::{end_weight, MAX_PARAMETER};
pub use crate::rule::{Ends, JacobiRule, RuleError};

/// The end of `[-1, 1]` that is a node of a Radau rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RadauEnd {
    /// The node -1.
    Left,
    /// The node +1.
    Right,
}

impl From<RadauEnd> for Ends {
    fn from(end: RadauEnd) -> Self {
        match end {
            RadauEnd::Left => Ends::Left,
            RadauEnd::Right => Ends::Right,
        }
    }
}

/// Gauss-Legendre rule, exact for polynomials of degree `2 npts - 1`.
pub fn gauss_legendre(npts: usize) -> Result<JacobiRule, RuleError> {
    gauss_jacobi_ends(npts, 0.0, 0.0, Ends::None)
}

/// Gauss rule for the weight `(1-x)^alpha (1+x)^beta`, exact for polynomials of
/// degree `2 npts - 1`.
pub fn gauss_jacobi(npts: usize, alpha: f64, beta: f64) -> Result<JacobiRule, RuleError> {
    gauss_jacobi_ends(npts, alpha, beta, Ends::None)
}

/// Rule with both ends as nodes, exact for polynomials of degree `2 npts - 3`.
///
/// `npts` counts the ends. `gauss_lobatto(npts, 0.0, 0.0)` is the
/// Gauss-Lobatto-Legendre rule.
pub fn gauss_lobatto(npts: usize, alpha: f64, beta: f64) -> Result<JacobiRule, RuleError> {
    gauss_jacobi_ends(npts, alpha, beta, Ends::Both)
}

/// Rule with one end as a node, exact for polynomials of degree `2 npts - 2`.
pub fn gauss_radau(
    npts: usize,
    alpha: f64,
    beta: f64,
    end: RadauEnd,
) -> Result<JacobiRule, RuleError> {
    gauss_jacobi_ends(npts, alpha, beta, end.into())
}

/// Rule for the weight `(1-x)^alpha (1+x)^beta` with the chosen ends as nodes.
///
/// A fixed node raises the exponent at its end by one for the free nodes. The
/// free weights are then Gauss weights over `1 - x` or `1 + x`, and the weight of
/// a fixed node is a ratio of gamma functions (Gautschi 2000,
/// doi:10.1016/S0378-4754(00)00179-8 and doi:10.1023/A:1016689830453).
pub fn gauss_jacobi_ends(
    npts: usize,
    alpha: f64,
    beta: f64,
    ends: Ends,
) -> Result<JacobiRule, RuleError> {
    let nodes = nodes_and_weights(npts, alpha, beta, ends)?;
    let mut rule = scaled_rule(&nodes, alpha, beta, ends);
    rule.weights = nodes.iter().map(|n| ldexp_f64(n.w.hi, n.e)).collect();
    if rule.weights.iter().all(|w| w.is_finite()) {
        Ok(rule)
    } else {
        Err(RuleError::Bounds { alpha, beta })
    }
}

/// [`gauss_jacobi_ends`] for weights that may leave the range of `f64`:
/// [`JacobiRule::weights`] is empty and [`JacobiRule::log_weights`] has them.
pub fn gauss_jacobi_ends_log(
    npts: usize,
    alpha: f64,
    beta: f64,
    ends: Ends,
) -> Result<JacobiRule, RuleError> {
    let nodes = nodes_and_weights(npts, alpha, beta, ends)?;
    Ok(scaled_rule(&nodes, alpha, beta, ends))
}

fn nodes_and_weights(
    npts: usize,
    alpha: f64,
    beta: f64,
    ends: Ends,
) -> Result<Vec<Node>, RuleError> {
    let minimum = ends.minimum();
    if npts < minimum || i32::try_from(npts).is_err() {
        return Err(RuleError::Npts { npts, minimum });
    }
    if !(alpha.is_finite() && alpha > -1.0) {
        return Err(RuleError::Alpha { alpha });
    }
    if !(beta.is_finite() && beta > -1.0) {
        return Err(RuleError::Beta { beta });
    }
    let bounds = RuleError::Bounds { alpha, beta };
    if alpha.max(beta) > MAX_PARAMETER {
        return Err(bounds);
    }

    let (left, right) = (ends.left(), ends.right());
    let (a, b) = (Dd::from(alpha), Dd::from(beta));
    let raised = |x: Dd, fixed: bool| if fixed { x + 1.0 } else { x };
    let free = npts - usize::from(left) - usize::from(right);
    let mut nodes = Vec::with_capacity(npts);
    if left {
        let (w, e) = end_weight(free, a, b, right).ok_or(bounds)?;
        nodes.push(Node {
            x: Dd::from(-1.0),
            q: Dd::from(2.0),
            r: Dd::ZERO,
            w,
            e,
        });
    }
    if free > 0 {
        let inner = gst::rule(free, raised(a, right), raised(b, left)).ok_or(bounds)?;
        nodes.extend(inner.into_iter().map(|mut node| {
            if left {
                node.w = node.w / node.r;
            }
            if right {
                node.w = node.w / node.q;
            }
            node
        }));
    }
    if right {
        let (w, e) = end_weight(free, b, a, left).ok_or(bounds)?;
        nodes.push(Node {
            x: Dd::ONE,
            q: Dd::ZERO,
            r: Dd::from(2.0),
            w,
            e,
        });
    }
    Ok(nodes)
}

/// Everything but the weights themselves.
fn scaled_rule(nodes: &[Node], alpha: f64, beta: f64, ends: Ends) -> JacobiRule {
    let column = |f: fn(&Node) -> f64| nodes.iter().map(f).collect::<Vec<f64>>();
    // The square of a barycentric weight is w (1-x)^(1-right) (1+x)^(1-left),
    // and a fixed node has the factor 1 + exponent as well (Wang, Huybrechs and
    // Vandewalle, Math. Comp. 83, 2014, doi:10.1090/S0025-5718-2014-02821-4).
    let mut squares: Vec<(f64, i32)> = nodes
        .iter()
        .map(|n| {
            let q = if ends.right() { 1.0 } else { n.q.hi };
            let r = if ends.left() { 1.0 } else { n.r.hi };
            (n.w.hi * q * r, n.e)
        })
        .collect();
    if ends.left() {
        squares[0].0 *= 1.0 + beta;
    }
    if ends.right() {
        squares[nodes.len() - 1].0 *= 1.0 + alpha;
    }
    JacobiRule {
        nodes: column(|n| n.x.hi),
        weights: Vec::new(),
        one_minus_x: column(|n| n.q.hi),
        one_plus_x: column(|n| n.r.hi),
        log_weights: column(|n| log_scaled(n.w, n.e)),
        barycentric_weights: alternating_roots(&squares),
    }
}

/// `log(w * 2^e)` with an absolute error of about one ulp of the larger of 1 and
/// the result.
fn log_scaled(w: Dd, e: i32) -> f64 {
    let mut k = exponent(w.hi);
    let mut m = ldexp_f64(w.hi, -k);
    if m < std::f64::consts::FRAC_1_SQRT_2 {
        m *= 2.0;
        k -= 1;
    }
    let k = f64::from(e) + f64::from(k);
    let (p, err) = two_prod(k, Dd::LN_2.hi);
    p + (rgsafemath_core::ln_certified(m) + (err + k * Dd::LN_2.lo + w.lo / w.hi))
}

/// Roots of `v * 2^e` over the largest of them, with alternating signs of which
/// the last is positive.
fn alternating_roots(squares: &[(f64, i32)]) -> Vec<f64> {
    let n = squares.len();
    let roots: Vec<(f64, i32)> = squares
        .iter()
        .enumerate()
        .map(|(i, &(v, e))| {
            let shift = exponent(v);
            // The exponent that is taken out has to be even.
            let odd = (e + shift).rem_euclid(2);
            let root = ldexp_f64(v, -shift - odd).sqrt();
            let sign = if (n - i) % 2 == 1 { 1.0 } else { -1.0 };
            (sign * root, (e + shift + odd) / 2)
        })
        .collect();
    let top = roots.iter().map(|r| r.1).max().unwrap_or(0);
    let mut u: Vec<f64> = roots.iter().map(|&(m, k)| ldexp_f64(m, k - top)).collect();
    let largest = u.iter().fold(0.0_f64, |l, u| l.max(u.abs()));
    u.iter_mut().for_each(|u| *u /= largest);
    u
}

/// Barycentric weights `1 / prod_{k != j} (x_j - x_k)` of any distinct nodes,
/// over the largest of their magnitudes.
///
/// The common factor divides out of the interpolation formula (Berrut and
/// Trefethen, SIAM Review 46, 2004, doi:10.1137/S0036144502417715). The products
/// are formed in double-double with their exponents apart, so that neither the
/// number of nodes nor the length of the interval limits them. The cost is
/// `O(n^2)`; the rules of this module come with the weights of their nodes in
/// [`JacobiRule::barycentric_weights`].
///
/// ```
/// use gauss_jacobi_quad::rules::barycentric_weights;
/// assert_eq!(barycentric_weights(&[0.0, 1.0, 2.0])?, [0.5, -1.0, 0.5]);
/// # Ok::<(), gauss_jacobi_quad::rules::RuleError>(())
/// ```
pub fn barycentric_weights(nodes: &[f64]) -> Result<Vec<f64>, RuleError> {
    const SMALL: f64 = 1.0e-120;
    const LIFT: i32 = 400;
    if nodes.is_empty() {
        return Err(RuleError::NoNodes);
    }
    if let Some(index) = nodes.iter().position(|x| !x.is_finite()) {
        let value = nodes[index];
        return Err(RuleError::NonFiniteNode { index, value });
    }
    let mut weights = Vec::with_capacity(nodes.len());
    for (j, &at) in nodes.iter().enumerate() {
        let mut product = Dd::ONE;
        let mut e = 0_i64;
        for (k, &x) in nodes.iter().enumerate() {
            if k == j {
                continue;
            }
            let (gap, err) = two_sum(at, -x);
            if gap == 0.0 {
                return Err(RuleError::CoincidentNodes {
                    first: j.min(k),
                    second: j.max(k),
                });
            }
            if !gap.is_finite() {
                return Err(RuleError::NodeSpan);
            }
            let shift = exponent(gap);
            product = product * Dd::new(gap, err).scale(-shift);
            e += i64::from(shift);
            if product.hi.abs() < SMALL {
                product = product.scale(LIFT);
                e -= i64::from(LIFT);
            }
        }
        let weight = Dd::ONE / product;
        let shift = exponent(weight.hi);
        weights.push((weight.scale(-shift), i64::from(shift) - e));
    }
    let size = |w: &(Dd, i64)| (w.1, w.0.hi.abs());
    let (largest, top) = weights.iter().fold((Dd::ZERO, i64::MIN), |l, &w| {
        if size(&w) > size(&l) {
            w
        } else {
            l
        }
    });
    let largest = if largest.hi < 0.0 { -largest } else { largest };
    // A quotient below 2^-3000 is zero in any case.
    let quotient = |(w, e): (Dd, i64)| ldexp_f64((w / largest).hi, (e - top).max(-3000) as i32);
    Ok(weights.into_iter().map(quotient).collect())
}

/// Values at `at` of the Lagrange cardinal polynomials of `nodes`.
///
/// `weights` are the barycentric weights of the same nodes, up to a common
/// factor: those of [`barycentric_weights`] or of a rule. `sum_j c_j f(x_j)` is
/// the interpolating polynomial of `f` at `at`. The coefficients sum to one, and
/// they are a unit vector when `at` is a node.
///
/// The second barycentric formula is stable for any set of nodes with a moderate
/// Lebesgue constant (Higham, IMA J. Numer. Anal. 24, 2004,
/// doi:10.1093/imanum/24.4.547), which the nodes of all rules here have.
///
/// # Errors
///
/// [`RuleError::NoNodes`] without nodes, and [`RuleError::WeightCount`] when
/// `nodes` and `weights` differ in length.
pub fn lagrange_cardinals(nodes: &[f64], weights: &[f64], at: f64) -> Result<Vec<f64>, RuleError> {
    if nodes.is_empty() {
        return Err(RuleError::NoNodes);
    }
    if nodes.len() != weights.len() {
        return Err(RuleError::WeightCount {
            nodes: nodes.len(),
            weights: weights.len(),
        });
    }
    if let Some(hit) = nodes.iter().position(|&x| x == at) {
        let mut cardinals = vec![0.0; nodes.len()];
        cardinals[hit] = 1.0;
        return Ok(cardinals);
    }
    // The least gap over each gap is at most 1, so no quotient overflows.
    let gaps: Vec<Dd> = nodes.iter().map(|&x| Dd::sum(at, -x)).collect();
    let least = gaps.iter().fold(f64::INFINITY, |l, g| l.min(g.hi.abs()));
    let terms: Vec<Dd> = gaps
        .iter()
        .zip(weights)
        .map(|(&gap, &w)| Dd::from(least) / gap * w)
        .collect();
    let total = terms.iter().fold(Dd::ZERO, |sum, &t| sum + t);
    Ok(terms.into_iter().map(|t| (t / total).hi).collect())
}

#[cfg(test)]
#[allow(clippy::disallowed_methods)]
mod tests {
    use super::*;

    const ENDS: [Ends; 4] = [Ends::None, Ends::Left, Ends::Right, Ends::Both];

    fn fixed(ends: Ends) -> usize {
        usize::from(ends.left()) + usize::from(ends.right())
    }

    #[test]
    fn small_rules_in_closed_form() {
        let third = 1.0 / 3.0_f64;
        let rule = gauss_legendre(2).unwrap();
        assert_eq!(rule.nodes, [-third.sqrt(), third.sqrt()]);
        assert_eq!(rule.weights, [1.0, 1.0]);
        let rule = gauss_lobatto(3, 0.0, 0.0).unwrap();
        assert_eq!(rule.nodes, [-1.0, 0.0, 1.0]);
        assert_eq!(rule.weights, [third, 4.0 * third, third]);
        let rule = gauss_radau(2, 0.0, 0.0, RadauEnd::Left).unwrap();
        assert_eq!(rule.nodes, [-1.0, third]);
        assert_eq!(rule.weights, [0.5, 1.5]);
        let rule = gauss_lobatto(2, 0.0, 0.0).unwrap();
        assert_eq!(rule.weights, [1.0, 1.0]);
        assert_eq!(rule.barycentric_weights, [-1.0, 1.0]);
    }

    /// `int (1-x)^alpha (1+x)^beta x^k` by integration by parts:
    /// `(k + alpha + beta + 2) m[k+1] = (beta - alpha) m[k] + k m[k-1]`.
    fn moments(alpha: f64, beta: f64, count: usize) -> Vec<f64> {
        let rule = gauss_jacobi(1, alpha, beta).unwrap();
        let (a, b) = (Dd::from(alpha), Dd::from(beta));
        let mut m = vec![Dd::from(rule.weights[0])];
        for k in 0..count {
            let rk = k as f64;
            let mut next = (b - a) * m[k];
            if k > 0 {
                next = next + m[k - 1] * rk;
            }
            m.push(next / (a + b + (rk + 2.0)));
        }
        m.into_iter().map(|m| m.hi).collect()
    }

    #[test]
    fn exact_up_to_the_degree_of_the_rule() {
        for (alpha, beta) in [(0.0, 0.0), (0.5, -0.5), (-0.9, 3.0), (7.0, 1.25)] {
            for ends in ENDS {
                for npts in 2..=20 {
                    let rule = gauss_jacobi_ends(npts, alpha, beta, ends).unwrap();
                    let degree = 2 * npts - 1 - fixed(ends);
                    let exact = moments(alpha, beta, degree);
                    for (k, &m) in exact.iter().enumerate().take(degree + 1) {
                        let sum: f64 = rule
                            .nodes
                            .iter()
                            .zip(&rule.weights)
                            .map(|(x, w)| w * x.powi(k as i32))
                            .sum();
                        // Rounding of the powers and of the sum, k + n units.
                        let tol = (npts + k) as f64 * f64::EPSILON * exact[0];
                        assert!(
                            (sum - m).abs() <= tol,
                            "{ends:?} n={npts} a={alpha} b={beta} x^{k}: {sum} {m}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn columns_of_a_rule_agree() {
        for ends in ENDS {
            let rule = gauss_jacobi_ends(40, -0.3, 12.5, ends).unwrap();
            for i in 0..40 {
                let sum = rule.one_minus_x[i] + rule.one_plus_x[i];
                assert!((sum - 2.0).abs() <= f64::EPSILON);
                assert!((1.0 - rule.one_minus_x[i] - rule.nodes[i]).abs() <= f64::EPSILON);
                let gap = rule.weights[i].ln() - rule.log_weights[i];
                assert!(gap.abs() <= 4.0 * f64::EPSILON * rule.log_weights[i].abs().max(1.0));
            }
            let direct = barycentric_weights(&rule.nodes).unwrap();
            // The products see the rounded nodes. A node moves by one half ulp of
            // 1 and has a neighbour at a distance of about 1/n^2 at the ends.
            for (a, b) in direct.iter().zip(&rule.barycentric_weights) {
                assert!((a - b).abs() <= 1.0e-12, "{ends:?}: {a} {b}");
            }
        }
    }

    #[test]
    fn mirrored_exponents_mirror_the_rule() {
        let a = gauss_radau(33, 0.25, -0.75, RadauEnd::Left).unwrap();
        let mut b = gauss_radau(33, -0.75, 0.25, RadauEnd::Right).unwrap();
        b.nodes.reverse();
        b.weights.reverse();
        b.one_plus_x.reverse();
        assert!(a.nodes.iter().zip(&b.nodes).all(|(a, b)| *a == -b));
        assert_eq!(a.weights, b.weights);
        assert_eq!(a.one_minus_x, b.one_plus_x);
    }

    #[test]
    fn logarithms_outlive_the_weights() {
        // The weights sum to 2^3001 / 3001.
        let (alpha, beta) = (3000.0, 0.0);
        assert_eq!(
            gauss_jacobi(4, alpha, beta),
            Err(RuleError::Bounds { alpha, beta })
        );
        let rule = gauss_jacobi_ends_log(4, alpha, beta, Ends::None).unwrap();
        assert!(rule.weights.is_empty());
        let top = rule.log_weights.iter().fold(f64::MIN, |t, &w| t.max(w));
        let sum: f64 = rule.log_weights.iter().map(|w| (w - top).exp()).sum();
        let log_moment = 3001.0 * std::f64::consts::LN_2 - 3001.0_f64.ln();
        assert!((top + sum.ln() - log_moment).abs() <= 4.0 * f64::EPSILON * log_moment);
    }

    #[test]
    fn arguments_out_of_range() {
        let npts = |ends| gauss_jacobi_ends(usize::from(ends == Ends::Both), 0.0, 0.0, ends);
        for ends in ENDS {
            assert!(
                matches!(npts(ends), Err(RuleError::Npts { .. })),
                "{ends:?}"
            );
        }
        for many in [i32::MAX as usize + 1, usize::MAX] {
            let refused = RuleError::Npts {
                npts: many,
                minimum: 1,
            };
            assert_eq!(gauss_legendre(many), Err(refused));
        }
        assert_eq!(
            gauss_jacobi(3, -1.0, 0.0),
            Err(RuleError::Alpha { alpha: -1.0 })
        );
        assert!(matches!(
            gauss_jacobi(3, 0.0, f64::NAN),
            Err(RuleError::Beta { .. })
        ));
        assert!(matches!(
            gauss_jacobi(3, 1.0e61, 0.0),
            Err(RuleError::Bounds { .. })
        ));
    }

    #[test]
    fn cardinals_reproduce_powers() {
        let chebyshev: Vec<f64> = (0..9)
            .map(|j| 0.5 - 0.5 * (std::f64::consts::PI * f64::from(j) / 8.0).cos())
            .collect();
        for nodes in [vec![0.3], chebyshev, gauss_legendre(11).unwrap().nodes] {
            let weights = barycentric_weights(&nodes).unwrap();
            for at in [nodes[0], 0.1, 0.37, 0.72, 0.95] {
                let c = lagrange_cardinals(&nodes, &weights, at).unwrap();
                for degree in 0..nodes.len() {
                    let power = i32::try_from(degree).unwrap();
                    let sum: f64 = c.iter().zip(&nodes).map(|(c, x)| c * x.powi(power)).sum();
                    assert!((sum - at.powi(power)).abs() < 1.0e-14);
                }
            }
        }
    }

    #[test]
    fn cardinals_at_and_next_to_a_node() {
        let nodes = [-1.0, 0.0, 1.0e-300, 1.0];
        let weights = barycentric_weights(&nodes).unwrap();
        assert_eq!(
            lagrange_cardinals(&nodes, &weights, 0.0),
            Ok(vec![0.0, 1.0, 0.0, 0.0])
        );
        let c = lagrange_cardinals(&nodes, &weights, f64::MIN_POSITIVE).unwrap();
        assert!((c.iter().sum::<f64>() - 1.0).abs() < 1.0e-15);
        assert!((c[1] - 1.0).abs() < 1.0e-7, "{c:?}");
    }

    #[test]
    fn weights_of_equispaced_nodes_are_binomials() {
        // C(n, j) over C(n, n/2). For n = 2000 the outer ones leave the range of
        // f64 and are zero.
        for n in [6_usize, 60, 2000] {
            let nodes: Vec<f64> = (0..=n).map(|j| j as f64).collect();
            let weights = barycentric_weights(&nodes).unwrap();
            assert_eq!(weights[n / 2].abs(), 1.0);
            let mut ratio = Dd::ONE;
            for j in n / 2..n {
                ratio = ratio * ((n - j) as f64) / (j + 1) as f64;
                let size = weights[j + 1].abs();
                if ratio.hi < 1.0e-280 {
                    assert!(size < 1.0e-279, "n={n} j={j}");
                    ratio = Dd::ZERO;
                    continue;
                }
                assert!(
                    (size - ratio.hi).abs() <= f64::EPSILON * ratio.hi,
                    "n={n} j={j}"
                );
                assert!((weights[j] < 0.0) != (weights[j + 1] < 0.0), "n={n} j={j}");
            }
            assert_eq!(ratio.hi == 0.0, n == 2000);
        }
    }

    #[test]
    fn interpolation_rejects_bad_nodes() {
        assert_eq!(barycentric_weights(&[]), Err(RuleError::NoNodes));
        assert_eq!(
            barycentric_weights(&[0.0, 1.0, 0.0]),
            Err(RuleError::CoincidentNodes {
                first: 0,
                second: 2
            })
        );
        assert!(matches!(
            barycentric_weights(&[0.0, f64::NAN]),
            Err(RuleError::NonFiniteNode { index: 1, .. })
        ));
        assert_eq!(
            barycentric_weights(&[-f64::MAX, f64::MAX]),
            Err(RuleError::NodeSpan)
        );
        assert_eq!(barycentric_weights(&[f64::MAX]), Ok(vec![1.0]));
    }

    #[test]
    fn cardinals_need_one_weight_for_every_node() {
        assert_eq!(lagrange_cardinals(&[], &[], 0.0), Err(RuleError::NoNodes));
        // Also where `at` is a node and the weights are not used.
        for at in [0.0, 0.5] {
            assert_eq!(
                lagrange_cardinals(&[0.0, 1.0], &[1.0], at),
                Err(RuleError::WeightCount {
                    nodes: 2,
                    weights: 1
                })
            );
        }
    }
}
