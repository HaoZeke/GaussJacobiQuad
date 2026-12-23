// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
//! Types that the native rules and the ones in Rust have in common.

/// Ends of `[-1, 1]` that are nodes of a rule, with the values of the C enum
/// `gjp_ends`.
#[repr(i32)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Ends {
    /// Neither: a Gauss rule.
    #[default]
    None = 0,
    /// The node -1: a Radau rule.
    Left = 1,
    /// The node +1: a Radau rule.
    Right = 2,
    /// Both: a Lobatto rule.
    Both = 3,
}

impl Ends {
    /// Whether -1 is a node.
    pub fn left(self) -> bool {
        matches!(self, Ends::Left | Ends::Both)
    }

    /// Whether +1 is a node.
    pub fn right(self) -> bool {
        matches!(self, Ends::Right | Ends::Both)
    }

    /// Fewest nodes of a rule.
    pub(crate) fn minimum(self) -> usize {
        if self == Ends::Both {
            2
        } else {
            1
        }
    }
}

/// A rule for the weight `(1-x)^alpha (1+x)^beta` with everything that would
/// lose digits when it is formed from the rounded nodes and weights.
///
/// All columns have the order of the ascending nodes.
#[derive(Debug, Clone, PartialEq)]
pub struct JacobiRule {
    pub nodes: Vec<f64>,
    /// Empty when only the logarithms were computed.
    pub weights: Vec<f64>,
    /// `1 - x` to full relative accuracy.
    pub one_minus_x: Vec<f64>,
    /// `1 + x` to full relative accuracy.
    pub one_plus_x: Vec<f64>,
    /// Natural logarithms of the weights, finite also where a weight is above or
    /// below the range of `f64`.
    pub log_weights: Vec<f64>,
    /// Barycentric weights of the nodes: alternating signs, the last one
    /// positive, the largest magnitude 1.
    pub barycentric_weights: Vec<f64>,
}

/// Rejected arguments of a rule or of an interpolation function.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum RuleError {
    /// The library counts the nodes in a C `int`, and the rules in Rust have the
    /// same limit.
    #[error(
        "npts={npts} is out of range, the rule has {minimum} to {} nodes",
        i32::MAX
    )]
    Npts { npts: usize, minimum: usize },
    #[error("alpha={alpha:?} must be finite and greater than -1")]
    Alpha { alpha: f64 },
    #[error("beta={beta:?} must be finite and greater than -1")]
    Beta { beta: f64 },
    /// An exponent is above 1e60, the zeroth moment is above `2^(2^30)`, or a
    /// weight is above the range of `f64`. In the last case the rule with the
    /// logarithms alone exists.
    #[error("the rule for alpha={alpha:?}, beta={beta:?} is out of range")]
    Bounds { alpha: f64, beta: f64 },
    #[error("interpolation needs at least one node")]
    NoNodes,
    #[error("{weights} barycentric weights for {nodes} nodes")]
    WeightCount { nodes: usize, weights: usize },
    #[error("node {index} is not finite: {value:?}")]
    NonFiniteNode { index: usize, value: f64 },
    #[error("nodes {first} and {second} coincide")]
    CoincidentNodes { first: usize, second: usize },
    #[error("the distance between two nodes is above the range of f64")]
    NodeSpan,
}
