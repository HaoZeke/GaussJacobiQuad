// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
//! The rules in Rust against rounded 60-digit references, which
//! `scripts/make_reference_rules.py` writes for the Fortran tests as well.
#![cfg(feature = "spectral")]

use gauss_jacobi_quad::rules::{
    gauss_jacobi_ends, gauss_jacobi_ends_log, Ends, JacobiRule, RuleError,
};

/// One node of one rule.
struct Sample {
    npts: usize,
    alpha: f64,
    beta: f64,
    ends: Ends,
    /// Counted from zero.
    node: usize,
    x: f64,
    one_minus_x: f64,
    one_plus_x: f64,
    weight: f64,
    log_weight: f64,
}

fn samples() -> Vec<Sample> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../test/data/reference_rules.csv"
    );
    let text = std::fs::read_to_string(path).expect(path);
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("n,alpha,beta,ends,node,x,one_minus_x,one_plus_x,weight,log_weight")
    );
    lines
        .map(|line| {
            let cells: Vec<&str> = line.split(',').collect();
            let real = |i: usize| cells[i].parse::<f64>().expect(line);
            let whole = |i: usize| cells[i].parse::<usize>().expect(line);
            Sample {
                npts: whole(0),
                alpha: real(1),
                beta: real(2),
                ends: match cells[3] {
                    "none" => Ends::None,
                    "left" => Ends::Left,
                    "right" => Ends::Right,
                    "both" => Ends::Both,
                    _ => panic!("{line}"),
                },
                node: whole(4) - 1,
                x: real(5),
                one_minus_x: real(6),
                one_plus_x: real(7),
                weight: real(8),
                log_weight: real(9),
            }
        })
        .collect()
}

/// A double-double value with an error far below an ulp rounds to one of the two
/// neighbours of the exact value.
fn within_one_spacing(value: f64, exact: f64) -> bool {
    (value - exact).abs() <= exact.abs().next_up() - exact.abs()
}

#[test]
fn rules_match_the_references() {
    let rows = samples();
    let mut rules = 0;
    for rule in
        rows.chunk_by(|a, b| (a.npts, a.alpha, a.beta, a.ends) == (b.npts, b.alpha, b.beta, b.ends))
    {
        rules += 1;
        let Sample {
            npts,
            alpha,
            beta,
            ends,
            ..
        } = rule[0];
        let what = format!("n={npts} alpha={alpha} beta={beta} {ends:?}");
        let logs = gauss_jacobi_ends_log(npts, alpha, beta, ends).expect(&what);
        for s in rule {
            let i = s.node;
            let what = format!("{what} node {i}");
            assert!(within_one_spacing(logs.nodes[i], s.x), "{what}");
            assert!(
                within_one_spacing(logs.one_minus_x[i], s.one_minus_x),
                "{what}"
            );
            assert!(
                within_one_spacing(logs.one_plus_x[i], s.one_plus_x),
                "{what}"
            );
            // A sum of two terms, each rounded at the size of the result or of 1.
            let units = (logs.log_weights[i] - s.log_weight).abs() / f64::EPSILON;
            assert!(units <= 2.0 * s.log_weight.abs().max(1.0), "{what}");
        }
        let full = gauss_jacobi_ends(npts, alpha, beta, ends);
        if rule.iter().any(|s| s.weight.is_infinite()) {
            assert_eq!(full, Err(RuleError::Bounds { alpha, beta }), "{what}");
            continue;
        }
        let full = full.expect(&what);
        for s in rule {
            assert!(
                within_one_spacing(full.weights[s.node], s.weight),
                "{what} node {}",
                s.node
            );
        }
        let without = JacobiRule {
            weights: Vec::new(),
            ..full
        };
        assert_eq!(without, logs, "{what}");
    }
    assert_eq!(rules, 72);
}
