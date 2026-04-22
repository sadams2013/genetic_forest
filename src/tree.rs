// Copyright 2020 Solomon M. Adams, PharmD, PhD
// Licensed under the MIT license

//! Decision-tree construction.
//!
//! A `Node` is the entire tree (recursive). Each node records the variant it
//! split on, the split score (Gini for binary phenotype, SDR for continuous),
//! and a `neg` flag indicating whether the score was beaten by the shuffled-
//! phenotype baseline — in which case the score is a penalty, not a contribution.
//!
//! Nodes carry only `Vec<usize>` subject indices into the `Dataset`'s store,
//! never copies of genotype data. This is the core Phase 1 rework.

use crate::dataset::{Dataset, TreeSample};
use crate::store::GenotypeStore;

use std::collections::HashMap;

pub struct Node {
    pub score: f64,
    pub is_empty: bool,
    pub n: usize,        // total subjects in the tree (constant across all nodes)
    pub neg: bool,       // true → this split was beaten by the shuffle baseline
    pub var: usize,      // global variant index
    pub node_n: usize,   // subjects reaching this node
    pub left: Option<Box<Node>>,
    pub right: Option<Box<Node>>,
}

impl Node {
    pub fn empty_node() -> Self {
        Node {
            score: f64::NAN,
            is_empty: true,
            n: 0,
            neg: true,
            var: 0,
            node_n: 0,
            left: None,
            right: None,
        }
    }

    pub fn grow<S: GenotypeStore>(
        dataset: &Dataset<S>,
        sample: &TreeSample,
        max_depth: i32,
        continuous_outcome: bool,
    ) -> Self {
        let tree_n = sample.sample_ixs.len();
        // Empty subsamples (small cohorts + phenotype-weighted sampling can
        // produce these) short-circuit; `get_importance` otherwise divides by
        // `tree_n` and panics.
        if tree_n == 0 {
            return Node::empty_node();
        }
        build(dataset, sample, &sample.sample_ixs, 0, max_depth, tree_n, continuous_outcome)
    }

    /// Write the tree to stdout (used by `--output-forest`).
    /// Emits one line per non-empty node: `variant\tparent_variant\tside\tscore`.
    pub fn print(&self, above: &usize, side: &str) {
        if !self.is_empty {
            println!("{:?}\t{:?}\t{}\t{:?}", self.var, above, side, self.score);
        }
        if let Some(n) = &self.left { n.print(&self.var, "left"); }
        if let Some(n) = &self.right { n.print(&self.var, "right"); }
    }

    /// Aggregate per-variant importance contributions across this tree.
    /// Importance at a node = (node_n / tree_n) * score, minus child contributions.
    /// If the node's split was beaten by the shuffle baseline (`neg`), flip the
    /// sign so the variant is penalized. Intermediate negatives clamp to 0.
    pub fn get_importance(&self) -> HashMap<usize, Vec<f64>> {
        let mut var_imp: HashMap<usize, Vec<f64>> = HashMap::new();
        fn imp(n: &Node, vi: &mut HashMap<usize, Vec<f64>>) {
            let mut importance = (n.node_n as f64 / n.n as f64) * n.score;
            if let Some(nl) = &n.left {
                if nl.score > 0.0 {
                    // Preserving the integer-division quirk of the original implementation;
                    // this subtraction is effectively 0 because node_n < n for all children.
                    // Flagged in PLAN.md as a likely bug, revisit in Phase 6 validation.
                    importance -= (nl.node_n / n.n) as f64 * nl.score;
                    imp(nl, vi);
                }
            }
            if let Some(nr) = &n.right {
                if nr.score > 0.0 {
                    importance -= (nr.node_n / n.n) as f64 * nr.score;
                    imp(nr, vi);
                }
            }
            if n.neg && importance > 0.0 {
                importance = -importance;
            } else if importance < 0.0 {
                importance = 0.0;
            }
            vi.entry(n.var).or_default().push(importance);
        }
        imp(self, &mut var_imp);
        var_imp
    }
}

fn build<S: GenotypeStore>(
    dataset: &Dataset<S>,
    sample: &TreeSample,
    node_sample_ixs: &[usize],
    depth: i32,
    max_depth: i32,
    tree_n: usize,
    continuous_outcome: bool,
) -> Node {
    if sample.variant_ixs.is_empty() {
        return Node::empty_node();
    }

    // Find the best variant. The score stored is always non-negative (the
    // absolute "magnitude" of the split); `neg` records whether the shuffled
    // baseline beat the real labels.
    //
    // Selection criterion matches the original:
    //   - Continuous (SDR): pick the variant with the LARGEST magnitude.
    //   - Binary (Gini):    pick the variant with the SMALLEST magnitude.
    //     (Gini is an impurity measure — lower is better. The shuffle-vs-real
    //     comparison asks which phenotype assignment yields the lower Gini;
    //     whichever wins sets the magnitude, with `neg` flipped if shuffle won.)
    let mut best: Option<(usize, f64, bool)> = None;
    for &v in &sample.variant_ixs {
        let (score_abs, neg) = if continuous_outcome {
            let real = calc_sdr(&dataset.phenotypes, &dataset.store, node_sample_ixs, v);
            let shuf = calc_sdr(&sample.phenos_shuffled, &dataset.store, node_sample_ixs, v);
            if real >= shuf { (real, false) } else { (shuf, true) }
        } else {
            let real = calc_gini(&dataset.phenotypes, &dataset.store, node_sample_ixs, v);
            let shuf = calc_gini(&sample.phenos_shuffled, &dataset.store, node_sample_ixs, v);
            if real <= shuf { (real, false) } else { (shuf, true) }
        };
        let is_better = match best {
            None => true,
            Some((_, cur, _)) if continuous_outcome => score_abs > cur,
            Some((_, cur, _)) => score_abs < cur,
        };
        if is_better {
            best = Some((v, score_abs, neg));
        }
    }

    let Some((var, score, neg)) = best else {
        return Node::empty_node();
    };
    if continuous_outcome && score == 0.0 {
        return Node::empty_node();
    }

    // Partition subject indices by genotype value at the chosen variant.
    let mut left_ixs: Vec<usize> = Vec::new();
    let mut right_ixs: Vec<usize> = Vec::new();
    for &s in node_sample_ixs {
        match dataset.store.get(s, var) {
            0 => left_ixs.push(s),
            1 => right_ixs.push(s),
            _ => {} // binary model; higher-coded genotypes are silently dropped
        }
    }

    let node_n = node_sample_ixs.len();
    if depth > max_depth {
        return Node {
            score, is_empty: false, n: tree_n, neg, var, node_n,
            left: None, right: None,
        };
    }
    Node {
        score, is_empty: false, n: tree_n, neg, var, node_n,
        left: Some(Box::new(build(
            dataset, sample, &left_ixs, depth + 1, max_depth, tree_n, continuous_outcome,
        ))),
        right: Some(Box::new(build(
            dataset, sample, &right_ixs, depth + 1, max_depth, tree_n, continuous_outcome,
        ))),
    }
}

/// Gini impurity for a binary split over `sample_ixs` at `variant`.
/// Assumes binary phenotype (0/1) and binary genotype (0/1).
/// Returns 1.0 for degenerate cases (empty input, all-NaN).
///
/// Generic over `S: GenotypeStore` (not `&dyn`) so `store.get` in the inner
/// loop monomorphizes and inlines — this is the scoring hot path.
pub fn calc_gini<S: GenotypeStore>(
    phenos: &[f64],
    store: &S,
    sample_ixs: &[usize],
    variant: usize,
) -> f64 {
    let mut p0g0 = 0f64;
    let mut p1g0 = 0f64;
    let mut p0g1 = 0f64;
    let mut p1g1 = 0f64;
    for &s in sample_ixs {
        let p = phenos[s] as u64;
        let g = store.get(s, variant);
        match (p, g) {
            (0, 0) => p0g0 += 1.0,
            (1, 0) => p1g0 += 1.0,
            (0, 1) => p0g1 += 1.0,
            (1, 1) => p1g1 += 1.0,
            _ => panic!("variable mismatch at sample {}: p={} g={}", s, p, g),
        }
    }
    let n = sample_ixs.len() as f64;
    if n == 0.0 { return 1.0; }
    let n_g0 = p0g0 + p1g0;
    let n_g1 = p0g1 + p1g1;
    let g0_gini = if n_g0 == 0.0 { 0.0 } else {
        1.0 - (p0g0 / n_g0).powi(2) - (p1g0 / n_g0).powi(2)
    };
    let g1_gini = if n_g1 == 0.0 { 0.0 } else {
        1.0 - (p0g1 / n_g1).powi(2) - (p1g1 / n_g1).powi(2)
    };
    let gi = (n_g0 / n) * g0_gini + (n_g1 / n) * g1_gini;
    if gi.is_nan() { 1.0 } else { gi }
}

/// Standard-deviation reduction for a binary split (continuous phenotype).
/// Single-pass Welford's over the three groupings (parent, g==0 branch, g==1 branch).
/// Returns 0 if one branch is empty or if the weighted branch SD does not improve
/// on the parent SD — both are uninformative splits in the original algorithm.
///
/// Generic over `S: GenotypeStore` for the same reason as `calc_gini`.
pub fn calc_sdr<S: GenotypeStore>(
    phenos: &[f64],
    store: &S,
    sample_ixs: &[usize],
    variant: usize,
) -> f64 {
    let mut n_all = 0u64; let mut m_all = 0f64; let mut v_all = 0f64;
    let mut n0 = 0u64; let mut m0 = 0f64; let mut v0 = 0f64;
    let mut n1 = 0u64; let mut m1 = 0f64; let mut v1 = 0f64;

    for &s in sample_ixs {
        let p = phenos[s];
        n_all += 1;
        let d = p - m_all;
        m_all += d / n_all as f64;
        v_all += d * (p - m_all);

        match store.get(s, variant) {
            0 => {
                n0 += 1;
                let d = p - m0;
                m0 += d / n0 as f64;
                v0 += d * (p - m0);
            }
            1 => {
                n1 += 1;
                let d = p - m1;
                m1 += d / n1 as f64;
                v1 += d * (p - m1);
            }
            _ => panic!("non-binary genotype at sample {}", s),
        }
    }

    if n0 == 0 || n1 == 0 {
        return 0.0;
    }
    let sd_top = (v_all / n_all as f64).sqrt();
    let sd0 = (v0 / n0 as f64).sqrt();
    let sd1 = (v1 / n1 as f64).sqrt();
    let sd_weighted = sd0 * (n0 as f64 / n_all as f64) + sd1 * (n1 as f64 / n_all as f64);
    if sd_weighted >= sd_top { 0.0 } else { sd_top - sd_weighted }
}
