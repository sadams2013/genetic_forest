//! Top-level container bundling a genotype store with phenotypes, sample IDs,
//! and the active-variant filter.
//!
//! `Dataset` is what the forest operates on. `TreeSample` is the per-tree
//! random subsample: subject indices, variant indices, and a per-tree shuffled
//! phenotype vector for the shuffle-baseline permutation test.

use crate::store::GenotypeStore;
use rand::prelude::*;

/// Generic over `S: GenotypeStore` so the same forest code runs on either a
/// `DenseStore` (CSV / symbolic path) or a `PackedStore` (VCF path).
/// Monomorphization keeps `store.get` inlinable in the split hot loop.
pub struct Dataset<S: GenotypeStore> {
    pub sample_ids: Vec<String>,
    pub phenotypes: Vec<f64>,
    pub continuous_outcome: bool,
    pub store: S,
    /// Variant indices the forest draws from. Starts at `0..n_variants`;
    /// narrowed by the stage-1 z-score prune.
    pub active_variants: Vec<usize>,
    /// Prevalence of phenotype-1 (binary only). -1.0 for continuous outcomes,
    /// which signals `make_tree_sample` to skip phenotype-weighted subject sampling.
    pheno_weight: f64,
}

pub struct TreeSample {
    pub sample_ixs: Vec<usize>,
    pub variant_ixs: Vec<usize>,
    /// Shuffled-phenotype view, indexed by *global* sample index. Only positions
    /// corresponding to entries in `sample_ixs` are meaningful; other positions
    /// retain their original values and must not be read by tree code.
    pub phenos_shuffled: Vec<f64>,
}

impl<S: GenotypeStore> Dataset<S> {
    pub fn new(
        store: S,
        sample_ids: Vec<String>,
        phenotypes: Vec<f64>,
        continuous_outcome: bool,
    ) -> Self {
        let pheno_weight = if continuous_outcome {
            -1.0
        } else {
            phenotypes.iter().sum::<f64>() / phenotypes.len() as f64
        };
        let active_variants = (0..store.n_variants()).collect();
        Dataset {
            sample_ids,
            phenotypes,
            continuous_outcome,
            store,
            active_variants,
            pheno_weight,
        }
    }

    pub fn n_samples(&self) -> usize { self.store.n_samples() }
    pub fn n_variants(&self) -> usize { self.store.n_variants() }

    pub fn set_active_variants(&mut self, variants: Vec<usize>) {
        self.active_variants = variants;
    }

    /// Draw a per-tree subsample: subjects (phenotype-weighted for binary,
    /// uniform for continuous) and variants (uniform at `var_frac`).
    pub fn make_tree_sample(&self, var_frac: f64, subj_frac: f64) -> TreeSample {
        let mut rng = thread_rng();

        // Subject sampling. For binary outcomes, `pheno_weight` equals the
        // prevalence of phenotype-1, and we upweight the minority class by
        // flipping the inclusion probabilities: P(include | pheno=0) = prev * subj_frac
        // and P(include | pheno=1) = (1 - prev) * subj_frac.
        let prob_0 = self.pheno_weight * subj_frac;
        let prob_1 = (1.0 - self.pheno_weight) * subj_frac;
        let mut sample_ixs: Vec<usize> = Vec::new();
        for s in 0..self.phenotypes.len() {
            let include = if self.pheno_weight < 0.0 {
                rng.gen_bool(subj_frac)
            } else if self.phenotypes[s] == 0.0 {
                rng.gen_bool(prob_0)
            } else if self.phenotypes[s] == 1.0 {
                rng.gen_bool(prob_1)
            } else {
                false
            };
            if include {
                sample_ixs.push(s);
            }
        }

        // Variant sampling from the active set.
        let mut variant_ixs: Vec<usize> = Vec::new();
        for &v in &self.active_variants {
            if rng.gen_bool(var_frac) {
                variant_ixs.push(v);
            }
        }

        // Per-tree phenotype shuffle for the permutation baseline. Only the
        // sampled subjects' labels are permuted; the rest of the vector is left
        // alone (tree code never reads those positions).
        let mut phenos_shuffled = self.phenotypes.clone();
        let mut sampled_values: Vec<f64> =
            sample_ixs.iter().map(|&s| self.phenotypes[s]).collect();
        sampled_values.shuffle(&mut rng);
        for (k, &s) in sample_ixs.iter().enumerate() {
            phenos_shuffled[s] = sampled_values[k];
        }

        TreeSample { sample_ixs, variant_ixs, phenos_shuffled }
    }
}
