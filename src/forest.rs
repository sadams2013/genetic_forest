// Copyright 2020 Solomon M. Adams, PharmD, PhD
// Licensed under the MIT license

//! Random-forest orchestration.
//! Grows trees in parallel over a `Dataset`, aggregates variant importances,
//! and prunes to the top-z survivors for the iterative stage.

use crate::dataset::Dataset;
use crate::statistics;
use crate::store::GenotypeStore;
use crate::tree;
use crate::variants;

use rayon::prelude::*;
use indicatif::ParallelProgressIterator;

use std::io;
use std::collections::HashMap;

/// n_tree         number of trees
/// mtry           fraction of active variants each tree samples
/// max_depth      maximum node depth
/// subj_fraction  fraction of subjects each tree samples
pub struct HyperParameters {
    pub n_tree: i32,
    pub mtry: f64,
    pub max_depth: i32,
    pub subj_fraction: f64,
    pub continuous_outcome: bool,
}

pub struct Forest {
    hyperparameters: HyperParameters,
    pub trees: Option<Vec<tree::Node>>,
}

impl Forest {
    pub fn new(hp: HyperParameters) -> Self {
        Forest { hyperparameters: hp, trees: None }
    }

    pub fn update_hyperparameters(&mut self, hp: HyperParameters) {
        self.hyperparameters = hp;
    }

    pub fn grow<S: GenotypeStore>(&mut self, dataset: &Dataset<S>) -> Result<(), io::Error> {
        let t: Vec<tree::Node> = (0..self.hyperparameters.n_tree)
            .into_par_iter()
            .progress_count(self.hyperparameters.n_tree as u64)
            .map(|_| make_tree(dataset, &self.hyperparameters))
            .collect();
        self.trees = Some(t);
        Ok(())
    }

    fn get_var_importances(&self) -> HashMap<usize, f64> {
        let mut tree_imps: HashMap<usize, Vec<f64>> = HashMap::new();
        let mut var_imps: HashMap<usize, f64> = HashMap::new();
        for tree in self.trees.as_ref().unwrap() {
            if !tree.is_empty {
                for (var, imp) in tree.get_importance() {
                    tree_imps.entry(var).or_default().extend(imp);
                }
            }
        }
        for (var, imp) in tree_imps {
            var_imps.insert(var, imp.iter().sum());
        }
        var_imps
    }

    pub fn keep_vars(&self, z_keep: f64) -> Vec<usize> {
        let mut vars: Vec<usize> = Vec::new();
        let tree_imps = self.get_var_importances();
        let importances: Vec<&f64> = tree_imps.values().collect();
        let imp_mean = statistics::positive_mean(&importances);
        let imp_sd = statistics::positive_std(&importances);
        println!("{:?}", imp_mean);
        for (var, imp) in tree_imps {
            if ((imp - imp_mean) / imp_sd) >= z_keep {
                vars.push(var);
            }
        }
        vars
    }

    pub fn print_var_importance(&self, variants: &Vec<variants::Variant>) {
        let tree_imps = self.get_var_importances();
        for (var, imp) in tree_imps {
            println!("{}\t{:?}", variants[var].id, imp);
        }
    }
}

fn make_tree<S: GenotypeStore>(dataset: &Dataset<S>, hp: &HyperParameters) -> tree::Node {
    let sample = dataset.make_tree_sample(hp.mtry, hp.subj_fraction);
    tree::Node::grow(dataset, &sample, hp.max_depth, hp.continuous_outcome)
}
