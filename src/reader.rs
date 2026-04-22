// Copyright 2020 Solomon M. Adams, PharmD, PhD
// Licensed under the MIT license

//! CSV / TSV readers (transitional dev/test path) and phenotype TSV reader.
//!
//! The CSV path produces a `Dataset<DenseStore>` and will be retired in Phase 3
//! or 4. The VCF-driven production path lives in `vcf.rs`.

use crate::dataset::Dataset;
use crate::store::DenseStore;
use crate::utils;
use crate::variants;

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

pub fn read_matrix_csv(path: &str, sep: &str, continuous_outcome: bool) -> Dataset<DenseStore> {
    let mut reader = match make_reader(path, sep) {
        Ok(r) => r,
        Err(e) => panic!("Error making the reader: {:?}", e),
    };
    let (nrows, ncols) = utils::get_mat_size(&mut reader);
    let mut beginning = csv::Position::new();
    beginning.set_line(1);
    if let Err(e) = reader.seek(beginning) {
        panic!("Error in file seek: {:?}", e);
    }

    let mut store = DenseStore::zeros(nrows, ncols);
    let mut sample_ids: Vec<String> = Vec::with_capacity(nrows);
    let mut phenotypes: Vec<f64> = Vec::with_capacity(nrows);

    for (row_ix, result) in reader.records().enumerate() {
        let record = result.unwrap();
        sample_ids.push(record[0].to_string());
        phenotypes.push(record[1].parse::<f64>().unwrap());
        for col_ix in 0..ncols {
            let g: u8 = record[col_ix + 2].parse().unwrap();
            store.set(row_ix, col_ix, g);
        }
    }

    Dataset::new(store, sample_ids, phenotypes, continuous_outcome)
}

pub fn read_variant_table(path: &str, sep: &str, n_variants: usize) -> Vec<variants::Variant> {
    let mut variants: Vec<variants::Variant> = Vec::new();
    match make_reader(path, sep) {
        Ok(mut reader) => build_variant_array(&mut variants, &mut reader),
        Err(_) => build_dummy_variant_array(&mut variants, n_variants),
    };
    variants
}

fn build_dummy_variant_array(variants: &mut Vec<variants::Variant>, n_variants: usize) {
    for i in 0..n_variants {
        variants.push(variants::Variant::new(i.to_string()));
    }
}

fn build_variant_array(variants: &mut Vec<variants::Variant>, reader: &mut csv::Reader<File>) {
    for result in reader.records() {
        let record = result.unwrap();
        variants.push(variants::Variant::new(String::from(&record[1])));
    }
}

fn make_reader(path: &str, sep: &str) -> Result<csv::Reader<File>, &'static str> {
    match File::open(path) {
        Ok(f) => Ok(csv::ReaderBuilder::new()
            .has_headers(false)
            .delimiter(sep.as_bytes()[0])
            .comment(Some(b'#'))
            .from_reader(f)),
        Err(_) => Err("Unable to load file"),
    }
}

/// Read a phenotype TSV into a `sample_id -> phenotype` map.
///
/// Format: one record per line, two tab-separated fields: sample ID (string)
/// and phenotype (f64). Header-less; lines starting with `#` are ignored.
/// Duplicate sample IDs produce an error — phenotypes must be unambiguous.
pub fn read_phenotype_tsv(path: &str) -> Result<HashMap<String, f64>, String> {
    let file = File::open(path).map_err(|e| format!("opening {}: {}", path, e))?;
    let mut out: HashMap<String, f64> = HashMap::new();
    for (lineno, line_res) in BufReader::new(file).lines().enumerate() {
        let line = line_res.map_err(|e| format!("reading {}:{}: {}", path, lineno + 1, e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut fields = trimmed.split('\t');
        let id = fields.next().ok_or_else(|| {
            format!("{}:{}: missing sample_id", path, lineno + 1)
        })?;
        let pheno_str = fields.next().ok_or_else(|| {
            format!("{}:{}: missing phenotype for sample {}", path, lineno + 1, id)
        })?;
        let pheno: f64 = pheno_str.parse().map_err(|e| {
            format!("{}:{}: invalid phenotype {:?} for sample {}: {}",
                path, lineno + 1, pheno_str, id, e)
        })?;
        if out.insert(id.to_string(), pheno).is_some() {
            return Err(format!("{}:{}: duplicate sample_id {}", path, lineno + 1, id));
        }
    }
    Ok(out)
}

/// Align a phenotype map to an ordered sample-ID list (e.g. from a VCF header).
///
/// * Samples present in `sample_ids` but missing from `pheno_map` → hard error
///   (user must decide).
/// * Samples present in `pheno_map` but missing from `sample_ids` → warn on
///   stderr, silently drop.
///
/// Returns a phenotype `Vec<f64>` in the same order as `sample_ids`.
pub fn align_phenotypes(
    sample_ids: &[String],
    pheno_map: &HashMap<String, f64>,
) -> Result<Vec<f64>, String> {
    let vcf_set: std::collections::HashSet<&str> =
        sample_ids.iter().map(|s| s.as_str()).collect();
    let mut dropped = 0usize;
    for id in pheno_map.keys() {
        if !vcf_set.contains(id.as_str()) {
            dropped += 1;
        }
    }
    if dropped > 0 {
        eprintln!(
            "warning: {} sample(s) in phenotype file have no genotype data; dropping",
            dropped
        );
    }

    let mut out: Vec<f64> = Vec::with_capacity(sample_ids.len());
    let mut missing: Vec<&str> = Vec::new();
    for id in sample_ids {
        match pheno_map.get(id) {
            Some(&p) => out.push(p),
            None => missing.push(id.as_str()),
        }
    }
    if !missing.is_empty() {
        let sample = missing.iter().take(5).copied().collect::<Vec<_>>().join(", ");
        let suffix = if missing.len() > 5 { ", ..." } else { "" };
        return Err(format!(
            "{} sample(s) in genotype data have no phenotype entry (e.g. {}{})",
            missing.len(), sample, suffix
        ));
    }
    Ok(out)
}
