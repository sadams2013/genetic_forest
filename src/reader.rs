// Copyright 2020 Solomon M. Adams, PharmD, PhD
// Licensed under the MIT license

//! CSV / TSV readers. Produces a `Dataset` backed by `DenseStore`.
//! Phase 2 will add a VCF reader (→ packed plink `.bed` + companion files).

use crate::dataset::Dataset;
use crate::store::DenseStore;
use crate::utils;
use crate::variants;

use std::fs::File;

pub fn read_matrix_csv(path: &str, sep: &str, continuous_outcome: bool) -> Dataset {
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
