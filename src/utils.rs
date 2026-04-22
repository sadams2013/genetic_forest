//! Miscellaneous utilities shared across the crate.

use rayon::ThreadPoolBuilder;

use std::fs::File;

/// Initialize the global rayon thread pool. If `n_threads` exceeds the host's
/// available cores, rayon silently caps it.
pub fn make_thread_pool(n_threads: usize) {
    let tp = ThreadPoolBuilder::new().num_threads(n_threads);
    match tp.build_global() {
        Ok(_) => eprintln!("Threads initialized successfully"),
        Err(e) => panic!("Error in threads initialization: {}", e),
    }
}

/// Count rows and genotype columns in a CSV/TSV reader.
/// Assumes the first two columns are sample_id and phenotype; the rest are genotypes.
pub fn get_mat_size(rdr: &mut csv::Reader<File>) -> (usize, usize) {
    let mut ncols: usize = 0;
    let mut nrows: usize = 0;
    for result in rdr.byte_records() {
        let record = result.unwrap();
        if ncols == 0 {
            ncols = record.len() - 2;
        }
        nrows += 1;
    }
    (nrows, ncols)
}
