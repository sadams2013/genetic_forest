//! Storage abstraction for the genotype matrix.
//!
//! The `GenotypeStore` trait fronts all reads. Phase 1 implements only a dense
//! column-major `DenseStore`; Phase 2 will add a packed `BedStore` over plink
//! `.bed` files. Tree construction touches genotypes through this trait so the
//! same forest code runs over either backend.

pub trait GenotypeStore: Sync + Send {
    fn n_samples(&self) -> usize;
    fn n_variants(&self) -> usize;
    /// Genotype for (sample, variant). Current model is binary: 0 or 1.
    fn get(&self, sample: usize, variant: usize) -> u8;
}

/// Dense column-major `u8` store — one byte per genotype.
///
/// Layout: `data[variant * n_samples + sample]`. Variant-column-contiguous,
/// which matches the hot access pattern (score every sample for one variant
/// at a time during split evaluation).
pub struct DenseStore {
    data: Vec<u8>,
    n_samples: usize,
    n_variants: usize,
}

impl DenseStore {
    pub fn zeros(n_samples: usize, n_variants: usize) -> Self {
        DenseStore {
            data: vec![0u8; n_samples * n_variants],
            n_samples,
            n_variants,
        }
    }

    #[inline]
    pub fn set(&mut self, sample: usize, variant: usize, value: u8) {
        self.data[variant * self.n_samples + sample] = value;
    }
}

impl GenotypeStore for DenseStore {
    fn n_samples(&self) -> usize { self.n_samples }
    fn n_variants(&self) -> usize { self.n_variants }

    #[inline]
    fn get(&self, sample: usize, variant: usize) -> u8 {
        self.data[variant * self.n_samples + sample]
    }
}
