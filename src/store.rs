//! Storage abstraction for the genotype matrix.
//!
//! The `GenotypeStore` trait fronts all reads. Two backends:
//! * `DenseStore` — one `u8` per genotype, column-major. Used by the CSV
//!   (transitional) and symbolic paths. Simplest possible layout.
//! * `PackedStore` — 2 bits per genotype, column-major, built in memory from
//!   a VCF stream. At 100k × 1M this is ~25 GB resident, versus 100 GB for
//!   dense `u8`. No on-disk persistence — VCF is parsed on every run.
//!
//! The tree / scoring layer is generic over `S: GenotypeStore` so the compiler
//! monomorphizes `store.get` in the split hot loop for each backend.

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

/// Byte-at-a-time decode table for the 2-bit packing used by `PackedStore`.
///
/// `DECODE_LUT[byte][i]` is the `i`-th genotype (`i` in `0..4`) packed into
/// `byte`. Low 2 bits are sample-offset 0 within the byte, next 2 bits are
/// offset 1, and so on. Kept as a `const` so the 1 KiB table lives in .rodata
/// and gets inlined into any hot path that wants bulk byte decoding later.
const DECODE_LUT: [[u8; 4]; 256] = {
    let mut lut = [[0u8; 4]; 256];
    let mut b: usize = 0;
    while b < 256 {
        let byte = b as u8;
        lut[b][0] = byte & 0b11;
        lut[b][1] = (byte >> 2) & 0b11;
        lut[b][2] = (byte >> 4) & 0b11;
        lut[b][3] = (byte >> 6) & 0b11;
        b += 1;
    }
    lut
};

/// 2-bit packed column-major store.
///
/// Layout: each variant column is `stride = ceil(n_samples / 4)` bytes.
/// Within a column, sample `s` occupies bits `2*(s % 4) .. 2*(s % 4) + 2` of
/// byte `s / 4`. Variants are contiguous in memory (column-major), matching
/// the hot access pattern (all samples for one variant during split scoring).
///
/// Value range per cell is `0..=3` — four 2-bit codes. Phase 2 only writes
/// `0` or `1` (dominant encoding: any alt allele → 1). The extra capacity is
/// reserved for a future additive encoding; the rest of the pipeline still
/// assumes binary values.
pub struct PackedStore {
    data: Vec<u8>,
    n_samples: usize,
    n_variants: usize,
    stride: usize,
}

impl PackedStore {
    pub fn zeros(n_samples: usize, n_variants: usize) -> Self {
        let stride = (n_samples + 3) / 4;
        PackedStore {
            data: vec![0u8; stride * n_variants],
            n_samples,
            n_variants,
            stride,
        }
    }

    /// Write a 2-bit genotype code (`0..=3`) at `(sample, variant)`.
    /// Higher-bit values are masked down to 2 bits silently.
    #[inline]
    pub fn set(&mut self, sample: usize, variant: usize, value: u8) {
        let byte_ix = variant * self.stride + sample / 4;
        let shift = (sample % 4) * 2;
        let mask = 0b11u8 << shift;
        self.data[byte_ix] = (self.data[byte_ix] & !mask) | ((value & 0b11) << shift);
    }
}

impl GenotypeStore for PackedStore {
    fn n_samples(&self) -> usize { self.n_samples }
    fn n_variants(&self) -> usize { self.n_variants }

    #[inline]
    fn get(&self, sample: usize, variant: usize) -> u8 {
        let byte = self.data[variant * self.stride + sample / 4];
        DECODE_LUT[byte as usize][sample % 4]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Round-trip: write a known pattern into every cell (all four 2-bit codes
    /// cycled), read each cell back, confirm equality. Uses an odd
    /// `n_samples` so the final byte of each column is partial.
    #[test]
    fn packed_store_round_trip_all_codes_partial_last_byte() {
        let n_samples = 7; // not a multiple of 4 → last byte is partial
        let n_variants = 5;
        let mut store = PackedStore::zeros(n_samples, n_variants);

        for v in 0..n_variants {
            for s in 0..n_samples {
                let expected = ((s + v) % 4) as u8;
                store.set(s, v, expected);
            }
        }

        for v in 0..n_variants {
            for s in 0..n_samples {
                let expected = ((s + v) % 4) as u8;
                let got = store.get(s, v);
                assert_eq!(got, expected, "mismatch at sample={} variant={}", s, v);
            }
        }
    }

    /// Overwriting a cell must not disturb its neighbors within the same byte.
    #[test]
    fn packed_store_set_is_local() {
        let mut store = PackedStore::zeros(4, 1);
        store.set(0, 0, 1);
        store.set(1, 0, 2);
        store.set(2, 0, 3);
        store.set(3, 0, 1);
        // Overwrite sample 1 only.
        store.set(1, 0, 0);
        assert_eq!(store.get(0, 0), 1);
        assert_eq!(store.get(1, 0), 0);
        assert_eq!(store.get(2, 0), 3);
        assert_eq!(store.get(3, 0), 1);
    }

    /// Dominant-encoding usage pattern (what Phase 2 actually writes): only
    /// values 0 and 1, varying sample count, confirm column independence.
    #[test]
    fn packed_store_dominant_pattern() {
        let n_samples = 33;
        let n_variants = 3;
        let mut store = PackedStore::zeros(n_samples, n_variants);
        for v in 0..n_variants {
            for s in 0..n_samples {
                store.set(s, v, if (s + v) % 2 == 0 { 1 } else { 0 });
            }
        }
        for v in 0..n_variants {
            for s in 0..n_samples {
                let expected = if (s + v) % 2 == 0 { 1 } else { 0 };
                assert_eq!(store.get(s, v), expected);
            }
        }
    }
}
