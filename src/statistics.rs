//! Summary statistics used in variant-importance aggregation.
//!
//! Both functions **skip negative values**. Negatives in this codebase encode
//! shuffle-baseline penalties (see `tree.rs`), not measurements; the selection-forest
//! z-score cutoff defines "what real signal looks like" using only positive
//! importances, then compares every variant (including penalized ones) against
//! that distribution.

/// Arithmetic mean of non-negative entries. Returns 0.0 when none qualify.
pub fn positive_mean(data: &[&f64]) -> f64 {
    let mut n: u64 = 0;
    let mut sum: f64 = 0.0;
    for &&x in data {
        if x >= 0.0 {
            n += 1;
            sum += x;
        }
    }
    if n == 0 { 0.0 } else { sum / n as f64 }
}

/// Population standard deviation of non-negative entries (divides by N, not N-1).
/// Single-pass Welford's algorithm. Returns 0.0 when no entries qualify.
pub fn positive_std(data: &[&f64]) -> f64 {
    let mut n: u64 = 0;
    let mut mean: f64 = 0.0;
    let mut m2: f64 = 0.0;
    for &&x in data {
        if x >= 0.0 {
            n += 1;
            let delta = x - mean;
            mean += delta / n as f64;
            let delta2 = x - mean;
            m2 += delta * delta2;
        }
    }
    if n == 0 { 0.0 } else { (m2 / n as f64).sqrt() }
}
