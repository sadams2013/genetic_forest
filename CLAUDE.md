# genetic_forest

Rust CLI that finds genetic interactions from GWAS-scale data using an iterative random-forest workflow: grow a selection forest, prune by z-score importance, then iteratively regrow on the surviving variants.

**Intent:** this is an *instrument*, not a predictive model. The fitted forest's structure (variant co-occurrence, importance distribution) is the output; predictions are discarded. Missing OOB/CV is intentional — do not evaluate this project by predictive-ML standards. See `src/matrix.rs` comment on sampling-without-replacement for the author's own statement of this.

**Modernization plan:** `PLAN.md` at repo root is the active roadmap. Phases are ordered by dependency + value. Check it before starting non-trivial work, and update it (or its "Open questions" section) when decisions shift.

## Build and run

```bash
cargo check          # fast type-check
cargo build --release
cargo run --release -- <subcommand> <args>
```

Toolchain is pinned via `rust-toolchain.toml` to `stable` (current host: 1.95).

Subcommands: `run` (implemented), `scan` (Phase 5 stub), `symbolic` (Phase 4 stub).

### `run` against a VCF + phenotype TSV (primary path)

```bash
cargo run --release -- run \
  --vcf cohort.vcf.gz --pheno cohort.phen \
  --n-tree 10000 --mtry 0.01 --max-depth 4 --subj-fraction 0.666 \
  --n-tree-2 1000 --mtry-2 0.1 --max-depth-2 4 --subj-fraction-2 0.666 \
  --n-iter 10 --z-keep 0 --threads 8
```

VCF loader knobs (`--maf-floor`, `--missingness-ceiling`, `--encoding`, `--missing`) have sensible defaults (`0.01` / `0.05` / `dominant` / `impute-major`). VCF is parsed and packed in memory on every run; there is no on-disk cache.

### `run` against CSV (transitional dev/test path)

Kept alive while the VCF path matures; removed in Phase 3 or 4.

```bash
cargo run --release -- run \
  --csv test/data.csv --variant-file-path test/data.vars \
  --n-tree 10000 --mtry 0.01 --max-depth 4 --subj-fraction 0.666 \
  --n-tree-2 1000 --mtry-2 0.1 --max-depth-2 4 --subj-fraction-2 0.666 \
  --n-iter 10 --z-keep 0 --threads 8
```

Best-known hyperparameters per `README.md`: `subj_fraction=2/3`, `mtry=0.01`, `n_tree=10000`, `n_iter=10`, `z_keep=0`.

## Test data

No committed fixtures; `test/` is gitignored except for tiny hand-authored VCF + phenotype used by smoke tests (`test/tiny.vcf`, `test/tiny.phen`).

For the CSV path: generate with

```bash
python3 scripts/generate_test_data.py <num_vars> <num_samples> <max_pheno> > test/data.csv
# Variant ID file is optional — reader falls back to numeric IDs when missing.
```

`scripts/convert_test_data.py` converts plink-style `.raw` output to the TSV format the CSV reader expects.

## Module map

- `main.rs` — clap CLI with subcommands (`run` / `scan` / `symbolic`). `run` dispatches on `--vcf` vs `--csv` to build `Dataset<PackedStore>` or `Dataset<DenseStore>`; the rest of the pipeline (`run_pipeline`) is generic over `S: GenotypeStore`.
- `vcf.rs` — VCF loader via `noodles-vcf`. Two-pass streaming: pass 1 counts bi-allelic SNPs surviving MAF and missingness filters, pass 2 allocates a `PackedStore` of the exact size and fills it. Phase 2 only supports dominant encoding; missing handling is `drop | impute-major | impute-minor`.
- `reader.rs` — CSV/TSV matrix reader (transitional), plus `read_phenotype_tsv` and `align_phenotypes` used by the VCF path.
- `store.rs` — `GenotypeStore` trait + two backends: `DenseStore` (one `u8` per genotype, column-major) and `PackedStore` (2 bits per genotype, column-major, 256-entry `DECODE_LUT`). All three round-tripped by `#[cfg(test)]` unit tests.
- `dataset.rs` — `Dataset<S: GenotypeStore>` (store + phenotypes + sample IDs + active-variant filter) and `TreeSample` (per-tree subsample: subject indices, variant indices, shuffled-phenotype vector). Phenotype-weighted subject sampling for binary outcomes; uniform for continuous.
- `tree.rs` — recursive `Node` decision tree, generic over `S`. Nodes carry `Vec<usize>` subject indices only (no copies of genotype data). Splits on the best Gini (binary) or SDR (continuous); compares against a shuffled-phenotype baseline and sets `neg=true` when shuffle beats real, which later flips importance to a penalty. `calc_gini<S>` / `calc_sdr<S>` are generic so `store.get` monomorphizes and inlines in the split hot loop.
- `forest.rs` — `Forest::grow<S>` parallel across trees via `rayon`. `get_var_importances` sums per-variant importances across trees; `keep_vars` returns variants with z ≥ `z_keep`.
- `statistics.rs` — `positive_mean` / `positive_std`; both **filter out negative values** (negatives represent shuffle-beats-real penalties, not measurements). Used only in forest-level z-score pruning; tree scoring uses inline Welford's.
- `variants.rs` — `Variant { id, max_importance }`. `max_importance` is currently declared but unused.
- `utils.rs` — rayon thread-pool init and CSV matrix-shape probe.

## Known warnings

None. `Node::grow` now short-circuits on empty `sample_ixs` (small cohorts + phenotype-weighted sampling can legitimately yield zero-subject trees; the pre-existing integer-division quirk in `get_importance` would otherwise panic).

## Domain glossary

- **variant** — a SNP column; indexed `0..n_genotypes`.
- **genotype** — `u8` cell, coded `0`/`1` after `convert_test_data.py`'s recode (input `0 → 1`, `2 → 0`, `1 → 1`).
- **phenotype** — `f64`; binary (`0.0`/`1.0`) unless `--continuous-outcome`.
- **mtry** — fraction of variants each tree samples.
- **subj_fraction** — fraction of subjects each tree samples (weighted toward minority phenotype in binary mode).
- **z_keep** — z-score cutoff on variant importance for surviving into the iterative phase.
- **shuffle baseline** — each split also scores against a shuffled phenotype vector; a variant that only beats the shuffle gets a negative score and is treated as a penalty in aggregate importance.

## Working conventions

- Rust edition 2021 on `stable` (pinned via `rust-toolchain.toml`). Dependencies pinned caret-style.
- Prefer `cargo check` over `cargo build` while iterating; first clean build pulls ~100 crates (noodles-vcf transitively brings in noodles-bgzf, noodles-csi, noodles-tabix, plus indexmap/regex/etc.).
- Output is stdout text (`## ITERATION`, `#OVERALL_IMPORTANCE`, variant/importance pairs); progress and status go to stderr via `eprintln!`. Don't switch to a logging crate without asking.
- Unit tests live inline via `#[cfg(test)] mod tests` (see `store.rs`). Run with `cargo test`. Smoke tests: `cargo run --release -- run --csv test/data.csv ...` (CSV path) and `cargo run --release -- run --vcf test/tiny.vcf --pheno test/tiny.phen ...` (VCF path).
