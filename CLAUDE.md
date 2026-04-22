# genetic_forest

Rust CLI that finds genetic interactions from GWAS-scale data using an iterative random-forest workflow: grow a selection forest, prune by z-score importance, then iteratively regrow on the surviving variants.

**Intent:** this is an *instrument*, not a predictive model. The fitted forest's structure (variant co-occurrence, importance distribution) is the output; predictions are discarded. Missing OOB/CV is intentional — do not evaluate this project by predictive-ML standards. See `src/matrix.rs` comment on sampling-without-replacement for the author's own statement of this.

**Modernization plan:** `PLAN.md` at repo root is the active roadmap. Phases are ordered by dependency + value. Check it before starting non-trivial work, and update it (or its "Open questions" section) when decisions shift.

## Build and run

```bash
cargo check          # fast type-check
cargo build --release
cargo run --release -- <args>
```

The CLI has many required flags (see `src/main.rs` `Args`). Minimum working invocation against generated test data:

```bash
cargo run --release -- \
  --file-path test/data.csv --variant-file-path test/data.vars \
  --n-tree 10000 --mtry 0.01 --max-depth 4 --subj-fraction 0.666 \
  --n-tree-2 1000 --mtry-2 0.1 --max-depth-2 4 --subj-fraction-2 0.666 \
  --n-iter 10 --z-keep 0 --threads 8
```

Best-known hyperparameters per `README.md`: `subj_fraction=2/3`, `mtry=0.01`, `n_tree=10000`, `n_iter=10`, `z_keep=0`.

## Test data

No committed fixtures; `test/` is gitignored. Generate with:

```bash
python3 scripts/generate_test_data.py <num_vars> <num_samples> <max_pheno> > test/data.csv
# Variant ID file is optional — reader falls back to numeric IDs when missing.
```

`scripts/convert_test_data.py` converts plink-style `.raw` output to the TSV format the reader expects (columns: `id`, `phenotype`, then genotype values).

## Module map

- `main.rs` — clap CLI, orchestrates selection → prune → iterate. `input_file_type` dispatches on suffix (csv/tsv only; `.gz` and others unsupported).
- `reader.rs` — CSV/TSV reader, builds `Dataset` and `Vec<Variant>`.
- `store.rs` — `GenotypeStore` trait + `DenseStore` (column-major `Vec<u8>`). Phase 2 will add a packed `.bed` backend behind the same trait.
- `dataset.rs` — `Dataset` (store + phenotypes + sample IDs + active-variant filter) and `TreeSample` (per-tree subsample: subject indices, variant indices, shuffled-phenotype vector). Phenotype-weighted subject sampling for binary outcomes; uniform for continuous.
- `tree.rs` — recursive `Node` decision tree. Nodes carry `Vec<usize>` subject indices only (no copies of genotype data). Splits on the best Gini (binary) or SDR (continuous); compares against a shuffled-phenotype baseline and sets `neg=true` when shuffle beats real, which later flips importance to a penalty.
- `forest.rs` — `Forest::grow` parallel across trees via `rayon`. `get_var_importances` sums per-variant importances across trees; `keep_vars` returns variants with z ≥ `z_keep`.
- `statistics.rs` — `positive_mean` / `positive_std`; both **filter out negative values** (negatives represent shuffle-beats-real penalties, not measurements). Used only in forest-level z-score pruning; tree scoring uses inline Welford's.
- `variants.rs` — `Variant { id, max_importance }`. `max_importance` is currently declared but unused.
- `utils.rs` — rayon thread-pool init and CSV matrix-shape probe.

## Incomplete / stubs — do not treat as active code

- `src/genetic.rs` — sketch of a genetic-algorithm / paired-selection-frequency module. **Not registered in `main.rs`**, references fields/methods that don't exist on `Forest` (`trees` is `Option`, `get_vars` undefined). Leave alone unless explicitly asked to finish it.
- `src/vcf.rs` — empty (`//TODO: parser for vcf file`). Same: not wired in.

## Known warnings

None. Phase 0 cleared the `unused_must_use` on `data.set_genotype_indices(...)` (now `set_active_variants`).

## Domain glossary

- **variant** — a SNP column; indexed `0..n_genotypes`.
- **genotype** — `u8` cell, coded `0`/`1` after `convert_test_data.py`'s recode (input `0 → 1`, `2 → 0`, `1 → 1`).
- **phenotype** — `f64`; binary (`0.0`/`1.0`) unless `--continuous-outcome`.
- **mtry** — fraction of variants each tree samples.
- **subj_fraction** — fraction of subjects each tree samples (weighted toward minority phenotype in binary mode).
- **z_keep** — z-score cutoff on variant importance for surviving into the iterative phase.
- **shuffle baseline** — each split also scores against a shuffled phenotype vector; a variant that only beats the shuffle gets a negative score and is treated as a penalty in aggregate importance.

## Working conventions

- Rust edition 2021 on toolchain 1.75. Dependencies pinned caret-style; clap constrained to `~4.4` because clap 4.5+ transitives (`clap_lex 1.x`) require edition2024, unavailable pre-Rust 1.85. If the toolchain gets bumped, clap can move to 4.5+.
- Prefer `cargo check` over `cargo build` while iterating; first clean build pulls ~200 crates.
- Output is stdout text (`## ITERATION`, `#OVERALL_IMPORTANCE`, variant/importance pairs); progress and status go to stderr via `eprintln!`. Don't switch to a logging crate without asking.
- No test suite exists. Validate changes with `cargo check` + a small `cargo run` against generated data.
