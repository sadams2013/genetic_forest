# Modernization & Optimization Plan

Living document. Reflects design discussion as of 2026-04-21.

## Goals

1. **Scale** to 100k samples × 1M variants for SNP-based analyses.
2. **Flexibility** to also handle small symbolic variant sets (HLA alleles, drug targets, etc.) in the low-thousands.
3. **Ergonomics** — direct VCF input, simple phenotype files, sensible defaults.
4. **Finish the scientific story** — implement paired-selection-frequency readout so the tool emits interaction hypotheses, not just variant rankings.
5. **Clean break** from the current CLI and file formats. No backward-compat obligations.

## Non-goals

- Predictive accuracy, OOB estimation, CV. This is an instrument, not a predictor.
- Generic ML framework features (pluggable loss functions, regularizers, etc.).
- Distributed/multi-node execution. Single-workstation scale only.

---

## Scale targets

| Mode | Samples | Variants | Storage | In-memory |
|---|---|---|---|---|
| SNP (large) | up to 100k | up to 1M | 2-bit packed (plink `.bed`) | 25 GB; mmap-friendly |
| Symbolic (HLA etc.) | up to 100k | low thousands | Dense `u8` | < 1 GB |

Both modes reduce to the same internal abstraction: `n_samples × n_variants` binary matrix with per-variant string IDs. The difference is only in ingest and storage backing.

---

## Input modes

### Mode A — VCF (SNP analysis)

- Parser: **`noodles`** (pure Rust; `cargo install`-friendly).
- Filter at ingest: bi-allelic SNPs only, configurable MAF floor (default 0.01) and missingness ceiling (default 0.05).
- Genotype encoding: configurable via `--encoding {additive,dominant,recessive}`. Default **dominant** (matches current `convert_test_data.py` behavior: any alt allele → 1).
  - Note: current tree code only handles binary splits. Additive (0/1/2) would need either recoding to dominant/recessive at ingest, or tree-side multi-way splits. Start with dominant-only; revisit if the science needs it.
- Missing genotypes: `--missing {drop,impute-major,impute-minor}`. Default `drop` variant if missingness > ceiling; otherwise impute to major allele.

### Mode B — symbolic / categorical

- Input: TSV with header `sample_id\tvariant_id\t[dose]`, one row per (sample, carried variant). Dose optional (default 1).
- One-hot into the binary matrix at ingest. Each unique `variant_id` becomes a column.
- Same downstream pipeline as Mode A.

### Phenotype file (both modes)

Plain TSV, no header: `sample_id\tphenotype`. Phenotype is numeric.

- Auto-detect binary vs. continuous: if all values ∈ {0, 1}, treat as binary; else continuous. `--outcome {auto,binary,continuous}` to override.
- Samples in phenotype file but not in variant data: warn, drop.
- Samples in variant data but not in phenotype file: error (user must decide).

---

## Storage & internal representation

### `bedlike` packed format (Mode A)

Adopt plink `.bed` layout directly: 2 bits per genotype, column-major (one variant's samples contiguous), sample-major within a variant. Accompanied by `.bim` (variants) and `.fam` (samples) files.

**Why plink format:** it's the standard for GWAS-scale genotype storage; tools like `bcftools`, `plink2`, `vcftools` all produce/consume it; users in this domain will already have data in this form; mmap access is trivial; zero re-invention.

`ingest` subcommand converts VCF → `.bed`+`.bim`+`.fam` once. All subsequent runs operate on the packed files. Cheap to re-run analyses with different hyperparameters.

### In-memory representation

- Packed `.bed` memory-mapped read-only.
- Accessor: `fn genotype(&self, sample_ix: usize, variant_ix: usize) -> u8`, two-bit unpack.
- Column iteration (variant at a time) is cache-coherent; this matches how the tree algorithm actually accesses data.

For Mode B (symbolic), skip the packed format — use dense `Vec<u8>` column-major, same accessor interface.

---

## Inner-loop rework

The single biggest perf issue is `tree::_split_genos` / `matrix::get_slice_data` materializing `Vec<Vec<&u8>>` per node. At 100k×1M scale this is untenable.

**Rework:**

1. Trees operate on **subject-index vectors** (`Vec<usize>`), not copied data. Root node holds the sampled subject indices; each split partitions its parent's index vector into left/right by genotype lookup. O(n_in_node) per split, no data copy.
2. Per-tree variant subsample is also a `Vec<usize>` into the master variant list. No genotype vector is ever copied.
3. Genotype access goes through the packed-accessor trait, so the tree code is agnostic to packed-vs-dense storage.
4. Remove `NodeData<'a>` and its lifetime gymnastics. Tree nodes just hold indices; the genotype matrix lives outside, owned by the `Forest`.

This also simplifies the type signatures substantially — `NodeData<'a>` exists solely because the current design materializes data slices, and once we stop doing that, the lifetime parameter goes away.

### Score computation

`calc_gini` and `calc_sdr` become zero-allocation over packed iterators. For the binary-pheno × binary-genotype Gini case, the 4 counters (p0g0, p1g0, p0g1, p1g1) can be computed by bit-packed popcount on aligned sample slices. Profile before optimizing — may not be the bottleneck.

### Importance aggregation

Replace clone-remove-insert with `HashMap::entry(k).or_default().push(v)`. Trivial, strictly better. Same treatment in `forest::get_var_importances` and `tree::get_importance`.

### `statistics::mean` / `std_deviation`

Single-pass Welford's algorithm. Rename to make the "ignore negatives" semantics explicit (e.g., `positive_mean`, `positive_std`) — right now the behavior is load-bearing and invisible at call sites.

---

## CLI redesign

Clap 4 with subcommands. Clean break from current interface.

```
genetic_forest <subcommand> [options]

  ingest      Convert VCF → packed .bed+.bim+.fam
  run         Grow forests, emit variant importances + tree topology
  scan        Read tree topology, emit paired-selection-frequency table (epistasis hypotheses)
  symbolic    Grow forests on a symbolic variant table (HLA-style input)
```

### `run` defaults (from README "best known")

```
--n-tree 10000      --mtry 0.01         --max-depth 4    --subj-fraction 0.666
--n-tree-2 1000     --mtry-2 0.1        --max-depth-2 4  --subj-fraction-2 0.666
--n-iter 10         --z-keep 0          --threads <num_cpus>
```

User's minimum invocation for a default SNP run:

```
genetic_forest run --bed cohort.bed --pheno cohort.phen
```

### Config file alternative

```
genetic_forest run --config experiment.toml
```

With `--<flag>` overrides applied on top. TOML schema TBD; sketch:

```toml
[input]
bed = "cohort.bed"
pheno = "cohort.phen"
outcome = "auto"

[stage1]
n_tree = 10000
mtry = 0.01
max_depth = 4
subj_fraction = 0.666

[stage2]
n_tree = 1000
mtry = 0.1
max_depth = 4
subj_fraction = 0.666
n_iter = 10

[pruning]
z_keep = 0.0

[runtime]
threads = 8
```

---

## Finish the instrument — `scan` subcommand

Implement paired-selection-frequency test. Replaces the stub in `src/genetic.rs`.

**Algorithm:**

1. Input: tree topology output from `run` (the `--output-forest` format) + per-variant appearance counts.
2. For each tree, extract set of variants used (any node, not just root). Optionally restrict to variants above a node-depth or importance threshold.
3. Build co-occurrence counter: `HashMap<(var_a, var_b), count>` for unordered pairs (`var_a < var_b`).
4. Per-variant tree count: `HashMap<var, count>`.
5. For each pair with observed co-occurrence:
   - `expected_rate = (count_a / n_trees) * (count_b / n_trees)`
   - `expected_cooccurrence = expected_rate * n_trees`
   - One-sided binomial test: P(X ≥ observed | n=n_trees, p=expected_rate)
6. BH correction across tested pairs.
7. Output TSV: `var_a\tvar_b\tobserved\texpected\tp_raw\tq_bh`, sorted by `q_bh`.

**Why this goes in its own subcommand:** it consumes the forest output and is cheap relative to growing the forest; users will want to re-run it with different thresholds and corrections without regrowing.

**Scale consideration:** at 1M variants post-pruning → realistically a few thousand survivors → millions of pairs, tractable. If post-prune set is still huge (> 10k), precompute co-occurrence lazily (only for pairs that actually co-occur in at least one tree).

---

## Testing

Minimal but targeted. No goldplating.

1. **Unit tests** on `calc_gini`, `calc_sdr`, `positive_mean`, `positive_std` against hand-computed values.
2. **Packed-accessor round-trip test**: write a small `.bed`, read each cell back, compare.
3. **End-to-end smoke test**: synthetic dataset with planted epistatic pair (two variants whose *interaction* predicts phenotype, neither alone does), assert recovery in top-N by `scan`. Uses `scripts/generate_test_data.py` pattern extended with planted signal.
4. **Null property test**: phenotype-shuffled data → z-score distribution of importances is roughly N(0,1). Sanity check that the shuffle baseline is calibrated.

---

## Phased rollout

Each phase leaves the tool in a working state. Roughly ordered by dependency + value-per-effort.

### Phase 0 — cleanup (fast, unblocks everything) — **DONE**

- [x] Fix `src/main.rs:92` unused-borrow warning.
- [x] Bump clap 3.1 → 4.x (pinned to `~4.4`; clap 4.5+ pulls `clap_lex 1.x` which needs edition2024, not available on this host's Rust 1.75).
- [x] Pin all `*` deps in `Cargo.toml`.
- [x] Delete `src/vcf.rs` and `src/genetic.rs` stubs (git remembers; we'll re-add as real modules in their respective phases).
- [x] Single-pass `statistics::mean`/`std_deviation` with explicit "positive-only" naming (now `positive_mean` / `positive_std`, Welford's algorithm).
- [x] Replace clone-remove-insert HashMap pattern with `entry().or_default()`.

### Phase 1 — inner-loop rework (biggest perf win) — **DONE**

- [x] Introduce `GenotypeStore` trait (`src/store.rs`): `n_samples`, `n_variants`, `get`.
- [x] `DenseStore` column-major `Vec<u8>` backing implementation.
- [x] `Dataset` / `TreeSample` (`src/dataset.rs`) replace `GenoMatrix` / `GenoMatrixSlice`.
- [x] Tree rewritten to hold `Vec<usize>` subject indices; `NodeData<'a>` and all lifetime params gone.
- [x] `calc_sdr` now single-pass Welford's (parent + two branches in one traversal).
- [x] CSV reader produces a `DenseStore`-backed `Dataset`.
- [x] `sprs` dependency removed — no longer used.
- [x] End-to-end smoke test against generated data: runs clean, emits expected output format.

**Preserved quirk (flagged for Phase 6):** `Node::get_importance` subtracts child contributions via `(nl.node_n / n.n) as f64 * nl.score`. The original uses `usize / usize` division inside the cast, which is always 0 in practice (node_n < n for every child). The rewrite preserves this for behavior parity; revisit during null-shuffle calibration in Phase 6.

### Phase 2 — packed storage + VCF ingest

- [ ] Plink `.bed`/`.bim`/`.fam` read/write via the `GenotypeStore` trait. Memory-mapped read path.
- [ ] `ingest` subcommand: VCF → plink trio via `noodles`.
- [ ] MAF/missingness filters at ingest.
- [ ] Encoding flag (`--encoding dominant`, others deferred).
- [ ] Missing-genotype handling (`--missing drop|impute-major|impute-minor`).

### Phase 3 — CLI redesign

- [ ] Subcommand structure: `run`, `ingest`, `scan`, `symbolic`.
- [ ] Defaults baked in per README best-known values.
- [ ] Phenotype file support (`sample_id\tpheno` TSV).
- [ ] Auto-detect binary vs. continuous outcome.
- [ ] Optional TOML config file with flag overrides.

### Phase 4 — symbolic/HLA mode

- [ ] `symbolic` subcommand: read sample-variant TSV, one-hot into dense `GenotypeStore`.
- [ ] Validate: same forest code runs unchanged on dense store.

### Phase 5 — finish the instrument

- [ ] `scan` subcommand implementing paired-selection-frequency.
- [ ] Tree-topology output format stabilized and documented (this becomes `scan`'s input).
- [ ] BH correction, sorted TSV output.

### Phase 6 — validation

- [ ] Unit tests on scoring + statistics functions.
- [ ] Packed `.bed` round-trip test.
- [ ] Synthetic-epistasis smoke test.
- [ ] Null-shuffle z-score calibration test.

---

## Open questions / decisions deferred

- **Additive encoding for SNPs.** Dominant is fine for Phase 2. If additive is needed later, requires either tree-side ternary splits (significant tree.rs rework) or split-at-ingest into two dominant-style columns per variant. Defer until a real use case demands it.
- **Continuous genotype dosages** (from imputation). VCF `GT` fields are 0/1/2; `DS` or `GP` fields encode uncertainty. Currently ignored. Could be a Phase 7+ addition.
- **Tree-topology output format.** Current text format is ad-hoc. Choose between: stabilize current format, switch to JSON, or a binary format (Arrow?). Affects `scan`'s ingest. Probably keep current format, stabilize it with a version header.
- **Packed-accessor performance** at 100k × 1M scale. May need to revisit if profiling shows the 2-bit unpack is a bottleneck in the hot path. Worst case: add a "dense hot path" for per-tree subsamples where we materialize the sampled columns into a dense slab (one-time cost per tree).
