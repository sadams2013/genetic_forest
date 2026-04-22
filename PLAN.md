# Modernization & Optimization Plan

Living document. Reflects design discussion as of 2026-04-22 (Phase 2 complete).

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

| Mode | Samples | Variants | In-memory representation |
|---|---|---|---|
| SNP (large) | up to 100k | up to 1M | 2-bit packed, column-major; ~25 GB |
| Symbolic (HLA etc.) | up to 100k | low thousands | Dense `u8`, column-major; < 1 GB |

Both modes reduce to the same internal abstraction: `n_samples × n_variants` binary matrix with per-variant string IDs. The difference is only in ingest and in-memory backing. There is no on-disk format owned by this tool — VCF is parsed on every run (see "VCF re-parse cost" in open questions).

---

## Input modes

### Mode A — VCF (SNP analysis)

- Parser: **`noodles`** (pure Rust; `cargo install`-friendly). `.vcf`, `.vcf.gz` (bgzf) supported.
- Filter during load: bi-allelic SNPs only, configurable MAF floor (default 0.01) and missingness ceiling (default 0.05).
- Genotype encoding: configurable via `--encoding {additive,dominant,recessive}`. Default **dominant** (matches current `convert_test_data.py` behavior: any alt allele → 1).
  - Note: current tree code only handles binary splits. Additive (0/1/2) would need either recoding to dominant/recessive on load, or tree-side multi-way splits. Start with dominant-only; revisit if the science needs it.
- Missing genotypes: `--missing {drop,impute-major,impute-minor}`. Default `drop` variant if missingness > ceiling; otherwise impute to major allele. Imputation happens after MAF is computed from the pre-imputation call counts.
- VCF is parsed and packed into memory on every run. No on-disk cache. See open questions.

### Mode B — symbolic / categorical

- Input: TSV with header `sample_id\tvariant_id\t[dose]`, one row per (sample, carried variant). Dose optional (default 1).
- One-hot into the binary matrix at load time. Each unique `variant_id` becomes a column.
- Same downstream pipeline as Mode A.

### Phenotype file (both modes)

Plain TSV, no header: `sample_id\tphenotype`. Phenotype is numeric.

- Auto-detect binary vs. continuous: if all values ∈ {0, 1}, treat as binary; else continuous. `--outcome {auto,binary,continuous}` to override.
- Samples in phenotype file but not in variant data: warn, drop.
- Samples in variant data but not in phenotype file: error (user must decide).

---

## Storage & internal representation

### Packed in-memory store (Mode A)

2 bits per genotype, column-major (one variant's samples contiguous), sample-major within a variant. Built in memory directly from the VCF stream; never persisted to disk. At 100k × 1M this is ~25 GB of resident memory — fits on a workstation, doesn't fit on a laptop.

**Why packed in memory:** dense `u8` is 100 GB at target scale and won't fit. `.bed`-style 2-bit packing is a forced move for the storage density; the plink *format* isn't needed because we never persist.

**Why no disk format:** users already have VCF; forcing a second file format adds friction without value now that we're not amortizing parse cost across runs. If VCF parse time becomes a real problem, the answer is likely PGEN support (see open questions), not a proprietary sidecar.

### Accessor

- Backed by a plain `Vec<u8>` (4 genotypes per byte).
- Accessor: `fn get(&self, sample_ix: usize, variant_ix: usize) -> u8`, two-bit unpack with a 256-entry lookup table for whole-byte decode paths.
- Column iteration (variant at a time) is cache-coherent; this matches how the tree algorithm actually accesses data.

For Mode B (symbolic), skip packing — use dense `Vec<u8>` column-major, same `GenotypeStore` interface.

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

  run         Grow forests on VCF input, emit variant importances + tree topology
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
genetic_forest run --vcf cohort.vcf.gz --pheno cohort.phen
```

### Config file alternative

```
genetic_forest run --config experiment.toml
```

With `--<flag>` overrides applied on top. TOML schema TBD; sketch:

```toml
[input]
vcf = "cohort.vcf.gz"
pheno = "cohort.phen"
outcome = "auto"
encoding = "dominant"
missing = "impute-major"
maf_floor = 0.01
missingness_ceiling = 0.05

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
2. **`PackedStore` round-trip test**: fill a small store with a known pattern (all four 2-bit codes, odd `n_samples` so the last byte is partial), read every cell back, compare.
3. **VCF loader smoke test**: tiny fixture VCF → `PackedStore` with expected cell values; exercises MAF filter, missingness filter, and dominant encoding.
4. **End-to-end smoke test**: synthetic dataset with planted epistatic pair (two variants whose *interaction* predicts phenotype, neither alone does), assert recovery in top-N by `scan`. Uses `scripts/generate_test_data.py` pattern extended with planted signal and a VCF emitter.
5. **Null property test**: phenotype-shuffled data → z-score distribution of importances is roughly N(0,1). Sanity check that the shuffle baseline is calibrated.

---

## Phased rollout

Each phase leaves the tool in a working state. Roughly ordered by dependency + value-per-effort.

### Phase 0 — cleanup (fast, unblocks everything) — **DONE**

- [x] Fix `src/main.rs:92` unused-borrow warning.
- [x] Bump clap 3.1 → 4.x (originally pinned to `~4.4` under Rust 1.75; relaxed to `"4"` in Phase 2 after the toolchain bump).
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

### Phase 2 — packed in-memory store + VCF loader — **DONE**

- [x] Generalize `Dataset` / `Forest` / `Tree` over `S: GenotypeStore` (currently hard-coded to `DenseStore`). Pure refactor, no behavior change. *(`Dataset<S>`, `Forest::grow<S>`, `Node::grow<S>`, `build<S>`, `calc_gini<S>`, `calc_sdr<S>` — generic throughout; monomorphizes so `store.get` inlines in the split hot loop.)*
- [x] Introduce clap subcommand harness: `run` (current CSV behavior preserved behind a `--csv` flag for dev/test), plus placeholders for `scan` / `symbolic`. *(`scan` and `symbolic` exit with "not yet implemented" and a phase tag.)*
- [x] `PackedStore` (new `src/store.rs` impl): 2-bit column-major, 256-entry LUT decode, `GenotypeStore` impl. *(Plus `#[cfg(test)]` round-trip tests: all-codes partial-last-byte, locality of `set`, dominant pattern.)*
- [x] VCF loader via `noodles` streaming into `PackedStore` (`src/vcf.rs`). Two-pass (count survivors → allocate → fill). Bi-allelic SNP filter, MAF floor, missingness ceiling — all computed on pre-imputation call counts. Auto-detects `.vcf.gz` (bgzf) by extension.
- [x] Encoding flag (`--encoding dominant`; additive/recessive deferred).
- [x] Missing-genotype handling (`--missing drop|impute-major|impute-minor`).
- [x] Wire `run --vcf --pheno` end-to-end; CSV path stays alive temporarily behind `--csv` and is removed in Phase 3 or 4. *(Phenotype TSV reader + sample-ID alignment in `reader.rs`; VCF-ID-preserving `Vec<Variant>` built from record IDs with `chr:pos:ref:alt` fallback.)*

**Out-of-scope fixups landed here:**
- [x] Toolchain bumped off Rust 1.75; pinned via `rust-toolchain.toml` (`stable`). Clap un-pinned from `~4.4` to `"4"`.
- [x] Committed minimal VCF + phenotype fixtures (`test/tiny.vcf`, `test/tiny.phen`) for the VCF smoke path.
- [x] `Node::grow` short-circuits on empty `sample_ixs` — small cohorts + phenotype-weighted sampling can produce zero-subject trees, which tripped the preserved Phase-1 integer-division quirk in `get_importance`. Full fix for the quirk itself is still Phase 6.

### Phase 3 — CLI redesign

- [ ] Finalize subcommand structure: `run`, `scan`, `symbolic`. (Harness introduced in Phase 2; this phase fills in `scan` / `symbolic` scaffolding and removes the transitional `--csv` dev flag.)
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
- [ ] `PackedStore` round-trip test.
- [ ] VCF loader smoke test (small fixture).
- [ ] Synthetic-epistasis smoke test.
- [ ] Null-shuffle z-score calibration test.

---

## Open questions / decisions deferred

- **Additive encoding for SNPs.** Dominant is fine for Phase 2. If additive is needed later, requires either tree-side ternary splits (significant tree.rs rework) or split-at-ingest into two dominant-style columns per variant. Defer until a real use case demands it.
- **Continuous genotype dosages** (from imputation). VCF `GT` fields are 0/1/2; `DS` or `GP` fields encode uncertainty. Currently ignored. Could be a Phase 7+ addition.
- **Tree-topology output format.** Current text format is ad-hoc. Choose between: stabilize current format, switch to JSON, or a binary format (Arrow?). Affects `scan`'s ingest. Probably keep current format, stabilize it with a version header.
- **Packed-accessor performance** at 100k × 1M scale. May need to revisit if profiling shows the 2-bit unpack is a bottleneck in the hot path. Worst case: add a "dense hot path" for per-tree subsamples where we materialize the sampled columns into a dense slab (one-time cost per tree).
- **VCF re-parse cost.** VCF is parsed and packed in memory on every `run`; no on-disk cache. At 100k × 1M this is likely tens of minutes of parse before the first tree grows. Acceptable for the initial release. If it becomes a real bottleneck the right answer is PGEN support (below), not a proprietary sidecar cache — PGEN already exists, is fast to load, and is what this tool's users will have if they've been living in plink2.
- **PGEN (plink2) input support.** Natural follow-on to VCF-only. A `PgenLoader` sits next to the VCF loader and streams records into the same `PackedStore`; the `GenotypeStore` trait doesn't change. Caveats: PGEN is substantially more complex than `.bed` (multi-allelic records, variable-length encoding, optional hardcall/dosage separation), and as of writing there is no mature pure-Rust parser — the practical path is FFI to upstream `pgenlib`, which pulls in a C/C++ build dependency. Defer until there's user demand; do not let its complexity leak into the VCF path.
- **Genotype `Dataset` generalization.** `Dataset.store` is currently typed as `DenseStore` concretely. Phase 2 must generalize to either `Dataset<S: GenotypeStore>` (monomorphized, keeps `get` inlinable) or `Box<dyn GenotypeStore>` (dynamic dispatch in the hot loop). The hot-path call frequency argues strongly for the generic; documented here so the choice is made deliberately rather than by accident.
