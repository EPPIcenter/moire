---
status: accepted
date: 2026-11-29
---

# Store summaries: draw-chain selection, Run diagnostics, optional DuckDB path, and summary cache

Extends [ADR-0020](0020-windowed-parquet-store-and-run-driver.md) without
changing the sampler, Trace or Block schemas, or checkpoints. Covers four
store-level capabilities: Window-by-Window streaming for clone-sharing
consumers, mid-run chain selection, Run/Block/burn-in diagnostics, an optional
DuckDB SQL path for the 14 posterior summaries, and an explicit on-disk summary
cache under `<analysis>/summaries/`.

Full cache layout, JSON manifest fields, atomic commit rules, and external
DuckDB/Python reading patterns are specified in
[`design/specs/store-layout.md`](../specs/store-layout.md).

## Context

With the windowed Parquet run store in place (ADR-0020), every Window of every
Run—including burn-in Traces and unthinned Blocks—lives on disk and opens
mid-run. Four gaps kept store summaries from taking advantage of that layout:

1. **Unbounded clone-history reads.** `summarize_kin_rates()` and `check_fit()`'s
   co-carriage check still read every chain's `carried_clones` through
   `fit_view()`, loading the full clone history into RAM rather than streaming
   Window by Window as `summarize_shared_clones()` does.
2. **Mid-run failure on burn-in and unequal chains.** Opening an Analysis while
   chains still run broke summaries whenever one Run remained in `"burn_in"`
   with zero sampling draws (`check_fit()` reported uncomputable ESS, `NaN`
   occupancy, and `NA` rows), while unequal sampling draw counts across Runs
   were pooled with no warning.
3. **No structured Run, Block, or burn-in readers.** `print.moire_store()`
   showed only status and Window counts. Inspecting sweep throughput, move
   acceptance, parallel-tempering swap rates, or burn-in milestones required
   ad-hoc scripts over `read_store_table()`.
4. **Summary cost and recomputation at surveillance scale.** Every store
   summary went through `fit_view()`, reading Parquet files one by one with
   `nanoparquet` and rebuilding nested R chain lists before computing a
   quantile. On a national cohort (`N = 2,585`, 4 chains, 26–150 loci), each
   call reshaped tens of millions of rows in R, and nothing persisted across
   sessions.

## Decision

### 1. Stream `summarize_kin_rates()` and `check_fit()` over `draw_blocks()`

- `summarize_kin_rates()` (`R/kin_rates.R`) reads
  `draw_blocks(x, shared_descent_fields(model), merge_chains)` one Window at a
  time, computing each block's population labels (when the population route
  applies) and per-step related indicator before appending binned rates. A
  single block-level helper carries the per-step related logic, with
  `related_at_step()` (used by `related_matrix()`) as a thin wrapper.
- `check_fit()` (`R/fit_summary.R`) no longer asks `fit_view()` for
  `carried_clones`. `co_carriage_flags()` accepts the store (or fit) directly
  and runs two streamed passes over `draw_blocks(x, "carried_clones", ...)`:
  pass 1 accumulates the pooled co-carriage matrix via `co_carriage_matrix()`,
  and pass 2 streams per-chain blocks to record carriage indicators only for
  the checked uncertain pairs.

### 2. Draw-chain selection for mid-run and unequal Analyses

A single resolver (`resolve_store_draw_chains()` in `R/store_draw_chains.R`),
called by `fit_view()`, `draw_blocks()`, the DuckDB path, and
`write_summaries()`, decides which Runs contribute posterior draws:

- A Run is selected when its closed `"sampling"` Windows record at least one
  row (`recorded_rows > 0`).
- Skipped Runs (still in `"burn_in"`) emit one combined message naming them.
- If no Run has sampling draws yet, the call errors and points the user to
  `summarize_runs()` and `summarize_burnin()`.
- If selected Runs hold unequal sampling draw counts, one warning lists each
  Run's count and documents the active pooling rules (pooled summaries weight
  Runs by draw count, `summarize_population_membership()` averages chain means
  with equal weight, and split-R-hat truncates to the shortest Run).
- The selection is recorded on the handle (`store$draw_chains`, copy-on-modify)
  so repeated seam calls inside one summary emit notices once, while fresh
  top-level calls re-scan newly closed Windows.
- Selected Runs keep their original 1-based Run numbers via
  `attr(..., "chain_ids")` on `store_fit_view()` and `store_draw_blocks()`.
  `apply_store_relabel()`, `per_chain()`, `parameter_table()`,
  `summarize_shared_clones()`, and `stream_population_membership()` all match
  and label by Run number rather than position in the subset, so skipping
  `chain-02` never renumbers `chain-03` or shifts its ECR permutations.
- In-memory `moire_fit` inputs are unchanged. Diagnostic readers
  (`summarize_runs()`, `summarize_acceptance()`, `summarize_swaps()`,
  `summarize_burnin()`) never skip a Run and work on standalone Run
  directories without `analysis.rds`.

### 3. Run, Block, and burn-in diagnostics

Four exported diagnostic functions read closed markers, manifests, Blocks,
events, and light Traces directly (rejecting `moire_fit` with a pointer to
`export_parquet()`):

- **`summarize_runs(x)` (`R/store_runs.R`):** Returns one row per Run with
  `chain`, `run`, `status` (`"completed"`, `"in_progress"`, `"interrupted"`,
  `"max_runtime"`, `"initialization_failed"`, resolved from the latest
  `run_ended` vs `run_resumed` event), `phase`, Window counts, `last_window`,
  `last_iteration`, manifest targets (`burn_in`, `samples`, updated from
  `run_resumed` `target_samples`), `sampling_draws`, `resumes`, `seconds`,
  `sweeps_per_second` (computed via `marker_window_sweeps()`, which assigns 0
  sweeps to zero-sweep Windows such as initialization failures or boundary
  closes), `non_finite`, `started_at`, and `updated_at`. `print.moire_store()`
  renders one line per Run from this table without running `check_fit()`.
- **`summarize_acceptance(x, phase, by_chain, per_window)` (`R/store_blocks.R`):**
  Aggregates `acceptance` Blocks joined to `structure/samplers` (`type`,
  `target`) and covered `sweeps` per Run or pooled, across Windows or
  per Window (`phase = "all"` keeps `"burn_in"` and `"sampling"` as separate
  rows). Sets `rate = NA` whenever `proposed` is `NA` or `0` so missing
  denominators are never shown as zero acceptance; `sweeps` provides a common
  scale for moves whose proposal count is not recorded separately.
- **`summarize_swaps(x, phase, by_chain, per_window)` (`R/store_blocks.R`):**
  Aggregates `swaps` Blocks with `temperature`, `next_temperature` (resolved
  per Window from the `chains` Trace's last recorded sweep, falling back in
  order to the previous Window, `burn_in_ended` temperatures, then
  `sampler_args$pt_chains`), `accepted`, `attempted`, `rate`, and adaptation
  `barrier`. Returns a typed 0-row data frame when `pt_chains = 1`.
- **`plot_chain_swaps(x, per_window = FALSE)` (`R/plotting.R`, `R/store_blocks.R`):**
  On a store, uses exact `sum(accepted) / sum(attempted)` over closed sampling
  Windows (matching finished fits identically while staying accurate mid-run).
  `per_window = TRUE` (store only) plots per-Window swap rate per temperature
  pair with burn-in Windows shaded.
- **`summarize_burnin(x, phase = c("burn_in", "all"), columns = NULL)` (`R/store_burnin.R`):**
  Returns `list(trace, milestones)`: `trace` joins each Run's `run_scalars`
  Trace with per-sweep `mean_sample_coi` and `mean_sample_effective_coi` from
  `samples`; `milestones` extracts `clone_formation_ended`,
  `temperatures_adapted`, `label_schedule_frozen`, and `burn_in_ended` events
  across all closed Windows (so boundary events on sampling sweep 0 are never
  missed).

### 4. Optional DuckDB SQL path and parity contract

When `x` is a `moire_store`, `isTRUE(getOption("moire.duckdb", TRUE))`, and
suggested packages `duckdb` and `DBI` load, 14 posterior summaries execute in
DuckDB SQL (`R/store_sql.R`, `R/store_sql_samples.R`, `R/store_sql_freqs.R`,
`R/store_sql_populations.R`):

- **Per-sample (5):** `summarize_coi()`, `summarize_effective_coi()` (reads
  stored `samples.effective_coi`), `summarize_relatedness()`,
  `summarize_epsilon_pos()`, `summarize_epsilon_neg()`.
- **Frequency & diversity (3):** `summarize_allele_freqs()`, `summarize_he()`,
  `summarize_ancestral_freqs()`.
- **Population (6):** `summarize_population_weights()`,
  `summarize_population_drift()`, `summarize_population_membership()`,
  `summarize_population_assignments()`, `summarize_population_coi()`,
  `summarize_co_transmission()`.

Without `duckdb`/`DBI`, or with `options(moire.duckdb = FALSE)`, every function
falls back silently to `fit_view()`. `options(moire.duckdb_threads = <int>)`
sets `SET threads` to respect HPC job allocations. Functions with complex
post-processing or streaming accumulators (`summarize_fit()`, `check_fit()`,
`summarize_shared_clones()`, `summarize_kin_rates()`,
`summarize_recovered_mass()`, `summarize_allele_freq_fn()`,
`calculate_med_allele_freqs()`) stay on `fit_view()` / `draw_blocks()`.

**Parity contract:** Every DuckDB summary returns `identical()` column names,
classes, key values, `NA`/`NaN` masks, and row order compared to `fit_view()`,
agrees on all doubles within a relative tolerance of `1e-12`, and returns
bit-identical (`identical()`) results across DuckDB thread counts.

**Engine rules (verified on DuckDB 1.5.6 with R 4.5.2):**

- **Fresh connection per call:** Open `duckdb::duckdb(shared_home = FALSE)`
  (avoids the 1.5.6 shared-home CLI notice) and close with `shutdown = TRUE` on
  exit so forked workers never share a connection. Execute
  `SET disabled_optimizers = 'common_subplan'` on every connection.
- **Explicit closed-Window file lists:** Build file lists per selected Run from
  `table_files()` (enforcing `_closed/` markers and the stale-file guard),
  quoted via `DBI::dbQuoteString()`. Never pass directory globs, and omit
  chains with empty file lists.
- **Projection, promotion, and filtering:** Select columns by name, inject the
  Run number as `CAST(<c> AS INTEGER) AS "chain"`, cast all schema `FLOAT`
  columns to `DOUBLE` before any aggregate, and filter `WHERE isfinite(...)`
  before quantiles and means.
- **Unpacked quantiles and ordered compensated means:** Compute
  `quantile_cont(_val, [lo, 0.5, hi])` and unpack `q[1]`, `q[2]`, `q[3]` as
  three scalar `DOUBLE` columns in SQL, with `NULLIF(COUNT(_val), 0)` in the
  mean denominator and scaffold `LEFT JOIN`s so empty groups (e.g. unoccupied
  populations) keep `NA` stats and `n_finite = 0L`. Compute means with
  single-pass ordered compensated summation
  `FSUM(_val ORDER BY _val) / NULLIF(COUNT(_val), 0)` (and
  `1.0 - FSUM(_f * _f ORDER BY _f)` for per-draw heterozygosity). Two-pass
  `SUM()` passed small synthetic probes but showed 1-ULP (`~6e-16`)
  non-determinism between 1 and 4 DuckDB threads on 10 of 14 summaries at
  Namibia scale because parallel `SUM()` merges partial sums in
  thread-completion order. Ordering before `FSUM()` eliminates thread-order
  dependence completely while keeping relative error against R's `mean()` under
  `1.94e-15`.
- **Allele-frequency missingness:** Replace `NULL` and `NaN` explicitly via
  `CASE WHEN "frequency" IS NULL OR isnan("frequency") THEN 0.0 ELSE CAST("frequency" AS DOUBLE) END`
  (`coalesce(NaN, 0.0)` returns `NaN` in DuckDB) and emit the exact R warning
  once when any row matches.
- **Relabelling join and shared R assembly:** Call `ensure_relabeled()` first,
  register permutations from `resolve_store_relabel_perms()` as a DuckDB table,
  and `INNER JOIN` on `(chain, CAST(iteration AS BIGINT), old_pop)`. SQL
  returns numeric aggregates and integer keys only; R builds the final data
  frame with the same helpers (`assemble_post_summary()`, etc.) as `fit_view()`.

| DuckDB 1.5.6 empirical check | Observed behaviour | Engine rule |
|---|---|---|
| `quantile_cont()` vs R type 7 (`DOUBLE`) | Max relative diff `2.8e-15`; 163/900 not bit-identical (`lo + h*(hi - lo)` vs `(1 - h)*lo + h*hi`) | `1e-12` relative parity contract |
| `quantile_cont()` on `INTEGER` | Identical to R; returns `DOUBLE` | None |
| `quantile_cont()` on `FLOAT` | Returns `FLOAT`, off by up to `2e-8` | Cast `FLOAT` to `DOUBLE` before aggregation |
| `AVG()`, `FAVG()`, parallel `SUM()` | Differ in the last bits across thread counts (`~6e-16` on 10/14 summaries at Namibia scale even with two-pass `SUM()`) | Single-pass ordered `FSUM(_val ORDER BY _val) / NULLIF(COUNT(_val), 0)` (`1.94e-15` max rel diff vs R; `identical()` 1t vs 4t on 14/14) |
| `NaN`, `Inf`, `NULL` | `quantile_cont()` and `AVG()` keep `NaN`; `COUNT()` counts `NaN`/`Inf`; `coalesce(NaN, 0)` returns `NaN` | `WHERE isfinite(...)`; explicit `IS NULL OR isnan(...)` for frequencies |
| `quantile_cont()` list-column on empty group | Returns `NULL`, dropping rows under `do.call(rbind, ...)` | Unpack `q[1]`, `q[2]`, `q[3]` to scalar `DOUBLE` in SQL |
| `read_parquet([])` | Binder error | Skip chains with no closed files for the table |
| Directory glob (`table/*.parquet`) | Matches hidden `.window-NNNNNN.in-flight.parquet` files | Explicit closed-Window file lists from markers |
| Schema mismatch across files | Errors when a selected column is missing | Select columns explicitly by name |
| `INT64` returned to R | Arrives as `double` | Cast returned keys to `INTEGER`; cast registered `iteration` to `BIGINT` in joins |
| `common_subplan` optimizer | Can return wrong rows when left-joining two aggregations of one joined subquery grouped by different keys | `SET disabled_optimizers = 'common_subplan'` on every connection |
| `duckdb::duckdb()` default `shared_home` | Emits a CLI notice about the extension directory | Open with `shared_home = FALSE` |

### 5. Explicit summary cache (`<analysis>/summaries/`)

`write_summaries()` and `read_summaries()` (`R/store_summaries.R`) persist
commonly shared tables without coupling `summarize_*()` to cached state:

- **Snapshot pin:** Before computing any table, `write_summaries()` records
  every Run's current last closed Window in a package-level map consulted by
  `closed_windows()` (restored on exit, even on error). Every table, any ECR
  relabelling, and `through_window` cover the exact same closed Windows even
  while chains keep writing.
- **Cached tables:** `summarize_fit()` (`fit_samples`, `fit_parameters`),
  `summarize_shared_clones()` (`shared_clones_*` when `clone_sharing`),
  `summarize_runs()` (`runs`), `summarize_acceptance(phase = "all")`
  (`acceptance`), and `summarize_swaps(phase = "all")` (`swaps`, when
  `pt_chains > 1`).
- **Atomic generational writes:** Each non-empty table is written with
  `nanoparquet` (zstd level 3, `INT32`/`DOUBLE`/`STRING`/`BOOLEAN`) to
  `<name>.<token>.parquet` where `<token>` is `<YYYYMMDDTHHMMSSZ>-<pid>-<seq>`
  using a package-level monotonic counter (never touching `.Random.seed`). Zero-row
  tables write no file (`"file": null`) and are rebuilt from manifest column
  types on read. `summaries.json` (`format_version = 1`) commits atomically
  after all Parquet files, and stale-token `.parquet` files are removed only
  after the manifest rename and directory `fsync`.
- **Persistence and staleness:** Only Analysis handles persist; single-Run
  handles return an in-memory `moire_summaries` object (`attr(, "persisted") = FALSE`).
  Write failures on read-only directories warn and return tables in memory.
  `read_summaries(x, stale = c("warn", "error", "refresh"))` checks every Run's
  last closed Window against `through_window` and never runs implicitly inside
  `summarize_*()`.

## Consequences

### Positive

- Clone-sharing diagnostics (`summarize_kin_rates()`, `check_fit()`) match
  `summarize_shared_clones()`'s bounded streaming memory footprint.
- Active multi-day Analyses can be summarised, diagnosed, and cached mid-run
  without empty burn-in chains breaking `check_fit()` or shifting Run numbers
  and relabelling permutations.
- Run throughput, move acceptance, parallel-tempering swap dynamics, and
  burn-in milestones become first-class, standalone-Run-compatible diagnostics.
- Surveillance-scale posterior summaries run 6.3x–8.6x faster with DuckDB
  installed while preserving `1e-12` parity, bit-identical multi-thread
  determinism, and zero new `Imports`.
- Downstream dashboards, scripts, and Python readers can load a consistent,
  self-describing summary cache directly from `<analysis>/summaries/`.

### Trade-offs & risks

- **Two summary backends to keep in parity.** Changes to any of the 14
  DuckDB-accelerated summaries must update both the R and SQL paths. Mitigated
  by the `options(moire.duckdb = FALSE)` parity test suite (`test-store-sql*.R`)
  and `data-raw/store_checks/summaries_duckdb.R`.
- **DuckDB version sensitivity.** Future DuckDB releases could alter optimizer
  behaviour, `quantile_cont()`, or `FSUM(... ORDER BY ...)` semantics;
  `summaries_duckdb.R` re-verifies both `1e-12` parity and 1-thread vs 4-thread
  `identical()` determinism on demand.
- **Partial acceptance denominators.** Single-site C++ moves still record
  `proposed = NA`, so `summarize_acceptance()` reports `rate = NA` for those
  moves until the C++ Window buffer records their proposal counts.
- **Single-slot explicit cache.** `<analysis>/summaries/` stores one parameter
  set at a time and is never read implicitly by `summarize_*()`.

## Considered alternatives

- **Cached DuckDB connection or persistent `.duckdb` database file.** Rejected
  because summaries may run inside forked workers, persistent database files
  contend on HPC NFS/Lustre locks, and opening a fresh in-memory connection
  adds negligible overhead.
- **`dbplyr` / lazy tables.** Rejected to avoid new `Imports` dependencies and
  SQL translation fragility around `FLOAT`-to-`DOUBLE` casts, scalar unpacking
  of `quantile_cont()`, ordered `FSUM()`, and `common_subplan` disabling.
- **Implicit cache reads inside `summarize_*()`.** Rejected because differing
  quantile or threshold arguments, or newly closed Windows, could silently
  return mismatched or stale tables.
- **Calling full `summarize_shared_clones()` inside `check_fit()`.** Rejected
  because pass 2 of `summarize_shared_clones()` matches posterior clones and
  reads `clone_founders`, work that co-carriage diagnostics do not need.
- **Bit-identical quantiles between DuckDB and R.** Rejected because DuckDB's
  `quantile_cont()` and R's `stats::quantile(type = 7)` use algebraically
  equivalent interpolation formulas that differ by `~1–3e-15` in IEEE-754
  rounding; `1e-12` relative parity with `identical()` multi-thread determinism
  is the clean contract.
- **Unordered `AVG()`/`FAVG()` or two-pass `SUM()`.** Rejected because all
  three produced 1-ULP thread-order variation between 1 and 4 DuckDB threads on
  large tables; ordered `FSUM(_val ORDER BY _val)` is single-pass and
  bit-identical across thread counts.

## Verification and Namibia-scale benchmark

Measured with `data-raw/store_checks/summaries_duckdb.R` on an Apple M4 Pro
(`Darwin 25.6.0`, `arm64`, `R 4.5.2`, `duckdb 1.5.6`, `DBI 1.3.0`,
`nanoparquet 0.5.2`) over a synthetic Namibia-scale store (`2,585` samples,
`4` chains, `400` draws/chain, `window = 50`, `6` alleles/locus, unlabelled
`K = 3` with `3,200/4,800` non-identity relabel permutation rows,
`within_host = "co_transmission"`, `sampled_ancestor = TRUE`,
`learned_drift_prior = TRUE`):

| Panel | Total R `fit_view()` | Total DuckDB 1t | Total DuckDB 4t | Max rel diff vs R | 1t vs 4t `identical()` |
|---|---:|---:|---:|---:|:---:|
| 26 loci (14 summaries) | 23.42 s | 8.98 s (2.61x) | 3.74 s (6.27x) | `1.41e-15` | PASS (14/14) |
| 150 loci (14 summaries) | 46.17 s | 13.30 s (3.47x) | 5.36 s (8.61x) | `1.94e-15` | PASS (14/14) |

Notable 4-thread speed-ups against R `fit_view()`:

- **26 loci:** `summarize_population_coi` 13.59x,
  `summarize_population_membership` 8.71x, `summarize_population_drift` 7.02x,
  `summarize_population_weights` 6.99x, `summarize_relatedness` 5.74x,
  `summarize_coi` 4.86x.
- **150 loci:** `summarize_population_coi` 16.86x (2.50 s -> 0.15 s),
  `summarize_population_weights` 16.37x, `summarize_co_transmission` 15.84x,
  `summarize_population_drift` 14.99x, `summarize_relatedness` 11.77x,
  `summarize_coi` 10.56x, `summarize_population_membership` 8.68x
  (9.29 s -> 1.07 s), `summarize_ancestral_freqs` 8.28x,
  `summarize_allele_freqs` 7.82x (3.15 s -> 0.40 s), `summarize_he` 4.81x
  (3.35 s -> 0.70 s).
