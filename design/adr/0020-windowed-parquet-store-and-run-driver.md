---
status: proposed
date: 2026-11-29
---

# Windowed Parquet run store, exact checkpoints, and windowed `MCMCDriver`

Establishes the post–Paper 1 (v4.0) sampling and storage architecture for
`moire`, aligning on-disk output, crash recovery, and diagnostics with the
`plasmotrack` run store (`plasmotrack/doc/store-layout.md`) while remaining
CRAN-compatible as an Rcpp package. Complements `design/fit-object.md`, builds
on the Tier 1/2 state-machine refactors (`SweepPhase`, `SwapMode`,
`LabelSchedule::Stage`, `CloneMeta`/`FamilyMeta`, four-stage
`resolve_mcmc_args()`), and incorporates the state-serialization and
verification discipline prototyped on `feature/checkpointing`.

Full directory trees, Parquet schemas, commit rules, and the exact checkpoint
field inventory are specified in
[`design/specs/store-layout.md`](../specs/store-layout.md).

## Context

`run_mcmc()` currently executes an entire chain inside a single C++ call
(`src/main.cpp:run_mcmc`), holds every recorded draw in C++ `std::vector`s
until completion, converts them into one nested `Rcpp::List`, and returns a
single in-memory `moire_fit` object across all chains.

At national surveillance scale this design hits four concrete walls:

1. **No crash recovery or run extension.** The northern Namibia fit
   (`N = 2,585`, 26 loci, 29 sites, 4 chains × 14,000 sweeps) runs for ~72 hours
   on CoreHPC; a 150-locus cohort at comparable scale runs for days to weeks.
   A Slurm preemption, node failure, or underestimated `samples_per_chain`
   discards the entire run because no state is persisted until `run_mcmc()`
   returns.
2. **Memory and `.rds` bloat.** A single Namibia fit serializes to ~1 GB as an
   `.rds` file, and `record_latent_genotypes = TRUE` exhausts RAM on moderate
   cohorts. Saving all recorded draws inside a monolithic checkpoint (as
   prototyped on `feature/checkpointing`) reaches ~3.7 GB uncompressed per chain
   on Namibia and does not bound peak RAM. Every `summarize_*()` or
   `check_fit()` call must hold the entire fit in memory even when reading only
   per-sample `effective_coi` or scalar diagnostics.
3. **Opaque burn-in and live progress.** Burn-in states are discarded except
   for unthinned log-likelihood/prior traces; diagnosing burn-in COI or
   clone-formation drift requires custom scripts, and chains cannot be
   inspected while running.
4. **Fragmented lab tooling.** `plasmotrack` already uses an atomic,
   windowed, zstd-compressed Parquet store with `_closed/window-NNNNNN` commit
   markers, `manifest.json`, `structure/` lookup tables, and checkpoints.
   Aligning `moire` on the same store contract lets one shared R/DuckDB/Arrow,
   Python, and UI stack (`eppicenter-ui`) inspect both tools.

## Decision

### 1. Windowed `MCMCDriver` with two C++ sinks; `nanoparquet`-only writer in R

Unlike `plasmotrack` (a standalone CMake/Conan C++20 binary linking Apache
Arrow directly), `moire` is a CRAN Rcpp package. Linking `libarrow` in
`src/Makevars` would break installation across platforms and violate CRAN
portability expectations.

Instead, separate stepping from persistence cleanly across the R/C++ boundary:

- **Internal C++ driver (`MCMCDriver` behind `Rcpp::XPtr`).** Construct the
  `MCMC` ensemble once inside each worker process (never before a fork, so
  child processes never share RNG state) and step it one Window at a time
  (`mcmc_step_window(driver, n_sweeps)`). Guard every entry point against null
  `XPtr` (e.g. after session reload).
- **One driver, two C++ sinks.**
  - *Accumulating sink* for in-memory `run_mcmc(..., output_dir = NULL)`:
    populates today's C++ draw vectors directly so the in-memory path never
    rebuilds nested lists in R.
  - *Window-buffer sink* for `output_dir != NULL`: holds only the current
    Window's flat columnar buffers, returns them to R as compact vectors/data
    frames along with the state-only checkpoint list, and clears the buffers
    for the next Window.
- **Make `MCMC::finalize()` a `const` view.** Remove the in-place division of
  `swap_barriers` (`src/mcmc.cpp:823`), keeping `swap_barriers` as a raw
  accumulator so finalization is idempotent across windows and run extensions.
- **Single Parquet writer: `nanoparquet` (in `Suggests`).** Write Parquet with
  `nanoparquet` only (tiny, zero external C/C++ library dependencies, zstd
  level 3, `INT64`, `INT(8, signed)`, `FLOAT`, `LIST<INT32>`). Do **not** use
  `arrow` as a writer: `arrow` owns background thread pools that can hang
  across `parallel::mclapply()` forks. Keep `arrow` and `duckdb` as optional
  readers/query engines. Neither is a hard `Imports` dependency: in-memory
  `run_mcmc()` works with zero Parquet packages installed.
- **Known `nanoparquet 0.5.2` constraints (probed empirically):**
  1. `nanoparquet 0.5.2` misdecodes `DELTA_BINARY_PACKED` `INT64` columns after
     the first 32 values (encountered in `plasmotrackr`). `nanoparquet`'s own
     writer emits `PLAIN` + `RLE` + `ZSTD` (never `DELTA_BINARY_PACKED`), so
     `moire`-written files round-trip identically across `nanoparquet`,
     `arrow`, and `duckdb`; tests cross-check `nanoparquet` output against
     `duckdb`/`arrow` when installed.
  2. `nanoparquet 0.5.2` fails when writing a **0-row** data frame containing a
     `LIST` column. Our store rule never writes a Parquet file for a table with
     0 rows in a Window (recording `0` in `_closed/window-NNNNNN` instead),
     avoiding both empty files on Lustre/NFS and this bug.
- **POSIX/Windows durability (`fsync_path()`).** Base R has no `fsync`; add a
  small Rcpp helper calling `fsync()` on both written files and their parent
  directory (`_commit()` on Windows) before/after atomic `file.rename()`.

### 2. Self-contained `plasmotrack`-compatible Runs under an `Analysis` root

Each independent MCMC chain writes one **Run** store matching `plasmotrack`'s
contract (`manifest.json`, `structure/`, `<table>/window-NNNNNN.parquet`,
`_closed/window-NNNNNN`, `phase` column `"burn_in"` or `"sampling"`,
`iteration` and `window` columns, atomic commit rule: **a Window exists if and
only if `_closed/window-NNNNNN` exists**).

- Each `chain-XX/` directory carries its own small `structure/` directory
  (including `observations.parquet` and `depth.parquet`) so a `plasmotrack`
  reader or standalone script pointed directly at `chain-01/` works without
  knowing about sibling chains, and `resume_mcmc()` / `summarize_*()` never
  require the original R `data` object.
- A multi-chain `run_mcmc(output_dir = ...)` call writes an **Analysis** root
  holding `analysis.rds` (exact R source of truth for `sampler_args` and
  `model`—JSON cannot round-trip `Inf`, matrix dimensions, `NULL`, or int vs
  double), `analysis.json` (human- and cross-language view), sibling
  `chain-01/`, `chain-02/`, … Run directories, and an optional `relabel/`
  table for unlabelled `K > 1` ECR alignment. Each worker writes exclusively
  to its own `chain-XX/` directory with zero cross-process lock contention.
- **Thinning grid:** keep `moire`'s existing sampling grid (`step % thin == 0`
  in C++, i.e., 1-based `iteration = burnin + 1 + k * thin` where
  `iteration = step + 1`, with `iteration = 0` for the initial state). This
  differs from `plasmotrack`'s `burnin + k * thin` grid and is documented
  explicitly in `store-layout.md` so in-memory and store fits record the exact
  same iterations.
- **Lean defaults, no extra thinning knobs initially:** ship with `thin` only,
  recording light traces and per-window blocks in both `"burn_in"` and
  `"sampling"`, and heavy tables (`allele_frequencies`, `ancestral_frequencies`,
  `clone_founders`, `latent_genotypes`) in `"sampling"` only. Derived per-draw
  quantities (`effective_coi`, `mean_coi`) are computed in the R sink using
  the existing R formulas rather than duplicated in C++. `clone_founders` uses
  one row per active clone with a `list<int32>` column rather than a long
  clone-by-locus table.

### 3. Bit-identical checkpoints via `state_io.h` + uncompressed RDS + window canonicalization

Resuming a stopped or completed run on the Window grid produces the **exact**
draws (`identical()` modulo wall-clock timings) of an uninterrupted run on the
same build and `window`, rather than merely matching the target distribution.
A hard kill rolls back to the last closed Window (which sits on the grid), so a
killed and resumed run equals the uninterrupted run; an extension equals the
longer uninterrupted run whenever the original `samples_per_chain` is a multiple
of `window`. A Window cut short off the grid by `max_runtime` or `SIGINT`
canonicalizes at that early boundary, so resuming produces a valid continuation
rather than bit-identical draws to an uninterrupted run. Exact resume on the
grid makes any omitted state field or cache bug fail loudly as an immediate diff
instead of hiding as a subtle statistical drift.

Four concrete mechanisms guarantee exactness:

1. **Primary state only, encoded via `src/state_io.h` + uncompressed `.rds`
   (`~0.3 MB`).** Rather than introducing a C++ CBOR library, serialize only
   primary sampler state (never derived caches and never recorded `*_store`
   draw histories) into an `Rcpp::List` via `state_io::Writer`/`Reader`
   (widening C++ `float` and 64-bit counters losslessly to R `double`,
   flattening nested vectors into flat leaf + size vectors) and write
   `checkpoint.rds` (plus a full copy `checkpoint-burn-in.rds` when burn-in
   ends) with `saveRDS(..., compress = FALSE)` + `fsync_path()` + atomic
   rename.
   - `src/checkpoint.cpp` classifies **every** member of `Chain`, `MCMC`, and
     `Sampler` as state, cache, constant, or scratch; X-macro lists drive both
     save and load; `state_io::Reader::finish()` throws on any unread field.
   - `clones_`, `families_`, and `clone_founders` are dumped raw (dead slots
     and slot order included) because free-slot reuse determines iteration and
     RNG order. Consequently, stores created by `export_parquet(fit)` have no
     checkpoints and **cannot be resumed**.
2. **Window-boundary canonicalization (`Chain::canonicalize()`).** Several
   cached quantities are path-dependent in low bits (`genotyping_llik_new`
   from the fast polynomial `update_p` path, `ecoi_state_`, `jb_state_`,
   `founder_terms_`, family predictives, `SiteField::precision_g`/`quad`,
   `OriginTables` rescaled `LogProduct`). Rebuilding caches only on resume
   drifts from an uninterrupted run. Therefore, call `Chain::canonicalize()` at
   every Window boundary in **both** the live store path and the resumed path
   (and when comparing in-memory vs store at a given `window`): rebuild every
   cache from primary state, clear history-dependent transmission memos, and
   reset `Sampler`'s carried state. Draws then depend on `(seed, window)`, so
   `window` is recorded in `manifest.json` and cannot be changed on resume.
   Each checkpoint also stores every tempered chain's `Chain::llik` and
   `Chain::prior` as `double` check values (never `float`-truncated
   `get_llik()`/`get_prior()`) verified immediately after the load rebuild.
3. **Stateless RNG distributions + classic-locale `std::ranlux24`.** `Sampler`
   holds `std::normal_distribution<float>` and `std::gamma_distribution<float>`
   members whose spare variates are cached inside `libstdc++`/`libc++`.
   Either reset distributions after every draw (preferred: eliminates
   distribution-buffer dependence on `window`) or reset via
   `Sampler::reset_carried_state()` inside `canonicalize()`. Serialize
   `std::ranlux24` with `std::locale::classic()`.
4. **Same-build scope.** Because `std::normal_distribution`,
   `std::gamma_distribution`, `generate_canonical`, and `#pragma omp simd`
   reductions vary across compilers and C++ standard libraries (`libc++` on
   macOS vs `libstdc++` on CoreHPC), checkpoints record `package_version`,
   `compiler`, and `stdlib`. `resume_mcmc()` refuses a cross-build or
   cross-version checkpoint by default.

### 4. Dual-mode R API with full backwards compatibility

- `run_mcmc(data, ...)` with `output_dir = NULL` retains its exact current
  in-memory `moire_fit` return value (over the same `MCMCDriver` with the
  accumulating C++ sink).
- `run_mcmc(data, ..., output_dir = "path/to/run", window = NULL)` streams
  windows to disk (`window` defaults to `ceiling(250 / thin) * thin`, or a
  user-supplied multiple of `thin`) and returns a lightweight `moire_store`
  handle.
- `open_moire_store(path)` opens an Analysis directory or single Run directory
  (including mid-run, reading only `_closed/` windows).
- `resume_mcmc(path, samples_per_chain = NULL, ...)` continues an interrupted
  run or extends a completed run (accepting only runtime-only overrides:
  `verbose`, `use_message`, `num_cores`, `max_runtime`).
- `export_parquet(fit, output_dir)` converts an existing in-memory `moire_fit`
  into the same `moire_store` layout (marked non-resumable; immediately useful
  for Paper 1 fits and external sharing).
- `fit_model()`, `check_fit()`, `summarize_fit()`, and all `summarize_*()`
  functions accept either `moire_fit` or `moire_store` via an internal
  draw-reader seam (`R/draws.R`), streaming `summarize_shared_clones()`
  (`R/clone_sharing.R`) window-by-window.
- **Deferred until needed:** `start_from_checkpoint()` (requires deciding
  whether Robbins–Monro step counts reset or carry over), `arrow` writer
  fallback, and separate `burnin_thin` / `heavy_thin` / `record_burnin_heavy`
  knobs.

### 5. Cluster execution and signal handling

R does not install a `SIGTERM` handler, and `parallel::mclapply()` parent
interrupt handling can terminate forked workers before they flush. For
multi-day Slurm runs writing a store:

- Prefer one process per chain (or a Slurm job array writing `chain-XX/`
  independently) over `mclapply()`.
- Configure Slurm with `#SBATCH --signal=INT@<seconds>` and launch with
  `exec Rscript` (or `srun`).
- `mcmc_step_window()` catches `Rcpp::internal::InterruptedException` at a
  sweep boundary, returns the partial Window with `interrupted = TRUE`, and
  the R sink commits that partial Window + checkpoint + `"interrupted"` event
  before exiting cleanly.

## Consequences

### Positive
- Multi-day cluster runs become crash-proof, inspectable mid-flight, and
  extendable without discarding burn-in.
- Checkpoints stay ~0.3 MB regardless of run length, while peak RAM during
  sampling is $O(\text{window})$ instead of $O(\text{samples})$.
- Burn-in traces (`phase = "burn_in"`) and per-window acceptance/swap blocks
  become standard diagnostics across every run.
- `moire` and `plasmotrack` share one on-disk convention across R, DuckDB,
  Arrow, Python, and `eppicenter-ui`.
- Zero new required C++ libraries or CRAN `Imports` dependencies.

### Trade-offs & risks
- **Checkpoint maintenance surface:** Adding a member to `Chain`, `MCMC`, or
  `Sampler` requires classifying it in `src/checkpoint.cpp` (and adding state
  fields to the X-macro list). Mitigated by `state_io::Reader::finish()`
  (catches unread fields) and mandatory Slice 2 probes (`checkpoint_trace_probe`,
  fresh-instance `sweep_state_probe(reload_every = ...)`, and fresh-instance
  `geweke_probe(reload_every = ...)`).
- **Window-dependent reproducibility:** Canonicalizing caches at window
  boundaries ties exact draws to `(seed, window)` (as in `feature/checkpointing`),
  so changing `window` changes the draw trajectory and is refused on resume.
- **Small-file pressure on Lustre:** Fast runs with a small fixed `window` can
  produce many small Parquet files per table. Mitigated by omitting 0-row
  window files, choosing a larger `window` for fast runs, and (if needed later)
  an optional time-based window floor or `compact_store()` utility.
- **Streaming summary RAM bound:** `summarize_shared_clones()` eliminates draw
  buffering, leaving peak RAM dominated by the $N \times N$ pair matrices
  (~53 MB each at $N = 2,585$), and `posterior_clones` requires two passes over
  windows.

## Considered alternatives

- **Link C++ `libarrow` in `src/` (like `plasmotrack`).** Rejected for CRAN
  portability and build-time complexity; R-side `nanoparquet` writes standard
  zstd Parquet files with zero external C++ dependencies.
- **Use `arrow` as a secondary writer.** Rejected because `nanoparquet 0.5.2`
  already covers every required schema type and `arrow`'s thread pools risk
  deadlocks after `mclapply()` forks.
- **Save recorded draw histories inside monolithic `.rds` checkpoints (as on
  `feature/checkpointing`).** Rejected because Namibia chain checkpoints grow
  to ~3.7 GB each, do not bound RAM, and produce no cross-language Parquet
  tables.
- **C++ CBOR encoder for checkpoints.** Rejected in favor of `state_io.h` +
  uncompressed `.rds`: zero new encoder code/dependencies, lossless `double`
  and integer round-trip, unread-field checking, and cross-language readers
  consume the Parquet tables rather than internal C++ sampler state.
- **SQLite or DuckDB single-file database.** Rejected because concurrent
  multi-chain writes contend on locks and WAL files are fragile on CoreHPC
  NFS/Lustre scratch filesystems.

## Implementation plan and gates (post–Paper 1 / v4.0)

Build in five independently verifiable slices, putting the risky C++
determinism and state-serialization work ahead of the filesystem layer:

0. **Slice 0 — Prep refactor (pure R):**
   - Introduce the draw-accessor seam (`R/draws.R`) over in-memory `moire_fit`.
   - Move `R/fit_summary.R:343` (`args$max_coi`) and `R/clone_sharing.R:353`
     (`args$parent_mismatch_rate`) to read resolved values from `sampler_args`
     per `design/fit-object.md`.
   - *Gate:* existing `make test` passes unchanged.

1. **Slice 1 — Store schema, `export_parquet()`, and `open_moire_store()`:**
   - Implement `structure/` (including `observations.parquet` and
     `depth.parquet`), all Trace/Block Parquet schemas via `nanoparquet`,
     `analysis.rds`/`analysis.json`, `manifest.json`, `_closed/window-NNNNNN`,
     `relabel/` persistence for unlabelled `K > 1`, and `open_moire_store()`.
   - Add store terms (`Analysis`, `Run`, `Window`, `Trace`, `Block`, `Sweep`)
     to `GLOSSARY.md` and `fsync_path()` Rcpp helper.
   - *Gate:* every `summarize_*()`, `check_fit()`, and `relabel_populations()`
     call on `export_parquet(fit)` matches the in-memory `fit` to `1e-12`
     (exact MAP pivot parity via stored `posterior`) across all model
     configurations (`K = 1`, F-model, `site_field`, binary/counts,
     `clone_families`, `co_transmission`, `outcross`, `parent_sides`,
     `pt_chains > 1`). Cross-check Parquet files with `duckdb` and `arrow`
     when installed.

2. **Slice 2 — Determinism groundwork, `MCMCDriver`, and in-memory checkpoints:**
   - Make `MCMC::finalize()` `const`; make RNG draws stateless (or reset
     carried distribution state in `Chain::canonicalize()`); serialize
     `std::ranlux24` under `std::locale::classic()`; compute `input_sha256`
     in C++ from canonical `GenotypingData` bytes.
   - Implement `MCMCDriver` (`XPtr`) with both C++ sinks (accumulating sink +
     window-buffer sink), `Chain::canonicalize()`, and `src/state_io.h` +
     `src/checkpoint.cpp` covering every member of `Chain`, `MCMC`, and
     `Sampler`.
   - *Gates (no Parquet involved):*
     1. In-memory `run_mcmc()` without canonicalization is bit-identical to
        the pre-refactor build across seeds and model configurations.
     2. `checkpoint_trace_probe`: live chain with window canonicalization vs.
        chain rebuilt afresh from checkpoint at each window produces identical
        state at every sweep across all active model configurations (clone
        formation, burn-in, sampling, PT swaps, `LabelSchedule`, `SiteField`,
        `WithinHostEvenness`, `co_transmission`, `parent_sides`, `outcross`).
     3. Fresh-instance `sweep_state_probe(reload_every = 3)` passes with zero
        cache error across all probe configurations.
     4. Fresh-instance `geweke_probe(reload_every = 5)` passes (no $|z| > 3$,
        matching the no-reload arm).

3. **Slice 3 — `nanoparquet` store sink, `output_dir`, `resume_mcmc()`, crash recovery:**
   - Wire `run_mcmc(output_dir = ...)` and `resume_mcmc()` to the window-buffer
     sink, atomic `fsync_path()` commits, `_closed/window-NNNNNN` row-count
     manifests, `checkpoint.rds` / `checkpoint-burn-in.rds`, and startup
     cleanup (removing uncommitted markers *before* table files).
   - *Gates:*
     1. In-memory vs. store fit parity for the same `(seed, window)`.
     2. Exact resume & extension: `run_mcmc(burnin = 200, samples = 200,
        output_dir = ...)` is `identical()` (modulo wall-clock fields) to a
        `kill -9` stopped run (mid-burn-in, at burn-in boundary, mid-sampling)
        resumed in a new R process, and to `samples = 100` extended to `200`
        when `window` divides `100` (on the Window grid).
     3. Crash-recovery tests: corrupted `.in-flight` files, uncommitted window
        without `_closed/` marker, marker with missing table file on simulated
        stale filesystem, refusal on mismatched `window`/options/build.

4. **Slice 4 — Streaming `summarize_shared_clones()` and Slurm `SIGINT` flush:**
   - Stream pairwise shared-descent / co-carriage accumulation window-by-window
     in `R/clone_sharing.R` (noting two passes for `posterior_clones`).
   - Catch `InterruptedException` at sweep boundaries in `mcmc_step_window()`
     to flush partial windows + checkpoint cleanly on Slurm `#SBATCH
     --signal=INT@<secs>`.
   - *Gate:* Namibia-scale (`N = 2,585`) memory benchmark confirming peak RAM
     is bounded by the $O(N^2)$ pair matrices (~53 MB each) rather than draw
     count, with `1e-12` parity against Slice 1, plus `SIGINT` partial-window
     commit test.
