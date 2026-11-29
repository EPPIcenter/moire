---
status: proposed
date: 2026-11-29
---

# Windowed Parquet run store, checkpoint/resume, and chunked `RunDriver`

Establishes the post–Paper 1 (v4.0) sampling and storage architecture for
`moire`, aligning on-disk output, crash recovery, and diagnostics with the
`plasmotrack` run store (`plasmotrack/doc/store-layout.md`) while remaining
CRAN-compatible as an Rcpp package. Complements `design/fit-object.md` and
builds on the Tier 1/2 state-machine refactors (`SweepPhase`, `SwapMode`,
`LabelSchedule::Stage`, `CloneMeta`/`FamilyMeta`, four-stage
`resolve_mcmc_args()`).

Full table schemas, commit semantics, and checkpoint layout are specified in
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
   cohorts. Every `summarize_*()` or `check_fit()` call must hold the entire
   fit in memory, even when reading only per-sample `effective_coi` or scalar
   diagnostics.
3. **Opaque burn-in and live progress.** Burn-in states are discarded except
   for unthinned log-likelihood/prior traces; diagnosing burn-in COI or
   clone-formation drift requires custom scripts (`check_burnin_coi.R`), and
   chains cannot be inspected while running.
4. **Fragmented lab tooling.** `plasmotrack` already uses an atomic,
   windowed, zstd-compressed Parquet store with `_closed/window-NNNNNN` commit
   markers, `manifest.json`, `structure/` lookup tables, and checkpoints.
   Aligning `moire` on the same store contract lets one shared diagnostic,
   DuckDB/Arrow, Python, and UI stack (`eppicenter-ui`) inspect both tools.

## Decision

### 1. Windowed `RunDriver` in C++, Parquet sink in R (no C++ `libarrow`)

Unlike `plasmotrack` (a standalone CMake/Conan C++20 binary linking Apache
Arrow directly), `moire` is a CRAN Rcpp package. Linking `libarrow` in
`src/Makevars` would break installation across platforms and violate CRAN
portability expectations.

Instead, separate stepping from persistence across the R/C++ boundary:

- **Persistent C++ driver (`MCMCDriver` behind `Rcpp::XPtr`).** Construct the
  `MCMC` ensemble once (`mcmc_create(args)` or `mcmc_from_checkpoint(...)`)
  and step it **one Window at a time** (`mcmc_step_window(driver, n_sweeps)`),
  returning only that window's compact columnar buffers (R vectors / data
  frames) and an optional serialized checkpoint blob.
- **R-side `ParquetStoreSink`.** After each window returns, R writes the
  window's Parquet files under hidden temporary names (`.in-flight.parquet`),
  renames them into place, writes `_closed/window-NNNNNN` last, and atomically
  replaces `checkpoint.bin` (plus `checkpoint-burn-in.bin` when burn-in ends).
- **Optional Parquet writers in `Suggests`.** Support `nanoparquet` (preferred
  default: tiny, zero external C dependencies, CRAN-friendly, zstd support)
  with `arrow` as an automatic fallback/reader for multi-file dataset queries.
  Neither is a hard `Imports` dependency: in-memory `run_mcmc()` works with
  zero Parquet packages installed.

### 2. Align on `plasmotrack`'s store contract, extended for multi-chain `Analysis`

Each independent MCMC chain writes one **Run** store matching `plasmotrack`'s
conventions (`manifest.json`, `structure/`, `<table>/window-NNNNNN.parquet`,
`_closed/window-NNNNNN`, `phase` column `"burn_in"` or `"sampling"`,
`iteration` and `window` columns, atomic commit rule: **a window exists only
if `_closed/window-NNNNNN` exists**).

Because `moire` routinely runs `num_chains > 1` independent chains in parallel
(via `parallel::mclapply()` or Slurm array jobs), a multi-chain `run_mcmc()`
call writes an **Analysis** directory containing one Run subdirectory per
chain (`chain-01/`, `chain-02/`, …) plus a top-level `analysis.json` tying
them together (input hash, resolved `model` and `sampler_args`, chain seeds,
and `pivot` once relabelled). Each worker process writes exclusively to its
own `chain-XX/` directory with zero cross-process lock contention.

### 3. Normalize `moire`'s variable-length clone/group state into sparse tables

Rather than encoding ragged nested lists into Parquet list columns, store
per-step active clones, groups, and carriers as normalized sparse tables
(`sample_clones`, `clones`, `families`, optional `clone_founders`) alongside
fixed-schema trace tables (`run_scalars`, `samples`, `populations`,
`allele_frequencies`, `ancestral_frequencies`, `chains`) and per-window
diagnostic blocks (`acceptance`, `swaps`, `events`). Exact column schemas are
defined in [`design/specs/store-layout.md`](../specs/store-layout.md).

Recording defaults stay lean:

- `run_scalars`, `samples`, `populations`, `sample_clones`, `clones`,
  `families`, `acceptance`, `swaps`, `events`, and `chains` (if `pt_chains > 1`)
  write on every recorded sweep (including burn-in, tagged `phase = "burn_in"`).
- Heavy tables (`allele_frequencies`, `ancestral_frequencies`,
  `clone_founders`, `latent_genotypes`) support independent thinning or
  sampling-phase-only recording (`record_burnin_heavy = FALSE` by default) so
  burn-in diagnostics stay cheap on large cohorts.

### 4. Exact, self-verifying checkpoints (`resume_mcmc()` & `start_from_checkpoint()`)

A checkpoint captures only canonical sampler state—never derived caches:

- Run identity (`run_id`, `input_sha256`, `engine_version`, `format_version`),
- Run position (`iteration`, `SweepPhase`, `last_closed_window`,
  `burn_in_remaining`, `sampling_remaining`),
- Top-level swap RNG (`std::ranlux24` serialized via its standard C++ stream
  format), parallel-tempering ladder (`temp_gradient`, `swap_indices`,
  `SwapMode`, pending barrier accumulators),
- Per-replica `Chain` state (every sampled latent variable, `clones_`,
  `families_`, `clone_founders`, `SiteField` `u`/`F0`/`length`/`nugget`,
  per-sample/per-locus variables, `ProposalVariance`s, `LabelSchedule`, and
  the replica's `std::ranlux24` state).

On load, derived likelihood caches (`llik`, `prior`, `data_llik`, precision
products, predictive caches) are rebuilt from state and immediately verified
by `ChainProbe::state_error()` (in debug/test builds and on resume startup).
Because `std::ranlux24` stream serialization is exact, resuming a run with the
same recipe is **bitwise identical** to an uninterrupted run (stronger than
`plasmotrack`'s statistically valid resume).

### 5. Dual-mode R API with full backwards compatibility

- `run_mcmc(data, ...)` without `output_dir` retains its exact current
  in-memory `moire_fit` return value (implemented over the same `MCMCDriver`
  so there is only one sampling loop).
- `run_mcmc(data, ..., output_dir = "path/to/run", window = 250L)` streams
  windows to disk and returns a lightweight `moire_store` handle.
- `open_moire_store(path)` opens an existing store (even while a run is still
  in progress, reading only `_closed/` windows).
- `resume_mcmc(path, samples_per_chain = NULL, ...)` continues or extends a
  stopped/completed run from its latest checkpoint.
- `start_from_checkpoint(checkpoint_path, output_dir, ...)` starts a fresh
  Run from an existing `checkpoint.bin` or `checkpoint-burn-in.bin`.
- `export_parquet(fit, output_dir)` converts an existing in-memory `moire_fit`
  into the exact same `moire_store` layout (useful immediately for Paper 1
  fits and external sharing without re-running MCMC).
- `fit_model()`, `check_fit()`, `summarize_fit()`, and all `summarize_*()`
  functions accept either `moire_fit` or `moire_store` via a small draw-reader
  seam (`R/draws.R`), streaming `summarize_shared_clones()` window-by-window
  so pair matrices never require loading all draws into RAM.

## Consequences

### Positive
- Multi-day cluster runs become crash-proof, inspectable mid-flight, and
  extendable without discarding burn-in.
- Peak RAM becomes $O(\text{window size})$ instead of $O(\text{samples})$,
  making `record_latent_genotypes = TRUE` and 150-locus national cohorts
  practical.
- Burn-in traces (`phase = "burn_in"`) and per-window acceptance/swap blocks
  become standard diagnostics across every run.
- `moire` and `plasmotrack` share one on-disk convention across R, Python,
  DuckDB, and `eppicenter-ui`.
- Zero new required C++ or CRAN `Imports` dependencies.

### Trade-offs & risks
- **Checkpoint maintenance surface:** Adding a new sampled variable to `Chain`
  requires adding it to checkpoint serialization/deserialization and bumping
  `format_version`. Mitigated by a mandatory bit-identity test in `make test`
  that fails immediately if any state field or RNG stream is omitted.
- **Window boundary overhead:** Crossing R/C++ once per window (e.g., every
  250 sweeps) adds negligible overhead (< 0.1% of a multi-minute window) and
  keeps `Rcpp::checkUserInterrupt()` / `SIGINT` handling clean so Slurm
  `SIGTERM` can close the current window gracefully before exit.
- **Summary refactor scope:** `summarize_shared_clones()` and
  `relabel_populations()` currently index nested chain lists directly; routing
  them through a window-streaming reader is the largest R-side change.

## Considered alternatives

- **Link C++ `libarrow` in `src/` (like `plasmotrack`).** Rejected for CRAN
  portability and build-time complexity; R-side `nanoparquet`/`arrow` writes
  identical zstd Parquet files with zero C++ dependencies.
- **SQLite or DuckDB single-file database.** Rejected because concurrent
  multi-chain writes contend on file locks, crashes can leave WAL files in
  inconsistent states on NFS/Lustre scratch filesystems (CoreHPC), and
  windowed Parquet files with atomic rename + `_closed/` markers are
  POSIX-safe on shared cluster filesystems.
- **Save `.rds` chunks only.** Rejected because `.rds` is R-only, lacks
  columnar predicate pushdown, and diverges from `plasmotrack`'s store layout.

## Implementation plan and gates (post–Paper 1 / v4.0)

Build in four independently verifiable slices:

1. **Slice 1 — `export_parquet(fit, output_dir)` + `open_moire_store()` +
   read-path seam:** Implement the Parquet schema and `moire_store` reader in
   R first, plus `export_parquet()` for existing `moire_fit` objects.
   *Gate:* every `summarize_*()` and `check_fit()` call on
   `export_parquet(fit)` matches the in-memory `fit` to `1e-12` across all
   model configurations (`K = 1`, F-model, `site_field`, binary/counts,
   `clone_families`, `co_transmission`, `outcross`, `pt_chains > 1`).
2. **Slice 2 — `MCMCDriver` (`XPtr`) windowed stepping:** Refactor `MCMC` into
   `create` / `step_window` / `finalize`, keeping `run_mcmc()` without
   `output_dir` bit-identical to the pre-refactor build across seeds.
   *Gate:* bit-identity tests across all model configurations + full
   `sweep_state_probe` suite.
3. **Slice 3 — Exact C++ checkpoint serialization + `resume_mcmc()`:**
   Implement versioned binary/CBOR checkpoint read/write for `MCMC` + `Chain`
   + `std::ranlux24` + adaptation state, with `ChainProbe::state_error()` on
   restore.
   *Gate:* **bit-identity resume gate** — `run_mcmc(burnin = 200, samples = 200)`
   produces identical draws, log-likelihoods, and final state to
   `run_mcmc(burnin = 200, samples = 100)` + `resume_mcmc(samples = 200)`
   (and across a mid-burn-in pause, including clone formation, `LabelSchedule`,
   and `adapt_temp`), plus a crash-recovery test deleting an uncommitted window
   without a `_closed/` marker.
4. **Slice 4 — Streaming `summarize_shared_clones()` & Slurm signal hook:**
   Stream pairwise shared-descent / co-carriage accumulation window-by-window
   in C++/R and add graceful `SIGINT`/`SIGTERM` window flush for cluster jobs.
   *Gate:* memory benchmark at `N = 2,585` (Namibia) confirming flat RAM across
   windows and exact parity with Slice 1.
