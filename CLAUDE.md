# MOIRE

An R package (`R/`) over a C++ MCMC sampler (`src/`, via Rcpp). `run_mcmc()`
in `R/mcmc.R` resolves its options (`R/options.R`) and calls `src/main.cpp`,
which builds `Parameters`, runs the sweep in `src/mcmc.cpp` over `Chain`
(`src/chain.cpp`, indexed at its top), and returns the fit list.

## Docs

- `GLOSSARY.md`: the glossary. Use its terms.
- `design/fit-object.md`: what `run_mcmc()` returns, field by field, and
  which glossary term each field holds.
- `design/status.md`: which model features are shipped, opt-in, exploratory
  or parked.
- `design/adr/README.md`: the ADRs, indexed by the code each governs. Open the
  ones for the area you're changing.
- `design/lessons.md`: verification practice and numerical gotchas. Read it
  before changing a sampler move.
- `design/specs/store-layout.md`: on-disk Parquet run store layout, schemas,
  atomic commit protocol, summary cache, and checkpoint field inventory
  (ADR-0020, ADR-0021).
- `design/history/`: the superseded build log, kept for detail.
- `design/agents/`: issue tracker, triage labels and domain-doc conventions
  for skills that look in `docs/agents/` (`docs/` is pkgdown output).
- `CODING_STANDARDS.md`: what review checks.

## Working

- `make test-file F=populations` runs `tests/testthat/test-populations.R`;
  `make test` runs the suite over 8 processes (`TESTTHAT_CPUS`), about
  2 minutes; one after another the files take about 12. Keep each file
  under about 100 seconds so that none bounds the run (split it, as
  `test-clone-slot-conditional*.R` is). After changing a sampler
  move, its gate is the state probe in `make test` (`test-move-state.R`,
  `sweep_state_probe`) and the feature's Geweke check under `data-raw/`.
  After changing sampler state, checkpoints, or the run store, run the store
  and checkpoint test files (`test-checkpoint-trace`, `test-checkpoint-reload`,
  `test-driver`, `test-driver-checkpoint`, `test-window-buffer`, and
  `test-store-*`: `format`, `export`, `populations`, `clones`, `run`,
  `resume`, `recovery`, `stream`, `interrupt`, `midrun`, `kin-stream`,
  `check-stream`, `runs`, `blocks`, `burnin`, `sql`, `sql-freqs`,
  `sql-populations`, `summaries`), plus the longer checks under
  `data-raw/checkpoint_checks/geweke_reload.R` and
  `data-raw/store_checks/` (`exact_resume.R`, `stream_memory.R`,
  `summaries_duckdb.R`, and the Slurm template `slurm_store_example.sh`).
  The old slow recovery tests are in `data-raw/slow_checks/` (`run.R`):
  run the ones covering code you change, not on every change.
  `src/Makevars` rebuilds every object when a header changes.
- Real-data fits run for minutes to hours: start them in the background
  with `verbose = TRUE` and read the progress before deciding a run is stuck.
- Keep reusable validation scripts (calibration, comparisons against
  master, profiling) under `data-raw/`, as in `data-raw/co_transmission_checks/`.
- Push only when asked.
