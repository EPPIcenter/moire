# MOIRE Run Store Layout (Spec for ADR-0020 and ADR-0021)

This specification defines the on-disk directory layout, Parquet table schemas,
atomic commit protocol, and checkpoint format for `moire` runs written with
`output_dir` (or exported via `export_parquet()`). It intentionally mirrors
`plasmotrack/doc/store-layout.md` so shared R, DuckDB, Arrow, Python, and UI
tools can inspect both engines under one set of rules.

Terms follow `GLOSSARY.md`: **relatedness** ($r_i$) is within-sample, **shared
descent** ($\phi_{ij}$) is between-sample, **related group** is a family of
clones, **origin** is a related group's site, and **tempered chain** is one
temperature rung inside a parallel-tempered ensemble (avoid *replica*).

---

## 1. Terms

- **Sweep**: one full MCMC pass updating all active model parameters (equivalent
  to `plasmotrack`'s *Sampling iteration*).
- **Phase**: `"burn_in"` or `"sampling"`. Only `"sampling"` rows are posterior
  draws. (Within `"burn_in"`, clone formation vs. full burn-in is tracked by
  `MCMC::SweepPhase` and recorded via the `clone_formation_ended` event.)
- **Trace**: a Parquet table with one row (or one row per sample, locus, clone,
  etc.) per recorded sweep.
- **Block**: a Parquet table with one row per Window, accumulating counts over
  every sweep of that Window (unthinned).
- **Window**: a contiguous range of sweeps committed to disk atomically. A hard
  kill loses at most the single Window in flight.
- **Cold chain (temperature slot 0)**: the tempered chain at inverse
  temperature $\beta = 1$ (corresponds to `plasmotrack`'s *Hot chain*). Every
  Trace except `chains` records temperature slot 0.
- **Run**: one independent MCMC chain (which may internally hold multiple
  parallel-tempered chains) writing to one self-contained Run store directory.
- **Analysis**: a collection of `num_chains` independent Runs sharing one
  dataset and model recipe, stored as sibling `chain-01/`, `chain-02/`, …
  directories under an Analysis root with top-level `analysis.rds` and
  `analysis.json`.

---

## 2. Directory Trees

### Multi-chain Analysis container (default for `run_mcmc(output_dir = ...)`)

```
<analysis>/
├── analysis.rds                      Exact R source of truth (resolved model, sampler_args, seeds, chain paths)
├── analysis.json                     Human- and cross-language view of Analysis metadata
├── relabel/                          Optional persisted ECR relabelling (unlabelled K > 1 only)
│   ├── relabel.json                  { "pivot": [...], "through_window": { "chain-01": 12, ... } }
│   └── permutations.parquet          (chain, iteration, old_pop, new_pop)
├── summaries/                        Optional persisted summary cache (write_summaries())
│   ├── summaries.json                Cache manifest (parameters, through_window, table inventory)
│   ├── fit_samples.<token>.parquet
│   ├── fit_parameters.<token>.parquet
│   ├── shared_clones_*.<token>.parquet  (clone_sharing; one file per table)
│   ├── runs.<token>.parquet
│   ├── acceptance.<token>.parquet
│   └── swaps.<token>.parquet         (pt_chains > 1)
├── chain-01/                         Self-contained Run store for independent chain 1
├── chain-02/                         Self-contained Run store for independent chain 2
└── ...
```

### Single-chain Run store (`<run>/`, e.g., `<analysis>/chain-01/`)

Every Run directory is self-contained (including its own small `structure/`
tables) so `plasmotrack`-compatible tools and `open_moire_store()` can open
either a whole `<analysis>/` or any individual `<analysis>/chain-01/` directly.

```
<run>/
├── manifest.json                     Run manifest, written once at Run start
├── structure/                        Static lookup & input tables (written once at Run start)
│   ├── samples.parquet               Sample metadata, sites, naive COI
│   ├── loci.parquet                  Locus and allele index order
│   ├── observations.parquet          Observed allele presence and read counts
│   ├── depth.parquet                 Per-sample, per-locus read depth (when reads present)
│   ├── sites.parquet                 Site labels and coordinates (when fixed_labels / site_field)
│   └── samplers.parquet              Sampler id -> (type, target) lookup
├── run_scalars/window-NNNNNN.parquet
├── samples/window-NNNNNN.parquet
├── populations/window-NNNNNN.parquet            (when any of weight, drift, lam_coi, or co_transmission_fraction is active)
├── population_membership/window-NNNNNN.parquet  (unlabelled K > 1 only)
├── allele_frequencies/window-NNNNNN.parquet     (sampling only)
├── ancestral_frequencies/window-NNNNNN.parquet  (sampling only; sample_ancestral or site_field)
├── sample_clones/window-NNNNNN.parquet          (clone_sharing)
├── clones/window-NNNNNN.parquet                 (clone_sharing)
├── families/window-NNNNNN.parquet               (clone_families)
├── clone_founders/window-NNNNNN.parquet         (sampling only; clone_sharing)
├── latent_genotypes/window-NNNNNN.parquet       (sampling only; record_latent_genotypes = TRUE)
├── chains/window-NNNNNN.parquet                 (pt_chains > 1)
├── acceptance/window-NNNNNN.parquet             (Block, per Window)
├── swaps/window-NNNNNN.parquet                  (Block, per Window, pt_chains > 1)
├── events/window-NNNNNN.parquet                 (Run events)
├── _closed/window-NNNNNN                        JSON commit marker (lists written tables + row counts)
├── checkpoint.rds                               Latest exact state-only checkpoint (~0.3 MB)
└── checkpoint-burn-in.rds                       Full copy of checkpoint at burn-in end
```

Rules matching `plasmotrack` (with documented `moire` extensions):

- `NNNNNN` is zero-padded to at least 6 digits (`000000`, `000001`, …); sort by
  integer `window`, not lexicographically.
- **Zero-row omission rule:** A table with zero rows in a Window writes **no**
  Parquet file for that Window (and records `0` or omits its entry in
  `_closed/window-NNNNNN`). A table with zero rows in the whole Run creates no
  directory. This avoids empty files on Lustre/NFS and avoids a `nanoparquet
  0.5.2` writer error on 0-row `LIST` columns.
- **Parquet writer & encoding:** All Parquet files are written exclusively with
  `nanoparquet` using **zstd compression (level 3)** (`PLAIN` + `RLE`
  encodings; never `DELTA_BINARY_PACKED`, which avoids the `nanoparquet 0.5.2`
  reader bug on `DELTA_BINARY_PACKED` `INT64`). C++ `float`-origin columns are
  stored as Parquet `FLOAT` (exact, half the size); C++ `double`-origin columns
  as `DOUBLE`; `int8` columns use `list("INT", bit_width = 8L, is_signed = TRUE)`.
- Every Parquet file is written to a hidden temporary path
  (`.window-NNNNNN.in-flight.parquet`), `fsync`ed (via Rcpp `fsync_path()`),
  and atomically renamed into place so `arrow` / `pyarrow` / `duckdb` /
  `nanoparquet` ignore in-flight files automatically.
- `window` is stored as an explicit `int64` column in every row (not
  Hive-partitioned).

---

## 3. Atomic Commit Protocol and Reader Rule

**Reader rule:** *A Window exists if and only if `_closed/window-NNNNNN`
exists.* Readers must ignore any Parquet file whose window number has no marker
in `_closed/`, and must verify that every table listed with `row_count > 0` in
the marker exists on disk (guarding against stale directory caches on
NFS/Lustre where a reader could otherwise see the marker before the table file
and silently drop rows).

Commit order when Window `w` closes:

1. Write every non-empty table for Window `w` to `.window-NNNNNN.in-flight.parquet`,
   `fsync` the file, rename to `window-NNNNNN.parquet`, and `fsync` the table
   directory.
2. Write the JSON commit marker to `_closed/.window-NNNNNN.in-flight`, `fsync`
   the file, rename to `_closed/window-NNNNNN`, and `fsync` `_closed/`:
   ```json
   {
     "window": 1,
     "first_iteration": 251,
     "last_iteration": 500,
     "phase": "sampling",
     "recorded_rows": 50,
     "tables": {
       "run_scalars": 50,
       "samples": 25000,
       "sample_clones": 14210,
       "clones": 8412,
       "acceptance": 14,
       "events": 1
     }
   }
   ```
3. Write the new state-only checkpoint (`saveRDS(..., compress = FALSE)`) to
   `.checkpoint.in-flight.rds` and `fsync` the file. If this Window closed the
   burn-in phase, first write a full independent **copy** (never a hardlink or
   symlink) via temp + `fsync` + rename + parent `fsync` to
   `checkpoint-burn-in.rds`, then rename `.checkpoint.in-flight.rds` over
   `checkpoint.rds` and `fsync` the Run directory (so a crash between the two
   cannot leave a post-burn-in `checkpoint.rds` without
   `checkpoint-burn-in.rds`).

### Crash recovery on `resume_mcmc()`

Before stepping resumes from `checkpoint.rds` (whose `last_closed_window` is
`w_ckpt`):

1. Delete any `_closed/window-NNNNNN` markers with `window > w_ckpt` **first**
   (so no partial window ever appears closed during cleanup), then `fsync`
   `_closed/`.
2. Delete any `window-NNNNNN.parquet` files with `window > w_ckpt` across all
   table directories.
3. Delete any leftover `.in-flight*` temporary files across the Run directory.

---

## 4. Iterations, Thinning, and Windows

- C++ moves use a 0-based `step` counter (`0 .. burnin - 1` during burn-in,
  `0 .. samples_per_chain - 1` during sampling) for Robbins–Monro adaptation
  (`step < params.burnin`, `> 15`, `sqrt`) and `split_merge_due`.
- On disk, `iteration` is the 1-based global sweep index (`iteration = step + 1`
  in burn-in; `iteration = burnin + step + 1` in sampling):
  - Iteration `0` (`phase = "burn_in"`): optional initial state before sweep 1.
  - Burn-in: iterations `1 .. burnin` (`phase = "burn_in"`).
  - Sampling: iterations `burnin + 1 .. burnin + samples_per_chain`
    (`phase = "sampling"`).
- **Thinning grid (`moire` continuity):** `moire` records sweeps where the
  0-based phase step satisfies `step %% thin == 0` — i.e., sampling iterations
  `burnin + 1, burnin + 1 + thin, burnin + 1 + 2 * thin, ...` (and burn-in
  iterations `1, 1 + thin, ...`). *Note:* this intentionally preserves exact
  parity with in-memory `moire` fits and differs from `plasmotrack`'s
  `burnin + thin, burnin + 2 * thin, ...` grid. Every Trace recorded at an
  iteration shares the exact same `iteration` value so all tables join cleanly
  on `(iteration)` (or `(chain, iteration)` across an Analysis).
- Every Window belongs to exactly one Phase; burn-in completion, `max_runtime`,
  a handled `SIGINT`, or Run completion closes the in-flight Window early.
  Because `moire` steps one Window per C++ call, end-of-phase events
  (`burn_in_ended`, `run_ended`) are emitted directly into that closing Window's
  `events` table (no need for `plasmotrack`'s hold-window-open rule).
- **Window size:** Default `window = as.integer(ceiling(250 / thin) * thin)`
  sweeps. A user-supplied `window` must be a positive multiple of `thin`
  (otherwise `run_mcmc()` errors). Because `Chain::canonicalize()` runs at
  every Window boundary, `window` is fixed for the life of a Run and cannot be
  changed on `resume_mcmc()`.
- **Burn-in vs. sampling tables:** Light Traces (`run_scalars`, `samples`,
  `populations`, `population_membership`, `sample_clones`, `clones`,
  `families`, `chains`) and Blocks (`acceptance`, `swaps`, `events`) record in
  both `"burn_in"` and `"sampling"`. Heavy Traces (`allele_frequencies`,
  `ancestral_frequencies`, `clone_founders`, `latent_genotypes`) record in
  `"sampling"` only.

---

## 5. Static Structure Tables (`<run>/structure/`)

Written once at Run start. Not part of any Window.

| Table | Columns | Meaning |
|---|---|---|
| `samples.parquet` | `sample_idx` int32 (1-based), `sample_id` string, `site_idx` int32 (nullable), `site` string (nullable), `observed_coi` int32 | Sample ordering, fixed site assignment (when `population_labels` given), and naive COI |
| `loci.parquet` | `locus_idx` int32 (1-based), `locus` string, `allele_idx` int32 (1-based), `allele` string | Locus and allele ordering matching `data$loci` and `data$data` |
| `observations.parquet` | `sample_idx` int32, `locus_idx` int32, `allele_idx` int32, `present` int8 (`0`/`1`), `missing` boolean, `reads` double (present when count observation is active) | Canonical genotyping observations needed by `summarize_*()` and `resume_mcmc()` |
| `depth.parquet` | `sample_idx` int32, `locus_idx` int32, `depth` double | Per-sample, per-locus read depth (present when count observation is active; needed by `summarize_recovered_mass()`) |
| `sites.parquet` | `site_idx` int32 (1-based), `site` string, `x` double (nullable), `y` double (nullable) | Site names and coordinates (present when `fixed_labels` or `site_field`) |
| `samplers.parquet` | `sampler` string, `type` string, `target` string | Sampler identifiers used by `acceptance/` |

---

## 6. Trace and Block Table Schemas

All Trace tables begin with:

| Column | Type | Meaning |
|---|---|---|
| `iteration` | int64 | 1-based global sweep index (`0` = initial state) |
| `phase` | string | `"burn_in"` or `"sampling"` |
| `window` | int64 | Window number |

Optional columns whose controlling model feature is inactive are omitted from
the table schema (never filled with dummy zeros or `NA`s), keeping files small
and self-describing.

### Justified `moire` / `plasmotrack` schema conventions

- Aligned with `plasmotrack`: `likelihood` (not `llik`), `acceptance.proposed`
  (not `attempted`), `swaps.attempted`, `chains.temperature_slot` and
  `chains.tempered_chain` as `int64`, `manifest.json` core keys (`burn_in`,
  `samples`, `chains`, `thin`, `window`).
- Documented `moire`-specific choices: integer keys (`sample_idx`, `locus_idx`,
  `allele_idx`) instead of string IDs for file-size compactness at national
  scale; 1-based `allele_idx` (so bitstring character `k` in `latent_genotypes`
  is allele `k` in 1-based R / `k + 1` in 0-based indexing); `FLOAT` for C++
  `float`-origin columns; extra `swaps.barrier` and marker `recorded_rows` /
  `tables` fields; and the multi-chain `Analysis` wrapper.

### `run_scalars` (Trace, 1 row per recorded sweep)

| Column | Type | Present when |
|---|---|---|
| `likelihood` | float | always (temperature slot 0 untempered log-likelihood) |
| `prior` | float | always (temperature slot 0 log-prior) |
| `posterior` | float | always (exact C++ `float` `accepted_tempered_llik() + prior`, preserving exact MAP pivot parity for relabelling) |
| `lam_coi` | float | `!population_coi` (ZTP rate $\lambda$) |
| `mean_coi` | double | `!population_coi` (derived in R sink via `ztp_mean`) |
| `population_drift_mean` | float | `K > 1 && hierarchical_drift && !site_field` |
| `population_drift_concentration` | float | `K > 1 && hierarchical_drift && !site_field` |
| `site_field_variance` | double | `site_field` ($F_0$) |
| `site_field_length` | double | `site_field` ($\ell$, km) |
| `site_field_nugget` | double | `site_field` ($\nu$) |
| `clone_fill_rate` | float | `clone_sharing` ($\rho$) |
| `clone_concentration` | float | `clone_sharing` ($\gamma$) |
| `founder_mismatch_rate` | float | `clone_sharing` ($\eta$) |
| `family_joining_rate` | float | `clone_families` ($\xi$) |
| `group_drift` | float | `clone_families && group_parents == 0` ($F$) |
| `partial_member_rate` | double | `clone_families && descent_share` ($\varpi$) |
| `member_side_rate` | double | `clone_families && parent_sides` ($\zeta$) |
| `partial_side_rate` | double | `clone_families && parent_sides` ($\omega$) |
| `outsider_local_rate` | double | `clone_families && free_origin && descent_share` ($\psi$) |
| `evenness_log_mean` | float | `count_observation` ($\mu_\kappa$) |
| `evenness_log_sd` | float | `count_observation` ($\sigma_\kappa$) |
| `co_transmission_duplication` | float | `co_transmission` ($\psi_{\mathrm{ct}}$) |

### `samples` (Trace, `N` rows per recorded sweep)

| Column | Type | Present when |
|---|---|---|
| `sample_idx` | int32 | always (joins `structure/samples.parquet`) |
| `coi` | int32 | always ($m_i$, or inoculations $J_i$ under `co_transmission`) |
| `relatedness` | float | `allow_relatedness` or `co_transmission` ($r_i$) |
| `effective_coi` | double | always ($e_i$, derived in R sink via `sample_effective_coi()` for fast `check_fit()` / summaries) |
| `eps_pos` | float | always |
| `eps_neg` | float | always |
| `population` | int32 | `K > 1 && !fixed_labels` (1-based label $z_i$; static in `structure/samples` when `fixed_labels`) |
| `within_host_evenness` | float | `count_observation` ($\kappa_i$) |
| `co_transmitting` | int32 | `co_transmission` ($B_i$) |
| `data_llik` | float | optional (`record_data_llik = FALSE` by default) |

### `populations` (Trace, `K` rows per recorded sweep; present when any of `weight`, `drift`, `lam_coi`, or `co_transmission_fraction` is active, i.e. `(K > 1 && (!fixed_labels || !site_field)) || population_coi || co_transmission`)

| Column | Type | Present when |
|---|---|---|
| `population` | int32 | always (1-based) |
| `weight` | float | `K > 1 && !fixed_labels` ($\pi_k$) |
| `drift` | float | `K > 1 && !site_field` ($F_k$) |
| `lam_coi` | float | `population_coi` ($\lambda_k$) |
| `mean_coi` | double | `population_coi` (derived in R sink via `ztp_mean`) |
| `co_transmission_fraction` | float | `co_transmission` ($\omega_k$) |

### `population_membership` (Trace, `N * K` rows per recorded sweep; unlabelled `K > 1` only)

| Column | Type | Meaning |
|---|---|---|
| `sample_idx` | int32 | Sample index |
| `population` | int32 | Population index (1-based) |
| `prob` | float | Normalised label conditional on Gibbs sweeps, 0/1 indicator on MH sweeps |

### `allele_frequencies` & `ancestral_frequencies` (Trace, sampling only)

- **`allele_frequencies`**: `population` (int32), `locus_idx` (int32),
  `allele_idx` (int32), `frequency` (float).
- **`ancestral_frequencies`** (when `sample_ancestral` or `site_field`):
  `locus_idx` (int32), `allele_idx` (int32), `frequency` (float).

### `sample_clones`, `clones`, `families`, and `clone_founders` (Trace, sparse; `clone_sharing`)

Clone and family IDs are compacted 1-based integers within each sweep (as in
`design/fit-object.md`). During clone formation (`families_held_ = TRUE`),
`clones.family_id` is null; the reader renumbers family-less clones after real
families identically to `fit_object` when serving legacy clone-family APIs.

- **`sample_clones`** (one row per filled clone slot):
  `sample_idx` (int32), `clone_id` (int32).
- **`clones`** (one row per active clone):
  `clone_id` (int32), `family_id` (int32, if `clone_families`, nullable during
  clone formation), `origin` (int32, if `free_origin`), `outsider_origin`
  (int32, if `free_origin`), `descent_share` (double, if `descent_share`),
  `is_partial` (bool, if `descent_share`), `side` (int8: `0 = *`, `1`, `2`, if
  `parent_sides`), `outcross_id` (int32, `0` if none, if `outcross`).
- **`families`** (one row per active related group; `clone_families`):
  `family_id` (int32), `origin` (int32, if `free_origin`), `parent_likeness`
  (double, if `group_parents == 2`).
- **`clone_founders`** (sampling only; **one row per active clone**, compact):
  `clone_id` (int32), `founders` (`list<int32>`, length `num_loci`, 1-based
  allele indices in `structure/loci.parquet` order). Storing one list row per
  clone instead of one row per clone × locus shrinks 150-locus runs by ~150× in
  row count.

### `latent_genotypes` (Trace, sampling only, opt-in `record_latent_genotypes = TRUE`)

Matches `plasmotrack` bitstring encoding:
`sample_idx` (int32), `locus_idx` (int32), `alleles` (string bitstring of
length `A_l`, `'1'` = present, `'0'` = absent; 1-based `allele_idx` `a` is
character position `a`).

### `chains` (Trace, `pt_chains` rows per recorded sweep; `pt_chains > 1` only)

Matches `plasmotrack/doc/store-layout.md`:
`temperature_slot` (int64, `0` = cold chain), `tempered_chain` (int64,
0-based chain index occupying that slot), `temperature` (double), `prior`
(float), `likelihood` (float, untempered).

### `acceptance` & `swaps` (Blocks, per Window)

- **`acceptance`**: `window` (int64), `phase` (string), `tempered_chain`
  (int64, 0-based construction order `0 .. pt_chains - 1`), `sampler` (string,
  matching `structure/samplers.parquet`), `accepted` (int64), `proposed`
  (int64, nullable for moves that track acceptances without separate proposal
  counts). Each row holds the change in that tempered chain's cumulative
  counters over the Window, aggregated across samples/loci/alleles (per-sample
  acceptance detail is not stored per Window). For `export_parquet(fit)`
  stores, `acceptance` holds one cumulative summary row per sampler and
  tempered chain across the exported phase.
- **`swaps`** (`pt_chains > 1`): `window` (int64), `phase` (string),
  `temperature_pair` (int64, `k` = slots `k` and `k + 1`), `accepted` (int64),
  `attempted` (int64), `barrier` (double, mean rejection probability in the
  Window during `AdaptBurnin`, `null` in `PreAdapt` and `Sampling`).

### `events` (Run events)

Columns: `iteration` (int64), `phase` (string), `window` (int64), `wall_time`
(string ISO-8601 UTC), `type` (string), `payload` (string JSON).

| `type` | Payload keys |
|---|---|
| `run_started` | `seed`, `burn_in`, `samples`, `thin`, `window`, `pt_chains` |
| `run_resumed` | `from_window`, `from_iteration`, `target_samples`, `resumes` |
| `clone_formation_ended` | `num_clones`, `filled_slots` |
| `temperatures_adapted` | `temperatures` (array), `barriers` (array) |
| `label_schedule_frozen` | `use_mh`, `gibbs_interval`, `velocity_gibbs`, `velocity_mixed` |
| `burn_in_ended` | `temperatures`, `label_schedule` (`gibbs_interval`, `use_mh`, velocities), `sampling_variances` (final adapted proposal variances) |
| `window_closed` | `first_iteration`, `last_iteration`, `recorded_rows`, `seconds` |
| `non_finite_value` | `sample_idx`, `locus_idx`, `prior_counts` |
| `interrupted` | `signal`, `completed_sweeps` |
| `initialization_failed` | `diagnostics` (structured `InitializationDiagnostics`) |
| `run_ended` | `status` (`"completed"`, `"max_runtime"`, `"interrupted"`, `"initialization_failed"`), `max_runtime_reached` (bool), `seconds` |

An initialization-failure Run writes `manifest.json`, `structure/`, a single
Window `0` containing `events` (`run_started`, `initialization_failed`,
`run_ended`) + `_closed/window-000000`, and no `checkpoint.rds`.

---

## 7. Manifests, Relabelling, Summary Cache, and Checkpoints

### `analysis.rds` & `analysis.json` (Analysis root)

- **`analysis.rds`** is the exact R source of truth written at Analysis start:
  `format_version` (`1L`), `analysis_id`, `engine_version`, `git_commit`,
  `input_sha256`, `model` (from `resolved_fit_model()`, with post-burn-in
  `label_gibbs_interval` derived from each chain's `burn_in_ended` event when
  reading), `sampler_args` (exact R list including `Inf`, matrices, `NULL`),
  `seed`, `chain_seeds`, `chains`, and `resumable` (`TRUE` for `run_mcmc()`,
  `FALSE` for `export_parquet()`).
- **`analysis.json`** mirrors the JSON-representable subset for Python / UI /
  CLI inspection (`Inf` serialized as `"Inf"`, non-JSON matrices omitted).
- **`input_sha256`** is computed in C++ directly over the canonical bytes of
  `GenotypingData` (dimensions, observations, read counts, missingness mask,
  site coordinates) so it is independent of R version and `serialize()`.

### `relabel/` (Analysis root, unlabelled `K > 1` only)

`relabel_populations()` persists its ECR alignment under `<analysis>/relabel/`:
- `permutations.parquet`: `chain` (int32), `iteration` (int64), `old_pop`
  (int32), `new_pop` (int32).
- `relabel.json`: `pivot` (array of length `N`), `through_window` (map from
  chain label to last closed window included). Readers apply the permutation by
  join and warn/recompute if new windows have closed past `through_window`.

### `summaries/` (Analysis root; summary cache)

`write_summaries()` persists an explicit **Summary cache** under
`<analysis>/summaries/` for multi-chain or single-chain Analysis directories
(single-Run handles never write to disk).

**Tables included:**
- `fit_samples`, `fit_parameters` (from `summarize_fit()`).
- `shared_clones_<name>` for each data frame returned by
  `summarize_shared_clones()` when `clone_sharing` is active
  (`shared_clones_pairs`, `shared_clones_steps`, `shared_clones_clones`,
  `shared_clones_carriers`, `shared_clones_founders`, and when
  `clone_families` is active, `shared_clones_families`,
  `shared_clones_groups`, `shared_clones_group_carriers`).
- `runs` (from `summarize_runs()`).
- `acceptance` (from `summarize_acceptance(phase = "all", by_chain = TRUE, per_window = FALSE)`).
- `swaps` (from `summarize_swaps(phase = "all", by_chain = TRUE, per_window = FALSE)`, present when `pt_chains > 1`).

**File naming and generation token:** Each non-empty table is written to
`<table_name>.<token>.parquet` with `nanoparquet` (zstd level 3, `PLAIN` +
`RLE`, never `DELTA_BINARY_PACKED`). `<token>` has the format
`<YYYYMMDDTHHMMSSZ>-<pid>-<seq>`, combining the UTC timestamp, process ID, and
a process-local monotonic integer counter so same-second writes never collide
and `.Random.seed` is never mutated.

**Parquet column-type mapping:** Every column in a cached table has one of four
logical types recorded in `summaries.json`:

| Manifest type | Parquet physical / logical type | Python (`pyarrow`) type |
|---|---|---|
| `"integer"` | `INT32` | `int32` |
| `"double"` | `DOUBLE` | `float64` |
| `"character"` | `STRING` | `string` |
| `"logical"` | `BOOLEAN` | `bool` |

**`summaries.json` manifest:**

```json
{
  "format_version": 1,
  "written_at": "2026-11-29T21:15:00Z",
  "engine_version": "4.0.0",
  "computed_with": "r",
  "through_window": {
    "chain-01": 15,
    "chain-02": 15
  },
  "sampling_through_window": {
    "chain-01": 15,
    "chain-02": 15
  },
  "parameters": {
    "lower_quantile": 0.025,
    "upper_quantile": 0.975,
    "merge_chains": true,
    "threshold": 0.5,
    "min_shared_descent": 0.3
  },
  "pivot": null,
  "tables": {
    "fit_samples": {
      "file": "fit_samples.20261129T211500Z-41203-1.parquet",
      "rows": 2585,
      "columns": {
        "sample_id": "character",
        "post_effective_coi_lower": "double",
        "post_effective_coi_med": "double",
        "post_effective_coi_upper": "double",
        "post_effective_coi_mean": "double"
      }
    },
    "runs": {
      "file": "runs.20261129T211500Z-41203-1.parquet",
      "rows": 2,
      "columns": {
        "chain": "integer",
        "run": "character",
        "status": "character"
      }
    }
  }
}
```

Field definitions:
- `format_version` (integer): currently `1`. Readers must reject unknown or
  missing versions.
- `written_at` (string): ISO-8601 UTC timestamp (`YYYY-MM-DDTHH:MM:SSZ`).
- `engine_version` (string): `moire` package version that wrote the cache.
- `computed_with` (string): execution backend (`"r"` for format version 1).
- `through_window` (object): maps every Run directory name (from
  `analysis.json` / `analysis.rds`) to its last closed Window integer of **any**
  Phase included in the snapshot, or `null` if that Run had zero closed Windows.
- `sampling_through_window` (object): same Run keys mapped to each Run's last
  closed `"sampling"` Window integer, or `null` if that Run had no closed
  sampling Windows.
- `parameters` (object): exact summary arguments (`lower_quantile`,
  `upper_quantile`, `merge_chains`, `threshold`, `min_shared_descent`).
- `pivot` (array of 1-based integers or `null`): ECR relabelling pivot
  allocation (length `N`) for unlabelled `K > 1`, else `null`.
- `tables` (object): maps each logical table name to `{ "file", "rows", "columns" }`,
  where `file` is the basename inside `summaries/` (or `null` when `rows == 0`),
  `rows` is the integer row count, and `columns` is an ordered map from column
  name to one of `"integer"`, `"double"`, `"character"`, `"logical"`.

**Zero-row omission and reconstruction:** Following the store's zero-row
omission rule, a table with `rows == 0` writes no Parquet file and records
`"file": null`. Readers must not look for a file when `file` is `null`; instead,
reconstruct an empty table with the exact column names and types given in
`columns`.

**Snapshot pin and atomic commit order:**
1. Before computing any table, pin every Run to its current last closed Window
   so all tables, any ECR relabelling, and `through_window` reflect one
   consistent snapshot even while chains continue closing Windows.
2. Write every non-empty table to a hidden `.in-flight` sibling inside
   `summaries/`, `fsync` the file, rename to `<name>.<token>.parquet`, and
   `fsync` `summaries/`.
3. Write `summaries.json` to a hidden `.in-flight` sibling, `fsync` the file,
   rename to `summaries.json`, and `fsync` `summaries/`.
4. Delete any `.parquet` files in `summaries/` not listed in the committed
   `summaries.json`, then `fsync` `summaries/`.

**Reader and staleness rules:**
- **Never glob `summaries/*.parquet`.** Always read `summaries.json` first and
  open only the exact filenames listed under `tables`. If any non-null `file`
  is missing (e.g., removed after a concurrent rewrite committed a newer
  generation), fail with an error rather than mixing generations.
- **Staleness check:** For each Run directory in the Analysis, compute its
  current maximum integer Window across `<run>/_closed/window-*` (`null` if no
  markers exist). The cache is **stale** if the Run names differ from
  `through_window` or any Run's current maximum Window differs from
  `through_window[run]`. In R, `read_summaries()` supports
  `stale = "warn"` (default), `"error"`, or `"refresh"`. `summarize_*()`
  functions never read `<analysis>/summaries/` implicitly.

### `manifest.json` (per Run)

Uses `plasmotrack` top-level keys, with `moire`-specific keys grouped under
`moire`:

```json
{
  "format_version": 1,
  "run_id": "...",
  "started_at": "2026-11-29T21:00:00Z",
  "engine": "moire",
  "engine_version": "4.0.0",
  "git_commit": "...",
  "input_sha256": "...",
  "seed": 1,
  "burn_in": 4000,
  "samples": 10000,
  "chains": 4,
  "thin": 1,
  "window": 250,
  "started_from": null,
  "moire": {
    "chain_number": 1,
    "resumable": true,
    "record_latent_genotypes": false,
    "record_data_llik": false,
    "clone_formation_sweeps": 1000
  }
}
```

### `checkpoint.rds` & `checkpoint-burn-in.rds` (exact state-only snapshot)

Written as an uncompressed R `.rds` (~0.3 MB) via `src/state_io.h`
(`state_io::Writer` / `state_io::Reader`) and `src/checkpoint.cpp`. Stores
**only primary state**—never derived caches and never recorded draw series.
`state_io::Reader::finish()` throws if any saved field is left unread.

Every field is checked against current `HEAD` (`src/mcmc.h`, `src/chain.h`,
`src/sampler.h`, `src/site_field.h`, `src/observation_state.h`,
`src/family_founder_law.h`):

1. **Header & build guard:**
   - `format_version`, `run_id`, `input_sha256`, `package_version`,
     `compiler_id`, `stdlib_id`, `window`, `sweeps_done`, `burnin_done`,
     `samples_done`, `samples_target`, `last_closed_window`, `burn_in_ended`,
     `num_tempered_chains`, `num_samples`, `num_loci`, `num_populations`.
   - `check_llik` and `check_prior` (one `double` per tempered chain, reading
     `Chain::llik` and `Chain::prior` directly — never `float`-truncated
     `get_llik()`/`get_prior()` — and compared immediately for exact equality
     against rebuilt caches after `load_state()`).
2. **`MCMC` ensemble state (`src/mcmc.h`):**
   - `swap_indices`, `swap_acceptances`, `swap_barriers`, `temp_gradient`,
     `num_swaps`, `even_swap`.
   - `swap_sampler`: `Xoshiro256PlusPlus` state string (four `uint64_t` words)
     serialized under `std::locale::classic()`.
3. **Per-tempered-chain `Chain` state (`src/chain.h`):**
   - **Core & temperature:** `temp`, `latent_genotypes_new`, `m`, `m_accept`,
     `latent_accept`, `mean_coi`, `mean_coi_var`, `mean_coi_accept`, `r`,
     `r_var`, `eff_coi_accept`, `eff_coi_var`, `eps_pos`, `eps_pos_accept`,
     `eps_pos_var`, `eps_neg`, `eps_neg_accept`, `eps_neg_var`, `sample_accept`.
   - **Co-transmission:** `b`, `omega`, `omega_var`, `omega_accept`, `psi`,
     `psi_var`, `psi_accept`.
   - **Allele frequencies, F-model & populations:** `log_p`, `p_prop_var`,
     `p_accept`, `p_attempt`, `log_p_anc`, `p_anc_var`, `p_anc_accept`,
     `p_anc_attempt`, `drift`, `drift_var`, `drift_accept`, `drift_a`,
     `drift_b`, `drift_mean_var`, `drift_conc_var`, `drift_mean_accept`,
     `drift_conc_accept`, `z`, `log_pi`, `membership`, `label_accept`,
     `label_attempt`, `split_attempt`, `split_accept`, `split_blocked`,
     `merge_attempt`, `merge_accept`. (The linear `float` views `p`, `p_anc`,
     and `pi` are derived from `log_p`, `log_p_anc`, and `log_pi` via
     `sync_linear_from_log()` inside `Chain::canonicalize()`, ADR-0028.)
   - **Shared clones & related groups (raw slots, dead entries included):**
     `carried_clones`, `clone_founders`, `clones_` (all `CloneMeta` fields:
     `carriers`, `population`, `family`, `descent`, `outcross`, `side`,
     `outsider`), `families_` (all `FamilyMeta` fields: `clones`, `population`,
     `likeness`), `clone_fill_rate`, `clone_concentration`,
     `founder_mismatch_rate`, `founder_mismatch_var`, `founder_mismatch_accept`,
     `clone_group_moves`, `clone_group_attempts`, `clone_group_capped`,
     `families_held_`, `families_started_at_`, `partial_member_rate`,
     `outsider_local_rate`, `member_side_rate`, `partial_side_rate`,
     `group_drift_var`, `group_drift_accept`, `family_joining_rate`,
     `clone_split_attempt`, `clone_split_accept`, `clone_merge_attempt`,
     `clone_merge_accept`, `kin_attempt[4]`, `kin_accept[4]`,
     `founder_phase_attempt`, `founder_phase_accept`, `group_status_attempt`,
     `group_status_accept`, `outcross_absorb_attempt`, `outcross_absorb_accept`,
     `outcross_release_attempt`, `outcross_release_accept`.
   - **Founder law (`UrnFounderLaw`, `src/family_founder_law.h`):**
     `urn_law.drift`, `urn_law.held` (note: `log_tables` is only live inside
     `HeldGroupTablesScope` during a move and is never held across sweep
     boundaries; assert `!urn_law.held` at checkpoint time).
   - **Label schedule (`Chain::LabelSchedule`, `src/chain.h`):**
     `stage`, `use_mh`, `switches_gibbs`, `switches_mh`, `cost_gibbs`,
     `cost_mh`, `cost_other`, `velocity_gibbs`, `velocity_mixed`,
     `has_sweep_mark`, `has_gibbs_stats`, `has_mh_stats`, `has_other_stats`,
     `sweep_mark`, `last_label_tx`, `pass_switches_gibbs`, `pass_switches_mh`,
     `pass_obs_evals`; plus `tx_evals_` (restored *after* cache rebuild, which
     increments `tx_evals_`).
   - **Site field (`SiteField`, `src/site_field.h`, when `params.site_field`):**
     `variance`, `length`, `nugget`, `g`, `pcn_beta`, `pcn_accept`,
     `pcn_attempt`, `hyper_sd[2][3]`, `hyper_accept[2][3]`,
     `hyper_attempt[2][3]`, `anc_sd[2]`, `anc_accept[2]`, `anc_attempt[2]`; plus
     `nuts_joint`, `nuts_anc_held`, and `nuts_hyper_centered` when
     `params.site_field_use_nuts`.
   - **Count observation (`WithinHostEvenness`, `src/observation_state.h`, when
     `obs_.has_evenness()`):**
     `kappa`, `proposal_var`, `accept`, `mu`, `sigma`.
   - **Read-count within-host NUTS (`count_sample_nuts_`, `src/block_nuts.h`,
     when `obs_.has_evenness()` and `params.within_host_use_nuts`, ADR-0024):**
     per-sample `BlockNutsState` list (`within_host_nuts.count_sample`):
     `dim`, `burnin_steps`, `initialized`, `frozen`, `step_size`, `mu_da`,
     `log_step_bar`, `h_bar`, `da_iter`, `init_buffer`, `window_ends`,
     `win_ptr`, `welford_n`, `welford_mean`, `welford_m2`, `metric.dim`,
     `metric.diag_idx`, `metric.inv_mass_diag`, `metric.sqrt_mass_diag`,
     `metric.blocks` (`idx`, `inv_m`, `chol`, `w_mean`, `w_cmat`, `is_dense`),
     `attempts`, `accepts`, `accept_stat_sum`, `divergences`,
     `burnin_divergences`, `total_leapfrog_steps`, `max_depth_hits`,
     `infeasible_starts`.
   - **RNG (`Sampler`, `src/sampler.h`; `DetRng`, `src/det_rng.h`):**
     `sampler.eng` (`Xoshiro256PlusPlus` state string serialized under
     `std::locale::classic()`, restored last so nothing in rebuild draws from
     it; distribution members and memos reset by `reset_carried_state()`).
     Under `within_chain_threads > 1L` (ADR-0027), `Chain::chain_seed_` is
     derived deterministically from `Seed::pt_replica(params.seed, replica_id)`
     at construction / `reseed()` and needs no separate checkpoint field.

### Cache rebuild & `Chain::canonicalize()`

Both `Chain::load_state()` and every live Window close (full or partial) call
`Chain::canonicalize()`:
- Save `tx_evals_` locally.
- `sync_linear_from_log();` (derives `p`, `p_anc`, and `pi` from canonical
  `double` `log_p`, `log_p_anc`, and `log_pi`, ADR-0028).
- `latent_genotypes_old = latent_genotypes_new;`
- `transmission_.clear_memos();`, `egf_marginal_.clear_memos();`, and the same
  for every per-thread slot in `worker_scratch_` (ADR-0027).
- `index_samples_by_population();`
- `count_clone_carriers();` -> `count_family_clones();` -> `collect_family_members();` (strict order: `count_family_clones()` clears invalid clone families and resizes `families_` before `collect_family_members()` populates `family_members_`, which `calculate_founder_prior()` inside `initialize_likelihood()` reads).
- `calculate_co_transmission_hyper_prior();`
- `calculate_drift_hyper_prior();`
- `initialize_likelihood();` (when `params.site_field`, calls `refresh_site_field()` to rebuild the kernel and recompute `log_p`/`p` from `(log_p_anc, g)`; rebuilds `genotyping_llik_new`, `obs_` terms, `llik`, `prior`, and saved/old copies; intra-sweep caches like `founder_terms_`, `OriginTables`, `ecoi_state_`, and `jb_state_` are initialized before read by their moves).
- `sampler.reset_carried_state();`
- Restore `tx_evals_` to its saved value.

**Window-grid scope of exact resume:** Exact bit-identical resumption holds on
the Window grid (same build and `window`). A hard kill rolls back to the last
closed Window, which lies on the grid, so resuming matches an uninterrupted run;
extending a completed run matches a longer uninterrupted run whenever the
original `samples_per_chain` is a multiple of `window`. A Window closed early
off the grid (by `max_runtime` or `SIGINT`) still canonicalizes unconditionally
before returning so checkpoint `check_llik`/`check_prior` match on restore, and
resuming continues validly from that state rather than bit-identically to an
uninterrupted run.

### `resume_mcmc()` refusal rules

`resume_mcmc()` refuses and aborts cleanly if:
- The store was created by `export_parquet()` (`resumable = FALSE`) or has no
  `checkpoint.rds`;
- `samples_per_chain` is smaller than already requested;
- `package_version`, `compiler_id`, `stdlib_id`, `format_version`, or
  `input_sha256` differs from the checkpoint;
- Any non-runtime option (`window`, `thin`, `burnin`, `seed`, PT ladder, or
  model options) is passed — `resume_mcmc()` accepts only `samples_per_chain`,
  `verbose`, `use_message`, `num_cores`, and `max_runtime`;
- Post-rebuild `llik` or `prior` disagrees with `check_llik` / `check_prior`
  stored in the checkpoint.

---

## 8. Reading a Store (R and Python)

### R (`duckdb`)

Follow four rules when querying a store directly with DuckDB:

1. **Build explicit file lists from `_closed/` markers—never pass a directory
   glob** (`samples/*.parquet`), because globs match hidden
   `.window-NNNNNN.in-flight.parquet` files. Verify `all(file.exists(fs))` and
   skip empty file lists (`read_parquet([])` is a binder error).
2. **Disable `common_subplan` and open with `shared_home = FALSE`** on a fresh
   in-memory connection closed with `shutdown = TRUE`.
3. **Promote `FLOAT` columns with `CAST(... AS DOUBLE)` before any aggregate**
   (`quantile_cont()` on a `FLOAT` column returns `FLOAT`, losing precision),
   and filter non-finite values with `WHERE isfinite(...)` (`quantile_cont()`
   and `AVG()` retain `NaN`).
4. **Use ordered compensated summation (`FSUM(_val ORDER BY _val) / NULLIF(COUNT(_val), 0)`)**
   for means (and `1.0 - FSUM(_f * _f ORDER BY _f)` for per-draw heterozygosity)
   and unpack `quantile_cont()` list outputs to scalar `DOUBLE` columns in SQL.
   Unordered `AVG()` and parallel `SUM()` merge partial sums in
   thread-completion order and can vary in the last bits across thread counts.

```r
library(DBI)
library(duckdb)

run <- "runs/namibia/chain-01"
markers <- lapply(
  list.files(file.path(run, "_closed"), pattern = "^window-[0-9]+$", full.names = TRUE),
  jsonlite::fromJSON,
  simplifyVector = FALSE
)
markers <- markers[order(vapply(markers, function(m) as.numeric(m$window), numeric(1)))]

closed_files <- function(table, phase = "sampling") {
  keep <- vapply(markers, function(m) {
    identical(m$phase, phase) && isTRUE(as.numeric(m$tables[[table]]) > 0)
  }, logical(1))
  ws <- vapply(markers[keep], function(m) as.integer(m$window), integer(1))
  fs <- file.path(run, table, sprintf("window-%06d.parquet", ws))
  stopifnot(all(file.exists(fs))) # guard against stale NFS/Lustre dir cache
  fs
}

files <- closed_files("samples", phase = "sampling")
stopifnot(length(files) > 0L)

con <- dbConnect(duckdb(shared_home = FALSE))
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
dbExecute(con, "SET disabled_optimizers = 'common_subplan'")

file_list_sql <- paste(
  vapply(files, function(f) as.character(dbQuoteString(con, f)), character(1)),
  collapse = ", "
)

# Cast FLOAT columns (e.g. eps_pos) to DOUBLE, drop non-finite rows, unpack
# quantiles to scalar DOUBLE columns, and use ordered FSUM for thread-identical means.
eps_pos <- dbGetQuery(
  con,
  sprintf(
    "WITH _fin AS (
       SELECT
         CAST(sample_idx AS INTEGER) AS sample_idx,
         CAST(eps_pos AS DOUBLE) AS _val
       FROM read_parquet([%s])
       WHERE isfinite(CAST(eps_pos AS DOUBLE))
     ),
     _agg AS (
       SELECT
         sample_idx,
         FSUM(_val ORDER BY _val) / NULLIF(COUNT(_val), 0) AS post_eps_pos_mean,
         quantile_cont(_val, [0.025, 0.5, 0.975]) AS _q
       FROM _fin
       GROUP BY sample_idx
     )
     SELECT
       sample_idx,
       CAST(_q[1] AS DOUBLE) AS post_eps_pos_lower,
       CAST(_q[2] AS DOUBLE) AS post_eps_pos_med,
       CAST(_q[3] AS DOUBLE) AS post_eps_pos_upper,
       CAST(post_eps_pos_mean AS DOUBLE) AS post_eps_pos_mean
     FROM _agg
     ORDER BY sample_idx",
    file_list_sql
  )
)
```

### Python (`pyarrow`)

Reading raw closed Windows from one Run:

```python
import json
from pathlib import Path
import pyarrow.dataset as ds

run = Path("runs/namibia/chain-01")
markers = sorted(
    (json.loads(p.read_text()) for p in (run / "_closed").glob("window-*")),
    key=lambda m: m["window"],
)
files = [
    run / "samples" / f"window-{m['window']:06d}.parquet"
    for m in markers
    if m.get("tables", {}).get("samples", 0) > 0
]
assert all(f.exists() for f in files)
samples = ds.dataset([str(f) for f in files]).to_table(
    filter=ds.field("phase") == "sampling"
)
```

Loading a persisted summary cache (`<analysis>/summaries/`) with staleness
checking and zero-row reconstruction:

```python
import json
from pathlib import Path
import pyarrow as pa
import pyarrow.parquet as pq

ARROW_TYPES = {
    "integer": pa.int32(),
    "double": pa.float64(),
    "character": pa.string(),
    "logical": pa.bool_(),
}

analysis = Path("runs/namibia")
sum_dir = analysis / "summaries"
meta = json.loads((sum_dir / "summaries.json").read_text())
assert meta["format_version"] == 1

# Staleness check against every Run's current last closed Window (any Phase)
current_through = {}
for run_name in meta["through_window"]:
    closed = [
        json.loads(p.read_text())["window"]
        for p in (analysis / run_name / "_closed").glob("window-*")
    ]
    current_through[run_name] = max(closed) if closed else None
is_stale = current_through != meta["through_window"]

tables = {}
for name, entry in meta["tables"].items():
    if entry["file"] is None:
        schema = pa.schema([(c, ARROW_TYPES[t]) for c, t in entry["columns"].items()])
        tables[name] = schema.empty_table()
    else:
        pq_path = sum_dir / entry["file"]
        assert pq_path.exists(), f"Missing summary cache file: {pq_path}"
        tables[name] = pq.read_table(pq_path)
```
