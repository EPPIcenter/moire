# MOIRE Run Store Layout (Spec for ADR-0020)

This specification defines the on-disk directory layout, Parquet table schemas,
atomic commit protocol, and checkpoint format for `moire` runs written with
`output_dir` (or exported via `export_parquet()`). It intentionally mirrors
`plasmotrack/doc/store-layout.md` so shared R, Python, DuckDB, and UI tools
can inspect both engines under one set of rules.

Terms follow `GLOSSARY.md`: **relatedness** ($r_i$) is within-sample, **shared
descent** ($\phi_{ij}$) is between-sample, and **origin** is a related group's
site.

---

## 1. Terms

- **Sweep**: one full MCMC pass updating all active model parameters (equivalent
  to `plasmotrack`'s *Sampling iteration*).
- **Phase**: `"burn_in"` or `"sampling"`. Only `"sampling"` rows are posterior
  draws. (Within `"burn_in"`, clone formation vs full burn-in is tracked by
  `MCMC::SweepPhase` and recorded via the `clone_formation_ended` event.)
- **Trace**: a Parquet table with one row (or one row per sample, locus, clone,
  etc.) per recorded sweep.
- **Block**: a Parquet table with one row per Window, accumulating counts over
  every sweep of that Window (unthinned).
- **Window**: a contiguous range of sweeps committed to disk atomically. A hard
  kill loses at most the single Window in flight.
- **Cold chain (temperature slot 0)**: the replica at temperature $\beta = 1$.
  Every Trace except `chains` records temperature slot 0.
- **Run**: one independent MCMC chain (which may internally hold multiple
  parallel-tempered replicas) writing to one Run store directory.
- **Analysis**: a collection of `num_chains` independent Runs sharing one
  dataset and model recipe, stored as sibling `chain-01/`, `chain-02/`, …
  directories under an Analysis root with a top-level `analysis.json`.

---

## 2. Directory Trees

### Multi-chain Analysis container (default for `run_mcmc(output_dir = ...)`)

```
<analysis>/
├── analysis.json                     Resolved model, sampler_args, seeds, chain paths, optional pivot
├── structure/                        Shared static lookup tables (written once at start)
│   ├── samples.parquet               Sample metadata, sites, coordinates, observed COI
│   ├── loci.parquet                  Locus and allele index order
│   ├── sites.parquet                 Site labels and coordinates (when fixed_labels / site_field)
│   └── samplers.parquet              Sampler id -> (type, target) lookup
├── chain-01/                         Run store for independent chain 1
├── chain-02/                         Run store for independent chain 2
└── ...
```

### Single-chain Run store (`<run>/`, e.g., `<analysis>/chain-01/`)

```
<run>/
├── manifest.json                     Run manifest, written once at Run start
├── run_scalars/window-NNNNNN.parquet
├── samples/window-NNNNNN.parquet
├── populations/window-NNNNNN.parquet            (K > 1 or per-population params)
├── population_membership/window-NNNNNN.parquet  (unlabelled K > 1 only)
├── allele_frequencies/window-NNNNNN.parquet
├── ancestral_frequencies/window-NNNNNN.parquet  (sampled ancestor or site_field)
├── sample_clones/window-NNNNNN.parquet          (clone_sharing)
├── clones/window-NNNNNN.parquet                 (clone_sharing)
├── families/window-NNNNNN.parquet               (clone_families)
├── clone_founders/window-NNNNNN.parquet         (clone_sharing, optional/thinned)
├── latent_genotypes/window-NNNNNN.parquet       (record_latent_genotypes = TRUE)
├── chains/window-NNNNNN.parquet                 (pt_chains > 1)
├── acceptance/window-NNNNNN.parquet             (Block, per Window)
├── swaps/window-NNNNNN.parquet                  (Block, per Window, pt_chains > 1)
├── events/window-NNNNNN.parquet                 (Run events)
├── _closed/window-NNNNNN                        JSON commit marker, one per closed Window
├── checkpoint.bin                               Latest exact checkpoint (replaced after commit)
└── checkpoint-burn-in.bin                       Exact checkpoint at burn-in end
```

Rules matching `plasmotrack`:

- `NNNNNN` is zero-padded to at least 6 digits (`000000`, `000001`, …); sort by
  integer `window`, not lexicographically.
- A table with zero rows in a Window writes no file for that Window; a table
  with zero rows in the whole Run creates no directory.
- Every Parquet file uses **zstd compression (level 3)** and is written to a
  hidden temporary path (`.window-NNNNNN.in-flight.parquet`), fsynced, and
  atomically renamed into place so `arrow` / `pyarrow` / `nanoparquet` ignore
  in-flight files automatically.
- `window` is stored as an explicit `int64` column in every row (not
  Hive-partitioned).

---

## 3. Atomic Commit Protocol and Reader Rule

**Reader rule:** *A Window exists if and only if `_closed/window-NNNNNN`
exists.* Readers must ignore any Parquet file whose window number has no marker
in `_closed/`.

Commit order when Window `w` closes:

1. Write every non-empty table for Window `w` to `.window-NNNNNN.in-flight.parquet`,
   flush/sync, and rename to `window-NNNNNN.parquet`.
2. Write the JSON marker to `_closed/.window-NNNNNN.in-flight`, flush/sync, and
   rename to `_closed/window-NNNNNN`:
   ```json
   {
     "window": 1,
     "first_iteration": 251,
     "last_iteration": 500,
     "phase": "sampling",
     "recorded_rows": 50
   }
   ```
3. Write the new checkpoint to `.checkpoint.in-flight.bin`, flush/sync, and
   rename over `checkpoint.bin` (and copy/link to `checkpoint-burn-in.bin` if
   this Window closed the burn-in phase).

On `resume_mcmc()`, any table file or marker newer than `checkpoint.bin`'s
`last_closed_window` and any `.in-flight` files are deleted before stepping
resumes.

---

## 4. Iterations, Thinning, and Windows

- `iteration` counts sweeps from 0 across both Phases:
  - Iteration `0` (`phase = "burn_in"`): initialized starting state.
  - Burn-in: iterations `1 .. burnin` (`phase = "burn_in"`).
  - Sampling: iterations `burnin + 1 .. burnin + samples_per_chain`
    (`phase = "sampling"`).
- Recorded Trace rows are emitted on the thinning grid counted from each Phase
  start (`burnin_thin`, defaulting to `thin`, during burn-in; `thin` during
  sampling). Every Trace recorded at an iteration shares the exact same
  `iteration` value so all tables join cleanly on `(iteration)` (or
  `(chain, iteration)` across an Analysis).
- Every Window belongs to exactly one Phase; burn-in completion, `max_runtime`,
  a handled interrupt (`SIGINT`/`SIGTERM`), or Run completion closes the
  in-flight Window early.
- Default `window` size is `250L` sweeps (must be a multiple of `thin`).
- Heavy tables (`allele_frequencies`, `ancestral_frequencies`,
  `clone_founders`, `latent_genotypes`) default to `record_burnin_heavy = FALSE`
  (recorded in `"sampling"` only) and may optionally use a coarser multiple
  `heavy_thin` of `thin`.

---

## 5. Static Structure Tables (`structure/`)

Written once at Analysis start (or Run start for standalone single-chain runs).
Not part of any Window.

| Table | Columns | Meaning |
|---|---|---|
| `samples.parquet` | `sample_idx` int32 (1-based), `sample_id` string, `site_idx` int32 (nullable), `site` string (nullable), `observed_coi` int32 | Sample ordering, fixed site assignment (when `population_labels` given), and naive COI |
| `loci.parquet` | `locus_idx` int32 (1-based), `locus` string, `allele_idx` int32 (1-based), `allele` string | Locus and allele ordering matching `data$loci` and `data$data` |
| `sites.parquet` | `site_idx` int32 (1-based), `site` string, `x` double (nullable), `y` double (nullable) | Site names and coordinates (present when `fixed_labels` or `site_field`) |
| `samplers.parquet` | `sampler` string, `type` string, `target` string | Sampler identifiers used by `acceptance/` |

---

## 6. Trace and Block Table Schemas

All Trace tables begin with:

| Column | Type | Meaning |
|---|---|---|
| `iteration` | int64 | Sweep index (`0` = initial state) |
| `phase` | string | `"burn_in"` or `"sampling"` |
| `window` | int64 | Window number |

Optional columns whose controlling model feature is inactive are omitted from
the table schema (never filled with dummy zeros or `NA`s), keeping files small
and self-describing.

### `run_scalars` (Trace, 1 row per recorded sweep)

| Column | Type | Present when |
|---|---|---|
| `llik` | double | always (temperature slot 0 log-likelihood) |
| `prior` | double | always (temperature slot 0 log-prior) |
| `lam_coi` | double | `!population_coi` (ZTP rate $\lambda$) |
| `mean_coi` | double | `!population_coi` (truncated Poisson mean COI) |
| `population_drift_mean` | double | `K > 1 && hierarchical_drift && !site_field` |
| `population_drift_concentration` | double | `K > 1 && hierarchical_drift && !site_field` |
| `site_field_variance` | double | `site_field` ($F_0$) |
| `site_field_length` | double | `site_field` ($\ell$, km) |
| `site_field_nugget` | double | `site_field` ($\nu$) |
| `clone_fill_rate` | double | `clone_sharing` ($\rho$) |
| `clone_concentration` | double | `clone_sharing` ($\gamma$) |
| `founder_mismatch_rate` | double | `clone_sharing` ($\eta$) |
| `family_joining_rate` | double | `clone_families` ($\xi$) |
| `group_drift` | double | `clone_families && group_parents == 0` ($F$) |
| `partial_member_rate` | double | `clone_families && descent_share` ($\varpi$) |
| `member_side_rate` | double | `clone_families && parent_sides` ($\zeta$) |
| `partial_side_rate` | double | `clone_families && parent_sides` ($\omega$) |
| `outsider_local_rate` | double | `clone_families && free_origin && descent_share` ($\psi$) |
| `evenness_log_mean` | double | `count_observation` |
| `evenness_log_sd` | double | `count_observation` |
| `co_transmission_duplication` | double | `co_transmission` ($\psi_{\mathrm{ct}}$) |

*(Note: unthinned burn-in/sampling `llik` and `prior` for every sweep remain
available if `thin == 1`, or via a lightweight `llik_trace` option if needed
for unthinned MAP pivot selection.)*

### `samples` (Trace, `N` rows per recorded sweep)

| Column | Type | Present when |
|---|---|---|
| `sample_idx` | int32 | always (joins `structure/samples.parquet`) |
| `coi` | int32 | always ($m_i$, or inoculations $J_i$ under `co_transmission`) |
| `relatedness` | double | `allow_relatedness` or `co_transmission` ($r_i$) |
| `effective_coi` | double | always ($e_i$, stored directly for fast `check_fit()` / summaries) |
| `eps_pos` | double | always |
| `eps_neg` | double | always |
| `population` | int32 | `K > 1 && !fixed_labels` (1-based label $z_i$; static in `structure/samples` when `fixed_labels`) |
| `within_host_evenness` | double | `count_observation` ($\kappa_i$) |
| `co_transmitting` | int32 | `co_transmission` ($B_i$) |
| `data_llik` | double | optional (`record_data_llik = FALSE` by default) |

### `populations` (Trace, `K` rows per recorded sweep; omitted when `K == 1` and `!co_transmission`)

| Column | Type | Present when |
|---|---|---|
| `population` | int32 | always (1-based) |
| `weight` | double | `K > 1 && !fixed_labels` ($\pi_k$) |
| `drift` | double | `K > 1 && !site_field` ($F_k$) |
| `lam_coi` | double | `population_coi` ($\lambda_k$) |
| `mean_coi` | double | `population_coi` |
| `co_transmission_fraction` | double | `co_transmission` ($\omega_k$) |

### `population_membership` (Trace, `N * K` rows per recorded sweep; unlabelled `K > 1` only)

| Column | Type | Meaning |
|---|---|---|
| `sample_idx` | int32 | Sample index |
| `population` | int32 | Population index (1-based) |
| `prob` | double | Normalised label conditional on Gibbs sweeps, 0/1 indicator on MH sweeps |

### `allele_frequencies` & `ancestral_frequencies` (Trace, heavy)

- **`allele_frequencies`**: `population` (int32), `locus_idx` (int32),
  `allele_idx` (int32), `frequency` (double).
- **`ancestral_frequencies`** (when `sample_ancestral` or `site_field`):
  `locus_idx` (int32), `allele_idx` (int32), `frequency` (double).

### `sample_clones`, `clones`, `families`, and `clone_founders` (Trace, sparse; `clone_sharing`)

Clone and family IDs are arbitrary per sweep (1-based within each sweep, as in
`design/fit-object.md`).

- **`sample_clones`** (one row per filled clone slot):
  `sample_idx` (int32), `clone_id` (int32).
- **`clones`** (one row per active clone):
  `clone_id` (int32), `family_id` (int32, nullable during clone formation),
  `population` (int32, site/origin if `K > 1`), `outsider_origin` (int32, if
  `free_origin`), `descent_share` (double, if `descent_share`), `is_partial`
  (bool, if `descent_share`), `side` (int8: `0 = *`, `1`, `2`, if
  `parent_sides`), `outcross_id` (int32, `0` if none, if `outcross`).
- **`families`** (one row per active related group; `clone_families`):
  `family_id` (int32), `origin` (int32, if `free_origin`), `parent_likeness`
  (double, if `group_parents == 2`).
- **`clone_founders`** (heavy, one row per active clone × locus):
  `clone_id` (int32), `locus_idx` (int32), `allele_idx` (int32, 1-based).

### `latent_genotypes` (Trace, opt-in `record_latent_genotypes = TRUE`)

Matches `plasmotrack` bitstring encoding:
`sample_idx` (int32), `locus_idx` (int32), `alleles` (string bitstring of
length `A_l`, `'1'` = present, `'0'` = absent).

### `chains` (Trace, `pt_chains` rows per recorded sweep; `pt_chains > 1` only)

Matches `plasmotrack/doc/store-layout.md`:
`temperature_slot` (int32, 0 = cold chain), `replica` (int32), `temperature`
(double), `prior` (double), `likelihood` (double, untempered).

### `acceptance` & `swaps` (Blocks, per Window)

- **`acceptance`**: `window` (int64), `phase` (string), `sampler` (string,
  matching `structure/samplers.parquet`), `accepted` (int64), `attempted`
  (int64). Counts every sweep of the Window on temperature slot 0.
- **`swaps`** (`pt_chains > 1`): `window` (int64), `phase` (string),
  `temperature_pair` (int32, `k` = slots `k` and `k + 1`), `accepted` (int64),
  `attempted` (int64), `barrier` (double, mean rejection probability in the
  Window).

### `events` (Run events)

Columns: `iteration` (int64), `phase` (string), `window` (int64), `wall_time`
(string ISO-8601 UTC), `type` (string), `payload` (string JSON).

Event types: `run_started`, `run_resumed`, `clone_formation_ended`,
`temperatures_adapted`, `label_schedule_frozen`, `burn_in_ended`,
`window_closed`, `non_finite_value`, `interrupted`, `run_ended`.

---

## 7. Manifests and Checkpoints

### `analysis.json` (Analysis root)

Written once at multi-chain start; updated with `pivot` if
`relabel_populations()` persists alignment:

- `format_version` (integer, starting at `1`), `analysis_id` (128-bit hex),
  `engine_version`, `git_commit`, `created_at` (UTC),
- `input_sha256` (SHA-256 of canonical observed genotypes + read counts +
  missingness + site coordinates),
- `model` (output of `resolved_fit_model()`), `sampler_args` (JSON-safe
  resolved parameters), `seed`, `chain_seeds`, `chains` (array of relative
  chain directory names `"chain-01"`, …), `pivot` (nullable integer array).

### `manifest.json` (per Run)

Mirrors `plasmotrack`: `run_id`, `chain_number`, `started_at`, `seed`,
`engine_version`, `git_commit`, `input_sha256`, `pt_chains`, `burnin`,
`samples_per_chain`, `thin`, `window`, `record_burnin_heavy`,
`record_latent_genotypes`, `started_from` (nullable).

### `checkpoint.bin` & `checkpoint-burn-in.bin`

Versioned binary (or CBOR) snapshot written by C++ at every closed Window,
holding:

1. **Identity & position:** `format_version`, `run_id`, `input_sha256`,
   `engine_version`, `iteration`, `SweepPhase`, `last_closed_window`,
   `burn_in_remaining`, `sampling_remaining`.
2. **Ensemble state:** top-level `std::ranlux24` state string, `SwapMode`,
   `swap_indices`, `temp_gradient`, `swap_barriers` accumulators,
   `adapt_count`.
3. **Per-replica `Chain` state:**
   - Replica's `std::ranlux24` state string;
   - Every sampled latent variable: `m`, `r`, `effective_coi`, `eps_pos`,
     `eps_neg`, `z`, `pi`, `p`, `p_anc`, `drift`, `drift_mean`, `drift_conc`,
     `mean_coi`, `latent_genotypes`, `within_host_evenness` (`kappa`, `mu`,
     `sigma`), `co_transmitting` (`B`, `omega`, `psi`);
   - `SiteField` raw GP draws `u` and hyperparameters `(variance, length,
     nugget)` (Cholesky factors and softmax tables rebuilt on load);
   - Shared-clone & related-group state: `sample_clones`, `clones_`
     (`CloneMeta`), `families_` (`FamilyMeta`), `clone_founders`, scalar rates
     (`rho`, `gamma`, `eta`, `xi`, `group_drift`, `partial_member_rate`,
     `member_side_rate`, `partial_side_rate`, `outsider_local_rate`);
   - Adaptation & diagnostics state: every `ProposalVariance` (scale +
     Robbins–Monro counters), `LabelSchedule` (`Stage`, EMAs, flags,
     `gibbs_interval`), and cumulative `AcceptanceRates` counters.

Derived caches (`llik`, `prior`, `data_llik`, locus-allele summaries,
`UrnFounderLaw` predictive caches) are **never serialized**; they are rebuilt
from canonical state on restore and checked against `ChainProbe::state_error()`.

---

## 8. Reading a Store (R and Python)

### R (`arrow` / `nanoparquet`)

```r
library(arrow)
library(dplyr)

run <- "runs/namibia/chain-01"
closed <- vapply(
  list.files(file.path(run, "_closed"), pattern = "^window-", full.names = TRUE),
  function(f) jsonlite::fromJSON(f)$window,
  numeric(1)
)
closed_files <- function(table) {
  fs <- file.path(run, table, sprintf("window-%06d.parquet", closed))
  fs[file.exists(fs)]
}

# Effective COI posterior summaries without loading allele frequencies or founders
ecoi <- open_dataset(closed_files("samples")) |>
  filter(phase == "sampling") |>
  group_by(sample_idx) |>
  summarise(post_ecoi_mean = mean(effective_coi), .groups = "drop") |>
  collect()
```

### Python (`pyarrow`)

```python
import json
from pathlib import Path
import pyarrow.dataset as ds

run = Path("runs/namibia/chain-01")
closed = sorted(json.loads(p.read_text())["window"] for p in (run / "_closed").glob("window-*"))
files = [str(f) for w in closed if (f := run / "samples" / f"window-{w:06d}.parquet").exists()]
samples = ds.dataset(files).to_table(filter=ds.field("phase") == "sampling")
```
