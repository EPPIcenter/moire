---
status: accepted (opt-in)
date: 2026-12-01
---

# Epoch-safe C++17 `ThreadPool`, deterministic `DetRng`, and unified single-kernel within-chain parallelism

## Context

MOIRE's existing parallelism operates at two coarse levels: independent chains
across R processes (`num_cores` via `parallel::mclapply`) and parallel-tempering
chains via OpenMP (`pt_num_threads`). For a single cold chain (`pt_chains = 1`)
on moderate-to-large datasets—such as Zambezi ($N = 457$ samples, $L = 26$ loci,
6 sites) with spatial site-field NUTS or a 150-locus read-count panel with 3D
within-host NUTS—every sweep runs serially on one core, even though most of the
sweep's arithmetic consists of independent per-sample (`0..N-1`) and per-locus
(`0..L-1`) conditional updates.

Supporting within-chain parallelism safely in an R package imposes three
structural requirements:

1. **Epoch-safe synchronization and fork safety**: when `n_items < num_threads`,
   every worker must stay synchronized with the dispatch epoch so no worker can
   lag behind and dereference a finished stack callable; worker exceptions must
   never abort R; and no permanent `pthread_atfork` handler may be installed
   (which risks crashing on DLL unload).
2. **Zero move duplication**: parallel and serial execution must share one
   per-unit kernel per move so model updates, population-parameter hooks, and
   Geweke validation cannot drift apart.
3. **Default-path bit-identity**: `within_chain_threads = 1L` must leave the
   existing serial RNG stream and floating-point numerics completely unchanged.

## Decision

Add an opt-in within-chain parallelism option `within_chain_threads = 1L` to
`run_mcmc()` built on three strictly **C++17** components:

1. **Epoch-safe C++17 `ThreadPool` (`src/thread_pool.h`)**:
   - Every live worker acknowledges every epoch unconditionally
     (`pending_workers_ = workers_.size()`). When `n_items < num_threads`,
     workers with `tid > active_limit` immediately decrement
     `pending_workers_` without claiming work; on the final decrement, the
     last worker publishes `epoch_done_` under `mu_` and notifies `cv_done_`.
   - **Exception barrier**: any exception thrown on a worker or the main thread
     is captured into `std::exception_ptr`, the epoch barrier still completes
     cleanly so no worker holds a dangling reference to the functor, and the
     exception is rethrown on the main thread.
   - **Fork safety without `pthread_atfork`**: `MCMC` owns the pool and binds
     non-owning `Chain::PoolRef` pointers to each tempered chain. Every R entry
     point (`run_mcmc_rcpp`, `MCMCDriver::step`, and probes in
     `src/checkpoint.cpp` and `src/chain_probe.cpp`) wraps execution in an RAII
     `MCMC::PoolSession` (or shutdown guard) that calls `thread_pool_->shutdown()`
     before returning to R. Zero live worker threads exist when R regains
     control, so `parallel::mclapply()` forks cleanly without any permanent
     `pthread_atfork` handler.
   - **Bounded spin-wait**: workers spin for at most `kSpinIters = 1000`
     iterations with `std::this_thread::yield()` / architecture pause before
     sleeping on the condition variable, limiting idle CPU overhead.

2. **Deterministic counter-based PRNG (`src/det_rng.h`)**:
   - `moire_parallel::DetRng` is a strictly C++17 SplitMix64 counter-based PRNG
     keyed by `(chain_seed, step, move_tag, unit_id)`.
   - `Chain::chain_seed_` is initialized deterministically from
     `Seed::pt_replica(params.seed, replica_id)` (and updated by `reseed()`),
     requiring no new checkpoint serialization field (`src/checkpoint.cpp`,
     `design/specs/store-layout.md`).
   - `DetRng` implements the same sampling interface as `Sampler` (`sample_unif`,
     `uniform01`, `normal01`, `sample_normal`, `sample_epsilon`,
     `sample_constrained`, `sample_random_int`, `sample_coi_delta`,
     `sample_gamma`, `sample_beta`, `sample_dirichlet`, `sample_categorical`,
     `sample_categorical_log` throwing `std::runtime_error` on degenerate
     all-`-\infty` log-weights, `sample_log_mh_acceptance`, `mh_reject`).
   - All floating-point reductions across parallel units (`pass_switches_gibbs`,
     `pass_switches_mh`, `site_field_prior_` deltas, `site_field_joint_potential`
     `log_post` / `dot_gx_g` / `grad_lower`, `sg`, `freq_nuts_drift_nc_potential`)
     accumulate into per-unit slots and reduce in deterministic index order
     (`0..N-1` or `0..L-1`). As a result, `within_chain_threads = 1` (with
     internal toggle `options(moire.parallel_kernels = TRUE)`), `2`, `4`, and
     `8` produce **100% bit-identical** draws for a fixed seed.

3. **Unified single per-unit kernels (zero move duplication)**:
   - Every parallelized move is refactored into a single shared per-unit
     function template `template <typename Rng, bool Parallel>` taking per-unit
     or per-worker scratch (`Chain::WorkerScratch`) by reference.
   - **Per-sample parallel moves (`0..N-1`)**:
     - `update_latent_genotypes` (when `!marginalize_latents`)
     - `update_m`, `update_eff_coi`
     - `update_eps_pos`, `update_eps_neg`, `update_kappa` (`update_kappa_hyper`
       stays serial after the loop), `update_within_host_count_nuts`
     - `update_samples` (when `!marginalize_latents`)
     - `update_z_gibbs`, `update_z_mh` (using `PopulationParameter` virtual
       hooks `prepare_member_prior` / `member_log_prior_const` /
       `commit_member_local`, so no population parameter is hard-coded)
   - **Per-locus parallel moves (`0..L-1`)**:
     - `update_p` / `update_p_anc` (SALT) and `update_p_nuts` / `update_p_anc_nuts`
       / `freq_nuts_drift_nc_potential` (F-model NUTS)
     - `site_field_sites`, `site_field_pcn`, `site_field_hyper` (transported
       likelihood evaluation), `site_field_ancestor` (held and moving), and
       `site_field_joint_potential` / `site_field_nuts_joint` /
       `site_field_nuts_anc_held` / `site_field_nuts_hyper_centered` (site-field
       NUTS)
   - **Serial moves**: `update_clone_slots`, `update_clone_families`,
     `update_split_merge`, `update_mean_coi`, `update_drift` (centered), and
     hyperparameter updates remain serial.
   - **Thread-safety invariants**:
     - Shared `Sampler` Beta/ZTPois caches are precomputed on the main thread
       before `parallel_for` (`BetaLogTerms`, `ZtpoisLogs`, pure C++
       `Sampler::log_dbeta_safe`).
     - Per-worker `TransmissionProcess`, `EgfMarginal`, `UrnFounderLaw`, and
       scratch buffers live in `Chain::worker_scratch_`; `Chain::canonicalize()`
       clears worker memos alongside the chain's own memos.
     - Worker-reachable founder-law code (`src/family_founder_law.cpp`) throws
       `std::logic_error` rather than calling `Rcpp::stop`.
     - Parallel runs use `LocalDelta` for exact `RunningTotal` non-finite
       semantics inside MH ratios and resync running totals on the main thread
       after the barrier.

4. **R options and defaults**:
   - `within_chain_threads = 1L` is the default in `run_mcmc()`. When `1L`
     (and `moire.parallel_kernels` is unset), the serial `Sampler` path runs
     untouched and remains **100% bit-identical** to pre-ADR-0027 builds.
   - Combining `within_chain_threads > 1L` with `pt_num_threads > 1L` is refused
     with a clear error (one level of threading inside a chain).
   - Values above `hardware_concurrency_rcpp()` are capped with a warning.

## Validation

Verified 2026-12-01 on an Apple Silicon arm64 (14 cores, Apple clang 21.0.0,
`-std=gnu++17 -O2`) build installed with `R CMD INSTALL --preclean`:

1. **Default-path bit-identity (`data-raw/profiling/bit_identity.R`)**:
   **26/26 `identical`** between `feature/parquet-store` (`11d6c1c`) and
   `explore/threadpool-single-kernel` at `within_chain_threads = 1L` across
   plain, F-model, co-transmission, Namibia, clone sharing, clone families,
   kin-table, descent-share, parent-sides, outcross, three-parent, and
   site-field configurations.
2. **ThreadPool stress, DetRng, fork safety, thread-count bit-identity, probes,
   and checkpoint/resume (`tests/testthat/test-threadpool.R`, 97/97 pass in
   7.7 s)**:
   - `thread_pool_stress_probe(8L, 20000L)`: 100,000 mixed-size epochs
     (`0, 1, 2, 3, 64` items on 8 threads) with zero deadlocks, clean worker
     exception propagation and recovery, and clean `shutdown()`.
   - `parallel::mclapply()` forks cleanly immediately after threaded
     `run_mcmc(within_chain_threads = 4L)`, and multi-chain
     `run_mcmc(num_chains = 2L, num_cores = 2L, within_chain_threads = 2L)`
     completes cleanly.
   - `within_chain_threads = 1L` (`options(moire.parallel_kernels = TRUE)`),
     `2L`, `4L`, and `8L` are **100% bit-identical** across all 7 model regimes
     (plain $K = 1$, `marginalize_latents = TRUE`, `freq_sampler = "nuts"` for
     $K = 1$ and $K = 3$, unlabelled $K = 3$ F-model with
     `label_gibbs_interval = 1L` and `"auto"`, read-count `"rw"` and `"nuts"`,
     site-field `"rw"` and `"nuts"`, and `clone_families` `group_parents = 2L`
     with $L = 4 < 8$ threads).
   - `sweep_state_probe` and `label_kernel_probe` pass with live `ThreadPool`
     (`fresh`, `saved`, `total` drift $< 10^{-4}$).
   - Both `checkpoint_trace_probe(..., resume_at = 8L)` and Parquet
     `run_mcmc(output_dir = ...)` + `resume_mcmc()` are bit-identical at
     `within_chain_threads = 4L`.
   - Regression suite (`threadpool`, `options`, `move-state`,
     `checkpoint-reload`, `site-field-nuts`, `f-model-nuts`, `within-host-nuts`,
     `egf-marginal`, `smc-oracle`, `driver-checkpoint`, `store-resume`):
     **2,122/2,122 pass, 0 warnings**.
3. **Statistical validation (`data-raw/profiling/threadpool_validation.R`)**:
   - **Geweke (`within_chain_threads = 4L`, 32 chains × 4,000 sweeps)**:
     - $K = 1$ (related strains + clone sharing, `START = exact`): 12 stats,
       `max |z| = 2.33` (`clones`).
     - `clone_families` (`group_parents = 2L`, `parent_sides = TRUE`,
       `descent_share = TRUE`, `START = exact`): 35 stats, `max |z| = 1.85`
       (`partial_sided_given_groups`).
     - $K = 3$ unlabelled F-model: 4 stats, `max |z| = 1.69` (`coi_rate`).
   - **Fixed-data posterior equivalence (`within_chain_threads = 1L` vs `4L`,
     independent chains)**:
     - $K = 3$ F-model NUTS (16 chains/arm): `max |z| = 2.32`.
     - Site-field NUTS (8 chains/arm): `max |z| = 3.03`, `mean_coi z = 0.42`.
     - Plain $K = 1$ and read-count NUTS: `mean_coi z = 0.67` and `0.81`.

## Benchmarks

Measured 2026-12-01 with `data-raw/profiling/threadpool_bench.R` on an
`-O2 --preclean` build (Apple Silicon arm64, 14 cores, 3 seeds/arm; Zambezi
subset of `namibia_data` has $N = 457$ samples, $L = 26$ loci, 6 sites;
150-locus read-count panel has $N = 60, L = 150, A = 8$):

| Workload | Threads | Wall (s) | ms/sweep | Wall speedup | CPU (s) | CPU ratio | ESS/wall-s | ESS/CPU-s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Zambezi $K=1$ plain (SALT) | 1 | 4.910 | 12.28 | 1.00× | 4.840 | 1.00× | 7.57 | 7.68 |
| | 2 | 2.140 | 5.35 | 2.29× | 4.000 | 0.83× | 19.55 | 10.46 |
| | 4 | 1.253 | 3.13 | 3.92× | 4.363 | 0.90× | 33.38 | 9.59 |
| | 8 | 0.921 | 2.30 | 5.33× | 5.492 | 1.13× | 45.42 | 7.62 |
| Zambezi $K=1$ `freq_sampler="nuts"` | 1 | 5.209 | 13.02 | 1.00× | 5.132 | 1.00× | 8.75 | 8.88 |
| | 2 | 2.310 | 5.78 | 2.26× | 4.353 | 0.85× | 17.54 | 9.31 |
| | 4 | 1.412 | 3.53 | 3.69× | 4.761 | 0.93× | 28.70 | 8.51 |
| | 8 | 0.970 | 2.42 | 5.37× | 5.686 | 1.11× | 41.78 | 7.13 |
| Zambezi $K=3$ unlabelled F-model | 1 | 6.206 | 15.52 | 1.00× | 6.115 | 1.00× | 4.91 | 4.98 |
| | 2 | 3.093 | 7.73 | 2.01× | 5.443 | 0.89× | 10.20 | 5.80 |
| | 4 | 2.011 | 5.03 | 3.09× | 5.954 | 0.97× | 15.69 | 5.30 |
| | 8 | 1.580 | 3.95 | 3.93× | 7.378 | 1.21× | 19.97 | 4.28 |
| Zambezi `site_field` (`"rw"`) | 1 | 9.377 | 37.51 | 1.00× | 9.250 | 1.00× | 0.81 | 0.82 |
| | 2 | 4.665 | 18.66 | 2.01× | 8.621 | 0.93× | 2.42 | 1.31 |
| | 4 | 2.829 | 11.32 | 3.31× | 9.501 | 1.03× | 4.00 | 1.19 |
| | 8 | 2.201 | 8.80 | 4.26× | 12.058 | 1.30× | 5.14 | 0.94 |
| Zambezi `site_field` (`"nuts"`) | 1 | 6.005 | 24.02 | 1.00× | 5.903 | 1.00× | 4.40 | 4.47 |
| | 2 | 3.019 | 12.08 | 1.99× | 5.595 | 0.95× | 4.67 | 2.52 |
| | 4 | 1.916 | 7.66 | 3.13× | 6.065 | 1.03× | 7.35 | 2.32 |
| | 8 | 1.435 | 5.74 | 4.18× | 7.272 | 1.23× | 9.81 | 1.94 |
| Zambezi paper config (`site_field="nuts"` + `clone_families gp=2`) | 1 | 64.017 | 290.99 | 1.00× | 63.213 | 1.00× | 0.20 | 0.20 |
| | 2 | 52.805 | 240.02 | 1.21× | 63.180 | 1.00× | 0.28 | 0.24 |
| | 4 | 47.890 | 217.68 | 1.34× | 64.132 | 1.01× | 0.31 | 0.23 |
| | 8 | 44.883 | 204.02 | 1.43× | 64.997 | 1.03× | 0.33 | 0.23 |
| 150-locus read-count panel (`within_host_sampler="nuts"`) | 1 | 8.625 | 34.50 | 1.00× | 8.515 | 1.00× | 3.56 | 3.60 |
| | 2 | 3.555 | 14.22 | 2.43× | 6.900 | 0.81× | 11.70 | 6.03 |
| | 4 | 1.963 | 7.85 | 4.39× | 7.289 | 0.86× | 21.19 | 5.71 |
| | 8 | 1.181 | 4.73 | 7.30× | 7.924 | 0.93× | 35.20 | 5.25 |

Key observations:
- **Shared draws across `2`, `4`, and `8` threads**: because parallel draws are
  bit-identical across thread counts, the `2`, `4`, and `8` thread rows in each
  block represent the same `DetRng` chain trajectories while the `1`-thread row
  runs the default serial `Sampler` stream (ESS differences between `1` and `2`
  threads reflect Monte Carlo variance across 3 seeds × 250–400 draws rather
  than kernel differences; a 12-seed × 1,500-draw check on site-field NUTS
  confirmed `DetRng`/`Sampler` ESS ratios of `0.96–1.18` with all posterior-mean
  `|z| <= 1.33`).
- **Strong scaling on data-heavy per-sample / per-locus workloads**: 3.9×–5.4×
  wall-clock speedup on Zambezi plain, F-model, and `site_field` (`"rw"` and
  `"nuts"`), and **7.30× at 8 threads** on the 150-locus read-count NUTS panel.
- **High CPU efficiency (bounded spin-wait works)**: total CPU-seconds stay at
  `0.81×–1.03×` through 4 threads and `0.93×–1.30×` at 8 threads.
- **Honest Amdahl ceiling on `clone_families`**: in the Zambezi paper config,
  serial `update_clone_slots` / `update_clone_families` account for ~70% of
  sweep time, bounding whole-sweep speedup to **1.43× at 8 threads** while
  keeping wasted CPU negligible (`1.03×`). When running multiple independent
  chains on `clone_families`, prefer `num_cores` across chains over high
  `within_chain_threads`.

## Consequences

- Single-chain runs on multi-locus and multi-sample workloads can trade cores
  for lower wall-clock latency without changing the target distribution or
  introducing thread-schedule nondeterminism.
- Because `within_chain_threads = 1L` is unchanged and bit-identical, Paper 1
  defaults and existing reproducibility guarantees are completely preserved.
- Because every parallelized move has exactly one implementation template,
  future model changes cannot silently diverge between serial and threaded
  execution.
