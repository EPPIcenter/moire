# MOIRE-PS status

Where each model feature stands on `moire-ps`, updated 2026-12-01 after
promoting the NUTS samplers (`freq_sampler`, `site_field_sampler`,
`within_host_sampler`) to defaults on top of log-space allele frequencies
(ADR-0028, ADR-0029). Decisions are in `adr/` (indexed in `adr/README.md`);
terms in `../GLOSSARY.md`; "build log" below is `history/moire-ps-build-log.md`.
Update this file when a feature changes state.

## Shipped, on by default

- Population mixture with explicit labels; `num_populations` (default 1).
  ADR-0003. Label moves and `update_split_merge` in `src/chain.cpp`.
  Its use without labels is a minority from another population: fitted
  as one population, such data give 16 to 535 false close kin pairs in
  the minority and chains that split; two inferred populations remove
  them as well as the true labels do (ADR-0017 step 7, 2026-11-17).
- Overfitted mixture: `population_concentration = 0.01`, split-merge every
  sweep. ADR-0004, ADR-0005. On isolation by distance its populations
  follow the sampling frame, at even sampling too (ADR-0017): read them as
  local frequency tables, not as demes, and K not as a count of them.
- Falush F-model with a sampled ancestor and a learned drift prior
  (`hierarchical_drift = TRUE`, `ancestral_offset = 0`). ADR-0006, amended by
  ADR-0028. `Chain::update_drift`, `update_drift_hyper`.
- Canonical `double` log-space allele frequency state (`log_p`, `log_p_anc`,
  `log_pi`) with synced linear `float` views and complete removal of the
  `1e-12` simplex floor across SALT, NUTS, site-field, split-merge, SMC, and
  checkpoints (ADR-0028). Eliminates silent rare-allele truncation bias and
  reduces multi-population NUTS boundary divergences 5×–111× with zero
  `infeasible_starts`.
- Default NUTS samplers for allele frequencies, the site field, and read-count
  observation parameters (ADR-0022, ADR-0023, ADR-0024, ADR-0029):
  - `freq_sampler = "nuts"` (`src/f_model_nuts.cpp`, `src/helmert_ilr.h`,
    `src/block_nuts.h`): Helmert-ILR block-dense NUTS over allele frequencies,
    ancestral tables, and centered/strided non-centered F-model drift
    hierarchy; `"salt"` remains available as an opt-in fallback.
  - `site_field_sampler = "nuts"` (`src/site_field.cpp`, `src/block_nuts.h`):
    three-block Hamiltonian transitions (`joint`, `anc_held`, `hyper_centered`)
    when `site_field = TRUE`; `"rw"` remains available as an opt-in fallback.
  - `within_host_sampler = "nuts"` (`src/within_host_nuts.cpp`,
    `src/count_observation_model.cpp`): 3D dense-mass NUTS on per-sample
    false-positive rate, false-negative rate, and within-host evenness when
    `count_observation = TRUE`, paired with exact conjugate Gibbs for the
    evenness hierarchy; `"rw"` remains available as an opt-in fallback.
  - When `freq_sampler` or `site_field_sampler` is omitted alongside
    `site_field = TRUE`, `site_freqs`, or `marginalize_latents = TRUE`, the
    incompatible NUTS path disables or falls back silently to `"salt"` / `"rw"`
    while explicit incompatible `"nuts"` requests still error.
- Label kernel chosen per run, Gibbs or Metropolized
  (`label_gibbs_interval = "auto"`). ADR-0003. `decide_label_schedule`.
- Post-hoc relabelling by ECR against a max-posterior pivot. No ADR; build
  log slice 4. `relabel_populations()` in `R/populations.R`.
- COI and relatedness move through effective COI; collapsed mean-COI move.
  ADR-0007. `Chain::update_eff_coi`, `update_mean_coi_collapsed`.
- Weakly informative within-host relatedness prior (`r_alpha = 1`,
  `r_beta = 3`, mean 0.25), replacing master's flat `Beta(1, 1)` prior to
  suppress unidentifiable `r -> 1` COI inflation along the effective-COI
  ridge (ADR-0009, ADR-0019).
- Lineage-count law as the within-host seam. ADR-0009. `src/lineage_law.h`.
- Read-count observation model, on when the data carry counts
  (`count_observation = NULL`), dropout from depth (`detection_reads = 20`).
  ADR-0010, extended by ADR-0024. `src/count_observation_model.cpp`,
  `load_long_form_data()`.
- False-positive and false-negative rate priors centred at 0.005 false
  positives and 0.1 false negatives per locus. ADR-0009 postscript; "Error
  rate priors" in `?run_mcmc`.
- Fit report: a sample table and a parameter table, `check_fit()`, no
  P(polyclonal). ADR-0011. `R/fit_summary.R`.

## Shipped, opt-in

- Known sites as populations, `population_labels` (ADR-0017, step 3):
  one population per site with its labels fixed, so no label or split-merge
  move runs and mixing weights are not sampled; each site's table drifts
  from the shared ancestral table (F-model), or follows a per-allele
  Gaussian-process site field when `site_coordinates` is passed
  (`site_field = NULL` auto-enables it; `src/site_field.cpp`).
- Shared clones and two-parent related groups (`clone_families = TRUE`,
  auto-enabling `clone_sharing = TRUE`, `group_parents = 2L`,
  `descent_share = TRUE`, `parent_sides = TRUE`, `free_origin = TRUE` with
  `population_labels`, `founder_mismatch_beta = 1e5`, `max_shared_clones = 4L`,
  `slot_group_limit = 20L`; ADR-0014–0017, ADR-0019):
  - Includes parent likeness `h`, clone sides, partial-member descent shares,
    group and outsider origins, reversible kin moves (`kin_table_moves`),
    `group_status`, and `founder_phase`.
  - Validated across exact probes, state probes, Geweke (after `std::ranlux24`
    at `130bb8b`), controlled pedigrees (`ped0c`), 150L stepping-stone gate,
    Namibia slot-cap study (`N = 2,585`, `max_shared_clones = 3/4/5`), and the
    50-field 8-arm benchmark (`paper1_v2`, 26L–150L + reactive 100L).
  - Downstream summaries: `summarize_shared_clones()` and
    `summarize_kin_rates()`.
  - Scoped to `num_populations = 1` or known sites (`population_labels`);
    unlabelled `num_populations > 1` with `group_parents > 0` is refused.
- Exact EGF latent-genotype marginalization (`marginalize_latents = TRUE`,
  default `FALSE`; ADR-0025): binary observation model only
  (`count_observation = FALSE`). Analytically sums out all $2^{A_l} - 1$
  non-empty latent genotypes via positive-term EGFs with a power-sum
  formal-`exp` shortcut, inductive cancellation guard, `PowerSumSalt` cache
  in `update_p` and `site_field_sites`, and fixed-founder Gibbs fallback for
  capped $K > 1$ clone groups. Falls back silently to `"salt"` / `"rw"` when
  `freq_sampler` / `site_field_sampler` are omitted. Delivers faster
  unlabelled population mixing (`z(pi)` 3.26× ESS/s on Zambezi $K = 3$) and
  zero initialization failures on hard starting sets, while remaining slower
  per sweep than explicit latent genotypes on routine binary fits
  (`0.56×–0.87×`).
- Within-chain parallelism (`within_chain_threads`, default `1L`; ADR-0027):
  epoch-safe C++17 `ThreadPool` (`src/thread_pool.h`), counter-based
  SplitMix64 `DetRng` (`src/det_rng.h`), and unified single-kernel per-sample
  and per-locus parallelism across `chain.cpp`, `f_model_nuts.cpp`,
  `site_field.cpp`, and `within_host_nuts.cpp` (with zero move duplication and
  clean pool teardown before R returns so `parallel::mclapply()` forks safely).
  Bit-identical across thread counts `2 == 4 == 8` across all 7 model regimes,
  checkpoint/Parquet resume bit-identical at 4 threads, and `3.9×–7.3×`
  wall-clock speedup at 8 threads on Zambezi plain/F-model/site-field and
  150-locus read-count NUTS (`1.43×` on `clone_families` due to serial
  slot/family moves).
- Per-population mean COI, `population_coi = TRUE`. ADR-0008.
- Low-drift population prior, `max_population_drift` (default 0.99, uncapped).
  ADR-0016.
- Windowed Parquet run store, `run_mcmc(output_dir = ..., window = ...)`
  (ADR-0020, ADR-0021; `design/specs/store-layout.md`). Opt-in via
  `output_dir`; without it, `run_mcmc()` returns the unchanged in-memory
  `moire_fit` and requires no Parquet or JSON packages.
  - Writes self-contained per-chain **Run** directories (`chain-01/`, ...)
    under an **Analysis** root, committing each **Window** atomically with
    `fsync_path()` and a `_closed/window-NNNNNN` marker plus state-only
    `checkpoint.rds` (and `checkpoint-burn-in.rds` at burn-in end).
  - Inspect mid-run with `open_moire_store()` and `read_store_table()`, or
    pass a `moire_store` directly to `summarize_fit()`, `check_fit()`,
    `relabel_populations()`, and every `summarize_*()` function.
  - Crash recovery and sampling extension via `resume_mcmc()`, bit-identical
    on the Window grid (same build and `window`), plus Slurm `SIGINT` flush
    at sweep boundaries (`data-raw/store_checks/slurm_store_example.sh`).
  - Streaming `summarize_shared_clones()` over stores Window by Window
    (`draw_blocks()` in `R/draws.R`, `R/clone_sharing.R`) is shipped, keeping
    peak memory bounded by the $N \times N$ pair matrices rather than step
    count (`data-raw/store_checks/stream_memory.R`).
  - `export_parquet(fit, output_dir)` writes an existing in-memory `moire_fit`
    to the same layout; exported stores are marked non-resumable
    (`resumable = FALSE`, no checkpoint) and `resume_mcmc()` refuses them.
- Pre-PCR template biomass dropout, informative zero-read loci,
  parasite-density anchoring with per-batch calibration, and density-aware
  false-positive hierarchy (`biomass_dropout`, `parasite_density`, `batch`,
  `include_zero_read_loci`, `locus_failure_rate`, `eps_pos_density`; ADR-0030):
  - Auto-enabled (`biomass_dropout = NULL`) when both read counts
    (`count_observation = TRUE`) and `parasite_density` are supplied (via
    `load_long_form_data(density_col = ..., batch_col = ...)` or directly in
    `run_mcmc()`) and requires both read-count and positive `parasite_density`
    data (`biomass_dropout = FALSE` opts out; `eps_pos_density` works on both
    binary and count data; bit-identical to `moire-v4` when off).
  - Two-factor Poisson capture model (`src/biomass_dropout.h`): optional
    locus-level survival (`include_zero_read_loci = TRUE`) with background
    non-biomass failure floor `locus_failure_rate` (default `0.02`, protecting
    high-density samples against primer/PCR failures or deletions) plus
    conditional allele-level pre-PCR dropout combined with the post-PCR
    reporting floor on the same strain-proportion draw, preserving $O(1)$
    per-locus evaluation for all transmission, frequency, and clone moves.
  - Extends `within_host_sampler = "nuts"` (`src/within_host_nuts.cpp`) to
    4D `(eps_pos, eps_neg, kappa, B)` (read counts + biomass), paired with
    exact conjugate Gibbs for per-batch `biomass_calibration` and
    Schur-complement conjugate
    Gibbs for `eps_pos_density` (`src/observation_state.cpp`), with `"rw"`
    fallbacks.
  - Summarized by `summarize_template_biomass()` and `summarize_fit()`, stored
    in Parquet `samples` / `run_scalars` / `batches` tables and checkpoints,
    and consumed by `phase_samples(..., dropout = TRUE, parasite_density = ...)`.
  - Validated via quadrature parity (`< 1e-7` value, `< 1e-6` partials),
    within-host NUTS FD gradient & potential probes, `sweep_state_probe`,
    `within_chain_threads` & checkpoint/Parquet round-trip bit-identity
    (`tests/testthat/test-biomass-dropout.R`), exact SBC for NUTS & RW +
    Count+Biomass NUTS-vs-RW equivalence
    (`data-raw/biomass_dropout_checks/geweke_biomass.R`), and low-density
    recovery (`data-raw/biomass_dropout_checks/low_density_recovery.R`, ~24–28%
    lower COI MAE; `0.89×–1.28×` baseline runtime under uniform locus efficiency
    and `1.17×–1.48×` under per-locus varying efficiency across $L = 25$–$100$).

## Exploratory

- Post-hoc phasing of within-sample strain proportions from read counts
  (`phase_samples()`; ADR-0026; `src/phased_subset_dp.h`,
  `src/phased_folded_is.h`, `src/phased_rcpp.cpp`, `R/posthoc_phasing.R`):
  post-processing over a fitted `moire_fit` or `moire_store` (leaving
  `run_mcmc()` unchanged). Uses an exact $O(J_l 3^m)$ allele-subset DP (with
  optional Poisson template-scale allelic dropout and exchangeable Pólya-urn
  relatedness `urn_r`) and Helmert-ILR Weyl-cone folded Student-t importance
  sampling with Vehtari PSIS diagnostics and opt-in cohort read-overdispersion
  anchoring (`read_dispersion = "estimate"` or `"auto"`, default `"free"`).
  Awaiting real-amplicon validation. Supersedes the parked "Phased strain
  proportions" entry below; in-MCMC phasing (Stage 6B) is dropped due to
  $O(J_l 3^m)$/$O(J_l 4^m)$ sweep cost and cross-simulator trade-offs.
- Nested outcrosses (`outcross = TRUE`; ADR-0017 step 8): exact probes,
  state probe, Geweke (`|z| <= 2.04`), and planted outcross recovery
  (16/16 chains) pass, awaiting Namibia-scale profiling of its ~4x slowdown.
- Co-transmission model (`co_transmission = TRUE`, $\omega_k$, $\psi$;
  ADR-0009): the `lineage_law` seam is shipped, but $\omega_k$ fails the
  across-locus dispersion check on Namibia and is not combined with clone
  sharing yet.
- Legacy Pólya-urn group table (`group_parents = 0L`, `group_drift_*`;
  ADR-0016): retained as a non-default option for backwards/ablation tests;
  superseded for multi-site related groups by `group_parents = 2L`.

## Parked

- COI-law sensitivity sweep on stored e draws (ADR-0002, ADR-0007).
- ~~Phased strain proportions (build log slice 10, model (c))~~: superseded by
  exploratory post-hoc phasing (`phase_samples()`, ADR-0026).
- Per-allele detection λ = D·c/m (build log slice 10).
- Per-locus pooled ε⁺; per-population ε (ADR-0007; build log §5).
- Hierarchy on λ_k (ADR-0008); concentration hyperprior (ADR-0005);
  ancestral-table hyperprior; conjugate table updates.
- Parallel tempering with K > 1: relabel at swap time?
- Full Namibia at K_max ≥ 20 (K_max = 8 saturated).
- Beta-binomial lineage count for the dispersion misfit (ADR-0012 open
  questions).
- Performance left on the table: binomial-weight recurrence, folding the
  float eCOI sites onto `effective_coi()`.

## Dropped

- K = 1 bit-identity to master 3.7.0 (Jacobian fix, ADR-0005; `std::ranlux24`,
  `130bb8b`).
- eCOI marginal model with an e = 1 atom, and the post-hoc recovery module
  (`history/posthoc-coi-relatedness-recovery.md`; ADR-0002, ADR-0007,
  ADR-0011).
- Restricted-Gibbs split-merge scans (build log §5).
- Surface plus discrete populations in one fit (ADR-0012, rejected).
- Population-group exchange move (`group_exchange`, ADR-0016 ticket 16;
  removed after low acceptance on multi-clone carriers; history preserved
  through `0c395ab`).
- Targeted parallel tempering (`targeted_tempering`, `tempered_samples`,
  ADR-0016 tickets 14–15; removed after 10x cost without resolving
  unlabelled K > 1 home switching; history preserved through `0c395ab`).
- Rank-one continuous spatial surface (`spatial = TRUE`, ADR-0012; removed
  in favour of per-allele `site_field = TRUE` for neutral isolation by
  distance; history preserved through `0c395ab`).
- In-MCMC phased read-count observation model (ADR-0026, Stage 6B): dropped
  due to $O(J_l 3^m\text{–}4^m)$ scaling at $m \ge 5$, trans-dimensional move
  complexity, and regime-dependent accuracy; retained only as post-hoc
  `phase_samples()`.
