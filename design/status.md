# MOIRE-PS status

Where each model feature stands on `moire-ps`, updated 2026-11-29 after the
Paper 1 benchmark (`paper1_v2`, 350/350 arms + 300/300 rich fits) and pre-release
cleanup. Decisions are in `adr/` (indexed in `adr/README.md`); terms in
`../GLOSSARY.md`; "build log" below is `history/moire-ps-build-log.md`. Update
this file when a feature changes state.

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
  (`hierarchical_drift = TRUE`). ADR-0006, amended by ADR-0028 (canonical
  `double` log-space allele frequency state `log_p`, `log_p_anc`, `log_pi` with
  zero `1e-12` simplex floor across SALT, NUTS, site-field, split-merge, SMC,
  and checkpoints). `Chain::update_drift`, `update_drift_hyper`.
- Label kernel chosen per run, Gibbs or Metropolized
  (`label_gibbs_interval = "auto"`). ADR-0003. `decide_label_schedule`.
- Post-hoc relabelling by ECR against a max-posterior pivot. No ADR; build
  log slice 4. `relabel_populations()` in `R/populations.R`.
- COI and relatedness move through effective COI; collapsed mean-COI move.
  ADR-0007. `Chain::update_eff_coi`, `update_mean_coi_collapsed`.
- Weakly informative within-host relatedness prior (`r_alpha = 1`,
  `r_beta = 3`, mean 0.25), replacing master's flat `Beta(1, 1)` prior to
  suppress unidentifiable `r -> 1` COI inflation along the effective-COI
  ridge (ADR-0009; validated across `paper1_v2`).
- Lineage-count law as the within-host seam. ADR-0009. `src/lineage_law.h`.
- Read-count observation model, on when the data carry counts
  (`count_observation = NULL`), dropout from depth (`detection_reads = 20`).
  ADR-0010. `src/count_observation_model.cpp`, `load_long_form_data()`.
- Error-rate priors centred at 0.005 false positives and 0.1 false negatives
  per locus. ADR-0009 postscript; "Error rate priors" in `?run_mcmc`.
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
  `slot_group_limit = 20L`; ADR-0014–0017):
  - Includes parent likeness `h`, clone sides, partial-member descent shares,
    group and outsider origins, reversible kin moves (`kin_table_moves`),
    `group_status`, and `founder_phase`.
  - Validated across exact probes, state probes, Geweke (after `std::ranlux24`
    at `130bb8b`), controlled pedigrees (`ped0c`), 150L stepping-stone gate,
    Namibia slot-cap study (`N = 2,585`, `max_shared_clones = 3/4/5`), and the
    50-field 8-arm Paper 1 benchmark (`paper1_v2`, 26L–150L + reactive 100L).
  - Downstream summaries: `summarize_shared_clones()` and
    `summarize_kin_rates()`.
  - Scoped to `num_populations = 1` or known sites (`population_labels`);
    unlabelled `num_populations > 1` with `group_parents > 0` is refused.
- Per-population mean COI, `population_coi = TRUE`. ADR-0008.
- Low-drift population prior, `max_population_drift` (default 0.99, uncapped).
  ADR-0016.
- Windowed Parquet run store, `run_mcmc(output_dir = ..., window = ...)`
  (ADR-0020; `design/specs/store-layout.md`). Opt-in via `output_dir`; without
  it, `run_mcmc()` returns the unchanged in-memory `moire_fit` and requires no
  Parquet or JSON packages.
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

## Exploratory (Paper 2 — off by default, do not publish in Paper 1)

- Site-field NUTS sampler (`site_field_sampler = "nuts"`, default `"rw"`;
  ADR-0022; `src/block_nuts.h`, `src/helmert_ilr.h`, `src/site_field.cpp`): opt-in
  Hamiltonian transition kernel targeting the same site-field posterior
  (exact reverse-mode gradients through `TransmissionProcess` and
  `UrnFounderLaw`, checkpoint/store bit-identical resumption, Geweke and
  posterior-equivalence verified). Improves hyperparameter and ancestral
  frequency mixing per CPU second substantially while leaving `"rw"` as the
  default pending broader multi-dataset evaluation.
- Co-transmission model (`co_transmission = TRUE`, $\omega_k$, $\psi$;
  ADR-0009): the `lineage_law` seam is shipped, but $\omega_k$ fails the
  across-locus dispersion check on Namibia and is not combined with clone
  sharing yet.
- Nested outcrosses (`outcross = TRUE`; ADR-0017 step 8): exact probes,
  state probe, Geweke (`|z| <= 2.04`), and planted nested-kin recovery
  (16/16 chains) pass, but deferred past Paper 1 pending profiling of its
  ~4x slowdown at Namibia scale.
- Legacy Pólya-urn group table (`group_parents = 0L`, `group_drift_*`;
  ADR-0016): retained as a non-default option for backwards/ablation tests;
  superseded for multi-site related groups by `group_parents = 2L`.
- Helmert-ILR & F-model NUTS frequency/drift sampler (`freq_sampler = "nuts"`,
  default `"salt"`; ADR-0023, amended by ADR-0028): opt-in block-dense NUTS over
  allele-frequency tables, ancestral tables, and F-model drift/hyperparameters
  (including strided non-centered drift-and-table moves) in `src/f_model_nuts.cpp`,
  `src/block_nuts.h`, `src/helmert_ilr.h`, and `src/math_fast.h`. Verified by
  gradient parity, state probes, checkpoint/resume bit-identity, Geweke, and
  `same_posterior`. Under ADR-0028's floor-free log-space state (`log_p`,
  `log_p_anc`), boundary-reflection divergences drop 5×–111× on multi-population
  and high-$A_l$ panels (Zambezi $K = 4$ unlabelled `13.96% -> 0.64%`, Namibia
  $K = 8$ `2.91% -> 0.56%`, Sim $K = 3, A_l = 40$ `18.65% -> 0.87%`, `infeas = 0`
  everywhere), with 2.4×–11.5× higher median allele-frequency ESS/CPU-second than
  SALT; kept opt-in pending broader multi-dataset evaluation.
- Dense-mass NUTS for per-sample read-count observation parameters
  (`within_host_sampler = "nuts"`, default `"rw"`, active only with
  `count_observation = TRUE`; ADR-0024): updates false-positive rate,
  false-negative rate, and within-host evenness jointly per sample with
  zero-allocation 3D NUTS (`src/block_nuts.h`, `src/within_host_nuts.cpp`)
  and keeps the exact conjugate Gibbs update for the evenness hierarchy.
- Exact EGF latent-genotype marginalization (`marginalize_latents = TRUE`;
  ADR-0025): binary observation model only (`count_observation = FALSE`),
  opt-in (`FALSE` default). Analytically sums out all $2^{A_l} - 1$
  non-empty latent genotypes via positive-term EGFs with a power-sum
  formal-`exp` shortcut, inductive cancellation guard, `PowerSumSalt` cache
  in `update_p` and `site_field_sites`, and fixed-founder Gibbs fallback for
  capped $K > 1$ clone groups. Validated against 60-digit arithmetic
  ($\le 4 \times 10^{-15}$), state/label/checkpoint probes, exact-start
  Geweke (including $K = 2, A_l = 24$), and paired `same_posterior` checks;
  delivers faster unlabelled population mixing (`z(pi)` 3.26× ESS/s on
  Zambezi $K = 3$), zero initialization failures on ill-conditioned starts, and exact reverse-mode
  gradients (`log_likelihood_and_grad`), while remaining slower per sweep
  than explicit latent genotypes on routine binary fits (`0.56×–0.87×`).
- Post-hoc phasing of within-sample strain proportions from read counts
  (`phase_samples()`; ADR-0026; `src/phased_subset_dp.h`,
  `src/phased_folded_is.h`, `src/phased_rcpp.cpp`, `R/posthoc_phasing.R`):
  exploratory Paper 2 post-processing over a fitted `moire_fit` or
  `moire_store` (leaving `run_mcmc()` bit-identical). Uses an exact
  $O(J_l 3^m)$ allele-subset DP (with optional Poisson template-scale allelic
  dropout and exchangeable Pólya-urn relatedness `urn_r`) and Helmert-ILR
  Weyl-cone folded Student-t importance sampling with Vehtari PSIS diagnostics
  and opt-in cohort read-overdispersion anchoring (`read_dispersion = "estimate"`
  or `"auto"`, default `"free"`).
  Supersedes the parked "Phased strain proportions" entry below; in-MCMC
  phasing (Stage 6B) is dropped due to $O(J_l 3^m)$/$O(J_l 4^m)$ sweep cost
  and cross-simulator trade-offs.
- Within-chain parallelism (`within_chain_threads = 1L` default; ADR-0027):
  opt-in epoch-safe C++17 `ThreadPool` (`src/thread_pool.h`), counter-based
  SplitMix64 `DetRng` (`src/det_rng.h`), and unified single-kernel per-sample
  and per-locus parallelism across `chain.cpp`, `f_model_nuts.cpp`,
  `site_field.cpp`, and `within_host_nuts.cpp` (with zero move duplication and
  clean pool teardown before R returns so `parallel::mclapply()` forks safely).
  Verified 26/26 bit-identical on the default path (`bit_identity.R`), 100%
  bit-identical across thread counts `1 (DetRng) == 2 == 4 == 8` across all 7
  model regimes, checkpoint/Parquet resume bit-identical at 4 threads, Geweke
  `max |z| <= 2.33` (32 chains × 4,000 sweeps), and `3.9×–7.3×` wall-clock
  speedup at 8 threads on Zambezi plain/F-model/site-field and 150-locus
  read-count NUTS (`1.43×` on `clone_families` paper config due to serial
  slot/family moves, at `1.03×` CPU).

## Parked

- COI-law sensitivity sweep on stored e draws (ADR-0002, ADR-0007).
- ~~Phased strain proportions (build log slice 10, model (c))~~: superseded by
  exploratory post-hoc phasing (`phase_samples()`, ADR-0026).
- Per-allele detection λ = D·c/m (build log slice 10).
- Per-locus pooled ε⁺; per-population ε (ADR-0007; build log §5).
- Hierarchy on λ_k (ADR-0008); concentration hyperprior (ADR-0005);
  ancestral-table hyperprior; non-centred drift move; conjugate table
  updates.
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
  removed pre-Paper 1 after low acceptance on multi-clone carriers; history
  preserved through `0c395ab`).
- Targeted parallel tempering (`targeted_tempering`, `tempered_samples`,
  ADR-0016 tickets 14–15; removed pre-Paper 1 after 10x cost without resolving
  unlabelled K > 1 home switching; history preserved through `0c395ab`).
- Rank-one continuous spatial surface (`spatial = TRUE`, ADR-0012; removed
  pre-Paper 1 in favour of per-allele `site_field = TRUE` for neutral
  isolation by distance; history preserved through `0c395ab`).
- In-MCMC phased read-count observation model (ADR-0026, Stage 6B): dropped
  due to $O(J_l 3^m\text{–}4^m)$ scaling at $m \ge 5$, trans-dimensional move
  complexity, and regime-dependent accuracy; retained only as post-hoc
  `phase_samples()`.
