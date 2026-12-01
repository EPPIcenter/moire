---
status: proposed (exploratory, Paper 2)
date: 2026-12-01
---

# Exploratory post-hoc phasing of within-sample strain proportions from read counts

Supersedes the parked "Phased strain proportions" item in `design/status.md`
(originally noted in `design/history/moire-ps-build-log.md`, slice 10). Extends
ADR-0010 (read-count observation model) without modifying `run_mcmc()`.

## Context

Under MOIRE's shipped read-count observation model (ADR-0010), each sample's
per-locus allele fractions are drawn independently at each locus controlled by
a scalar **within-host evenness** ($\kappa_i$). That model leaves per-strain
proportions unphased across loci: it accounts for minor-allele dropout under a
reporting floor, but it cannot estimate ordered per-sample **strain
proportions** ($p_{i,1} \le \dots \le p_{i,m}$) shared across loci, nor can it
use consistent read-ratio signatures across loci to separate low-abundance
minor strains from sequencing contamination.

At the same time, joint in-MCMC phasing inside `run_mcmc()` (Stage 6B) would
require evaluating a per-sample allele-subset dynamic program at every HMC/MCMC
step across all samples and loci, coupling per-sample strain proportions to
allele-frequency updates and label moves. The cost scales as $O(J_l 3^m)$ per
locus without dropout and $O(J_l 4^m)$ with allelic dropout, which is
prohibitive for routine large-cohort MCMC sweeps and unnecessary when a MOIRE
fit already supplies well-calibrated population allele frequencies and COI
rates.

## Decision

Add an exploratory Paper 2 post-processing function `phase_samples()`
(`R/posthoc_phasing.R`, backed by strict C++17 headers `src/phased_subset_dp.h`,
`src/phased_folded_is.h`, and Rcpp bindings `src/phased_rcpp.cpp`) that takes
a completed `moire_fit` or `moire_store` (or standalone `allele_freqs`) and
infers per-sample ordered strain proportions, importance-sampling estimates of
per-COI marginal log-likelihoods, and COI posterior weights:

1. **Exact allele-subset dynamic program (`src/phased_subset_dp.h`).**
   Conditional on strain proportions $p$, **read overdispersion**
   ($\phi_{\mathrm{read}}$, distinct from MOIRE's within-host evenness
   $\kappa_i$), sequencing contamination rate $\varepsilon$, and optional
   **template scale** ($B_{\mathrm{tpl}}$) and **urn relatedness**
   ($r_{\mathrm{urn}}$), each locus marginalizes all $A_l^m$ ordered
   strain-to-allele assignments in exact $O(J_l 3^m)$ time (where $J_l$ is the
   number of positive-read alleles at locus $l$), with reverse-mode analytic
   gradients for all continuous parameters.
   - **Template-scale allelic dropout (`dropout = TRUE`)**: models per-strain
     input template counts as $\mathrm{Poisson}(B_{\mathrm{tpl}} \eta_l p_k)$,
     prunes mandatory survivors ($\lambda_k > 45$, dropout probability
     $< 3 \times 10^{-20}$), sums over remaining non-empty survivor masks with
     effective concentration
     $\phi_{\mathrm{eff}} = \phi_{\mathrm{read}} W / (\phi_{\mathrm{read}} + W + 1)$,
     and optionally retains zero-read missing loci (`include_zero_read_loci = TRUE`)
     contributing $-B_{\mathrm{tpl}} \eta_l$.
   - **Mode COI caps**: enforced at every R and C++ boundary at `max_coi <= 12L`
     when `dropout = FALSE` and `max_coi <= 8L` when `dropout = TRUE`, with
     `p_at_max_coi` reported per sample as a truncation diagnostic.
   - **Exchangeable Pólya-urn relatedness (`relatedness = TRUE`, `urn_r`)**:
     assigns exchangeable partition weights factorizing cleanly across alleles
     inside the subset DP. At $m = 2$ this coincides identically with MOIRE's
     constant-$r$ **relatedness** law ($P(A_1 = A_2) = r + (1 - r)\sum_a p_a^2$).
     At $m \ge 3$, strain $k$'s conditional sharing probability is
     $(k - 1) r_{\mathrm{urn}} / (1 - r_{\mathrm{urn}} + (k - 1) r_{\mathrm{urn}})$,
     which differs from MOIRE's $d = 1 + \mathrm{Binom}(m - 1, 1 - r)$
     lineage-count law. The parameter is explicitly named `urn_r` (never
     conflated with MOIRE's `relatedness` or used in MOIRE's effective-COI
     formula).

2. **Helmert-ILR Weyl-cone folded Student-t importance sampling
   (`src/phased_folded_is.h`).**
   Strain proportions are mapped into unconstrained isometric Helmert ILR
   coordinates under a permutation-invariant prior (`"logistic_normal"`,
   default $\sigma_w = 1.25$, or `"dirichlet"`). Multi-start dense BFGS finds
   modes in the fundamental Weyl cone $\mathcal{F}_{S_m}$; adjacent-swap
   Mahalanobis distances detect local tie stabilizers $H_c \le S_m$ (such as
   equal-$p$ clusters) and construct $H_c$-Reynolds-averaged heavy-tailed
   Student-$t_4$ mixture proposals (matching the `log_disp_df = 4` prior tail
   so proposal tails cover the prior) folded onto $\mathcal{F}_{S_m}$ with exact
   $O(n_{\mathrm{modes}})$ mixture density evaluation, Vehtari (2024) PSIS
   $\hat{k}$ diagnostics with adaptive doubling, and systematic SIR resampling.
   - **Proper target density**: all unconstrained coordinates are evaluated
     without clamping before prior or likelihood evaluation (returning
     $-\infty$ outside $[-300, 300]$ and using cancellation-free Stirling
     residuals from `src/math_fast.h`), guaranteeing strict integrability.
   - **Strict C++17, fork safety, and exception safety**: portable C++17 bit
     helpers (matching `DESCRIPTION` and `src/Makevars`), explicit per-thread
     `DpScratch` workspaces (zero non-trivial `thread_local` objects), a
     `ScopedThreadPool` that joins on scope exit (fork-safe across
     `parallel::mclapply`) with constructor rollback and an epoch-safe
     exception barrier, and `Rcpp::checkUserInterrupt()` checked on the main
     thread between sample batches. Results are bitwise identical across
     `num_threads`.

3. **Sample-independent default (`read_dispersion = "free"`) and opt-in cohort anchoring (`"estimate"` / `"auto"`).**
   By default (`read_dispersion = "free"`), each sample estimates its own
   scalar $\log \phi_{\mathrm{read}}$ under `log_read_dispersion_prior`, so
   each sample's posterior depends only on that sample's data. When
   `dropout = TRUE`, jointly estimating free per-sample
   $(\log B_{\mathrm{tpl}}, \log \phi_{\mathrm{read}})$ introduces a hyperbolic
   ridge through $\phi_{\mathrm{eff}} = \phi_{\mathrm{read}} W / (\phi_{\mathrm{read}} + W + 1)$
   that lowers IS tail pass rates (PSIS $\hat{k} < 0.70$ around 52–56%).
   Opting into `read_dispersion = "estimate"` (or `"auto"`, which selects
   `"estimate"` when `dropout = TRUE` and `length(samples) >= 2`) runs a fast
   two-pass non-oracle Pass 1 without dropout across multi-allelic samples and
   anchors a panel-wide $\hat{\phi}_{\mathrm{read}}$ at the 75th percentile of
   Pass-1 polyclonal posterior medians. Because `"estimate"` / `"auto"` pool
   information across the selected cohort, each sample's result depends on
   which other samples are passed in `samples`, and trades higher PSIS pass
   rates against a modest COI-RMSE penalty on simulated phased cohorts (see
   benchmark below). Users can also pass a fixed positive scalar or per-locus
   vector.

4. **Plug-in allele-frequency consumption (`af_mode`).**
   `af_mode = "mean"` (default) plugs in each sample's membership-weighted
   posterior mean allele frequencies from `fit`. `af_mode = "draws"` averages
   marginal likelihoods via log-mean-exp across `n_af_draws` thinned posterior
   draws and propagates both within-draw IS variance and across-draw variance
   into `log_z_se` (a leave-one-in plug-in approximation rather than a joint
   posterior). `phase_samples()` does not alter `run_mcmc()`, leaving all
   default MOIRE MCMC runs bit-identical.

## Alternatives Considered and Dropped

- **Stage 6B (in-MCMC phased read-count likelihood inside `run_mcmc()`):**
  Dropped / not pursued. Even with $O(J_l 3^m)$ DP optimization, per-sweep
  cost rises rapidly for $m \ge 5$ (and $O(J_l 4^m)$ with dropout), requires
  new reversible-jump or trans-dimensional COI moves over strain proportions,
  and only outperforms MOIRE's unphased read-count model when strain
  proportions are genuinely shared across loci (see the 2×2 cross-simulator
  benchmark below). Keeping phasing as an opt-in post-hoc tool preserves
  MOIRE's speed, bit-identity, and robustness across both phased and unphased
  regimes.

## Validation (2026-12-01)

### Exactness, Numerical & Safety Gates (`tests/testthat/test-phased-folded-is.R`)
- **DP brute-force parity**: $\le 10^{-10}$ max absolute error vs exact $A_l^m$
  and $\sum_S A_l^{|S|}$ enumeration across $m = 1..4$ for classical,
  template-scale dropout, Pólya-urn relatedness, and combined dropout +
  urn-relatedness modes; exact `urn_r = 0` reduction and high-template limit.
- **Analytic gradients**: $\le 10^{-7}$ relative error vs central finite
  differences across $(p, \phi_{\mathrm{read}}, \varepsilon, B_{\mathrm{tpl}}, r_{\mathrm{urn}})$
  and $\le 10^{-6}$ on unconstrained target `grad_u`.
- **Proper target tails**: `log_post` decreases strictly monotonically across
  `log_read_disp = 15, 25, 60` and `log_template_scale = 25, 40, 80` and
  returns `-Inf` beyond `|x| > 300`.
- **Folded-IS quadrature parity**: `log_z` agrees with deterministic numerical
  grid quadrature at $m = 2$ (1D ILR) and $m = 3$ (2D ILR, both unbalanced and
  equal-$p$ tie with `stabilizer_order = 6`) within $< 0.032$ nats ($\le 1.4$ SE).
- **Determinism, thread pool & fork safety**: bitwise identical across
  `num_threads = 1, 2, 4`; `ScopedThreadPool` stress-tested on alternating
  batch sizes (`1, 2, 64, ...`) and worker exceptions; verified across
  `parallel::mclapply()`, `moire_fit`, `moire_store`, and multi-population fits.
- **Bit-identity**: `data-raw/profiling/bit_identity.R` confirms 100%
  bit-identical `run_mcmc()` output vs `11d6c1c`.

### Fair 2×2 Cross-Simulator Benchmark (2026-12-01, `-O2`, 3 Replicates, Known Site Labels)

Run via `data-raw/phased_read_counts/benchmark.R` (48 samples × 30 loci × 8
alleles, 2 known sites passed as `population_labels = tr$pop`, `drift = 0.15`,
`num_threads = 4`, reporting `mean [min, max]` across 3 replicates). MOIRE
unphased fits ran single chains (`400` burn-in + `400` draws) with known site
labels and no convergence check; `phase_samples` consumes only MOIRE's fitted
allele frequencies and fitted COI rate (no ground-truth `coi_rate` or
`read_dispersion`). Both models are evaluated on MAP COI exact accuracy and
posterior-mean COI RMSE.

| Simulator | Model | MAP COI Acc | Mean COI RMSE | Minor Prop RMSE | `urn_r` MAE | PSIS $\hat{k} < 0.7$ (%) | Median $\hat{k}$ | ms / sample | Est. $\hat{\phi}_{\mathrm{read}}$ |
|---|---|---|---|---|---|---|---|---|---|
| Sim A (Phased) | MOIRE unphased (`max_coi=5`) | 0.465 [0.458, 0.479] | 0.962 [0.930, 0.984] | — | — | — | — | 111.3 [109.7, 113.2] | — |
| Sim A (Phased) | MOIRE unphased (`max_coi=20`) | 0.451 [0.438, 0.479] | 1.098 [1.026, 1.194] | — | — | — | — | 124.2 [119.9, 130.1] | — |
| Sim A (Phased) | `phase_samples` rel-only (`free`) | 0.771 [0.667, 0.854] | 0.533 [0.513, 0.550] | 0.0828 [0.0737, 0.0890] | 0.111 [0.099, 0.123] | 85.4 [79.2, 89.6] | 0.491 [0.471, 0.527] | 107.9 [106.2, 109.1] | — |
| Sim A (Phased) | `phase_samples` drop+rel (`free`) | 0.722 [0.646, 0.833] | 0.587 [0.567, 0.618] | 0.0772 [0.0701, 0.0842] | 0.127 [0.121, 0.135] | 56.2 [54.2, 58.3] | 0.682 [0.680, 0.684] | 518.7 [466.7, 565.2] | — |
| Sim A (Phased) | `phase_samples` drop+rel (`auto`/`est`) | 0.715 [0.667, 0.771] | 0.648 [0.637, 0.656] | 0.0651 [0.0512, 0.0770] | 0.122 [0.121, 0.124] | 84.0 [77.1, 89.6] | 0.540 [0.507, 0.561] | 449.7 [424.6, 478.6] | 86.4 [81.3, 89.4] |
| Sim B (Unphased) | MOIRE unphased (`max_coi=5`) | 0.910 [0.896, 0.917] | 0.262 [0.243, 0.284] | — | — | — | — | 88.4 [84.2, 92.0] | — |
| Sim B (Unphased) | MOIRE unphased (`max_coi=20`) | 0.917 [0.875, 0.938] | 0.259 [0.228, 0.305] | — | — | — | — | 97.8 [96.2, 99.6] | — |
| Sim B (Unphased) | `phase_samples` rel-only (`free`) | 0.875 [0.854, 0.917] | 0.357 [0.309, 0.410] | — | — | 88.2 [79.2, 95.8] | 0.538 [0.514, 0.550] | 81.4 [78.0, 87.2] | — |
| Sim B (Unphased) | `phase_samples` drop+rel (`free`) | 0.875 [0.812, 0.917] | 0.357 [0.284, 0.468] | — | — | 52.1 [45.8, 56.2] | 0.710 [0.667, 0.785] | 465.4 [439.6, 479.5] | — |
| Sim B (Unphased) | `phase_samples` drop+rel (`auto`/`est`) | 0.882 [0.875, 0.896] | 0.329 [0.255, 0.388] | — | — | 79.2 [72.9, 89.6] | 0.553 [0.455, 0.644] | 404.4 [353.4, 445.3] | 6.8 [5.3, 9.6] |

### Proportion-Prior Sensitivity Check (Single Replicate, Sim A Rep 1, `drop+rel`, `auto`/`est`)

Single-replicate, single-seed check illustrating sensitivity of Bayes-factor
COI weights to the proportion prior (COI RMSE ranges from `0.540` to `0.797`
across priors; tighter priors `logistic_normal(0.75)` and `dirichlet(2.0)`
outperform the broader default `logistic_normal(1.25)` on this cohort):

| Prior | Param | MAP COI Acc | Mean COI RMSE | Minor Prop RMSE | `urn_r` MAE | PSIS $\hat{k} < 0.7$ (%) | Median $\hat{k}$ |
|---|---|---|---|---|---|---|---|
| `logistic_normal` | 0.75 | 0.708 | 0.561 | 0.0605 | 0.121 | 79.2 | 0.597 |
| `logistic_normal` | 1.25 | 0.667 | 0.660 | 0.0757 | 0.124 | 75.0 | 0.598 |
| `logistic_normal` | 2.00 | 0.625 | 0.797 | 0.0984 | 0.128 | 72.9 | 0.595 |
| `dirichlet` | 0.50 | 0.625 | 0.791 | 0.0934 | 0.125 | 75.0 | 0.624 |
| `dirichlet` | 1.00 | 0.667 | 0.622 | 0.0760 | 0.127 | 72.9 | 0.627 |
| `dirichlet` | 2.00 | 0.729 | 0.540 | 0.0608 | 0.125 | 81.2 | 0.622 |

## Consequences

- `phase_samples()` is available as an exploratory Paper 2 post-hoc tool over
  `moire_fit` and `moire_store`, with strict C++17 parity and zero impact on
  `run_mcmc()`.
- Each observation model wins on its own generative regime: `phase_samples()`
  gains substantial COI and minor-strain accuracy when strain proportions are
  shared across loci (Sim A), whereas MOIRE's unphased read-count model remains
  stronger when per-locus read fractions vary independently (Sim B).
- On Sim A, the no-dropout variant (`rel-only`, `free`) achieves the lowest
  COI RMSE (`0.533`) and highest MAP accuracy (`0.771`, PSIS $\hat{k} < 0.70$
  = `85.4%`). Under `dropout = TRUE`, cohort anchoring (`read_dispersion = "estimate"`)
  substantially improves PSIS $\hat{k} < 0.70$ pass rates (Sim A: `56.2% → 84.0%`;
  Sim B: `52.1% → 79.2%`) and cuts Sim A minor-proportion RMSE (`0.0772 → 0.0651`),
  while Sim B COI RMSE is mixed across replicates (mean `0.357 → 0.329`, with
  overlapping ranges and rep 2 rising `0.284 → 0.344`), Sim A posterior-mean COI
  RMSE rises in all three replicates (`0.587 → 0.648`), and each sample's
  estimate becomes coupled to the cohort passed in `samples`. For that reason
  `"free"` remains the default and `"estimate"` / `"auto"` are opt-in.
- Real-data validation (comparing phased vs unphased read-count fits on field
  amplicon panels) remains Paper 2 follow-up work before promotion out of
  exploratory status.
