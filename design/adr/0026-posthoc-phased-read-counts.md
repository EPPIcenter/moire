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
   Student-$t_7$ mixture proposals folded onto $\mathcal{F}_{S_m}$ with exact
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
     `parallel::mclapply`) with an epoch-safe exception barrier, and
     `Rcpp::checkUserInterrupt()` checked on the main thread between sample
     batches. Results are bitwise identical across `num_threads`.

3. **Non-oracle cohort read-overdispersion anchoring (`read_dispersion = "auto"`).**
   When `dropout = TRUE`, jointly estimating free per-sample
   $(\log B_{\mathrm{tpl}}, \log \phi_{\mathrm{read}})$ produces a hyperbolic
   ridge through $\phi_{\mathrm{eff}} = \phi_{\mathrm{read}} W / (\phi_{\mathrm{read}} + W + 1)$
   that degrades IS tail behavior (PSIS $\hat{k} < 0.70$ drops to ~59%). Under
   `read_dispersion = "auto"` (the default), cohorts with `dropout = TRUE` and
   $\ge 2$ samples run a fast non-oracle Pass 1 without dropout across
   multi-allelic samples and anchor a panel-wide $\hat{\phi}_{\mathrm{read}}$
   at the 75th percentile of Pass-1 polyclonal posterior medians (isolating
   high-template samples from low-template attenuation), breaking the ridge
   without any oracle input. Users can also pass `"free"`, `"estimate"`, or a
   fixed positive scalar/per-locus vector.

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

### Fair 2×2 Cross-Simulator Benchmark (2026-12-01, `-O2`, 3 Replicates, Zero Oracle Inputs)

Run via `data-raw/phased_read_counts/benchmark.R` (48 samples × 30 loci × 8
alleles, 2 populations, `drift = 0.15`, `num_threads = 4`, reporting
`mean [min, max]` across 3 replicates). Both MOIRE unphased and `phase_samples`
are evaluated on MAP COI exact accuracy and posterior-mean COI RMSE;
`phase_samples` consumes only MOIRE's fitted allele frequencies and fitted
COI rate (`read_dispersion = "auto"` estimates panel dispersion from data).

| Simulator | Model | MAP COI Acc | Mean COI RMSE | Minor Prop RMSE | `urn_r` MAE | PSIS $\hat{k} < 0.7$ (%) | Median $\hat{k}$ | ms / sample | Est. $\hat{\phi}_{\mathrm{read}}$ |
|---|---|---|---|---|---|---|---|---|---|
| Sim A (Phased) | MOIRE unphased (`max_coi=5`) | 0.465 [0.458, 0.479] | 0.962 [0.930, 0.984] | — | — | — | — | 101.3 [98.6, 103.6] | — |
| Sim A (Phased) | MOIRE unphased (`max_coi=20`) | 0.451 [0.438, 0.479] | 1.098 [1.026, 1.194] | — | — | — | — | 110.6 [106.4, 113.8] | — |
| Sim A (Phased) | `phase_samples` rel-only (`free`) | 0.771 [0.688, 0.854] | 0.538 [0.516, 0.550] | 0.0826 [0.0756, 0.0885] | 0.108 [0.096, 0.116] | 78.5 [75.0, 83.3] | 0.530 [0.494, 0.551] | 104.2 [100.4, 109.1] | — |
| Sim A (Phased) | `phase_samples` drop+rel (`free`) | 0.750 [0.729, 0.792] | 0.587 [0.560, 0.618] | 0.0748 [0.0715, 0.0771] | 0.124 [0.117, 0.130] | 59.0 [58.3, 60.4] | 0.678 [0.674, 0.686] | 477.3 [431.8, 504.6] | — |
| Sim A (Phased) | `phase_samples` drop+rel (`auto`) | 0.722 [0.667, 0.792] | 0.647 [0.628, 0.659] | 0.0647 [0.0516, 0.0759] | 0.120 [0.117, 0.123] | 74.3 [64.6, 83.3] | 0.576 [0.561, 0.600] | 446.5 [422.9, 493.3] | 83.1 [80.2, 86.4] |
| Sim B (Unphased) | MOIRE unphased (`max_coi=5`) | 0.910 [0.896, 0.917] | 0.262 [0.243, 0.284] | — | — | — | — | 82.1 [78.8, 86.6] | — |
| Sim B (Unphased) | MOIRE unphased (`max_coi=20`) | 0.917 [0.875, 0.938] | 0.259 [0.228, 0.305] | — | — | — | — | 88.1 [84.2, 92.6] | — |
| Sim B (Unphased) | `phase_samples` rel-only (`free`) | 0.875 [0.854, 0.917] | 0.360 [0.310, 0.418] | — | — | 86.8 [77.1, 95.8] | 0.574 [0.548, 0.591] | 79.8 [75.5, 85.5] | — |
| Sim B (Unphased) | `phase_samples` drop+rel (`auto`) | 0.896 [0.875, 0.917] | 0.333 [0.253, 0.389] | — | — | 72.9 [68.8, 79.2] | 0.515 [0.348, 0.681] | 391.3 [363.5, 421.9] | 7.0 [5.6, 9.1] |

### Proportion-Prior Sensitivity Check (Sim A Rep 1, `drop+rel`, `read_dispersion = "auto"`)

| Prior | Param | MAP COI Acc | Mean COI RMSE | Minor Prop RMSE | `urn_r` MAE | PSIS $\hat{k} < 0.7$ (%) | Median $\hat{k}$ |
|---|---|---|---|---|---|---|---|
| `logistic_normal` | 0.75 | 0.708 | 0.560 | 0.0633 | 0.125 | 79.2 | 0.595 |
| `logistic_normal` | 1.25 | 0.708 | 0.651 | 0.0769 | 0.121 | 75.0 | 0.641 |
| `logistic_normal` | 2.00 | 0.667 | 0.770 | 0.0909 | 0.120 | 68.8 | 0.606 |
| `dirichlet` | 0.50 | 0.646 | 0.790 | 0.0930 | 0.119 | 72.9 | 0.635 |
| `dirichlet` | 1.00 | 0.646 | 0.622 | 0.0855 | 0.120 | 66.7 | 0.587 |
| `dirichlet` | 2.00 | 0.729 | 0.539 | 0.0621 | 0.123 | 79.2 | 0.613 |

## Consequences

- `phase_samples()` is available as an exploratory Paper 2 post-hoc tool over
  `moire_fit` and `moire_store`, with strict C++17 parity and zero impact on
  `run_mcmc()`.
- Each observation model wins on its own generative regime: `phase_samples()`
  gains substantial COI and minor-strain accuracy when strain proportions are
  shared across loci (Sim A), whereas MOIRE's unphased read-count model remains
  stronger when per-locus read fractions vary independently (Sim B).
- Non-oracle cohort anchoring (`read_dispersion = "auto"`) raises dropout PSIS
  $\hat{k} < 0.70$ pass rates from 59.0% to 74.3% and improves minor-proportion
  RMSE from 0.0748 to 0.0647 without oracle inputs.
- Real-data validation (comparing phased vs unphased read-count fits on field
  amplicon panels) remains Paper 2 follow-up work before promotion out of
  exploratory status.
