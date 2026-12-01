---
status: accepted (amended by ADR-0029: promoted to default)
date: 2026-11-30
---

# Opt-in dense-mass NUTS for per-sample read-count observation parameters

Extends ADR-0010 (read-count observation model).

## Context

Under the read-count observation model (ADR-0010), each sample carries three
strongly coupled continuous observation parameters: its **false-positive rate**
($\epsilon^+_i$), its assay **false-negative rate** ($\epsilon^-_i$), and its
**within-host evenness** ($\kappa_i$). Under the default random-walk updates
(`update_eps_neg`, `update_eps_pos`, `update_kappa`), each parameter moves
one-at-a-time and rebuilds the full per-sample observation cache on every
proposal. Along the ridge where low evenness and high false-negative rate trade
off against unreported alleles, coordinate-wise random-walk proposals mix slowly
and spend most of their time rebuilding the cache table.

## Decision

Add an opt-in transition kernel `within_host_sampler = "nuts"` (default `"rw"`,
active only under `count_observation = TRUE`) that replaces the three
per-sample coordinate random-walk updates with a single 3D dense-mass dynamic
multinomial No-U-Turn Sampler (NUTS) update per sample on
$(\operatorname{logit}\epsilon^+_i, \operatorname{logit}\epsilon^-_i, \log\kappa_i)$,
followed by MOIRE's existing exact conjugate Gibbs update
(`Chain::update_kappa_hyper()`) for the within-host evenness hierarchy
$(\mu_\kappa, \sigma_\kappa)$:

1. **Analytic gradient and deduplicated evaluation cache
   (`src/count_observation_model.cpp`).** `CountObservationModel::prepare_eval_cache()`
   summarizes each sample's non-missing loci once per sweep into sufficient
   counts `(tp, fn, tn, fp, reported)` and deduplicated `(tau, size)` floor
   pairs. `log_likelihood_and_grad()` computes the Dirichlet-Multinomial count
   log-likelihood and exact `digamma` derivatives in double precision (using
   paired `lgamma` differences to avoid depth cancellation) alongside central
   finite-difference derivatives of the incomplete beta tails `ibeta`/`ibetac`
   over the small deduplicated table (gradient parity $\le 10^{-7}$ against
   central finite differences).
2. **Zero-allocation dense-mass NUTS (`src/block_nuts.h`).** Each sample owns
   a 3D `BlockNutsState` with Hoffman–Gelman dual averaging, a three-phase
   expanding Welford dense mass matrix, and preallocated tree scratch storage
   (`BlockNutsScratch::tree_pool`) so leapfrog leaves perform zero heap
   allocations. Adaptation is strictly frozen at `iteration >= burnin`, and all
   `BlockNutsState` fields are serialized in `src/checkpoint.cpp` /
   `src/state_io.h` for exact Window-grid checkpoint/resume parity.
3. **Exact open-bound potential guard, defensive write-back, and diagnostics.**
   `count_sample_potential_and_grad()` returns $+\infty$ whenever the
   `float`-rounded false-positive rate, false-negative rate, or within-host
   evenness hits its open boundary; enforcing this inside the Hamiltonian
   potential makes the NUTS transition kernel exact on the `float`-representable
   domain. The matching check in `update_within_host_count_nuts()` before
   writing back into `float` chain state is purely defensive. Non-finite starts
   are counted across both burn-in and sampling in `infeasible_starts` and
   exposed alongside post-burn-in divergences, `burnin_divergences`,
   `max_depth_hits`, mean leapfrog steps, and step sizes in
   `chain$within_host_nuts_diagnostics$count_sample`.
4. **Burn-in sync for `update_samples` proposal scales.** Because
   `update_eps_pos()` and `update_eps_neg()` do not run when
   `within_host_sampler = "nuts"`, `update_within_host_count_nuts()` syncs
   `Chain::eps_pos_var[i]` and `Chain::eps_neg_var[i]` (used as logit-scale
   proposal SDs by `Chain::update_samples()`) from the adapted diagonal of the
   NUTS inverse mass matrix ($\sqrt{\Sigma_{00}}, \sqrt{\Sigma_{11}}$, clamped
   to $[0.01, 5.0]$) during `iteration < burnin`, and leaves them strictly
   frozen for `iteration >= burnin`.
5. **Bit-identical default.** When `within_host_sampler = "rw"` (default) or
   when `count_observation = FALSE`, none of the NUTS paths execute and chains
   remain bit-identical to pre-ADR-0024 builds.

## Alternatives Considered and Ruled Out

1. **2D NUTS for $(\mu_\kappa, \log\sigma_\kappa)$**: Ruled out. MOIRE already
   has an exact conjugate Normal / Inverse-Gamma Gibbs update
   (`Chain::update_kappa_hyper()`), which draws from the exact full conditional
   in $O(N)$ time with zero autocorrelation conditional on $\kappa$ and zero
   tuning state. Keeping `update_kappa_hyper()` avoids unnecessary
   hyperparameter state and diagnostics.
2. **4D per-sample NUTS adding effective COI $e_i$**: Ruled out. Conditioned on
   the sample's latent genotypes $g_{i,\cdot}$, $(\epsilon^+_i, \epsilon^-_i, \kappa_i)$
   and $e_i$ are strictly conditionally independent (`max_latent` depends only
   on the observed data's `max_reported[i]`, not on $m_i$). Moreover, under the
   relatedness prior, `eff_coi_log_marginal(e)` has a jump discontinuity at
   every integer $e = 2, 3, \dots$, which doubled leapfrog evaluations per
   sweep (`5.5 -> 11.9`) and reduced ESS/CPU-second across all observation and
   hyperparameter coordinates relative to 3D NUTS.
3. **Collapsed $(K+1)$-D NUTS for co-transmission $(\omega_1, \dots, \omega_K, \psi)$**:
   Ruled out. Although the analytic derivative of `jb_log_marginal` passed
   gradient parity ($\le 3.1 \times 10^{-8}$) and 16-chain Geweke ($|z| \le 0.65$)
   with zero divergences, MOIRE's existing hand-crafted co-transmission moves
   (collapsed Metropolis–Hastings + Beta Gibbs for $\omega_k$, collapsed
   $\omega\psi = \text{const}$ ridge move + exact cached logit slice for $\psi$)
   already mix $(\omega, \psi \mid g, p, \lambda)$ near conditional
   independence in 1–2 evaluations per sweep. The residual autocorrelation is
   driven by outer Gibbs coupling to latent genotypes and COI, so paying
   3.7–6.6 full-cohort leapfrog evaluations per sweep slowed sweeps
   1.57×–2.13× and dropped net ESS/CPU-second to 0.41×–0.90× of `"rw"`.

## Consequences

- **Validation (2026-11-30, `data-raw/count_vs_binary/geweke_within_host_nuts.R`).**
  - With-data successive-conditional Geweke in the negligible-tilt regime
    (`temp = 1`, `detection_reads = 0`, `detection_floor = 0.005`, depth `2000`,
    $\tau D = 10, \kappa \approx 2$, where the product-of-marginals clear
    probability matches the joint to $< 10^{-3}$; 64 chains × 6,000 sweeps,
    4,608,000 NUTS transitions): `max |z_prior| = 2.01 < 3.5` across
    `mean_coi`, `mean_eps_pos`, `mean_eps_neg`, `kappa_mu`, `kappa_sigma`, and
    `mean_log_kappa` (`1` divergence, `0.00002%`, `0` infeasible starts; paired
    NUTS vs RW `max |z| = 1.18`). Low-$\kappa$ / `detection_reads = 20`
    truncation is gated via Part 3 fixed-data parity below.
  - Planted-error sensitivity arm (`drop_logit_jacobian = TRUE`, omitting the
    `logit` Jacobian on $\epsilon^-_i$, 16 chains × 3,000 sweeps):
    `z_eps_neg = -170.66`.
  - Fixed-data posterior parity at `detection_reads = 20`
    (`detection_floor = 0.01`, $N = 16, L = 12, A = 6$, 16 chains × 3,000 draws
    per arm): cohort `max |z| = 1.77 < 3.5`, per-sample `max |z| = 3.03 < 3.5`
    across all 64 `(coi, eps_pos, eps_neg, log_kappa)` coordinates.
- **Benchmarking (2026-11-30, `data-raw/profiling/within_host_nuts_bench.R`,
  `-O2`, 4 chains × 600 burn-in + 1,200 draws per replicate).**
  - **Suite 1A (default priors, $N = 60, L = 40, A = 8, \kappa = 0.5$, depth
    300–2,500, 3 replicates):** NUTS runs ~10% faster per sweep than RW
    (`99.5` vs `110.6` CPU-s; `0.0059%–0.0094%` divergences, `0` infeasible
    starts, mean `5.50` leapfrog steps) and improves ESS/CPU-s across every
    monitored metric: $\kappa$ min/p10/med `1.96× / 2.54× / 3.44×`,
    $\epsilon^-$ `6.01× / 5.20× / 5.31×`, $\epsilon^+$ `5.67× / 6.46× / 6.57×`,
    per-sample COI (non-degenerate samples) `1.79× / 1.64× / 1.20×`,
    $\mu_\kappa$ `3.23×`, $\sigma_\kappa$ `2.60×`, `llik` `1.80×`, and
    `mean_coi` `1.14×`. Syncing `eps_pos_var` / `eps_neg_var` from NUTS's
    adapted posterior SDs (`1.24 / 0.33` vs RW's 1D-tuned `7.11 / 1.87`) raises
    `Chain::update_samples()` acceptance from `0.68%` to `5.38%` (`7.89×`).
  - **Suite 1B (weak `Beta(1,1)` error priors, low depth 100–500,
    $\kappa = 0.3$, $N = 60, L = 40, A = 8$, 3 replicates):** NUTS runs with
    ~4% CPU overhead (`116.2` vs `111.2` CPU-s; `0.0003%–0.0014%` divergences,
    `0` infeasible starts, mean `5.72` leapfrog steps) and delivers
    $\kappa$ min/p10/med `1.76× / 1.84× / 2.54×`, $\epsilon^-$
    `1.53× / 1.77× / 2.40×`, $\epsilon^+$ `1.19× / 1.89× / 1.98×`, per-sample
    COI `1.25× / 1.29× / 0.93×`, $\mu_\kappa$ `1.55×`, $\sigma_\kappa$ `1.84×`,
    `llik` `1.24×`, and `mean_coi` `0.90×`, while raising `update_samples()`
    acceptance from `0.65%` to `4.38%` (`6.70×`; adapted SDs `1.12 / 1.42` vs
    RW's `4.99 / 7.00`).
  - **Suite 1C (parallel tempering, `pt_chains = 4`, $N = 60, L = 40, A = 8,
    \kappa = 0.5$, 1 replicate):** NUTS is ~2% faster (`516.5` vs `528.0`
    CPU-s; `0.0097%` divergences, `0` infeasible starts, mean `5.51` leapfrog
    steps) with $\kappa$ `1.56× / 2.36× / 3.94×`, $\epsilon^-$
    `6.21× / 5.39× / 4.78×`, $\epsilon^+$ `4.81× / 6.00× / 6.46×`,
    `update_samples()` acceptance `7.89×` (`0.69%` to `5.48%`), COI med
    `1.06×` (`min/p10` `0.52× / 0.74×` on 1 replicate), $\mu_\kappa$ `2.55×`,
    $\sigma_\kappa$ `2.81×`, `llik` `1.13×`, and `mean_coi` `1.13×`.
  - **Suite 1D (150-locus panel, $N = 60, L = 150, A = 8, \kappa = 0.5$, depth
    300–2,500, 1 replicate):** NUTS is ~15% faster per sweep (`345.6` vs
    `404.7` CPU-s; `0.0194%` divergences, `0` infeasible starts, mean `5.49`
    leapfrog steps) with $\kappa$ `2.20× / 2.49× / 3.04×`, $\epsilon^-$
    `4.97× / 5.29× / 5.11×`, $\epsilon^+$ `4.90× / 5.15× / 6.03×`, per-sample
    COI `1.26× / 6.63× / 1.41×`, `update_samples()` acceptance `7.34×`
    (`0.33%` to `2.45%`; adapted SDs `1.21 / 0.32` vs RW's `6.64 / 1.80`),
    $\mu_\kappa$ `2.45×`, $\sigma_\kappa$ `3.87×`, `llik` `2.23×`, and
    `mean_coi` `0.86×`.
- The option remains opt-in (`within_host_sampler = "rw"` default) while
  real-data amplicon panels and store diagnostics are gathered; promoting it to
  default for `count_observation = TRUE` requires a separate decision.
