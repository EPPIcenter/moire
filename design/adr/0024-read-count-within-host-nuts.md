---
status: proposed (opt-in exploratory)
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
proposal. Along the ridge where low evenness and high assay dropout trade off
against unreported alleles, coordinate-wise random-walk proposals mix slowly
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
3. **Strict float write-back guard and diagnostics.** Before committing a NUTS
   proposal back into `float` chain state, `update_within_host_count_nuts()`
   verifies that the float-rounded false-positive rate, false-negative rate,
   and within-host evenness lie strictly inside their open bounds (retaining
   the previous state otherwise). Non-finite starts are counted in
   `infeasible_starts` and exposed alongside divergences, `burnin_divergences`,
   `max_depth_hits`, mean leapfrog steps, and step sizes in
   `chain$within_host_nuts_diagnostics$count_sample`.
4. **Bit-identical default.** When `within_host_sampler = "rw"` (default) or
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

- On read-count cohorts, `within_host_sampler = "nuts"` delivers 2×–7× higher
  ESS/CPU-second on within-host evenness, false-positive rate, and
  false-negative rate (and ~1.8×–2× on the evenness hierarchy through faster
  $\kappa_i$ mixing) with negligible divergence rates and comparable or faster
  per-sweep wall time than `"rw"`.
- The option starts as opt-in exploratory (`within_host_sampler = "rw"`
  default) while real-data amplicon panels and store diagnostics are gathered;
  promoting it to default for `count_observation = TRUE` requires a separate
  decision.
