---
status: accepted (amended by ADR-0028: log-space frequency state and removal of the 1e-12 simplex floor; amended by ADR-0029: promoted to default)
date: 2026-11-30
---

# Opt-in Helmert-ILR & block-dense NUTS for allele frequencies and the F-model drift hierarchy (`freq_sampler = "nuts"`)

Extends ADR-0006 (Falush F-model with sampled ancestor and hierarchical drift)
and ADR-0013 (per-move rollback verified by `sweep_state_probe`).

## Context

MOIRE's default allele-frequency move (`Chain::update_p`, SALT) updates one
allele coordinate at a time via logit random walks over a cached lineage-mass
polynomial (`TransmissionProcess::lineage_coefficients`), and updates
`p_anc`, population drifts `F_k`, and drift hyperparameters `(drift_mean,
drift_conc)` through separate scalar random-walk Metropolis steps.

This works well on small panels, but two mixing bottlenecks grow with allele
richness and hierarchical coupling:

1. **Simplex mixing at higher $A_l$**: Coordinate-wise logit proposals suffer
   from $O(A_l)$ autocorrelation across the simplex, slowing mixing on
   microhaplotype panels (7–40 alleles per locus).
2. **F-model funnel and coupling**: At small drift ($F_k \approx 0.01$,
   $\theta_k = (1 - F_k) / F_k \approx 99$), `p_anc`, `p[k]`, `F_k`, and
   `(drift_mean, drift_conc)` form a narrow hierarchical funnel where scalar
   centered random walks mix poorly (e.g. raw `F_ess ≈ 15` over 1,500 sweeps).

## Decision

Add an opt-in gradient-based frequency and drift sampler, selected via
`run_mcmc(..., freq_sampler = "nuts")` (default `"salt"`), implemented in
C++17 with zero external dependencies:

1. **Exact $O(A_l)$ Helmert ILR coordinates (`src/helmert_ilr.h`)**:
   Map $\mathbb{R}^{A_l - 1} \leftrightarrow \Delta^{A_l - 1}$ with exact
   forward/adjoint transforms, softmax VJP, and exact log-Jacobian
   $\sum_{a=1}^{A_l} \log p_a + \text{const}$.
2. **Cancellation-free Dirichlet/Stirling math (`src/math_fast.h`)**:
   Compute `lgamma` and `digamma` in double precision (`< 1e-13` relative error
   over $[10^{-10}, 10^7]$) and evaluate the F-model Dirichlet potential via
   cancellation-free Stirling residuals and log-ratio differences so high
   $\theta_k$ does not lose precision.
3. **Zero-allocation block-dense dynamic multinomial NUTS (`src/block_nuts.h`)**:
   Implement Hoffman-Gelman dual averaging and three-phase expanding-window
   Welford mass adaptation (dense on small blocks, diagonal above the block
   cap), frozen strictly at `iteration >= burnin` so post-burn-in transitions
   are time-homogeneous and checkpoint/resume is bit-identical. All subtree
   buffers are preallocated inside `BlockNutsScratch::tree_pool`. Any call with
   a non-finite initial potential or gradient increments `infeasible_starts`
   rather than failing silently.
4. **Reverse-mode likelihood adjoints (`src/spanning_series.*`,
   `src/transmission_process.*`, `src/family_founder_law.*`)**:
   Build compact per-`(pop, locus)` likelihood summaries (`src/f_model_nuts.cpp`)
   covering plain independent draws, co-transmission, shared clones, and
   related groups (urn and 2-/3-parent laws, with or without `free_origin`),
   honoring parallel-tempering $\beta$.
5. **Dimension-capped joint vs blocked locus routing**:
   Under known sites with `sample_ancestral = TRUE`, update `(p_anc[l],
   p[0..K-1][l])` jointly when `(1 + K) * (A_l - 1) <= 48` (and skip the
   separate `update_p_anc_nuts` pass on those loci). Above dimension 48, route
   to per-`(pop, locus)` NUTS plus a separate `p_anc` NUTS step so a single
   rare allele in one population cannot throttle the global step size of all
   populations on that locus.
6. **Centered + strided non-centered drift hierarchy**:
   Every sweep runs centered dense-mass NUTS on `(logit(F_0..F_{K-1}),
   [logit(drift_mean), log(drift_conc - drift_conc_min)])` plus a 2D
   `(drift_mean, drift_conc)` hyper refresh. Every 4th sweep
   (`nuts_drift_nc_stride = 4`), run a full-dataset non-centered drift-and-table
   NUTS transition holding standardized ILR residuals
   $u_{kl} = (w_{kl} - w^{\text{anc}}_l) / \sqrt{F_k}$ fixed while moving
   `F_k` (and hyperparameters) with exact $\frac{1}{2}\sum_l (A_l - 1)\log F_k$
   Jacobian, breaking the low-$F$ funnel at one-quarter the per-sweep
   likelihood cost.
7. **Support floor aligned to binary32 storage**:
   Enforce `static_cast<float>(p[a]) >= 9.9e-13f` (`freq_table_floor_nuts_f`)
   by returning $+\infty$ potential energy. Because `sample_dirichlet(..., 1e-12f)`
   (used by `draw_empty_population_from_prior` and split-merge proposals)
   produces binary32 values $\ge 9.99 \times 10^{-13}$ (roughly 1% above
   `9.9e-13f`), initial points on newly reoccupied populations stay strictly
   interior and feasible (`infeasible_starts == 0`).
8. **Stay opt-in (`freq_sampler = "salt"` default)**:
   Default `"salt"` stays 100% bit-identical to pre-ADR-0023 runs.
   `freq_sampler = "nuts"` is refused when `site_field = TRUE` (the site field
   updates site tables through its own moves) and warns (disabling NUTS) when
   `site_freqs` fixes the tables. Diagnostics are exported on tempered chain 0
   as `freq_nuts_diagnostics` when `freq_use_nuts` is active.

## Caveat: simplex-floor boundary divergences under unlabelled mixtures

On unlabelled overfitted mixtures with `ancestral_offset = 0` (such as Zambezi
$K = 4$), spare or lightly occupied populations contain unobserved alleles
whose Dirichlet concentration $\alpha_a = \theta_k p^{\text{anc}}_a$ drops
below 1, pushing posterior mass right against the hard `9.9e-13f` simplex
boundary. Leapfrog steps reflecting off that cliff produce elevated divergence
rates on per-population `p` updates (while `p_anc`, `drift_centered`, and
`drift_hyper` stay at 0% divergences). Because NUTS cleanly rejects divergent
trajectories, detailed balance and the stationary distribution remain exact
(verified by Geweke and `same_posterior`), and ESS/s still substantially beats
SALT; however, this boundary behavior is the primary reason `freq_sampler`
remains opt-in rather than replacing `"salt"` globally.

## Validation & Benchmark Evidence

(Populated from `tests/testthat/test-f-model-nuts.R`,
`data-raw/profiling/f_model_nuts_validation.R`, and the all-allele optimized
`-O2` benchmark `data-raw/profiling/f_model_nuts_bench.R`.)

- **SALT bit-identity**: Default `freq_sampler = "salt"` is 100% bit-identical
  to base `e77c835` across $K=1$ and $K=3$ F-model runs.
- **Exactness & state**: Central finite-difference gradient parity $\le 10^{-7}$
  across all 7 model configurations (plain, co-transmission, shared clones,
  2-parent families, known-site hierarchical drift, known-site families with
  `free_origin`, unlabelled $K=3$); potential matches `ChainProbe::fresh`
  including tempered chains and truncated drift; `sweep_state_probe`,
  `label_kernel_probe`, `checkpoint_trace_probe`, `MCMCDriver` restore, and
  Parquet `resume_mcmc()` are bit-identical.
- **Spare-population reoccupation**: Unlabelled $K=4$ on 1-population 16-allele
  data with `ancestral_offset = 0` records `infeasible_starts == 0` across all
  blocks and zero frozen occupied tables.
- **Prior-only, Geweke, and `same_posterior`**: Prior-only Dirichlet ($A_l \in
  \{2, 5, 12, 30\}$, 20k sweeps: max $|z|=2.93$, 0 divergences), prior-only
  F-model (known-site & unlabelled), `START = exact` Geweke ($K=1$ max
  $|z|=1.95$; $K=2$ F-model + families max $|z|=2.27$), and `same_posterior`
  (`"salt"` vs `"nuts"`: $K=1$ max $|z|=1.91$; $K=3$ hierarchical F-model
  max $|z|=2.84$, 0 with $|z|>3$).
- **All-allele optimized `-O2` benchmark** (`data-raw/profiling/f_model_nuts_bench.R`,
  4 seeds/arm, ESS across ALL alleles at ALL loci, zero-variance traces scored
  `0` rather than dropped, paired per-seed mean `[min–max]` speedups vs SALT,
  `infeasible_starts = 0` across every run):
  - **Zambezi $K=1$** (26 loci, all alleles): `p_med` **9.26× `[8.74–9.69]`**,
    `p_q10` **5.28× `[4.98–5.75]`**, global `p_min` **1.21× `[0.60–2.01]`**,
    `zero_v = 0`, `div = 0.00%`.
  - **Namibia $K=4$ known sites** (all 26 loci, all alleles): `p_med` **5.87×
    `[4.73–7.33]`**, `p_q10` **8.91× `[4.21–16.97]`**, global `p_min` **3.37×
    `[1.60–7.08]`**, `anc` **9.89× `[5.12–16.38]`**, `F_med` **3.81×
    `[2.45–6.58]`**, `F_min` **7.25× `[2.14–15.76]`**, `zero_v = 0`,
    `div = 1.49%`.
  - **Zambezi $K=4$ unlabelled** (label-invariant + ECR active pops): `p_med`
    **6.00× `[4.63–8.23]`**, `p_q10` **3.23× `[1.55–6.06]`**, `anc` **3.08×
    `[2.74–3.32]`**, sorted `F_med` **4.28× `[1.22–10.93]`**, sorted `F_min`
    **3.06× `[0.46–8.86]`**, `zero_v = 4` (out of ~3,000 traces; `infeasible_starts = 0`,
    from rare-allele / dominant-allele binary32 saturation or non-finite ESS on
    extreme `ancestral_offset = 0` traces), `div = 13.96%`.
  - **Namibia $K=8$ known sites**: `p_med` **6.22× `[6.17–6.30]`**, `p_q10`
    **5.45× `[5.18–5.57]`**, global `p_min` **1.17× `[0.64–2.01]`**, `anc`
    **6.11× `[5.54–6.73]`**, `F_med` **2.82× `[2.08–3.58]`**, `F_min` **4.85×
    `[3.15–5.83]`**, `zero_v = 0`, `div = 2.91%`.
  - **Simulated $A_l$-crossover ($K=1$, $A_l \in \{5, 15, 25, 40\}$)**:
    `p_med` **3.87× / 9.03× / 9.91× / 12.29×**, `p_q10` **3.52× / 7.58× /
    8.79× / 12.30×**, global `p_min` **1.58× / 2.25× / 2.76× / 4.53×**,
    `zero_v = 0`, `div = 0.00%` everywhere.
  - **Simulated $A_l$-crossover ($K=3$ sites, $F=0.08$, `ancestral_offset = 0`)**:
    `p_med` **3.58× / 5.80× / 6.70× / 7.91×**, `p_q10` **2.10× / 2.61× /
    3.37× / 3.73×**, `anc` **3.40× / 4.36× / 3.36× / 2.86×**, `F_med` **4.09× /
    2.03× / 1.68× / 1.47×**; worst single rare unobserved allele `p_min` is
    `0.44×–1.28×` (`zero_v = 2` at $A_l = 25, 40$ with `infeasible_starts = 0`,
    `div = 1.68% / 4.45% / 10.92% / 18.65%`).
  - **Low-drift $F = 0.01$ funnel stress test** ($K=4$ sites, $L=20$, $A_l=10$):
    `p_med` **6.86× `[6.28–7.58]`**, `anc` **10.94× `[10.22–12.05]`**, `F_med`
    **3.64× `[2.19–4.69]`**, `F_min` **4.51× `[2.16–5.87]`**, `zero_v = 0`,
    `div = 0.99%` (single worst rare allele `p_min` `0.55×`).

## Consequences

- No change to default `run_mcmc()` behavior, outputs, or store schemas.
- `Chain` carries `FModelNutsState` (serialized in checkpoints only when
  `params.freq_use_nuts` is true) and `FModelNutsScratch` (non-state).
- Shared F-model bounds and hyperprior constants (`min_drift`,
  `drift_mean_min`, `drift_mean_max`, `drift_conc_min`, `drift_conc_shape`,
  `drift_conc_scale`) live once in `src/chain.h` for both SALT and NUTS.
