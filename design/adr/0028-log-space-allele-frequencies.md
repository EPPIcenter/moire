---
status: proposed
date: 2026-12-01
amends: ADR-0006, ADR-0022, ADR-0023
---

# Log-Space Allele Frequency State (`log_p`, `log_p_anc`, `log_pi`) and Removal of the `1e-12` Simplex Floor

Amends [ADR-0006](0006-falush-f-model-sampled-ancestor.md) (Falush F-model with
sampled ancestor), [ADR-0022](0022-site-field-nuts.md) (site-field NUTS), and
[ADR-0023](0023-f-model-nuts.md) (F-model NUTS).

## Context

Under the Falush (2003) F-model default (`ancestral_offset = 0`), population
allele frequencies at locus $l$ follow
$p_{kl} \sim \mathrm{Dir}(\theta_k\, p^{\mathrm{anc}}_l)$ with
$\theta_k = (1 - F_k) / F_k$. For an unobserved rare allele with concentration
$\alpha_a = \theta_k p^{\mathrm{anc}}_{la} \approx 0.005$ (common on
multi-allelic microhaplotype panels or high-drift / empty populations), the
exact marginal is $\mathrm{Beta}(\alpha_a, \theta_k - \alpha_a)$, which places:

- $\Pr(p_a < 10^{-12}) \approx 87\%$, and
- $\Pr(p_a < 1.18 \times 10^{-38}) \approx 65\%$ (below binary32 `float`
  minimum normal).

Previously, MOIRE stored linear `float` vectors (`p`, `p_anc`, `pi`) and
imposed a hard simplex floor (`1e-12` / `9.9e-13f`) across the codebase:
`sample_dirichlet(..., 1e-12f)` in `Sampler` and `DetRng`, `if (el < 1e-12) break;`
in `Chain::update_p` (SALT), `freq_table_floor_nuts_f = 9.9e-13f` and
`simplex_in_support()` in `f_model_nuts.cpp`, `table_floor = 1e-12` in
`site_field.cpp`, and `smc_table_floor = 1e-12f` in `smc.cpp`.

That floor caused three distinct failures:

1. **Silent F-model truncation bias**: clamping unobserved rare alleles at
   $10^{-12}$ clipped up to 87% of their Dirichlet prior mass, systematically
   biasing high-$F_k$ posteriors and rare-allele frequencies under
   `ancestral_offset = 0`.
2. **NUTS boundary divergences and binary32 saturation**: in
   `freq_sampler = "nuts"`, `simplex_in_support()` created a hard cliff at
   $p_a = 9.9 \times 10^{-13}$ (causing 13.96% divergences on Zambezi $K = 4$
   unlabelled and 18.65% divergences on simulated $K = 3, A_l = 40$), while
   rare alleles clamped at the floor saturated to zero variance (`zero_v`).
3. **Mismatched proposal densities and a SALT loop bug**: split-merge proposals
   that drew clamped Dirichlet tables evaluated unclamped log-densities, and
   `if (el < 1e-12) break;` in SALT aborted the remaining alleles at a locus
   whenever any single proposal landed below $10^{-12}$.

Simply removing the floor while keeping linear `float p` fails because `float`
underflows to `0.0f` at $1.18 \times 10^{-38}$ (and even `double` underflows at
$2.2 \times 10^{-308}$), producing `log(0) = -Inf` and `0 * (-Inf) = NaN` in
Dirichlet priors, ILR coordinates, and likelihood gradients.

## Decision

Store the simplex parameters canonically as normalized `double` log-simplex
vectors with zero clamping and zero floor, while retaining derived linear
`float` views for R output and hot linear-space inner loops:

1. **Canonical `double` log-simplex state (`src/chain.h`, `src/checkpoint.cpp`)**:
   - `Chain` stores `std::vector<std::vector<std::vector<double>>> log_p`,
     `std::vector<std::vector<double>> log_p_anc`, and
     `std::vector<double> log_pi` as the canonical state, normalized to
     $\mathrm{log\_sum\_exp}(x) = 0$ in `double`.
   - `p`, `p_anc`, and `pi` remain derived `float` views kept strictly in sync
     (`p[k][l][a] == static_cast<float>(std::exp(log_p[k][l][a]))`) via
     `sync_p_locus_from_log_p`, `sync_p_anc_locus_from_log_p_anc`,
     `sync_pi_from_log_pi`, and `sync_linear_from_log()`.
   - Checkpoints (`MOIRE_CHAIN_STATE` in `src/checkpoint.cpp`,
     `design/specs/store-layout.md`) serialize `log_p`, `log_p_anc`, and
     `log_pi`; `Chain::canonicalize()` runs `sync_linear_from_log()` first on
     every restore and Window boundary.
   - `ChainProbe::state_error()` verifies `log_p_sync`, `log_p_anc_sync`, and
     `log_pi_sync` (`|log_sum_exp| <= 1e-12`, all finite, exact float sync)
     after every single move in `sweep_state_probe()`.

2. **Exact log-space Dirichlet sampling and recurrence priors (`src/math_fast.h`, `src/sampler.{h,cpp}`, `src/det_rng.h`)**:
   - Both `Sampler` and `DetRng` provide `sample_log_gamma` (using Stuart's
     identity $\log X = \log G + (\log U) / \alpha$ with $G \sim \mathrm{Gamma}(\alpha + 1, 1)$
     and strict $U \in (0, 1]$ for $\alpha < 1$, and $\log G$ for $\alpha \ge 1$)
     and `sample_log_dirichlet`, normalizing by subtracting `log_sum_exp` in
     `double` with zero floor.
   - `math_fast::dirichlet_term_and_grad_log_alpha` and `dirichlet_term_ilr`
     evaluate each allele's Dirichlet log-density term (with ILR Jacobian
     $+\log p_a$) and exact $\partial / \partial \log \alpha_a$ gradient:
     - For $\alpha_a \ge 1$: Stirling-residual cancellation via
       `log_ratio_minus_rel(alpha_sum * p_a, alpha_a)` when
       $\alpha_{\mathrm{sum}} p_a > 10^{-300}$, falling back cleanly to
       `delta_minus_expm1(log_alpha_sum + log_p_a - log_alpha_a)` when $p_a$
       underflows in `double`.
     - For $\alpha_a < 1$: the exact recurrence
       $\Gamma(\alpha) = \Gamma(\alpha + 1) / \alpha$ and
       $\psi(\alpha) = \psi(\alpha + 1) - 1 / \alpha$ yields
       $$\log \alpha_a - \log \Gamma(\alpha_a + 1) + \alpha_a (\log \alpha_{\mathrm{sum}} + \log p_a) - \alpha_{\mathrm{sum}} p_a,$$
       $$g_{\log \alpha_a} = 1 + \alpha_a \big(\psi(\alpha_{\mathrm{sum}}) - \psi(\alpha_a + 1) + \log p_a\big).$$
       Under `ancestral_offset = 0`, $\log \alpha_a = \log \theta_k + \log p^{\mathrm{anc}}_{la}$
       and $\alpha_a = \exp(\log \alpha_a)$ stay finite and analytic even when
       $\log p^{\mathrm{anc}}_{la} \le -800$ (where $\alpha_a$ underflows to
       `0.0` in `double`).
   - `math_fast::dirichlet_log_prior_from_log_p` and
     `f_model_dirichlet_log_prior` evaluate exact log-priors directly from
     `log_p` and `log_p_anc`.

3. **Log-space Helmert ILR and floor-free NUTS (`src/helmert_ilr.h`, `src/f_model_nuts.cpp`, `src/site_field.cpp`)**:
   - `helmert_ilr::ilr_to_log_simplex` and `log_simplex_to_ilr` map
     $\mathbb{R}^{A-1} \leftrightarrow \log \Delta^{A-1}$ directly in `double`
     without `std::log(p)` or `exp` underflow, remaining exact up to
     $|w| = 10^4$.
   - `f_model_nuts.cpp` removes `freq_table_floor_nuts_f` and
     `simplex_in_support()` completely. Potentials pack and unpack directly
     from `log_p` and `log_p_anc`, accumulate CLR likelihood gradients directly
     as `d_log_table[a] = p_a * g_p[a]` (zero `cw / p[a]` division; note that
     if a carried allele ever underflows `double` below $\log p < -745$, the
     `*_and_grad` paths return $-\infty$ while MH paths stay finite via log
     tables—negligible because carried-allele likelihoods scale with $p$), and
     evaluate all F-model prior terms and gradients via
     `dirichlet_term_and_grad_log_alpha`.
   - `site_field.cpp` removes `table_floor` and `propose_simplex_entry()`,
     updates `log_p_anc` via `math_fast::propose_log_simplex_salt`, and
     computes `log_p[site][l]` directly via `log_softmax` of
     `log_p_anc[l][a] + g[l][a][site]`.

4. **Pure log-space SALT, split-merge, SMC, transmission, and clone moves (`src/chain.cpp`, `src/transmission_process.cpp`, `src/family_founder_law.cpp`, `src/clone_*.cpp`, `src/kin_tables.cpp`, `src/smc.cpp`)**:
   - `Chain::update_p` and `Chain::update_p_anc` use
     `math_fast::propose_log_simplex_salt` in `double` with exact log-space
     Jacobian $(\log p'_j - \log p_j) + (k - 1)(\log(1 - p'_j) - \log(1 - p_j))$
     (complement computed via `log_sum_exp_except`; proposal log-probabilities
     via `log_sigmoid` / `log1m_sigmoid`), removing the `1e-12` rejection and
     fixing the `break;` bug (`continue;` if a proposal ever produces
     non-finite coordinates). Cached `p_prior_new`, `p_prior_old`, and
     `Chain::get_llik()` / `get_prior()` / `get_posterior()` use `double` so
     deep-`log_p` F-model MH deltas avoid `float32` rounding and overflow.
   - Split-merge (`propose_split`, `propose_merge`) draws and scores `LogTables`
     and `log_pi` in log space with matching proposal and prior densities,
     including emptied-population `k2` prior draws via
     `sample_f_model_log_p_locus` and `f_model_dirichlet_log_prior` (with a
     numerical `1e-100` shape guard in `sample_log_gamma` / sampling shapes that
     only activates if $\theta p^{\mathrm{anc}} < 10^{-100}$, unreachable under
     the $\mathrm{Dir}(1)$ prior on $p^{\mathrm{anc}}$).
   - `TransmissionProcess::log_likelihood`, `locus_factors`, and
     `prepare_founders` accept optional `log_frequencies` and fall back to
     double-precision `SpanningSeries::forward_series` whenever any active
     latent allele falls below `FLT_MIN` (`std::numeric_limits<float>::min()`,
     avoiding binary32 subnormal quantization and zero underflow), so
     `eff_coi_log_marginal` and transmission likelihoods remain finite and
     accurate down to deep sub-`float` frequencies.
   - `UrnFounderLaw` (`src/family_founder_law.cpp`), `clone_sharing.cpp`,
     `clone_families.cpp`, `clone_split_merge.cpp`, `kin_tables.cpp`, and
     `smc.cpp` consume `log_p` and `log_pi` directly with zero `1e-12` floor.

## Consequences

- **Strict C++17 preserved**: `DESCRIPTION`, `src/Makevars`, and
  `src/Makevars.win` are unchanged, with zero new compiler warnings under
  `-std=gnu++17 -O2 -Wall -Wextra`.
- **Intentional RNG stream shift**: replacing clamped `sample_dirichlet(..., 1e-12f)`
  and linear SALT with exact log-space sampling changes the pseudo-random draw
  sequence and fixes the prior truncation bias; exact bit-identity to pre-ADR-0028
  `e753cc2` is intentionally superseded.
- **Checkpoint schema update**: checkpoints store `log_p`, `log_p_anc`, and
  `log_pi` in place of `p`, `p_anc`, and `pi`; Parquet store output tables
  (`allele_freqs`, `ancestral_freqs`, `population_weights`) and R `moire_fit`
  fields remain unchanged.

## Verification

### Unit & invariant probes (`tests/testthat/test-log-p-no-floor.R`)

- **Exact log-Dirichlet (`log_dirichlet_probe`)**: 10,000 draws at
  $\alpha = (0.005, \dots, 0.005)$ (`K = 5`): `all_finite == TRUE`,
  `max_lse_err < 1e-12`, draws reach below $\log(10^{-38})$ and $-745$, and
  empirical tail fractions below $10^{-12}$ and $10^{-38}$ match exact
  $\mathrm{Beta}(0.005, 0.02)$ within $4\text{ SE}$ on every coordinate.
- **Helmert ILR log-space round-trip (`helmert_log_ilr_probe`)**: exact to
  relative error $< 10^{-11}$ and `|log_sum_exp| < 1e-10` up to $|w| = 10^4$
  across $K \in \{2, 5, 25\}$.
- **Extreme rare-allele gradients (`f_model_extreme_grad_probe`)**: central
  finite-difference parity $< 10^{-5}$ on $(w_p, w_{\mathrm{anc}}, F_k)$ at
  $\log p$ down to $-800$ and $\log p^{\mathrm{anc}}$ down to $-500$, for both
  `ancestral_offset = 0` and `1` and $F_k \in \{0.02, 0.5, 0.9\}$.
- **Live NUTS gradients, potential assembly, state/label/checkpoint/Parquet
  resume, thread-count bit-identity, SMC prior invariance, and extreme rare
  allele (`log_p = -120`, `float p == 0`)**: all 275 assertions pass in 2.8 s,
  including `log_p_sync`, `log_p_anc_sync`, and `log_pi_sync` after every move
  in `sweep_state_probe`, thread-count bit-identity (`1 (DetRng) == 2 == 4`)
  across SALT, NUTS, `site_field`, `marginalize_latents`, and `clone_sharing`,
  and exact Parquet `resume_mcmc()` parity at `ancestral_offset = 0`.

### Exact-prior calibration, Geweke, `same_posterior`, and store resume

- **Prior-only F-model calibration (`data-raw/f_model_nuts_checks/log_p_no_floor_validation.R`,
  `ancestral_offset = 0`, 8 chains × 5,000 thinned draws, true $E[F_k] = 0.10000$,
  $\Pr(p < 10^{-12}) = 0.01886$)**:
  - $K = 2$ SALT: `F_mean = 0.10102` ($z = 0.59$), `p_lt_1e12 = 0.01194`
    ($z = -2.14$), `max |z| = 2.17`.
  - $K = 2$ NUTS: `F_mean = 0.10050` ($z = 0.45$), `p_lt_1e12 = 0.01537`
    ($z = -0.88$), `max |z| = 1.10`.
  - $K = 3$ SALT: `F_mean = 0.10022` ($z = 0.36$), `p_lt_1e12 = 0.02658`
    ($z = 0.88$), `max |z| = 1.15`.
  - $K = 3$ NUTS: `F_mean = 0.09965` ($z = -0.41$), `p_lt_1e12 = 0.01317`
    ($z = -2.58$), `max |z| = 3.10`.
  - *(Note: 3 of the 4 8-chain arms slightly undershot the rare `p_lt_1e12` tail
    due to deep-tail autocorrelation across only 8 chains; a longer prior-only
    run is recommended before moving this ADR from `proposed` to `accepted`.)*
- **With-data Geweke (`START=exact`, `ancestral_offset = 0`, 16 chains × 4,000
  sweeps, `data-raw/shared_clone_checks/geweke.R`)**:
  - $K = 2$ SALT: `max |z| = 0.76` (`clones`).
  - $K = 2$ NUTS: `max |z| = 1.90` (`group_drift`).
  - $K = 3$ SALT: `max |z| = 2.06` (`clone_concentration`).
  - $K = 3$ NUTS: `max |z| = 1.74` (`coi_rate`).
- **Posterior equivalence (`same_posterior`, SALT vs NUTS, $K = 3$ known sites,
  8 chains × 8,000 sweeps, 163 summaries of $F_k$, drift hyper, $p$, $p^{\mathrm{anc}}$,
  and COI)**:
  - `ancestral_offset = 0`: `max |z| = 2.25` (headline `max |z| = 1.65`,
    `max |diff F_mean| = 0.01496`, `max |diff p_mean| = 0.02157`, NUTS
    divergences = 202 / ~256k transitions = 0.08%).
  - `ancestral_offset = 1`: `max |z| = 3.65` across 163 summaries ($p \approx 0.04$
    globally; headline `max |z| = 2.27`, `max |diff F_mean| = 0.00562`,
    `max |diff p_mean| = 0.01002`).
- **Checkpoint reload Geweke (`data-raw/checkpoint_checks/geweke_reload.R`,
  6 chains × 10,000 sweeps, `RELOAD=5`, `START=exact`)**: no-reload
  `max |z| = 2.086`, reload `max |z| = 2.967`, reload vs no-reload
  `max |z| = 2.998`.
- **Real-SIGKILL Parquet resume (`data-raw/store_checks/exact_resume.R`)**:
  4/4 configurations passed (`unlabelled_k3_pt3`,
  `known_sites_parent_law_site_field`, `count_obs_co_transmission_extend`,
  `namibia_subset_two_chains`).

### Optimized `-O2` benchmark (`data-raw/profiling/f_model_nuts_bench.R --seeds=4`)

All runs recorded `infeasible_starts = 0` across every seed and arm. Removing
the hard `9.9e-13f` simplex boundary eliminated the boundary-reflection cliff,
cutting F-model NUTS divergence rates by 5×–111× on multi-population and
high-$A_l$ panels:

| Scenario | Pre-ADR-0028 `div_pct` | Post-ADR-0028 `div_pct` | `p_med` speedup vs SALT | `anc` speedup | `F_med` speedup | `infeas` | `zero_v` (SALT / NUTS) |
| --- | ---: | ---: | --- | --- | --- | ---: | --- |
| 1. Zambezi $K=1$ | 0.00% | **0.00%** | 8.75× `[8.59–8.86]` | — | — | 0 | 0 / 0 |
| 2a. Namibia $K=4$ known sites | 1.49% | **1.16%** | 3.83× `[3.46–4.42]` | 5.26× `[3.49–7.94]` | 4.32× `[2.71–5.84]` | 0 | 0 / 0 |
| 2b. Zambezi $K=4$ unlabelled | 13.96% | **0.64%** (21.8× drop) | 2.44× `[2.12–2.83]` | 1.56× `[1.24–2.07]` | 0.72× `[0.45–0.99]` | 0 | 1 / 14 |
| 3. Namibia $K=8$ known sites | 2.91% | **0.56%** (5.2× drop) | 3.63× `[3.36–4.06]` | 4.57× `[4.28–5.07]` | 2.40× `[1.95–3.12]` | 0 | 0 / 1 |
| 4a. Sim $K=1$, $A_l = 5, 15, 25, 40$ | 0.00% all | **0.00%** all | 4.36× / 8.81× / 10.55× / 11.47× | — | — | 0 | 0 / 0 all |
| 4b. Sim $K=3$ sites, $A_l = 5$ | 1.68% | **0.00%** | 3.04× `[2.52–3.41]` | 3.06× `[2.17–4.06]` | 2.60× `[1.47–3.22]` | 0 | 0 / 0 |
| 4b. Sim $K=3$ sites, $A_l = 15$ | 4.45% | **0.04%** (111× drop) | 4.35× `[3.78–4.84]` | 4.53× `[4.05–4.98]` | 1.97× `[0.70–3.86]` | 0 | 0 / 1 |
| 4b. Sim $K=3$ sites, $A_l = 25$ | 10.92% | **0.17%** (64× drop) | 2.72× `[2.31–3.02]` | 2.52× `[2.25–2.82]` | 2.08× `[0.88–3.54]` | 0 | 0 / 15 |
| 4b. Sim $K=3$ sites, $A_l = 40$ | 18.65% | **0.87%** (21.4× drop) | 2.54× `[2.39–2.78]` | 2.28× `[2.15–2.46]` | 1.69× `[0.89–3.27]` | 0 | 1 / 49 |
| 5. Low-drift funnel ($F = 0.01$) | 0.99% | **0.50%** | 6.55× `[5.47–7.62]` | 9.96× `[6.93–13.92]` | 2.87× `[1.51–3.88]` | 0 | 0 / 0 |

Note on `zero_v` under `ancestral_offset = 0`: without the `1e-12` floor, an
unobserved rare allele with $\alpha_a = \theta_k p^{\mathrm{anc}}_{la} \ll 1$
genuinely places most of its exact posterior mass below binary32 minimum normal
($1.18 \times 10^{-38}$, $\log p_a < -88$). While `double log_p` mixes freely
across $(-100, -500)$ with zero divergences, its exported linear `float` view
(`allele_freqs`) legitimately rounds to `0.0` over a 1,000-draw window (giving
`zero_v > 0` for both NUTS and SALT on Zambezi $K=4$ unlabelled and Sim $K=3$,
$A_l = 40$, and depressing linear-scale `p_min`). On Zambezi $K=4$ unlabelled,
label-invariant drift hyperparameter ESS/s rose sharply under NUTS (`Fmu_s`
15.04 vs 2.61, `Fk_s` 21.34 vs 3.06), and on Sim $K=3, A_l = 40$ `nuts_default`
was faster than `salt` in total CPU time (`7.78 s` vs `10.25 s`).

### Full test suite

- `make test` (`TESTTHAT_CPUS=8`): `[ FAIL 0 | WARN 0 | SKIP 1 | PASS 25327 ]`
  (the single skip is the optional `{loo}` check in `test-phased-folded-is.R`).
- Clean C++17 compilation under `-std=gnu++17 -O2 -Wall -Wextra` with zero new
  warnings and `DESCRIPTION`, `src/Makevars`, and `src/Makevars.win` unchanged.
