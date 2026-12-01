---
status: accepted
date: 2026-12-01
amends: ADR-0019, ADR-0022, ADR-0023, ADR-0024
---

# Promote NUTS Samplers (`freq_sampler`, `site_field_sampler`, `within_host_sampler`) to Defaults and Unify Model Status

Amends [ADR-0019](0019-paper1-defaults-and-cleanup.md) (`run_mcmc()` release
defaults), [ADR-0022](0022-site-field-nuts.md) (site-field NUTS),
[ADR-0023](0023-f-model-nuts.md) (F-model NUTS), and
[ADR-0024](0024-read-count-within-host-nuts.md) (read-count within-host NUTS).

## Context

ADR-0022, ADR-0023, and ADR-0024 introduced three zero-allocation, C++17
No-U-Turn Samplers (NUTS) targeting MOIRE's exact continuous conditional
posteriors:

1. `site_field_sampler = "nuts"` for the spatial site field and its
   hyperparameters (`site_field = TRUE`, ADR-0022).
2. `freq_sampler = "nuts"` for single- and multi-population allele frequencies,
   ancestral tables, and the Falush F-model drift hierarchy (ADR-0023).
3. `within_host_sampler = "nuts"` for each sample's read-count observation
   parameters $(\epsilon^+_i, \epsilon^-_i, \kappa_i)$ alongside exact
   conjugate Gibbs for the within-host evenness hierarchy
   (`count_observation = TRUE`, ADR-0024).

All three initially shipped opt-in (`"rw"` / `"salt"` defaults) while
multi-dataset validation and the simplex-floor divergence issue in ADR-0023
were resolved. [ADR-0028](0028-log-space-allele-frequencies.md) replaced linear
`float` frequency storage with canonical normalized `double` log-simplex state
(`log_p`, `log_p_anc`, `log_pi`) and removed the `1e-12` simplex floor across
every sampler and checkpoint, cutting multi-population F-model NUTS divergences
by 5×–111× with zero `infeasible_starts`. With that blocker removed, the NUTS
samplers substantially improve effective draws per second on continuous
parameters (`p`, `p_anc`, `site_field` hyperparameters, `F_k`, `eps_neg`,
`kappa`) across tested single-population, structured F-model, spatial, and
read-count regimes (while discrete `coi` stays roughly neutral at 1.01×–1.23×
and small structured F-model panels take ~11% more wall time than SALT; see
also the near-panmictic known-site caveat below).

At the same time, `design/status.md` still organized shipped and exploratory
features around an older Paper 1 / Paper 2 split that no longer reflects the
single unified model.

## Decision

1. **Promote all three NUTS samplers to defaults in `run_mcmc()` (`R/mcmc.R`,
   `man/run_mcmc.Rd`):**
   - `freq_sampler = "nuts"` (was `"salt"`)
   - `site_field_sampler = "nuts"` (was `"rw"`)
   - `within_host_sampler = "nuts"` (was `"rw"`)

   The legacy `"salt"` and `"rw"` transition kernels remain fully supported as
   opt-in fallbacks (required for ablation checks, the internal SMC
   observation-only tempering oracle, and `marginalize_latents = TRUE`).

2. **Seamless implicit cross-option compatibility (`R/options.R`):**
   - **`site_field = TRUE` with `freq_sampler` omitted:** silently sets
     `args$freq_sampler <- "salt"` and `args$freq_use_nuts <- FALSE` with zero
     errors or warnings, while activating `site_field_use_nuts = TRUE`. Passing
     `freq_sampler = "nuts"` **explicitly** alongside `site_field = TRUE` still
     errors; passing `freq_sampler = "salt"` explicitly alongside
     `site_field = TRUE` emits the standard unused-option warning.
   - **`marginalize_latents = TRUE` with `freq_sampler` and/or
     `site_field_sampler` omitted:** silently falls back to `"salt"`
     (`freq_use_nuts = FALSE`) and, when `site_field = TRUE`, to `"rw"`
     (`site_field_use_nuts = FALSE`) with zero errors or warnings. Passing
     `freq_sampler = "nuts"` (even alongside `site_freqs`) or (when
     `site_field = TRUE`) `site_field_sampler = "nuts"` **explicitly**
     alongside `marginalize_latents = TRUE` still errors.
   - **Inactive layers:** when `site_field = FALSE`, `count_observation = FALSE`,
     or `site_freqs` fixes tables, the default `"nuts"` (whether omitted or
     passed explicitly, since unused-option warnings fire only on non-default
     values) emits no warning and sets its `*_use_nuts` flag to `FALSE`;
     setting the option away from its `"nuts"` default (`"rw"` / `"salt"`)
     emits the standard unused-option warning.
   - **`resume_mcmc()`** preserves all resolved `*_use_nuts` flags through
     `analysis$sampler_args`. Note that replaying `do.call(run_mcmc, fit$args)`
     on a `site_field = TRUE` or `marginalize_latents = TRUE` fit forwards
     `freq_sampler = "nuts"` explicitly and triggers the explicit
     incompatibility check; wrappers forwarding `fit$args` should omit inactive
     sampler defaults or use `resume_mcmc()`.
   - **Divergence diagnostics:** `check_fit()` does not yet aggregate NUTS
     diagnostics; users inspecting divergence rates should read
     `chain$freq_nuts_diagnostics`, `chain$site_field_nuts_diagnostics`, and
     `chain$within_host_nuts_diagnostics` directly (surfacing these in
     `check_fit()` is tracked as follow-up work).

3. **Unchanged defaults:**
   - `marginalize_latents = FALSE` (ADR-0025; opt-in, slower per sweep on
     routine binary fits).
   - `within_chain_threads = 1L` (ADR-0027; opt-in within-chain thread pool).
   - `ancestral_offset = 0` (ADR-0006, ADR-0028; exact Falush F-model).
   - `phase_samples(read_dispersion = "free")` (ADR-0026; exploratory post-hoc
     phasing).

4. **Unified `design/status.md`:**
   - Drop the Paper 1 / Paper 2 split. List log-space allele frequencies
     (ADR-0028) and the default NUTS samplers (ADR-0022–0024, ADR-0029) under
     **Shipped, on by default**; list `marginalize_latents = TRUE` (ADR-0025)
     and `within_chain_threads` (ADR-0027) under **Shipped, opt-in**; keep
     `phase_samples()`, `outcross = TRUE`, `co_transmission = TRUE`, and legacy
     `group_parents = 0L` under **Exploratory**.

## Evidence

### Prior single-layer validation and benchmarks (ADR-0022–0028)

- **Site-field NUTS (ADR-0022, Zambezi `-O2`, 4 chains):** plain site field
  runs 1.42× faster per sweep with 0% divergences and 5.0×–6.0× ESS/CPU-s gains
  on hyperparameters and ancestral frequencies; with two-parent related groups
  it delivers 3.5×–4.8× ESS/CPU-s gains at +1.8% sweep time.
- **F-model NUTS after floor removal (ADR-0023, ADR-0028, `-O2`, 4 seeds/arm):**
  2.4×–11.5× higher median allele-frequency ESS/CPU-s than SALT across Zambezi
  $K=1$, Namibia $K=4$ and $K=8$, Zambezi $K=4$ unlabelled, simulated
  $A_l \in \{5, 15, 25, 40\}$, and low-drift $F = 0.01$ funnels, with
  `0.00%–1.16%` divergences and `0` `infeasible_starts` everywhere.
- **Read-count within-host NUTS (ADR-0024, `-O2`, 4 chains × 1,200 draws):**
  1.8×–6.6× higher ESS/CPU-s across $\kappa_i$, $\epsilon^-_i$, $\epsilon^+_i$,
  and $(\mu_\kappa, \sigma_\kappa)$, up to 15% faster per sweep on 150-locus
  panels, `<= 0.02%` divergences, `0` `infeasible_starts`, and 6.7×–7.9× higher
  `Chain::update_samples()` acceptance.

### Combined unified-model verification and benchmark (`data-raw/profiling/nuts_defaults_check.R`, `-O2`)

All five combined unified-model regimes pass `sweep_state_probe` (`0` bad
rows, `max_saved = 0`, `max_fresh <= 1.91e-6`), exact gradient parity
(`<= 7.21e-8` across site-field, F-model, and within-host potentials), and
`label_kernel_probe` (`max_err <= 4.40e-6`):

- **Regime A** (known sites + `site_field` + `clone_families` + read counts):
  `sweep_state_probe` 32/32 clean, `site_field_grad` `<= 7.21e-8`,
  `within_host_grad` `<= 7.54e-9`.
- **Regime B** (known sites F-model + `clone_families` + `free_origin` + read
  counts): `sweep_state_probe` 32/32 clean, `f_model_grad` (6 blocks)
  `<= 8.11e-9`, `within_host_grad` `<= 1.53e-8`.
- **Regime C** (single-population `clone_families` + `outcross = TRUE`):
  `sweep_state_probe` 33/33 clean, `f_model_grad` `<= 1.88e-9`.
- **Regime D** (`co_transmission = TRUE` + read counts, $K = 1$ and unlabelled
  $K = 2$): `sweep_state_probe` 15/15 clean, `f_model_grad` `<= 2.07e-9`,
  `within_host_grad` `<= 3.07e-8`, `label_kernel` `4.40e-6`.
- **Regime E** (`marginalize_latents = TRUE`, plain $K = 2$ and
  `site_field = TRUE`): zero errors or warnings on silent fallback to
  `"salt"` / `"rw"`, `sweep_state_probe` clean, `label_kernel` `8.11e-7`.

Paired ESS/s benchmark (4 seeds/arm, 4-site structured panel with `N = 48`,
`L = 12`, `A_l = 8`, `clone_families = TRUE`, read counts, `burnin = 500`,
`samples_per_chain = 1000`, `-O2`):

| Scenario | Arm | Wall (s) | Div (%) | `infeas` | `p` ESS/s | `p_anc` ESS/s | `sf_hyper` / `F_k` ESS/s | `eps_neg` ESS/s | `kappa` ESS/s | `coi` ESS/s |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4-site `site_field` + `clone_families` + read counts | `default_nuts` | 14.36 | 0.003 | 0 | 30.62 (**2.47×**) | 24.73 (**5.43×**) | 15.31 (**9.76×**) | 51.99 (**5.07×**) | 30.63 (**4.27×**) | 11.94 (**1.23×**) |
| 4-site `site_field` + `clone_families` + read counts | `legacy_salt_rw` | 14.91 | 0.000 | 0 | 12.37 | 4.55 | 1.80 | 10.28 | 7.19 | 9.68 |
| 4-site F-model + `clone_families` + read counts | `default_nuts` | 12.06 | 0.002 | 0 | 27.88 (**2.84×**) | 9.83 (**1.55×**) | 4.16 (**2.55×**) | 63.39 (**4.51×**) | 34.94 (**3.52×**) | 14.52 (**1.01×**) |
| 4-site F-model + `clone_families` + read counts | `legacy_salt_rw` | 10.83 | 0.000 | 0 | 9.74 | 6.32 | 1.77 | 14.07 | 9.97 | 14.44 |

*Caveat on near-panmictic known-site F-model fits:* when known sites have
almost no empirical differentiation ($F_k < 10^{-3}$, $\theta_k > 10^3$),
`joint_locus` shares a single frozen step size across `(p_anc, p_0..p_{K-1})`
after burn-in while $\theta_k = (1 - F_k)/F_k$ can vary by orders of magnitude
post-burn-in. On a simulated panmictic 4-site panel (`N = 48`, `L = 12`,
`A_l = 8`, identical frequencies across all 4 sites, 4 seeds, `burnin = 500`,
`samples_per_chain = 1000`, where $F_{\text{med}} \approx 0.0002$–$0.0004$ and
$F_{\min}$ hits `1e-6`), F-model NUTS recorded **`17.85%–32.39%` divergences**
(mean `23.09%`, `2543–4616 / 14250`), whereas `site_field = TRUE` (NUTS) on the
same data recorded **`0.000%–0.036%`** (mean `0.018%`, `0–5 / 14000`). Because
`check_fit()` does not yet aggregate `freq_nuts_diagnostics`, users fitting
known-site F-model runs with very low empirical differentiation should inspect
`chain$freq_nuts_diagnostics` and use `site_field = TRUE` or the opt-in
`freq_sampler = "salt"` fallback if divergences are high.

### Verification gates

- **Full test suite (`make test`, `TESTTHAT_CPUS=8`):**
  `[ FAIL 0 | WARN 0 | SKIP 1 | PASS 25394 ]` in `120.4 s` (slowest file
  `store-clones` at `60.1 s`; the single skip is the optional `{loo}` check in
  `test-phased-folded-is.R`).
- **Real-SIGKILL Parquet resume (`data-raw/store_checks/exact_resume.R`):**
  4/4 configurations passed under the new NUTS defaults (`unlabelled_k3_pt3`
  5 kill points, `known_sites_parent_law_site_field` 3 kill points,
  `count_obs_co_transmission_extend` extend 100 → 200,
  `namibia_subset_two_chains` 1 kill point).
- **Checkpoint reload Geweke (`data-raw/checkpoint_checks/geweke_reload.R`):**
  `data-raw/shared_clone_checks/geweke.R` now defaults to
  `FREQ_SAMPLER="nuts"` (matching `run_mcmc()`). Under `FREQ_SAMPLER=nuts`,
  12 chains × 10,000 sweeps, `RELOAD=5`, `START=exact`, `SEED_OFF=300` ($K = 1$
  binary + `clone_families`): no-reload `max |z| = 1.987` (`families_2plus`),
  reload `max |z| = 1.555` (`once_in_families_2plus`), reload vs no-reload
  `max |z| = 1.578` (`once_in_families_2plus`). Site-field and within-host NUTS
  checkpoint/Parquet reload bit-identity are separately verified in
  `tests/testthat/test-site-field-nuts.R` and
  `tests/testthat/test-within-host-nuts.R`.

## Consequences

- Default `run_mcmc()` draws change RNG streams relative to pre-ADR-0029
  `"salt"` / `"rw"` runs while targeting the exact same posterior (recorded in
  `NEWS.md` under Breaking Changes); callers needing legacy transitions pass
  `freq_sampler = "salt"`, `site_field_sampler = "rw"`, or
  `within_host_sampler = "rw"` explicitly.
- Existing benchmark scripts under `data-raw/transmission_sim/paper1_*` do not
  pin sampler arguments, so re-running them after this change uses NUTS by
  default unless legacy samplers are passed explicitly.
- Internal SMC observation-only tempering probes (`smc_oracle_probe`,
  `smc_prior_invariance_probe`) explicitly refuse NUTS and therefore pass
  `freq_sampler = "salt"` / `"rw"` in `tests/testthat/test-smc-oracle*.R`.
- `DESCRIPTION`, `src/Makevars`, and `src/Makevars.win` remain unchanged
  (strict C++17).
