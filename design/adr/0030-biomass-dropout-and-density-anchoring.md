---
status: proposed
date: 2026-12-04
---

# Pre-PCR template biomass dropout and parasite-density anchoring

Extends ADR-0010 (read-count observation model), ADR-0024 (within-host NUTS),
and ADR-0026 (exploratory post-hoc phasing) without changing default fits when
neither `parasite_density` nor `biomass_dropout` is supplied.

## Context

Under MOIRE's existing observation models, dropout is governed either by a
prior-determined per-sample false-negative rate $\epsilon^-_i$ (presence/absence)
or by post-PCR sequencing depth $D_{il}$ against a reporting floor $\tau(D_{il})$
coupled with within-host evenness $\kappa_i$ (read counts, ADR-0010). Neither
mechanism sees **pre-PCR template capture bottlenecks**:

1. **Normalized libraries mask low-input dropout.** Multiplexed amplicon panels
   routinely amplify 2–10 input parasite genomes to $1{,}000+$ reads. Under
   `CountObservationModel`, $D_{il} = 1{,}000$ implies a small post-PCR floor
   ($\tau \approx 0.02$), treating missing minor alleles as true absence even
   when pre-PCR template capture lost them outright.
2. **Zero-read loci carry unexploited signal.** `run_mcmc()` skips missing loci
   as missing completely at random (`is_missing`). When a locus is assayed and
   returns zero reads because all input templates failed capture, that failure
   is direct evidence of low template biomass independent of COI and genotype.
3. **Dropout trades off with within-host relatedness and clone sharing.**
   Without measured parasite density, low-density infections lose minor alleles
   (depressing eCOI and breaking shared clones / related groups), while high
   within-host relatedness mimics allelic dropout.
4. **Relative background contamination rises at low DNA input.** Across
   multi-density amplicon laboratory controls, background contamination scales
   negatively with $\log(\text{parasite density})$. Unmodeled low-density
   contamination produces spurious minor calls that inflate COI.

## Decision

Add an opt-in pre-PCR **template biomass** layer to the read-count observation
model (`count_observation = TRUE`), a **density-aware false-positive hierarchy**
(`eps_pos_density`) across both binary and read-count models in `run_mcmc()`,
and density anchoring in `phase_samples()`.

### 1. Per-sample template biomass and per-batch calibration

Each sample $i$ carries an effective expected input template count $B_i > 0$
per locus, assigned to a sequencing batch $b(i) \in \{1, \dots, R\}$ (default
$R = 1$ when `batch` is not supplied).

- **Density-anchored samples** (measured positive `parasite_density` $D_i > 0$):
  $$\log \alpha_{B, b} \sim \mathcal{N}(\mu_\alpha, \sigma_\alpha^2), \qquad
    \log B_i \mid \log \alpha_{B, b(i)}, D_i \sim \mathcal{N}(\log \alpha_{B, b(i)} + \log D_i,\; \sigma_{\text{resid}}^2)$$
  with defaults $\mu_\alpha = 0$, $\sigma_\alpha = 1.5$, $\sigma_{\text{resid}} = 0.75$.
  Each batch intercept $\log \alpha_{B, b}$ has an exact conjugate Normal Gibbs
  conditional given $\{\log B_i\}$.
- **Unmeasured samples** (`is.na(D_i)` within a cohort that supplies positive `parasite_density` for other samples):
  $$\log B_i \sim \mathcal{N}(\mu_B, \sigma_B^2)$$
  with defaults $\mu_B = 4.5$, $\sigma_B = 2.0$. Enabling `biomass_dropout` requires
  at least one positive finite `parasite_density` value in the cohort (unanchored
  biomass without qPCR data is disallowed because $B_i$, $\kappa_i$, and
  $\varepsilon^-_i$ trade off without external density anchoring).

### 2. Properly factored pre-PCR capture and allele dropout

Let $\Lambda_{il} = B_i \eta_l$ be sample $i$'s expected total input template
count at locus $l$ with locus capture efficiency $\eta_l > 0$ (default $1$).
Because allele proportions in any non-empty latent genotype $g_{il}$ sum to $1$,
total template capture at locus $l$ is $N_{\text{tot}, il} \sim \mathrm{Poisson}(\Lambda_{il})$,
**independent of $g_{il}$, COI, relatedness, and allele frequencies**.

The observation likelihood factors cleanly with no double-counting:

1. **Locus-level capture (opt-in via `include_zero_read_loci = TRUE`):**
   Assayed locus failure is modeled as a two-cause mixture with background
   biomass-independent failure rate $\pi_{\text{miss}} = \text{locus\_failure\_rate} \in [0, 1)$
   (default `0.02`, covering primer-site polymorphisms, deletions, or PCR
   glitches unrelated to template biomass):
   - Zero-read (failed) assayed locus ($T_{il} = 0$):
     $\log P(T_{il} = 0 \mid B_i) = \log\!\bigl(\pi_{\text{miss}} + (1 - \pi_{\text{miss}}) e^{-\Lambda_{il}}\bigr)$.
   - Positive-read assayed locus ($T_{il} > 0$):
     $\log P(T_{il} > 0 \mid B_i) = \log(1 - \pi_{\text{miss}}) + \log(1 - e^{-\Lambda_{il}})$.
   At low biomass ($\Lambda_{il} \sim 1$), $e^{-\Lambda_{il}} \gg \pi_{\text{miss}}$
   so zero-read loci inform $B_i$ and $\alpha_b$; at high biomass
   ($\Lambda_{il} \gg 10$), the zero-read log-likelihood saturates at
   $\log(\pi_{\text{miss}})$ with zero gradient in $B_i$, preventing a single
   non-biomass locus failure in a high-density sample from collapsing $B_i$.
   Setting `locus_failure_rate = 0` recovers pure Poisson capture.
   Zero-read loci remain skipped by all transmission, frequency, and clone
   moves (`is_missing = TRUE`); only the per-sample capture term
   $\ell_{\text{capture}, i}(B_i)$ is scored. When `include_zero_read_loci = FALSE`
   (default), missing loci are ignored (MAR) and the likelihood conditions
   strictly on observed positive-read loci ($T_{il} > 0$).

2. **Conditional allele-level dropout given $T_{il} > 0$:**
   On an observed locus with latent genotype size $s = |g_{il}|$:
   - For $s = 1$: the lone allele carries share $\pi = 1$, so given $N_{\text{tot}} \ge 1$
     its conditional pre-PCR dropout is $0$ (only residual assay dropout $q_{\text{neg}}$ acts).
   - For $s \ge 2$: conditional on $N_{\text{tot}} \ge 1$, an allele with share
     $\pi \in (0, 1)$ captures zero templates with exact probability
     $$g(\pi; \Lambda) = P(n_a = 0 \mid N_{\text{tot}} \ge 1, \pi) = \frac{e^{-\Lambda \pi} - e^{-\Lambda}}{1 - e^{-\Lambda}}.$$
     Averaging over $\pi \sim \mathrm{Beta}(\kappa_i, \kappa_i(s-1))$ and
     combining pre-PCR capture loss with the post-PCR reporting floor
     $\tau = \tau(D_{il})$ on the same $\pi$ draw avoids double-counting the
     small-$\pi$ tail:
     $$p_{\text{mech}}(\kappa_i, \Lambda, s, \tau) = I_\tau(\kappa_i, \kappa_i(s-1)) + \int_{\tau}^{1} g(\pi; \Lambda)\, f_{\mathrm{Beta}(\kappa_i, \kappa_i(s-1))}(\pi)\, d\pi.$$
     Evaluated to near-machine precision via a singularity-free power-transform
     Gauss–Legendre quadrature with exact analytical partials
     $(\partial/\partial \Lambda, \partial/\partial \kappa_i)$, short-circuiting
     to $I_\tau$ whenever $40 / \Lambda \le \tau$. (`biomass_dropout` applies
     only to `count_observation = TRUE`, where read depth and $\kappa_i$
     separate minor-allele skew from pre-PCR template loss.)
   - Combined with baseline assay dropout:
     $\delta = \mathrm{clamp}\bigl(p_{\text{mech}} + (1 - p_{\text{mech}}) q_{\text{neg}},\; 10^{-7},\; 1 - 10^{-7}\bigr)$.
   - Exact limits: as $B_i \to \infty$, $p_{\text{mech}}$ converges identically
     to the existing floor model; as $B_i \to 0^+$, $g(\pi; \Lambda) \to 1 - \pi$
     (expected surviving alleles $s \cdot \mathbb{E}[\pi] = 1$, exact single-template limit).

### 3. Density-aware false-positive hierarchy (`eps_pos_density`)

When `parasite_density` has at least two positive values with
$\mathrm{Var}(\log D) > 10^{-4}$ (and `eps_pos_density` is not set to `FALSE`),
per-sample false-positive rates follow a hierarchical logit-normal prior with
per-batch intercepts $\mu_{\varepsilon^+, b}$ and a shared centered log-density
slope $\beta_{\varepsilon^+}$:
$$u_i = \mathrm{logit}(\epsilon^+_i) \sim \mathcal{N}\bigl(\mu_{\varepsilon^+, b(i)} + \beta_{\varepsilon^+} x_i,\; \sigma_{\varepsilon^+}^2\bigr),$$
where $x_i = \log D_i - \overline{\log D}$ for $D_i > 0$ and $0$ otherwise.
Priors are $\mu_{\varepsilon^+, b} \sim \mathcal{N}(\mu_{0,\varepsilon}, s_{0,\varepsilon}^2)$
(delta-matched from `eps_pos_alpha`, `eps_pos_beta`),
$\beta_{\varepsilon^+} \sim \mathcal{N}(0, s_{\beta,\varepsilon}^2)$ (default $0.5$),
and $\sigma_{\varepsilon^+}^2 \sim \mathrm{InvGamma}(a_{\sigma,\varepsilon}, b_{\sigma,\varepsilon})$
(default $(2, 0.5)$). Given $\{u_i\}$, $(\mu_{\varepsilon^+, 1}, \dots, \mu_{\varepsilon^+, R}, \beta_{\varepsilon^+})$
is updated jointly by exact Schur-complement conjugate Normal Gibbs, followed
by exact conjugate Inverse-Gamma Gibbs for $\sigma_{\varepsilon^+}^2$.

### 4. Sampler, options, persistence, and `phase_samples()`

- **Bit-identical default:** When `parasite_density` is absent and
  `biomass_dropout = FALSE`, no new state or RNG draws are allocated and
  `run_mcmc()` is bit-identical to pre-ADR-0030 builds.
- **Within-host NUTS:** `update_within_host_count_nuts()` handles:
  - 3D `(logit(eps_pos), logit(eps_neg), log(kappa))` for read counts without biomass (unchanged);
  - 4D `(logit(eps_pos), logit(eps_neg), log(kappa), log(B))` for read counts with biomass;
  paired with exact conjugate Gibbs hyperparameter updates (`update_biomass_hyper()`,
  `update_eps_pos_hyper()`), plus random-walk fallbacks (`update_biomass()`)
  under `within_host_sampler = "rw"`.
- **Scope:** `biomass_dropout = TRUE` requires `count_observation = TRUE` and
  positive `parasite_density` data (so it is automatically disjoint from
  `marginalize_latents = TRUE`). `eps_pos_density` works on both binary and
  read-count data (including with `marginalize_latents = TRUE`).
- **Post-hoc phasing (`phase_samples()`):** Accepts optional `parasite_density`
  (and `batch`) to set per-sample `log_template_scale_prior` centers anchored to
  either `fit`'s posterior mean `biomass_calibration` or the marginalized
  single-host calibration prior.

## Consequences

- No exponential phasing cost: all transmission, allele-frequency, site-field,
  label, and clone-family moves read only the cached `by_size` dropout table and
  stay $O(1)$ per locus evaluation.
- Enables joint recovery of template biomass, per-batch calibration, and
  density-dependent contamination alongside COI, relatedness, allele frequencies,
  and shared clones.
- Checkpoint and Parquet store schemas gain optional `template_biomass`,
  `biomass_calibration`, `eps_pos_density_slope`, `eps_pos_hier_mu`, and
  `eps_pos_hier_sigma` fields when active.

## Validation

- **Quadrature & derivatives (`tests/testthat/test-biomass-dropout.R`):**
  Split left/right power-substituted 24-pt Gauss-Legendre (`src/biomass_dropout.h`)
  matches `stats::integrate` within `< 1e-7` and central finite differences
  within `< 1e-6` across 420 $(\kappa, \Lambda, s, \tau)$ points spanning
  $\kappa \in [0.25, 12]$, $s \in [1, 7]$, $\Lambda \in [0, 50]$, and
  $\tau \in [0, 0.15]$.
- **NUTS gradients & move hygiene (`tests/testthat/test-biomass-dropout.R`):**
  `within_host_nuts_gradient_probe` (`max_rel_err < 5e-6`),
  `within_host_nuts_potential_probe` (`abs_err < 5e-3`), and
  `sweep_state_probe` (zero stale state and zero drift) pass for 4D
  count+biomass (`include_zero_read_loci = TRUE`, `locus_failure_rate = 0.02`,
  `eps_pos_density = TRUE`, 2 batches, non-uniform `locus_efficiency`, under
  both `"nuts"` and `"rw"`) and for binary `eps_pos_density = TRUE`.
- **Determinism & persistence:** `within_chain_threads` (`2 == 4`),
  `checkpoint_trace_probe`, live Parquet run store (`output_dir`),
  `export_parquet()`, `resume_mcmc()`, `draw_blocks()`, and `summarize_fit()` /
  `summarize_template_biomass()` all match bit-for-bit; default runs without
  `parasite_density` / `biomass_dropout` match `moire-v4` identically across
  all sampled parameters and likelihood/prior traces.
- **Calibration (`data-raw/biomass_dropout_checks/geweke_biomass.R`):**
  Exact 48-replicate SBC on the full 4D read-count + biomass + zero-read loci
  (`locus_failure_rate = 0.02`) + `eps_pos_density` + 2 batches + non-uniform
  `locus_efficiency` model yields uniform ranks across all 10 monitored
  parameters under both NUTS (`min KS p = 0.183`, `mean_u` in `[0.431, 0.520]`)
  and RW (`min KS p = 0.143`, `mean_u` in `[0.428, 0.514]`), and long-chain 4D
  Count+Biomass NUTS vs. RW posterior means agree within `|z_diff| <= 0.19`.
- **Ablation & outlier robustness (`data-raw/biomass_dropout_checks/ablation.R`,
  `low_density_recovery.R`):**
  - Across 3 seeds × 40 samples in both moderate-skew + density-dependent
    contamination (Regime A: $\kappa = 1.5, \beta_{\varepsilon^+} = -0.35$) and
    strong-skew + constant contamination (Regime B: $\kappa = 0.6,
    \beta_{\varepsilon^+} = 0$), `biomass_dropout` + `eps_pos_density`
    (`full_zrl_ep`) is the only arm that wins globally in both regimes
    (COI MAE `0.700 -> 0.564` in A, `0.616 -> 0.546` in B; eCOI MAE
    `0.361 -> 0.324` in A, `0.412 -> 0.326` in B; low-density 90% CI coverage
    `0.744 -> 0.846` in A). A simpler density-dependent `eps_neg` logit-normal
    hierarchy failed to improve over `eps_pos_density` alone (`0.391` / `0.409`
    eCOI MAE) because an unanchored `eps_neg` slope is confounded with COI.
  - With a 2% non-biomass locus-failure rate (`low_density_recovery.R`),
    `locus_failure_rate = 0.02` stays best overall (COI MAE `0.443`,
    high-density eCOI MAE `0.197`, `cor(log B, truth) = 0.988`) whereas pure
    Poisson (`locus_failure_rate = 0`) collapses on high-density outliers
    (COI MAE `0.560`, high-density eCOI MAE `0.559`).
  - With shared `(tau, size)` `BetaQuadNodes`, hoisted $\Lambda$ constants,
    high-$\Lambda$ node sharing, and 8% log-bucketing when $> 12$ distinct
    locus efficiencies are supplied, wall-clock overhead on $N = 60$ count
    panels is **1.13×–1.28×** (uniform $\eta_l$) and **1.17×–1.48×** (varying
    $\eta_l$ per locus), and **0.89×–1.37×** with `clone_families = TRUE`.
