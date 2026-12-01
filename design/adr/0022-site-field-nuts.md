---
status: accepted (amended by ADR-0028: log-space frequency state and removal of the 1e-12 simplex floor; amended by ADR-0029: promoted to default)
date: 2026-11-30
---

# Opt-in NUTS sampler for the site field and shared gradient infrastructure

Adds an opt-in No-U-Turn Sampler (`site_field_sampler = "nuts"`, default
`"rw"`) targeting the exact site-field posterior, together with the shared
unconstrained simplex transform (`src/helmert_ilr.h`), block-dense/diagonal
NUTS engine (`src/block_nuts.h`), and reverse-mode frequency adjoints through
`SpanningSeries`, `TransmissionProcess`, and `UrnFounderLaw`.

## Context

Under `site_field = TRUE`, each locus carries site-level Gaussian-process
offsets $g_{l,a} \in \mathbb{R}^K$ and ancestral allele frequencies
$p_{\mathrm{anc},l} \in \Delta^{A_l - 1}$, coupled globally across all loci by
the spatial kernel hyperparameters `(variance, length, nugget)`.

The default random-walk sampler (`site_field_sampler = "rw"`) updates one
hyperparameter or one site-field / ancestral coordinate at a time. On multi-site
datasets such as Zambezi ($K = 8$ sites, 26 loci), strong ridges between the
kernel hyperparameters (`variance`, `length`, `nugget`) and the ancestral
frequencies limit autocorrelation decay per sweep and per CPU second.

At the same time, the likelihood through the lineage-count law
(`SpanningSeries` and `TransmissionProcess`) and two-parent related groups
(`UrnFounderLaw`) is smooth in the allele frequencies once the discrete latent
genotypes, COI, and clone/group assignments are conditioned on.

## Decision

### 1. Opt-in `site_field_sampler = "nuts"` keeping `"rw"` as default

- `run_mcmc()` accepts `site_field_sampler = "rw"` (default) or `"nuts"`.
- Under `"rw"`, the existing random-walk transitions, RNG consumption, and
  checkpoint layout are unchanged (bit-identical to `e77c835`).
- Under `"nuts"`, the model and target density are identical to `"rw"`; only
  the site-field transition kernels change. `"rw"` remains the default pending
  broader multi-dataset evaluation.

### 2. Shared NUTS and simplex infrastructure

- **`src/helmert_ilr.h`**: Orthogonal Helmert isometric log-ratio (ILR)
  bijection between $\Delta^{A-1}$ and $\mathbb{R}^{A-1}$, with exact log
  Jacobian determinant and reverse-mode pullback.
- **`src/block_nuts.h`** (with `src/dense_linalg.h`): General block-wise
  NUTS transition kernel supporting diagonal and dense Cholesky mass matrices,
  dual-averaging step-size adaptation, three-phase windowed warmup adaptation
  (fast–slow–fast), multinomial trajectory sampling, preallocated
  depth-indexed tree stack (zero heap allocations per step after buffer
  initialization), and reversible cross-boundary subtree-join U-turn checks.
- **Reverse-mode allele-frequency adjoints**:
  - `src/spanning_series.{h,cpp}`: exact $\partial \log \mathrm{Pr}(\text{observed alleles}) / \partial p$
    through the spanning-series sum.
  - `src/transmission_process.{h,cpp}`: exact $\partial \log L / \partial p$
    across plain, clone-sharing, and relatedness lineage-count laws.
  - `src/family_founder_law.{h,cpp}`: exact $\partial \log L / \partial p$
    through two-parent related groups, partial members, free-origin outsiders,
    and nested outcrosses.

### 3. Three-block site-field NUTS schedule

Each sweep under `site_field_sampler = "nuts"` runs three Hamiltonian blocks
targeting the exact conditional posterior at the chain's temperature $\beta$:

1. **`joint` (dense mass matrix, per locus)**: updates the coupled
   non-centered site-field offsets and ancestral frequency ILR coordinates for
   locus $l$.
2. **`anc_held` (diagonal/dense mass matrix, per locus)**: updates the
   ancestral frequency ILR coordinates holding the centered site-field surface
   fixed, breaking the `p_anc`–offset ridge.
3. **`hyper_centered` (dense 3D mass matrix)**: updates unconstrained
   `(logit(variance), logit_scaled(length), logit(nugget))` holding the
   centered site-field values fixed across all loci.

All NUTS adapter state (step sizes, dual-averaging accumulators, mass matrices,
and warmup window state) is serialized in checkpoints (`src/state_io.h`,
`src/checkpoint.cpp`, `design/specs/store-layout.md`) so `resume_mcmc()` is
bit-identical on the Window grid. Post-burn-in diagnostics are reported in
`fit$site_field_nuts_diagnostics` (`design/fit-object.md`).

## Verification

- **Exact gradient and assembly probes** (`tests/testthat/test-site-field-nuts.R`,
  `src/site_field_nuts_probe.cpp`): finite-difference checks of `helmert_ilr`,
  `SpanningSeries`, `TransmissionProcess`, `UrnFounderLaw` (including
  families, partial members, outsiders, and outcrosses), and all three
  site-field potentials agree to $< 10^{-7}$ relative error; full potential
  assembly matches `Chain::calc_new_prior()` + `Chain::calc_new_llik()` +
  log Jacobian to $< 10^{-4}$ (float32 storage precision).
- **State consistency and bit-identity**: `sweep_state_probe` passes across
  all five model modes (`none`, `clones`, `kin_tables`, `descent`, `outcross`);
  default `"rw"` output is bit-identical to `e77c835`; `exact_resume.R`,
  `geweke_reload.R`, and `summaries_duckdb.R` pass.
- **Geweke calibration** (`SITE_FIELD_SAMPLER=nuts data-raw/site_field/geweke.R`):
  passes across all five modes (`plain`, `clones`, `kin`, `descent`, `outcross`).
- **Zambezi benchmark** (`data-raw/profiling/site_field_nuts_bench.R`, 4 chains,
  installed `-O2` build):
  - Plain site field: 1.42× faster per sweep, 0% divergences, ESS/CPU-second
    gains of 6.02× on `site_field_variance` ($\hat{R}$ 1.181 → 1.022), 5.03×
    on `site_field_nugget`, and 5.79× on median ancestral frequencies.
  - With two-parent related groups (`max_tree_depth = 5`, `target_accept = 0.90`):
    +1.8% sweep time, 1.38% divergences, ESS/CPU-second gains of 4.64× on
    `site_field_variance`, 4.79× on median ancestral frequencies, and 3.54× on
    median site allele frequencies.

## Consequences

- `src/block_nuts.h`, `src/helmert_ilr.h`, and the reverse-mode adjoints in
  `src/spanning_series.*`, `src/transmission_process.*`, and
  `src/family_founder_law.*` provide a reusable C++17 foundation for
  gradient-based samplers elsewhere in MOIRE (such as F-model allele
  frequencies and read-count within-host parameters).
- Because `site_field_sampler = "rw"` stays the default, existing scripts,
  Paper 1 benchmarks, and stored checkpoints remain unaffected until `"nuts"`
  is explicitly opted into.
