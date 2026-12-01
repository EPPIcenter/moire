---
status: accepted (amended by ADR-0029: NUTS promoted to default for freq_sampler, site_field_sampler, and within_host_sampler)
date: 2026-11-29
---

# Release defaults for `run_mcmc()`: `r_beta = 3`, two-parent related groups, and removal of parked exploratory paths

Amends ADR-0007 (within-host relatedness prior), supersedes ADR-0012 (drops the
rank-one continuous surface), and narrows ADR-0016 (removes `group_exchange`
and `targeted_tempering`; keeps `group_parents = 0L` as opt-in).

## Decision

1. **Weakly informative within-host relatedness prior (`r_beta = 3`).**
   `run_mcmc()` defaults to `r_alpha = 1`, `r_beta = 3` (mean 0.25) instead of
   the flat `Beta(1, 1)` inherited from master (ADR-0007). Pass `r_beta = 1`
   to recover the flat prior.
2. **Ergonomic defaults for shared clones, related groups, and known sites.**
   - `max_shared_clones` defaults to `4L` (was `3L`).
   - `clone_families = TRUE` automatically enables `clone_sharing = TRUE`
     unless `clone_sharing = FALSE` is passed explicitly.
   - `group_parents` defaults to `2L` (two-parent law with `parent_sides = TRUE`,
     `descent_share = TRUE`, `founder_mismatch_beta = 1e5`); the Pólya-urn
     group table remains available via `group_parents = 0L`.
   - `free_origin = NULL` resolves to `TRUE` when `population_labels` has two
     or more sites with `clone_families = TRUE` and `group_parents > 0L`, and
     `FALSE` otherwise.
   - `site_field = NULL` resolves to `TRUE` when `site_coordinates` is given,
     and `FALSE` otherwise.
   - Plain `run_mcmc(data)` continues to run the single-population model
     (`num_populations = 1`, `clone_sharing = FALSE`, `clone_families = FALSE`,
     `site_field = FALSE`, `free_origin = FALSE`).
   - `co_transmission = FALSE` and `outcross = FALSE` stay off by default as
     experimental layers.
3. **Remove parked dead-end options.** Remove `spatial = TRUE` (ADR-0012),
   `group_exchange` (ADR-0016 ticket 16), and `targeted_tempering` /
   `tempered_samples` / `tempering_*` (ADR-0016 tickets 14–15) from R, C++,
   and the test suite. Standard parallel tempering (`pt_chains`) and the
   per-allele Gaussian-process `site_field` stay.

## Evidence

- **`r_beta = 3`:** ADR-0007 noted that the flat `Beta(1, 1)` prior leaves
  unidentifiable mass near `r = 1`, inflating integer COI at fixed effective
  COI (ADR-0009 opening). `Beta(1, 3)` retains support across realistic
  within-host relatedness while eliminating that ridge inflation; every arm of
  the 50-field Paper 1 benchmark (`paper1_v2`, 26–150 loci) ran with
  `r_beta = 3`.
- **`max_shared_clones = 4L`:** The Namibia slot-cap sensitivity run
  (`N = 2,585`, caps 3, 4, 5) showed cap 3 still truncated a small tail of
  high-COI multi-clone carriers while cap 4 matched cap 5 at lower cost.
- **3-argument Paper 1 API:** `run_mcmc(data, population_labels = sites,
  site_coordinates = coords, clone_families = TRUE)` resolves to Paper 1's
  model (`paper1_run.R`) at the updated `max_shared_clones = 4L` cap
  (`paper1_run.R` ran at the previous default `3L`) without requiring 10+
  opt-in flags.
- **Removed experiments:** ADR-0017 showed the rank-one `spatial = TRUE`
  surface cannot represent neutral isolation by distance (superseded by
  per-allele `site_field`), `group_exchange` rarely accepted on multi-clone
  carriers, and `targeted_tempering` added ~10x runtime without resolving
  unlabelled `K > 1` home switching.

## Consequences

- `run_mcmc(data)` posteriors on integer COI and within-host relatedness shift
  downward wherever samples sit near `e ~ 1`; effective COI is unchanged.
  Callers wanting master's flat prior pass `r_beta = 1`.
- Existing callers relying on the Pólya-urn group table with `clone_families =
  TRUE` must pass `group_parents = 0L` explicitly.
- Passing any removed option (`spatial`, `group_exchange`,
  `targeted_tempering`, etc.) to `run_mcmc()` stops with R's `unused
  argument` error (or `unknown option` if `resolve_mcmc_args()` is called
  directly).
