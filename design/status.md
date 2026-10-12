# MOIRE-PS status

Where each model feature stands on `moire-ps`, as of 2026-10-06. Decisions
are in `adr/` (indexed in `adr/README.md`); terms in `../GLOSSARY.md`; "build
log" below is `history/moire-ps-build-log.md`. Update this file when a
feature changes state.

## Shipped, on by default

- Population mixture with explicit labels; `num_populations` (default 1).
  ADR-0003. Label moves and `update_split_merge` in `src/chain.cpp`.
- Overfitted mixture: `population_concentration = 0.01`, split-merge every
  sweep. ADR-0004, ADR-0005.
- Falush F-model with a sampled ancestor and a learned drift prior
  (`hierarchical_drift = TRUE`). ADR-0006. `Chain::update_drift`,
  `update_drift_hyper`.
- Label kernel chosen per run, Gibbs or Metropolized
  (`label_gibbs_interval = "auto"`). ADR-0003. `decide_label_schedule`.
- Post-hoc relabelling by ECR against a max-posterior pivot. No ADR; build
  log slice 4. `relabel_populations()` in `R/populations.R`.
- COI and relatedness move through effective COI; collapsed mean-COI move.
  ADR-0007. `Chain::update_eff_coi`, `update_mean_coi_collapsed`.
- Lineage-count law as the within-host seam. ADR-0009. `src/lineage_law.h`.
- Read-count observation model, on when the data carry counts
  (`count_observation = NULL`), dropout from depth (`detection_reads = 20`).
  ADR-0010. `src/count_observation_model.cpp`, `load_long_form_data()`.
- Error-rate priors centred at 0.005 false positives and 0.1 false negatives
  per locus. ADR-0009 postscript; "Error rate priors" in `?run_mcmc`.
- Fit report: a sample table and a parameter table, `check_fit()`, no
  P(polyclonal). ADR-0011. `R/fit_summary.R`.

## Opt-in

- Per-population mean COI, `population_coi = TRUE`. ADR-0008.
- Co-transmission model, `co_transmission = TRUE`; ω_k is scored in the
  label moves since e2c2e26. ADR-0009.
- Spatial frequency surface and spatial eCOI prior, `spatial = TRUE`
  (requires `num_populations = 1`). ADR-0012 (proposed).
  `src/spatial_field.cpp`, `R/spatial.R`.

## Exploratory: do not publish the numbers

- ω_k. It fails the across-locus dispersion check on Namibia (ADR-0009). It
  needs multiallelic markers, `num_populations > 1` on structured data, and
  error-rate priors from the assay.
- Shared clones, `clone_sharing = TRUE` (ADR-0014), with the founder
  mismatch rate learned. Not yet with co-transmission or the spatial
  surface. Leaves "exploratory" when ADR-0014's five checks pass; its
  "Results" section has them as of 2026-10-12. Checks 1 (bit identity),
  3 (recovery, rare-allele frequencies) and 4 (one occupied population at
  K = 8 on 97.7% to 99.3% of steps) pass. Check 2 is marginal: ρ, γ, η
  and the founders calibrate, the number of shared clones leans high
  (rank mean 0.481, KS p = 0.007, 2000 replicates). Check 5 fails: 83.5%
  of Dcifer's near-clonal pairs on Zambezi, against 90%, though the K = 8
  chains agree (one population each). Clone sharing costs 3.5x to 5.9x
  per sweep. Scripts in `data-raw/shared_clone_checks/`.
- Clone families, `clone_families = TRUE` (ADR-0015), over shared
  clones. Leaves "exploratory" when ADR-0015's
  five checks pass. So far: bit-identical chains with families off
  (clone sharing on and off), the exact clone-slot test extended to
  families, and one simulation at φ = 0.6 (family ARI 1, φ inside its 90%
  interval, clone recovery as without families; `test-clone-sharing.R`).
  Reported: co-family, posterior families, families per step, φ in the
  parameter table and `check_fit()`'s low-φ flag. Not yet: calibration of
  φ and δ, φ = 0.85, no real families, Zambezi.
  K > 1 (ticket 04): family groups change population whole; the state
  probe, the clone-slot probe at K = 2 and an exact probe of the
  group-label move (`group_label_probe`) are clean, and chains with
  families off are bit-identical. The checks in
  `data-raw/shared_clone_checks/` (2026-10-12, `families` argument) do not
  yet pass. Two populations: with simulated families, two of three
  distinct chains find them (ARI 0.967, 0.934) and one puts every sample
  in one population (ARI 0); on the data without families all four
  chains do (ARI 0). The collapsed chains hold about 60 clones (truth 13)
  in large families that stand in for the populations, sit about 300 to
  450 log units lower, and the group-label move's 512-class cap leaves
  51% to 72% of their group visits in place (under 1% otherwise; raising
  it to 4096 did not help). With `clone_formation_fraction = 0` every
  chain finds the populations (ARI 0.93 to 1). One population at K = 8:
  without real families all four chains pass (96.7% to 99.7% of steps
  with one population); with simulated families two pass (98.7%, 97.3%),
  one keeps a spare population of three non-carriers and one sits at
  φ = 1 with its clones split into single-carrier clones of one family;
  `clone_formation_fraction = 0` makes this worse (one of four). Holding
  the family moves still during clone formation fixed neither.

## Parked

- COI-law sensitivity sweep on stored e draws (ADR-0002, ADR-0007).
- Phased strain proportions (build log slice 10, model (c)): one observation
  per host does not identify the minor lineage.
- Per-allele detection λ = D·c/m (build log slice 10).
- Per-locus pooled ε⁺; per-population ε (ADR-0007; build log §5).
- The default relatedness prior is flat (`r_alpha = r_beta = 1`) and
  inflates m at fixed e (ADR-0009).
- Hierarchy on λ_k (ADR-0008); concentration hyperprior (ADR-0005);
  ancestral-table hyperprior; non-centred drift move; conjugate table
  updates.
- Parallel tempering with K > 1: relabel at swap time?
- Full Namibia at K_max ≥ 20 (K_max = 8 saturated).
- Beta-binomial lineage count for the dispersion misfit (ADR-0012 open
  questions).
- Performance left on the table: binomial-weight recurrence, the
  `k_ie_max` crossover in `src/prob_any_missing.cpp`, folding the float
  eCOI sites onto `effective_coi()`.

## Dropped

- K = 1 bit-identity to master 3.7.0 (Jacobian fix, ADR-0005).
- eCOI marginal model with an e = 1 atom, and the post-hoc recovery module
  (`history/posthoc-coi-relatedness-recovery.md`; ADR-0002, ADR-0007,
  ADR-0011).
- Restricted-Gibbs split-merge scans (build log §5).
- Surface plus discrete populations in one fit (ADR-0012, rejected).
