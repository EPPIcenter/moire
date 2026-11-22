# MOIRE-PS status

Where each model feature stands on `moire-ps`, as of 2026-10-22. Decisions
are in `adr/` (indexed in `adr/README.md`); terms in `../GLOSSARY.md`; "build
log" below is `history/moire-ps-build-log.md`. Update this file when a
feature changes state.

## Shipped, on by default

- Population mixture with explicit labels; `num_populations` (default 1).
  ADR-0003. Label moves and `update_split_merge` in `src/chain.cpp`.
  Its use without labels is a minority from another population: fitted
  as one population, such data give 16 to 535 false close kin pairs in
  the minority and chains that split; two inferred populations remove
  them as well as the true labels do (ADR-0017 step 7, 2026-11-17).
- Overfitted mixture: `population_concentration = 0.01`, split-merge every
  sweep. ADR-0004, ADR-0005. On isolation by distance its populations
  follow the sampling frame, at even sampling too (ADR-0017): read them as
  local frequency tables, not as demes, and K not as a count of them.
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

- Known sites as populations, `population_labels` (ADR-0017, "Next" step
  3, built 2026-10-31): one population per site with its labels fixed, so no
  label, split-merge or exchange move runs and the mixing weights are not
  sampled; each site's table is drifted from the shared ancestral table.
  Runs with `population_coi`, clone sharing and clone families (groups
  stay within a site) and targeted tempering; not with `spatial = TRUE` at
  more than one site. Recovery on simulated uneven sites in
  `data-raw/site_labels/`; the slow test is in
  `data-raw/slow_checks/test-site-labels.R`.
- Per-population mean COI, `population_coi = TRUE`. ADR-0008.
- Co-transmission model, `co_transmission = TRUE`; ω_k is scored in the
  label moves since e2c2e26. ADR-0009.
- Spatial frequency surface and spatial eCOI prior, `spatial = TRUE`
  (requires `num_populations = 1`). ADR-0012 (proposed). Its one neutral
  score fits a cline shared across loci, not neutral isolation by
  distance (ADR-0017).
  `src/spatial_field.cpp`, `R/spatial.R`.
- Low-drift population prior, `max_population_drift` (default 0.99, uncapped): the
  drift prior truncated to [1e-6, `max_population_drift`]. ADR-0016, tickets
  10 and 11: on its own the cap does not stop kin groups forming
  populations; it stays an option at its default.

## Exploratory: do not publish the numbers

- ω_k. It fails the across-locus dispersion check on Namibia (ADR-0009). It
  needs multiallelic markers, `num_populations > 1` on structured data, and
  error-rate priors from the assay.
- Shared clones, `clone_sharing = TRUE` (ADR-0014), with the founder
  mismatch rate learned. Not yet with co-transmission or the spatial
  surface. Leaves "exploratory" when ADR-0014's five checks pass; its
  "Results" section has them, rerun under η ~ Beta(1, 49) on 2026-10-13.
  Checks 1 (bit identity), 2 (calibration, 6000 replicates; the earlier
  lean in shared clones was the first 2000 seeds) and 3 (recovery,
  rare-allele frequencies) pass. Check 4 fails under the new η default:
  one K = 8 chain of four holds two populations on one-population data,
  where Beta(1, 19) passes; the default may belong with the mode. Check 5
  is chain agreement on Zambezi since 2026-10-14 (Dcifer dropped,
  ADR-0015), and the chains agree. The layer leaves "exploratory" with
  clone families, not alone (ADR-0015, 2026-10-14). Clone sharing costs about 2.5x to 3.5x a plain sweep
  on Zambezi after the 2026-10-13 speed-ups. Scripts in
  `data-raw/shared_clone_checks/`, timing in `data-raw/profiling/`.
- Clone families, `clone_families = TRUE`, fit related groups (ADR-0016,
  accepted for K = 1 at ticket 12, 2026-10-19; ADR-0015's partition prior,
  joining rate and clone formation stand). A group's clones draw their
  founders from its group table, a Dirichlet draw around its population's
  frequencies at one learned group drift F on [0.4, 0.9] (the floor,
  `group_drift_min`, keeps groups to clones and full siblings, ADR-0017);
  every clone with
  a carrier, carried once included, is in the group process; the tables
  are summed out except in the group-label move. `summarize_shared_clones()`
  reports `post_related` (the identified, route-invariant relatedness),
  co-family, posterior families and posterior groups with `group_share`.
  Fresh fits need about three times the burn-in. ADR-0015's checks, rerun
  at ticket 12 (ADR-0016, "Ticket 12"): 1 (bit identity) and 6 (meiosis)
  pass; 2 passes on F and ξ with the clone counts' lean, and a Geweke lean
  of about 1% in F and ξ with data is open; 3 passes at F = 0.72 and at
  F = 0.36 on recovery but F's interval holds the truth in 14 of 20
  chains; 4 misses in the lowest bin and over-calls 0.1 to 0.5; 5 passes
  at K = 1 and at the 0.15 cap, fails in one chain of eight uncapped. The
  population checks pass (23 of 24, 18 of 18). At K > 1 chains settle on
  one home per kin group (population, group, or group inside a broad
  population) and keep it; targeted tempering (tickets 14, 15) does not
  make them agree at a practical cost; that work is parked (ADR-0017).
  Stays exploratory. On a stepping-stone landscape with no kin, related
  groups at group drift about 0.2 hold nearly every sample and follow the
  sampling frame as K = 8's populations do (ADR-0017); this is open and
  blocks leaving exploratory. `group_parents = 2` (or 3 with
  `population_labels`) replaces the group table with that many parents
  summed out (ADR-0017 step 1b, 2026-11-01); with the founder mismatch
  rate held near 0 (`founder_mismatch_beta = 1e5`) it halves the false
  kin, but it fails the gate too, and so do known sites, a tight prior on
  ξ and 150 loci (ADR-0017, 2026-11-05). The fix proposed is a background
  that resolves local drift (step 4). Its first piece, `free_origin`
  (with `population_labels` and `group_parents`), gives each related group
  an origin site whose table its parents come from; `site_freqs` fixes the
  sites' tables for validation. Exploratory; the exact probe passes
  (`test-free-origin.R`). With the true deme tables fixed it passes the
  gate (no false kin, kin kept; ADR-0017 step 4, 2026-11-06). Stage 2,
  `site_field` (with `population_labels` and `site_coordinates`), puts a
  Gaussian-process prior across the sites on their log frequencies in
  place of the F-model (`src/site_field.cpp`); the Geweke check passes
  (`data-raw/site_field/geweke.R`). Over three replicates of the gate it
  removes the false kin (0.000 within 5 km at deme sites, at most 0.029
  with 2 × 2 blocks, against 0.11 to 0.49 at K = 1). It keeps kin when
  sites hold many more hosts than a kin set and are as fine as the drift
  the loci resolve: blocks at 26 loci (0 to 2 of 8 kin sets lost), deme
  sites at 150 (none lost; blocks there leave false kin, 0.107). Deme
  sites at 26 loci lose 2 to 3 sets a fit, mostly kin that fill a deme of
  three hosts (ADR-0017 step 4, 2026-11-08). COI error stays above K = 1's.
  `descent_share` (ADR-0017 step 6, built 2026-11-16; on by default
  with `group_parents` 2 or 3 from that day, decided with the user on the
  simulation gate) gives each clone of a group a descent share, so a relative
  between a member and none has a description: planted half relatives
  are called unrelated without it and chains split on three-quarter ones.
  Exploratory: the exact probe, the state probe and Geweke pass. On
  simulations it calls no more false close kin and keeps planted clones
  and sibships; it finds a half relative in 18 chains of 24 (none
  without it) at about a tenth more run time, but a few chains keep such
  clusters apart all run (ADR-0017 step 6, 2026-11-16). With
  `free_origin` at two or more sites every clone also has an outsider
  origin, the site of the alleles it did not take from its group's
  parents, local with a sampled rate (`outsider_local_alpha`, `_beta`;
  parent law, second version, built 2026-11-19). Exploratory: the exact
  probes, the state probe and the site-field Geweke check pass; no
  simulation gate yet. With two parents every group also holds a parent
  likeness h, the chance that its parents are one genome at a locus,
  sampled with the group (`parent_likeness_alpha`, `_beta`; parent law,
  second version, (c), built 2026-11-19), in place of the estimate
  read after the fit. Exploratory: the law's sums, the state probe, the
  exact probes with h on two points and the Geweke checks pass and catch
  planted errors. On simulated sibships it follows h's exact posterior
  given the true group: selfed ones read 0.80 to 0.89 and outbred ones
  0.23 to 0.30 at 26 loci, where the prior holds an outbred h up, and
  0.95 to 0.98 and 0.04 to 0.06 at 150; selfed members' shared descent
  0.92 to 0.96 (ADR-0017, amendment of 2026-11-19). A sweep costs about
  13% more on that data. With two parents every clone of a group also has
  a side, one parent at every locus or a parent chosen afresh at each
  (`parent_sides`, on with `group_parents = 2`; `member_side_alpha`,
  `_beta`, `partial_side_alpha`, `_beta`; parent law, second version,
  (b), built 2026-11-19), so half siblings through one or opposite
  parents, a sampled parent with its offspring and a member's own
  offspring have a description. Exploratory: the law's sums, the state
  probe, the exact probes with sides enumerated and the Geweke checks pass
  and catch planted errors; on pedigree simulations see ADR-0017's
  amendment for sides. A sweep costs about 65% more (the family step and
  the slot move sum three sides). The slot move's new clone weighs only
  the 20 related groups sharing founders with the sample at the most loci
  (`slot_group_limit`, default 20 from 2026-11-20; 0 weighs every group);
  other moves join any group, so the target is unchanged. The exact
  probes, planted errors and Geweke checks pass with the limit binding;
  on the Namibia data a sweep fell from about 59 to 10 seconds, and on
  Zambezi the clone-sharing and group summaries mixed 1.5 to 3 times
  better per CPU second (one set of 4 chains per limit).
  Two moves from 2026-11-21: a group's levels and sides together (the
  group-status move, with descent shares or sides and no outcrosses), and
  two of a sample's clones exchanging their founders at a locus (the
  founder-phase move, with clone sharing). The second ended first-degree
  relatives being read worse past 50 loci where their hosts carry other
  strains: full siblings with both hosts so read at 0.96 at 150 loci
  (0.51 before) and at 0.48 to 0.50 shared descent. Both pass their exact
  probes with planted errors and the Geweke checks (ADR-0017, amendment
  of 2026-11-22). Relatives in hosts of three or more strains stay hard
  to read at loci of few alleles, which is the data's limit.
  `summarize_shared_clones()` and `summarize_kin_rates()` read the shares:
  a pair's shared descent, with its group's parent likeness, and
  `post_related` at 0.3 or more. On planted kin that calls no more false
  related pairs than a half for every group and reads full siblings at
  0.52 (Dcifer: 0.66, and hundreds of neighbours significant).
  `outcross` (ADR-0017 step 8, being built 2026-11-17; off by default)
  lets partial members of one group share an outsider parent, so a
  sibship nested in another has a description, and the outcross exchange
  moves a whole group into an outcross of another and back. Exploratory:
  the state probe and the exact probe pass, with the outcross exchange
  too, and a first gate on this machine: planted nested kin are read as
  an outcross by 16 of 16 chains and lineage pairs (none without it), at
  0.48 within the sibship and 0.25 to 0.28 with the other, an unrelated
  sibship is never linked, and plain planted kin and no kin give no
  outcross at all. A sweep with outcrosses present costs 63 ms against
  61 without. The Geweke check with outcrosses passes at K = 1 and with
  free origins (every |z| at or below 2.04) and catches planted errors
  in the family step, the blocks' prior and the open sum.
  The star's history is in
  `history/clone-families-star-status.md`.
- Kin rates by pair covariates, `summarize_kin_rates()` (ADR-0017, "Next"
  step 2): `post_related` binned by distance, time apart, site or a
  covariate of the user's, with an interval over the per-step rates. Built
  2026-10-31. It reads the relatedness of the clone-sharing layers, so it
  is as exploratory as they are, and on isolation by distance it carries
  the related groups' false positives until the group drift floor (step 1)
  lands.
- Targeted parallel tempering, `targeted_tempering = TRUE` or
  `tempered_samples`: tempered chains heat only the tempered samples'
  likelihood (`tempering_terms = "likelihood"`, the default) or only their
  transmission terms (`"transmission"`), the samples chosen after
  `tempering_freeze_fraction` of burn-in or given. ADR-0016, tickets 14
  and 15. Off by default; off, chains are bit-identical to fits without
  it. At K = 8 on Zambezi it moves the kin groups between a population
  and a related group where untempered chains never move, but at about
  ten times the cost per sweep the chains still disagree after 12,000
  sweeps, so ADR-0015's open item stays open at K > 1. Work on it is
  parked (ADR-0017).
- Population-group exchange move, `group_exchange = TRUE` (with clone
  families and K > 1): an absorb turns a population into a related group
  of a larger one, each sample given a new clone of it; a release turns a
  group into a population of its own. ADR-0016, ticket 16. Exact (probes
  in `test-group-exchange.R`), off by default, and off the chains are
  bit-identical to fits without it. On Zambezi at K = 8 it accepted 4 of
  about 70,000 attempts and the chains still keep the home they found
  first, because the group state they hold has carriers with two or more
  of the group's clones, which one clone per sample does not reach.
  Options for a next design are in ADR-0016, "Ticket 16"; work on them
  (ticket 17) is parked (ADR-0017).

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
- Performance left on the table: binomial-weight recurrence, folding the
  float eCOI sites onto `effective_coi()`.

## Dropped

- K = 1 bit-identity to master 3.7.0 (Jacobian fix, ADR-0005).
- eCOI marginal model with an e = 1 atom, and the post-hoc recovery module
  (`history/posthoc-coi-relatedness-recovery.md`; ADR-0002, ADR-0007,
  ADR-0011).
- Restricted-Gibbs split-merge scans (build log §5).
- Surface plus discrete populations in one fit (ADR-0012, rejected).
