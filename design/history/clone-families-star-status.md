# Clone families under the star: status notes to 2026-10-19

The "Exploratory" entries of `../status.md` for clone families under
ADR-0015's star founder law and for related groups before ticket 12, moved
here when related groups became the clone-family model (ADR-0016, ticket
12). Kept for the detail; the star is no longer in the code.

- Clone families, `clone_families = TRUE` (ADR-0015), over shared
  clones. Leaves "exploratory" when ADR-0015's
  six checks pass (amended 2026-10-14: Dcifer dropped, a recovery check on
  relatedness simulated by meiosis added, calibration's lean taken as slow
  convergence, no comparison study before the merge). Since ticket 11
  (2026-10-14) the family concentration grows with the shared clones,
  δ = (n - 1)(1 - ξ)/ξ, and the family joining rate ξ ~ Beta(1, 1) is
  learned; on Zambezi ξ is about 0.3 and families of two or more per step
  10, where δ = 20 had 20. Simulated checks are judged on rates over data
  seeds: check 3 passes; check 4, now co-family calibration on data drawn
  from the prior (ticket 12), passes but for the lowest bin (0.9% of
  pairs called unrelated are relatives); with families, 3 of 18
  two-population chains merge the populations (as under δ = 20). Ticket 06 (2026-10-13; ADR-0015's "Results"): checks
  1 (bit identity with families off), 3 (family recovery) and 5 (Zambezi,
  99.7% of near-clonal pairs same-clone or same-family) pass; check 2
  (calibration) fails, the posterior holding more shared clones and more
  founders at allele 1 than the truth, under investigation; check 4 (no
  real families) fails on three of thirteen data sets, chance look-alike
  clones joined at δ's default, which a larger δ (or one growing with the
  number of shared clones) removes at a cost to weak two-clone families.
  About 160 ms a sweep on Zambezi at K = 8, 5.5x a plain sweep. Earlier
  notes: So far: bit-identical chains with families off
  (clone sharing on and off), the exact clone-slot test extended to
  families, and one simulation at φ = 0.6 (family ARI 1, φ inside its 90%
  interval, clone recovery as without families; `test-clone-sharing.R`).
  Reported: co-family, posterior families, families per step, φ in the
  parameter table and `check_fit()`'s low-φ flag. Not yet: calibration of
  φ and δ, φ = 0.85, no real families, Zambezi.
  K > 1 (tickets 04, 04b): family groups change population whole; only
  clones of two or more carriers join families; φ's prior is Beta(4, 2)
  on [0, `family_copy_max` = 0.95]; labels start uniformly random. The
  state probe, the clone-slot probe (clones entering and leaving the
  family process, K = 1 and 2) and `group_label_probe` (a family group
  holding a clone carried once) are clean, and chains with families off
  are bit-identical. Checks in `data-raw/shared_clone_checks/`
  (2026-10-12, seeds as in the scripts): from random labels the clone-family
  fits pass both checks in every chain: one population at K = 8 in 99.3%,
  99%, 98%, 97.3% of steps (simulated families) and 99%, 99.3%, 97.3%,
  99.7% (none), and two populations at ARI 0.967 and 1 (clone sharing
  alone too; at K = 8 not rerun). There φ sits at 0.91 to 0.95, against
  its cap, with 13 to 17 shared clones (truth 10) and 2 to 4 families of
  two or more clones even without simulated families, which ADR-0015's
  check 4 will have to weigh. Tried and dropped (ADR-0015, "Amended after
  ticket 04"): starting labels from the end of a 200-sweep fit without
  clone sharing. Two populations passed (clone families ARI 0.967 and
  0.967 with simulated families, 1 and 1 without), but at K = 8 two of
  four chains kept a spare population all run with simulated families
  (96.7%, 0%, 100%, 0% of steps with one population; clone sharing alone
  99.7%, 97%, 98%, 0%) and one without (97.3%, 97.7%, 0%, 99.3%; clone
  sharing alone 99%, 85.3%, 96.3%, 96.3%), the failing chains at lower
  log-likelihood than the random-label chains. The spare population is
  the two carriers of a
  simulated clone with two carriers: the plain fit puts them with a few
  other samples, the clone layer drains the others, and the two then
  carry no shared clone, their population's table explaining them.
  Formation staged in a temp build (families frozen for the first half
  of formation, labels held throughout), from the plain start, left one
  of four K = 8 chains failing either way (with families 97.7%, 0%, 98%,
  99.3%; without 96%, 95%, 5%, 99%).
  After the split diagnosis (ticket 04c): δ ~ Gamma(20, 1), and a clone
  split-merge (`src/clone_split_merge.cpp`), up to 20 attempts a sweep,
  held through clone formation when K > 1 (run during it, merges among
  random labels glued the two simulated populations into one, ARI 0).
  Its sequential allocation scores the two pieces' founders as one
  family; scored apart, a one-carrier piece lost every carrier and
  duplicate pieces of one clone could not merge (reverse split e^-35).
  The exact probe covers it (two scenarios added, red on three planted
  errors), the state probe is clean, and clone sharing's chains are
  bit-identical. Checks (2026-10-12, 4 chains unless noted, seeds as in
  the scripts): with no real families, K = 1 has no family-only pairs in
  any chain (diagnosis: 427) and co-carries 100%, 100%, 99.5%, 99.7% of
  true clone-mates; K = 8 from random labels 99.7%, 99.7%, 99.7%, 99.5%
  (diagnosis: 10%), φ's 90% upper bound 0.80 to 0.86. Simulated families:
  at φ = 0.85 family ARI 0.967, 0.967, 1, 0.999; at φ = 0.6 0.950, 0.943,
  0.943, 0.889 with 300 burn-in sweeps and 0.950, 0.967, 0.943, 0.957
  with 1000; φ inside its interval in every chain. One population at
  K = 8 holds at the end of every chain, in 85% to 99.7% of steps (04b:
  97% to 99.7%), two populations ARI 1 and 0.934
  (simulated families) and 1 and 1 (none). The move costs 78% more run
  time at K = 1 and 20% at K = 8 on 120 samples; it accepts about 0.1% of
  attempts, more where pieces of one clone come and go.
  Zambezi at K = 8 (4 chains, 2,500 burn-in and 2,500 sampled sweeps,
  47 minutes): 99.9% of Dcifer's 701 near-clonal pairs same-clone or
  same-family (chains 99.7% to 99.9%), 80.6% co-carried (ADR-0014 under
  Beta(1, 19): 83.5%); φ 0.62 to 0.70 by chain, 90% intervals 0.59 to
  0.67 and 0.65 to 0.76 at the extremes, so φ mixes slowly between
  chains; 19 families of two or more clones per step, adding 315 pairs
  (Dcifer r median 0.60; prototype 254 at 0.74); one occupied population,
  chains' labels ARI 1. At K = 1 with no real families one chain of four
  ends at φ 0.91, near its cap, with its clone-mates still co-carried.
  Five clone split-merge attempts a sweep instead of 20 (2026-10-13,
  saving about 20 of 181 ms a sweep on Zambezi at K = 8) fail these
  checks: three of four K = 1 chains end at φ about 0.91 with true clones
  split, one K = 8 chain does too, and one two-population chain with
  families collapses to one population (ARI 0). The cap stays at 20.
  2026-10-15 (ADR-0015, "formation holds families only"): clone
  formation no longer holds the labels, and split-merge's table proposal
  counts each clone once. Two populations 18 of 18 chains correct; K = 8
  one-population 22 of 24 chains at one population in ≥ 89% of steps;
  Zambezi passes the amended check 5 (populations made of carriers
  absorbed in every chain) but keeps one or two groups of 11 to 22
  samples that are not clones, as populations in some chains and as
  clone carriers in others. The one-population Zambezi of earlier runs
  was formation's trap.
  2026-10-15, check 6 (ticket 10; `meiosis_recovery.R`,
  `simulate_meiotic_data()`): on relatedness simulated by meiosis, 100
  samples, 30 loci, 5 data seeds x 2 fit seeds x 4 chains, it passes.
  With crosses, clone ARI median 1 (39 of 40 chains ≥ 0.95), family ARI
  median 1 (40 of 40 ≥ 0.9), the 4 true families in every chain, φ 0.70
  to 0.76; with clones only, no posterior-majority family in any chain,
  φ 0.45 to 0.65 (one chain 0.91). Frequency error below deduplicating by
  the true clones in all 20 fits.
- Related groups (ADR-0016, proposed 2026-10-17; not built). A small
  population and a clone family predict the same pairwise allele sharing
  at F = φ², so which holds a related subset of samples is not identified
  (Zambezi's 22- and 11-sample groups, split by chain); that it is
  related is. First a pairwise summary of shared recent ancestry by any
  route on the current model; then, staged and gated, clone families
  become related groups (a Pólya urn over an explicit group table at one
  shared drift, clones carried once allowed in), with populations held to
  low drift. Model in `specs/related-groups.tex`; stages in ADR-0016.
  Built so far: the urn founder law for clone families, opt-in
  (`family_founder_law = "urn"`, ticket 04), one shared family drift F;
  population checks no worse than the star's. `simulate_data()` draws urn
  families (ticket 05); the sampler without data matches it to 0.6%, and F
  and ξ calibrate (the clone counts' lean is the star's, ADR-0015).

