# Lessons from building MOIRE-PS

Findings from the build that no ADR records: numerical gotchas, verification
practice, and negative results. Each names the build-log section
(`history/moire-ps-build-log.md`) with the detail. Add to it when a session
learns something the next one would otherwise relearn.

## Verifying a sampler change

- Use three tiers, in order: bit-identical by digest, same distribution
  (χ² test), same quantity to rounding (function-level dump). Slice 8.
- Bit identity is weak evidence for changes to the weights, which reach the
  draws only through accept decisions. Test the law directly, e.g. against
  `dbinom`. Slice 9.
- Simulation-based calibration finds what recovery tests miss. It caught
  `sample_latent_genotype` misstating its density under truncation, and a
  sign error that made the joint moves' target π·q². Slice 9.
- A recovery test can pass because a variable is stuck near its start (B
  trapped near its initial value). Slice 9.
- Tests build their own fixtures. Regenerating `mcmc_results` silently
  dropped the legacy shape a test relied on. Slice 9.
- Counting cost instead of timing it keeps the label-kernel choice
  reproducible under a seed. §5, label kernel. It also means a speed-up
  that makes fewer transmission evaluations can change chains under the
  automatic schedule; check bit identity with `label_gibbs_interval = 1`
  too (`data-raw/profiling/bit_identity.R`).
- Time builds installed with `R CMD INSTALL --preclean`. Without it,
  INSTALL reuses the objects `devtools::load_all()` (and so `make test`)
  left in `src/`, which are unoptimised, and a sweep runs about 8 times
  slower. `data-raw/profiling/sweep_moves.R` times each move.
- Data-free runs cannot test a table proposal: the planted error (merge
  counts doubled) went unseen without data and showed at 8 standard errors
  on three loci, comparing split-merge on and off over paired seeds.
  ADR-0015, ticket 13.
- Start Geweke chains at prior draws (`geweke.R START=exact`). Started
  from the initialiser, they keep its high COI for longer than a run of
  200,000 sweeps, and the lean looked like a biased move. ADR-0016,
  ticket 13.
- Size an exact probe by its state count, not its draws. With clones
  carried once in groups the enumerations grew by one to two orders of
  magnitude (five alike samples: 772,819 states, minutes to enumerate),
  and enumeration set `make test`'s time. Check a smaller scenario against
  the planted error before moving a large one under `MOIRE_SLOW_TESTS`
  (`data-raw/slow_checks/run.R`).
  ADR-0016, ticket 12.
- Compare a Geweke summary with its exact prior mean where there is one
  (F / F_max and ξ have Beta priors): the simulator's own estimate adds
  its standard error and hid a 1% lean in F and ξ at z about 2 that shows
  at z 3 to 4 against the exact means. ADR-0016, ticket 12.
- A calibration's paired difference measures only the truth's draw when
  the data barely inform the quantity: check the posterior mean's slope on
  the truth, and the truth's mean against the prior's, before reading it as
  a bias. ADR-0016, ticket 13.

- Judge a speed-up by effective draws per CPU second
  (`data-raw/profiling/ess_per_second.R`), not by time per sweep
  (`cpu_per_sweep.R`, which times CPU rather than wall clock, so a loaded
  machine does not bias it). The first pair move for allele frequencies
  halved the sweep's cost and cut the frequencies' effective sample size
  six-fold.
- Attribute time with the call graph (macOS `sample`, summed per function
  over every call path), not by source line: in optimised builds the
  lines of inlined loops land on the wrong statement.
- On the full Namibia data the per-sample moves that visited samples in a
  shuffled order cost twice as much per sample as at 300 samples, from
  cache misses; in index order (`samples_in_order()`) they barely grow.
- A prior-only check of a proposal is evidence only if it fails on a
  planted error: dropping the pair move's partner-choice term moved three
  statistics at five alleles by 3 to 5.6 standard errors
  (`data-raw/profiling/allele_freq_prior.R`).
- Profile the configuration a fit runs, not one of them. With known
  sites and free origins the clone moves' time went to sums over a clone's
  origin; on Zambezi under the urn it went to a log per family and locus
  in the slot move and a log-sum-exp per family and locus in the clone
  split-merge, which the first profile did not show
  (`data-raw/profiling/kin_moves.R`, `sweep_moves.R`).
- A sum over alleles taken for many tables against one row of log
  weights (a clone's founders summed against every site's table, or every
  family's predictive) costs a log and an exp per term in log space.
  Exponentiate the row once, less its peak, sum in linear space, and
  multiply the loci's masses, with a log only when the product nears the
  ends of a double's range (`src/origin_tables.h`): 5 to 10 times cheaper,
  the same to rounding.
- Identical chains do not show that such a sum kept its precision: the
  clone moves draw from weights held in single precision, so every chain
  of `bit_identity.R` stayed identical through four rounding-level
  changes. Test the function against the direct sum
  (`test-origin-tables.R`).
- Keeping the last exponentials of a row whose alleles mostly share one
  value cost more than taking them: the branch mispredicts where the
  values alternate, and `exp` takes about as long as the miss.
- When `bit_identity.R` reports a difference, compare the chains field
  by field before concluding that the draws moved. A slot move that
  skipped transmission evaluations changed the automatic-schedule
  configurations only in the recorded `label_schedule` (switches per
  evaluation); a build that still added the skipped evaluations to the
  count was identical in every configuration.
- Time a change that moves the chains over several seeds, or after the
  exact changes it sits with: one chain's per-move times then compare two
  states, and at K = 8 from random labels the group-label move alone
  ranged from 26 to 32 ms between seeds.
- Two changes to the founder transmission term gave nothing. Scoring a
  carrier's term once per set of founders within its latent genotype (a
  founder outside it only multiplies by eta) saved no time in the
  group-label move: such a founder already costs about what the term
  without it does. A table of binomial coefficients in place of the
  coverage series' running product and division saved none either: the
  series runs to the sample's COI, two or three terms. What paid was a
  closed form where the latent genotype has one allele, and not scoring
  again what a move had not changed.
- Build `src/` with one test file (`make test-file`) before `make test`
  after a source change. The suite's 8 processes each build it at once
  and can leave a `moire.so` without its registered routines (`object
  '_moire_...' not found` in every probe test); `make clean` and one test
  file put it right.
- A seeded simulation is not portable between machines. The planted-kin
  landscapes (4000 generations of a stepping-stone model) regenerated on
  CoreHPC matched the local ones at two loci and then diverged: a
  last-bit difference flips one draw and the stream never recovers. True
  tables built from the regenerated landscape held about 420 shared
  clones against 26 planted, at a log-likelihood 9000 above the right
  tables'. Copy a simulation's ground truth with its data; check a
  true-table fit's clone count against the truth before reading it.

- A planted error has to be an error. Dropping the old path's
  normalisers from the group-status move's ratio left the probe green
  because every normaliser is at most one: the move was then a rejection
  sampler, which keeps the posterior. Check what a planted change does to
  the kernel before reading an undetected one as a weak test. ADR-0017,
  amendment of 2026-11-22.
- An exact probe over thousands of states has little power in its overall
  chi-square for a bias in a few of them: read the largest standardised
  residual too. A deviation that does not grow with the draws, or that
  one seed shows and eight do not, is not the kernel's: rerun on another
  stream (other moves first, or draws discarded) before hunting it.
- Check a move's weights against the chain's own terms recomputed in
  full (the founder prior and the carriers' terms, both states) when a
  probe leans: it separates a wrong conditional from a noisy probe in one
  short run.
- Chains' mean log likelihoods hundreds of nats apart are not a mixing
  signal by themselves. At 150 loci each chain's own log likelihood
  swung with a standard deviation of 250 to 635; R-hat on it was 1.03 to
  1.05. Compute R-hat, or the log posterior's, before reading the gap.
- Split a simulation's readings by what the model has to work with
  before designing a move. The pedigrees' fall past 50 loci was entirely
  in hosts carrying other strains, which named the cause (phase) that a
  status move had missed.
- A start at the truth tells a trap from a posterior only with the
  chains' behaviour: a start the chains leave, and that the others reach
  at the same rate, is the posterior. `initial_families` gives the groups
  and not the founders, and skips clone formation for the whole fit, so
  its log posterior does not compare with a default start's.
- Keep a testbed that reproduces a failure in seconds
  (`data-raw/shared_clone_checks/mixed_host_siblings.R`, 10 to 30 seconds
  a run): it showed in an afternoon that what remained after the
  founder-phase move was the loci's diversity, where the full pedigrees
  take hours a build.
- Rscript reads its script as it runs. Copying an edited script over one
  a cluster job was started from ended the job with a parse error at its
  next top-level statement, after its fits and before its report.
- A parameter that leaves the likelihood in a state the sampler can reach
  returns its prior there, and the sampler may seek that state out. With
  clone sharing on, relatedness cancelled from the likelihood of a sample
  whose strains were all clones, and the slots filled with clones carried
  once (fill rate 0.97), since that set relatedness to 0 without paying its
  prior; every Paper 1 fit reported relatedness's prior. Fit each opt-in
  layer against the plain model on data without what the layer models
  (`data-raw/clone_sharing_relatedness/repro.R`), and compare a quantity's
  posterior with its prior. ADR-0014, amended 2026-11-29.
- A Geweke check has power only in the states where the laws it compares
  differ. The old and new related-strains laws differ only for samples
  carrying two clones beside other strains: neither data drawn under the
  old law nor an eff-COI move with the old Jacobian moved any summary over
  48 chains at the default setting. Summaries over those samples and a
  higher COI (`MEAN_COI_SHAPE`) showed the Jacobian at z 2.5 and still not
  the law. Check a law against enumerated draws, and plant the error
  before reading a pass. ADR-0014, amended 2026-11-29.

## Numerics

- All MH decisions go through `mh_reject`. `sample_constrained` overflowed
  `exp` and gave a NaN proposal; `-inf + NaN` passed the MH test and hung
  the gamma sampler. Slice 8.
- A uniform can be exactly 0. The sampler's is a float of 24 random bits,
  0 about once in 2^24 draws; its log is −∞, and `log u > log ratio` is
  then false for a proposal of zero target, which was accepted. Moves
  propose such states all the time and rely on rejection (about 370 a
  sweep on the 2,585 Namibia samples: a COI below a kept latent genotype's
  size), so a 40,000-sweep fit expects about one. It showed as a
  log-likelihood of −∞ for two recorded steps. `mh_reject` now rejects a
  ratio of zero outright, still drawing its uniform so that chains keep
  their streams, and `eff_coi_commit`'s inverse-CDF draw skips a COI of
  zero mass (`acc >= u` passed it at u = −∞). Draws that compare strictly
  (`u < acc`: the categorical draws, the swap test) are safe.
  `test-mh-decision.R` holds a seed whose first uniform is 0.
- The running totals count non-finite terms separately, so a −∞ proposal
  leaves no NaN on restore. Float terms sum exactly in double. Slice 8.
- Per-locus offsets travel with stored terms. Reading them from scratch
  shifted the collapsed λ move by 550 nats; the posterior comparison caught
  it. Slice 8.
- The lineage law is evaluated in linear space: q = 0 or 1 gives log 0 and
  then NaN. Bit identity depends on the complement-index summation order.
  Slice 9.
- The spanning probability, the chance that d lineages carry every latent
  allele, is computed by positive-term series in double
  (`src/spanning_series.h`) and handed on as itself, not as
  1 − P(an allele missing). Float inclusion-exclusion sums alternating
  terms near one; with a few rare alleles the probability is far below
  float resolution, and at five to ten latent alleles the transmission
  term was off by up to 3.7 nats and jumped with rounding-level changes to
  the frequencies. A float 1 − pam cannot hold a probability below about
  1e-7 whatever computes pam. Test against a positive-term reference (the
  dynamic program over the alleles carried so far in
  `test-transmission-process.R`), not against inclusion-exclusion in R.
- The sampler's engine is `Xoshiro256PlusPlus` (`src/sampler.h`), with
  uniform floats drawn from the top 24 bits (`(eng() >> 40) * 2^-24`,
  strictly in `[0, 1)`). `std::ranlux24_base`, the subtract-with-carry engine
  without discarding, biased the parent-likeness step, a Gibbs step that makes
  a short fixed run of draws a group: its Geweke summary read 0.4% high at
  z 12.8 over 400,000 sweeps and 96 chains, where runs of 20,000 sweeps had
  passed or read z 2 to 3 (model review, H6 and H8). `std::ranlux24` fixed
  that bias but discarded 200 of every 223 draws, costing ~25% of serial
  count-model runtime; `std::mt19937` with libc++'s
  `std::uniform_real_distribution<float>` rounded to exactly 1.0 about once in
  30 million draws (101 of 3e9). `Xoshiro256PlusPlus` with explicit 24-bit
  mantissa scaling avoids all three issues.
- Run a Geweke check long enough to see what matters: 96 chains of
  20,000 sweeps could not tell a 0.4% excess from none. And leave out of
  it only moves on variables above the summary in the model, or whose
  variables turn over without them: with the latent genotypes or COI
  held the chain conditions on them and the summary leaves its prior.
- A move that reads a carrier's term has to skip the loci that carrier
  is missing. The founder-phase move scored them and kept the posterior
  wherever no locus was missing (every simulation then in use); the
  exact probe on `slot_probe_data()`, whose third sample misses a locus,
  failed it at p 4e-8 once the move ran there under a new stream.
- Drift is floored at 1e-6 because at `FLT_MIN` libc++'s gamma sampler
  never returns. The funnel at small F with no data is a test artefact.
  §5, F prior.
- Leaving out the Dirichlet-multinomial coefficient leaves the posterior
  unchanged but shifts the reported log-likelihood, which offsets tempered
  chains by a chain-dependent constant. Slice 10.
- `initialize_kappa` spent an RNG draw on the presence/absence path and
  broke bit identity. Slice 10.

## Proposals and mixing

- Centre table proposals on effective allele counts. Count-centred proposals
  miss by about 1 sd per parameter (tens of nats over 3L parameters);
  centring on the fitted tables was worse for small groups. Slice 3.
- With clone sharing, count a shared clone once in split-merge's table
  proposal, at its founders. Counted in every carrier, the proposal sat on
  clone alleles: a true split showed about +110 nats of likelihood instead
  of +280 and was never accepted. ADR-0015, ticket 13.
- The 0.5 floor on split-merge proposal concentrations beats an additive
  0.1: it keeps the floor probability near 1e-6, where 0.1 lets it reach
  about 0.04. §5, trapped singletons.
- "0 accepted splits" was saturation (`split_blocked`). Restricted-Gibbs
  scans gave nothing at +10% cost. Label entropy, about −1100 nats, bounds
  large merges. §5, split acceptance.
- At α = 0.1 a surplus population is occupied in about 30% of sweeps; at
  α = 1 every population stays occupied. Slice 3.
- Labels almost never switch within a chain (0 on Namibia over 1000 steps),
  so alignment matters between chains. Slice 4.
- Redrawing only the loci at the bound took joint-move acceptance from 5-9%
  to 18%, and applies to the default model too. Slice 9.
- A collapsed ω move alone did nothing: the bottleneck was the ωψ ridge, not
  ω ↔ B. Slice 9.
- Master re-proposed latent genotypes at missing loci, an unconstrained
  variable whose support grows with m. They are now empty. Slice 7.
- Don't hold a child Dirichlet table, such as a group table q ~ Dir(θp),
  across the update of its parent p. Where p_a is near zero so is q_a, and
  log Dir(q | θp) pins p_a: two populations from random labels fell to 10 of
  18 chains. Sum q out, and draw it only inside the move that needs it.
  ADR-0016, ticket 04.

- Allele-frequency pair moves (two alleles trade mass, the rest stay
  put, so only the samples holding either are rescored) need the partner
  drawn by its frequency: with a uniform partner most pairs are two rare
  alleles and the common ones barely move (effective sample size 45 of
  2000 against 287 for the single-allele move); by frequency it is 288.
  Half a proposal per allele cut it to 118. Delayed acceptance that scores
  the one-allele samples first cut the cost by a third and the effective
  sample size to 96: those samples alone do not predict the ratio. With
  the partner by frequency the pair move matched the single-allele move,
  with that move's samples rescored from per-sample polynomials in the
  latent mass, in cost and in effective sample size, so `update_p` keeps
  the single-allele move.

## Model findings

- The simulator's `true_genotypes` holds strain counts, not indicators. An
  allele carried by c strains has concentration κc. Slice 10.
- ε⁻ is unidentified under both observation models (0.136-0.152 across a
  180x range of truth). Overstating dropout is the costly direction: eCOI
  bias +0.137 at 4x high, −0.018 at 4x low. Slice 10.
- Negative result: unequal proportions plus the floor on a 24-allele panel
  do not create variance that presence/absence misses; the free per-sample
  ε⁻ absorbs it. Slice 10.
- Negative result: per-locus marker noise accounts for about 14% of the
  variance and none of the residual. Not worth a parameter. Slice 10.
- Within a host, deeper loci are 1.14x more polyallelic above 300 reads on
  an unpublished amplicon panel. This motivates the `T/D` detection cut.
  Slice 10.
- The Mellin identity M_{e−1} = M_{m−1}·M_{1−r} recovers G for any known
  P(m), but only one COI shape parameter is identifiable alongside G, and a
  wrong COI shape biases both r and the monoclonal fraction.
  `history/posthoc-coi-relatedness-recovery.md`.

## Run store and checkpoints

- `GenotypingData` holds the input data in process-global `static` members,
  so constructing a second `MCMCDriver`, a probe, or an in-memory run in the
  same process overwrites a live driver's data. `MCMCDriver` records a
  process-wide data generation counter (`src/driver.cpp`, `src/genotyping_data.h`)
  and every step refuses to run if it changed. Increment that counter only in
  `GenotypingData::GenotypingData(const Rcpp::List &)` (where `max_alleles`
  must also reset to `0`), never in default or copy constructors, which run
  inside `#pragma omp parallel for` when copying `GenotypingData` into each
  `Chain`.
- Fresh-instance checkpoint restores need `MCMC::for_load()`, not a stripped
  constructor that skips `Chain` construction. `MCMC::for_load()` still builds
  every `Chain` once so non-state buffers (`SiteField` distances, quadrature,
  and length bounds, `urn_law` constants, `ObservationState`, and scratch
  vectors) are allocated and sized before `load_state()` runs, skipping only
  the `while (ill_conditioned && max_tries > 0)` retry loop and the early
  `initialization_failed` return that would otherwise reject a resume on a
  discarded fresh start.
- Exact bit-identical resume holds on the Window grid (same build and
  `window`). A hard kill rolls back to the last closed Window, which sits on
  the grid, and an extension matches a longer uninterrupted run whenever the
  original `samples_per_chain` divides by `window`. A Window closed early off
  the grid (`max_runtime` or `SIGINT`) still calls `MCMC::canonicalize()`
  unconditionally before returning so `check_llik` and `check_prior` (stored
  as `double` directly from `Chain::llik` and `Chain::prior`, never
  `float`-truncated `get_llik()`/`get_prior()`) match identically on reload;
  resuming continues validly from that state rather than bit-identically to
  an uninterrupted run.
- `Chain::canonicalize()` must rebuild caches in strict order:
  `count_clone_carriers()` -> `count_family_clones()` ->
  `collect_family_members()` -> `initialize_likelihood()`.
  `count_family_clones()` clears invalid clone families and resizes
  `families_` before `collect_family_members()` populates `family_members_`,
  which `calculate_founder_prior()` reads inside `initialize_likelihood()`.
  Save `tx_evals_` before the rebuild and restore it afterward so cache
  recomputation does not perturb the automatic label schedule.
- `nanoparquet 0.5.2` has three behaviours the store depends on: (1) writing
  a 0-row data frame with a `LIST` column errors, avoided by never writing a
  Parquet file for a table with 0 rows in a Window; (2) `INT64` columns read
  back as R `double`; (3) `nanoparquet 0.5.2` misreads `DELTA_BINARY_PACKED`
  `INT64` columns after the first 32 values, avoided by using `nanoparquet`
  as the sole writer (`PLAIN` + `RLE` + `ZSTD`, never `DELTA_BINARY_PACKED`).
  Never use `arrow` as a writer: its background thread pools can hang across
  `parallel::mclapply()` forks.
