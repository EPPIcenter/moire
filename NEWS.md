# moire (development version)

## Breaking Changes

* Under `clone_sharing = TRUE`, each carried clone now contributes its own
  lineage to the within-host lineage law
  (`d = b + Binom(m - b, 1 - r)`, `b = max(1, clones carried)`), removing the
  prior-only relatedness degeneracy on multi-clone carriers (ADR-0014, amended
  2026-11-29). `summarize_relatedness()` and `summarize_effective_coi()` report
  within-host relatedness and effective COI across all strains of a sample,
  changing reported values for samples carrying two or more clones.

* `run_mcmc()` now uses log-space allele frequencies with no `1e-12` simplex
  floor (ADR-0028) and defaults to No-U-Turn Sampling (NUTS) for continuous
  parameter blocks (ADR-0029): `freq_sampler = "nuts"` (was `"salt"`),
  `site_field_sampler = "nuts"` (was `"rw"`), and `within_host_sampler = "nuts"`
  (was `"rw"`). Fits for a given `seed` differ from earlier versions, and
  old checkpoints written before ADR-0028 cannot be resumed. Pass
  `freq_sampler = "salt"`, `site_field_sampler = "rw"`, or
  `within_host_sampler = "rw"` to use the legacy random-walk / SALT transition
  kernels. When omitted, `freq_sampler` falls back silently under
  `site_field = TRUE` or `marginalize_latents = TRUE`, and
  `site_field_sampler` falls back silently under `marginalize_latents = TRUE`.

* Fixed a likelihood singularity and a low-depth monomorphic trapping mode in
  the read-count observation model (ADR-0010, amended 2026-12-01). The
  Dirichlet-multinomial count normalizer now uses the exact discrete
  Beta-Binomial upper tail `P(Y >= y_min | D, alpha_a, alpha_0 - alpha_a)`
  with analytical derivatives for NUTS, conditioned on the hard pipeline read
  floor (`floor_reads`, `floor_fraction`, bounded by the locus minimum read
  count) rather than the continuous Beta tail at `detection_reads`. This
  eliminates the `kappa -> +inf` divergence on spurious calls and low-depth
  loci while preserving single-counting of false-positive rates. The per-size
  dropout table now extends to `max_coi` rather than clamping at
  `max_reported + 3`, removing an artificial high-COI local mode on low-depth
  monomorphic samples. Under the read-count model, `Chain::update_m()` also
  pairs its move with a reversible step-1 birth/death move on `(m, latents)`
  and a joint `(m, log(kappa), latents)` ridge step, preventing high-COI /
  low-`kappa` trapping when `observed_count < m` while leaving presence/absence
  output bit-identical.

* The sampler's random number engine is now `Xoshiro256PlusPlus` (256-bit
  state, seeded via SplitMix64, with exact 24-bit `[0, 1)` float uniforms).
  It replaces `std::ranlux24_base` (which left a small bias in one Gibbs step)
  and `std::ranlux24` (whose 200-of-223 discarding added ~25% overhead in
  serial count-model sweeps). Fits for a given `seed` differ from earlier
  versions, and checkpoints serialized under `std::ranlux24` cannot be
  resumed.

* The default within-host relatedness prior is now `Beta(1, 3)` (`r_alpha = 1`,
  `r_beta = 3`, mean `0.25`) rather than the flat `Beta(1, 1)` prior of
  earlier versions. `Beta(1, 3)` retains full support across realistic
  within-host relatedness values while suppressing unidentifiable mass near
  `r = 1` that otherwise inflated integer COI at fixed effective COI. Pass
  `r_beta = 1` to recover the flat prior.

* `run_mcmc(clone_families = TRUE)` now defaults to the two-parent related
  group model (`group_parents = 2L`, `descent_share = TRUE`,
  `parent_sides = TRUE`, `founder_mismatch_beta = 1e5`,
  `max_shared_clones = 4L`), automatically enables `clone_sharing = TRUE`,
  and automatically enables `free_origin = TRUE` when `population_labels` has
  two or more sites and `site_field = TRUE` when `site_coordinates` is
  supplied. Pass `group_parents = 0L` for the legacy Pólya-urn group table.

* Removed parked exploratory options from `run_mcmc()`: `group_exchange`,
  `targeted_tempering` (and `tempered_samples` / `tempering_*`), and the
  rank-one continuous `spatial = TRUE` surface along with its exported
  functions `simulate_spatial_data()`, `spatial_interpolate()`,
  `summarize_spatial_field()`, `summarize_spatial_coi()`, and
  `summarize_resistance_frequency()` (superseded for neutral isolation by
  distance by the per-allele `site_field` Gaussian process).

* This is a new major release. Fits saved by earlier versions of moire,
  including development builds of this one, are not read: summaries stop
  with an error instead of guessing the model from the fields present. Rerun
  `run_mcmc()` to summarize them.

## New Features

* Windowed Parquet run store, crash recovery, and run extension (ADR-0020).
  Pass `output_dir` (and optional `window`, defaulting to the smallest
  multiple of `thin` at or above 250 sweeps) to `run_mcmc()` to write each
  independent chain to its own self-contained Run directory (`chain-01/`,
  ...) under an Analysis root, committing one Window of zstd-compressed
  Parquet files at a time behind `_closed/window-NNNNNN` markers alongside
  a state-only checkpoint (`checkpoint.rds`, plus `checkpoint-burn-in.rds`
  when burn-in ends). `run_mcmc(output_dir = ...)` returns a lightweight
  `moire_store` handle; without `output_dir`, `run_mcmc()` still returns an
  in-memory `moire_fit` and requires no Parquet or JSON packages. Store
  features require the suggested `nanoparquet` and `jsonlite` packages.

  * `open_moire_store()` opens an Analysis or single Run directory, including
    while chains are still running, reading closed Windows only. Every
    summary (`summarize_fit()`, `check_fit()`, `relabel_populations()`,
    `plot_chain_swaps()`, `calculate_med_allele_freqs()`, and every
    `summarize_*()` function) accepts a `moire_store` directly.
  * `read_store_table()` reads any Trace, Block, `events`, or `structure/`
    table as a data frame, including burn-in traces (`phase = "burn_in"`)
    and per-Window `acceptance` and `swaps` counts. DuckDB, Arrow, and Python
    (`pyarrow`) can query the same Parquet files using the `_closed/` marker
    rule.
  * `resume_mcmc()` recovers interrupted runs from their last committed
    checkpoint and extends `samples_per_chain` on finished runs without
    repeating burn-in. On the Window grid (same build and `window`), resumed
    draws are bit-identical to an uninterrupted run. It refuses mismatched
    builds, changed input data, non-resumable exported stores, shorter
    `samples_per_chain`, and model-option overrides.
  * `export_parquet()` converts an existing in-memory `moire_fit` to the
    same store layout (marked non-resumable) for cross-language sharing.
  * `summarize_shared_clones()` streams stores Window by Window so memory
    stays bounded by the sample-by-sample pair matrices rather than draw
    count.
  * On Slurm (`#SBATCH --signal=INT@<seconds>` with `exec Rscript`) or on
    Ctrl-C, `run_mcmc(output_dir = ...)` and `resume_mcmc()` catch `SIGINT`
    at sweep boundaries, close the Window in flight, commit a resumable
    checkpoint and `interrupted` event, and exit with a classed
    `moire_interrupted` condition. See `vignette("run_store")`.

* Store-native summaries, mid-run handling, Run diagnostics, optional DuckDB
  path, and summary cache (ADR-0021):

  * **Streaming and mid-run chain handling:** `summarize_kin_rates()` and
    `check_fit()`'s co-carriage check now stream clone-sharing stores Window
    by Window without loading every chain's `carried_clones` into memory.
    Store summaries now skip Runs still in burn-in with a single message
    (keeping each remaining Run's `chain` number and relabelling
    permutations), warn once when selected Runs hold unequal sampling draw
    counts, and error with a pointer to `summarize_runs()` and
    `summarize_burnin()` when no Run has sampling draws yet.
  * **Run, Block, and burn-in diagnostics:** Added `summarize_runs()` (which
    also drives `print.moire_store()`), `summarize_acceptance()`,
    `summarize_swaps()`, and `summarize_burnin()` (returning burn-in `trace`
    with per-sweep mean sample COI/effective COI and `milestones`). All four
    work mid-run and on standalone Run directories without `analysis.rds`.
    `plot_chain_swaps()` now computes exact `accepted / attempted` swap rates
    from store `swaps` Blocks and adds `per_window = TRUE` to plot per-Window
    swap rates with burn-in Windows shaded.
  * **Optional DuckDB SQL path:** When suggested packages `duckdb` and `DBI`
    are installed, 14 store summaries (`summarize_coi()`,
    `summarize_effective_coi()`, `summarize_relatedness()`,
    `summarize_epsilon_pos()`, `summarize_epsilon_neg()`,
    `summarize_allele_freqs()`, `summarize_he()`, `summarize_ancestral_freqs()`,
    `summarize_population_weights()`, `summarize_population_drift()`,
    `summarize_population_membership()`, `summarize_population_assignments()`,
    `summarize_population_coi()`, and `summarize_co_transmission()`) run in
    DuckDB SQL over closed Window files with ECR relabelling applied by join,
    matching the `fit_view()` path within relative `1e-12` and giving
    bit-identical results across thread counts via ordered compensated
    summation (`FSUM(... ORDER BY ...)`). Control with
    `options(moire.duckdb = FALSE)` and `options(moire.duckdb_threads = ...)`.
  * **Summary cache:** Added `write_summaries()` and
    `read_summaries(stale = c("warn", "error", "refresh"))` (with
    `print.moire_summaries()`) to persist `summarize_fit()`,
    `summarize_shared_clones()`, `summarize_runs()`, `summarize_acceptance()`,
    and `summarize_swaps()` atomically under `<analysis>/summaries/` from a
    single pinned snapshot of closed Windows.

* `run_mcmc(population_labels = )` takes one site label per sample (a
  village or health facility) and makes each site a population whose
  labels never change: no label move or split-merge runs, and
  `num_populations` is the number of sites. Each site's allele
  frequencies drift from the shared ancestral table, which is then a mean
  over sites rather than over samples, so a densely sampled site counts
  once. Works with `population_coi`, `clone_sharing` and `clone_families`
  (related groups stay within a site). See "Known sites" in `?run_mcmc`.

* `run_mcmc(clone_sharing = TRUE)` lets samples carry shared clones,
  strains that other samples also carry (ADR-0014). Each sample has up to
  `max_shared_clones` clone slots (3, and never more than its COI); slots
  fill with the clone fill rate and seat at shared clones by a Chinese
  restaurant process, so the number of shared clones is learned. Each
  shared clone has a founder allele per locus, and allele frequencies count
  it once however many samples carry it. `summarize_shared_clones()`
  reports the posterior probability that two samples share a clone, the
  number of shared clones and of carriers at each step, and posterior
  clones with their carriers and founders; clone ids, which switch between
  steps, are never reported. `summarize_fit()` reports the clone fill rate,
  clone concentration and founder mismatch rate, and `check_fit()` checks
  them and flags the uncertain pairs whose co-carriage the chains disagree
  on. On a simulation with 120 samples, 60% of them carrying one of ten
  shared clones, the clones came back with an adjusted Rand index of
  0.999, and a sweep took about three times as long. With `num_populations > 1` each
  shared clone belongs to a population: its founders are drawn from that
  population's frequencies, its carriers are all in it, and the clones
  linked through shared carriers change population together. Exploratory:
  it cannot be combined with `co_transmission` or `spatial`. The founder
  mismatch rate, the chance a carrier's strain lacks its clone's founder
  allele at a locus, is learned and recorded as `founder_mismatch_rate`.
  Its default prior is Beta(1, 19), mean 0.05, so that a shared clone can
  hold close relatives, which would otherwise draw a population of their
  own; with clone families it is Beta(1, 49), mean 0.02, since relatives
  belong to families. `founder_mismatch_alpha` and `founder_mismatch_beta`
  set it in either model.
  With several populations a clone group changes population as a whole,
  in the label move and in the population split-merge, whose proposed
  allele frequencies count each shared clone once. With
  `clone_sharing = FALSE`, the default, fits are unchanged.

* `run_mcmc(clone_sharing = TRUE, clone_families = TRUE)` lets clones form
  related groups: clones descended from recent common ancestors, such as
  the offspring of one cross, which a shared clone does not describe
  (ADR-0015, ADR-0016). A group has a group table at each locus, a
  Dirichlet draw around its population's allele frequencies at the group
  drift F (prior Beta(2, 2) rescaled onto [`group_drift_min`,
  `group_drift_max`], defaults 0.4 and 0.9, `group_drift_alpha`,
  `group_drift_beta`), and each of its clones'
  founders is a draw from that table, so a sibship's two parental alleles
  at a locus both belong to it. Every clone with a carrier, a clone
  carried by one sample included, can join a group, so a group can hold
  relatives that share no clone, as a small population of relatives does.
  Clones join groups by a Chinese restaurant process whose concentration
  grows with the number of clones, so that a clone belongs to another's
  group with the family joining rate ξ whatever their number (prior
  Beta(1, 1), `family_join_alpha`, `family_join_beta`). Groups wait for
  clones: through clone formation (`clone_formation_fraction`) no clone
  joins a group and the group moves do not run, so a clone that forms in
  pieces is merged rather than kept as a group of near copies. The group
  tables are summed out; the group-label move draws them for its step.
  Besides moving one carrier at a time, the sampler proposes merging two
  clones of one population or splitting a clone's carriers in two, up to
  20 times a sweep, and `acceptance_rates` reports its counts. Each chain
  records `clone_family`, `group_drift` and `family_joining_rate`; the
  group drift joins the parameter table. `summarize_shared_clones()` adds
  `post_co_family`, the posterior probability that two samples carry
  clones of one group, and `post_related`, that they share recent
  ancestry by any route (one clone, one group, or with several
  populations one population other than the main one), with
  `post_co_population`, that last route alone; only `post_related` is
  identified, since a small population and a related group predict the
  same allele sharing. It also adds the number of groups of two or more
  clones per step, posterior families (a `family` column on `clones` and
  a `families` table), and posterior groups (`groups`, with each group's
  `group_share`, the share of its carriers' strains it holds, and
  `group_carriers`). With several populations a group, its clones and
  their carriers share one population, linked groups change population as
  a whole, and the `families` table gains `population` and
  `post_population`. `run_mcmc(max_population_drift = )` truncates the
  populations' drift prior, so that a population means broad structure;
  on its own it does not stop a group of related infections forming a
  population (default 0.99, uncapped). Fresh fits with groups need about
  three times the burn-in of fits without them before their clone counts
  settle. On 40 chains fitted to simulated crosses of three offspring
  (120 samples, 30 loci), the median adjusted Rand index of the groups was
  0.998, and the allele frequencies were closer to the population's than
  a fit deduplicated by the true clones in 10 of 10 fits. Exploratory. With
  `clone_families = FALSE`, the default, fits are unchanged.

  `simulate_data(clone_families = TRUE)` draws related groups as
  `run_mcmc()`'s prior has them: shared clones join groups at
  `family_joining_rate`, or fill groups of `family_sizes`, each group has
  a group table per locus at `group_drift` (returned in `group_tables`),
  and `family_clones_carried_once = TRUE` gives a sample alone at its
  clone a clone of its own that joins the groups. The result records each
  clone's group in `clone_family`, and `combine_simulated_data()`
  renumbers groups and tables. With `clone_families = FALSE`, the
  default, the draws for a seed are unchanged.

* `run_mcmc(clone_families = TRUE, group_parents = 2)` (now the default for
  `clone_families = TRUE`) makes a related group a set of two parent genomes
  (three with `group_parents = 3`, which needs `population_labels`): each of
  its clones' founders at a locus is one parent's allele, or at
  `parent_mismatch_rate` (0.02) a fresh draw (ADR-0017, kin as a few
  parents). The parents are summed out. A group then shows at most two
  alleles a locus however large it grows, as clones, full sibships and
  lineages inbred among themselves do and local drift does not, which the
  urn's group table, a free local table for a large group at any drift, let
  related groups take in. Needs `num_populations = 1` or `population_labels`.
  Pass `group_parents = 0L` for the legacy urn.

* `simulate_data()` simulates shared clones. `clone_sharing_fraction` sets
  the share of samples in clone sharing, which join shared clones by a
  Chinese restaurant process with concentration `clone_concentration`; each
  shared clone has a founder allele per locus, drawn from the allele
  frequencies or, with `founder_tilt` below 1, tilted towards rare alleles.
  A carrier carries its clone's founders as one of its strains. The result
  records each sample's clone in `sample_clone` and each clone's founders in
  `clone_founders`. `founder_mismatch_rate` makes a carrier lack its
  founder at a locus with that chance, drawing a fresh lineage instead.
  `second_clone_fraction` gives that share of carriers with a COI of at
  least 2 a second shared clone, recorded in `sample_second_clone`. With `clone_sharing_fraction = 0`, the default, the draws for a seed are
  unchanged.

* `simulate_meiotic_data()` simulates shared clones related by meiosis,
  which `run_mcmc()`'s model does not assume. A cross of two unrelated
  parent strains has offspring that take each locus from either parent
  with probability 1/2; each offspring, and each of `unrelated_clones`
  unrelated strains, is a clone carried exactly by several hosts, and every
  other strain is unrelated. The truth records the clones, each clone's
  cross as its family, and the allele frequencies with each clone counted
  once (`strain_freqs`). It observes the strains through
  `simulate_data(strains = )`, which takes each host's strains instead of
  drawing them; without `strains` the draws for a seed are unchanged.

* `run_mcmc()` warns when an option is set away from its default in a
  part of the model that is off: a population option with
  `num_populations = 1`, `omega_*` or `psi_*` without `co_transmission`,
  `r_alpha` and `r_beta` outside the related-strains model, `kappa_*` or
  `detection_reads` without read counts, and site-field options without
  `site_field = TRUE`. These were documented as ignored and were silently
  ignored; `population_coi = TRUE` with one population was reset to
  `FALSE` without a word.

* A fit records the model it ran with in `fit$model`, every option
  resolved: the within-host model, the observation model, the number of
  populations, whether the mean COI is per population, the drift prior and
  ancestral table, `site_field`, `clone_sharing`, `clone_families`,
  `group_parents`, `free_origin`, `thin`, and the Gibbs label pass
  cadence the sampler chose. `fit$sampler_args` holds the arguments the
  sampler ran with, every option resolved: the site-field correlation length
  range, the reporting floor, the expanded concentration.
  `fit$args` still holds the arguments as passed.
  The layout of `fit$chains` is internal and may change; read fits through
  `summarize_fit()` and the `summarize_*()` functions.

* `summarize_fit()` returns the sample table and the parameter table.
  `check_fit()` names samples whose effective COI has not mixed, and
  parameters that have not mixed or whose posterior still covers the
  middle of their prior. Cutoffs are arguments (`ess_min`, `rhat_max`,
  `prior_mass`, `min_occupancy`). Printing a fit runs the check.
  `prob_polyclonal` is no longer returned by `summarize_coi()`.

* A co-transmission model, `run_mcmc(co_transmission = TRUE)`. Within-host
  relatedness is modelled through the mechanism that produces it rather
  than as a per-sample rate: a host takes \(J\) inoculations, \(B\) of them
  carrying co-transmitted siblings, and each of those shows a second
  lineage at a locus with probability \(\psi\). This generalises the
  default model, which is the case \(J = 1\) with \(m = B + 1\) and
  \(r = 1 - \psi\); \(B = 0\) is the model without relatedness. The point
  of it is `co_transmission_fraction` (\(\omega_k\)), the share of
  inoculations that co-transmitted, per population, which is the axis the
  mechanism varies along. On simulated data it is precise (posterior sd
  0.018–0.027 at 200 samples and 100 eight-allele loci, with
  `summarize_co_transmission()`), but it is exploratory: on real data it
  has not passed a predictive check (below).
  Simulate under it with `simulate_data(co_transmission_fraction = )`.

  Three things to know before using it. `coi` reports \(J\), the number of
  inoculations, **not the number of strains**, which is \(J + B\);
  `relatedness` is derived rather than sampled. It needs multiallelic
  markers — on biallelic data \(\omega\) and the strain count are biased
  rather than merely imprecise, because \(B \le J\) ties the inoculation
  count to the effective COI where the default model can trade \(m\)
  against \(r\) freely. And population structure has to be modelled where
  it exists, since drift produces allele sharing too and a single table
  has nowhere but \(\omega\) to put it: at \(F_{ST} = 0.15\) a
  one-population fit reads \(\omega = 0.4\) as 0.57, which
  `num_populations = 2` brings back to 0.46. The error-rate priors decide
  whether extra alleles are noise or lineages; the defaults centre on
  0.005 false positives and 0.1 false negatives per locus (see Other
  Changes). A sweep costs about 1.6x the default.

  Treat `co_transmission_fraction` as exploratory, and use `check_fit()` to
  see whether its posterior has left the prior. On the one real dataset
  it has been checked against (26 microsatellites, 2585 samples), a
  posterior predictive check shows that neither this model nor the
  relatedness model reproduces the across-locus variance of the observed
  allele count -- both miss it by 30-40%, and this model is the further of
  the two. That variance is what distinguishes co-transmission from
  superinfection, so \(\omega\) may be absorbing dispersion the model
  cannot express; it is precisely estimated rather than validated. The
  likeliest missing ingredients are unequal within-host strain proportions
  and per-locus assay efficiency, neither of which presence/absence data
  can identify. `coi` and the strain count are not affected by this.
* A read-count observation model, on by default when the data carry
  counts (`run_mcmc(count_observation = )`). Under the presence/absence
  model a sample has one false-negative rate, free to absorb real lineages
  as noise, which is why the error-rate prior has to reflect the assay
  before \(\omega_k\) can be reported at all. Here dropout is a
  consequence instead: a host's strain proportions are
  \(\mathrm{Dirichlet}(\kappa_i)\), an allele goes unreported when its
  read fraction falls under the floor the upstream filter applied, and the
  reads say how uneven the host is. The observation factors into which
  alleles were reported -- the same four terms as before, with a present
  allele's dropout now depending on the genotype's size and the locus's
  depth -- and a Dirichlet-multinomial for the counts of those that were,
  which is what separates a reported allele at 40% of a locus from one at
  1.2%. The presence/absence model is the case where the first factor's
  dropout is constant and the second is dropped. `within_host_evenness`
  (\(\kappa_i\)) is added to each chain, with a lognormal hierarchy across
  samples (`kappa_mu_mean`, `kappa_sigma_shape` and friends), and
  `simulate_data(within_host_evenness = )` generates reads and applies a
  floor. The assay's false-negative channel is an expected-read threshold
  `detection_reads` (default 20), stacked with the pipeline's fraction
  filter: a present allele drops when its Beta share falls under
  \(\max(\tau_{\text{filter}}, (T - 0.5)/D)\). The fraction is
  false-positive control and stays; the read cut is what makes a 4%
  allele at depth 150 (six expected reads) a different event from the
  same allele at depth 8000. `detection_reads = 0` leaves only the
  pipeline floor. Costs about 2.3x a presence/absence sweep.

  What it buys, measured on simulated data at 80 samples and 50
  eight-allele loci: `eps_pos` comes back at 0.014 against a truth of 0.01
  where the presence/absence model says 0.042, because a reported allele's
  read fraction says whether it is a lineage and its presence does not.

  Two limits to know. \(\kappa\) is recovered where the floor is not
  biting hard -- at a truth of 1 the 95% interval is [0.98, 1.13] -- but
  reads high when it is, 0.45 against a truth of 0.3, because the surviving
  read fractions are censored below and the model's count term is not; it
  errs toward calling an uneven host even. And the model is unphased: it
  gives every allele of a genotype the same concentration rather than
  tracking which lineage is the minor one across loci, so it explains the
  level of a host's minor fraction but not its identity.
  `summarize_recovered_mass()` reports the posterior of the fraction of
  biomass that clears the floor and the expected number of lineages above
  it (detected richness). Total COI is not identified; these two are.
* `simulate_f_model_freqs()` draws allele frequencies under Falush's
  F-model, the generative model `run_mcmc(num_populations = )` fits.
  `combine_simulated_data()` stacks independently simulated groups (for
  example two populations with different evenness) into one list
  `run_mcmc()` accepts. `simulate_data(within_host_evenness = )` now
  returns `pipeline`, a table of each called allele's fraction before
  the 1% / `detection_reads` filter, and takes `sample_ids`.
* A worked vignette, `vignette("count_observation")`. It simulates two
  F-model populations with amplicon depths, applies a 1% / 20-read
  filter, and fits the count model and the presence/absence model on the
  same calls. Effective COI is the comparison: presence/absence
  underestimates it in uneven hosts after the filter, the count model
  does not, and partitions and drift stay the same.
* How-to vignettes for each model mode, each loading a simulated panel
  through the CSV shape `load_long_form_data()` expects:
  `vignette("relatedness")`, `vignette("populations")`,
  `vignette("co_transmission")`, and `vignette("count_data")`.
  `as_long_form_data()` and `as_delimited_data()` turn a simulated or
  loaded data list back into those tables.
* `load_long_form_data()` reads per-allele read counts. Give it a `reads`
  column (any case, or name one with `reads_col`) and the result carries
  `read_counts`, shaped like `data` and aligned to the same allele order,
  a `depth` matrix of per sample and locus totals, and `detection_floor`,
  the smallest read count and within-locus fraction the upstream filter
  let through. `min_depth` marks a sample and locus missing when its total
  reads fall below the threshold, clearing its alleles rather than letting
  a two-read call stand beside a two-thousand-read one. Presence/absence
  `data` is built as before. When `read_counts` is present, `run_mcmc()`
  uses the count observation model by default. Without a read-count
  column the output is unchanged.
* Population structure. `run_mcmc(num_populations = K)` fits `K` latent
  populations, each with its own allele-frequency table. Every sample
  carries a population label that is resampled each sweep (see flat-in-K
  label sweeps below); the mixing weights
  get a Dirichlet prior with concentration `population_concentration` and a
  conjugate Gibbs update. `initial_population_labels` supplies a starting
  partition. Each chain returns `population_labels`, `population_membership`
  (the conditional probability of each population per sample and step), and
  `population_weights`. With the default `num_populations = 1` the model is
  the single-population MOIRE model (draws differ from 3.7.0 only through the
  allele-frequency fix below).
* Correlated allele frequencies across populations (the F-model of Falush,
  Stephens and Pritchard 2003). With more than one population each
  population's tables get a Dirichlet prior centred on a shared ancestral
  table with concentration set by a per-population drift \(F_k\), so
  \(F_k\) is the population's differentiation from the ancestor on the
  \(F_{ST}\) scale. The ancestral table has a flat prior and is sampled
  (`sample_ancestral = TRUE`; set `FALSE` to fix it at the pooled observed
  frequencies, which loads the drift onto the smaller populations).
  `ancestral_offset` adds a constant to every concentration (0 by default;
  1 bounds the density at the cost of inflating \(F_k\)). `drift_alpha` and
  `drift_beta` set the Beta prior on \(F_k\), truncated to
  \([10^{-6}, 0.99]\). By default (`hierarchical_drift = TRUE`) the prior's
  mean and concentration are learned from the populations (mean uniform,
  concentration Gamma(2, scale 10); `drift_alpha`/`drift_beta` then only
  initialise it), and chains return `population_drift_mean` and
  `population_drift_concentration`. `hierarchical_drift = FALSE` fixes the
  prior at Beta(`drift_alpha`, `drift_beta`), default Beta(1, 9). Chains return `population_drift` and
  `ancestral_freqs`; `acceptance_rates` gains `drift_accept`,
  `ancestral_freq_accept` and `drift_hyper_accept`, `sampling_variances`
  gains `drift_var`. A population with no members has its drift and tables
  redrawn from the prior each sweep, so it can be reoccupied.
* Sparse mixtures and split-merge moves. `population_concentration` now
  defaults to 0.01, so `num_populations` can be set above the number of
  populations present and the surplus ones empty rather than absorbing
  splinter groups. Labels are also updated by a split-merge move (Jain and
  Neal 2007; Dahl 2003) that proposes dividing or combining whole
  populations together with their tables and mixing weights, every
  `split_merge_interval` sweeps (default 1; 0 disables). `acceptance_rates`
  gains `split_accept`, `split_attempt`, `merge_accept`, `merge_attempt`
  and `split_blocked`, the number of splits drawn while every population
  was occupied; when that dominates, `num_populations` is the binding
  constraint. A partition supplied through `initial_population_labels`
  now starts with mixing weights drawn from their conditional given the
  labels rather than uniform ones, so the first sweep does not scatter it.
* Flat-in-K label sweeps. `run_mcmc(label_gibbs_interval = M)` runs the
  Gibbs pass over the population labels, which scores every sample against
  every table, only every `M` sweeps; between them each label gets one
  Metropolized move that proposes a population from the mixing weights and
  scores the sample against that table alone, so those sweeps cost the same
  whatever `num_populations` is. On 300 samples and 60 loci, `M = 10` is
  1.3x faster at 12 populations and 1.5x at 20, with the same posterior
  (checked against the prior with no data) and somewhat slower movement of
  ambiguous labels. The default, `"auto"`, chooses between `M = 1` and
  `M = 10` during burn-in from the expected label switches per unit of
  work of each schedule (both follow from the conditionals the Gibbs pass
  computes; work is counted in transmission evaluations, so the choice and
  the draws stay reproducible for a seed) and holds the choice from the
  first recorded sweep. It takes the Metropolized schedule where labels are
  settled and `num_populations` is large, and the Gibbs pass where labels
  are ambiguous or `num_populations` is small; on 80 samples the predicted
  switch rates were within 10% of those measured. Each chain reports the
  interval in force and the two velocities in `label_schedule`.
  `acceptance_rates` gains `label_accept` and `label_attempt`;
  `population_membership` holds the sampled label on Metropolized sweeps.
  `label_gibbs_interval = 1` reproduces earlier draws exactly.
* Per-population mean COI. `run_mcmc(population_coi = TRUE)` gives each
  population its own mean COI \(\lambda_k\), each with the
  Gamma(`mean_coi_shape`, `mean_coi_scale`) hyperprior, in place of one
  shared by all samples. A sample's COI then also informs its label; the
  split-merge move proposes the split-off population's mean from its
  members' COIs and redraws an emptied population's from the prior. `lam_coi`
  and `mean_coi` are returned as lists with one vector per population and
  are relabelled by `relabel_populations()`; `mean_coi_accept` and
  `mean_coi_var` have one entry per population. Off by default: on
  simulations it helps at the edge of what the allele frequencies resolve
  and otherwise changes little, and it makes COI inform membership.
* Population summaries. `relabel_populations()` aligns population labels
  across recorded steps and chains (Papastamoulis and Iliopoulos 2010:
  each step is matched to the allocation of highest posterior, or a
  supplied pivot, by the permutation that agrees on the most samples) and
  applies the permutation to labels, membership probabilities, weights,
  drifts and tables. `summarize_population_assignments()`,
  `summarize_population_weights()`, `summarize_population_drift()`,
  `summarize_population_coi()` and `summarize_ancestral_freqs()` summarise
  membership, mixing weights and occupancy, drift with the learned prior,
  mean COI by population, and the ancestral table; they and the
  allele-frequency summaries relabel first.
* `summarize_kin_rates()` reports the kin rate, the share of pairs of
  samples that are related (`post_related`), by pair covariates: distance
  from `coordinates`, time apart from `dates`, same site or site pair from
  `sites`, and covariates of your own, crossed. Its credible interval is
  taken over the rate at each recorded step, not over pairs. Unlike the
  share of all pairs that are related, it does not depend on how many
  pairs were sampled at each covariate value (ADR-0017).

## Bug Fixes

* With spare populations, an empty population whose drift was drawn near
  its bound of 0.99 could record NaN allele frequencies and a non-finite log
  prior. Its tables are drawn from Dirichlet concentrations near 0.003,
  where the Gamma draws at a locus can sum to a subnormal float whose
  reciprocal overflows, and normalising multiplied zeros by infinity. Such
  draws are now normalised by division in double precision. Draws whose sum
  is a normal float are unchanged, so chains that never hit the case are
  identical.

* `calculate_med_allele_freqs()` did not return the medoid of the draws. It
  reshaped the draws so that each row mixed several of them and measured
  distances between alleles, so at a locus with A alleles it returned one
  of the first A recorded draws: in effect a single early draw. It now
  returns the draw with the smallest summed distance to all the others, as
  documented. On the shipped `mcmc_results` the error against the true
  frequencies falls from 0.017 to 0.012. The bug dates from 3.x.
* A single chain (`num_chains = 1`) now rounds a fractional
  `samples_per_chain` as several chains do, instead of truncating it.
* With parallel tempering, the temperature-1 chain recorded no draws until
  a swap with it was accepted or the ladder was first adapted, so
  `adapt_temp = FALSE` or a short burn-in could return an empty chain. It is
  now recorded from the start.
* `summarize_relatedness(merge_chains = FALSE)` failed with "'list' object
  cannot be coerced". Under `co_transmission = TRUE` it also dropped draws
  with one inoculation that co-transmitted; it now keeps every draw with more
  than one strain.
* `load_delimited_data()` ignored `warn_uninformative`.
* `plot_chain_swaps()` drew every chain against the first chain's
  temperature ladder.
* Population summaries failed on a fit with `thin > 1` and more than one
  population. Relabelling picks its pivot at the draw of highest log
  posterior, and indexed the thinned draws by the unthinned posterior
  trace. Printing a fit also reported the trace's length as the number of
  retained draws.

* Under `co_transmission = TRUE` with `num_populations > 1`, the label
  moves left out the co-transmission fraction. A sample's co-transmitting
  inoculations have prior Binom(B | J, omega_k) under its own population's
  fraction, so moving it changes that term, but the Metropolized and Gibbs
  label updates and split-merge scored the move without it, and the
  sample's prior term stayed at the old population's fraction until the
  next omega update. The label conditional was wrong by up to 13 nats on
  small test data. All three moves now include it, and split-merge draws
  the split-off population's fraction from its Beta conditional given its
  proposed members (the emptied one's from the prior), as it does the mean
  COI under `population_coi`. Any co-transmission fit with more than one
  population should be rerun.

* `run_mcmc()` now reads `is_missing` from the data. Its default was
  `FALSE`, which treated every observation as present unless the matrix
  was passed again by hand, so `run_mcmc(dat)` fitted missing sample-locus
  pairs as observations with no alleles called. The default is now `NULL`,
  which takes `data$is_missing`; `FALSE` and an explicit matrix still
  override it. **Results change** for any call that did not pass
  `is_missing` on data with missing observations. A matrix of the wrong
  shape is now an error instead of crashing R.

* The latent-genotype proposal misstated its own density when the lineage
  bound truncated the false-negative draw, and the joint COI and
  full-sample moves entered that density into the acceptance ratio with
  the wrong sign, so the chain targeted the posterior times the proposal
  density rather than the posterior. Both affected every model. Pure
  simulation-based calibration (all parameters drawn from the fit's
  priors, 128 replicates) now passes for the default, relatedness and
  co-transmission models: rank means within 0.03 of 0.5 for the mean COI,
  error rates, COI, relatedness, \(\omega\) and \(\psi\).
* The allele-frequency update applied the Jacobian of its logit random walk
  with the wrong sign, which rewarded moves toward 0 and 1 instead of
  penalizing them. In every version through 3.7.0 this biased frequencies
  toward the boundary of the simplex: alleles that were never observed were
  driven to the numerical floor instead of the flat-prior value of about
  \(1/(n + A)\), and rare alleles were underestimated (in a simulation with
  30 samples a 0.07 allele came out at 0.046, and one fifth of all sampled
  frequencies sat below \(10^{-6}\)). Well-sampled alleles were hardly
  affected, and COI, error-rate and relatedness estimates change little.
  Draws for a given seed differ from earlier versions. Heterozygosity and
  other summaries that involve rare alleles will move slightly.
* A random-walk proposal on a bounded parameter (relatedness, drift and the
  other logit-scale moves) could overflow to `NaN` when the adaptive step
  grew large. The proposal was always rejected, but only because the
  likelihood sum happened to be `NaN` too; the guard is now on the
  acceptance ratio itself and the proposal returns the bound instead.
* With `allow_relatedness = TRUE`, samples whose data put the effective COI
  at one were stuck on the wrong side of \(m = 1\). The likelihood does not
  involve \(r\) once \(m = 1\), and no move changed \(r\) there, so a sample
  that reached \(m = 1\) with \(r\) far from one could not get back, and a
  sample at \(r \approx 1\) could not stay at \(m = 1\) either; in every
  version through 3.7.0 such samples sat at \(m \ge 2\) with \(r\) within
  \(10^{-3}\) of one, where the likelihood is flat in \(m\) and \(m\)
  followed its prior. That inflated COI and the shared COI mean: on a
  simulation with mean COI 3 the fitted mean was 4.4 (now 3.3), and the
  truly monoclonal samples had posterior \(P(m = 1)\) of 0.30 (now 0.81);
  on 400 Namibia samples the mean COI moves from 6.8 to 5.3. Effective COI
  estimates are unchanged. The new effective-COI move below jumps between
  \(m = 1\) and \(m \ge 2\) directly. With no data the sampler now
  reproduces the prior on \((m, r, \lambda)\) exactly, which it did not
  before.
* Latent genotypes at a sample's missing loci were still proposed inside the
  COI moves, and their proposal density entered the acceptance ratio,
  although nothing else reads them. They are now empty and left alone.
  Only samples with missing loci are affected, slightly.

## Other Changes

* Default genotyping error rate priors. `run_mcmc()` now centres false
  positives at 0.005 expected per locus (`Beta(1, 399)` on the unit scale,
  times `max_eps_pos = 2`) and false negatives at 0.1 (`Beta(10, 190)`),
  instead of a flat `Beta(1, 1)` that put one expected false call of each
  kind per locus a priori. The rates are close to unidentified — the
  posterior for `eps_neg` sits at 0.136–0.152 across a 180-fold range of
  true rates under either observation model — so the prior is the
  instrument, not a fallback. With a prior at the truth, effective COI
  bias is within 0.02 at true rates of 0.01, 0.1 and 0.4, where the old
  default costs -0.27 at the high end. Misspecification is tolerable and
  asymmetric: centring 4x low costs 0.02 in effective COI but 4x high
  costs 0.14, since overstating dropout makes the model posit extra
  lineages to carry the alleles it believes were lost. Prefer to err low;
  within 2x of the truth keeps the bias under 0.05. Override from what is
  known about the assay; details in `?run_mcmc` under "Error rate priors".
  Draws for a given seed differ from the previous development version.

* Sampler moves for the co-transmission model. \(\omega_k\) gets a
  collapsed MH move with \((J, B)\) summed out over the grid before its
  conjugate Gibbs draw, and \(\psi\) a collapsed move along the
  \((\omega, \psi)\) ridge (extra lineages are marginally
  \(\mathrm{Binom}(J, \omega\psi)\), so \(\psi\) is proposed and every
  \(\omega_k\) scaled to hold the product) before its slice step.
  Autocorrelation times on 60 samples: \(\omega\) 172 to 73 sweeps,
  \(\psi\) 82 to 64, total \(B\) 187 to 82.
* The joint COI and full-sample moves redraw a sample's latent genotypes
  only at loci whose observed allele count reaches the smaller of the old
  and new lineage bounds, keeping the rest (an identity proposal, so the
  move stays reversible), and the latents also get a per-locus
  independence move each sweep. Acceptance of the joint COI move rose
  from 5–9% to 18%. Draws for a given seed differ from the previous
  development version under every model.
* The bundled `mcmc_results` dataset used by the MCMC demonstration vignette
  is regenerated with this version's sampler from the unchanged
  `simulated_data` and settings (`data-raw/mcmc_results.R`). Estimates and
  coverage match the previous dataset; the cold chain mixes better (ESS of
  the log-likelihood 90 to 290, of the mean COI 64 to 199 over 1000 draws)
  and the run took 2.2 rather than 8 minutes.
* The per-sample COI and relatedness updates are replaced by one move on the
  effective COI \(e = 1 + (m - 1)(1 - r)\), which the data identify. It
  proposes \(e\) by a logit random walk, accepts against the posterior with
  \(m\) summed out (the sum over \(m\) reuses one set of per-locus factors),
  then draws \(m\) from its exact conditional given \(e\), and separately
  jumps between \(m = 1\) and the continuum. The model and its priors are
  unchanged, so the posterior is the same; the chain mixes far better along
  the \((m, r)\) ridge. Per 600 draws on 400 Namibia samples the effective
  sample size goes from 74 to 164 for \(e\), 22 to 146 for COI and 30 to
  159 for relatedness at the same 0.041 s per sweep; on a 60-sample
  simulation from 422 to 1102 for \(e\) and 117 to 1041 for COI over 3000
  draws, 9% slower. Draws for a given seed differ from earlier versions.
* With relatedness on, the update of the shared COI mean is made against
  the posterior with every sample's COI summed out at its current effective
  COI, reusing the terms of the move above, and the COIs are then redrawn
  under the new mean. The mean's conditional given the COIs is much narrower
  than its marginal, so the old walk only moved as fast as the COIs
  drifted. On the 60-sample simulation its effective sample size per 3000
  draws goes from 39 (3.7.0) to 472; COI's rises further, to 1325 on the
  simulation and from 146 to 205 per 600 draws on Namibia. No change in
  cost.
* The split-merge move's table proposal is now
  \(\mathrm{Dir}(\max(\theta_k p^{anc} + c, 0.5))\), with \(c\) the effective
  allele counts, rather than \(\mathrm{Dir}(1 + \theta_k p^{anc} + c)\). The
  added one made a small population's tables improbable under the proposal
  at alleles its members do not carry, costing a merge 30 to 50 nats and
  leaving a sample stranded alone in its own population once its table had
  fitted to it (about one run in thirty on a two-population simulation at
  30 loci). Such merges are now accepted; runs with well-separated
  populations are unaffected.
* Each Metropolis step used to re-sum the log-likelihood of every sample and
  locus, and the prior of every sample, to form its acceptance ratio, so a
  sweep cost \(O(N^2 L)\). The sums are now kept as running totals in
  double precision (re-derived from the arrays once per sweep) and the
  accepted log-likelihood and log-prior are held in double. On 2585 samples
  and 26 loci at 12 populations a sweep takes 0.59 s instead of 1.39 s; on
  400 samples 0.06 to 0.08 s instead of 0.07 to 0.11 s. Draws for a given
  seed differ from the previous development version because the totals no
  longer carry single-precision rounding; posterior summaries agree within
  seed-to-seed variation.
* The per-locus likelihood and latent-genotype proposal no longer allocate:
  the transmission process uses chain-owned scratch and the proposal writes
  into the destination vector, using it as its own workspace. Draws are
  unchanged. With the running totals above, full Namibia at 12 populations
  goes from 1.39 to 0.41 s/sweep and the 400-sample subset from
  0.070/0.091/0.113 to 0.039/0.050/0.055 s/sweep at 1/6/12 populations.
* The per-locus arithmetic itself is cheaper. The observation likelihood's
  four log terms, which depend only on a sample's error rates and a locus's
  allele count, are cached per sample and locus and refreshed when an error
  rate changes; its confusion counts come from the latent alleles rather
  than a pass over the locus. Inclusion-exclusion enumerates subsets as
  bitmasks in the order the combination generator used, with each subset's
  term built by the same subtractions, so its values are unchanged. The
  relatedness sum of the transmission process and the per-locus factors of
  the effective-COI move are evaluated in linear space in double precision
  with one log per call instead of a log or exp per term (values agree with
  the log-space form to single-precision rounding; the log-space form
  remains as a fallback near the double floor). The allele-frequency
  proposal no longer allocates. The latent-genotype proposal draws only the
  prefix it keeps of each allele segment (a partial Fisher-Yates), which
  changes the random stream but not the distribution. On the 400-sample
  subset a sweep takes 0.020/0.022/0.026 s instead of 0.039/0.050/0.055 s
  at 1/6/12 populations, all with `label_gibbs_interval = 1`; posterior
  summaries on simulated data agree with the previous development version.
* The per-locus lineage-count law is now one routine shared by the
  transmission process and the effective-COI sum, which had been building
  the same shifted binomial by different arithmetic. Draws are unchanged and
  a sweep is about 5% faster (0.0219/0.0254/0.0285 to 0.0207/0.0241/0.0270 s
  on the 400-sample Namibia subset at 1/6/12 populations), the effective-COI
  sum no longer taking an `exp` per weight. The law is the only thing about
  a within-host model the likelihood reads, so this is the seam a
  co-transmission model plugs into, with the COI model and the COI plus
  relatedness model as two instances of the same family.

## Breaking Changes

* `summarize_population_coi()` columns are now `post_population_coi_*`
  (were `post_mean_coi_*`): they average the sampled COI of a population's
  members, which is not the mean COI of the prior.
* `simulate_data()` and `simulate_sample_coi()` take `coi_rate`, the
  zero-truncated Poisson rate that `mean_coi` always was. `mean_coi` still
  works, with a deprecation warning.
* `summarize_population_membership()` replaces
  `summarize_population_assignments()`, which still works, with a
  deprecation warning.
* `run_mcmc()` reads `is_missing` from the data by default, so results
  change for calls that did not pass it on data with missing observations
  (see Bug Fixes).
* `summarize_coi()` no longer returns `prob_polyclonal`; see
  `summarize_fit()`.
* `run_mcmc()` default priors on `eps_pos` and `eps_neg` are no longer
  flat. See Other Changes. Passing `eps_pos_alpha = 1, eps_pos_beta = 1,
  eps_neg_alpha = 1, eps_neg_beta = 1` restores the previous behaviour.
* `chains[[i]]$allele_freqs` is now a list with one entry per population, each
  holding the previous per-locus structure. `summarize_allele_freqs()`,
  `summarize_allele_freq_fn()`, `summarize_he()`, and
  `calculate_med_allele_freqs()` read both the new layout and results saved by
  earlier versions; with more than one population they add a `population`
  column (or return one result per population). `acceptance_rates` and
  `sampling_variances` for allele frequencies gain the same population level.
* `acceptance_rates$r_accept` and `$m_r_accept` are replaced by
  `$eff_coi_accept`, and `sampling_variances$m_r_var` by `$eff_coi_var`, for
  the effective-COI move that replaces those updates. `sampling_variances$r_var`
  remains as the step of the joint per-sample proposal but is no longer
  adapted.

# moire 3.7.0

## New Features

* `run_mcmc(seed =)` sets the sampler seed. `NULL` draws from the current R RNG
  a value that still fits after per-chain offsets. Independent MCMCs are spaced
  by the number of parallel-tempering replicas. The seed used is returned as
  `$seed` (printed if the run errors), with offsets as `$chain_seeds`. Replay
  needs the same sampler settings; `num_cores` does not affect the draws.

## Other Changes

* Every exported function now has runnable examples and documents its return
  value, in preparation for CRAN submission.
* Corrected the swapped `epsilon_pos` / `epsilon_neg` descriptions in
  `simulate_observed_allele()`.
* `parallel` is now declared in `Imports`; `markdown` was dropped from
  `Suggests` as nothing used it.
* Parallel tempering temperature adaptation now interpolates temperature as a
  function of cumulative communication barrier with a monotone cubic Hermite
  scheme (`src/monotone_interpolator.h`), replacing the bundled third-party
  `spline.h` and its root solving. Adapted ladders differ slightly from
  earlier versions; if no barrier has been observed yet the update is skipped.

# moire 3.6.0

## New Features

* Richer Initialization failure diagnostics in `run_mcmc()`
  - Failures now raise a classed `moire_initialization_failure` condition with
    structured `$diagnostics` (Failure-locus counts, classification, examples)
  - Stop message distinguishes a Consistent failure cause from a Hard starting
    set and includes short rule-based guidance
  - Inspect with `tryCatch(run_mcmc(...), error = function(e) e$diagnostics)`

## Bug Fixes

* Treat non-finite genotyping log-likelihood (`NaN` or `±Inf`) as an
  Ill-conditioned start during Initialization retries (previously only `NaN`)
* Do not initialize sample COI below the maximum number of alleles already
  observed in that sample
* Fix latent-genotype false-positive bound used when sampling starting
  genotypes (`max_fp` now follows `1 ≤ |latent| ≤ COI` instead of `fn / 2`)
* Stabilize transmission coverage probability for large latent genotypes
  - Adaptive `prob_any_missing`: float inclusion-exclusion for small `k`,
    exact closed form when `n == k`, and EGF product for large `k`
  - Guard `log(1 - pam)` against float inclusion-exclusion overshoot

## Other Changes

* Raised R dependency to `R (>= 4.1.0)` (package already uses `|>`)

# moire 3.5.0

## New Features

* Implemented maximum runtime functionality (#34)
  - The user can now specify a maximum runtime for the MCMC. After the maximum runtime is reached, the MCMC will stop and the current state of the MCMC will be returned.
  - Enabled by setting `max_runtime = {time in minutes}` in `run_mcmc()`


## Bug Fixes

* Fixed handling of NA values in allele frequency vector
  - NA values are now replaced with 0
  - Warning message added to alert users of potential MCMC chain issues or loci lacking diversity (#20)

* Fixed memory crash in `prob_any_missing()` function (#38)

## Other Changes

* Modified data loading to ungroup input data when loading long form (#37)

* Updated citation and manuscript information

* Added OpenMP detection utility

* Implement logging of individual sample log likelihoods
  - May be useful for diagnosing issues with particular samples, such as those that come from different populations

# moire 3.4.0
## New features

* Implemented logging of latent genotypes (#14)
* Added new datasets: `namibia_data` and `regional_allele_frequencies` (#27)

## Bug fixes and improvements

* Fixed handling of NA values in allele frequency vector (#20)
  - The code now replaces NA values with 0 and displays a warning message
* Updated vignette with code examples using the new datasets (#27)
* Various documentation updates and minor cleanup

## Internal changes

* Modified src/Makevars to include ENABLE_PROFILER flag and link with -lprofiler (#24)
* Created new file src/profiler.cpp for profiling functions implementation (#24)
* Added `start_profiler()` and `stop_profiler()` functions for performance profiling (#24)

# moire 3.3.2
Minor bugfix that corrects an issue with temperature gradient tuning when using parallel tempering.

# moire 3.3.1
Minor bugfix that corrects an issue with parameter logging when not using parallel tempering.

# moire 3.3.0
This is a minor revision that greatly improves the speed of the MCMC computationally, various bug fixes, and improvements to numerical stability when starting the MCMC.


# moire 3.2.0
This is a minor revision that fixes bugs in the adaptive temperature gradient approach and changes the default priors on false positive and false negative rates.

- New default priors
- Fixed bug in adaptive temperature gradient approach
- Numerical stability improvements
- New summarization functions   
    - `calculate_med_allele_freqs()` calculates median allele frequencies
    - `plot_chain_swaps()` creates diagnostic plots for chain swaps when using parallel tempering

# moire 3.1.0
This is a minor revision that introduces new functionality to improve mixing of the MCMC. This also updates the required version of R to 4.0.0. and C++ to C++17.

- Added option to specify prior on within-host relatedness
- Added adaptive approach to tune temperature gradient used during parallel tempering
- Various bugfixes and improvements

# moire 3.0.0
This is a major revision to moire, introducing a simplified API and functionality to infer within host relatedness and effective MOI. This release also introduces a parallel tempering based approach that leverages OpenMP, greatly improving mixing of the MCMC.

# moire 2.2.0
- Added support for running multiple chains simultaneously, then pooling output
- fix bug with missing data
- various other bugfixes and improvements

# moire 2.1.0
- Implemented a new error model that removes sensitivity to total number of alleles at a locus
- Removed option to marginalize out latent genotypes below some complexity threshold
- bug fixes, documentation improvements

# moire 2.0.1
- Minor bugfix when sampling that caused computational slow down

# moire 2.0.0
- Underlying model no longer uses pseudo marginal MH algorithm. Instead, model is augmented with latent genotypes above some user defined complexity level which are then sampled. Loci below the user defined complexity level have the latent state fully marginalized out.
- Removed dependency on GSL
- various bugfixes and speedups

# moire 1.1.1

- fixed overflow bug that would dramatically increase computational costs
- fixed bug in sampling complexity of infection where accepted updates weren't being recorded in some cases

# moire 1.1.0

- Added several new common functions for analyzing data
- Added functions to import data in common formats to the format required
- Made errors an independent parameter across samples
- Changed error model to no longer depend on underlying number of strains contributing alleles
- Removed multiple chain implementations. If multiple chains are desired, use multiprocessing
- Added progress bar for duration of MCMC

# moire 1.0.0

- Initial release of moire.
