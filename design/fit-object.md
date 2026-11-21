# The fit object

What `run_mcmc()` returns, field by field. Terms in bold are the glossary's
(`../GLOSSARY.md`). Each chain is built in `src/main.cpp:run_mcmc`, one
named field at a time (`NamedList`), from the stores filled in
`src/mcmc.cpp:MCMC::sample`. `R/mcmc.R:run_mcmc` (inner `handle_chain_result`)
then adds `mean_coi`, and `new_moire_fit()` (`R/fit_model.R`) assembles the
fit. The chains' layout is internal: users read fits through
`summarize_fit()` and the `summarize_*()` functions.

## Shape vocabulary

- **Recorded step**: a sampling sweep whose state was stored. Sweeps `0,
  thin, 2*thin, ...` of the sampling phase (`MCMC::sample`), so a chain has
  `ceiling(samples_per_chain / thin)` of them, fewer if `max_runtime_reached`.
  Burn-in is never recorded.
- **Every sweep**: one entry per sweep, unthinned. `recorded_posterior()` in
  `R/populations.R` maps these onto recorded steps with
  `seq(1, n, by = thin)`.
- "list over samples of X over steps" means `chain$field[[sample]][[step]]`
  or `chain$field[[sample]][step]`. Sample-major, not step-major: almost every
  per-sample store is indexed sample first.
- Samples, loci and alleles follow `args$data$sample_ids`, `args$data$loci`
  and the allele order of `args$data$data`. Populations are 1-based in R.
- Only the replica at temperature 1 is recorded (see Parallel tempering).

## Top level (`moire_fit`)

| Element | Shape | Notes |
|---|---|---|
| `chains` | list over chains (`num_chains`) | One per independent MCMC. Fields below. |
| `args` | named list | The formals of `run_mcmc()` as captured by `mget(names(formals()))`. See below. |
| `model` | named list | The model the run used, every option resolved. Read it with `fit_model()`. See below. |
| `sampler_args` | named list | The arguments the sampler ran with, every option resolved, less the data. See below. |
| `seed` | integer | Resolved seed (drawn when `seed = NULL`). |
| `chain_seeds` | integer over chains | `seed + (i - 1) * n_pt`; `resolve_mcmc_seeds()`. |
| `runtime` | `difftime` | Wall clock of the whole call. Units chosen by R. |
| `pivot` | integer over samples | Absent from `run_mcmc()`'s result. Added by `relabel_populations()`; its presence is how `ensure_relabeled()` knows the fit is aligned. |

Class is `"moire_fit"`; `print.moire_fit` runs `check_fit()`.

`run_mcmc()` stops before returning on an **initialization failure**: the
chain-level result is then `list(initialization_failed = TRUE, diagnostics =
...)` and `handle_chain_result` raises `moire_initialization_failure`.

### `model` is what ran; `args` is what was passed

`args` is captured after `seed` and `is_missing` are resolved and before
anything else is. `model` (`resolved_fit_model()`) records what the sampler
ran with:

| `model$` | Values | From |
|---|---|---|
| `within_host` | `"independent_strains"`, `"related_strains"`, `"co_transmission"` | `co_transmission`, `allow_relatedness`; named as the lineage-count laws in `src/lineage_law.h` |
| `observation` | `"binary"`, `"counts"` | `count_observation`, resolved from the data when `NULL` |
| `num_populations` | integer | `num_populations`, or the number of sites in `population_labels` |
| `fixed_labels` | logical | `population_labels` given: each population is a known **Site** and no move changes a label (ADR-0017, "Next" step 3) |
| `population_coi` | logical | `population_coi && num_populations > 1` |
| `learned_drift_prior` | logical | K > 1 and `hierarchical_drift` |
| `sampled_ancestor` | logical | K > 1 and `sample_ancestral` |
| `spatial` | logical | `spatial` |
| `clone_sharing` | logical | `clone_sharing` |
| `clone_families` | logical | `clone_families` (which needs `clone_sharing`) |
| `group_exchange` | logical | `group_exchange` with clone families and K > 1: the **Group exchange move** runs (ADR-0016, ticket 16) |
| `group_parents` | integer | `group_parents` with clone families, else 0: 0 for the urn's group tables, 2 or 3 for ADR-0017's parent law (a related group of that many parent genomes, summed out) |
| `outcross` | logical | `outcross` with descent shares: a related group's partial members are partitioned into blocks, and a block of two or more is an **Outcross** (ADR-0017, step 8); `chain$clone_outcross` is recorded |
| `free_origin` | logical | `free_origin` with clone families: each related group has an origin, a site drawn uniformly, whose table its parents come from (ADR-0017, step 4); `clone_population` is then the origin, not the carriers' site |
| `fixed_site_freqs` | logical | Whether `site_freqs` fixed the sites' tables (validation runs) |
| `site_field` | logical | `site_field` with known sites: the sites' tables under a Gaussian-process prior across the sites, in place of the F-model (ADR-0017, step 4); no drift is sampled |
| `targeted_tempering` | logical | `targeted_tempering`, or `tempered_samples` given (ADR-0016, ticket 14) |
| `tempering_terms` | `"likelihood"`, `"transmission"`, `NA` | `tempering_terms` with targeted tempering, else `NA`: which part of a tempered sample's likelihood a tempered chain heats (ADR-0016, ticket 15) |

| `thin` | integer | `thin`, at least 1 |
| `label_gibbs_interval` | integer | the Gibbs label pass cadence in force after burn-in, chosen by the sampler under `"auto"` (`chain$label_schedule[[1]]["gibbs_interval"]`); `NA` with `fixed_labels` |

A fit is read only through the fields the current version writes:
`fit_model()` refuses anything that is not a `moire_fit` with a `model`, and
fits saved by earlier versions are not read.

### `sampler_args` is what the sampler read

`resolve_mcmc_args()` (`R/options.R`) turns `args` into the list
`src/parameters.cpp` reads; `sampler_args` is that list less the data,
which `args$data` holds (`data`, `read_counts`, `sample_ids`, `loci`), and
less each chain's own fields (`chain_number`, its seed, `samples`,
`simple_verbose`). Summaries read resolved values here, not from `args`.
Where the two differ:

| Option | In `args` (as passed) | In `sampler_args` |
|---|---|---|
| `seed` | resolved | same; each chain ran with `chain_seeds[i]` |
| `is_missing` | resolved logical matrix (loci x samples) | same |
| `count_observation` | as passed, may be `NULL` | `TRUE` or `FALSE`, from the data when `NULL` |
| `population_concentration` | as passed, may be scalar | length K |
| `population_coi` | as passed | `FALSE` when K = 1 |
| `label_gibbs_interval` | as passed, may be `"auto"` | integer; `label_gibbs_auto` says whether the sampler chose it (the cadence it chose is `model$label_gibbs_interval`) |
| `pt_chains` | as passed, count or ladder | the starting ladder; the final one is `chain$temp_gradient` |
| `coordinates`, `knots` | as passed, `knots` may be `NULL` | matrices (km); also `spatial_x`/`_y`, `knot_x`/`_y` |
| `spatial_length_range` | as passed, may be `NULL` | shortest and longest correlation length; also `spatial_ell_min`/`_max` |
| `resistance_loci` | names or positions, may be `NULL` | 1-based positions |
| `population_labels` | as passed, may be `NULL`, named, character or factor | integer 1..K in sample order, or `NULL`; also `sites` (the site names, population order: factor levels or sorted values), `fixed_labels`, and `initial_population_labels`, `split_merge_interval` (0) and `label_gibbs_auto` (`FALSE`) set to match |
| `detection_reads`, `kappa_*` | as passed | numeric; plus `floor_fraction`, `floor_reads` from `args$data$detection_floor` |

## Chain fields

### Always present

| Field | Shape | Term | Notes |
|---|---|---|---|
| `llik_burnin`, `prior_burnin`, `posterior_burnin` | numeric, every burn-in sweep | | Of the replica at temperature 1. |
| `llik_sample`, `prior_sample`, `posterior_sample` | numeric, every sampling sweep | | Unthinned; align with `recorded_posterior()`. `posterior_sample` picks the relabelling pivot (`map_allocation()`). |
| `data_llik` | list over samples of numeric over steps | | Per-sample genotyping log-likelihood summed over loci (`Chain::get_llik(i)`). Never read in R. |
| `coi` | list over samples of integer over steps | **COI** (m) | Under co-transmission holds **inoculations** J, not the strain count. |
| `lam_coi` | numeric over steps; list over populations of numeric over steps with `population_coi` | **Mean COI** (λ) | The ZTP rate. Spatial: see Spatial. |
| `mean_coi` | same shape as `lam_coi` | **Mean COI** | Added in R: the mean of the COI prior, Poisson(λ) on 1 to `max_coi` (`λ / (1 − e^−λ)` when the cut holds little mass). Not the average sampled COI (`summarize_population_coi()`). |
| `allele_freqs` | list over populations of list over loci of list over steps of numeric over alleles | **Allele frequencies** | Always population-first, K = 1 included. Spatial: see Spatial. |
| `eps_neg` | list over samples of numeric over steps | **False-negative rate** | Under the count model, the assay's half of dropout only. |
| `eps_pos` | list over samples of numeric over steps | **False-positive rate** | |
| `relatedness` | list over samples of numeric over steps | **Relatedness** (r) | All 0 with `allow_relatedness = FALSE`. Under co-transmission derived from (J, B, ψ), not sampled. Meaningless at `coi == 1`; `summarize_relatedness()` masks those draws. |
| `latent_genotypes` | list over samples of list over loci of list over steps of integer | **Latent genotype** | 0-based allele indices, unordered. Empty step lists unless `record_latent_genotypes = TRUE`. Never read in R. |
| `population_labels` | list over samples of integer over steps | **Label** (z) | 1-based. All 1 when K = 1. |
| `population_membership` | list over samples of list over steps of numeric over populations | **Membership** / **label conditional** | The label conditional (normalised, with log π) on Gibbs sweeps, a 0/1 indicator of the sampled label on Metropolized sweeps. `c(1)` when K = 1. Averaged by `summarize_population_membership()`. |
| `population_weights` | list over steps of numeric over populations | **Mixing weights** (π) | Step-major, unlike the per-sample fields. `c(1)` when K = 1. |
| `observed_coi` | integer over samples | **Naive COI** | Static data summary. Never read in R (`calculate_naive_coi()` recomputes it). |
| `swap_store`, `swap_acceptances`, `swap_barriers`, `temp_gradient` | | | See Parallel tempering. Present with one replica too. |
| `acceptance_rates`, `sampling_variances`, `label_schedule` | list over replicas | | See Diagnostics. |
| `max_runtime_reached` | logical | | TRUE if `max_runtime` cut sampling short; then fewer recorded steps. |
| `total_runtime` | numeric | | Whole minutes, truncated (`Timer<..., std::chrono::minutes>`). |

### Populations (K > 1)

These fields are always present; with K = 1 they are empty (`list()` or
`numeric(0)`) or trivial (see above). The F-model is on only when K > 1
(`Chain::uses_f_model`).

| Field | Shape | Term | Present (non-empty) when |
|---|---|---|---|
| `population_drift` | list over populations of numeric over steps | **Drift** (F_k) | K > 1, not `site_field` (empty lists there) |
| `population_drift_mean` | numeric over steps | **drift prior mean** | K > 1 and `hierarchical_drift = TRUE` |
| `population_drift_concentration` | numeric over steps | **drift prior concentration** | same |
| `ancestral_freqs` | list over loci of list over steps of numeric over alleles | **Ancestral frequencies** | K > 1 and `sample_ancestral = TRUE`, or `site_field` |
| `site_field_variance` | numeric over steps | The site field's variance: F at distance 0 | `site_field` |
| `site_field_length` | numeric over steps | The site field's correlation length, km | `site_field` |
| `site_field_nugget` | numeric over steps | The share of the variance that is each site's own | `site_field` |

### Known sites (`population_labels`)

With `model$fixed_labels`, population `k` is site `sampler_args$sites[k]`
and the population fields change meaning:

- `population_labels` is the same at every step: the site.
- `population_membership` is the 0/1 indicator of the site at every step.
- `population_weights` is each site's share of the samples at every step.
  The weights are not sampled and they and their Dirichlet prior are left
  out of `prior_*` and `posterior_*`; `fit_series()` gives them no row.
- `acceptance_rates[[r]]` split, merge, label and (with clone sharing)
  `clone_group_*` counts stay 0; `label_schedule[[r]]["gibbs_interval"]`
  is 0.
- `summarize_shared_clones()` drops the population route from
  `post_related` and has no `post_co_population`: two samples of one site
  are not related by that.
- `relabel_populations()` finds the identity and changes nothing.

Population-indexed fields are permuted by `relabel_chain()`:
`population_labels` and `population_membership`, and every field
`population_fields(model)` (`R/fit_model.R`) lists with its layout:
`population_weights`, `population_drift`, `allele_freqs`, and when they are
per-population `lam_coi`, `mean_coi`, `co_transmission_fraction`. Every summary relabels
first (`ensure_relabeled()`); read these fields raw only after
`relabel_populations()`. `acceptance_rates` and `sampling_variances` are never
permuted.

### `population_coi = TRUE` (and K > 1)

| Field | Change |
|---|---|
| `lam_coi`, `mean_coi` | Numeric over steps becomes list over populations of numeric over steps. |
| `acceptance_rates[[r]]$mean_coi_accept`, `sampling_variances[[r]]$mean_coi_var` | Length 1 becomes length K. |

With K = 1 `population_coi` is silently off and the fields stay vectors.

### `co_transmission = TRUE`

Inserted after `relatedness` (or after the count-model fields).

| Field | Shape | Term | Notes |
|---|---|---|---|
| `co_transmitting` | list over samples of integer over steps | **co-transmitting inoculations** (B) | Strain count is `coi + co_transmitting`. |
| `co_transmission_fraction` | list over populations of numeric over steps | **Co-transmission fraction** (ω_k) | A list of length 1 when K = 1. Exploratory. |
| `co_transmission_duplication` | numeric over steps | **Duplication probability** (ψ) | Constant at its prior mean with `fixed_psi = TRUE`. |

Traps under this model:

- `coi` is J. `summarize_coi()` summarises J; the sample table reports it as
  `inoculations`.
- **Effective COI** is `coi + co_transmitting * co_transmission_duplication`
  (`R/summary.R:sample_effective_coi`), not the relatedness formula.
- `relatedness` is the value a COI of J + B would need for the same
  effective COI, for reporting only.
- **Extra lineages per inoculation** (ωψ) is not stored; `fit_series()`
  computes it.
- `acceptance_rates[[r]]$eff_coi_accept` stays 0 (the move is not used).
  There is no acceptance count for ω or ψ.

### `clone_sharing = TRUE`

Inserted before `latent_genotypes`. Exploratory (ADR-0014).

| Field | Shape | Term | Notes |
|---|---|---|---|
| `carried_clones` | list over samples of list over steps of integer | **Shared clone** | The ids of the shared clones the sample carries at that step, sorted; `integer(0)` for none. At most `min(coi, max_shared_clones)`. |
| `clone_founders` | list over steps of integer matrix, loci x clones | **Founder** | 1-based allele indices. Column `c` is the clone with id `c` at that step; every clone has a carrier. |
| `clone_fill_rate` | numeric over steps | **Clone fill rate** (ρ) | |
| `clone_concentration` | numeric over steps | **Clone concentration** (γ) | |
| `founder_mismatch_rate` | numeric over steps | **Founder mismatch rate** (η) | |

Clone ids are arbitrary and change between steps and chains, like
population labels, and get no relabelling: summaries must not depend on
them. `summarize_shared_clones()` reads `carried_clones` and
`clone_founders` into label-free tables: co-carriage per pair, the number
of shared clones (clones with two or more carriers) and of carriers per
step, and posterior clones with their carriers and modal founders. Its
`pairs` table also has `post_related`: the share of steps at which the two
samples carry one shared clone, carry clones of one **Related group**, or
share a population other than the main one (the **Occupied population**
with the most samples at that step, read from `population_labels`;
populations tied for the most are all main). With `num_populations > 1`,
`post_co_population` is that last route alone. Only `post_related` is
identified: a small population and a related group predict the same pairwise
allele sharing, so chains can hold one related set in either (ADR-0016).
No clone, family or population id enters it.
`fit_series()` reads the three traces into the parameter table as
`clone_fill_rate`, `clone_concentration` and `founder_mismatch_rate`,
shared rows that `check_fit()` checks for mixing and against their
priors. `check_fit()` also reads `carried_clones` for the split-R-hat of
the carriage indicator of the pairs with co-carriage nearest one half. `acceptance_rates[[r]]` gains `founder_mismatch_accept` and
`sampling_variances[[r]]` `founder_mismatch_var`, for η's Metropolis step.
With `num_populations > 1`, `acceptance_rates[[r]]` also gains
`clone_group_attempt` and `clone_group_capped`: the clone groups (linked
groups, with clone families) the group-label move visited, and those it
left in place because a locus had more than 512 joint founder classes.

### `clone_families = TRUE`

Inserted after `founder_mismatch_rate`. Needs `clone_sharing = TRUE`.
Fits **Related group**s (ADR-0016; the option and the code call them clone
families). Exploratory.

| Field | Shape | Term | Notes |
|---|---|---|---|
| `clone_family` | list over steps of integer | **Related group** (the code's **Clone family**) | Element `c` is the group of the clone with id `c` at that step (the columns of `clone_founders`); groups are numbered 1, 2, ... with no gaps. Every clone with a carrier, carried once included, is in a group once clone formation ends; during it no group holds a clone, and each clone is alone in a group of its own, numbered after them. |
| `clone_parent_likeness` | list over steps of numeric | **Parent likeness** (h) of each clone's related group | Only with `model$group_parents` 2. Element `c` is the h of the group of clone `c`, in the order of `clone_family`, so the clones of one group hold one value: the chance that the group's two parents are one genome at a locus, sampled with the group under the Beta(`parent_likeness_alpha`, `parent_likeness_beta`) prior. A group of one clone's founders do not read it, so its value is a draw of the prior. `NA` for a clone in no group (during clone formation). |
| `clone_side` | list over steps of integer | **Side** of each clone | Only with `model$parent_sides`. Element `c` is clone `c`'s side, in the order of `clone_family`: 0 for side * (a parent chosen afresh at each locus), 1 or 2 for one parent at every locus. The clones of one outcross share one. No two members (level 0) of one group hold side 1, nor side 2. A group of one clone's founders do not read it, so its value is a draw of the prior. 0 for a clone in no group (during clone formation). |
| `member_side_rate` | numeric over steps | The member side rate (ζ): the chance that a member is at a **Side**, each parent's equally | Only with `model$parent_sides`. Beta(`member_side_alpha`, `member_side_beta`) prior; each group's members' sides are their product given that no two share one, normalised. |
| `partial_side_rate` | numeric over steps | The partial side rate (ω): the chance that a partial member alone in its block, or an outcross, is at a **Side** | Only with `model$parent_sides`. Beta(`partial_side_alpha`, `partial_side_beta`) prior. |
| `clone_origin` | list over steps of integer | **Origin** of each clone's related group | Only with `model$free_origin`. Element `c` is the site (1-based, in the order of `population_labels`' sites) the group of clone `c` arose at, in the order of `clone_family`. |
| `clone_outsider_origin` | list over steps of integer | **Outsider origin** of each clone | Only with `model$free_origin`. Element `c` is the site (1-based, as `clone_origin`) whose frequencies clone `c`'s alleles not taken from its group's parents are drawn from, in the order of `clone_family`. The clones of one outcross share it. A member's enters only its prior. Without `model$descent_share`, or at one site, it equals `clone_origin`. |
| `outsider_local_rate` | numeric over steps | The outsider local rate (ψ): the chance that a clone's **Outsider origin** is its group's **Origin** | Only with `model$free_origin` and `model$descent_share`. Beta(`outsider_local_alpha`, `outsider_local_beta`) prior; one value per clone outside an outcross and per outcross. At one site it holds its prior mean. |
| `clone_descent_share` | list over steps of numeric | **Descent share** (κ) of each clone | Only with `model$descent_share`. Element `c` is the share of clone `c`, in the order of `clone_family`: 0.98 (one less `parent_mismatch_rate`) for a member, or one of `descent_share_levels` values inside (0, 1) for a partial member (0.1 to 0.9 by default). With `model$outcross`, a clone of an outcross is recorded at 0.49 (one less `parent_mismatch_rate`, halved): its share of the group's parents' alleles, whatever level it holds. |
| `partial_member_rate` | numeric over steps | The share of the clones in groups that are partial members | Only with `model$descent_share`. Clones of outcrosses count as partial members. |
| `clone_partial` | list over steps of integer | Whether each clone is a **partial member** | Only with `model$descent_share`. Element `c` is 1 for a partial member (a clone at a descent level above 0, in an outcross or not) and 0 for a member, in the order of `clone_family`. Read this, not `clone_descent_share`, to tell them apart: a member's share is recorded from a single-precision rate and can equal a partial level. |
| `clone_outcross` | list over steps of integer | **Outcross** of each clone | Only with `model$outcross`. Element `c` is clone `c`'s, in the order of `clone_family`: 0 for a member or a partial member in no outcross, else its outcross's number, 1, 2, ... at each step, held by the two or more partial members of one related group that form it. Outcross numbers are arbitrary and differ between steps, as family numbers do. |
| `group_drift` | numeric over steps | **Group drift** (F) | One value for every group. With `model$group_parents` above 0 the parent law has no F: the series holds its starting value and no summary reads it. |
| `family_joining_rate` | numeric over steps | **Family joining rate** (ξ) | The family concentration at a step is (n - 1)(1 - ξ) / ξ over its n clones in groups. |

Group numbers are as arbitrary as clone ids. The **Group table**s are
summed out by the sampler, so they are not recorded: the group-label move
draws them from their conditional given the founders for its step and
drops them. `summarize_shared_clones()` reads `clone_family` with
`carried_clones` into `post_co_family`, the co-family probability of each
pair of samples (two samples carry clones of one group, or one clone), the
number of groups of two or more clones per step (`steps$families`), and
**Posterior family**s over the posterior clones (a `family` column on
`clones` and a `families` table), all label-free; with
`num_populations > 1` the `families` table takes a `population` from its
carriers' rows of `population_membership`, after relabelling. It also
reads them, with `coi` (plus `co_transmitting` under co-transmission),
into **Posterior group**s: sets of samples built from `post_co_family` and
each group's carriers as posterior clones are from co-carriage, so a
posterior group can hold samples that share no clone. The `groups` table
gives each group's carriers, `post_present` and `group_share`, the
**Group share** (v_G): at each step the group's slots in each carrier over
the carrier's strain count, averaged over its carriers, then averaged over
the steps at which the group is present. `group_carriers` lists each
group's samples and their `post_carriage`. Strains outside clone slots are
in no group, so with `max_shared_clones` below a carrier's COI the share is
capped by their ratio. `fit_series()` reads `group_drift` into the
parameter table as a shared `group_drift` row, which `check_fit()` checks
for mixing and against its prior. `acceptance_rates[[r]]` gains
`group_drift_accept` and `sampling_variances[[r]]` `group_drift_var`, for
F's Metropolis step, and `clone_split_accept`, `clone_split_attempt`,
`clone_merge_accept` and `clone_merge_attempt` for the **Clone
split-merge** (a merge two of whose carriers are one sample counts as
attempted and not accepted).
With `group_exchange` and `num_populations > 1` it also gains
`absorb_accept`, `absorb_attempt`, `release_accept` and `release_attempt`
for the **Group exchange move** (see Diagnostics).

### `allow_relatedness = FALSE`

No fields change. `relatedness` is all 0, so effective COI equals `coi`.
The sample table drops the relatedness columns by reading
`args$allow_relatedness`. Incompatible with `co_transmission = TRUE`.

### Count observation (`count_observation` resolves to TRUE)

Inserted after `relatedness`. On by default when `args$data$read_counts`
exists.

| Field | Shape | Term | Notes |
|---|---|---|---|
| `within_host_evenness` | list over samples of numeric over steps | **Within-host evenness** (κ_i) | |
| `evenness_log_mean` | numeric over steps | | Mean of log κ across samples (`WithinHostEvenness::mu`). No glossary term. Never read in R. |
| `evenness_log_sd` | numeric over steps | | SD of log κ (`WithinHostEvenness::sigma`). Never read in R. |

**Recovered mass** and **detected richness** are not stored;
`summarize_recovered_mass()` derives them from `within_host_evenness`, the
strain count, `args$data$depth`, and `sampler_args`' `floor_fraction`,
`floor_reads`, `detection_reads` and `is_missing`.

### Spatial (`spatial = TRUE`, K = 1)

Appended after `total_runtime`, all fifteen whenever `spatial = TRUE`.

| Field | Shape | Term | Notes |
|---|---|---|---|
| `spatial_knots` | numeric matrix, knots x 2 (km) | **Knots** | Resolved knots (placed when `args$knots` is NULL). |
| `spatial_field` | list over steps of numeric over knots | **Neutral score** f(x) | Step-major. Stored unoriented: the sign flip to increase with easting happens in the summaries (`field_sign()`, `orient_field()` in `R/spatial.R`), and `spatial_loading` must be flipped with it. |
| `spatial_length` | numeric over steps | **Correlation length** of f | |
| `spatial_baseline` | list over loci of list over steps of numeric over alleles | **Frequency surface** baseline α_l | Zeros at resistance loci. |
| `spatial_loading` | list over loci of list over steps of numeric over alleles | **Frequency surface** loading B_l | Zeros at resistance loci. |
| `resistance_loci` | integer | **Resistance locus** | 1-based positions; `integer(0)` when none named. |
| `resistance_allele` | integer, 1 or 2 | | 1-based. |
| `resistance_field` | list over resistance loci of list over steps of numeric over knots | | Logit-scale process; frequency is `plogis(baseline + field)`. Empty list when no resistance loci. |
| `resistance_length`, `resistance_scale`, `resistance_baseline` | list over resistance loci of numeric over steps | **Correlation length**, process SD, logit intercept | Empty lists when no resistance loci. |
| `coi_field` | list over steps of numeric over knots | **COI surface** deviation h(x) | `log μ = coi_baseline + coi_field`. |
| `coi_length`, `coi_scale`, `coi_baseline` | numeric over steps | **COI surface** length, SD, intercept α | |

Changed meanings under `spatial`:

- `allele_freqs` is one population holding the average of the per-sample
  tables (`SpatialField::write_mean`), not a sampled table.
- `lam_coi`: with relatedness on and co-transmission off
  (`Chain::spatial_ecoi`), the shared ZTP rate, and the surface is on
  effective COI. Otherwise, the average over samples of the per-sample
  Poisson mean from the surface, and `mean_coi` is then the ZTP mean of that
  average, not the average ZTP mean.
- `acceptance_rates[[r]]` gains `spatial_accept` and `coi_spatial_accept`.

### Parallel tempering (`pt_chains` > 1)

Present with one replica too, then trivial.

| Field | Shape | Notes |
|---|---|---|
| `temp_gradient` | numeric over replicas | Final ladder, after adaptation; `[1]` is 1. |
| `swap_store` | integer, one per sweep with a swap round | 0-based index of the replica at temperature 1 after each round. Burn-in + sampling sweeps when `pt_chains > 1`; sampling sweeps only (all 0) with one replica. |
| `swap_acceptances` | numeric over adjacent pairs (replicas − 1) | Accepted swaps during sampling only; counts, not rates. |
| `swap_barriers` | numeric over adjacent pairs | Mean swap rejection probability over the burn-in sweeps after the last temperature adaptation (`MCMC::adapt_temp` resets it; `MCMC::finalize` averages). NaN when fewer than two swap rounds counted. |

A replica is recorded only when its `hot` flag is set (`MCMC::sample`). The
replica at temperature 1 is marked hot at construction; accepted swaps at the
cold pair (`MCMC::swap_chains`) and `MCMC::adapt_temp` move the flag.

With targeted tempering (ADR-0016, ticket 14) a replica at temperature β
raises only the **tempered samples'** likelihood to β, or with
`tempering_terms = "transmission"` (ticket 15) only their transmission
terms, and swaps read only that (`Chain::swap_llik`). Two more fields,
absent without it, and a third with transmission tempering:

| Field | Shape | Notes |
|---|---|---|
| `tempered_samples` | sample IDs | The tempered samples S, in sample order: `tempered_samples` as given, or chosen from the replica at temperature 1 (`Chain::choose_tempered_samples`) and then frozen. Empty if burn-in ended first. |
| `data_tx_llik` | list over samples of numeric over steps | With `tempering_terms = "transmission"`: each sample's transmission log likelihood summed over loci, the part of `data_llik` a tempered chain heats; summed over S it is the swap's energy ℓ_T,S (ADR-0016, ticket 15). |
| `tempering_frozen_at` | integer | Burn-in sweep (0-based) from which S held: 0 when given, `floor(tempering_freeze_fraction * burnin)` when chosen, −1 if never. Before it every replica sampled the posterior and every swap was accepted; `swap_barriers` restart there. |

### Diagnostics

`acceptance_rates`, `sampling_variances` and `label_schedule` are lists over
replicas in construction order (replica i started at `pt_chains[i]`), not
temperature order. Acceptances are cumulative counts since the chain started,
burn-in included, not rates. None of them is read by R code.

`acceptance_rates[[r]]`:

| Name | Shape |
|---|---|
| `allele_freq_accept` | list over populations of list over loci of integer over alleles |
| `coi_accept`, `eps_neg_accept`, `eps_pos_accept`, `eff_coi_accept`, `full_sample_accept` | integer over samples |
| `mean_coi_accept` | integer, 1 or K |
| `drift_accept` | integer over populations (empty when K = 1) |
| `ancestral_freq_accept` | list over loci of integer over alleles (empty when K = 1) |
| `drift_hyper_accept` | integer, `c(mean, concentration)` |
| `split_accept`, `split_attempt`, `split_blocked`, `merge_accept`, `merge_attempt` | integer (**split-merge move**) |
| `label_accept`, `label_attempt` | integer (**Metropolized label move**) |
| `clone_group_attempt`, `clone_group_capped` | integer; clone sharing with K > 1 only |
| `group_drift_accept`, `clone_split_accept`, `clone_split_attempt`, `clone_merge_accept`, `clone_merge_attempt` | integer; clone families only (**Clone split-merge**) |
| `group_status_accept`, `group_status_attempt` | integer; clone families only (the group-status move, `src/group_status.cpp`). One attempt per related group of two or more clones a sweep; an accept is an accepted proposal that changed a level or side |
| `founder_phase_accept`, `founder_phase_attempt` | integer; clone sharing only (the founder-phase move, `src/founder_phase.cpp`). An attempt is a pair of one sample's clones at a locus where their founders differ; an accept is an exchange |
| `absorb_accept`, `absorb_attempt`, `release_accept`, `release_attempt` | integer; with `model$group_exchange` only (**Group exchange move**). An attempt counts once its populations or group are chosen, so an absorb whose smaller population has a full slot, or a release that is no absorb's reverse, counts as attempted and not accepted |
| `spatial_accept` | integer, `c(w_accept, w_attempt, ell_accept, ell_attempt)`; spatial only |
| `coi_spatial_accept` | integer, accept/attempt pairs for weights, length, scale, intercept; spatial only |

No attempt counts are exported for the per-sample or allele-frequency moves,
and nothing for κ, ω, ψ or the per-locus latent-genotype move.

`sampling_variances[[r]]`: `allele_freq_var` (shaped like
`allele_freq_accept`), `eps_neg_var`, `eps_pos_var`, `r_var`, `eff_coi_var`
(over samples), `mean_coi_var` (1 or K), `drift_var` (over populations).

`label_schedule[[r]]`: named numeric, `gibbs_interval` (the **Gibbs label
pass** cadence in force after burn-in: 1, 10, or the fixed
`label_gibbs_interval`; 1 when K = 1), `velocity_gibbs`, `velocity_mixed`,
`switches_gibbs`, `switches_mh`, `cost_gibbs`, `cost_mh`, `cost_other` (NaN
unless `"auto"` with K > 1).

## How summaries tell which model was fit

Ask `fit_model(fit)` (`R/fit_model.R`): `model$within_host`,
`model$observation`, `model$num_populations` (or `population_count()`),
`model$population_coi`, `model$learned_drift_prior`,
`model$sampled_ancestor`, `model$spatial`, `model$clone_sharing`,
`model$clone_families`, `model$thin`. Read option
values from `fit$sampler_args`, never from `args`, which holds them
unresolved; and do not test which fields a chain carries.

One check is about the fit, not the model: `!is.null(fit$pivot)` (already
relabelled; `ensure_relabeled()`).
Per-draw quantities that depend on the model go through helpers that take it:
`strain_count()`, `sample_effective_coi()`, `multi_strain_relatedness()`.
Summaries of draws go through `R/draws.R`: `summarize_sample_draws()` and
`summarize_locus_draws()` take a function giving one chain's draws for a
sample or locus, and `per_chain()` and `draw_quantiles()` decide pooling and
quantiles. The sample table is one `summarize_sample_draws()` call per
quantity in `sample_quantities(model)`.

## Adding a field

1. `src/main.cpp:run_mcmc`: `res.add("name", value)`, inside the `if` of
   the option that produces it.
2. Store it in `src/mcmc.h` and fill it in `MCMC::sample` inside the
   recording branch (thin and hot-replica check), sized in the `MCMC`
   constructor.
3. If it is indexed by population, list it with its layout in
   `R/fit_model.R:population_fields`, or summaries will mix labels.
4. If a new option produces it, add the option to `model` in
   `resolved_fit_model()`, and branch on
   `fit_model(fit)` in the summaries (`R/summary.R`, `R/fit_summary.R`, `R/populations.R`,
   `R/spatial.R`); add a parameter-table row in `R/fit_summary.R:fit_series`
   if it is a population-level parameter.
5. Update the hand-built fits in tests: `chain_of()` in
   `tests/testthat/test-fit-summary.R` (fits go through `fake_fit()`,
   `tests/testthat/helper-fit.R`). Regenerate `data/mcmc_results.rda` with
   `data-raw/mcmc_results.R` if the field is always present.
6. Document it in the `run_mcmc()` roxygen and in this file.
