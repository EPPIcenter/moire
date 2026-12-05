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
- Only the **Tempered chain** at temperature 1 is recorded (see Parallel tempering).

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
| `clone_sharing` | logical | `clone_sharing` |
| `clone_families` | logical | `clone_families` (enables `clone_sharing` by default) |
| `group_parents` | integer | `group_parents` with clone families, else 0: 0 for the urn's group tables, 2 or 3 for ADR-0017's parent law (a related group of that many parent genomes, summed out) |
| `descent_share` | logical | `descent_share` with clone families: each clone of a related group carries a **Descent share** (`chain$clone_descent_share`, `chain$clone_partial`, `chain$partial_member_rate`) |
| `outcross` | logical | `outcross` with descent shares: a related group's partial members are partitioned into blocks, and a block of two or more is an **Outcross** (ADR-0017, step 8); `chain$clone_outcross` is recorded |
| `parent_sides` | logical | `parent_sides` with clone families (on by default with `group_parents = 2`): each clone of a related group carries a **Side** (`chain$clone_side`, `chain$member_side_rate`, `chain$partial_side_rate`) |
| `free_origin` | logical | `free_origin` with clone families: each related group has an origin, a site drawn uniformly, whose table its parents come from (ADR-0017, step 4); `clone_origin` and `clone_outsider_origin` are recorded |
| `fixed_site_freqs` | logical | Whether `site_freqs` fixed the sites' tables (validation runs) |
| `site_field` | logical | `site_field` with known sites: the sites' tables under a Gaussian-process prior across the sites, in place of the F-model (ADR-0017, step 4); no drift is sampled |
| `thin` | integer | `thin`, at least 1 |
| `label_gibbs_interval` | integer | the Gibbs label pass cadence in force after burn-in, chosen by the sampler under `"auto"` (`chain$label_schedule[[1]]["gibbs_interval"]`); `NA` with `fixed_labels` |

A fit is read only through the fields the current version writes:
`fit_model()` accepts a `moire_fit` with a `model` or a `moire_store` backed
by `analysis.rds`, and refuses fits saved by earlier versions.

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
| `population_labels` | as passed, may be `NULL`, named, character or factor | integer 1..K in sample order, or `NULL`; also `sites` (the site names, population order: factor levels or sorted values), `fixed_labels`, and `initial_population_labels`, `split_merge_interval` (0) and `label_gibbs_auto` (`FALSE`) set to match |
| `detection_reads`, `kappa_*` | as passed | numeric; plus `floor_fraction`, `floor_reads` from `args$data$detection_floor` |
| `freq_sampler` | `"nuts"` (default) or `"salt"` | resolved (`"salt"` when omitted alongside `site_field = TRUE` or `marginalize_latents = TRUE`); plus `freq_use_nuts` (`TRUE` when `"nuts"` and `site_freqs` is `NULL`, `site_field = FALSE`, and `marginalize_latents = FALSE`) |
| `site_field_sampler` | `"nuts"` (default) or `"rw"` | resolved (`"rw"` when omitted alongside `site_field = TRUE` and `marginalize_latents = TRUE`); plus `site_field_use_nuts` (`TRUE` when `site_field = TRUE`, `"nuts"`, and `marginalize_latents = FALSE`) |
| `within_host_sampler` | `"nuts"` (default) or `"rw"` | same; plus `within_host_use_nuts` (`TRUE` when `count_observation` and `"nuts"`) |
| `biomass_dropout`, `include_zero_read_loci`, `locus_failure_rate`, `eps_pos_density` | `NULL` / `FALSE` / `0.02` / `NULL` | resolved logicals (`biomass_dropout` auto-enables from read counts + `parasite_density` and requires both when `TRUE`; `eps_pos_density` auto-enables from varying `parasite_density` on both binary and count data) and numeric `locus_failure_rate`, plus `has_parasite_density`, `num_batches`, `batch_index`, `batch_names`, `parasite_density`, `locus_efficiency`, `zero_read_loci` (ADR-0030) |
| `within_chain_threads` | positive integer (default `1L`) | integer, capped at hardware concurrency with a warning if exceeded (ADR-0027) |

## Chain fields

### Always present

| Field | Shape | Term | Notes |
|---|---|---|---|
| `llik_burnin`, `prior_burnin`, `posterior_burnin` | numeric, every burn-in sweep | | Of the tempered chain at temperature 1. |
| `llik_sample`, `prior_sample`, `posterior_sample` | numeric, every sampling sweep | | Unthinned; align with `recorded_posterior()`. `posterior_sample` picks the relabelling pivot (`map_allocation()`). |
| `data_llik` | list over samples of numeric over steps | | Per-sample genotyping log-likelihood summed over loci (`Chain::get_llik(i)`). Never read in R. |
| `coi` | list over samples of integer over steps | **COI** (m) | Under co-transmission holds **inoculations** J, not the strain count. |
| `lam_coi` | numeric over steps; list over populations of numeric over steps with `population_coi` | **Mean COI** (λ) | The ZTP rate. Spatial: see Spatial. |
| `mean_coi` | same shape as `lam_coi` | **Mean COI** | Added in R: the mean of the COI prior, Poisson(λ) on 1 to `max_coi` (`λ / (1 − e^−λ)` when the cut holds little mass). Not the average sampled COI (`summarize_population_coi()`). |
| `allele_freqs` | list over populations of list over loci of list over steps of numeric over alleles | **Allele frequencies** | Always population-first, K = 1 included. Spatial: see Spatial. |
| `eps_neg` | list over samples of numeric over steps | **False-negative rate** | Under the count model, the assay's half of dropout only. |
| `eps_pos` | list over samples of numeric over steps | **False-positive rate** | |
| `relatedness` | list over samples of numeric over steps | **Relatedness** (r) | All 0 with `allow_relatedness = FALSE`. Under co-transmission derived from (J, B, ψ), not sampled. Meaningless at `coi == 1`; `summarize_relatedness()` masks those draws. With clone sharing it is r for the strains that are not clones (each clone's strain is a lineage of its own), and meaningless where every strain is a clone; `summarize_relatedness()` reports the sample's relatedness over all its strains, 1 - (e - 1) / (m - 1), and `summarize_effective_coi()` e = b + (m - b)(1 - r), b = max(1, clones carried) (ADR-0014, amended 2026-11-29). |
| `latent_genotypes` | list over samples of list over loci of list over steps of integer | **Latent genotype** | 0-based allele indices, unordered (sorted ascending under `marginalize_latents = TRUE`). Empty step lists unless `record_latent_genotypes = TRUE`. Under `marginalize_latents = TRUE`, drawn on demand at recorded steps from the exact backward-DP conditional $P(g \mid y, \text{state})$ using a separate recording PRNG without perturbing the chain (empty integer vector at missing loci). Never read in R. |
| `population_labels` | list over samples of integer over steps | **Label** (z) | 1-based. All 1 when K = 1. |
| `population_membership` | list over samples of list over steps of numeric over populations | **Membership** / **label conditional** | The label conditional (normalised, with log π) on Gibbs sweeps, a 0/1 indicator of the sampled label on Metropolized sweeps. `c(1)` when K = 1. Averaged by `summarize_population_membership()`. |
| `population_weights` | list over steps of numeric over populations | **Mixing weights** (π) | Step-major, unlike the per-sample fields. `c(1)` when K = 1. |
| `observed_coi` | integer over samples | **Naive COI** | Static data summary. Never read in R (`calculate_naive_coi()` recomputes it). |
| `swap_store`, `swap_acceptances`, `swap_barriers`, `temp_gradient` | | | See Parallel tempering. Present with one tempered chain too. |
| `acceptance_rates`, `sampling_variances`, `label_schedule` | list over tempered chains | | See Diagnostics. |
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
| `site_field_nuts_diagnostics` | list over blocks (`joint`, `anc_held`, `hyper_centered`) | Post-burn-in NUTS attempts, accepts, divergences, leapfrog steps, max-depth hits (saturated trajectories only, excluding trees that U-turn on their final doubling) and step sizes | `site_field` and `site_field_sampler = "nuts"` |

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
groups, with clone families) the group-label move visited, and those exceeding
512 joint founder classes at a locus (left in place with explicit latent
genotypes, or moved via the exact fixed-founder Gibbs fallback under
`marginalize_latents = TRUE`, ADR-0025).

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

### Template biomass dropout and density-aware contamination (ADR-0030)

Present when `model$biomass_dropout` or `model$eps_pos_density` is `TRUE`.

| Field | Shape | Term | Present (non-empty) when |
|---|---|---|---|
| `template_biomass` | list over samples of numeric over steps | **Template biomass** ($B_i$) | `biomass_dropout` |
| `biomass_calibration` | list over batches of numeric over steps | Per-batch log calibration ($\alpha_b$) | `biomass_dropout && has_parasite_density` |
| `eps_pos_density_slope` | numeric over steps | Shared centered log-density slope ($\beta_{\varepsilon^+}$) | `eps_pos_density` |
| `eps_pos_hier_mu` | list over batches of numeric over steps | Per-batch logit false-positive intercept ($\mu_{\varepsilon^+,b}$) | `eps_pos_density` |
| `eps_pos_hier_sigma` | numeric over steps | Host SD on logit false-positive rate ($\sigma_{\varepsilon^+}$) | `eps_pos_density` |

Summarized by `summarize_template_biomass()` and included in `summarize_fit()` (`samples` and `parameters` tables).

### Parallel tempering (`pt_chains` > 1)

Present with one tempered chain too, then trivial.

| Field | Shape | Notes |
|---|---|---|
| `temp_gradient` | numeric over tempered chains | Final ladder, after adaptation; `[1]` is 1. |
| `swap_store` | integer, one per sweep with a swap round | 0-based index of the tempered chain at temperature 1 after each round. Burn-in + sampling sweeps when `pt_chains > 1`; sampling sweeps only (all 0) with one tempered chain. |
| `swap_acceptances` | numeric over adjacent pairs (tempered chains − 1) | Accepted swaps during sampling only; counts, not rates. |
| `swap_barriers` | numeric over adjacent pairs | Mean swap rejection probability over the burn-in sweeps after the last temperature adaptation (`MCMC::adapt_temp` resets it; `MCMC::finalize` averages). NaN when fewer than two swap rounds counted. |

In `MCMC::sample`, after every chain completes its sweep, only
`chains[swap_indices[0]]` (the chain at temperature 1) is recorded.

### Diagnostics

`acceptance_rates`, `sampling_variances` and `label_schedule` are lists over
tempered chains in construction order (tempered chain `i` started at
`pt_chains[i]`), not temperature order. Acceptances are cumulative counts
since the chain started, burn-in included, not rates. None of them is read
by R code.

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

`freq_nuts_diagnostics` (present only when `sampler_args$freq_use_nuts` is `TRUE`;
ADR-0023): named list over the six NUTS updates of tempered chain 0 (`p`, `p_anc`,
`joint_locus`, `drift_centered`, `drift_nc`, `drift_hyper`). Scalar updates hold
`dim`, `step_size`, `frozen`, `attempts`, `accepts`, `mean_accept_stat`,
`divergences`, `burnin_divergences`, `infeasible_starts`, `mean_leapfrog_steps`,
and `max_depth_hits`; vector updates (`p`, `p_anc`, `joint_locus`) aggregate the
counts across active elements and report `blocks` and `step_sizes`. `attempts`,
`accepts`, `divergences`, `mean_accept_stat`, `mean_leapfrog_steps`, and
`max_depth_hits` accumulate during sampling only; `infeasible_starts` counts
any call whose initial point or gradient was non-finite (burn-in or sampling).

`within_host_nuts_diagnostics` (present on the chain only when
`count_observation = TRUE` and `within_host_sampler = "nuts"`, ADR-0024):
a list with one entry `count_sample` summarizing the cold chain's per-sample
3D NUTS transitions across samples: post-burn-in `attempts`, `accepts`,
`mean_accept_stat`, `divergences`, `divergence_rate`, `mean_leapfrog_steps`,
and `max_depth_hits`, plus `burnin_divergences`, `infeasible_starts` (counted
across both burn-in and post-burn-in transitions, unlike `attempts`), and
`step_sizes` (numeric vector over samples).

## How summaries tell which model was fit

Ask `fit_model(x)` (`R/fit_model.R`), which accepts either a `moire_fit` or
a `moire_store`: `model$within_host`, `model$observation`,
`model$num_populations` (or `population_count()`), `model$fixed_labels`,
`model$population_coi`, `model$learned_drift_prior`,
`model$sampled_ancestor`, `model$site_field`, `model$clone_sharing`,
`model$clone_families`, `model$group_parents`, `model$descent_share`,
`model$outcross`, `model$parent_sides`, `model$free_origin`, `model$thin`,
and `model$label_gibbs_interval`. Read option values from `x$sampler_args`,
never from `args`, which holds them unresolved; and do not test which fields
a chain carries.

One check is about the fit, not the model: `!is.null(fit$pivot)` (already
relabelled; `ensure_relabeled()`).
Per-draw quantities that depend on the model go through helpers that take it:
`strain_count()`, `sample_effective_coi()`, `multi_strain_relatedness()`.
Summaries of draws go through `R/draws.R`: `fit_view(x, fields)` materialises
only the requested fields into chain-shaped lists, `draw_blocks(x, fields,
merge_chains)` yields those same shapes one Window at a time for streaming
summaries (`summarize_shared_clones()`), `summarize_sample_draws()` and
`summarize_locus_draws()` summarise one sample or locus at a time, and
`per_chain()` and `draw_quantiles()` decide pooling and quantiles. The sample
table is one `summarize_sample_draws()` call per quantity in
`sample_quantities(model)`.

## Stores

When `run_mcmc()` runs with `output_dir` (or when `export_parquet()` writes
an in-memory fit), draws live on disk in a windowed Parquet **Analysis**
store (`design/specs/store-layout.md`, ADR-0020) rather than inside a
`moire_fit`. `open_moire_store(path)` returns a `moire_store` handle whose
top-level `model`, `sampler_args`, `seed`, and `chain_seeds` come from
`analysis.rds`. Every summary (`summarize_fit()`, `check_fit()`,
`relabel_populations()`, `plot_chain_swaps()`, `calculate_med_allele_freqs()`,
and every `summarize_*()`) accepts a `moire_store` by calling
`fit_view(x, fields)` (or `draw_blocks()` for `summarize_shared_clones()`).

For an in-memory `moire_fit`, `fit_view(x, fields)` checks that every named
field belongs to `model_chain_fields(model)` and returns `x` unchanged
(attaching the virtual field `posterior_recorded` when asked). For a
`moire_store`, `store_fit_view()` (`R/store_reader.R`, delegating to
`view_populations()` in `R/store_populations.R` and `view_clones()` in
`R/store_clones.R`) performs four steps:

1. Reads only the Parquet tables and columns needed for `fields`, from closed
   **Window**s (`_closed/window-NNNNNN`) with `phase == "sampling"` only.
2. Rebuilds `args$data` (`data`, `sample_ids`, `loci`, `is_missing`, plus
   `read_counts` and `depth` when recorded) from `<run>/structure/`.
3. Synthesizes fields omitted from disk when fixed or degenerate: all-zero
   `relatedness` under `model$within_host == "independent_strains"`,
   fixed-site `population_labels`, `population_membership`, and
   `population_weights` from `structure/samples.parquet`, and trivial `K = 1`
   population fields.
4. Applies persisted ECR permutations from `<analysis>/relabel/` when the
   requested fields include any population-indexed field under unlabelled
   `K > 1`, warning and realigning if newer sampling Windows have closed
   since `relabel.json` was written.

Every chain field that `fit_view()` serves maps to its store table and
column(s) as follows:

| Chain field | Store table | Column(s) | Notes |
|---|---|---|---|
| `posterior_recorded` (virtual) | `run_scalars` | `posterior` | Stored as C++ `float`; gives exact MAP pivot parity with `posterior_sample`. |
| `coi` | `samples` | `coi` | Integer vector per sample (`J` under co-transmission). |
| `eps_pos`, `eps_neg` | `samples` | `eps_pos`, `eps_neg` | |
| `relatedness` | `samples` | `relatedness` | Omitted on disk when `within_host == "independent_strains"`; `fit_view()` synthesizes all-zero vectors. |
| `within_host_evenness` | `samples` | `within_host_evenness` | Present when `observation == "counts"`. |
| `template_biomass` | `samples` | `template_biomass` | Present when `biomass_dropout`. |
| `biomass_calibration` | `batches` | `batch_idx`, `biomass_calibration` | Present when `biomass_dropout && has_parasite_density`. |
| `eps_pos_hier_mu` | `batches` | `batch_idx`, `eps_pos_hier_mu` | Present when `eps_pos_density`. |
| `eps_pos_density_slope`, `eps_pos_hier_sigma` | `run_scalars` | `eps_pos_density_slope`, `eps_pos_hier_sigma` | Present when `eps_pos_density`. |
| `co_transmitting` | `samples` | `co_transmitting` | Present when `within_host == "co_transmission"`. |
| `lam_coi`, `mean_coi` | `run_scalars` or `populations` | `lam_coi`, `mean_coi` | From `run_scalars` when `!population_coi`, from `populations` when `population_coi`. `mean_coi` is derived in R by `coi_prior_mean()`. |
| `allele_freqs` | `allele_frequencies` | `population`, `locus_idx`, `allele_idx`, `frequency` | Sampling phase only. |
| `ancestral_freqs` | `ancestral_frequencies` | `locus_idx`, `allele_idx`, `frequency` | Sampling phase only; present when `sampled_ancestor`. |
| `population_labels` | `samples` or `structure/samples` | `population` or `site_idx` | `samples.population` for unlabelled `K > 1`; synthesized from `structure/samples.site_idx` for `fixed_labels`; all `1L` for `K = 1`. |
| `population_membership` | `population_membership` or `structure/samples` | `sample_idx`, `population`, `prob` | `population_membership` table for unlabelled `K > 1`; 0/1 indicator from `structure/samples.site_idx` for `fixed_labels`; `c(1)` for `K = 1`. |
| `population_weights` | `populations` or `structure/samples` | `weight` | `populations.weight` for unlabelled `K > 1`; sample shares (float32-rounded) from `structure/samples.site_idx` for `fixed_labels`; `c(1)` for `K = 1`. |
| `population_drift` | `populations` | `drift` | Present when `K > 1 && !site_field`. |
| `population_drift_mean`, `population_drift_concentration` | `run_scalars` | `population_drift_mean`, `population_drift_concentration` | Present when `learned_drift_prior`. |
| `site_field_variance`, `site_field_length`, `site_field_nugget` | `run_scalars` | `site_field_variance`, `site_field_length`, `site_field_nugget` | Present when `site_field`. |
| `evenness_log_mean`, `evenness_log_sd` | `run_scalars` | `evenness_log_mean`, `evenness_log_sd` | Present when `observation == "counts"`. |
| `co_transmission_fraction` | `populations` | `co_transmission_fraction` | Present when `within_host == "co_transmission"`. |
| `co_transmission_duplication` | `run_scalars` | `co_transmission_duplication` | Present when `within_host == "co_transmission"`. |
| `carried_clones` | `sample_clones` | `sample_idx`, `clone_id` | Sparse rows per filled clone slot; empty samples yield `integer(0)`. |
| `clone_founders` | `clone_founders` | `clone_id`, `founders` | Sampling phase only; `LIST<INT32>` of length `num_loci` rebuilt into `loci x clones` matrices. |
| `clone_fill_rate`, `clone_concentration`, `founder_mismatch_rate` | `run_scalars` | `clone_fill_rate`, `clone_concentration`, `founder_mismatch_rate` | Present when `clone_sharing`. |
| `clone_family` | `clones` | `clone_id`, `family_id` | Null `family_id` rows (clone formation) are renumbered sequentially after real groups. |
| `family_joining_rate` | `run_scalars` | `family_joining_rate` | Present when `clone_families`. |
| `group_drift` | `run_scalars` | `group_drift` | Present when `clone_families && group_parents == 0`. |
| `clone_parent_likeness` | `clones` + `families` | `clones.family_id`, `families.parent_likeness` | Joined per step on `(iteration, family_id)` when `group_parents == 2`; `NA` when `family_id` is null. |
| `clone_side` | `clones` | `side` | `INT8` (`0`, `1`, `2`); present when `parent_sides`. |
| `member_side_rate`, `partial_side_rate` | `run_scalars` | `member_side_rate`, `partial_side_rate` | Present when `parent_sides`. |
| `clone_origin`, `clone_outsider_origin` | `clones` | `origin`, `outsider_origin` | Present when `free_origin`. |
| `outsider_local_rate` | `run_scalars` | `outsider_local_rate` | Present when `free_origin && descent_share`. |
| `clone_descent_share`, `clone_partial` | `clones` | `descent_share`, `is_partial` | `is_partial` boolean converted to 0/1 integer; present when `descent_share`. |
| `partial_member_rate` | `run_scalars` | `partial_member_rate` | Present when `descent_share`. |
| `clone_outcross` | `clones` | `outcross_id` | Present when `outcross`. |
| `latent_genotypes` | `latent_genotypes` | `sample_idx`, `locus_idx`, `alleles` | Sampling phase only when `record_latent_genotypes = TRUE`; bitstring decoded to 0-based indices. Empty lists when unrecorded. |
| `observed_coi` | `structure/samples` | `observed_coi` | Static data summary. |
| `swap_acceptances` | `swaps` | `temperature_pair`, `accepted` | Summed across sampling Windows per pair; `numeric(0)` when `pt_chains <= 1`. |
| `swap_barriers` | `swaps` | `window`, `temperature_pair`, `barrier` | Last finite barrier per pair across Windows; `NaN` when none; `numeric(0)` when `pt_chains <= 1`. |
| `temp_gradient` | `events` | `payload` (`type == "burn_in_ended"`) | `temperatures` array; falls back to `sampler_args$pt_chains` before burn-in ends. |
| `label_schedule` | `events` | `payload` (`type == "burn_in_ended"`) | `label_schedule` entries decoded per tempered chain. |

`samples.effective_coi` is also written to Parquet for external DuckDB,
Arrow, and Python queries. moire's own summaries recompute effective COI from
`coi`, `relatedness`, and `co_transmitting` through `fit_view()` so fit and
store summaries run one code path.

Fields that no summary reads are not served by `fit_view()`, and instead live
in store tables accessible via `read_store_table()`:

- Unthinned `llik_*`, `prior_*`, and `posterior_*` are not stored; recorded
  steps across both `burn_in` and `sampling` live in
  `run_scalars.{likelihood, prior, posterior}`.
- `data_llik` is not recorded in v1.
- `swap_store` is replaced by `chains.{temperature_slot, tempered_chain,
  temperature, prior, likelihood}` at recorded sweeps.
- `acceptance_rates` is replaced by per-Window deltas in
  `acceptance.{tempered_chain, sampler, accepted, proposed}` (with sampler
  metadata in `structure/samplers`).
- `sampling_variances` sits in the `burn_in_ended` event payload in `events`.
- `max_runtime_reached` and `total_runtime` sit in the `run_ended` event
  payload in `events`.

## Adding a field

1. **In-memory accumulating sink (`src/mcmc.h`, `src/mcmc.cpp`, `src/main.cpp`).**
   Add the store vector to `src/mcmc.h`, size it in `MCMC`, fill it in
   `MCMC::sample` inside the recording branch (after the parallel sweep, on
   `chains[swap_indices[0]]` when `thin` hits), and expose it in
   `src/main.cpp` via `res.add("name", value)` inside the `if` of its option.
2. **Window buffer (`src/window_buffer.h`, `src/window_buffer.cpp`).**
   Add the column buffer to the matching table struct, record it in the same
   phase rule (light Trace in both `burn_in` and `sampling`, heavy Trace in
   `sampling` only), clear it on flush, and return it under its exact Parquet
   column name in `WindowBuffer::take_tables()`.
3. **Checkpoint classification (`src/checkpoint.cpp`, `src/chain.cpp`).**
   Every new member of `Chain`, `MCMC`, or `Sampler` (and their nested
   structs) must be classified in the inventory comment in `src/checkpoint.cpp`
   as state, cache, constant, or scratch. Add primary state fields to the
   X-macro list so both save and load handle them (`state_io::Reader::finish()`
   throws on unread fields); rebuild any new derived cache inside
   `Chain::canonicalize()`. Gate changes with `test-checkpoint-trace.R`,
   `test-checkpoint-reload.R`, and `test-driver-checkpoint.R`.
4. **Store schema, export, live converter, and draw view (`R/store_*.R`, `R/draws.R`).**
   Declare the column and its Parquet type in `R/store_schema.R` (or in the
   area hook in `R/store_populations.R` / `R/store_clones.R`). Wire it into
   `export_parquet()` (`R/store_export.R` or the area hook),
   `convert_window_tables()` (`R/store_run.R`), `model_chain_fields()`
   (`R/draws.R`), `store_fit_view()` (`R/store_reader.R` or the area hook),
   and `store_window_block()` (`R/store_clones.R`) if streaming summaries read
   it.
5. **Relabelling and model flags (`R/fit_model.R`, summaries).**
   If the field is indexed by population, list it with its layout in
   `R/fit_model.R:population_fields`, or summaries will mix labels. If a new
   option produces it, add the flag to `resolved_fit_model()`, branch on
   `fit_model(x)` in the summaries (`R/summary.R`, `R/fit_summary.R`,
   `R/populations.R`), and add a parameter-table row in
   `R/fit_summary.R:fit_series` if it is a population-level parameter.
6. **Tests and fixtures.**
   Update `chain_of()` in `tests/testthat/test-fit-summary.R` (fits go
   through `fake_fit()`, `tests/testthat/helper-fit.R`), add schema and
   round-trip checks in `tests/testthat/test-store-*.R`, and regenerate
   `data/mcmc_results.rda` with `data-raw/mcmc_results.R` if the field is
   always present.
7. **Docs.**
   Document the field in `run_mcmc()` roxygen, `design/specs/store-layout.md`,
   and this file.
