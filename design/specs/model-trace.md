# Trace: `model.tex` against the code

Each numbered equation of [`model.tex`](model.tex), by its label, with the
code that implements it and the `run_mcmc()` option that turns it on.
Defaults are `run_mcmc()`'s formals (`R/mcmc.R`) as
`resolve_mcmc_args()` and the `option_layers` of `R/options.R` resolve
them. Updated 22 November 2026 on branch `explore/nested-kin` at `0c395ab`
(syncing A1/A2/A5, B2, D1, F1/F3/F5, G2, H1/H2/H6/H7/H8 and all remaining
`model-review.md` candidates).

"Always" means the term is in every fit. An option written `x (d)` means
option `x` with default `d`.

## Equations

### Observation model

| Label | Implemented in | Option (default) |
|---|---|---|
| `eq:binary-rates` | `src/binary_observation_model.cpp:65-81` (`error_terms`) | `max_eps_neg (2)`, `max_eps_pos (2)`; used when `count_observation` resolves to `FALSE` (`R/options.R:84-97`) |
| `eq:obs-binary` | `src/binary_observation_model.cpp:83-113` (`log_likelihood`); missing pairs skipped in `src/chain.cpp:4234-4249` | `count_observation (NULL: on iff data carry read_counts)` resolved to `FALSE` |
| `eq:prior-eps` | `src/chain.cpp:4277-4283`, `4295-4302`; `src/sampler.cpp:357-360`, `52-86` (`log_dbeta`); support in `src/chain.cpp:3332-3345`, `3397-3410` | `eps_pos_alpha (1)`, `eps_pos_beta (399)`, `eps_neg_alpha (10)`, `eps_neg_beta (190)`. Always |
| `eq:floor` | `src/count_observation_model.cpp:67-76` (`reporting_floor`); `φ`, `R_0` from `R/utils.R:207-217`, passed by `R/options.R:309-320` | `detection_reads (20)`; count model |
| `eq:dropout` | `src/count_observation_model.cpp:87-125, 127-219` (per-allele-count `dropout_offsets`, `assay_rate` `113-118`, `combine_dropout` `102-111`); buckets `src/genotyping_data.cpp:113-180`; `s^max_i` in `src/chain.cpp:3997-3998` | count model |
| `eq:obs-count` | `src/count_observation_model.cpp:78-85` (`clear_probability`), `220-308` (read cache + clearing normaliser `283-307`), `311-356` (`error_terms`), `358-433` (`log_likelihood`) | `count_observation (NULL)` resolved to `TRUE` |
| `eq:dm` | `src/count_observation_model.cpp:220-308` (per-allele and clearing-normaliser terms); depth `src/genotyping_data.cpp:122-133`; reads only at reported alleles `R/utils.R:171-182` | count model |
| `eq:prior-kappa` | `src/observation_state.cpp:64-69` (`log_prior`), `73-110` (`update_hyper`, clamp `104-108`); bounds `src/chain.cpp:3485-3488`; prior term `src/chain.cpp:4285-4294` | `kappa_mu_mean (-0.7)`, `kappa_mu_sd (1)`, `kappa_sigma_shape (2)`, `kappa_sigma_scale (0.5)`; count model |

### Within-host model and transmission process

| Label | Implemented in | Option (default) |
|---|---|---|
| `eq:prior-lambda` | `src/chain.cpp:4329-4352`; `src/sampler.cpp:113-116`, `343-347`; bounds `src/chain.h:39`, `src/chain.cpp:3761-3793` | `mean_coi_shape (0.1)`, `mean_coi_scale (10)`. Always |
| `eq:prior-coi` | `src/sampler.cpp:93-128` (`ztpois_log_norm`, renormalised `dztpois` over `1..max_coi`); `src/chain.cpp:1156-1179` (`eff_coi_log_sum`); truncated `mean_coi` in `R/mcmc.R:998-1011` | `max_coi (20)`. Always |
| `eq:prior-r` | `src/chain.cpp:4306-4320`; inside the eff-COI sum `src/chain.cpp:1140-1144` | `r_alpha (1)`, `r_beta (1)`; `allow_relatedness (TRUE)` |
| `eq:lineage-law` | `src/lineage_law.h:46-52` (`related_strains`), `120-136` (`LineageWeights::fill`) | `allow_relatedness (TRUE)` |
| `eq:ecoi` | `src/lineage_law.h:70-71` (`effective_coi`); `src/chain.cpp:764` | always (with relatedness) |
| `eq:tx-ie`, `eq:spanning` | `src/spanning_series.h:5-16`, `src/spanning_series.cpp:28-122`; the inclusion-exclusion form is the comment's, not computed | always |
| `eq:tx` | `src/transmission_process.cpp:151-226` (linear sum `196-225`), `228-251` (log-space fallback) | always |
| `eq:tx-one` | `src/transmission_process.cpp:155-167`; per-`m` product over one-allele loci in `src/chain.cpp:1100-1115` | always |
| `eq:tx-founders`, `eq:coverage` | `src/transmission_process.h:24-32`; `src/transmission_process.cpp:423-468` (`compute_coverage`), `508-584` (`founder_linear_factors`), `586-650` (`founder_log_factors`); founders gathered in `src/clone_sharing.cpp:294-302` | `clone_sharing (FALSE)` |
| `eq:tx-full`, `eq:tx-mass`, `eq:tx-normalised` | `src/transmission_process.cpp:652-692` (`founder_log_mass`), `694-715+` (`log_likelihood`); `src/chain.cpp:1125-1134`; table `src/spatial_field.cpp:540-547` (`frequency_table`: the sample's site) | always (founders with `clone_sharing`) |

### Background allele frequencies

| Label | Implemented in | Option (default) |
|---|---|---|
| `eq:p-flat` | `src/chain.cpp:1917-2062` (`update_p_for_population`: logit walk with Jacobian, floor `1992-2007`); no prior term since `calculate_p_prior` returns when `uses_f_model()` (`src/chain.h:2672-2675`: `num_populations > 1 && !site_field`) is false | `population_labels (NULL)` or single-site labels |
| `eq:prior-anc` | `src/chain.cpp:4371-4449` (`update_p_anc`, flat prior, floor `4401-4413`); `src/site_field.cpp:654-` (`site_field_ancestor`) | `sample_ancestral (TRUE)`; with `population_labels`, or with `site_field` |
| `eq:fmodel` | `src/chain.cpp:4354-4365` (`f_model_concentration`), `4451-4462` (`calculate_p_prior`), `src/sampler.cpp:255-266` | `population_labels` given, `site_field (FALSE)`; `ancestral_offset (0)` |
| `eq:prior-drift` | `src/chain.cpp:4493-4511`; floor `src/chain.cpp:49`; `src/sampler.cpp:230-` (`dbeta_truncated`, with its normalising constant) | `max_population_drift (0.99)`; starting `drift_alpha (1)`, `drift_beta (9)` |
| `eq:prior-drift-hyper` | `src/chain.cpp:4513-4523`, `4531-4621` | `hierarchical_drift (TRUE)` |
| `eq:site-table` | `src/site_field.cpp:249-276` (`site_field_table`); `src/site_field.h:8-29` | `site_field (FALSE)` with `site_coordinates` and `population_labels` |
| `eq:site-gp` | `src/site_field.cpp:120-123` (`log_density`), `225-247` (`refresh_site_field`) | `site_field` |
| `eq:site-kernel` | `src/site_field.cpp:75-112` (`build_kernel`, jitter `33`) | `site_field` |
| `eq:site-scale` | `src/site_field.cpp:114-118`; `src/site_field.h:38` | `site_field` |
| `eq:site-hyper` | `src/site_field.cpp:145` (`hyper_log_prior`), `469-647` (`site_field_hyper`: bounds `479-502`); default range `R/options.R:933-936` | `site_field_length_range (NULL)` |

### Shared clones

| Label | Implemented in | Option (default) |
|---|---|---|
| `eq:slots` | `src/clone_sharing.cpp:1-24` (definition), `273-292` (`clone_slot_log_prior`), `423-433`, `800-809` (Ewens); validity `1024-1029` | `clone_sharing (FALSE)`, `max_shared_clones (3)` |
| `eq:prior-clone-hyper` | `src/clone_sharing.cpp:810-829`; default β_η `R/options.R:575-600`, applied `383-387` | `clone_fill_alpha (1)`, `clone_fill_beta (1)`, `clone_concentration_shape (1)`, `clone_concentration_rate (0.01)`, `founder_mismatch_alpha (1)`, `founder_mismatch_beta (NULL → 1e5 here)` |
| `eq:founder-lone` | `src/clone_sharing.cpp:516-520` (`lone_founder_term`), summed in `462-486` | `clone_sharing`; with families only while they are held |

### Related groups

| Label | Implemented in | Option (default) |
|---|---|---|
| `eq:family-partition` | `src/clone_sharing.cpp:842-850` (`family_partition_log_prior`), `852-868`; `src/chain.h:584-587` (`family_concentration_at`) | `clone_families (FALSE)` |
| `eq:prior-xi` | `src/clone_sharing.cpp:883-886` | `family_join_alpha (1)`, `family_join_beta (1)` |
| `eq:origin` | `src/clone_sharing.cpp:835-839` (−log K per origin); `src/clone_families.cpp:1318-1347`, `1349-1416` (`update_clone_origins`) | `free_origin (FALSE)`; needs `population_labels` and `group_parents` 2 or 3 (`R/options.R:497-501`) |
| `eq:prior-level` | `src/chain.h:1350-1379` (`descent_grid_share`, `descent_share_of`, `descent_log_prior`); summed in `src/clone_sharing.cpp:889-899` | `descent_share (NULL → TRUE with group_parents > 0, R/options.R:467-478)`, `descent_share_levels (9)` |
| `eq:prior-partial-rate` | `src/clone_sharing.cpp:941-945`; Gibbs `src/clone_families.cpp:418-439` | `descent_share_alpha (1)`, `descent_share_beta (9)` |
| `eq:outcross-crp` | `src/clone_sharing.cpp:901-939`; `src/chain.h:1380-1408` | `outcross (FALSE)`, `outcross_concentration (9)`; needs `descent_share` (`R/options.R:489-494`) |
| `eq:parents` | `src/family_founder_law.cpp:153-374` (`parents_log_mass`); `src/family_founder_law.h:77-86` | `group_parents (0)` set to 2 |
| `eq:parent-member` | `src/family_founder_law.cpp:226-236` (`log_given_`), `280-295` | `parent_mismatch_rate (0.02)` |
| `eq:parent-partial`, `eq:outsider-prior` | `src/family_founder_law.cpp:297-307`; two origins per clone `src/clone_sharing.cpp:759-766`, `src/clone_families.cpp`, `R/options.R:505-519` | `descent_share`; `outsider_local_alpha (1)`, `outsider_local_beta (1)` |
| `eq:prior-side-member`, `eq:side-norm`, `eq:prior-side-rates`, `eq:side-carry` | `src/clone_sharing.cpp:759-766`, `src/clone_families.cpp`, `src/family_founder_law.cpp` | `parent_sides (TRUE with group_parents = 2)`, `member_side_alpha (1)`, `member_side_beta (19)`, `partial_side_alpha (1)`, `partial_side_beta (1)` |
| `eq:outcross-g`, `eq:outcross-G` | `src/family_founder_law.cpp:83-151` (`outcross_terms`), `308-321` (mean over the side); `src/family_founder_law.h:127-143` | `outcross` |
| `eq:group-locus` | `src/family_founder_law.cpp:153-374`, called through `797-830` (`locus_log_mass`) and `src/clone_families.cpp:119-164` (`family_locus_log_mass`) | `clone_families`, `group_parents = 2` |
| `eq:group-single` | `src/family_founder_law.cpp:167-185`, `370-373` | same |
| `eq:founder-prior` | `src/clone_sharing.cpp:452-514` (`calculate_founder_prior`, `founder_prior_sum`, `family_founder_term`); table of the origin `491` | `clone_sharing` |

### Joint model, marginalisations, sampler

| Label | Implemented in | Option (default) |
|---|---|---|
| `eq:complete-lik` | not computed: the augmented form whose sums `eq:marg-*` derive | — |
| `eq:joint` | likelihood: `src/chain.cpp:4234-4249`, total `3999`; prior: `src/chain.cpp:4001-4026` (`calc_new_prior`), per-sample priors `4277-4327`, `src/clone_sharing.cpp:423-433` | — |
| `eq:marg-T` | `src/transmission_process.cpp:553-581`, `601-649` (sum over present masks) | `clone_sharing` |
| `eq:marg-d` | `src/transmission_process.cpp:196-225`, `667-704` | always |
| `eq:marg-slots` | `src/clone_sharing.cpp:19-23` (comment), `273-292` | `clone_sharing` |
| `eq:marg-parents` | `src/family_founder_law.cpp:186-236` (shown alleles and "other"), `262-331` (tuples) | `group_parents = 2` |
| `eq:marg-outcross` | `src/family_founder_law.cpp:104-149` | `outcross` |
| `eq:marg-m` | `src/chain.cpp:722-808` (`update_eff_coi`), `917-1179` (`eff_coi_log_marginal`, bounds `927-997, 1018-1034`, `r_alpha`/`r_beta` `1140-1144`); ADR-0007 | `allow_relatedness (TRUE)` |
| sampler table, Section 10 | sweep `src/mcmc.cpp:218-388` (`update_founder_phase` at `357`, `src/founder_phase.cpp:31-179` with missing-locus skip `54-57`; `update_group_status` at `378`, `src/group_status.cpp:38-192`); RNG `std::ranlux24` at `src/sampler.h:32`; clone formation `src/parameters.cpp:87-88`, `R/options.R:396-406` | `clone_formation_fraction (NULL → 0.25 without population_labels, 0 with)` |

### Reported quantities

| Label | Implemented in | Option (default) |
|---|---|---|
| `eq:report-ecoi` | `R/summary.R:499-505` (`sample_effective_coi`), `summarize_effective_coi()`; truncated `mean_coi` in `R/mcmc.R:998-1011` | — |
| `eq:shared-descent`, `eq:side-share` | `R/clone_sharing.R:351-429` (`step_shared_descent`, co-carriage `* 1` at `376`); shares, likeness and sides recorded in `src/mcmc.cpp:776-898` | `summarize_shared_clones()` |
| `eq:related` | `R/clone_sharing.R:300-317` (`related_at_step`), `320-335`; population route `264-267`, `530-535` | `min_shared_descent (0.3)` |
| `eq:post-pair` | `R/clone_sharing.R:213-238`, `320-335`, `506-528` | `summarize_shared_clones(merge_chains = TRUE)` |
| `eq:alike`, `eq:group-mixed` | `src/family_founder_law.cpp` (`one_parent_log_mass`, `mixed_log_mass`, `readings`); the chain's h per group `src/chain.h` (`family_likeness`), its step `src/clone_families.cpp` (`update_parent_likeness`) | `group_parents = 2` |
| `eq:prior-likeness` | `src/clone_families.cpp` (`likeness_log_prior`, `draw_likeness`), `src/clone_sharing.cpp` (`family_hyper_log_prior`); recorded per clone in `src/mcmc.cpp` (`clone_likeness_store`) | `parent_likeness_alpha (1)`, `parent_likeness_beta (1)` |
| `eq:kin-rate` | `R/kin_rates.R:98-158`, `292-302` (`pair_bins`); `R/draws.R:19-24` | `summarize_kin_rates(lower_quantile = 0.025, upper_quantile = 0.975, min_shared_descent = 0.3)` |

## Where documents and code differ

The specification follows the code in each case.

1. **COI prior and `max_coi`.** ADR-0007 and `design/specs/related-groups.tex`
   write `m_i ~ ZTPois(λ)`. The code's density is the zero-truncated
   Poisson's restricted to `1..max_coi` without renormalisation
   (`src/sampler.cpp:93-97`, `src/chain.cpp:1142-1166`), so the joint of
   `(λ, m)` carries the restriction and λ's implied prior is the Gamma times
   `∏ P(m_i ≤ max_coi | λ)`. `model.tex` states the code's form
   (`eq:prior-coi`).
2. **Which clones enter the group process.** `related-groups.tex` (17
   October) has only clones with two or more carriers in it; the code puts
   every clone with a carrier in it (`src/chain.h:499`, `clone_joins_families`),
   as ADR-0016 and the glossary say.
3. **Founder mismatch prior.** `related-groups.tex` has `η ~ Beta(1, 49)`;
   with `group_parents > 0` the default is `Beta(1, 1e5)`
   (`R/options.R:586`).
4. **Site field scale.** ADR-0017 step 4's first paragraph scales each
   allele's field by `1 / (p(1 − p))`; the code uses `(1 − a)/a` with `a`
   floored at 0.01 (`src/site_field.cpp:114-118`). The same ADR's later
   paragraph ("The field (built 2026-11-06)") already records the
   correction.
5. **Read-count likelihood is "a distribution".** ADR-0010 and the header
   of `src/count_observation_model.h:32-34` say the two factors are proper
   and their product is a distribution over observations. As coded, with two
   or more reported alleles, it is not (Open point 2).
6. **Assay rate in the dropout table.** The comment at
   `src/count_observation_model.cpp:104-107` says the table "takes the
   commonest case" of the allele count; the code takes the first non-missing
   locus's (Open point 1).
7. **Pair prior under the Ewens partition.** ADR-0017 "Goals and estimands"
   says the prior probability that two samples share a group is `1/(1 + ξ)`
   at any sample size. With `δ(n) = (n − 1)(1 − ξ)/ξ` the code's partition
   gives two given clones one group with probability
   `1/(1 + δ(n)) = ξ / (ξ + (n − 1)(1 − ξ))`, which depends on `n`; what is
   free of `n` is the chance `ξ` that the last-seated clone joins an existing
   group (Open point 4).
8. **Outcross shared descent in the glossary.** The glossary's **Shared
   descent** entry says "a half of a member's pair" for two clones of one
   outcross; the code gives `member_share^2 / 2 = (1 − η_P)^2 / 2`
   (`R/clone_sharing.R:410-413`), which is a member pair's value at parent
   likeness 0. `model.tex` gives the code's value, as ADR-0017 step 8 does.

## Numerical notes

- **Float rounding of `parent_mismatch_rate`.** The sampler stores it as a
  `float` (`src/parameters.h:156`), so a member's recorded share is
  `1 − 0.02f = 0.98000000045`. `parent_likeness()` passes
  `1 − member_share = 0.02` (double) to `group_parent_terms()`, whose exact
  test `shares[i] == 1 − eta` (`src/family_founder_law.cpp:251`) then
  treats members as partial members at share `0.98000000045` with their other
  alleles from the origin's table. The two forms differ by about `1e-9`
  in each factor.
- **Supports.** Every table entry is held at or above `1e-12`
  (`src/chain.cpp:1977-1993`, `4401-4413`; `src/site_field.cpp:29`); the
  drift at or above `1e-6` (`src/chain.cpp:49`); κ_i in `(1e-6, 1e6)`;
  λ in `(1e-5, max_coi)`; the drift hyperparameters' mean in
  `(1e-3, 1 − 1e-3)` and concentration above `1e-3`
  (`src/chain.cpp:4558`, `4586`). These restrict supports; no prior term
  accounts for them.
- **Count-model clamps.** `q^-` at most 0.5, `δ` in `[1e-7, 1 − 1e-7]`, `τ`
  in `[1e-6, 0.5]`, `ρ_il` at least `1e-6`
  (`src/count_observation_model.cpp:67-94`, `117-118`, `169-170`,
  `239-240`).

## Open points (status as of `0c395ab`, 22 November 2026)

1. **Which allele count the count model's assay rate uses in the dropout
   table.** *Resolved 2026-11-20 (`model-review.md` A5):* `src/count_observation_model.cpp`
   now computes one table block per distinct allele count $A_l$ among sample
   $i$'s observed loci (`dropout_offsets`), using per-locus $A_l$ throughout.
2. **The read-count term is not normalised as coded.** *Resolved 2026-11-18
   (`model-review.md` A1/A2):* `src/count_observation_model.cpp` now scores
   reported true alleles with $1 - \delta_{il}(s^\dagger)$ and divides the
   Dirichlet-multinomial by $\prod_{a\in S_{il}}(1 - I_\tau(\alpha_a, \alpha_0 - \alpha_a))$;
   remaining approximations (independent clearing events, empirical floor,
   allele-level shares) are documented as `state` in `model-review.md` (A3/A4).
3. **The evenness scale's update clamps σ_κ.** *Audited 2026-11-22 (`model-review.md` G3):*
   `src/observation_state.cpp:104-108` still clamps `sigma_kappa` to `[1e-3, 10]`
   rather than sampling from a truncated Gamma. Under the default `InvGamma(2, 0.5)`
   prior, boundary mass is `< 1e-6` even at `n = 1` (negligible in practice,
   recorded as a minor numerical-guard defect in `model-review.md`).
4. **The Ewens pair probability.** *Resolved 2026-11-22 (`model-review.md` E1):*
   under $\delta(n) = (n - 1)(1 - \xi)/\xi$, the prior probability two specific
   clones share a group is $\xi / (\xi + (n - 1)(1 - \xi))$, whereas $\xi$ is
   the probability the last-seated clone joins an existing group. Documented
   in `model.tex` and `manuscript/sections/model.tex`.
5. **The clone-slot prior is unnormalised.** *Audited 2026-11-22 (`model-review.md` C2):*
   intentional model definition so $\rho$ and $\gamma$ keep conjugate updates;
   implied tilt by $Z_{\text{valid}}(m, \rho, \gamma)$ stated in `model.tex`
   and `manuscript/sections/model.tex`.
6. **The lone partial member under free origins.** *Resolved 2026-11-19
   (`model-review.md` F1):* replaced by two origins per clone (`o'_c`), so a
   lone clone's law (`eq:group-single`) matches the marginal of a two-clone
   group with its partner summed out.
7. **Recorded tables under the site field.** *Verified 2026-11-22:*
   `src/mcmc.cpp:585-591` records `chain.p[kk][ii]` into `p_store`, which
   `site_field_table` maintains as the derived tables `eq:site-table`; in
   addition, post-hoc `parent_likeness()` was retired once $h_G$ entered the
   sampler state (F5, 2026-11-19).
8. **COI prior truncation and site-field scale (resolved since 18 November).**
   Item 1 of "Where documents and code differ" (`G2`, `dztpois` renormalised
   over `1..max_coi` and truncated `mean_coi`) and item 4 (`D1`, site-field
   scale `F0 / a`) are both fixed in `0c395ab` (`model-review.md` G2, D1).
