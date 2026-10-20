# Architecture decision records

Each ADR records one modelling or sampler decision on `moire-ps` and why.
Open the rows whose code you are touching. A new decision takes the next
number; when it narrows or replaces an older one, update both `status:`
lines and link each file to the other.

| ADR | Decision | Status | Governs |
|---|---|---|---|
| [0001](0001-moire-ps-rewrites-from-master.md) | Rebuild population structure on master 3.7.0 in slices; old branches are read-only reference. | accepted | Branch strategy; `src/prob_any_missing.cpp` and 3.6.0 initialization guards as baseline |
| [0002](0002-ecoi-is-the-identified-quantity.md) | Effective COI is the headline estimate; the COI/relatedness split depends on error and COI priors. | headline accepted; narrowed by 0007, 0011 | `summarize_effective_coi()`; `eps_pos_*` priors in `run_mcmc()` |
| [0003](0003-explicit-labels-metropolized.md) | Carry an explicit label per sample; never marginalize membership out of the likelihood. | accepted; shipped as `label_gibbs_interval` | `Chain::update_z`, `update_z_mh`, `update_z_gibbs`, `decide_label_schedule`, `update_pi`; `relabel_populations()` |
| [0004](0004-f-model-and-overfitted-mixture.md) | Pick the number of populations by overfitting: generous `num_populations`, sparse weights. | mixture accepted; F-model superseded by 0006; amended by 0014, 0016 | `num_populations`, `population_concentration`, `draw_empty_population_from_prior`, `check_populations()` |
| [0005](0005-sparse-weights-and-split-merge.md) | Weight concentration 0.01, plus a split-merge label move with near-conjugate table proposals. | accepted | `update_split_merge`, `propose_split`/`propose_merge`, `sequential_allocation`, `table_proposal_shape`; `split_merge_interval`; logit Jacobian in `update_p` |
| [0006](0006-falush-f-model-sampled-ancestor.md) | Population tables are Dir(θ_k p_anc) with the ancestral table sampled (Falush 2003). | accepted; supersedes 0004's F-model | `calc_f_model_prior`, `update_p_anc`, `update_drift`, `update_drift_hyper`; `ancestral_offset`, `sample_ancestral`, `hierarchical_drift`, `drift_*` |
| [0007](0007-ecoi-is-the-sampler-coordinate.md) | Sample COI and relatedness through effective COI; the default model keeps master's priors. | accepted; amended by 0009, 0012 | `update_eff_coi`, `eff_coi_log_marginal`, `eff_coi_commit`, `update_mean_coi_collapsed` |
| [0008](0008-population-coi-opt-in.md) | A mean COI per population is opt-in; by default populations share one. | accepted | `population_coi`; `update_mean_coi`, `split_mean_coi_shape`/`_scale`; `summarize_population_coi()` |
| [0009](0009-lineage-count-law-and-co-transmission.md) | Within-host models enter only through the per-locus lineage-count law; co-transmission is one opt-in instance. | seam accepted; ω_k exploratory; amended by 0014 (proposed) | `src/lineage_law.*`, `src/transmission_process.*` (`calc_transmission_process`, `eff_coi_locus_factors`); `co_transmission`, `omega_*`, `psi_*`, `fixed_psi`; `update_jb`, `update_omega`, `update_psi`; `summarize_co_transmission()` |
| [0010](0010-read-count-observation-model.md) | With read counts, dropout follows from within-host evenness κ plus an assay rate. | accepted | `src/observation_model.h`, `src/observation_state.*`, `src/count_observation_model.*`; `count_observation`, `detection_reads`, `kappa_*`; `load_long_form_data()` read counts; `summarize_recovered_mass()` |
| [0011](0011-what-a-fit-reports.md) | Report effective COI with the split; no P(polyclonal); `check_fit()` flags unmixed and prior-bound parameters. | accepted; narrows 0002 | `summarize_fit()`, `check_fit()`, `print.moire_fit` (`R/fit_summary.R`) |
| [0012](0012-spatial-frequency-surface-and-ecoi-prior.md) | Coordinates can replace populations: a smooth frequency surface and a spatial prior on effective COI. | proposed | `R/spatial.R`, `src/spatial_field.*` (10 `Chain::` methods), `spatial_ecoi_log_prior*` in `chain.cpp`; `spatial = TRUE`, `coordinates`, `spatial_length_range`, `max_spatial_knots` |
| [0013](0013-moves-keep-their-own-rollback.md) | Moves keep their own save/restore, checked after every move by a state probe; no move transaction. | accepted | `save_*`/`restore_*` in `chain.cpp`; `MCMC::sweep`; `sweep_state_probe()`, `label_kernel_probe()` (`src/chain_probe.cpp`) |
| [0014](0014-shared-clones.md) | Samples can carry shared clones (slots per strain, a founder per clone); populations stop absorbing them. Amends 0004 and 0009. | proposed | `clone_sharing` (not built); `src/transmission_process.*`; `data-raw/between_host_relatedness/`; branch `prototype/clonal-clusters` |
| [0015](0015-clone-families.md) | Shared clones form families of relatives; a clone means near-identical strains (η ~ Beta(1, 49)). Extends 0014. | proposed; superseded in part by 0016 (the star) | `clone_families`, `family_join_*`; `src/clone_families.cpp`, `src/clone_split_merge.cpp` (`update_clone_split_merge`); `data-raw/shared_clone_checks/` |
| [0016](0016-related-groups.md) | A small population and a clone family are one structure: report relatedness whichever holds it, and aim at related groups (a Pólya urn over an explicit group table, populations at low drift). Extends 0015; amends 0004. | accepted for K = 1 (ticket 12); K > 1 open (ticket 14) | `clone_families`, `group_drift_*`; `src/family_founder_law.h` (the urn, group tables); `summarize_shared_clones()` (`post_related`, `groups`); `max_population_drift`; `design/specs/related-groups.tex`; `data-raw/shared_clone_checks/family_vs_population_bf.R`; branch `park/population-family-exchange` |

Shipped but not recorded as an ADR: ECR post-hoc relabelling against a
max-posterior pivot (`relabel_populations()`). Background is in
`../history/moire-ps-build-log.md`, slice 4.
