#ifndef PARAMETERS_H_
#define PARAMETERS_H_

#include <cstdint>
#include <Rcpp.h>
#include <vector>

class Parameters
{
   public:
    // MCMC Parameters
    bool verbose;
    bool simple_verbose;
    bool use_message;
    bool allow_relatedness;
    int chain_number;
    int thin;
    int burnin;
    int samples;
    std::vector<float> pt_chains;
    int pt_num_threads;
    // Within-chain worker pool threads (ADR-0027). Default 1 keeps the serial
    // Sampler path bit-identical; > 1 enables unified parallel kernels with
    // deterministic counter-based PRNG streams (DetRng). `parallel_kernels`
    // is a probe toggle forcing the DetRng path at within_chain_threads == 1.
    int within_chain_threads{1};
    bool parallel_kernels{false};
    std::uint32_t seed;
    bool adapt_temp;
    int pre_adapt_steps;
    int temp_adapt_steps;
    int max_initialization_tries;
    float max_runtime;

    bool record_latent_genotypes;
    // Exact EGF marginalization of latent genotypes under the binary
    // observation model (src/egf_marginal.h). Skips update_latent_genotypes
    // and update_samples; incompatible with count_observation.
    bool marginalize_latents;

    // Model Parameters
    // Complexity of Infection
    int max_coi;
    float mean_coi_shape;
    float mean_coi_scale;

    // False Positive Rate
    float max_eps_pos;    // Max allowed value
    float eps_pos_alpha;  // Alpha parameter prior on beta distribution
    float eps_pos_beta;   // Beta parameter prior on beta distribution

    // False Negative Rate
    float max_eps_neg;    // Max allowed value
    float eps_neg_alpha;  // Alpha parameter prior on beta distribution
    float eps_neg_beta;   // Beta parameter prior on beta distribution

    // Read-count observation model (slice 10). Dropout stops being a free
    // per-sample rate and becomes a consequence of how uneven the host is:
    // strain proportions are Dirichlet(kappa_i) and an allele goes
    // unreported when its read fraction falls under the floor the upstream
    // filter applied. Requires read counts in the data.
    bool count_observation;
    // The fraction, and the read count, below which that filter dropped an
    // allele. Taken from the loader's detection_floor. False-positive
    // control, not the assay.
    float floor_fraction;
    float floor_reads;
    // Assay detection in expected reads: a present allele drops when its
    // expected count falls under this, stacked with the pipeline floor.
    float detection_reads;
    // Lognormal hierarchy on kappa_i: log kappa_i ~ N(mu, sigma^2), with a
    // Normal prior on mu and an inverse-gamma on sigma^2, both conjugate.
    float kappa_mu_mean;
    float kappa_mu_sd;
    float kappa_sigma_shape;
    float kappa_sigma_scale;

    // Relatedness
    float r_alpha;
    float r_beta;

    // Co-transmission (ADR-0009). Replaces (m, r) with (J, B): a host takes
    // J ~ ZTPois(mean_coi) inoculations, B ~ Binom(J, omega_k) of which
    // carried co-transmitted siblings, and each of those shows a second
    // lineage at a locus with probability psi. The lineage-count law is then
    // J + Binom(B, psi) rather than 1 + Binom(m - 1, 1 - r), so r_alpha and
    // r_beta go unused.
    bool co_transmission;
    // Beta prior on each population's co-transmission fraction omega_k.
    float omega_alpha;
    float omega_beta;
    // Beta prior on the shared psi. Defaults are centred near 1/3, the
    // value meiotic siblings imply, because psi and omega trade off in the
    // mean lineage count and omega is the quantity being reported.
    float psi_alpha;
    float psi_beta;
    // Hold psi at its prior mean instead of sampling it.
    bool fixed_psi;

    // Opt-in dense-mass NUTS for per-sample read-count observation parameters
    // (false-positive rate, false-negative rate, within-host evenness, and
    // optional template biomass; ADR-0024, ADR-0030). Default false keeps the
    // random-walk kernels bit-identical.
    bool within_host_use_nuts{false};

    // Pre-PCR template biomass dropout and parasite-density anchoring (ADR-0030).
    bool biomass_dropout{false};
    bool include_zero_read_loci{false};
    float locus_failure_rate{0.02f};
    bool has_parasite_density{false};
    std::vector<float> log_parasite_density{};  // NaN where unmeasured
    int num_batches{1};
    std::vector<int> sample_batch{};  // 0-based batch index per sample
    float biomass_calibration_mean{0.0f};
    float biomass_calibration_sd{1.5f};
    float biomass_residual_sd{0.75f};
    float biomass_prior_mean{4.5f};
    float biomass_prior_sd{2.0f};

    // Density-aware hierarchical logit-normal prior on per-sample eps_pos
    // (ADR-0030): logit(eps_pos_i) ~ N(mu_{b(i)} + beta * centered_log_D_i, sigma^2).
    bool eps_pos_density{false};
    std::vector<float> centered_log_density{};
    float eps_pos_hier_mu0{-5.98896f};
    float eps_pos_hier_sd0{1.0f};
    float eps_pos_density_slope_sd{0.5f};
    float eps_pos_hier_sigma_shape{2.0f};
    float eps_pos_hier_sigma_scale{0.5f};

    // Shared clones (ADR-0014). A sample has min(m, max_shared_clones)
    // clone slots; each holds a shared clone with the clone fill rate rho ~
    // Beta(clone_fill_alpha, clone_fill_beta), and filled slots seat at
    // shared clones by a Chinese restaurant process with clone
    // concentration gamma ~ Gamma(clone_concentration_shape,
    // rate clone_concentration_rate). A carrier lacks a founder allele with
    // the founder mismatch rate eta ~ Beta(founder_mismatch_alpha,
    // founder_mismatch_beta).
    bool clone_sharing;
    int max_shared_clones;
    float clone_fill_alpha;
    float clone_fill_beta;
    float clone_concentration_shape;
    float clone_concentration_rate;
    float founder_mismatch_alpha;
    float founder_mismatch_beta;
    // Clone formation: the first clone_formation_steps sweeps of burn-in,
    // clone_formation_fraction of it rounded down, hold clone families, so
    // that shared clones form before families can keep their pieces.
    int clone_formation_steps;
    // Optional starting clones and related groups, one per sample, 0-based,
    // -1 for none; empty when not given. Samples with the same
    // initial_clones label start carrying one clone; a sample with an
    // initial_families label and no clone label starts with a clone of its
    // own; clones whose carriers share an initial_families label start in
    // one family, and every other given clone in a family of its own. Set
    // only with clone_formation_steps = 0, so families start at once.
    std::vector<int> initial_clones;
    std::vector<int> initial_families;
    // Related groups (ADR-0016; clone families, ADR-0015). The n clones with
    // a carrier join families by a Chinese restaurant process with
    // concentration delta = (n - 1)(1 - xi) / xi, so that a clone joins
    // another's family with the family joining rate xi ~
    // Beta(family_join_alpha, family_join_beta). A family's group table at
    // each locus is Dirichlet(theta p) with theta = (1 - F) / F, and its
    // clones' founders are draws from it, where the group drift F, rescaled
    // (F - group_drift_min) / (group_drift_max - group_drift_min), is
    // Beta(group_drift_alpha, group_drift_beta). The floor keeps a group
    // to kin (ADR-0017): clones and full siblings, not local drift.
    bool clone_families;
    float family_join_alpha;
    float family_join_beta;
    float group_drift_alpha;
    float group_drift_beta;
    float group_drift_min;
    float group_drift_max;
    // The founder law of related groups (ADR-0017, kin as a few parents):
    // 0 for the urn above; M = 2 or 3 for a group of M parent genomes drawn
    // from the population's table, each clone taking one parent's allele
    // at each locus, uniformly, replaced at rate parent_mismatch_rate by a
    // fresh draw from the table. With parents, F and its prior are unused.
    int group_parents;
    float parent_mismatch_rate;
    // With the parent law, a descent share for each clone of a related
    // group (ADR-0017, step 6): its chance at a locus of taking a parent's
    // allele rather than a fresh draw from the table. A member's is
    // 1 - parent_mismatch_rate, as every clone's is without this; a partial
    // member's is one of Chain's grid. The share of a group's clones that
    // are partial members has the prior Beta(descent_share_alpha,
    // descent_share_beta).
    bool descent_share;
    float descent_share_alpha;
    float descent_share_beta;
    // The partial members' shares: level j of descent_levels is at
    // j / (descent_levels + 1), 0.1 to 0.9 at the default 9.
    int descent_levels;
    // With descent shares, outcrosses (ADR-0017, step 8): a related group's
    // partial members are partitioned into blocks by a Chinese restaurant
    // process at outcross_concentration, and a block of two or more shares
    // one outsider parent and one side of the group's parents.
    bool outcross;
    float outcross_concentration;
    // With known sites (fixed_labels) and the parent law: each related
    // group, and each clone in no group, has an origin, a site drawn
    // uniformly, whose table its founders are drawn from, whatever sites
    // its carriers are at (ADR-0017, step 4). clone_population holds it.
    bool free_origin;
    // With free origins and descent shares at more than one site, each
    // clone's outsider origin, the site of the alleles it did not take from
    // its group's parents, is its group's origin with chance psi and
    // otherwise uniform over the other sites; psi has the prior
    // Beta(outsider_local_alpha, outsider_local_beta) (parent law, second
    // version, (a)).
    float outsider_local_alpha;
    float outsider_local_beta;
    // With two parents (group_parents 2), each related group's parent
    // likeness h, the chance that its parents are one genome at a locus,
    // has the prior Beta(parent_likeness_alpha, parent_likeness_beta)
    // (parent law, second version, (c)).
    float parent_likeness_alpha;
    float parent_likeness_beta;
    // With two parents and parent_sides, each clone of a related group has
    // a side: * (a parent chosen afresh at each locus) or one parent at
    // every locus (parent law, second version, (b)). A member is at a side
    // with chance member_side_rate, Beta(member_side_alpha,
    // member_side_beta); a partial member alone in its block, or an
    // outcross, with chance partial_side_rate, Beta(partial_side_alpha,
    // partial_side_beta).
    bool parent_sides;
    float member_side_alpha;
    float member_side_beta;
    float partial_side_alpha;
    float partial_side_beta;
    // With known sites: each site's table fixed at site_freqs
    // ([site][locus][allele]) instead of sampled. For validation against
    // the true tables of a simulation.
    bool fixed_site_freqs;
    std::vector<std::vector<std::vector<float>>> site_freqs;
    // With known sites: a Gaussian-process prior across the sites on their
    // tables in place of the F-model (ADR-0017, step 4; site_field.h).
    // site_x, site_y: each site's coordinates in km; the correlation
    // length is log-uniform on [site_field_length_min, _max].
    bool site_field;
    bool site_field_use_nuts;
    std::vector<float> site_x;
    std::vector<float> site_y;
    float site_field_length_min;
    float site_field_length_max;
    // Kin-table moves (ADR-0017, step 4; kin_tables.cpp): with clone
    // sharing, moves that form or dissolve kin in one step, shifting their
    // sites' tables with them under the site field.
    bool kin_table_moves;
    // Their shift's bound: delta ~ U(0, kin_table_shift).
    float kin_table_shift;
    // How many of each sample's likeliest kin by the data the kin moves
    // draw partners and clones from (kin_neighbours.h); 0 draws them
    // uniformly only.
    int kin_neighbours;
    // With clone families, how many related groups the slot move's new
    // clone may join: those whose clones' founders share alleles with the
    // sample's latent genotypes at the most loci (Chain::fill_slot_families);
    // 0 for every group.
    int slot_group_limit;

    // Population structure
    int num_populations;
    // Dirichlet concentration on the mixing weights, length num_populations
    std::vector<float> population_concentration;
    // Optional starting labels, 0-based, length num_samples; empty for random
    std::vector<int> initial_population_labels;
    // The labels are known sites (population_labels): they stay at
    // initial_population_labels and no move changes them, and with no
    // partition to explain the mixing weights and their prior are not
    // parameters. Weights hold each site's share of the samples.
    bool fixed_labels;
    // Beta prior on each population's drift F_k from the ancestral table.
    // Only used when num_populations > 1.
    float drift_alpha;
    float drift_beta;
    // Sample the drift prior's mean and concentration rather than fixing
    // Beta(drift_alpha, drift_beta); the latter then only initialises them.
    bool hierarchical_drift;
    // Upper bound of the drift prior's support, [1e-6, max_population_drift].
    float max_population_drift;
    // One COI mean per population (each with the mean_coi_shape/scale
    // hyperprior) instead of one shared by all samples.
    bool population_coi;
    // F-model concentration is ancestral_offset + theta_k p_anc. 1 keeps the
    // density bounded; 0 is Falush et al.'s form.
    float ancestral_offset;
    // Sample the ancestral table (flat Dirichlet prior) rather than fixing it
    // at the pooled observed allele frequencies.
    bool sample_ancestral;
    // Attempt one split-merge move on the labels every this many sweeps;
    // 0 disables. Only used when num_populations > 1.
    int split_merge_interval;
    // Full Gibbs pass over the labels every this many sweeps; the others use
    // the Metropolized single-sample move (1: always Gibbs).
    int label_gibbs_interval;
    // Choose between the Gibbs pass and the Metropolized move from their
    // estimated label movement per unit cost, during burn-in; overrides
    // label_gibbs_interval.
    bool label_gibbs_auto;

    // Opt-in Helmert-ILR & dense-mass NUTS for allele frequencies and the
    // F-model drift hierarchy (`freq_sampler = "nuts"`).
    bool freq_use_nuts;
    bool freq_nuts_joint_locus;
    bool freq_nuts_noncentered;

    // constructors
    Parameters(const Rcpp::List &args);
    Parameters(){};
};

#endif  // PARAMETERS_H_
