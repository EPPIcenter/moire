#include "chain.h"
#include "genotyping_data.h"
#include "mcmc.h"
#include "parameters.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

/// Test hook. Scores the joint log density from scratch, recomputing every
/// likelihood and prior term from the chain's state, so the moves' ratios
/// and the running totals can be checked against it. Not part of the
/// sampler.
class ChainProbe
{
   public:
    explicit ChainProbe(Chain &chain) : c(chain) {}

    /// A copy of the chain with every likelihood and prior term recomputed
    /// from its state.
    static Chain rescored(Chain copy)
    {
        copy.index_samples_by_population();
        copy.calculate_co_transmission_hyper_prior();
        copy.calculate_drift_hyper_prior();
        copy.initialize_likelihood();
        return copy;
    }

    /// llik * temp + prior with every term recomputed.
    static double fresh(Chain copy)
    {
        const Chain r = rescored(std::move(copy));
        return r.llik * r.temp + r.prior;
    }

    double fresh_current() const { return fresh(c); }

    double fresh_with_label(int i, int k) const
    {
        Chain copy = c;
        copy.z[i] = k;
        return fresh(std::move(copy));
    }

    /// Samples carrying at least one shared clone.
    int carriers() const
    {
        int res = 0;
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            res += c.carried_count(i) > 0 ? 1 : 0;
        }
        return res;
    }

    /// The running totals the moves maintain, against the fresh joint.
    double drift_from_fresh() const
    {
        return std::abs(c.llik * c.temp + c.prior - fresh_current());
    }

    /// Largest error of the Metropolized label move's log ratio over every
    /// sample and every other label.
    double mh_ratio_error()
    {
        const double base = fresh_current();
        double err = 0.0;
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            // Carriers move only with their clone group.
            if (c.carried_count(i) > 0)
            {
                continue;
            }
            const int k = c.z[i];
            for (int k_new = 0; k_new < c.params.num_populations; ++k_new)
            {
                if (k_new == k)
                {
                    continue;
                }
                // The joint carries log pi[z_i]; the move's ratio does not,
                // pi being its proposal.
                const double exact = fresh_with_label(i, k_new) - base -
                                     (std::log(c.pi[k_new]) - std::log(c.pi[k]));
                err = std::max(err, std::abs(c.label_mh_log_ratio(i, k_new) - exact));
            }
        }
        return err;
    }

    /// Largest error of the Gibbs pass's memberships against each sample's
    /// exact label conditional. Labels are independent given pi and the
    /// tables, so the conditional each sample was drawn from is the one at
    /// the state the pass leaves.
    double gibbs_membership_error()
    {
        set_label_kernel(true);
        c.update_z(1);
        const int num_populations = c.params.num_populations;
        std::vector<double> lw(num_populations);
        double err = 0.0;
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            if (c.carried_count(i) > 0)
            {
                continue;
            }
            for (int k = 0; k < num_populations; ++k)
            {
                lw[k] = fresh_with_label(i, k);
            }
            const double mx = *std::max_element(lw.begin(), lw.end());
            double total = 0.0;
            for (const double v : lw)
            {
                total += std::exp(v - mx);
            }
            for (int k = 0; k < num_populations; ++k)
            {
                const double exact = std::exp(lw[k] - mx) / total;
                err = std::max(err, std::abs(exact - c.membership[i][k]));
            }
        }
        return err;
    }

    /// Whether every clone's carriers share its population.
    bool carriers_share_labels() const
    {
        for (std::size_t i = 0; i < c.carried_clones.size(); ++i)
        {
            for (const int k : c.carried_clones[i])
            {
                if (c.clone_population[k] != c.z[i])
                {
                    return false;
                }
            }
        }
        return true;
    }

    /// log of the joint with clone group g in population k, its founders
    /// summed out by enumerating every allele at each locus. The joint
    /// factorises over loci given the labels, so one locus at a time.
    double fresh_group_marginal(Chain::CloneGroup const &g, int k) const
    {
        Chain copy = c;
        for (const int i : g.samples)
        {
            copy.z[i] = k;
        }
        const double base = fresh(copy);
        double res = base;
        const int num_clones = static_cast<int>(g.clones.size());
        for (int l = 0; l < static_cast<int>(c.genotyping_data.num_loci); ++l)
        {
            const int num_alleles = c.genotyping_data.num_alleles[l];
            int configurations = 1;
            for (int q = 0; q < num_clones; ++q)
            {
                configurations *= num_alleles;
            }
            std::vector<double> vals(configurations);
            for (int t = 0; t < configurations; ++t)
            {
                int rem = t;
                for (int q = 0; q < num_clones; ++q)
                {
                    copy.clone_founders[g.clones[q]][l] = rem % num_alleles;
                    rem /= num_alleles;
                }
                vals[t] = fresh(copy);
            }
            for (int q = 0; q < num_clones; ++q)
            {
                copy.clone_founders[g.clones[q]][l] = c.clone_founders[g.clones[q]][l];
            }
            const double mx = *std::max_element(vals.begin(), vals.end());
            double total = 0.0;
            for (const double v : vals)
            {
                total += std::exp(v - mx);
            }
            res += mx + std::log(total) - base;
        }
        return res;
    }

    /// Largest error of the clone-group move's conditionals over
    /// populations against the joint with the founders summed out, over
    /// the groups small enough to enumerate. Groups are independent given
    /// the weights and tables, so each conditional is the one at the state
    /// the pass leaves.
    double group_membership_error(int &checked)
    {
        constexpr int max_enumerated = 64;
        c.update_clone_groups(1);
        const int num_populations = c.params.num_populations;
        std::vector<double> lw(num_populations);
        double err = 0.0;
        checked = 0;
        for (std::size_t g = 0; g < c.clone_groups_seen_.size(); ++g)
        {
            auto const &group = c.clone_groups_seen_[g];
            const auto &probs = c.clone_group_probs_[g];
            int size = 1;
            for (std::size_t q = 0; q < group.clones.size() and size <= max_enumerated; ++q)
            {
                size *= *std::max_element(c.genotyping_data.num_alleles.begin(),
                                          c.genotyping_data.num_alleles.end());
            }
            if (probs.empty() or size > max_enumerated)
            {
                continue;
            }
            ++checked;
            for (int k = 0; k < num_populations; ++k)
            {
                lw[k] = fresh_group_marginal(group, k);
            }
            const double mx = *std::max_element(lw.begin(), lw.end());
            double total = 0.0;
            for (const double v : lw)
            {
                total += std::exp(v - mx);
            }
            for (int k = 0; k < num_populations; ++k)
            {
                err = std::max(err, std::abs(std::exp(lw[k] - mx) / total - probs[k]));
            }
        }
        return err;
    }

    void run_mh_pass()
    {
        set_label_kernel(false);
        c.update_z(1);
    }

    /// Split-merge attempts, with the running totals checked after each.
    /// Returns the largest discrepancy.
    double split_merge_drift(int attempts)
    {
        double err = 0.0;
        for (int t = 0; t < attempts; ++t)
        {
            c.update_split_merge(t);
            err = std::max(err, drift_from_fresh());
        }
        return err;
    }

    /// Between moves every cached term must equal its fresh rescore (no
    /// stale entry left by a move that forgot to rescore something), and
    /// every saved copy must equal its live one (no rejected move left half
    /// rolled back). resync_totals() only rebuilds the sums, so neither is
    /// caught by the running-total checks above.
    struct StateError
    {
        double fresh = 0.0;  // live terms against a fresh rescore
        double saved = 0.0;  // saved copies against the live ones
        std::string fresh_field;
        std::string saved_field;

        void add_fresh(const char *field, double err)
        {
            if (err > fresh)
            {
                fresh = err;
                fresh_field = field;
            }
        }
        void add_saved(const char *field, double err)
        {
            if (err > saved)
            {
                saved = err;
                saved_field = field;
            }
        }
    };

    StateError state_error() const
    {
        const Chain r = rescored(c);
        StateError e;
        const auto both = [&](const char *field, auto const &live,
                              auto const &saved, auto const &rescore) {
            e.add_fresh(field, diff(live, rescore));
            e.add_saved(field, diff(saved, live));
        };
        both("genotyping_llik", c.genotyping_llik_new, c.genotyping_llik_old, r.genotyping_llik_new);
        both("eps_neg_prior", c.eps_neg_prior_new, c.eps_neg_prior_old, r.eps_neg_prior_new);
        both("eps_pos_prior", c.eps_pos_prior_new, c.eps_pos_prior_old, r.eps_pos_prior_new);
        both("kappa_prior", c.kappa_prior_new, c.kappa_prior_old, r.kappa_prior_new);
        both("coi_prior", c.coi_prior_new, c.coi_prior_old, r.coi_prior_new);
        both("relatedness_prior", c.relatedness_prior_new, c.relatedness_prior_old, r.relatedness_prior_new);
        both("mean_coi_hyper_prior", c.mean_coi_hyper_prior_new, c.mean_coi_hyper_prior_old,
             r.mean_coi_hyper_prior_new);
        both("population_prior", c.population_prior_new, c.population_prior_old, r.population_prior_new);
        if (c.uses_f_model())
        {
            both("drift_prior", c.drift_prior_new, c.drift_prior_old, r.drift_prior_new);
            both("p_prior", c.p_prior_new, c.p_prior_old, r.p_prior_new);
        }
        e.add_fresh("drift_hyper_prior",
                    diff(c.drift_hyper_prior_new, r.drift_hyper_prior_new));
        e.add_fresh("co_transmission_hyper_prior",
                    diff(c.co_transmission_hyper_prior_, r.co_transmission_hyper_prior_));
        if (c.params.clone_sharing)
        {
            both("clone_slot_prior", c.clone_slot_prior_new, c.clone_slot_prior_old,
                 r.clone_slot_prior_new);
            both("founder_prior", c.founder_prior_new, c.founder_prior_old,
                 r.founder_prior_new);
            e.add_fresh("clone_hyper_prior",
                        diff(c.clone_hyper_prior_, r.clone_hyper_prior_));
            e.add_fresh("clone_carriers",
                        mismatch(c.clone_carriers == r.clone_carriers));
            e.add_fresh("clone_population", mismatch(carriers_share_labels()));
            // A filled clone slot is one of the m strains, and a sample
            // holds a clone at most once.
            bool slots_ok = true;
            for (std::size_t i = 0; i < c.carried_clones.size(); ++i)
            {
                auto ids = c.carried_clones[i];
                std::sort(ids.begin(), ids.end());
                slots_ok = slots_ok and
                           static_cast<int>(ids.size()) <=
                               std::min(c.m[i], c.params.max_shared_clones) and
                           std::adjacent_find(ids.begin(), ids.end()) == ids.end();
            }
            e.add_fresh("carried_clones", mismatch(slots_ok));
        }
        // The moves keep each population's members in no particular order.
        auto members = c.samples_by_population_;
        for (auto &m : members)
        {
            std::sort(m.begin(), m.end());
        }
        e.add_fresh("samples_by_population", mismatch(members == r.samples_by_population_));
        e.add_saved("latent_genotypes",
                    mismatch(c.latent_genotypes_old == c.latent_genotypes_new));
        const int num_samples = static_cast<int>(c.z.size());
        for (int i = 0; i < num_samples; ++i)
        {
            const SampleObservation &live = c.obs_.live(i);
            const SampleObservation &saved = c.obs_.saved(i);
            both("obs_cache", live.cache.values, saved.cache.values,
                 r.obs_.live(i).cache.values);
            for (std::size_t l = 0; l < live.terms.size(); ++l)
            {
                e.add_saved("obs_terms", terms_diff(saved.terms[l], live.terms[l]));
                e.add_fresh("obs_terms", terms_diff(live.terms[l], r.obs_.live(i).terms[l]));
            }
        }
        return e;
    }

    Chain &c;

   private:
    static double terms_diff(ObservationErrorTerms const &a,
                             ObservationErrorTerms const &b)
    {
        const bool same_layout = a.by_size == b.by_size and
                                 a.max_size == b.max_size and
                                 a.dm_alleles == b.dm_alleles and
                                 a.dm_norm == b.dm_norm and
                                 a.num_reported == b.num_reported;
        return std::max({mismatch(same_layout),
                         diff(a.log_true_positive, b.log_true_positive),
                         diff(a.log_false_negative, b.log_false_negative),
                         diff(a.log_true_negative, b.log_true_negative),
                         diff(a.log_false_positive, b.log_false_positive)});
    }
    static double mismatch(bool same)
    {
        return same ? 0.0 : std::numeric_limits<double>::infinity();
    }
    static double diff(double a, double b)
    {
        if (a == b)
        {
            return 0.0;  // including matching infinities
        }
        const double d = std::abs(a - b);
        return std::isnan(d) ? std::numeric_limits<double>::infinity() : d;
    }
    template <typename T>
    static double diff(std::vector<T> const &a, std::vector<T> const &b)
    {
        if (a.size() != b.size())
        {
            return std::numeric_limits<double>::infinity();
        }
        double err = 0.0;
        for (std::size_t i = 0; i < a.size(); ++i)
        {
            err = std::max(err, diff(a[i], b[i]));
        }
        return err;
    }

    void set_label_kernel(bool gibbs)
    {
        c.params.label_gibbs_auto = false;
        c.params.label_gibbs_interval = gibbs ? 1 : 1000;
    }
};

/// Runs `sweeps` burn-in sweeps of a single chain built from run_mcmc's
/// argument list, then checks the label kernels against the joint.
// [[Rcpp::export]]
Rcpp::List label_kernel_probe(Rcpp::List args, int sweeps, int split_merge_attempts)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (params.num_populations < 2 or params.spatial)
    {
        Rcpp::stop("the probe needs num_populations > 1 and no spatial field");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    for (int s = 0; s < sweeps; ++s)
    {
        mcmc.burnin(s);
    }
    ChainProbe probe(mcmc.chains[0]);
    const int splits_before = probe.c.split_accept;
    const int merges_before = probe.c.merge_accept;

    const double start_drift = probe.drift_from_fresh();
    const double mh_ratio = probe.mh_ratio_error();
    const double gibbs_membership = probe.gibbs_membership_error();
    const double after_gibbs = probe.drift_from_fresh();
    const int accepts_before = probe.c.label_accept;
    probe.run_mh_pass();
    const double after_mh = probe.drift_from_fresh();
    const int mh_accepts = probe.c.label_accept - accepts_before;
    int groups_checked = 0;
    const int group_moves_before = probe.c.clone_group_moves;
    const double group_membership =
        params.clone_sharing ? probe.group_membership_error(groups_checked) : 0.0;
    const double after_groups = probe.drift_from_fresh();
    const double after_split_merge = probe.split_merge_drift(split_merge_attempts);
    const int carriers = probe.carriers();

    return Rcpp::List::create(
        Rcpp::Named("start_drift") = start_drift,
        Rcpp::Named("mh_ratio") = mh_ratio,
        Rcpp::Named("gibbs_membership") = gibbs_membership,
        Rcpp::Named("after_gibbs") = after_gibbs,
        Rcpp::Named("after_mh") = after_mh,
        Rcpp::Named("mh_accepts") = mh_accepts,
        Rcpp::Named("group_membership") = group_membership,
        Rcpp::Named("after_groups") = after_groups,
        Rcpp::Named("groups_checked") = groups_checked,
        Rcpp::Named("group_moves") = probe.c.clone_group_moves - group_moves_before,
        Rcpp::Named("carriers_share_labels") = probe.carriers_share_labels(),
        Rcpp::Named("after_split_merge") = after_split_merge,
        Rcpp::Named("split_accepts") = probe.c.split_accept - splits_before,
        Rcpp::Named("merge_accepts") = probe.c.merge_accept - merges_before,
        Rcpp::Named("carriers") = carriers);
}

/// Runs `sweeps` burn-in sweeps of a single chain built from run_mcmc's
/// argument list, checking the cached state after every move (see
/// ChainProbe::state_error). One row per move, with its worst errors.
// [[Rcpp::export]]
Rcpp::DataFrame sweep_state_probe(Rcpp::List args, int sweeps)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    ChainProbe probe(mcmc.chains[0]);
    std::vector<std::string> moves;
    std::vector<double> fresh;
    std::vector<double> saved;
    std::vector<double> total;
    std::vector<std::string> fresh_field;
    std::vector<std::string> saved_field;
    const MCMC::MoveHook check = [&](const char *move) {
        const auto e = probe.state_error();
        const double t = probe.drift_from_fresh();
        auto at = std::find(moves.begin(), moves.end(), move);
        if (at == moves.end())
        {
            moves.emplace_back(move);
            fresh.push_back(e.fresh);
            saved.push_back(e.saved);
            total.push_back(t);
            fresh_field.push_back(e.fresh_field);
            saved_field.push_back(e.saved_field);
            return;
        }
        const auto i = at - moves.begin();
        if (e.fresh > fresh[i])
        {
            fresh[i] = e.fresh;
            fresh_field[i] = e.fresh_field;
        }
        if (e.saved > saved[i])
        {
            saved[i] = e.saved;
            saved_field[i] = e.saved_field;
        }
        total[i] = std::max(total[i], t);
    };
    for (int s = 0; s < sweeps; ++s)
    {
        mcmc.sweep(probe.c, s, mcmc.split_merge_due(s), check);
    }
    return Rcpp::DataFrame::create(
        Rcpp::Named("move") = moves, Rcpp::Named("fresh") = fresh,
        Rcpp::Named("saved") = saved, Rcpp::Named("total") = total,
        Rcpp::Named("fresh_field") = fresh_field,
        Rcpp::Named("saved_field") = saved_field,
        Rcpp::Named("stringsAsFactors") = false);
}
