#include "chain.h"
#include "genotyping_data.h"
#include "mcmc.h"
#include "parameters.h"

#include <Rcpp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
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

    /// Chain::mh_reject, which is private, with the sampler reseeded first.
    bool mh_reject(std::uint32_t seed, double log_ratio)
    {
        c.sampler.eng.seed(seed);
        return c.mh_reject(log_ratio);
    }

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

    /// The tempered likelihood (each sample's at its temperature) plus the
    /// prior, with every term recomputed. The likelihood is summed here
    /// term by term, each transmission part at its sample's temperature and
    /// each observation part at it too, or at 1 with transmission
    /// tempering, so that it does not lean on the totals the moves keep.
    static double fresh(Chain copy)
    {
        Chain r = rescored(std::move(copy));
        const bool obs_cold = r.transmission_tempered();
        double llik = 0.0;
        for (int i = 0; i < static_cast<int>(r.genotyping_data.num_samples); ++i)
        {
            const double w = r.sample_temp(i);
            for (int l = 0; l < static_cast<int>(r.genotyping_data.num_loci); ++l)
            {
                if (r.genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                const double tx =
                    r.sample_transmission(i, l, r.frequency_table(i, l));
                const double obs =
                    r.obs_log_likelihood(i, l, r.latent_genotypes_new[l][i]);
                llik += w * tx + (obs_cold ? 1.0 : w) * obs;
            }
        }
        return llik + r.prior;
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
        return std::abs(c.accepted_tempered_llik() + c.prior - fresh_current());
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

    /// Whether every clone family's clones share one population.
    bool families_share_population() const
    {
        std::vector<int> population(c.family_clones.size(), -1);
        for (std::size_t k = 0; k < c.clone_family.size(); ++k)
        {
            if (c.clone_family[k] < 0)
            {
                continue;
            }
            int &pop = population[c.clone_family[k]];
            if (pop >= 0 and pop != c.clone_population[k])
            {
                return false;
            }
            pop = c.clone_population[k];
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

    /// log of the joint with clone group g in population k, its founders
    /// as they are and the group tables summed out.
    double fresh_group_given_founders(Chain::CloneGroup const &g, int k) const
    {
        Chain copy = c;
        copy.urn_law.held = false;
        for (const int i : g.samples)
        {
            copy.z[i] = k;
        }
        return fresh(std::move(copy));
    }

    /// Largest error of the clone-group move's conditionals over
    /// populations against the joint with the founders summed out, over
    /// the groups small enough to enumerate. Groups are independent given
    /// the weights and tables, so each conditional is the one at the state
    /// the pass leaves. With families the move's conditional is the
    /// population's given the founders it leaves, with the group tables
    /// summed out, and every group is checked.
    double group_membership_error(int &checked)
    {
        constexpr int max_enumerated = 64;
        const bool families = c.params.clone_families;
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
            if (probs.empty() or (!families and size > max_enumerated))
            {
                continue;
            }
            ++checked;
            for (int k = 0; k < num_populations; ++k)
            {
                lw[k] = families ? fresh_group_given_founders(group, k)
                                 : fresh_group_marginal(group, k);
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
        both("genotyping_tx", c.genotyping_tx_new, c.genotyping_tx_old, r.genotyping_tx_new);
        both("genotyping_tx_part", c.genotyping_tx_part_new, c.genotyping_tx_part_old,
             r.genotyping_tx_part_new);
        both("genotyping_obs_part", c.genotyping_obs_part_new, c.genotyping_obs_part_old,
             r.genotyping_obs_part_new);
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
            e.add_fresh("clone_population",
                        mismatch(c.params.free_origin ? families_share_population()
                                                      : carriers_share_labels()));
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
        if (c.params.clone_families)
        {
            // Every clone in the family process is in a family and no other
            // clone is, or no clone at all while families are held, and the
            // family counts are the recount.
            bool families_ok = c.clone_family.size() == c.clone_carriers.size();
            for (std::size_t k = 0; families_ok and k < c.clone_family.size(); ++k)
            {
                const bool in_one = c.families_active() and
                                    c.clone_joins_families(static_cast<int>(k));
                families_ok = in_one
                                  ? c.clone_family[k] >= 0 and
                                        c.clone_family[k] <
                                            static_cast<int>(c.family_clones.size())
                                  : c.clone_family[k] == -1;
            }
            e.add_fresh("clone_family", mismatch(families_ok));
            e.add_fresh("family_population",
                        mismatch(families_ok and families_share_population()));
            e.add_fresh("family_clones",
                        mismatch(families_ok and c.family_clones == r.family_clones));
            // The group tables live only inside the group-label move.
            e.add_fresh("group_tables", mismatch(!c.urn_law.held));
            if (c.outcross_active())
            {
                e.add_fresh("clone_outcross", mismatch(families_ok and outcross_ok()));
            }
            e.add_fresh("clone_outsider", mismatch(outsiders_ok()));
            e.add_fresh("family_likeness", mismatch(likeness_ok()));
            e.add_fresh("clone_side", mismatch(sides_ok()));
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

    /// The exact posterior over the clone state, defined below.
    class CloneStateEnumeration;
    /// The exact joint of COI, latent genotypes and the clone state,
    /// defined below.
    class CoiStateEnumeration;
    /// The exact target over the discrete state the population-group
    /// exchange moves, defined below.
    class ExchangeEnumeration;

    /// The population-group exchange against its own reverse. One trial
    /// forces an absorb (or a release) to be accepted, then forces the move
    /// that undoes it, proposing the first state's tables, drift, weights
    /// and population parameters, to be accepted too. When every proposal
    /// density is scored the same way in both directions the two log
    /// ratios sum to zero and the first state comes back.
    struct ExchangeCheck
    {
        int pairs = 0;
        double ratio_sum = 0.0;  // |log ratio there + log ratio back|
        double state = 0.0;      // the target's change over the round trip
        double fresh = 0.0;      // cached terms against a fresh rescore
    };
    ExchangeCheck exchange_round_trip(bool absorb_first)
    {
        ExchangeCheck res;
        const auto z0 = c.z;
        const auto p0 = c.p;
        const auto drift0 = c.drift;
        const auto pi0 = c.pi;
        const double target0 = c.accepted_tempered_llik() + c.prior;
        std::vector<std::vector<float>> params0(c.params.num_populations);
        for (int k = 0; k < c.params.num_populations; ++k)
        {
            for (const auto *param : c.population_parameters_)
            {
                params0[k].push_back(param->value(c, k));
            }
        }
        c.force_accept_ = true;
        c.exchange_force_ = nullptr;
        if (absorb_first)
        {
            c.propose_absorb();
        }
        else
        {
            c.propose_release();
        }
        if (!c.last_exchange_evaluated_)
        {
            c.force_accept_ = false;
            return res;
        }
        const double there = c.last_split_merge_log_ratio_;
        res.fresh = drift_from_fresh();
        Chain::ExchangeForce force;
        int moved_pop = -1;
        if (absorb_first)
        {
            moved_pop = c.last_exchange_from_;
            force.from = c.last_exchange_family_;
            force.to = moved_pop;
        }
        else
        {
            moved_pop = c.last_exchange_to_;
            force.from = moved_pop;
            force.to = c.last_exchange_from_;
            force.clone_of = c.last_release_clone_of_;
            force.founders = c.last_release_founders_;
        }
        force.p_moved = p0[moved_pop];
        force.drift = drift0[moved_pop];
        force.pi = pi0;
        force.params = params0[moved_pop];
        c.exchange_force_ = &force;
        if (absorb_first)
        {
            c.propose_release();
        }
        else
        {
            c.propose_absorb();
        }
        c.exchange_force_ = nullptr;
        c.force_accept_ = false;
        res.pairs = 1;
        if (!c.last_exchange_evaluated_)
        {
            res.state = std::numeric_limits<double>::infinity();
            return res;
        }
        res.ratio_sum = std::abs(there + c.last_split_merge_log_ratio_);
        res.fresh = std::max(res.fresh, drift_from_fresh());
        res.state = std::abs(c.accepted_tempered_llik() + c.prior - target0);
        if (c.z != z0 or c.p != p0)
        {
            res.state = std::numeric_limits<double>::infinity();
        }
        return res;
    }

    /// Fix the clone moves' scenario: each sample's COI, label and latent
    /// genotypes ([sample][locus], 0-based), and rho, gamma, eta, and with
    /// families the group drift F and xi.
    void set_clone_scenario(Rcpp::IntegerVector coi, Rcpp::IntegerVector z,
                            Rcpp::List latent, double rho, double gamma,
                            double eta, double drift, double xi)
    {
        c.urn_law.drift = static_cast<float>(drift);
        c.family_joining_rate = static_cast<float>(xi);
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            c.m[i] = coi[i];
            c.z[i] = z[i];
            Rcpp::List by_locus = latent[i];
            for (int l = 0; l < num_loci; ++l)
            {
                Rcpp::IntegerVector alleles = by_locus[l];
                c.latent_genotypes_new[l][i].assign(alleles.begin(), alleles.end());
                c.latent_genotypes_old[l][i] = c.latent_genotypes_new[l][i];
            }
        }
        c.index_samples_by_population();
        c.clone_fill_rate = static_cast<float>(rho);
        c.clone_concentration = static_cast<float>(gamma);
        c.founder_mismatch_rate = static_cast<float>(eta);
    }

    void run_clone_moves(bool slots, bool families, bool split_merge,
                         bool founders, int iteration, bool kin = false,
                         bool outcross = false, bool outsiders = false,
                         bool likeness = false, bool sides = false,
                         bool status = false, bool phase = false)
    {
        if (kin)
        {
            c.update_kin_tables(iteration);
        }
        if (slots)
        {
            c.update_clone_slots(iteration);
        }
        if (families)
        {
            c.update_clone_families(iteration);
            c.update_clone_origins(iteration);
        }
        if (outcross)
        {
            c.update_outcross_exchange(iteration);
        }
        if (split_merge)
        {
            c.update_clone_split_merge(iteration);
        }
        if (outsiders)
        {
            c.update_clone_outsiders(iteration);
        }
        if (likeness)
        {
            c.update_parent_likeness(iteration);
        }
        if (sides)
        {
            c.update_clone_sides(iteration);
        }
        if (status)
        {
            c.update_group_status(iteration);
        }
        if (founders)
        {
            c.update_founders(iteration);
        }
        if (phase)
        {
            c.update_founder_phase(iteration);
        }
    }

    float sample_unif() { return c.sampler.sample_unif(); }

    /// With two parents, every parent likeness one of `points`, of prior
    /// masses `prior` (normalised), in place of its Beta prior, so that the
    /// exact probes can enumerate it: one point holds every h there.
    static void set_likeness_points(Chain &c, Rcpp::NumericVector points,
                                    Rcpp::NumericVector prior)
    {
        if (!c.likeness_active())
        {
            return;
        }
        if (points.size() != prior.size() or points.size() == 0)
        {
            Rcpp::stop("`likeness` and `likeness_prior` must be of one positive length");
        }
        double total = 0.0;
        for (const double m : prior)
        {
            total += m;
        }
        c.likeness_points_.assign(points.begin(), points.end());
        c.likeness_point_log_prior_.clear();
        for (const double m : prior)
        {
            c.likeness_point_log_prior_.push_back(std::log(m / total));
        }
    }

    /// Whether the outsider origins hold their invariants
    /// (Chain::clone_outsider): with two origins one per clone id, a site,
    /// shared by the clones of each outcross; none otherwise.
    bool outsiders_ok() const
    {
        if (!c.two_origins())
        {
            return c.clone_outsider.empty();
        }
        const int num_clones = static_cast<int>(c.clone_carriers.size());
        if (static_cast<int>(c.clone_outsider.size()) != num_clones)
        {
            return false;
        }
        const int sites = static_cast<int>(c.p.size());
        for (int k = 0; k < num_clones; ++k)
        {
            if (c.clone_carriers[k] == 0)
            {
                continue;
            }
            if (c.clone_outsider[k] < 0 or c.clone_outsider[k] >= sites)
            {
                return false;
            }
            const int s = c.outcross_active() ? c.clone_outcross[k] : 0;
            for (int d = 0; s > 0 and d < num_clones; ++d)
            {
                if (c.clone_outcross[d] == s and c.clone_outsider[d] != c.clone_outsider[k])
                {
                    return false;
                }
            }
        }
        return true;
    }

    /// Whether the sides hold their invariants (Chain::clone_side): with
    /// sides one per clone id, each 0, 1 or 2, shared by the clones of each
    /// outcross, and no two members of a family at one side; none
    /// otherwise.
    bool sides_ok() const
    {
        if (!c.sides_active())
        {
            return c.clone_side.empty();
        }
        const int num_clones = static_cast<int>(c.clone_carriers.size());
        if (static_cast<int>(c.clone_side.size()) != num_clones)
        {
            return false;
        }
        std::map<std::pair<int, int>, int> held;
        for (int k = 0; k < num_clones; ++k)
        {
            const int side = c.clone_side[k];
            if (side < 0 or side > 2)
            {
                return false;
            }
            if (c.clone_carriers[k] == 0 or !c.in_family(k))
            {
                continue;
            }
            if (c.side_member(k) and side != 0 and ++held[{c.clone_family[k], side}] > 1)
            {
                return false;
            }
            const int s = c.outcross_active() ? c.clone_outcross[k] : 0;
            for (int d = 0; s > 0 and d < num_clones; ++d)
            {
                if (c.clone_outcross[d] == s and c.clone_side[d] != side)
                {
                    return false;
                }
            }
        }
        return true;
    }

    /// Whether the parent likenesses hold their invariants
    /// (Chain::family_likeness): with two parents one per family id, each
    /// family with a clone's inside (0, 1), or one of the probes' points.
    bool likeness_ok() const
    {
        if (!c.likeness_active())
        {
            return true;
        }
        if (c.family_likeness.size() != c.family_clones.size())
        {
            return false;
        }
        for (std::size_t g = 0; g < c.family_clones.size(); ++g)
        {
            const double h = c.family_likeness[g];
            if (c.family_clones[g] > 0 and
                !(h > 0.0 and h < 1.0 and std::isfinite(c.likeness_log_prior(h))))
            {
                return false;
            }
        }
        return true;
    }

    /// Whether the outcrosses hold their invariants (Chain::clone_outcross):
    /// a positive id held by two or more clones, all partial members of
    /// one family, and 0 for every other clone.
    bool outcross_ok() const
    {
        const int num_clones = static_cast<int>(c.clone_family.size());
        if (static_cast<int>(c.clone_outcross.size()) != num_clones)
        {
            return false;
        }
        for (int k = 0; k < num_clones; ++k)
        {
            const int s = c.clone_outcross[k];
            if (s < 0)
            {
                return false;
            }
            if (s == 0)
            {
                continue;
            }
            if (!c.in_family(k) or c.clone_descent[k] == 0)
            {
                return false;
            }
            int held = 0;
            for (int d = 0; d < num_clones; ++d)
            {
                if (c.clone_outcross[d] == s)
                {
                    ++held;
                    if (!c.in_family(d) or c.clone_family[d] != c.clone_family[k])
                    {
                        return false;
                    }
                }
            }
            if (held < 2)
            {
                return false;
            }
        }
        return true;
    }
    /// Outcrosses (blocks of two or more) at the current state.
    int outcrosses() const
    {
        std::vector<int> ids;
        for (const int s : c.clone_outcross)
        {
            if (s > 0 and std::find(ids.begin(), ids.end(), s) == ids.end())
            {
                ids.push_back(s);
            }
        }
        return static_cast<int>(ids.size());
    }
    /// Clones in an outcross at the current state.
    int outcross_clones() const
    {
        int res = 0;
        for (const int s : c.clone_outcross)
        {
            res += s > 0;
        }
        return res;
    }

    /// Shared clones, and clones in a family, at the current state.
    int shared_clones() const
    {
        int res = 0;
        for (std::size_t k = 0; k < c.clone_carriers.size(); ++k)
        {
            res += c.clone_is_shared(static_cast<int>(k));
        }
        return res;
    }
    int clones_in_families() const
    {
        int res = 0;
        for (std::size_t k = 0; k < c.clone_family.size(); ++k)
        {
            res += c.in_family(static_cast<int>(k));
        }
        return res;
    }

    /// Fresh data given the latent genotypes, from the presence/absence
    /// observation model, at every observed locus of every sample, and
    /// every term rescored: the data half of a successive-conditional
    /// (Geweke 2004) step.
    void redraw_observations()
    {
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        const int num_samples = static_cast<int>(c.genotyping_data.num_samples);
        std::vector<char> present;
        for (int l = 0; l < num_loci; ++l)
        {
            const int num_alleles = c.genotyping_data.num_alleles[l];
            for (int i = 0; i < num_samples; ++i)
            {
                if (c.genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                // The per-allele rates as the binary observation model
                // scales them.
                const double fn = c.eps_neg[i] * c.params.max_eps_neg / num_alleles;
                const double fp = c.eps_pos[i] * c.params.max_eps_pos / num_alleles;
                present.assign(num_alleles, 0);
                for (const int a : c.latent_genotypes_new[l][i])
                {
                    present[a] = 1;
                }
                auto &called = GenotypingData::observed_alleles[l][i];
                for (int a = 0; a < num_alleles; ++a)
                {
                    const double u = c.sampler.sample_unif();
                    called[a] = present[a] ? u >= fn : u < fp;
                }
            }
        }
        // The kin moves' partner lists come from the data.
        c.build_kin_neighbours();
        c.initialize_likelihood();
    }

    /// The observed barcodes, [locus][sample] of 0/1 per allele, as
    /// run_mcmc's `data` takes them.
    static Rcpp::List observations()
    {
        const auto &obs = GenotypingData::observed_alleles;
        Rcpp::List loci(obs.size());
        for (std::size_t l = 0; l < obs.size(); ++l)
        {
            Rcpp::List samples(obs[l].size());
            for (std::size_t i = 0; i < obs[l].size(); ++i)
            {
                samples[i] = Rcpp::IntegerVector(obs[l][i].begin(), obs[l][i].end());
            }
            loci[l] = samples;
        }
        return loci;
    }

    /// Put a clone state in the chain (each clone's carriers and founders,
    /// and with families each clone's family, -1 for none) and rescore
    /// every term; see CloneStateEnumeration::set_chain_state for the ids.
    static void put_clone_state(Chain &c,
                                std::vector<std::vector<int>> const &carriers,
                                std::vector<std::vector<int>> const &founders,
                                std::vector<int> const &family, bool shuffle_ids,
                                std::vector<int> const &origin = {},
                                std::vector<int> const &descent = {},
                                std::vector<int> const &outcross = {},
                                std::vector<int> const &outsider = {},
                                std::vector<int> const &likeness = {},
                                std::vector<double> const &likeness_values = {},
                                std::vector<int> const &side = {})
    {
        const int num_clones = static_cast<int>(carriers.size());
        std::vector<int> id(num_clones);
        std::iota(id.begin(), id.end(), 0);
        if (shuffle_ids)
        {
            c.sampler.shuffle_vec(id);
        }
        c.carried_clones.assign(c.z.size(), {});
        c.clone_founders.assign(num_clones, {});
        // With free origins a clone's population is its origin, state that
        // initialize_likelihood keeps.
        c.clone_population.assign(num_clones, 0);
        // Every clone a member unless `descent` gives its level, and in no
        // outcross unless `outcross` gives its id (positive ids as
        // arbitrary as clone ids).
        c.clone_descent.assign(c.descent_active() ? num_clones : 0, 0);
        c.clone_outcross.assign(c.outcross_active() ? num_clones : 0, 0);
        c.clone_outsider.assign(c.two_origins() ? num_clones : 0, 0);
        // With shuffled ids, each outcross under a random id of 1 to twice
        // their number, so that ids leave gaps.
        std::map<int, int> outcross_id;
        for (const int s : outcross)
        {
            if (s > 0)
            {
                outcross_id.emplace(s, s);
            }
        }
        if (shuffle_ids and !outcross_id.empty())
        {
            std::vector<int> labels(2 * outcross_id.size());
            std::iota(labels.begin(), labels.end(), 1);
            c.sampler.shuffle_vec(labels);
            std::size_t next = 0;
            for (auto &kv : outcross_id)
            {
                kv.second = labels[next++];
            }
        }
        for (int b = 0; b < num_clones; ++b)
        {
            c.clone_founders[id[b]] = founders[b];
            if (c.descent_active() and !descent.empty())
            {
                c.clone_descent[id[b]] = descent[b];
            }
            if (c.outcross_active() and !outcross.empty())
            {
                c.clone_outcross[id[b]] = outcross[b] > 0 ? outcross_id.at(outcross[b]) : 0;
            }
            if (!origin.empty())
            {
                c.clone_population[id[b]] = origin[b];
            }
            // With two origins each clone's outsider origin: at its origin
            // unless `outsider` gives it, and from its prior where
            // `outsider` gives -1 (CloneStateEnumeration, which sums out
            // the outsider origins the law does not read).
            if (c.two_origins())
            {
                c.clone_outsider[id[b]] =
                    outsider.empty() ? c.clone_population[id[b]] : outsider[b];
                if (c.clone_outsider[id[b]] < 0)
                {
                    c.draw_outsider(id[b]);
                }
            }
            for (const int i : carriers[b])
            {
                c.carried_clones[i].push_back(id[b]);
            }
        }
        if (c.params.clone_families)
        {
            // Family ids are as arbitrary as clone ids.
            const int num_families =
                family.empty()
                    ? 0
                    : *std::max_element(family.begin(), family.end()) + 1;
            std::vector<int> family_id(num_families);
            std::iota(family_id.begin(), family_id.end(), 0);
            if (shuffle_ids)
            {
                c.sampler.shuffle_vec(family_id);
            }
            // With families held a state has none.
            c.clone_family.assign(num_clones, -1);
            c.family_clones.assign(num_families, 0);
            for (int b = 0; b < num_clones and !family.empty(); ++b)
            {
                c.clone_family[id[b]] =
                    family[b] < 0 ? -1 : family_id[family[b]];
            }
            // With two parents each family's parent likeness: the point
            // `likeness` gives a clone of it (CloneStateEnumeration), or
            // the value `likeness_values` gives the family (a prior
            // simulator's draw), else from its prior.
            if (c.likeness_active())
            {
                c.family_likeness.assign(num_families, c.likeness_prior_mean());
                std::vector<char> set(num_families, 0);
                for (int b = 0; b < num_clones and !family.empty(); ++b)
                {
                    const int f = family[b];
                    if (f < 0 or set[f])
                    {
                        continue;
                    }
                    if (!likeness.empty() and likeness[b] >= 0)
                    {
                        c.family_likeness[family_id[f]] = c.likeness_points_[likeness[b]];
                    }
                    else if (!likeness_values.empty())
                    {
                        c.family_likeness[family_id[f]] = likeness_values[f];
                    }
                    else
                    {
                        c.draw_likeness(family_id[f]);
                    }
                    set[f] = 1;
                }
            }
            // With sides each clone's side: as `side` gives it, else for a
            // family of one from its prior (CloneStateEnumeration sums it
            // out, the law not reading it) and otherwise *.
            if (c.sides_active())
            {
                c.clone_side.assign(num_clones, 0);
                std::vector<int> size(num_families, 0);
                for (int b = 0; b < num_clones and !family.empty(); ++b)
                {
                    size[family[b]] += family[b] >= 0;
                }
                for (int b = 0; b < num_clones; ++b)
                {
                    if (!side.empty() and side[b] >= 0)
                    {
                        c.clone_side[id[b]] = side[b];
                    }
                    else if (!family.empty() and family[b] >= 0 and size[family[b]] == 1)
                    {
                        c.draw_lone_side(id[b]);
                    }
                }
            }
        }
        if (shuffle_ids)
        {
            for (auto &held : c.carried_clones)
            {
                c.sampler.shuffle_vec(held);
            }
        }
        c.initialize_likelihood();
    }

    /// Put a draw of a prior simulator's state in the chain, rescored (see
    /// geweke_probe for `start`'s fields).
    void put_start_state(Rcpp::List start)
    {
        const int num_samples = static_cast<int>(c.z.size());
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        Rcpp::IntegerVector coi = start["coi"];
        Rcpp::List latent = start["latent"];
        Rcpp::List carried = start["carried"];
        Rcpp::IntegerMatrix founders = start["founders"];
        Rcpp::IntegerVector family = start["family"];
        Rcpp::List freqs = start["freqs"];
        Rcpp::NumericVector eps_neg = start["eps_neg"];
        Rcpp::NumericVector eps_pos = start["eps_pos"];
        for (int i = 0; i < num_samples; ++i)
        {
            c.m[i] = coi[i];
            // Relatedness, with the related-strains model.
            if (c.params.allow_relatedness and start.containsElementNamed("r"))
            {
                c.r[i] = static_cast<float>(Rcpp::NumericVector(start["r"])[i]);
            }
            c.eps_neg[i] = static_cast<float>(eps_neg[i]);
            c.eps_pos[i] = static_cast<float>(eps_pos[i]);
            Rcpp::List by_locus = latent[i];
            for (int l = 0; l < num_loci; ++l)
            {
                Rcpp::IntegerVector alleles = by_locus[l];
                c.latent_genotypes_new[l][i].assign(alleles.begin(), alleles.end());
                c.latent_genotypes_old[l][i] = c.latent_genotypes_new[l][i];
            }
        }
        if (c.params.num_populations == 1)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                Rcpp::NumericVector table = freqs[l];
                c.p[0][l].assign(table.begin(), table.end());
            }
        }
        else
        {
            // Labels, weights, drifts, the ancestral table and each
            // population's tables.
            Rcpp::IntegerVector z = start["z"];
            Rcpp::NumericVector pi = start["pi"];
            Rcpp::NumericVector drift = start["drift"];
            Rcpp::List p_anc = start["p_anc"];
            Rcpp::List tables = start["tables"];
            c.z.assign(z.begin(), z.end());
            c.pi.assign(pi.begin(), pi.end());
            for (int k = 0; k < c.params.num_populations; ++k)
            {
                c.drift[k] = static_cast<float>(drift[k]);
                Rcpp::List by_locus = tables[k];
                for (int l = 0; l < num_loci; ++l)
                {
                    Rcpp::NumericVector table = by_locus[l];
                    c.p[k][l].assign(table.begin(), table.end());
                }
            }
            for (int l = 0; l < num_loci; ++l)
            {
                Rcpp::NumericVector table = p_anc[l];
                c.p_anc[l].assign(table.begin(), table.end());
            }
            c.index_samples_by_population();
        }
        c.mean_coi.assign(c.mean_coi.size(), static_cast<float>(Rcpp::as<double>(start["coi_rate"])));
        c.clone_fill_rate = static_cast<float>(Rcpp::as<double>(start["rho"]));
        c.clone_concentration = static_cast<float>(Rcpp::as<double>(start["gamma"]));
        c.founder_mismatch_rate = static_cast<float>(Rcpp::as<double>(start["eta"]));
        if (c.params.clone_families)
        {
            c.urn_law.drift = static_cast<float>(Rcpp::as<double>(start["group_drift"]));
            c.family_joining_rate = static_cast<float>(Rcpp::as<double>(start["xi"]));
        }
        std::vector<int> descent;
        if (c.descent_active() and start.containsElementNamed("descent"))
        {
            Rcpp::IntegerVector levels = start["descent"];
            descent.assign(levels.begin(), levels.end());
            c.partial_member_rate =
                static_cast<float>(Rcpp::as<double>(start["partial_member_rate"]));
        }
        std::vector<int> outcross;
        if (c.outcross_active() and start.containsElementNamed("outcross"))
        {
            Rcpp::IntegerVector ids = start["outcross"];
            outcross.assign(ids.begin(), ids.end());
        }
        const int num_clones = founders.ncol();
        std::vector<std::vector<int>> carriers(num_clones);
        for (int i = 0; i < num_samples; ++i)
        {
            for (const int k : Rcpp::IntegerVector(carried[i]))
            {
                carriers[k].push_back(i);
            }
        }
        std::vector<std::vector<int>> clone_founders(num_clones,
                                                     std::vector<int>(num_loci));
        for (int k = 0; k < num_clones; ++k)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                clone_founders[k][l] = founders(l, k);
            }
        }
        std::vector<int> clone_family(family.begin(), family.end());
        // With two parents, each family's parent likeness (0-based family).
        std::vector<double> likeness;
        if (c.likeness_active() and start.containsElementNamed("likeness"))
        {
            Rcpp::NumericVector given = start["likeness"];
            likeness.assign(given.begin(), given.end());
        }
        // With sides, each clone's side and the two rates.
        std::vector<int> side;
        if (c.sides_active() and start.containsElementNamed("side"))
        {
            Rcpp::IntegerVector given = start["side"];
            side.assign(given.begin(), given.end());
            c.member_side_rate =
                static_cast<float>(Rcpp::as<double>(start["member_side_rate"]));
            c.partial_side_rate =
                static_cast<float>(Rcpp::as<double>(start["partial_side_rate"]));
        }
        put_clone_state(c, carriers, clone_founders, clone_family, true, {}, descent,
                        outcross, {}, {}, likeness, side);
    }

    /// Label-free summaries of the state, as geweke_probe records them.
    static std::vector<std::string> summary_names()
    {
        return {"clone_fill_rate", "clone_concentration", "founder_mismatch_rate",
                "group_drift", "family_joining_rate", "coi_rate",
                "mean_coi", "filled_slots", "clones", "shared_clones",
                "families_2plus", "clones_in_families_2plus",
                "once_in_families_2plus", "founders_at_allele_1",
                "near_duplicates", "occupied_populations", "largest_population",
                "partial_member_rate", "partial_members", "partial_share_sum",
                "partial_in_families_2plus", "outcrosses", "outcross_clones",
                "mean_relatedness", "relatedness_carriers", "coi_carriers",
                "outsider_local_rate", "outsider_local_clones",
                "likeness_sum_2plus", "likeness_square_sum_2plus",
                "member_side_rate", "partial_side_rate", "members_sided_2plus",
                "members_sided_expected", "members_both_sides_2plus",
                "members_both_sides_expected", "partial_sided_2plus",
                "partial_sided_expected"};
    }
    std::vector<double> summaries() const
    {
        const bool families = c.params.clone_families;
        int clones = 0;
        int filled = 0;
        int at_first = 0;
        for (std::size_t k = 0; k < c.clone_carriers.size(); ++k)
        {
            if (c.clone_carriers[k] > 0)
            {
                ++clones;
                filled += c.clone_carriers[k];
                at_first += static_cast<int>(
                    std::count(c.clone_founders[k].begin(), c.clone_founders[k].end(), 0));
            }
        }
        int families_2plus = 0;
        int in_families_2plus = 0;
        // With two parents, the parent likeness summed, and squared, over
        // the families of two or more clones: under the prior each is a
        // draw of its Beta whatever the families, so the sums' means are
        // the families' count times its moments.
        double likeness_sum = 0.0;
        double likeness_square_sum = 0.0;
        for (std::size_t g = 0; g < c.family_clones.size(); ++g)
        {
            const int n_g = c.family_clones[g];
            if (n_g >= 2)
            {
                ++families_2plus;
                in_families_2plus += n_g;
                if (c.likeness_active())
                {
                    likeness_sum += c.family_likeness[g];
                    likeness_square_sum += c.family_likeness[g] * c.family_likeness[g];
                }
            }
        }
        // Clones carried once in families of two or more, as
        // co_family_exact.R counts them.
        int once_in_families_2plus = 0;
        for (std::size_t k = 0; families and k < c.clone_family.size(); ++k)
        {
            once_in_families_2plus +=
                c.clone_carriers[k] == 1 and c.in_family(static_cast<int>(k)) and
                c.family_clones[c.clone_family[k]] >= 2;
        }
        // Pairs of shared clones of one family whose founders differ at
        // one locus or none: the pieces of one clone a family can hold.
        int near_duplicates = 0;
        for (std::size_t a = 0; families and a < c.clone_family.size(); ++a)
        {
            if (!c.in_family(static_cast<int>(a)))
            {
                continue;
            }
            for (std::size_t b = a + 1; b < c.clone_family.size(); ++b)
            {
                if (c.clone_family[b] != c.clone_family[a])
                {
                    continue;
                }
                int differ = 0;
                for (std::size_t l = 0; l < c.clone_founders[a].size(); ++l)
                {
                    differ += c.clone_founders[a][l] != c.clone_founders[b][l];
                }
                near_duplicates += differ <= 1;
            }
        }
        int occupied = 0;
        int largest = 0;
        for (auto const &members : c.samples_by_population_)
        {
            occupied += !members.empty();
            largest = std::max(largest, static_cast<int>(members.size()));
        }
        double coi = 0.0;
        for (const int m : c.m)
        {
            coi += m;
        }
        // Relatedness over the samples, and relatedness and COI summed over
        // the samples carrying a clone, where the founders' divisor of the
        // transmission term reads them (model review, B2).
        const bool related = c.params.allow_relatedness;
        double relatedness = 0.0;
        double carrier_relatedness = 0.0;
        double carrier_coi = 0.0;
        for (std::size_t i = 0; i < c.m.size(); ++i)
        {
            relatedness += c.r[i];
            if (!c.carried_clones.empty() and !c.carried_clones[i].empty())
            {
                carrier_relatedness += c.r[i];
                carrier_coi += c.m[i];
            }
        }
        // Descent shares: the partial members among the clones in
        // families, their shares' sum, and those in families of two or
        // more, where the share enters the founders.
        int partial = 0;
        int partial_2plus = 0;
        double partial_share = 0.0;
        for (std::size_t k = 0; c.descent_active() and k < c.clone_family.size(); ++k)
        {
            if (c.in_family(static_cast<int>(k)) and c.clone_descent[k] != 0)
            {
                ++partial;
                partial_share += c.descent_share_of(static_cast<int>(k));
                partial_2plus += c.family_clones[c.clone_family[k]] >= 2;
            }
        }
        // With two origins, the clones whose outsider origin is their
        // group's origin.
        int outsider_local_clones = 0;
        for (std::size_t k = 0; c.two_origins() and k < c.clone_carriers.size(); ++k)
        {
            outsider_local_clones +=
                c.clone_carriers[k] > 0 and c.clone_outsider[k] == c.clone_population[k];
        }
        // With sides, in families of two or more clones, where the law reads
        // them: the members at a side and the families with a member at
        // each, and the partial units (a partial member alone in its block,
        // an outcross) at a side, each beside its exact mean given the
        // families' members and units and the rates. Under the prior the
        // members' sides given their family are the restricted product, so
        // the count less its mean has mean 0.
        double members_sided = 0.0;
        double members_sided_mean = 0.0;
        double both_sides = 0.0;
        double both_sides_mean = 0.0;
        double partial_sided = 0.0;
        double partial_sided_mean = 0.0;
        if (c.sides_active() and c.families_active())
        {
            const double zeta = c.member_side_rate;
            std::vector<std::array<int, 3>> held(c.family_clones.size(), {0, 0, 0});
            for (const int u : c.side_units())
            {
                const int g = c.clone_family[u];
                if (c.family_clones[g] < 2)
                {
                    continue;
                }
                if (c.side_member(u))
                {
                    ++held[g][c.clone_side[u]];
                }
                else
                {
                    partial_sided += c.clone_side[u] != 0;
                    partial_sided_mean += c.partial_side_rate;
                }
            }
            for (auto const &h : held)
            {
                const int n = h[0] + h[1] + h[2];
                if (n == 0)
                {
                    continue;
                }
                members_sided += h[1] + h[2];
                both_sides += h[1] > 0 and h[2] > 0;
                const double log_z = Chain::member_side_log_norm(n, zeta);
                const double one =
                    n * zeta * std::pow(1.0 - zeta, n - 1.0) / std::exp(log_z);
                const double two =
                    n >= 2 ? n * (n - 1.0) * zeta * zeta / 4.0 * std::pow(1.0 - zeta, n - 2.0) /
                                 std::exp(log_z)
                           : 0.0;
                members_sided_mean += one + 2.0 * two;
                both_sides_mean += two;
            }
        }
        return {c.clone_fill_rate,
                c.clone_concentration,
                c.founder_mismatch_rate,
                families ? c.urn_law.drift : 0.0,
                families ? c.family_joining_rate : 0.0,
                c.mean_coi[0],
                coi / static_cast<double>(c.m.size()),
                static_cast<double>(filled),
                static_cast<double>(clones),
                static_cast<double>(shared_clones()),
                static_cast<double>(families_2plus),
                static_cast<double>(in_families_2plus),
                static_cast<double>(once_in_families_2plus),
                static_cast<double>(at_first),
                static_cast<double>(near_duplicates),
                static_cast<double>(occupied),
                static_cast<double>(largest),
                c.descent_active() ? c.partial_member_rate : 0.0,
                static_cast<double>(partial),
                partial_share,
                static_cast<double>(partial_2plus),
                static_cast<double>(outcrosses()),
                static_cast<double>(outcross_clones()),
                related ? relatedness / static_cast<double>(c.m.size()) : 0.0,
                related ? carrier_relatedness : 0.0,
                carrier_coi,
                c.two_origins() ? c.outsider_local_rate : 0.0,
                static_cast<double>(outsider_local_clones),
                likeness_sum,
                likeness_square_sum,
                c.sides_active() ? c.member_side_rate : 0.0,
                c.sides_active() ? c.partial_side_rate : 0.0,
                members_sided,
                members_sided_mean,
                both_sides,
                both_sides_mean,
                partial_sided,
                partial_sided_mean};
    }

    /// The group-label move's draws against the enumerated conditional of
    /// one group; see group_label_probe.
    Rcpp::List group_label_draws(Rcpp::List carried, Rcpp::IntegerVector family,
                                 int draws);

    /// The moves against the exact joint of COI, latent genotypes and the
    /// clone state; see coi_slot_probe.
    Rcpp::List coi_state_draws(int draws, std::vector<std::string> const &moves);

    /// The within-host moves' tempered targets against the fresh joint;
    /// see tempered_target_probe. Largest errors over every sample.
    struct WithinHostErrors
    {
        double eff_coi_conditional{0.0};
        double eff_coi_marginal{0.0};
        double jb_conditional{0.0};
        double psi_target{0.0};
    };
    WithinHostErrors within_host_errors();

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
/// ChainProbe::state_error). One row per move, with its worst errors, and
/// the most shared clones, clones in a family and clones in an outcross it
/// left; the outcross exchange's attempts and acceptances by direction in
/// the attribute "outcross_exchange".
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
    std::vector<int> shared;
    std::vector<int> in_family;
    std::vector<int> in_outcross;
    const MCMC::MoveHook check = [&](const char *move) {
        const auto e = probe.state_error();
        const double t = probe.drift_from_fresh();
        const int n_shared = params.clone_sharing ? probe.shared_clones() : 0;
        const int n_in_family = probe.clones_in_families();
        const int n_in_outcross = probe.outcross_clones();
        auto at = std::find(moves.begin(), moves.end(), move);
        if (at == moves.end())
        {
            moves.emplace_back(move);
            fresh.push_back(e.fresh);
            saved.push_back(e.saved);
            total.push_back(t);
            fresh_field.push_back(e.fresh_field);
            saved_field.push_back(e.saved_field);
            shared.push_back(n_shared);
            in_family.push_back(n_in_family);
            in_outcross.push_back(n_in_outcross);
            return;
        }
        const auto i = at - moves.begin();
        shared[i] = std::max(shared[i], n_shared);
        in_family[i] = std::max(in_family[i], n_in_family);
        in_outcross[i] = std::max(in_outcross[i], n_in_outcross);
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
    Rcpp::DataFrame res = Rcpp::DataFrame::create(
        Rcpp::Named("move") = moves, Rcpp::Named("fresh") = fresh,
        Rcpp::Named("saved") = saved, Rcpp::Named("total") = total,
        Rcpp::Named("fresh_field") = fresh_field,
        Rcpp::Named("saved_field") = saved_field,
        Rcpp::Named("shared") = shared, Rcpp::Named("in_family") = in_family,
        Rcpp::Named("in_outcross") = in_outcross,
        Rcpp::Named("stringsAsFactors") = false);
    Chain const &c = probe.c;
    res.attr("outcross_exchange") = Rcpp::IntegerVector::create(
        Rcpp::Named("absorb_attempt") = c.outcross_absorb_attempt,
        Rcpp::Named("absorb_accept") = c.outcross_absorb_accept,
        Rcpp::Named("release_attempt") = c.outcross_release_attempt,
        Rcpp::Named("release_accept") = c.outcross_release_accept);
    return res;
}

/// A successive-conditional (Geweke 2004) chain on a single chain built
/// from run_mcmc's argument list: each step is one sweep given the data,
/// then fresh data given the latent genotypes from the presence/absence
/// observation model (redraw_observations). Its draws of the state then
/// follow the prior, so their summaries can be compared with draws from a
/// prior simulator; a move that does not keep its conditional shows as a
/// gap. After `burn` steps, every `thin`-th of `sweeps` steps records the
/// state's summaries (a row of `summaries`; see ChainProbe::summaries)
/// and, with `keep_data`, the data (an element of `data`, as run_mcmc's
/// `data` takes it). With `continue_sweeps` > 0 the chain then also
/// continues from each recorded state with the data frozen, as a fit
/// started from an exact draw of the posterior of those data would: its
/// summaries every `continue_thin` sweeps are an element of `continued`.
/// The Geweke chain resumes from where the continuation stopped, which is
/// still a step of the joint. Sweeps are counted as run_mcmc counts them,
/// so clone formation and adaptation follow the arguments' burn-in. The
/// moves named in `skip` (MCMC::skipped_moves) are left out of every sweep.
///
/// The chain starts where run_mcmc's initialisation puts it, unless `start`
/// gives the state of a prior simulator's draw whose data `args` holds:
/// `coi`, `eps_neg` and `eps_pos` per sample; `latent`, [sample][locus] of
/// 0-based alleles; `carried`, [sample] of 0-based clone ids; `founders`, a
/// loci x clones matrix of 0-based alleles; `family`, 0-based per clone
/// (-1 for none); `freqs`, [locus] (K = 1), or at K > 1 `z` (0-based),
/// `pi`, `drift` per population, `p_anc` [locus] and `tables`
/// [population][locus]; and `coi_rate`, `rho`, `gamma`, `eta`, with clone
/// families `group_drift` (F) and `xi`; with descent shares, optionally
/// `descent` (each clone's level) with `partial_member_rate`, and with
/// outcrosses `outcross` (each clone's id, 0 outside a block of two or
/// more), and with two parents optionally `likeness` (each family's parent
/// likeness, by 0-based family; drawn from its prior if not given). With
/// related strains (`allow_relatedness`) it needs `r` per
/// sample too. The chain is then a draw of the joint from its first
/// sweep, so its summaries follow the prior from the start however slowly
/// it mixes. Run it with no burn-in in `args`, so that no move adapts and
/// families are not held.
// [[Rcpp::export]]
Rcpp::List geweke_probe(Rcpp::List args, int burn, int sweeps, int thin,
                        bool keep_data = false, int continue_sweeps = 0,
                        int continue_thin = 1,
                        Rcpp::CharacterVector skip = Rcpp::CharacterVector::create(),
                        Rcpp::Nullable<Rcpp::List> start = R_NilValue)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (params.count_observation or params.spatial)
    {
        Rcpp::stop("the probe redraws presence/absence data, without a spatial field");
    }
    if (thin < 1 or continue_thin < 1 or sweeps < 0 or burn < 0 or continue_sweeps < 0)
    {
        Rcpp::stop("`thin` and `continue_thin` must be positive, the counts non-negative");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    mcmc.skipped_moves = Rcpp::as<std::vector<std::string>>(skip);
    ChainProbe probe(mcmc.chains[0]);
    if (start.isNotNull())
    {
        const Rcpp::List given(start);
        if ((params.allow_relatedness and !given.containsElementNamed("r")) or
            params.co_transmission or !params.clone_sharing or
            (params.num_populations > 1 and
             (params.hierarchical_drift or params.population_coi)))
        {
            Rcpp::stop(
                "`start` takes clone sharing with independent strains or related "
                "strains given `r`, and at K > 1 a fixed drift prior and one mean COI");
        }
        probe.put_start_state(Rcpp::List(start));
    }
    const auto names = ChainProbe::summary_names();
    const int num_columns = static_cast<int>(names.size());
    const auto as_matrix = [&](std::vector<std::vector<double>> const &rows) {
        Rcpp::NumericMatrix out(static_cast<int>(rows.size()), num_columns);
        for (int r = 0; r < static_cast<int>(rows.size()); ++r)
        {
            for (int q = 0; q < num_columns; ++q)
            {
                out(r, q) = rows[r][q];
            }
        }
        Rcpp::colnames(out) = Rcpp::wrap(names);
        return out;
    };

    std::vector<std::vector<double>> recorded;
    // With the site field: its hyperparameters, locus 1's ancestral table's
    // first entry and the first and last sites' locus 1 tables' first
    // entries.
    std::vector<std::vector<double>> field_rows;
    Rcpp::List data;
    Rcpp::List continued;
    int iteration = 0;
    for (int step = 0; step < burn + sweeps; ++step)
    {
        mcmc.sweep(probe.c, iteration, mcmc.split_merge_due(iteration));
        ++iteration;
        probe.redraw_observations();
        if (step < burn or (step - burn) % thin != 0)
        {
            continue;
        }
        recorded.push_back(probe.summaries());
        if (params.site_field)
        {
            auto const &f = probe.c.site_field();
            field_rows.push_back({f.variance, f.length, f.nugget, probe.c.p_anc[0][0],
                                  probe.c.p[0][0][0],
                                  probe.c.p[params.num_populations - 1][0][0]});
        }
        if (keep_data)
        {
            data.push_back(ChainProbe::observations());
        }
        if (continue_sweeps > 0)
        {
            std::vector<std::vector<double>> rows;
            for (int t = 1; t <= continue_sweeps; ++t)
            {
                mcmc.sweep(probe.c, iteration, mcmc.split_merge_due(iteration));
                ++iteration;
                if (t % continue_thin == 0)
                {
                    rows.push_back(probe.summaries());
                }
            }
            continued.push_back(as_matrix(rows));
        }
    }
    Rcpp::NumericMatrix field(static_cast<int>(field_rows.size()), 6);
    for (int r = 0; r < field.nrow(); ++r)
    {
        for (int q = 0; q < 6; ++q)
        {
            field(r, q) = field_rows[r][q];
        }
    }
    Rcpp::colnames(field) = Rcpp::CharacterVector::create(
        "variance", "length", "nugget", "anc", "first_site", "last_site");
    return Rcpp::List::create(Rcpp::Named("summaries") = as_matrix(recorded),
                              Rcpp::Named("data") = data,
                              Rcpp::Named("continued") = continued,
                              Rcpp::Named("site_field") = field);
}

/// Runs `sweeps` sweeps of a single chain built from run_mcmc's argument
/// list (counted as run_mcmc counts them, burn-in first) and times each
/// move after the first `warmup` sweeps: the wall time from the previous
/// move's end to its own, so the first move carries the sweep's resync. One
/// row per move, with its total seconds and how many timed sweeps ran it.
// [[Rcpp::export]]
Rcpp::DataFrame sweep_timing_probe(Rcpp::List args, int warmup, int sweeps)
{
    using clock = std::chrono::steady_clock;
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &chain = mcmc.chains[0];
    std::vector<std::string> moves;
    std::vector<double> seconds;
    std::vector<int> runs;
    auto last = clock::now();
    const MCMC::MoveHook time = [&](const char *move) {
        const auto now = clock::now();
        const double t = std::chrono::duration<double>(now - last).count();
        auto at = std::find(moves.begin(), moves.end(), move);
        if (at == moves.end())
        {
            moves.emplace_back(move);
            seconds.push_back(t);
            runs.push_back(1);
        }
        else
        {
            seconds[at - moves.begin()] += t;
            runs[at - moves.begin()] += 1;
        }
        last = clock::now();
    };
    for (int s = 0; s < warmup; ++s)
    {
        mcmc.sweep(chain, s, mcmc.split_merge_due(s));
    }
    for (int s = warmup; s < warmup + sweeps; ++s)
    {
        last = clock::now();
        mcmc.sweep(chain, s, mcmc.split_merge_due(s), time);
    }
    return Rcpp::DataFrame::create(
        Rcpp::Named("move") = moves, Rcpp::Named("seconds") = seconds,
        Rcpp::Named("runs") = runs, Rcpp::Named("stringsAsFactors") = false);
}

/// The exact posterior over the clone state of a tiny chain, everything
/// else fixed (see clone_slot_probe).
class ChainProbe::CloneStateEnumeration
{
   public:
    /// A clone state without slot positions or ids: each clone's carriers
    /// and founders, and with families each clone's family (any numbering).
    struct State
    {
        std::vector<std::vector<int>> carriers;
        std::vector<std::vector<int>> founders;
        std::vector<int> family;
        // With free origins, each clone's origin; empty otherwise.
        std::vector<int> origin;
        // With descent shares, each clone's level (0 outside the family
        // process); empty otherwise.
        std::vector<int> descent;
        // With outcrosses, each clone's block among its family's partial
        // members: 0 for a block of one (and for a member or a clone in no
        // family), else an id its block of two or more shares (any
        // numbering); empty otherwise.
        std::vector<int> outcross;
        // With two origins, each clone's outsider origin where the law
        // reads it (a partial member in a family, one for the clones of an
        // outcross), -1 where it enters only its prior and is summed out;
        // empty otherwise.
        std::vector<int> outsider;
        // With two parents, each clone's family's parent likeness where the
        // law reads it (a family of two or more clones), as an index into
        // the chain's likeness points (Chain::likeness_points_), -1 where
        // it enters only its prior and is summed out; empty otherwise.
        std::vector<int> likeness;
        // With sides, each clone's side where the law reads it (a family
        // of two or more clones; one for the clones of an outcross), -1
        // where it enters only its prior and is summed out; empty
        // otherwise.
        std::vector<int> side;
    };

    explicit CloneStateEnumeration(Chain &chain) : c(chain)
    {
        const int num_samples = static_cast<int>(c.z.size());
        for (int i = 0; i < num_samples; ++i)
        {
            const int n = std::min(c.m[i], c.params.max_shared_clones);
            for (int s = 0; s < n; ++s)
            {
                slot_sample.push_back(i);
            }
        }
        assign.assign(slot_sample.size(), -1);
        enumerate(0, 0);
        double mx = -std::numeric_limits<double>::infinity();
        for (auto const &kv : log_weight)
        {
            mx = std::max(mx, log_sum(kv.second));
        }
        double total = 0.0;
        for (auto const &kv : log_weight)
        {
            total += std::exp(log_sum(kv.second) - mx);
        }
        for (auto const &kv : log_weight)
        {
            keys.push_back(kv.first);
            log_marginal.push_back(log_sum(kv.second));
            prob.push_back(std::exp(log_sum(kv.second) - mx) / total);
            states.push_back(rep.at(kv.first));
        }
    }

    /// Canonical key of a state: its clones as (carriers, founders), sorted,
    /// and with families, after a "|", each family as its clones' keys,
    /// and with outcrosses, after a "/" in the family, each block of two or
    /// more as its clones' keys in brackets. A positive outcross id outside
    /// any family is marked "!", which no enumerated state has.
    static std::string key_of(State const &s)
    {
        std::vector<std::string> parts;
        for (std::size_t b = 0; b < s.carriers.size(); ++b)
        {
            parts.push_back(part_key(s, b));
        }
        std::vector<std::string> families;
        bool stray = false;
        if (!s.family.empty())
        {
            // A clone outside the family process is in no family (-1).
            std::map<int, std::vector<std::string>> members;
            std::map<std::pair<int, int>, std::vector<std::string>> blocks;
            for (std::size_t b = 0; b < parts.size(); ++b)
            {
                const int cross = s.outcross.empty() ? 0 : s.outcross[b];
                if (s.family[b] >= 0)
                {
                    members[s.family[b]].push_back(parts[b]);
                    if (cross > 0)
                    {
                        blocks[{s.family[b], cross}].push_back(parts[b]);
                    }
                }
                stray = stray or (s.family[b] < 0 and cross > 0);
            }
            for (auto &kv : members)
            {
                std::sort(kv.second.begin(), kv.second.end());
                std::string fam = "(";
                for (auto const &part : kv.second)
                {
                    fam += part + "+";
                }
                if (!s.outcross.empty())
                {
                    std::vector<std::string> crosses;
                    for (auto &bl : blocks)
                    {
                        if (bl.first.first != kv.first)
                        {
                            continue;
                        }
                        std::sort(bl.second.begin(), bl.second.end());
                        std::string cross = "[";
                        for (auto const &part : bl.second)
                        {
                            cross += part + "+";
                        }
                        crosses.push_back(cross + "]");
                    }
                    std::sort(crosses.begin(), crosses.end());
                    fam += "/";
                    for (auto const &cross : crosses)
                    {
                        fam += cross;
                    }
                }
                families.push_back(fam + ")");
            }
            std::sort(families.begin(), families.end());
        }
        std::sort(parts.begin(), parts.end());
        std::string res = stray ? "!" : "";
        for (auto const &part : parts)
        {
            res += part + ";";
        }
        if (!s.family.empty())
        {
            res += "|";
            for (auto const &fam : families)
            {
                res += fam;
            }
        }
        return res;
    }

    State chain_state() const
    {
        State s;
        for (std::size_t k = 0; k < c.clone_carriers.size(); ++k)
        {
            if (c.clone_carriers[k] == 0)
            {
                continue;
            }
            std::vector<int> carriers;
            for (std::size_t i = 0; i < c.carried_clones.size(); ++i)
            {
                auto const &held = c.carried_clones[i];
                if (std::find(held.begin(), held.end(), static_cast<int>(k)) !=
                    held.end())
                {
                    carriers.push_back(static_cast<int>(i));
                }
            }
            s.carriers.push_back(carriers);
            s.founders.push_back(c.clone_founders[k]);
            if (c.families_active())
            {
                s.family.push_back(c.clone_family[k]);
            }
            if (c.params.free_origin)
            {
                s.origin.push_back(c.clone_population[k]);
            }
            if (c.descent_active())
            {
                s.descent.push_back(c.in_family(static_cast<int>(k)) ? c.clone_descent[k]
                                                                      : 0);
            }
            // The id as the chain holds it: key_of reads the blocks.
            if (c.outcross_active())
            {
                s.outcross.push_back(c.clone_outcross[k]);
            }
            if (c.two_origins())
            {
                const bool read = c.families_active() and
                                  c.in_family(static_cast<int>(k)) and c.clone_descent[k] != 0;
                s.outsider.push_back(read ? c.clone_outsider[k] : -1);
            }
            if (c.likeness_active() and c.families_active())
            {
                const int g = c.clone_family[k];
                int index = -1;
                if (g >= 0 and c.family_clones[g] >= 2)
                {
                    auto const &points = c.likeness_points_;
                    index = static_cast<int>(
                        std::find(points.begin(), points.end(), c.family_likeness[g]) -
                        points.begin());
                }
                s.likeness.push_back(index);
            }
            if (c.sides_active() and c.families_active())
            {
                const int g = c.clone_family[k];
                s.side.push_back(g >= 0 and c.family_clones[g] >= 2 ? c.clone_side[k] : -1);
            }
        }
        return s;
    }

    /// The chain's prior of what the law does not read, which the
    /// enumeration sums out: the outsider origins of the units whose
    /// outsider origin it does not read, and the parent likeness of each
    /// family of one clone.
    static double unread_log_prior(Chain const &c)
    {
        double res = 0.0;
        for (std::size_t g = 0; c.likeness_active() and g < c.family_clones.size(); ++g)
        {
            if (c.family_clones[g] == 1)
            {
                res += c.likeness_log_prior(c.family_likeness[g]);
            }
        }
        // The side of a family of one's clone.
        for (int k = 0; c.sides_active() and k < static_cast<int>(c.clone_family.size()); ++k)
        {
            if (c.in_family(k) and c.family_clones[c.clone_family[k]] == 1)
            {
                res += c.lone_side_log_density(k);
            }
        }
        if (!c.two_origins())
        {
            return res;
        }
        for (const int u : c.outsider_units())
        {
            if (!(c.families_active() and c.in_family(u) and c.clone_descent[u] != 0))
            {
                res += c.outsider_log_prior(c.clone_outsider[u], c.clone_population[u]);
            }
        }
        return res;
    }

    /// Put a state in the chain under clone ids 0, 1, ... and rescore every
    /// term: uniformly random ids, or with `shuffle_ids` false the ids in
    /// the state's own order. The chain does not keep its ids exchangeable
    /// (a new clone takes the lowest free id), so a move must keep the
    /// posterior over the clone state whatever the ids say: fixed ids test
    /// that, where random ids would hide a move that visits clones in id
    /// order.
    void set_chain_state(State const &s, bool shuffle_ids = true)
    {
        put_clone_state(c, s.carriers, s.founders, s.family, shuffle_ids, s.origin,
                        s.descent, s.outcross, s.outsider, s.likeness, {}, s.side);
    }

    // With two parents (parent law, second version, (c)), every parent
    // likeness, one of the chain's points, of each family of two or more
    // clones, s.likeness set for each and -1 for the other clones: a family
    // of one's founders do not read it, so its prior sums to 1. One call
    // otherwise.
    template <class Emit>
    void each_likeness(State &s, Emit &&emit)
    {
        s.likeness.clear();
        if (!c.likeness_active() or s.family.empty())
        {
            each_side(s, emit);
            return;
        }
        const int n = static_cast<int>(s.carriers.size());
        std::map<int, int> size;
        for (int b = 0; b < n; ++b)
        {
            if (s.family[b] >= 0)
            {
                ++size[s.family[b]];
            }
        }
        std::vector<int> read;
        for (auto const &[g, count] : size)
        {
            if (count >= 2)
            {
                read.push_back(g);
            }
        }
        const int points = static_cast<int>(c.likeness_points_.size());
        long combos = 1;
        for (std::size_t q = 0; q < read.size(); ++q)
        {
            combos *= points;
        }
        for (long t = 0; t < combos; ++t)
        {
            s.likeness.assign(n, -1);
            long rem = t;
            for (const int g : read)
            {
                const int j = static_cast<int>(rem % points);
                rem /= points;
                for (int b = 0; b < n; ++b)
                {
                    if (s.family[b] == g)
                    {
                        s.likeness[b] = j;
                    }
                }
            }
            each_side(s, emit);
        }
        s.likeness.clear();
    }

    // With sides (parent law, second version, (b)), every side of each
    // unit of a family of two or more clones (a member, a partial member
    // alone in its block, an outcross), but none with two members of one
    // family at one side, s.side set for each and -1 for the other clones:
    // a family of one's founders do not read its clone's side, whose prior
    // then sums to 1. One call otherwise.
    template <class Emit>
    void each_side(State &s, Emit &&emit)
    {
        s.side.clear();
        if (!c.sides_active() or s.family.empty())
        {
            emit();
            return;
        }
        const int n = static_cast<int>(s.carriers.size());
        std::map<int, int> size;
        for (int b = 0; b < n; ++b)
        {
            if (s.family[b] >= 0)
            {
                ++size[s.family[b]];
            }
        }
        std::vector<std::vector<int>> units;
        std::map<std::pair<int, int>, int> unit_of_block;
        for (int b = 0; b < n; ++b)
        {
            if (s.family[b] < 0 or size[s.family[b]] < 2)
            {
                continue;
            }
            const int block = s.outcross.empty() ? 0 : s.outcross[b];
            if (block > 0)
            {
                const auto at = unit_of_block.find({s.family[b], block});
                if (at != unit_of_block.end())
                {
                    units[at->second].push_back(b);
                    continue;
                }
                unit_of_block[{s.family[b], block}] = static_cast<int>(units.size());
            }
            units.push_back({b});
        }
        long combos = 1;
        for (std::size_t u = 0; u < units.size(); ++u)
        {
            combos *= 3;
        }
        for (long t = 0; t < combos; ++t)
        {
            s.side.assign(n, -1);
            long rem = t;
            std::map<std::pair<int, int>, int> held;
            bool allowed = true;
            for (auto const &unit : units)
            {
                const int side = static_cast<int>(rem % 3);
                rem /= 3;
                for (const int b : unit)
                {
                    s.side[b] = side;
                }
                const int b = unit[0];
                const bool member = s.descent.empty() or s.descent[b] == 0;
                if (member and side != 0 and ++held[{s.family[b], side}] > 1)
                {
                    allowed = false;
                }
            }
            if (allowed)
            {
                emit();
            }
        }
        s.side.clear();
    }

    // The sides' prior of family g's clones in `s` (each_side): each
    // unit's side, and the members' normaliser Z_n; 0 where the sides are
    // summed out.
    double side_log_weight(State const &s, int g) const
    {
        if (s.side.empty())
        {
            return 0.0;
        }
        double w = 0.0;
        int members = 0;
        std::set<int> blocks;
        for (std::size_t b = 0; b < s.side.size(); ++b)
        {
            if (s.family[b] != g or s.side[b] < 0)
            {
                continue;
            }
            const bool member = s.descent.empty() or s.descent[b] == 0;
            const int block = s.outcross.empty() ? 0 : s.outcross[b];
            members += member;
            if (block > 0 and !blocks.insert(block).second)
            {
                continue;
            }
            w += member ? c.member_side_log_prior(s.side[b])
                        : c.partial_side_log_prior(s.side[b]);
        }
        return w - c.member_side_log_norm(members);
    }

    // Every assignment of descent levels to the clones in families (with
    // descent shares; one call otherwise), s.descent set for each.
    template <class Emit>
    void each_descent(State &s, bool families, Emit &&emit)
    {
        const int n = static_cast<int>(s.carriers.size());
        s.descent.clear();
        if (!c.descent_active())
        {
            each_likeness(s, emit);
            return;
        }
        std::vector<int> in;
        for (int b = 0; families and b < n; ++b)
        {
            if (s.family[b] >= 0)
            {
                in.push_back(b);
            }
        }
        const int levels = c.descent_levels() + 1;
        long combos = 1;
        for (std::size_t q = 0; q < in.size(); ++q)
        {
            combos *= levels;
        }
        for (long t = 0; t < combos; ++t)
        {
            s.descent.assign(n, 0);
            long rem = t;
            for (const int b : in)
            {
                s.descent[b] = static_cast<int>(rem % levels);
                rem /= levels;
            }
            each_outcross(s, families, emit);
        }
        s.descent.clear();
    }

    // With outcrosses (ADR-0017, step 8), every partition of each family's
    // partial members (level above 0) into blocks, s.outcross set for each:
    // a block of one is 0, a block of two or more an id of its own. One
    // call otherwise.
    template <class Emit>
    void each_outcross(State &s, bool families, Emit &&emit)
    {
        s.outcross.clear();
        if (!c.outcross_active())
        {
            each_outsider(s, emit);
            return;
        }
        const int n = static_cast<int>(s.carriers.size());
        std::map<int, std::vector<int>> partial;
        for (int b = 0; families and b < n; ++b)
        {
            if (s.family[b] >= 0 and s.descent[b] != 0)
            {
                partial[s.family[b]].push_back(b);
            }
        }
        std::vector<std::vector<int>> clones;
        std::vector<std::vector<std::vector<int>>> partitions;
        for (auto const &kv : partial)
        {
            clones.push_back(kv.second);
            partitions.push_back(set_partitions(static_cast<int>(kv.second.size())));
        }
        std::vector<std::size_t> pick(clones.size(), 0);
        while (true)
        {
            s.outcross.assign(n, 0);
            int next_id = 1;
            for (std::size_t f = 0; f < clones.size(); ++f)
            {
                auto const &part = partitions[f][pick[f]];
                const int blocks =
                    part.empty() ? 0 : *std::max_element(part.begin(), part.end()) + 1;
                for (std::size_t q = 0; q < part.size(); ++q)
                {
                    if (std::count(part.begin(), part.end(), part[q]) >= 2)
                    {
                        s.outcross[clones[f][q]] = next_id + part[q];
                    }
                }
                next_id += blocks;
            }
            each_outsider(s, emit);
            std::size_t f = 0;
            while (f < pick.size() and ++pick[f] == partitions[f].size())
            {
                pick[f++] = 0;
            }
            if (f == pick.size())
            {
                break;
            }
        }
        s.outcross.clear();
    }

    // With two origins (parent law, second version, (a)), every outsider
    // origin of each unit whose founders read it, a partial member in a
    // family outside an outcross or an outcross, s.outsider set for each
    // and -1 for the other clones: a member's or a clone's in no family
    // enters only its prior, which sums to 1. One call otherwise.
    template <class Emit>
    void each_outsider(State &s, Emit &&emit)
    {
        s.outsider.clear();
        if (!c.two_origins())
        {
            each_likeness(s, emit);
            return;
        }
        const int n = static_cast<int>(s.carriers.size());
        const int sites = static_cast<int>(c.p.size());
        std::vector<std::vector<int>> units;
        std::map<int, int> unit_of_block;
        for (int b = 0; b < n; ++b)
        {
            if (s.family.empty() or s.family[b] < 0 or s.descent[b] == 0)
            {
                continue;
            }
            const int block = s.outcross.empty() ? 0 : s.outcross[b];
            if (block > 0)
            {
                const auto at = unit_of_block.find(block);
                if (at != unit_of_block.end())
                {
                    units[at->second].push_back(b);
                    continue;
                }
                unit_of_block[block] = static_cast<int>(units.size());
            }
            units.push_back({b});
        }
        long combos = 1;
        for (std::size_t u = 0; u < units.size(); ++u)
        {
            combos *= sites;
        }
        for (long t = 0; t < combos; ++t)
        {
            s.outsider.assign(n, -1);
            long rem = t;
            for (auto const &unit : units)
            {
                const int e = static_cast<int>(rem % sites);
                rem /= sites;
                for (const int b : unit)
                {
                    s.outsider[b] = e;
                }
            }
            each_likeness(s, emit);
        }
        s.outsider.clear();
    }

    // The outsider origins' prior, once for each unit (each_outsider)
    // given its origin; 0 without two origins.
    double outsider_log_weight(State const &s) const
    {
        double w = 0.0;
        std::set<int> blocks;
        for (std::size_t b = 0; b < s.outsider.size(); ++b)
        {
            const int block = s.outcross.empty() ? 0 : s.outcross[b];
            if (s.outsider[b] < 0 or (block > 0 and !blocks.insert(block).second))
            {
                continue;
            }
            w += c.outsider_log_prior(s.outsider[b], s.origin[b]);
        }
        return w;
    }

    /// log of the number of permutations of identical clones (same
    /// carriers and founders) that keep the families, and with outcrosses
    /// the blocks of two or more: without families, the
    /// product of k! over each class of k identical clones. The positioned
    /// states a state stands for are fewer by that factor than the slot
    /// term's falling factorials count, and of the family partitions of a
    /// positioned state's clones, that many give one state.
    static double log_automorphisms(State const &s)
    {
        const int n = static_cast<int>(s.carriers.size());
        std::vector<std::string> parts;
        for (int b = 0; b < n; ++b)
        {
            parts.push_back(part_key(s, b));
        }
        std::vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 0);
        int count = 0;
        do
        {
            bool keeps = true;
            for (int a = 0; keeps and a < n; ++a)
            {
                keeps = parts[perm[a]] == parts[a];
                for (int b = 0; keeps and b < n and !s.family.empty(); ++b)
                {
                    keeps = (s.family[a] == s.family[b]) ==
                            (s.family[perm[a]] == s.family[perm[b]]);
                }
                for (int b = 0; keeps and b < n and !s.outcross.empty(); ++b)
                {
                    const auto crossed = [&](int x, int y) {
                        return s.outcross[x] > 0 and s.outcross[x] == s.outcross[y];
                    };
                    keeps = crossed(a, b) == crossed(perm[a], perm[b]);
                }
            }
            count += keeps;
        } while (std::next_permutation(perm.begin(), perm.end()));
        return std::log(static_cast<double>(count));
    }

    std::vector<std::string> keys;
    std::vector<double> log_marginal;
    std::vector<double> prob;
    std::vector<State> states;
    int positioned_states = 0;

   private:
    static std::string part_key(State const &s, std::size_t b)
    {
        std::string res = clone_key(s.carriers[b], s.founders[b]);
        if (!s.origin.empty())
        {
            res += "@" + std::to_string(s.origin[b]);
        }
        if (!s.descent.empty())
        {
            res += "~" + std::to_string(s.descent[b]);
        }
        if (!s.outsider.empty() and s.outsider[b] >= 0)
        {
            res += "^" + std::to_string(s.outsider[b]);
        }
        if (!s.likeness.empty() and s.likeness[b] >= 0)
        {
            res += "h" + std::to_string(s.likeness[b]);
        }
        if (!s.side.empty() and s.side[b] >= 0)
        {
            res += "s" + std::to_string(s.side[b]);
        }
        return res;
    }

    static std::string clone_key(std::vector<int> carriers,
                                 std::vector<int> const &founders)
    {
        std::sort(carriers.begin(), carriers.end());
        std::string res = "{";
        for (std::size_t q = 0; q < carriers.size(); ++q)
        {
            res += (q ? "," : "") + std::to_string(carriers[q]);
        }
        res += "}";
        for (const int f : founders)
        {
            res += ":" + std::to_string(f);
        }
        return res;
    }

    static double log_sum(std::vector<double> const &x)
    {
        double mx = -std::numeric_limits<double>::infinity();
        for (const double v : x)
        {
            mx = std::max(mx, v);
        }
        double total = 0.0;
        for (const double v : x)
        {
            total += std::exp(v - mx);
        }
        return mx + std::log(total);
    }

    // Each slot in turn either empty (-1) or a block of a set partition of
    // the filled slots in restricted-growth form; a block takes at most one
    // slot of a sample, and samples of one population.
    void enumerate(std::size_t pos, int num_blocks)
    {
        if (pos == slot_sample.size())
        {
            score_partition(num_blocks);
            return;
        }
        const int i = slot_sample[pos];
        for (int b = -1; b <= num_blocks; ++b)
        {
            bool ok = true;
            for (std::size_t q = 0; q < pos and b >= 0; ++q)
            {
                if (assign[q] == b)
                {
                    ok = ok and slot_sample[q] != i and
                         (c.params.free_origin or c.z[slot_sample[q]] == c.z[i]);
                }
            }
            if (!ok)
            {
                continue;
            }
            assign[pos] = b;
            enumerate(pos + 1, b == num_blocks ? num_blocks + 1 : num_blocks);
        }
        assign[pos] = -1;
    }

    // The positioned model: each slot filled with probability rho, the
    // filled slots partitioned by the Chinese restaurant process, each
    // block's founders drawn from its population's table, and each
    // sample's transmission terms taking the founders of its blocks.
    void score_partition(int num_blocks)
    {
        const double rho = c.clone_fill_rate;
        const double gamma = c.clone_concentration;
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        const int num_samples = static_cast<int>(c.z.size());
        State s;
        s.carriers.assign(num_blocks, {});
        int filled = 0;
        for (std::size_t q = 0; q < assign.size(); ++q)
        {
            if (assign[q] >= 0)
            {
                s.carriers[assign[q]].push_back(slot_sample[q]);
                ++filled;
            }
        }
        const int empty = static_cast<int>(assign.size()) - filled;
        double prior = filled * std::log(rho) + empty * std::log1p(-rho) +
                       num_blocks * std::log(gamma) + std::lgamma(gamma) -
                       std::lgamma(gamma + filled);
        for (auto const &carriers : s.carriers)
        {
            prior += std::lgamma(static_cast<double>(carriers.size()));
        }
        int combos = 1;
        for (int b = 0; b < num_blocks; ++b)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                combos *= c.genotyping_data.num_alleles[l];
            }
        }
        // Every clone with a carrier joins a family; while families are held
        // no clone is in one (-1).
        const bool families = c.families_active();
        const std::size_t min_carriers = 1;
        std::vector<int> shared;
        for (int b = 0; b < num_blocks; ++b)
        {
            if (s.carriers[b].size() >= min_carriers)
            {
                shared.push_back(b);
            }
        }
        std::vector<std::vector<int>> family_partitions(1);
        if (families)
        {
            family_partitions.clear();
            for (auto const &part : set_partitions(static_cast<int>(shared.size())))
            {
                std::vector<int> family(num_blocks, -1);
                for (std::size_t q = 0; q < shared.size(); ++q)
                {
                    family[shared[q]] = part[q];
                }
                family_partitions.push_back(family);
            }
        }
        s.founders.assign(num_blocks, std::vector<int>(num_loci, 0));
        std::vector<int> founders;
        for (int t = 0; t < combos; ++t)
        {
            int rem = t;
            double w = prior;
            for (int b = 0; b < num_blocks; ++b)
            {
                const int k = c.z[s.carriers[b][0]];
                for (int l = 0; l < num_loci; ++l)
                {
                    const int a = rem % c.genotyping_data.num_alleles[l];
                    rem /= c.genotyping_data.num_alleles[l];
                    s.founders[b][l] = a;
                    if (!families and !c.params.free_origin)
                    {
                        w += std::log(static_cast<double>(c.p[k][l][a]));
                    }
                }
            }
            for (int i = 0; i < num_samples; ++i)
            {
                for (int l = 0; l < num_loci; ++l)
                {
                    if (c.genotyping_data.is_missing(l, i))
                    {
                        continue;
                    }
                    founders.clear();
                    for (int b = 0; b < num_blocks; ++b)
                    {
                        auto const &cs = s.carriers[b];
                        if (std::find(cs.begin(), cs.end(), i) != cs.end())
                        {
                            founders.push_back(s.founders[b][l]);
                        }
                    }
                    w += c.sample_temp(i) * c.calc_transmission_process(
                                      c.latent_genotypes_new[l][i],
                                      c.p[c.z[i]][l], c.sample_law(i), founders);
                }
            }
            for (auto const &family : family_partitions)
            {
                if (c.params.free_origin)
                {
                    add_origins(s, family, families, w);
                    continue;
                }
                // A family's clones share a population.
                bool one_population = true;
                for (int b = 0; families and one_population and b < num_blocks; ++b)
                {
                    for (int b2 = 0; one_population and b2 < b; ++b2)
                    {
                        one_population = family[b] < 0 or family[b] != family[b2] or
                                         c.z[s.carriers[b][0]] ==
                                             c.z[s.carriers[b2][0]];
                    }
                }
                if (!one_population)
                {
                    continue;
                }
                s.family = family;
                each_descent(s, families, [&] {
                    const double wf = families ? w + family_log_weight(s) : w;
                    const std::string key = key_of(s);
                    log_weight[key].push_back(wf);
                    rep.emplace(key, s);
                    ++positioned_states;
                });
            }
        }
    }

    // With free origins: every origin of each family (or, while families
    // are held, of each clone), each 1 / D, and the state's weight with its
    // founders' table terms under those origins.
    void add_origins(State &s, std::vector<int> const &family, bool families,
                     double w)
    {
        const int num_blocks = static_cast<int>(s.carriers.size());
        const int sites = static_cast<int>(c.p.size());
        const int units =
            families ? (num_blocks == 0
                            ? 0
                            : *std::max_element(family.begin(), family.end()) + 1)
                     : num_blocks;
        int combos = 1;
        for (int u = 0; u < units; ++u)
        {
            combos *= sites;
        }
        s.family = family;
        if (!families)
        {
            s.family.clear();
        }
        for (int t = 0; t < combos; ++t)
        {
            int rem = t;
            std::vector<int> unit_origin(units);
            for (int u = 0; u < units; ++u)
            {
                unit_origin[u] = rem % sites;
                rem /= sites;
            }
            s.origin.assign(num_blocks, 0);
            double wf = w - units * std::log(static_cast<double>(sites));
            for (int b = 0; b < num_blocks; ++b)
            {
                s.origin[b] = unit_origin[families ? family[b] : b];
                if (!families)
                {
                    for (std::size_t l = 0; l < c.genotyping_data.num_loci; ++l)
                    {
                        wf += std::log(
                            static_cast<double>(c.p[s.origin[b]][l][s.founders[b][l]]));
                    }
                }
            }
            each_descent(s, families, [&] {
                const double with_families =
                    (families ? wf + family_log_weight(s) : wf) + outsider_log_weight(s);
                const std::string key = key_of(s);
                log_weight[key].push_back(with_families);
                rep.emplace(key, s);
                ++positioned_states;
            });
        }
        s.origin.clear();
    }

    // Every partition of n clones into families, in restricted-growth form.
    static std::vector<std::vector<int>> set_partitions(int n)
    {
        std::vector<std::vector<int>> out;
        std::vector<int> f(n, 0);
        const auto grow = [&](auto &&self, int pos, int blocks) -> void {
            if (pos == n)
            {
                out.push_back(f);
                return;
            }
            for (int g = 0; g <= blocks; ++g)
            {
                f[pos] = g;
                self(self, pos + 1, g == blocks ? blocks + 1 : blocks);
            }
        };
        grow(grow, 0, 0);
        return out;
    }

    // The families' terms: the Chinese restaurant process over the n clones
    // in the family process with concentration delta(n) = (n - 1)(1 - xi) /
    // xi (one partition for n <= 1), and at each locus each family's
    // founders with the group table summed out, the Dirichlet-multinomial
    // with concentration theta = (1 - F) / F, and a family of one's
    // founders from the table.
    // A clone in no family has its founders from the table.
    double family_log_weight(State const &s) const
    {
        const double theta = (1.0 - c.urn_law.drift) / c.urn_law.drift;
        const double xi = c.family_joining_rate;
        const int n = static_cast<int>(s.family.size());
        const int num_families =
            n == 0 ? 0 : *std::max_element(s.family.begin(), s.family.end()) + 1;
        const int num_shared = static_cast<int>(
            std::count_if(s.family.begin(), s.family.end(),
                          [](int f) { return f >= 0; }));
        double w = 0.0;
        if (num_shared >= 2)
        {
            const double delta = (num_shared - 1) * (1.0 - xi) / xi;
            w = num_families * std::log(delta) + std::lgamma(delta) -
                std::lgamma(delta + num_shared);
        }
        // Each clone's descent level, in the family process.
        for (int b = 0; b < n and !s.descent.empty(); ++b)
        {
            if (s.family[b] >= 0)
            {
                w += c.descent_log_prior(s.descent[b]);
            }
        }
        for (int b = 0; b < n; ++b)
        {
            if (s.family[b] >= 0)
            {
                continue;
            }
            const int k = s.origin.empty() ? c.z[s.carriers[b][0]] : s.origin[b];
            for (std::size_t l = 0; l < c.genotyping_data.num_loci; ++l)
            {
                w += std::log(static_cast<double>(c.p[k][l][s.founders[b][l]]));
            }
        }
        for (int g = 0; g < num_families; ++g)
        {
            const int size = static_cast<int>(
                std::count(s.family.begin(), s.family.end(), g));
            w += std::lgamma(static_cast<double>(size));
            // With outcrosses (ADR-0017, step 8), the blocks of the family's
            // n partial members, a Chinese restaurant process at theta =
            // outcross_concentration:
            //   theta^blocks prod_blocks (size - 1)! / prod_(i < n) (theta + i).
            if (!s.outcross.empty())
            {
                const double theta = c.params.outcross_concentration;
                int partial_members = 0;
                int blocks = 0;
                std::map<int, int> block_size;
                for (int b = 0; b < n; ++b)
                {
                    if (s.family[b] != g or s.descent[b] == 0)
                    {
                        continue;
                    }
                    ++partial_members;
                    if (s.outcross[b] == 0)
                    {
                        ++blocks;
                    }
                    else
                    {
                        ++block_size[s.outcross[b]];
                    }
                }
                blocks += static_cast<int>(block_size.size());
                w += blocks * std::log(theta);
                for (auto const &kv : block_size)
                {
                    w += std::lgamma(static_cast<double>(kv.second));
                }
                for (int i = 0; i < partial_members; ++i)
                {
                    w -= std::log(theta + i);
                }
            }
            int k = -1;
            int likeness = -1;
            for (int b = 0; b < n; ++b)
            {
                if (s.family[b] == g)
                {
                    k = s.origin.empty() ? c.z[s.carriers[b][0]] : s.origin[b];
                    likeness = s.likeness.empty() ? -1 : s.likeness[b];
                }
            }
            // Its parent likeness's prior, where the law reads it, and its
            // clones' sides'.
            if (likeness >= 0)
            {
                w += c.likeness_point_log_prior_[likeness];
            }
            w += side_log_weight(s, g);
            for (std::size_t l = 0; l < c.genotyping_data.num_loci; ++l)
            {
                auto const &table = c.p[k][l];
                // The parent law, through the chain's law (its mass is
                // tested against enumeration in test-parent-law).
                if (c.urn_law.parents > 0)
                {
                    // With descent shares (ADR-0017, step 6) each clone's
                    // share; a member's other alleles are drawn from the
                    // family's origin's table, a partial member's from its
                    // outsider origin's with two origins (parent law,
                    // second version, (a)), for one clone alone too. With
                    // outcrosses each clone's block: an outcross's clones
                    // pass their block's id and a share of NaN, as the law
                    // must not read their levels; their other alleles' mass
                    // is a partial member's.
                    std::vector<int> founders;
                    std::vector<double> shares;
                    std::vector<double> fresh;
                    std::vector<int> crosses;
                    std::vector<int> sides;
                    bool crossed = false;
                    bool partial = false;
                    bool sided = false;
                    double total = 0.0;
                    for (const float pa : table)
                    {
                        total += pa;
                    }
                    for (int b = 0; b < n; ++b)
                    {
                        if (s.family[b] != g)
                        {
                            continue;
                        }
                        const int a = s.founders[b][l];
                        founders.push_back(a);
                        if (!s.side.empty())
                        {
                            sides.push_back(std::max(s.side[b], 0));
                            sided = sided or s.side[b] > 0;
                        }
                        if (!s.descent.empty())
                        {
                            const int level = s.descent[b];
                            shares.push_back(level == 0 ? 1.0 - c.urn_law.mismatch
                                                        : c.descent_grid_share(level));
                            if (level != 0 and !s.outsider.empty() and s.outsider[b] >= 0)
                            {
                                auto const &outside = c.p[s.outsider[b]][l];
                                double outside_total = 0.0;
                                for (const float pa : outside)
                                {
                                    outside_total += pa;
                                }
                                fresh.push_back(outside[a] / outside_total);
                            }
                            else
                            {
                                fresh.push_back(table[a] / total);
                            }
                            partial = partial or level != 0;
                        }
                        if (!s.outcross.empty())
                        {
                            crosses.push_back(s.outcross[b]);
                            if (s.outcross[b] > 0)
                            {
                                crossed = true;
                                shares.back() = std::numeric_limits<double>::quiet_NaN();
                            }
                        }
                    }
                    // With two parents, the family's parent likeness.
                    const double h = likeness >= 0 ? c.likeness_points_[likeness] : 0.0;
                    w += c.urn_law.collapsed_log_mass(table, founders, nullptr,
                                                      partial ? &shares : nullptr,
                                                      partial ? &fresh : nullptr,
                                                      crossed ? &crosses : nullptr, h,
                                                      sided ? &sides : nullptr);
                    continue;
                }
                std::vector<int> counts(table.size(), 0);
                for (int b = 0; b < n; ++b)
                {
                    if (s.family[b] == g)
                    {
                        ++counts[s.founders[b][l]];
                    }
                }
                if (size == 1)
                {
                    const int a = static_cast<int>(
                        std::max_element(counts.begin(), counts.end()) -
                        counts.begin());
                    w += std::log(static_cast<double>(table[a]));
                    continue;
                }
                double shape = 0.0;
                for (std::size_t a = 0; a < table.size(); ++a)
                {
                    const double alpha = theta * table[a];
                    shape += alpha;
                    w += std::lgamma(alpha + counts[a]) - std::lgamma(alpha);
                }
                w += std::lgamma(shape) - std::lgamma(shape + size);
            }
        }
        return w;
    }

    Chain &c;
    std::vector<int> slot_sample;
    std::vector<int> assign;
    std::map<std::string, std::vector<double>> log_weight;
    std::map<std::string, State> rep;
};

/// The clone moves against the exact posterior over the clone state, on a
/// tiny chain built from run_mcmc's argument list with its COI, labels and
/// latent genotypes set as given and everything else fixed (rho, gamma
/// and eta as given, the tables as initialised). The posterior is
/// enumerated from the positioned model (slots filled with rho, the
/// Chinese restaurant process over filled slots, at most one slot of a
/// sample per clone, founders from the table, the founder-aware
/// transmission terms), then positions are forgotten. With clone families,
/// every partition of the clones into families is enumerated too (the
/// Chinese restaurant process over the n clones with a carrier with
/// delta(n) = (n - 1)(1 - xi) / xi, F and xi as given), and the founders'
/// table term is the families': each family's founders take the
/// Dirichlet-multinomial with the group drift F = `group_drift`, the group
/// tables summed out as the clone moves sum them out. `draws` times, an exact draw goes
/// into the chain, `move` ("slots", "founders", "families", "split_merge"
/// for the clone split-merge, "kin" for the kin moves, "both" for the
/// first two, "all" for the four clone moves in the sweep's order, or
/// "sweep" for those and the kin moves) runs once, and the state it
/// leaves is counted: a kernel that keeps the
/// posterior leaves exact draws, so the counts are multinomial with the
/// enumerated probabilities. Several moves are run one after another on
/// one enumeration, `draws` each, and `count`, `outside`, `moved` and
/// `drift` are then lists by move. With descent shares every clone's
/// level is enumerated, and with outcrosses every partition of each
/// family's partial members into blocks (ADR-0017, steps 6 and 8);
/// `outcross_clones` gives each state's clones in a block of two or more,
/// `outcross_beside` whether a family holds an outcross beside another
/// clone, `absorbable` the families of two or more members beside another
/// family and `releasable` the outcrosses beside another clone of their
/// family (the outcross exchange's choices); "outcross" runs the outcross exchange, whose
/// attempts and acceptances by direction are in `exchange`.
/// `latent` is [sample][locus] of 0-based
/// alleles, `z` 0-based. With `shuffle_ids` false each draw keeps the ids
/// of its state's own order (see ChainProbe::set_chain_state). With
/// `hold_families`, families are held as in clone formation: the posterior
/// is clone sharing alone's, and the moves must keep it with every clone in
/// no family.
// [[Rcpp::export]]
Rcpp::List clone_slot_probe(Rcpp::List args, Rcpp::IntegerVector coi,
                            Rcpp::IntegerVector z, Rcpp::List latent,
                            double rho, double gamma, double eta, int draws,
                            Rcpp::CharacterVector move, double xi = 0.5,
                            bool shuffle_ids = true, bool hold_families = false,
                            double group_drift = 0.5,
                            Rcpp::NumericVector likeness = Rcpp::NumericVector::create(0.4),
                            Rcpp::NumericVector likeness_prior =
                                Rcpp::NumericVector::create(1.0),
                            double member_side = 0.3, double partial_side = 0.5)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_sharing)
    {
        Rcpp::stop("the probe needs clone_sharing = TRUE");
    }
    // Each move's flags: slots, founders, families, split_merge, kin,
    // outcross. "sweep" is every clone move, the kin moves too; "kin" the
    // kin moves alone (update_kin_tables, which needs kin_table_moves), a
    // few attempts a draw; "outcross" the outcross exchange alone
    // (update_outcross_exchange, which needs outcross), which "all" and
    // "sweep" run too when outcross is on.
    struct Kernel
    {
        bool slots, founders, families, split_merge, kin, outcross, outsiders, likeness,
            sides, status, phase;
    };
    std::vector<Kernel> kernels;
    for (const auto &name : move)
    {
        const std::string m = Rcpp::as<std::string>(name);
        const bool every = m == "all" or m == "sweep";
        const Kernel k{m == "slots" or m == "both" or every,
                       m == "founders" or m == "both" or every,
                       m == "families" or every,
                       m == "split_merge" or every,
                       m == "kin" or m == "sweep",
                       m == "outcross" or (every and params.outcross),
                       m == "outsiders" or every,
                       m == "likeness" or every,
                       m == "sides" or every,
                       m == "status" or (every and !params.outcross),
                       m == "phase" or every};
        if (k.kin and !params.kin_table_moves)
        {
            Rcpp::stop("the kin moves need kin_table_moves = TRUE");
        }
        if (m == "outcross" and !params.outcross)
        {
            Rcpp::stop("the outcross exchange needs outcross = TRUE");
        }
        if (!k.slots and !k.founders and !k.families and !k.split_merge and !k.kin and
            !k.outcross and !k.outsiders and !k.likeness and !k.sides and !k.status and
            !k.phase)
        {
            Rcpp::stop(
                "move must be \"slots\", \"founders\", \"families\", "
                "\"split_merge\", \"kin\", \"outcross\", \"outsiders\", "
                "\"likeness\", \"sides\", \"status\", \"phase\", \"both\", \"all\" or "
                "\"sweep\"");
        }
        if ((k.families or k.split_merge) and !params.clone_families)
        {
            Rcpp::stop("the family moves need clone_families = TRUE");
        }
        kernels.push_back(k);
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &c = mcmc.chains[0];
    ChainProbe probe(c);
    probe.set_clone_scenario(coi, z, latent, rho, gamma, eta, group_drift, xi);
    ChainProbe::set_likeness_points(c, likeness, likeness_prior);
    c.member_side_rate = static_cast<float>(member_side);
    c.partial_side_rate = static_cast<float>(partial_side);
    if (hold_families)
    {
        c.hold_families();
    }
    using Enumeration = ChainProbe::CloneStateEnumeration;

    Enumeration exact(c);
    const int num_keys = static_cast<int>(exact.keys.size());

    // The joint the sampler scores against the enumeration: a state's
    // joint is its positioned weight times the permutations of identical
    // clones, so the difference is one constant over states.
    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (int q = 0; q < num_keys; ++q)
    {
        exact.set_chain_state(exact.states[q]);
        const double d = ChainProbe::fresh(c) - Enumeration::unread_log_prior(c) -
                         Enumeration::log_automorphisms(exact.states[q]) -
                         exact.log_marginal[q];
        lo = std::min(lo, d);
        hi = std::max(hi, d);
    }

    // Each state's clones in an outcross (a block of two or more), and
    // whether a family holds an outcross beside another clone, where the
    // law weighs the outcross against the family's other founders.
    std::vector<int> outcross_clones(num_keys, 0);
    std::vector<int> outcross_beside(num_keys, 0);
    // And the outcross exchange's choices: the families of two or more
    // members beside another family, which it may absorb (the probe's
    // settings have free origins or one population, so any other family
    // will do), and the outcrosses beside another clone of their family,
    // which it may release.
    std::vector<int> absorbable(num_keys, 0);
    std::vector<int> releasable(num_keys, 0);
    for (int q = 0; q < num_keys; ++q)
    {
        auto const &st = exact.states[q];
        if (!st.descent.empty())
        {
            std::map<int, int> size;
            std::map<int, int> partial;
            std::map<std::pair<int, int>, int> block;
            for (std::size_t b = 0; b < st.family.size(); ++b)
            {
                if (st.family[b] >= 0)
                {
                    ++size[st.family[b]];
                    partial[st.family[b]] += st.descent[b] != 0;
                    if (!st.outcross.empty() and st.outcross[b] > 0)
                    {
                        ++block[{st.family[b], st.outcross[b]}];
                    }
                }
            }
            for (auto const &[g, n] : size)
            {
                absorbable[q] += n >= 2 and partial[g] == 0 and size.size() >= 2;
            }
            for (auto const &[gb, n] : block)
            {
                releasable[q] += n < size[gb.first];
            }
        }
        for (std::size_t b = 0; b < st.outcross.size(); ++b)
        {
            outcross_clones[q] += st.outcross[b] > 0;
            for (std::size_t b2 = 0; st.outcross[b] > 0 and b2 < st.outcross.size(); ++b2)
            {
                outcross_beside[q] = outcross_beside[q] or
                                     (st.family[b2] == st.family[b] and
                                      st.outcross[b2] != st.outcross[b]);
            }
        }
    }

    std::vector<double> cumulative(num_keys);
    std::partial_sum(exact.prob.begin(), exact.prob.end(), cumulative.begin());
    std::map<std::string, int> index;
    for (int q = 0; q < num_keys; ++q)
    {
        index[exact.keys[q]] = q;
    }
    Rcpp::List count_of;
    Rcpp::List outside_of;
    Rcpp::List moved_of;
    Rcpp::List drift_of;
    Rcpp::List exchange_of;
    for (std::size_t m = 0; m < kernels.size(); ++m)
    {
        auto const &k = kernels[m];
        const int exchange_before[4] = {c.outcross_absorb_attempt, c.outcross_absorb_accept,
                                        c.outcross_release_attempt,
                                        c.outcross_release_accept};
        std::vector<int> counts(num_keys, 0);
        int outside = 0;
        // Draws the moves changed, so that a move that never fires cannot
        // pass.
        int moved = 0;
        double drift = 0.0;
        for (int d = 0; d < draws; ++d)
        {
            const double u = probe.sample_unif() * cumulative.back();
            const int q = std::min(
                static_cast<int>(
                    std::upper_bound(cumulative.begin(), cumulative.end(), u) -
                    cumulative.begin()),
                num_keys - 1);
            exact.set_chain_state(exact.states[q], shuffle_ids);
            probe.run_clone_moves(k.slots, k.families, k.split_merge, k.founders, d, k.kin,
                                  k.outcross, k.outsiders, k.likeness, k.sides, k.status,
                                  k.phase);
            if (d % 500 == 0)
            {
                drift = std::max(drift, probe.drift_from_fresh());
            }
            const std::string left = Enumeration::key_of(exact.chain_state());
            moved += left != exact.keys[q];
            const auto at = index.find(left);
            if (at == index.end())
            {
                ++outside;
            }
            else
            {
                ++counts[at->second];
            }
        }
        const std::string name = Rcpp::as<std::string>(move[m]);
        count_of[name] = counts;
        outside_of[name] = outside;
        moved_of[name] = moved;
        drift_of[name] = drift;
        exchange_of[name] = Rcpp::IntegerVector::create(
            Rcpp::Named("absorb_attempt") = c.outcross_absorb_attempt - exchange_before[0],
            Rcpp::Named("absorb_accept") = c.outcross_absorb_accept - exchange_before[1],
            Rcpp::Named("release_attempt") = c.outcross_release_attempt - exchange_before[2],
            Rcpp::Named("release_accept") = c.outcross_release_accept - exchange_before[3]);
    }

    // One move: its counts as vectors; several: lists by move.
    const bool one = kernels.size() == 1;
    return Rcpp::List::create(
        Rcpp::Named("key") = exact.keys, Rcpp::Named("prob") = exact.prob,
        Rcpp::Named("count") = one ? count_of[0] : SEXP(count_of),
        Rcpp::Named("outside") = one ? outside_of[0] : SEXP(outside_of),
        Rcpp::Named("moved") = one ? moved_of[0] : SEXP(moved_of),
        Rcpp::Named("positioned_states") = exact.positioned_states,
        Rcpp::Named("joint_spread") = hi - lo,
        Rcpp::Named("drift") = one ? drift_of[0] : SEXP(drift_of),
        Rcpp::Named("outcross_clones") = outcross_clones,
        Rcpp::Named("outcross_beside") = outcross_beside,
        Rcpp::Named("absorbable") = absorbable, Rcpp::Named("releasable") = releasable,
        Rcpp::Named("exchange") = one ? exchange_of[0] : SEXP(exchange_of));
}

/// The group-label move against the exact conditional of one group's
/// population and founders, on a tiny chain built from run_mcmc's argument
/// list with its COI, labels, latent genotypes, the clones each sample
/// carries (`carried`, [sample] of 0-based clone ids) and, with clone
/// families, each clone's family (`family`, 0-based) and each
/// population's tables (`tables`, [population][locus]) set as given, and
/// everything else fixed (eta and the group drift F = `group_drift` as
/// given, the weights as initialised). The clones must form one group. Every population and
/// every founder of every clone at every locus is enumerated with the
/// joint rescored from scratch; the move's conditional does not depend on
/// the group's current population or founders, so each of `draws` runs of
/// it is an exact draw, and the counts of the states it leaves are
/// multinomial with the enumerated probabilities.
///
/// With clone families the enumerated conditional has the group tables
/// summed out, and the move, which draws
/// the tables from their conditional (Chain::update_group_tables) and then
/// takes a Metropolis-Hastings step given them, depends on the state it
/// starts from: each run starts from an exact draw of the population and
/// founders, so that a move that keeps the joint leaves exact draws of the
/// population and founders. `group_table` is
/// the mean of the drawn group table of the first family of two or more
/// clones at the first locus and allele, and `group_table_expected` the
/// mean of its conditional mean, (theta p_a + n_a) / (theta + n), over the
/// draws; `group_table_sd` the drawn values' standard deviation.
// [[Rcpp::export]]
Rcpp::List group_label_probe(Rcpp::List args, Rcpp::IntegerVector coi,
                             Rcpp::IntegerVector z, Rcpp::List latent,
                             Rcpp::List carried, Rcpp::IntegerVector family,
                             Rcpp::List tables, double eta, int draws,
                             double group_drift = 0.5)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_sharing or params.num_populations < 2)
    {
        Rcpp::stop("the probe needs clone_sharing = TRUE and num_populations > 1");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &c = mcmc.chains[0];
    ChainProbe probe(c);
    probe.set_clone_scenario(coi, z, latent, c.clone_fill_rate,
                             c.clone_concentration, eta, group_drift,
                             c.family_joining_rate);
    for (int k = 0; k < params.num_populations; ++k)
    {
        Rcpp::List by_locus = tables[k];
        for (int l = 0; l < static_cast<int>(by_locus.size()); ++l)
        {
            Rcpp::NumericVector table = by_locus[l];
            c.p[k][l].assign(table.begin(), table.end());
        }
    }
    return probe.group_label_draws(carried, family, draws);
}

Rcpp::List ChainProbe::group_label_draws(Rcpp::List carried,
                                         Rcpp::IntegerVector family, int draws)
{
    const Parameters &params = c.params;
    const int num_clones = family.size();
    const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
    c.carried_clones.assign(c.z.size(), {});
    for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
    {
        Rcpp::IntegerVector held = carried[i];
        c.carried_clones[i].assign(held.begin(), held.end());
    }
    c.clone_founders.assign(num_clones, std::vector<int>(num_loci, 0));
    if (params.clone_families)
    {
        c.clone_family.assign(family.begin(), family.end());
        c.family_clones.assign(*std::max_element(family.begin(), family.end()) + 1, 0);
    }
    c.initialize_likelihood();
    const auto groups = c.find_clone_groups();
    if (groups.size() != 1 or static_cast<int>(groups[0].clones.size()) != num_clones)
    {
        Rcpp::stop("the clones must form one group");
    }
    const auto group = groups[0];

    // Every population and joint founder state, its key and fresh joint.
    int founder_states = 1;
    for (int l = 0; l < num_loci; ++l)
    {
        for (int q = 0; q < num_clones; ++q)
        {
            founder_states *= c.genotyping_data.num_alleles[l];
        }
    }
    const auto key_of = [&](Chain const &chain) {
        std::string res = std::to_string(chain.z[group.samples[0]]);
        for (int q = 0; q < num_clones; ++q)
        {
            res += ":";
            for (int l = 0; l < num_loci; ++l)
            {
                res += std::to_string(chain.clone_founders[q][l]);
            }
        }
        return res;
    };
    std::vector<std::string> keys;
    std::vector<double> log_weight;
    std::vector<int> population_of;
    std::vector<std::vector<std::vector<int>>> founders_of;
    Chain copy = c;
    for (int k = 0; k < params.num_populations; ++k)
    {
        for (const int i : group.samples)
        {
            copy.z[i] = k;
        }
        for (int t = 0; t < founder_states; ++t)
        {
            int rem = t;
            for (int l = 0; l < num_loci; ++l)
            {
                for (int q = 0; q < num_clones; ++q)
                {
                    copy.clone_founders[q][l] = rem % c.genotyping_data.num_alleles[l];
                    rem /= c.genotyping_data.num_alleles[l];
                }
            }
            keys.push_back(key_of(copy));
            log_weight.push_back(ChainProbe::fresh(copy));
            population_of.push_back(k);
            founders_of.push_back(copy.clone_founders);
        }
    }
    const double mx = *std::max_element(log_weight.begin(), log_weight.end());
    double total = 0.0;
    for (const double v : log_weight)
    {
        total += std::exp(v - mx);
    }
    std::vector<double> prob(keys.size());
    std::map<std::string, int> index;
    for (std::size_t q = 0; q < keys.size(); ++q)
    {
        prob[q] = std::exp(log_weight[q] - mx) / total;
        index[keys[q]] = static_cast<int>(q);
    }

    std::vector<int> counts(keys.size(), 0);
    int outside = 0;
    double drift = 0.0;
    const int capped_before = c.clone_group_capped;
    const int moves_before = c.clone_group_moves;
    const bool urn = params.clone_families;
    std::vector<double> cumulative(prob.size());
    std::partial_sum(prob.begin(), prob.end(), cumulative.begin());
    int watched = -1;
    for (int f = 0; urn and f < static_cast<int>(c.family_clones.size()); ++f)
    {
        if (c.family_clones[f] >= 2)
        {
            watched = f;
            break;
        }
    }
    double table_sum = 0.0;
    double table_sq = 0.0;
    double expected_sum = 0.0;
    for (int d = 0; d < draws; ++d)
    {
        if (urn)
        {
            const double u = c.sampler.sample_unif() * cumulative.back();
            const int q = std::min(
                static_cast<int>(std::upper_bound(cumulative.begin(), cumulative.end(), u) -
                                 cumulative.begin()),
                static_cast<int>(keys.size()) - 1);
            for (const int i : group.samples)
            {
                c.z[i] = population_of[q];
            }
            c.clone_founders = founders_of[q];
            c.urn_law.held = false;
            c.index_samples_by_population();
            c.initialize_likelihood();
            c.update_group_tables(d);
            if (watched >= 0)
            {
                const int k = population_of[q];
                const double theta = (1.0 - c.urn_law.drift) / c.urn_law.drift;
                auto const &table = c.p[k][0];
                const double total =
                    std::accumulate(table.begin(), table.end(), 0.0);
                int n = 0;
                int n_first = 0;
                for (int b = 0; b < num_clones; ++b)
                {
                    if (c.clone_family[b] == watched)
                    {
                        ++n;
                        n_first += c.clone_founders[b][0] == 0;
                    }
                }
                const double v = std::exp(c.urn_law.log_tables[watched][0][0]);
                table_sum += v;
                table_sq += v * v;
                expected_sum += (theta * table[0] + n_first) / (theta * total + n);
            }
        }
        c.update_clone_groups(d);
        if (d % 500 == 0)
        {
            drift = std::max(drift, drift_from_fresh());
        }
        const auto at = index.find(key_of(c));
        if (at == index.end() or !carriers_share_labels())
        {
            ++outside;
        }
        else
        {
            ++counts[at->second];
        }
    }
    const double mean = table_sum / draws;
    return Rcpp::List::create(
        Rcpp::Named("key") = keys, Rcpp::Named("prob") = prob,
        Rcpp::Named("count") = counts, Rcpp::Named("outside") = outside,
        Rcpp::Named("capped") = c.clone_group_capped - capped_before,
        Rcpp::Named("moves") = c.clone_group_moves - moves_before,
        Rcpp::Named("drift") = drift,
        Rcpp::Named("group_table") = watched >= 0 ? mean : NA_REAL,
        Rcpp::Named("group_table_expected") =
            watched >= 0 ? expected_sum / draws : NA_REAL,
        Rcpp::Named("group_table_sd") =
            watched >= 0 ? std::sqrt(std::max(0.0, table_sq / draws - mean * mean))
                         : NA_REAL);
}

/// The exact joint of every sample's COI, its latent genotypes and the
/// clone state on a tiny chain (see coi_slot_probe), at the chain's
/// temperature and tempered samples.
class ChainProbe::CoiStateEnumeration
{
   public:
    using Enumeration = CloneStateEnumeration;

    explicit CoiStateEnumeration(Chain &chain)
        : c(chain),
          num_samples(static_cast<int>(chain.z.size())),
          num_loci(static_cast<int>(chain.genotyping_data.num_loci))
    {
        options.resize(num_samples);
        for (int i = 0; i < num_samples; ++i)
        {
            for (int m = 1; m <= c.params.max_coi; ++m)
            {
                std::vector<std::vector<std::vector<int>>> per_locus(num_loci);
                for (int l = 0; l < num_loci; ++l)
                {
                    if (c.genotyping_data.is_missing(l, i))
                    {
                        per_locus[l].push_back(c.latent_genotypes_new[l][i]);
                        continue;
                    }
                    const int num_alleles = c.genotyping_data.num_alleles[l];
                    for (int mask = 1; mask < (1 << num_alleles); ++mask)
                    {
                        std::vector<int> latent;
                        for (int a = 0; a < num_alleles; ++a)
                        {
                            if (mask & (1 << a))
                            {
                                latent.push_back(a);
                            }
                        }
                        if (static_cast<int>(latent.size()) <= m)
                        {
                            per_locus[l].push_back(latent);
                        }
                    }
                }
                std::vector<int> at(num_loci, 0);
                while (true)
                {
                    SampleState s{m, {}};
                    for (int l = 0; l < num_loci; ++l)
                    {
                        s.latent.push_back(per_locus[l][at[l]]);
                    }
                    options[i].push_back(s);
                    int l = 0;
                    while (l < num_loci and ++at[l] == static_cast<int>(per_locus[l].size()))
                    {
                        at[l++] = 0;
                    }
                    if (l == num_loci)
                    {
                        break;
                    }
                }
            }
        }
        // Every (COI, latent genotypes) of every sample, and under each the
        // clone states enumerated as clone_slot_probe does: the joint is the
        // clone enumeration's weight (slots, Chinese restaurant processes,
        // founders, transmission terms) times each sample's COI prior and
        // observation terms.
        std::vector<int> pick(num_samples, 0);
        while (true)
        {
            set_samples(pick);
            double base = 0.0;
            for (int i = 0; i < num_samples; ++i)
            {
                base += c.sampler.get_coi_log_prior(c.m[i], c.coi_mean(i));
                for (int l = 0; l < num_loci; ++l)
                {
                    if (!c.genotyping_data.is_missing(l, i))
                    {
                        // Observation terms are heated with the sample's
                        // likelihood, or stay at 1 with transmission tempering.
                        base += (c.transmission_tempered() ? 1.0 : c.sample_temp(i)) *
                                c.obs_log_likelihood(i, l, c.latent_genotypes_new[l][i]);
                    }
                }
            }
            auto exact = std::make_unique<Enumeration>(c);
            const std::string prefix = sample_key();
            for (std::size_t q = 0; q < exact->keys.size(); ++q)
            {
                keys.push_back(prefix + exact->keys[q]);
                log_weight.push_back(base + exact->log_marginal[q]);
                picks.push_back(pick);
                clone_states.push_back(exact->states[q]);
            }
            setter = std::move(exact);
            int i = 0;
            while (i < num_samples and ++pick[i] == static_cast<int>(options[i].size()))
            {
                pick[i++] = 0;
            }
            if (i == num_samples)
            {
                break;
            }
        }
        const int num_keys = static_cast<int>(keys.size());
        const double peak = *std::max_element(log_weight.begin(), log_weight.end());
        prob.resize(num_keys);
        double total = 0.0;
        for (int q = 0; q < num_keys; ++q)
        {
            prob[q] = std::exp(log_weight[q] - peak);
            total += prob[q];
        }
        for (auto &p : prob)
        {
            p /= total;
        }
        cumulative.resize(num_keys);
        std::partial_sum(prob.begin(), prob.end(), cumulative.begin());
        for (int q = 0; q < num_keys; ++q)
        {
            index[keys[q]] = q;
        }
    }

    /// Put state q in the chain.
    void put(int q, bool shuffle_ids)
    {
        set_samples(picks[q]);
        setter->set_chain_state(clone_states[q], shuffle_ids);
    }
    /// The state a uniform draw u in [0, 1) picks.
    int pick_state(double u) const
    {
        return std::min(
            static_cast<int>(std::upper_bound(cumulative.begin(), cumulative.end(),
                                              u * cumulative.back()) -
                             cumulative.begin()),
            static_cast<int>(keys.size()) - 1);
    }
    /// The key of the chain's state.
    std::string key() const
    {
        return sample_key() + Enumeration::key_of(setter->chain_state());
    }
    /// The index of the chain's state, -1 outside the enumeration.
    int index_of_chain_state() const
    {
        const auto at = index.find(key());
        return at == index.end() ? -1 : at->second;
    }

    std::vector<std::string> keys;
    std::vector<double> log_weight;
    std::vector<double> prob;
    std::vector<Enumeration::State> clone_states;

   private:
    // What each sample can take: a COI and, at each observed locus, a
    // latent genotype of 1 to COI alleles (a missing locus keeps its own).
    struct SampleState
    {
        int coi;
        std::vector<std::vector<int>> latent;
    };

    void set_samples(std::vector<int> const &pick)
    {
        for (int i = 0; i < num_samples; ++i)
        {
            auto const &s = options[i][pick[i]];
            c.m[i] = s.coi;
            for (int l = 0; l < num_loci; ++l)
            {
                c.latent_genotypes_new[l][i] = s.latent[l];
                c.latent_genotypes_old[l][i] = s.latent[l];
            }
        }
    }
    std::string sample_key() const
    {
        std::string res;
        for (int i = 0; i < num_samples; ++i)
        {
            res += "m" + std::to_string(c.m[i]);
            for (int l = 0; l < num_loci; ++l)
            {
                auto latent = c.latent_genotypes_new[l][i];
                std::sort(latent.begin(), latent.end());
                res += "/";
                for (const int a : latent)
                {
                    res += std::to_string(a);
                }
            }
            res += " ";
        }
        return res + "# ";
    }

    Chain &c;
    int num_samples;
    int num_loci;
    std::vector<std::vector<SampleState>> options;
    std::vector<std::vector<int>> picks;
    std::unique_ptr<Enumeration> setter;
    std::vector<double> cumulative;
    std::map<std::string, int> index;
};

Rcpp::List ChainProbe::coi_state_draws(int draws, std::vector<std::string> const &moves)
{
    const auto runs = [&](const char *move) {
        return std::find(moves.begin(), moves.end(), move) != moves.end();
    };
    CoiStateEnumeration exact(c);
    const int num_keys = static_cast<int>(exact.keys.size());

    // The sampler's joint against the enumeration, over the states that
    // carry 1e-6 of the mass or more.
    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (int q = 0; q < num_keys; ++q)
    {
        if (exact.prob[q] < 1e-6)
        {
            continue;
        }
        exact.put(q, false);
        const double d = fresh(c) -
                         CloneStateEnumeration::log_automorphisms(exact.clone_states[q]) -
                         exact.log_weight[q];
        lo = std::min(lo, d);
        hi = std::max(hi, d);
    }

    std::vector<int> counts(num_keys, 0);
    int outside = 0;
    int moved = 0;
    double drift = 0.0;
    for (int d = 0; d < draws; ++d)
    {
        const int q = exact.pick_state(sample_unif());
        exact.put(q, true);
        if (runs("latent"))
        {
            c.update_latent_genotypes(d);
        }
        if (runs("m"))
        {
            c.update_m(d);
        }
        run_clone_moves(runs("slots"), runs("families"), runs("split_merge"),
                        runs("founders"), d);
        if (d % 500 == 0)
        {
            drift = std::max(drift, drift_from_fresh());
        }
        const int left = exact.index_of_chain_state();
        moved += left != q;
        if (left < 0)
        {
            ++outside;
        }
        else
        {
            ++counts[left];
        }
    }
    return Rcpp::List::create(
        Rcpp::Named("key") = exact.keys, Rcpp::Named("prob") = exact.prob,
        Rcpp::Named("count") = counts, Rcpp::Named("outside") = outside,
        Rcpp::Named("moved") = moved, Rcpp::Named("joint_spread") = hi - lo,
        Rcpp::Named("drift") = drift);
}

namespace
{
/// coi_slot_probe's scenario on chain `c`: its labels `z`, rho, gamma, eta,
/// xi and the group drift as given, each sample's COI and latent genotypes
/// as initialised, and the COI rate as given when positive.
void set_coi_scenario(Chain &c, Rcpp::IntegerVector z, double rho, double gamma,
                      double eta, double xi, double group_drift, double coi_rate)
{
    const int num_samples = static_cast<int>(c.z.size());
    const std::size_t num_loci = c.latent_genotypes_new.size();
    Rcpp::IntegerVector coi(num_samples, 1);
    Rcpp::List latent(num_samples);
    for (int i = 0; i < num_samples; ++i)
    {
        Rcpp::List by_locus(num_loci);
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            by_locus[l] = Rcpp::wrap(c.latent_genotypes_new[l][i]);
        }
        latent[i] = by_locus;
        coi[i] = c.m[i];
    }
    ChainProbe(c).set_clone_scenario(coi, z, latent, rho, gamma, eta, group_drift, xi);
    if (coi_rate > 0.0)
    {
        c.mean_coi.assign(c.mean_coi.size(), static_cast<float>(coi_rate));
    }
}
}  // namespace

/// The COI and latent-genotype moves with the clone moves, against the
/// exact joint of every sample's COI, its latent genotypes and the clone
/// state, on a tiny chain built from run_mcmc's argument list with its
/// labels as given, rho, gamma and eta (and the group drift F and xi with
/// clone families) as given, the COI rate as given when positive,
/// and the tables and error rates as initialised. COI runs from 1 to the arguments' max_coi and each
/// observed latent genotype over every set of 1 to COI alleles; under each,
/// the clone state is enumerated as clone_slot_probe enumerates it, and
/// the joint adds the COI prior and the observation terms. `moves` names
/// what runs once on each of `draws` exact draws, in the sweep's order:
/// "latent" (update_latent_genotypes), "m" (update_m), then "slots",
/// "families", "split_merge", "founders". The counts of the states left
/// are multinomial with the enumerated probabilities when the moves keep
/// the joint. update_samples moves the error rates too, which the
/// enumeration holds fixed, so it is not offered.
// [[Rcpp::export]]
Rcpp::List coi_slot_probe(Rcpp::List args, Rcpp::IntegerVector z, double rho,
                          double gamma, double eta, int draws,
                          std::vector<std::string> moves, double xi = 0.5,
                          double group_drift = 0.5, double coi_rate = 0.0)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_sharing)
    {
        Rcpp::stop("the probe needs clone_sharing = TRUE");
    }
    for (auto const &move : moves)
    {
        if (move != "latent" and move != "m" and move != "slots" and
            move != "families" and move != "split_merge" and move != "founders")
        {
            Rcpp::stop("unknown move \"" + move + "\"");
        }
        if ((move == "families" or move == "split_merge") and !params.clone_families)
        {
            Rcpp::stop("the family moves need clone_families = TRUE");
        }
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &c = mcmc.chains[0];
    set_coi_scenario(c, z, rho, gamma, eta, xi, group_drift, coi_rate);
    // With two parents every parent likeness held, as clone_slot_probe's
    // default holds it.
    ChainProbe::set_likeness_points(c, Rcpp::NumericVector::create(0.4),
                                    Rcpp::NumericVector::create(1.0));
    return ChainProbe(c).coi_state_draws(draws, moves);
}

/// The swap between two rungs (MCMC::swap_chains) against the exact joint
/// of COI, latent genotypes and the clone state at each, set up as
/// coi_slot_probe sets it, with `args`' two temperatures (`pt_chains`) and
/// tempered samples. As swap_probe, but the observation terms vary between
/// the states, so that a swap reading the wrong part of the tempered
/// samples' likelihood goes red. Each of `draws` rounds puts an exact draw
/// of each rung's joint in its chain and swaps once.
// [[Rcpp::export]]
Rcpp::List coi_swap_probe(Rcpp::List args, Rcpp::IntegerVector z, double rho,
                          double gamma, double eta, int draws, double xi = 0.5,
                          double group_drift = 0.5, double coi_rate = 0.0)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_sharing or params.pt_chains.size() != 2)
    {
        Rcpp::stop("the probe needs clone_sharing = TRUE and two temperatures");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    using Enumeration = ChainProbe::CoiStateEnumeration;
    set_coi_scenario(mcmc.chains[0], z, rho, gamma, eta, xi, group_drift, coi_rate);
    mcmc.chains[1] = mcmc.chains[0];
    mcmc.chains[1].set_temp(params.pt_chains[1]);
    std::vector<std::unique_ptr<Enumeration>> exact;
    for (int r = 0; r < 2; ++r)
    {
        exact.push_back(std::make_unique<Enumeration>(mcmc.chains[r]));
    }
    if (exact[0]->keys != exact[1]->keys)
    {
        Rcpp::stop("the rungs' supports differ");
    }
    const int num_keys = static_cast<int>(exact[0]->keys.size());
    std::vector<std::vector<int>> counts(2, std::vector<int>(num_keys, 0));
    int outside = 0;
    int accepted = 0;
    ChainProbe draw(mcmc.chains[0]);
    for (int d = 0; d < draws; ++d)
    {
        for (int r = 0; r < 2; ++r)
        {
            exact[r]->put(exact[r]->pick_state(draw.sample_unif()), false);
        }
        mcmc.even_swap = false;
        mcmc.swap_chains(d, false);
        accepted += mcmc.swap_indices[0] != 0;
        for (int r = 0; r < 2; ++r)
        {
            // The rung's state is in the chain now at its temperature.
            const int at = exact[mcmc.swap_indices[r]]->index_of_chain_state();
            if (at < 0)
            {
                ++outside;
            }
            else
            {
                ++counts[r][at];
            }
        }
        mcmc.swap_indices = {0, 1};
        for (int r = 0; r < 2; ++r)
        {
            mcmc.chains[r].set_temp(params.pt_chains[r]);
        }
    }
    return Rcpp::List::create(
        Rcpp::Named("key") = exact[0]->keys,
        Rcpp::Named("prob_cold") = exact[0]->prob,
        Rcpp::Named("prob_hot") = exact[1]->prob,
        Rcpp::Named("count_cold") = counts[0],
        Rcpp::Named("count_hot") = counts[1],
        Rcpp::Named("outside") = outside,
        Rcpp::Named("accepted") = accepted);
}

ChainProbe::WithinHostErrors ChainProbe::within_host_errors()
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const int num_samples = static_cast<int>(c.z.size());
    const int max_coi = c.params.max_coi;
    WithinHostErrors err;
    // Largest gap between two log weights over the same support, each
    // normalised; -inf on both sides is agreement.
    const auto conditional_error = [](std::vector<double> const &a,
                                      std::vector<double> const &b) {
        const auto log_total = [](std::vector<double> const &v) {
            double mx = neg_inf;
            for (const double x : v)
            {
                mx = std::max(mx, x);
            }
            double total = 0.0;
            for (const double x : v)
            {
                total += x == neg_inf ? 0.0 : std::exp(x - mx);
            }
            return mx + std::log(total);
        };
        const double ta = log_total(a);
        const double tb = log_total(b);
        double res = 0.0;
        for (std::size_t q = 0; q < a.size(); ++q)
        {
            const double pa = a[q] == neg_inf ? 0.0 : std::exp(a[q] - ta);
            const double pb = b[q] == neg_inf ? 0.0 : std::exp(b[q] - tb);
            res = std::max(res, std::abs(pa - pb));
        }
        return res;
    };
    const auto log_sum = [](std::vector<double> const &v) {
        double mx = neg_inf;
        for (const double x : v)
        {
            mx = std::max(mx, x);
        }
        double total = 0.0;
        for (const double x : v)
        {
            total += x == neg_inf ? 0.0 : std::exp(x - mx);
        }
        return mx + std::log(total);
    };

    if (c.params.allow_relatedness and !c.params.co_transmission)
    {
        // m given e, and e's marginal at two values, against the fresh
        // joint at (m, r(e, m)) with the Jacobian 1 / (m - 1).
        const std::vector<float> es{1.6f, 2.3f};
        for (int i = 0; i < num_samples; ++i)
        {
            const int min_m = c.eff_coi_locus_factors(i);
            std::vector<double> model_marginal;
            std::vector<double> fresh_marginal;
            for (const float e : es)
            {
                Chain::EffCoiTerms terms;
                const double log_marginal = c.eff_coi_log_marginal(i, e, min_m, terms);
                std::vector<double> model(max_coi + 1, neg_inf);
                std::vector<double> exact(max_coi + 1, neg_inf);
                for (int m = 2; m <= max_coi; ++m)
                {
                    if (m >= terms.first_m and terms.log_rest[m - 1] != neg_inf)
                    {
                        model[m] = terms.log_rest[m - 1] +
                                   c.sampler.get_coi_log_prior(m, c.coi_mean(i));
                    }
                    const double q = (static_cast<double>(e) - 1.0) / (m - 1);
                    const double r = 1.0 - q;
                    if (!(r > min_sampled) or !(q > 0.0))
                    {
                        continue;
                    }
                    Chain copy = c;
                    copy.m[i] = m;
                    copy.r[i] = static_cast<float>(r);
                    exact[m] = fresh(std::move(copy)) - std::log(m - 1.0);
                }
                err.eff_coi_conditional =
                    std::max(err.eff_coi_conditional, conditional_error(model, exact));
                model_marginal.push_back(log_marginal);
                fresh_marginal.push_back(log_sum(exact));
            }
            err.eff_coi_marginal = std::max(
                err.eff_coi_marginal,
                std::abs((model_marginal[1] - model_marginal[0]) -
                         (fresh_marginal[1] - fresh_marginal[0])));
        }
    }

    if (c.params.co_transmission)
    {
        // (J, B) from its grid against the fresh joint.
        for (int i = 0; i < num_samples; ++i)
        {
            c.eff_coi_locus_factors(i);
            Chain::JbTerms terms;
            c.jb_log_marginal(i, terms);
            std::vector<double> model;
            std::vector<double> exact;
            for (int j = 1; j <= max_coi; ++j)
            {
                // The model's support: B up to max_b(J).
                for (int bb = 0; bb <= c.max_b(j); ++bb)
                {
                    const auto &row = terms.log_jb[j - 1];
                    model.push_back(bb < static_cast<int>(row.size()) and
                                            row[bb] != neg_inf
                                        ? row[bb] + c.sampler.get_coi_log_prior(
                                                        j, c.coi_mean(i))
                                        : neg_inf);
                    Chain copy = c;
                    copy.m[i] = j;
                    copy.b[i] = bb;
                    exact.push_back(fresh(std::move(copy)));
                }
            }
            err.jb_conditional =
                std::max(err.jb_conditional, conditional_error(model, exact));
        }
        // psi's target at two values against the fresh joint, with the
        // logit's Jacobian; the (J, B) draw leaves the factors it reads
        // current.
        c.update_jb(1);
        const std::vector<double> xs{-1.0, 0.5};
        std::vector<double> model;
        std::vector<double> exact;
        for (const double x : xs)
        {
            model.push_back(c.psi_log_target(x));
            const double psi = 1.0 / (1.0 + std::exp(-x));
            Chain copy = c;
            copy.psi = static_cast<float>(psi);
            exact.push_back(fresh(std::move(copy)) + std::log(psi) + std::log1p(-psi));
        }
        err.psi_target = std::abs((model[1] - model[0]) - (exact[1] - exact[0]));
    }
    return err;
}

/// The within-host moves' targets on a tempered chain (ADR-0016, ticket
/// 14), after `sweeps` burn-in sweeps of a single chain built from
/// run_mcmc's argument list (its temperature `pt_chains[0]`, its tempered
/// samples `tempered_samples`): each sample's conditional of m given e and
/// e's marginal at two values (related strains), its (J, B) conditional and
/// psi's target at two values (co-transmission), against the joint
/// rescored from scratch. Errors are 0 where a model part is off.
// [[Rcpp::export]]
Rcpp::List tempered_target_probe(Rcpp::List args, int sweeps)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    for (int s = 0; s < sweeps; ++s)
    {
        mcmc.sweep(mcmc.chains[0], s, mcmc.split_merge_due(s));
    }
    ChainProbe probe(mcmc.chains[0]);
    const auto err = probe.within_host_errors();
    return Rcpp::List::create(
        Rcpp::Named("temp") = probe.c.temp,
        Rcpp::Named("tempered") = static_cast<int>(probe.c.tempered_samples().size()),
        Rcpp::Named("drift") = probe.drift_from_fresh(),
        Rcpp::Named("eff_coi_conditional") = err.eff_coi_conditional,
        Rcpp::Named("eff_coi_marginal") = err.eff_coi_marginal,
        Rcpp::Named("jb_conditional") = err.jb_conditional,
        Rcpp::Named("psi_target") = err.psi_target);
}

/// The swap between two rungs (MCMC::swap_chains) against the exact clone
/// posterior of each, on a tiny chain set up as clone_slot_probe sets it,
/// with `args`' two temperatures (`pt_chains`) and tempered samples. Each
/// of `draws` rounds puts an exact draw of each rung's enumerated posterior
/// in its chain and swaps once; a swap that keeps the product of the two
/// leaves each rung's state an exact draw of its posterior, so the counts
/// of the states at each temperature are multinomial with its enumerated
/// probabilities. Returns the keys, each rung's probabilities and counts,
/// and the swaps accepted.
// [[Rcpp::export]]
Rcpp::List swap_probe(Rcpp::List args, Rcpp::IntegerVector coi,
                      Rcpp::IntegerVector z, Rcpp::List latent, double rho,
                      double gamma, double eta, int draws)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_sharing or params.pt_chains.size() != 2)
    {
        Rcpp::stop("the probe needs clone_sharing = TRUE and two temperatures");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    using Enumeration = ChainProbe::CloneStateEnumeration;
    // Both rungs hold the same state outside the clone state.
    ChainProbe(mcmc.chains[0])
        .set_clone_scenario(coi, z, latent, rho, gamma, eta, 0.5, 0.5);
    mcmc.chains[1] = mcmc.chains[0];
    mcmc.chains[1].set_temp(params.pt_chains[1]);
    std::vector<std::unique_ptr<Enumeration>> exact;
    std::vector<std::vector<double>> cumulative(2);
    for (int r = 0; r < 2; ++r)
    {
        exact.push_back(std::make_unique<Enumeration>(mcmc.chains[r]));
        cumulative[r].resize(exact[r]->prob.size());
        std::partial_sum(exact[r]->prob.begin(), exact[r]->prob.end(),
                         cumulative[r].begin());
    }
    if (exact[0]->keys != exact[1]->keys)
    {
        Rcpp::stop("the rungs' supports differ");
    }
    const int num_keys = static_cast<int>(exact[0]->keys.size());
    std::map<std::string, int> index;
    for (int q = 0; q < num_keys; ++q)
    {
        index[exact[0]->keys[q]] = q;
    }
    std::vector<std::vector<int>> counts(2, std::vector<int>(num_keys, 0));
    int outside = 0;
    int accepted = 0;
    ChainProbe draw(mcmc.chains[0]);
    for (int d = 0; d < draws; ++d)
    {
        for (int r = 0; r < 2; ++r)
        {
            const double u = draw.sample_unif() * cumulative[r].back();
            const int q = std::min(
                static_cast<int>(std::upper_bound(cumulative[r].begin(),
                                                  cumulative[r].end(), u) -
                                 cumulative[r].begin()),
                num_keys - 1);
            exact[r]->set_chain_state(exact[r]->states[q]);
        }
        mcmc.even_swap = false;
        mcmc.swap_chains(d, false);
        accepted += mcmc.swap_indices[0] != 0;
        for (int r = 0; r < 2; ++r)
        {
            // The rung's state is in the chain now at its temperature.
            const auto at = index.find(
                Enumeration::key_of(exact[mcmc.swap_indices[r]]->chain_state()));
            if (at == index.end())
            {
                ++outside;
            }
            else
            {
                ++counts[r][at->second];
            }
        }
        // Back to the ladder's order, each chain at its own rung.
        mcmc.swap_indices = {0, 1};
        for (int r = 0; r < 2; ++r)
        {
            mcmc.chains[r].set_temp(params.pt_chains[r]);
        }
    }
    return Rcpp::List::create(
        Rcpp::Named("key") = exact[0]->keys,
        Rcpp::Named("prob_cold") = exact[0]->prob,
        Rcpp::Named("prob_hot") = exact[1]->prob,
        Rcpp::Named("count_cold") = counts[0],
        Rcpp::Named("count_hot") = counts[1],
        Rcpp::Named("outside") = outside,
        Rcpp::Named("accepted") = accepted);
}

/// The samples targeted tempering would choose (Chain::
/// choose_tempered_samples, 1-based) on a chain built from run_mcmc's
/// argument list with its labels `z` and clones as given: each clone's
/// carriers (`carriers`, [clone] of 0-based samples) and, with clone
/// families, its family (`family`, 0-based, -1 for none). Founders are 0.
// [[Rcpp::export]]
Rcpp::IntegerVector tempered_choice_probe(Rcpp::List args, Rcpp::IntegerVector z,
                                          Rcpp::List carriers,
                                          Rcpp::IntegerVector family,
                                          int min_group, bool hold_families = false)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &c = mcmc.chains[0];
    for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
    {
        c.z[i] = z[i];
    }
    if (params.clone_sharing)
    {
        std::vector<std::vector<int>> held;
        std::vector<std::vector<int>> founders;
        for (int b = 0; b < static_cast<int>(carriers.size()); ++b)
        {
            Rcpp::IntegerVector cs = carriers[b];
            held.emplace_back(cs.begin(), cs.end());
            founders.emplace_back(genotyping_data.num_loci, 0);
        }
        if (hold_families)
        {
            c.hold_families();
        }
        ChainProbe::put_clone_state(c, held, founders,
                                    std::vector<int>(family.begin(), family.end()),
                                    false);
    }
    std::vector<int> res = c.choose_tempered_samples(min_group);
    for (int &i : res)
    {
        ++i;
    }
    return Rcpp::wrap(res);
}

/// The exact target over the discrete state the population-group exchange
/// moves (see exchange_probe). Anchors sit in population `home` and carry
/// no clone; movables are in any population. In `home` a movable carries
/// at most one clone (one slot each), and every clone and group is there;
/// elsewhere a movable carries none. The states kept are those where
/// `home` holds more samples than any other population and no two other
/// populations are occupied at different sizes: the exchange leaves that
/// set closed and never changes `home`'s table, so the target given that
/// table is kept on it. Outside `home` each sample's transmission terms
/// are a monomial in its population's table (COI 1, or COI equal to its
/// latent genotype's size, or one allele), so that table, its drift and
/// the weights integrate out: a state's probability is the joint at any
/// table, drift and weights over their conditional density there.
class ChainProbe::ExchangeEnumeration
{
   public:
    using CloneState = CloneStateEnumeration::State;
    using Tables = std::vector<std::vector<float>>;
    struct State
    {
        std::vector<int> labels;  // per movable
        CloneState clones;
    };

    ExchangeEnumeration(Chain &chain, int home, std::vector<int> movable)
        : c(chain), home(home), movable(std::move(movable))
    {
        const int num_samples = static_cast<int>(c.z.size());
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        for (int i = 0; i < num_samples; ++i)
        {
            const bool moves =
                std::find(this->movable.begin(), this->movable.end(), i) !=
                this->movable.end();
            if (!moves)
            {
                anchors.push_back(i);
                continue;
            }
            if (std::min(c.m[i], c.params.max_shared_clones) != 1)
            {
                Rcpp::stop("a movable sample needs exactly one slot");
            }
            for (int l = 0; l < num_loci; ++l)
            {
                const int size = static_cast<int>(c.latent_genotypes_new[l][i].size());
                if (c.m[i] > 1 and (c.params.allow_relatedness or
                                    (size != 1 and size != c.m[i])))
                {
                    Rcpp::stop("a movable sample's terms must be a monomial in its table");
                }
            }
        }
        // The values at which each state's joint is divided by the
        // conditional density: any will do.
        eval_pi.assign(c.params.num_populations,
                       1.0f / static_cast<float>(c.params.num_populations));
        eval_drift = 0.5f * c.params.max_population_drift;
        for (int l = 0; l < num_loci; ++l)
        {
            std::vector<float> table(c.p_anc[l].size());
            for (std::size_t a = 0; a < table.size(); ++a)
            {
                table[a] = 1.0f / static_cast<float>(table.size());
            }
            eval_tables.push_back(table);
        }
        enumerate_labels(0);
        double mx = -std::numeric_limits<double>::infinity();
        for (const double w : log_weight)
        {
            mx = std::max(mx, w);
        }
        double total = 0.0;
        for (const double w : log_weight)
        {
            total += std::exp(w - mx);
        }
        for (const double w : log_weight)
        {
            prob.push_back(std::exp(w - mx) / total);
        }
        for (std::size_t q = 0; q < keys.size(); ++q)
        {
            index[keys[q]] = static_cast<int>(q);
        }
    }

    static std::string key_of(State const &s)
    {
        std::string res;
        for (const int z : s.labels)
        {
            res += std::to_string(z) + ",";
        }
        return res + "/" + CloneStateEnumeration::key_of(s.clones);
    }

    /// The chain's state as an enumerated one, or false if it left the set.
    bool chain_state(State &s) const
    {
        for (const int i : anchors)
        {
            if (c.z[i] != home or !c.carried_clones[i].empty())
            {
                return false;
            }
        }
        s.labels.clear();
        for (const int i : movable)
        {
            s.labels.push_back(c.z[i]);
        }
        s.clones = CloneState{};
        for (std::size_t k = 0; k < c.clone_carriers.size(); ++k)
        {
            if (c.clone_carriers[k] == 0)
            {
                continue;
            }
            std::vector<int> carriers;
            for (std::size_t i = 0; i < c.carried_clones.size(); ++i)
            {
                auto const &held = c.carried_clones[i];
                if (std::find(held.begin(), held.end(), static_cast<int>(k)) != held.end())
                {
                    carriers.push_back(static_cast<int>(i));
                }
            }
            s.clones.carriers.push_back(carriers);
            s.clones.founders.push_back(c.clone_founders[k]);
            s.clones.family.push_back(c.clone_family[k]);
        }
        return true;
    }

    /// Put an enumerated state in the chain with the given weights, and
    /// tables and drifts outside `home`, and rescore every term.
    void put(State const &s, std::vector<float> const &pi,
             std::vector<float> const &drift, std::vector<Tables> const &tables)
    {
        for (std::size_t q = 0; q < movable.size(); ++q)
        {
            c.z[movable[q]] = s.labels[q];
        }
        c.pi = pi;
        for (int k = 0; k < c.params.num_populations; ++k)
        {
            if (k != home)
            {
                c.drift[k] = drift[k];
                c.p[k] = tables[k];
            }
        }
        c.index_samples_by_population();
        put_clone_state(c, s.clones.carriers, s.clones.founders, s.clones.family, true);
    }

    /// Put an exact draw of the state with index q in the chain: the
    /// weights, and each other population's drift and table, from their
    /// conditional given it.
    void put_draw(int q)
    {
        State const &s = states[q];
        const Counts counts = counts_of(s);
        std::vector<float> shape(c.params.population_concentration);
        for (int k = 0; k < c.params.num_populations; ++k)
        {
            shape[k] += static_cast<float>(counts.labels[k]);
        }
        const std::vector<float> pi = c.sampler.sample_dirichlet(shape, 1e-12f);
        std::vector<float> drift(c.params.num_populations, 0.0f);
        std::vector<Tables> tables(c.params.num_populations);
        for (int k = 0; k < c.params.num_populations; ++k)
        {
            if (k == home)
            {
                continue;
            }
            // Rejection from the prior, under the bound found on the grid.
            const DriftIntegral &integral = drift_integral(counts.alleles[k]);
            for (;;)
            {
                const float f = c.sample_drift_prior();
                const double u = c.sampler.sample_unif();
                const double lm = log_marginal(counts.alleles[k], f);
                if (lm > integral.bound)
                {
                    ++bound_misses;
                }
                if (std::log(u) < lm - integral.bound)
                {
                    drift[k] = f;
                    break;
                }
            }
            tables[k] = conditional_shape(counts.alleles[k], drift[k]);
            for (auto &t : tables[k])
            {
                t = c.sampler.sample_dirichlet(t, 1e-12f);
            }
        }
        put(s, pi, drift, tables);
    }

    std::vector<std::string> keys;
    std::vector<State> states;
    std::vector<double> log_weight;
    std::vector<double> prob;
    std::map<std::string, int> index;
    std::vector<int> anchors;
    int bound_misses = 0;

   private:
    // A state's label counts and, outside `home`, each population's
    // allele counts, [population][locus][allele].
    struct Counts
    {
        std::vector<int> labels;
        std::vector<std::vector<std::vector<double>>> alleles;
    };
    struct DriftIntegral
    {
        double log_z;  // log of the drift's normaliser
        double bound;  // above the log marginal at every drift
    };

    Counts counts_of(State const &s) const
    {
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        Counts res;
        res.labels.assign(c.params.num_populations, 0);
        res.alleles.assign(c.params.num_populations, {});
        for (int k = 0; k < c.params.num_populations; ++k)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                res.alleles[k].emplace_back(c.p_anc[l].size(), 0.0);
            }
        }
        res.labels[home] += static_cast<int>(anchors.size());
        for (std::size_t q = 0; q < movable.size(); ++q)
        {
            const int i = movable[q];
            const int k = s.labels[q];
            ++res.labels[k];
            if (k == home)
            {
                continue;
            }
            for (int l = 0; l < num_loci; ++l)
            {
                if (c.genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                auto const &latent = c.latent_genotypes_new[l][i];
                const double each = latent.size() == 1 ? c.m[i] : 1.0;
                for (const int a : latent)
                {
                    res.alleles[k][l][a] += each;
                }
            }
        }
        return res;
    }

    Tables conditional_shape(std::vector<std::vector<double>> const &counts,
                             float f) const
    {
        const float theta = c.drift_to_theta(f);
        Tables shape(counts.size());
        for (std::size_t l = 0; l < counts.size(); ++l)
        {
            for (std::size_t a = 0; a < counts[l].size(); ++a)
            {
                shape[l].push_back(static_cast<float>(
                    c.params.ancestral_offset + theta * c.p_anc[l][a] + counts[l][a]));
            }
        }
        return shape;
    }

    // log of the counts' probability given the drift, the table summed out
    // (a Dirichlet-multinomial per locus, the alleles in order), and the
    // drift's prior.
    double log_marginal(std::vector<std::vector<double>> const &counts, float f) const
    {
        const double theta = c.drift_to_theta(f);
        double res = 0.0;
        for (std::size_t l = 0; l < counts.size(); ++l)
        {
            double shape = 0.0;
            double n = 0.0;
            for (std::size_t a = 0; a < counts[l].size(); ++a)
            {
                const double alpha = c.params.ancestral_offset + theta * c.p_anc[l][a];
                shape += alpha;
                n += counts[l][a];
                res += std::lgamma(alpha + counts[l][a]) - std::lgamma(alpha);
            }
            res += std::lgamma(shape) - std::lgamma(shape + n);
        }
        return res;
    }

    DriftIntegral const &drift_integral(std::vector<std::vector<double>> const &counts)
    {
        std::string key;
        for (auto const &row : counts)
        {
            for (const double v : row)
            {
                key += std::to_string(v) + ",";
            }
            key += ";";
        }
        auto at = integrals.find(key);
        if (at != integrals.end())
        {
            return at->second;
        }
        // Composite Simpson over the drift's support.
        constexpr int intervals = 20000;
        constexpr double margin = 1e-3;
        const double lo = 1e-6;
        const double hi = c.params.max_population_drift;
        const double h = (hi - lo) / intervals;
        std::vector<double> lp(intervals + 1);
        std::vector<double> lm(intervals + 1);
        double peak = -std::numeric_limits<double>::infinity();
        double bound = peak;
        for (int t = 0; t <= intervals; ++t)
        {
            const float f = static_cast<float>(lo + t * h);
            lm[t] = log_marginal(counts, f);
            lp[t] = c.log_drift_density(f, c.drift_a, c.drift_b) + lm[t];
            peak = std::max(peak, lp[t]);
            bound = std::max(bound, lm[t]);
        }
        double sum = 0.0;
        for (int t = 0; t <= intervals; ++t)
        {
            const double w = t == 0 or t == intervals ? 1.0 : (t % 2 ? 4.0 : 2.0);
            sum += w * std::exp(lp[t] - peak);
        }
        return integrals[key] = {peak + std::log(sum * h / 3.0), bound + margin};
    }

    // log of the conditional density of the weights, and of each other
    // population's drift and table, given the state, at the chain's values.
    double log_conditional(State const &s)
    {
        const Counts counts = counts_of(s);
        std::vector<float> shape(c.params.population_concentration);
        for (int k = 0; k < c.params.num_populations; ++k)
        {
            shape[k] += static_cast<float>(counts.labels[k]);
        }
        double res = c.sampler.get_dirichlet_log_prior(c.pi, shape);
        for (int k = 0; k < c.params.num_populations; ++k)
        {
            if (k == home)
            {
                continue;
            }
            const float f = c.drift[k];
            res += c.log_drift_density(f, c.drift_a, c.drift_b) +
                   log_marginal(counts.alleles[k], f) -
                   drift_integral(counts.alleles[k]).log_z;
            const Tables table_shape = conditional_shape(counts.alleles[k], f);
            for (std::size_t l = 0; l < table_shape.size(); ++l)
            {
                res += c.sampler.get_dirichlet_log_prior(c.p[k][l], table_shape[l]);
            }
        }
        return res;
    }

    // Every label of the movables, kept when the set's conditions hold.
    void enumerate_labels(std::size_t q)
    {
        if (q == movable.size())
        {
            std::vector<int> n(c.params.num_populations, 0);
            n[home] = static_cast<int>(anchors.size());
            for (const int z : labels)
            {
                ++n[z];
            }
            for (int a = 0; a < c.params.num_populations; ++a)
            {
                if (a == home)
                {
                    continue;
                }
                if (n[a] >= n[home])
                {
                    return;
                }
                for (int b = 0; b < c.params.num_populations; ++b)
                {
                    if (b != home and n[a] > 0 and n[a] < n[b])
                    {
                        return;
                    }
                }
            }
            in_home.clear();
            for (std::size_t r = 0; r < movable.size(); ++r)
            {
                if (labels[r] == home)
                {
                    in_home.push_back(movable[r]);
                }
            }
            block.assign(in_home.size(), -1);
            enumerate_blocks(0, 0);
            return;
        }
        labels.resize(movable.size());
        for (int k = 0; k < c.params.num_populations; ++k)
        {
            labels[q] = k;
            enumerate_labels(q + 1);
        }
    }

    // Each movable in `home` carries no clone or one, the clones a set
    // partition in restricted-growth form.
    void enumerate_blocks(std::size_t r, int num_blocks)
    {
        if (r == in_home.size())
        {
            score_blocks(num_blocks);
            return;
        }
        for (int b = -1; b <= num_blocks; ++b)
        {
            block[r] = b;
            enumerate_blocks(r + 1, b == num_blocks ? num_blocks + 1 : num_blocks);
        }
        block[r] = -1;
    }

    void score_blocks(int num_blocks)
    {
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        State s;
        s.labels = labels;
        s.clones.carriers.assign(num_blocks, {});
        for (std::size_t r = 0; r < in_home.size(); ++r)
        {
            if (block[r] >= 0)
            {
                s.clones.carriers[block[r]].push_back(in_home[r]);
            }
        }
        int combos = 1;
        for (int b = 0; b < num_blocks; ++b)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                combos *= c.genotyping_data.num_alleles[l];
            }
        }
        std::vector<std::vector<int>> partitions;
        std::vector<int> f(num_blocks, 0);
        const auto grow = [&](auto &&self, int pos, int blocks) -> void {
            if (pos == num_blocks)
            {
                partitions.push_back(f);
                return;
            }
            for (int g = 0; g <= blocks; ++g)
            {
                f[pos] = g;
                self(self, pos + 1, g == blocks ? blocks + 1 : blocks);
            }
        };
        grow(grow, 0, 0);
        s.clones.founders.assign(num_blocks, std::vector<int>(num_loci, 0));
        for (int t = 0; t < combos; ++t)
        {
            int rem = t;
            for (int b = 0; b < num_blocks; ++b)
            {
                for (int l = 0; l < num_loci; ++l)
                {
                    s.clones.founders[b][l] = rem % c.genotyping_data.num_alleles[l];
                    rem /= c.genotyping_data.num_alleles[l];
                }
            }
            for (auto const &family : partitions)
            {
                s.clones.family = family;
                put(s, eval_pi, std::vector<float>(c.params.num_populations, eval_drift),
                    std::vector<Tables>(c.params.num_populations, eval_tables));
                // Clones carried by distinct samples are never identical, so
                // the joint at a state is its probability up to a constant.
                const double w = ChainProbe::fresh(c) - log_conditional(s);
                const std::string key = key_of(s);
                if (index.count(key))
                {
                    Rcpp::stop("an enumerated state repeats");
                }
                index[key] = static_cast<int>(keys.size());
                keys.push_back(key);
                states.push_back(s);
                log_weight.push_back(w);
            }
        }
    }

    Chain &c;
    int home;
    std::vector<int> movable;
    std::vector<float> eval_pi;
    float eval_drift;
    Tables eval_tables;
    std::vector<int> labels;
    std::vector<int> in_home;
    std::vector<int> block;
    std::map<std::string, DriftIntegral> integrals;
};

/// The population-group exchange (Chain::update_population_family_exchange)
/// against the exact target over the discrete state it moves, on a tiny
/// chain built from run_mcmc's argument list with its COI, labels and
/// latent genotypes set as given, rho, gamma, eta, the group drift F and xi
/// as given, and `home`'s table as initialised or `home_table` ([locus])
/// (see ExchangeEnumeration for
/// the set of states and why the other tables, drifts and the weights can
/// be summed out). Samples in `movable` (0-based) move; the rest stay in
/// `home`, the labels `z` gives them. Each of `draws` times, an exact draw
/// of the state, with the weights and the other populations' drifts and
/// tables from their conditional given it, goes into the chain, the move
/// runs `repeats` times, and the discrete state it leaves is counted: a
/// move that keeps the target leaves exact draws, so the counts are
/// multinomial with the enumerated probabilities. Also returns how often
/// the state changed, `home`'s table's largest change (the move keeps it),
/// and the running totals' largest error against a fresh rescore.
// [[Rcpp::export]]
Rcpp::List exchange_probe(Rcpp::List args, Rcpp::IntegerVector coi,
                          Rcpp::IntegerVector z, Rcpp::List latent,
                          Rcpp::IntegerVector movable, int home, double rho,
                          double gamma, double eta, double group_drift,
                          double xi, int draws, int repeats,
                          Rcpp::Nullable<Rcpp::List> home_table = R_NilValue)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_families or !params.group_exchange or
        params.num_populations < 2 or params.hierarchical_drift)
    {
        Rcpp::stop(
            "the probe needs clone_families, group_exchange, num_populations > 1 "
            "and a fixed drift prior");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &c = mcmc.chains[0];
    ChainProbe probe(c);
    probe.set_clone_scenario(coi, z, latent, rho, gamma, eta, group_drift, xi);
    if (home_table.isNotNull())
    {
        Rcpp::List tables(home_table);
        for (int l = 0; l < tables.size(); ++l)
        {
            Rcpp::NumericVector table = tables[l];
            c.p[home][l].assign(table.begin(), table.end());
        }
    }
    using Enumeration = ChainProbe::ExchangeEnumeration;
    Enumeration exact(c, home, std::vector<int>(movable.begin(), movable.end()));
    const int num_keys = static_cast<int>(exact.keys.size());
    const auto table_home = c.p[home];

    std::vector<double> cumulative(num_keys);
    std::partial_sum(exact.prob.begin(), exact.prob.end(), cumulative.begin());
    std::vector<int> counts(num_keys, 0);
    int outside = 0;
    int moved = 0;
    double drift = 0.0;
    double table_change = 0.0;
    Enumeration::State left;
    for (int d = 0; d < draws; ++d)
    {
        const double u = probe.sample_unif() * cumulative.back();
        const int q = std::min(
            static_cast<int>(std::upper_bound(cumulative.begin(), cumulative.end(), u) -
                             cumulative.begin()),
            num_keys - 1);
        exact.put_draw(q);
        for (int r = 0; r < repeats; ++r)
        {
            c.update_population_family_exchange(d);
        }
        if (d % 500 == 0)
        {
            drift = std::max(drift, probe.drift_from_fresh());
        }
        for (std::size_t l = 0; l < table_home.size(); ++l)
        {
            for (std::size_t a = 0; a < table_home[l].size(); ++a)
            {
                table_change = std::max(
                    table_change,
                    static_cast<double>(std::abs(c.p[home][l][a] - table_home[l][a])));
            }
        }
        if (!exact.chain_state(left))
        {
            ++outside;
            continue;
        }
        const std::string key = Enumeration::key_of(left);
        moved += key != exact.keys[q];
        const auto at = exact.index.find(key);
        if (at == exact.index.end())
        {
            ++outside;
        }
        else
        {
            ++counts[at->second];
        }
    }
    return Rcpp::List::create(
        Rcpp::Named("key") = exact.keys, Rcpp::Named("prob") = exact.prob,
        Rcpp::Named("count") = counts, Rcpp::Named("outside") = outside,
        Rcpp::Named("moved") = moved, Rcpp::Named("drift") = drift,
        Rcpp::Named("table_change") = table_change,
        Rcpp::Named("bound_misses") = exact.bound_misses,
        Rcpp::Named("absorb_accept") = c.absorb_accept,
        Rcpp::Named("absorb_attempt") = c.absorb_attempt,
        Rcpp::Named("release_accept") = c.release_accept,
        Rcpp::Named("release_attempt") = c.release_attempt);
}

/// The population-group exchange against its own reverse
/// (ChainProbe::exchange_round_trip): after `sweeps` burn-in sweeps,
/// `trials` round trips, absorb-first and release-first in turn, with
/// `between` burn-in sweeps after each. Reports the round trips that ran
/// and the worst ratio sum, target change and cached-term error.
// [[Rcpp::export]]
Rcpp::List exchange_round_trip_probe(Rcpp::List args, int sweeps, int trials,
                                     int between)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (params.num_populations < 2 or !params.clone_families or
        !params.group_exchange)
    {
        Rcpp::stop(
            "the probe needs num_populations > 1, clone_families and group_exchange");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    int step = 0;
    for (; step < sweeps; ++step)
    {
        mcmc.burnin(step);
    }
    ChainProbe probe(mcmc.chains[0]);
    std::array<int, 2> pairs{};
    double ratio_sum = 0.0;
    double state = 0.0;
    double fresh = 0.0;
    for (int t = 0; t < trials; ++t)
    {
        const bool absorb_first = t % 2 == 0;
        const auto res = probe.exchange_round_trip(absorb_first);
        pairs[absorb_first ? 0 : 1] += res.pairs;
        ratio_sum = std::max(ratio_sum, res.ratio_sum);
        state = std::max(state, res.state);
        fresh = std::max(fresh, res.fresh);
        for (int b = 0; b < between; ++b, ++step)
        {
            mcmc.burnin(step);
        }
    }
    return Rcpp::List::create(
        Rcpp::Named("absorb_first") = pairs[0],
        Rcpp::Named("release_first") = pairs[1],
        Rcpp::Named("ratio_sum") = ratio_sum, Rcpp::Named("state") = state,
        Rcpp::Named("fresh") = fresh);
}

/// The founder law of related groups on its own (FamilyFounderLaw's
/// collapsed_log_mass): the log mass of `founders` (1-based alleles) at a
/// locus of table `table`, and the predictive of one more founder, under
/// the parent law with `parents` M and `mismatch`, or the urn at `drift`
/// with `parents` 0. For tests against data-raw/kin_parents/parent_law.R.
/// `shares`, if given, holds each founder's descent share (ADR-0017,
/// step 6) and `fresh` the mass of its allele where its other alleles are
/// drawn from (the table's if not given); `share` and `share_fresh` (by
/// allele) are those of the one more founder that `share_predictive` is
/// for (`predictive` is at 1 - mismatch, from the table). `outcross`, if
/// given, holds each founder's outcross id (0 for none). With two parents,
/// `likeness` is the group's parent likeness h, and `alike` and `apart`
/// are the founders' log masses were the parents one genome and separate
/// draws (UrnFounderLaw::readings). `sides`, if given, holds each
/// founder's side (0 for *, 1 or 2), and `side_predictive` and
/// `side_share_predictive` are then the predictive and share predictive of
/// one more founder at sides 1 and 2 (a list of two).
// [[Rcpp::export]]
Rcpp::List founder_law_probe(std::vector<float> table, std::vector<int> founders,
                             int parents, double mismatch, double drift = 0.5,
                             Rcpp::Nullable<Rcpp::NumericVector> shares = R_NilValue,
                             double share = 1.0,
                             Rcpp::Nullable<Rcpp::NumericVector> fresh = R_NilValue,
                             Rcpp::Nullable<Rcpp::NumericVector> share_fresh = R_NilValue,
                             Rcpp::Nullable<Rcpp::IntegerVector> outcross = R_NilValue,
                             double likeness = 0.0,
                             Rcpp::Nullable<Rcpp::IntegerVector> sides = R_NilValue)
{
    UrnFounderLaw law;
    law.parents = parents;
    law.mismatch = mismatch;
    law.drift = static_cast<float>(drift);
    for (int &a : founders)
    {
        --a;
    }
    std::vector<double> predictive;
    std::vector<double> founder_shares;
    if (shares.isNotNull())
    {
        const Rcpp::NumericVector given(shares);
        founder_shares.assign(given.begin(), given.end());
    }
    std::vector<double> founder_fresh;
    if (fresh.isNotNull())
    {
        const Rcpp::NumericVector given(fresh);
        founder_fresh.assign(given.begin(), given.end());
    }
    std::vector<int> founder_outcross;
    if (outcross.isNotNull())
    {
        const Rcpp::IntegerVector given(outcross);
        founder_outcross.assign(given.begin(), given.end());
    }
    std::vector<int> const *crosses = outcross.isNotNull() ? &founder_outcross : nullptr;
    auto const *given_shares = founder_shares.empty() ? nullptr : &founder_shares;
    auto const *given_fresh = founder_fresh.empty() ? nullptr : &founder_fresh;
    std::vector<int> founder_sides;
    if (sides.isNotNull())
    {
        const Rcpp::IntegerVector given(sides);
        founder_sides.assign(given.begin(), given.end());
    }
    auto const *given_sides = sides.isNotNull() ? &founder_sides : nullptr;
    SidePredictives by_side;
    const double mass =
        law.collapsed_log_mass(table, founders, &predictive, given_shares, given_fresh,
                               crosses, likeness, given_sides,
                               parents == 2 ? &by_side : nullptr);
    // The mass alone, which for a single founder takes its own path.
    const double mass_alone =
        law.collapsed_log_mass(table, founders, nullptr, given_shares, given_fresh, crosses,
                               likeness, given_sides);
    double alike = 0.0;
    double apart = 0.0;
    if (parents == 2)
    {
        law.readings(table, founders, given_shares, given_fresh, crosses, alike, apart,
                     given_sides);
    }
    double total = 0.0;
    for (const float pa : table)
    {
        total += pa;
    }
    const auto at_share_of = [&](std::vector<double> const &pred) {
        std::vector<double> res(pred.size());
        for (std::size_t a = 0; a < pred.size(); ++a)
        {
            const double pa = table[a] / total;
            const double other =
                share_fresh.isNotNull() ? Rcpp::NumericVector(share_fresh)[a] : pa;
            res[a] = law.share_predictive(pred[a], pa, share, other);
        }
        return res;
    };
    Rcpp::List side_pred;
    Rcpp::List side_share;
    if (parents == 2)
    {
        side_pred = Rcpp::List::create(by_side[0], by_side[1]);
        side_share = Rcpp::List::create(at_share_of(by_side[0]), at_share_of(by_side[1]));
    }
    return Rcpp::List::create(Rcpp::Named("log_mass") = mass,
                              Rcpp::Named("log_mass_alone") = mass_alone,
                              Rcpp::Named("predictive") = predictive,
                              Rcpp::Named("share_predictive") = at_share_of(predictive),
                              Rcpp::Named("theta") = law.theta(),
                              Rcpp::Named("alike") = alike, Rcpp::Named("apart") = apart,
                              Rcpp::Named("side_predictive") = side_pred,
                              Rcpp::Named("side_share_predictive") = side_share);
}

/// OriginTables on its own: for `tables`, a list per site of one frequency
/// vector per locus, and `rows`, one vector of log weights per locus, each
/// site's sum over loci of log sum_a p_a exp(row_a). With `refill` (a
/// 1-based site, or 0 for none) that site's tables are first filled with
/// the next site's and then refilled with its own. For tests against the
/// sum taken directly.
// [[Rcpp::export]]
std::vector<double> origin_log_mass_probe(Rcpp::List tables, Rcpp::List rows,
                                          int refill = 0)
{
    OriginTables::SiteTables p;
    for (R_xlen_t d = 0; d < tables.size(); ++d)
    {
        const Rcpp::List site = tables[d];
        p.emplace_back();
        for (R_xlen_t l = 0; l < site.size(); ++l)
        {
            p.back().push_back(Rcpp::as<std::vector<float>>(site[l]));
        }
    }
    std::vector<std::vector<double>> log_rows;
    for (R_xlen_t l = 0; l < rows.size(); ++l)
    {
        log_rows.push_back(Rcpp::as<std::vector<double>>(rows[l]));
    }
    OriginTables origin;
    if (refill > 0)
    {
        auto other = p;
        other[refill - 1] = p[refill % p.size()];
        origin.fill(other);
        origin.refill_site(p, refill - 1);
    }
    else
    {
        origin.fill(p);
    }
    std::vector<double> by_site(p.size(), 0.0);
    origin.add_row_log_mass(log_rows, by_site);
    return by_site;
}

/// LogProduct on its own: the log of the product of `factors`. For tests
/// against the sum of their logs.
// [[Rcpp::export]]
double log_product_probe(std::vector<double> factors)
{
    LogProduct product;
    for (const double x : factors)
    {
        product.multiply(x);
    }
    return product.log();
}

/// One MH decision on its own: the chain's sampler is reseeded with
/// `seed`, then Chain::mh_reject decides on `log_ratio`. Also returns the
/// first uniform a sampler seeded with `seed` draws, the one the decision
/// reads. For the test that a uniform of exactly zero (log u = -inf, about
/// once in 2^24 draws) does not accept a state of zero target.
// [[Rcpp::export]]
Rcpp::List mh_reject_probe(Rcpp::List args, int seed, double log_ratio)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    ChainProbe probe(mcmc.chains[0]);
    Sampler fresh(static_cast<std::uint32_t>(seed));
    const float u = fresh.sample_unif();
    const bool reject =
        probe.mh_reject(static_cast<std::uint32_t>(seed), log_ratio);
    return Rcpp::List::create(Rcpp::Named("u") = u,
                              Rcpp::Named("reject") = reject);
}
