// Clone families (ADR-0015): shared clones related by a recent ancestor.
//
// The n shared clones of two or more carriers join clone families by a
// Chinese restaurant process with family concentration delta(n) =
// (n - 1)(1 - xi) / xi, so that a clone joins another's family with the
// family joining rate xi whatever n; delta changes with n, so a move that
// changes n scores the whole partition (family_partition_log_prior). Under
// the star a clone carried once is in no family (clone_family -1) and has
// ADR-0014's founder prior, the same as a clone alone in its family; it
// enters the family process when a second sample takes it, in the slot
// move, which then draws its family, and leaves it when it drops to one
// carrier. Under the urn every clone with a carrier is in the process
// (ADR-0016), so a group can hold relatives that share no clone: the slot
// move's new clone draws its family, and a clone leaves when it loses its
// last carrier (clone_joins_families). Through clone
// formation families are held (hold_families): every clone is in no
// family, so the chain is clone sharing alone, where a duplicate piece of a
// clone costs its founders' full prior and is merged away rather than kept
// cheaply in one family. How a family's founders are drawn from its
// population's table is the founder law (family_founder_law.h), ADR-0015's
// star, under which a clone alone in its family has exactly ADR-0014's
// founder prior. The founder prior is the sum over families of the law's
// log prior of their founders, and log p_(F_c) for each clone carried once
// (calculate_founder_prior). A family, its clones and their carriers share
// one population, whose table the law takes.
//
// The law's predictive of one more clone's founder is used in three
// places: a clone's family Gibbs step (the predictive of each family at the
// clone's founders), its founders' Gibbs step (the predictive of its family
// without it, in place of p), and a clone entering the family process in
// the slot move (the predictive of each family at its founders, over p).
//
// At K > 1 the group-label move acts on family groups: clones linked
// through carriers of several or through a family. The chain finds a
// family group's clone groups (parts) and their classes and transmission
// terms as ADR-0014's move does, and the law sums the families' founders
// over them and draws them.

#include "chain.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "mcmc_utils.h"

void Chain::initialize_families()
{
    clone_family.clear();
    family_clones.clear();
    family_log_lift_.clear();
    family_pred_stale_.clear();
    family_population_.clear();
    if (!params.clone_families)
    {
        return;
    }
    // Clones start empty, so families do too, and the rates start at their
    // prior means so that starting the layer spends no draws. phi / phi_max
    // has the Beta prior.
    star_law.copying_rate = params.family_copy_max * params.family_copy_alpha /
                            (params.family_copy_alpha + params.family_copy_beta);
    family_joining_rate = params.family_join_alpha /
                          (params.family_join_alpha + params.family_join_beta);
    family_copying_var = 1.0f;
    family_copying_accept = 0;
    urn_law.drift = params.family_drift_max * params.family_drift_alpha /
                    (params.family_drift_alpha + params.family_drift_beta);
    urn_law.held = false;
    urn_law.log_tables.clear();
    family_drift_var = 1.0f;
    family_drift_accept = 0;
    families_held_ = false;
    families_started_at_ = 0;
}

void Chain::hold_families()
{
    families_held_ = true;
    std::fill(clone_family.begin(), clone_family.end(), -1);
    count_family_clones();
    rescore_families();
}

void Chain::start_families(int iteration)
{
    families_held_ = false;
    families_started_at_ = iteration;
    // Each clone of the family process alone: its founders keep the table
    // prior they had while held, so the founder prior is unchanged and the
    // family Gibbs step, which runs next in the sweep, draws the families
    // from their conditional. No draws are spent.
    for (int c = 0; c < static_cast<int>(clone_carriers.size()); ++c)
    {
        if (clone_joins_families(c))
        {
            join_family(c, free_family_id());
        }
    }
    rescore_families();
}

void Chain::rescore_families()
{
    for (int l = 0; l < static_cast<int>(genotyping_data.num_loci); ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

double Chain::family_locus_log_mass(int family, std::vector<float> const &table,
                                    std::vector<int> const &clones, int except,
                                    int locus, std::vector<double> *predictive)
{
    family_founders_.clear();
    for (const int c : clones)
    {
        if (c != except)
        {
            family_founders_.push_back(clone_founders[c][locus]);
        }
    }
    return family_law().locus_log_mass(family, locus, table, family_founders_,
                                       predictive);
}

void Chain::collect_family_members()
{
    family_members_.resize(family_clones.size());
    for (auto &members : family_members_)
    {
        members.clear();
    }
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (in_family(static_cast<int>(c)))
        {
            family_members_[clone_family[c]].push_back(static_cast<int>(c));
        }
    }
}

int Chain::free_family_id()
{
    int id = 0;
    while (id < static_cast<int>(family_clones.size()) and family_clones[id] > 0)
    {
        ++id;
    }
    if (id == static_cast<int>(family_clones.size()))
    {
        family_clones.push_back(0);
        family_population_.push_back(-1);
        family_log_lift_.emplace_back();
        family_pred_stale_.push_back(1);
        family_members_.emplace_back();
    }
    return id;
}

void Chain::leave_family(int clone)
{
    const int g = clone_family[clone];
    --family_clones[g];
    family_pred_stale_[g] = 1;
    clone_family[clone] = -1;
}

void Chain::join_family(int clone, int family)
{
    clone_family[clone] = family;
    ++family_clones[family];
    family_population_[family] = clone_population[clone];
    family_pred_stale_[family] = 1;
}

void Chain::count_family_clones()
{
    if (!params.clone_families)
    {
        return;
    }
    // A clone outside the family process is in no family, nor is any while
    // families are held.
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (families_held_ or !clone_joins_families(static_cast<int>(c)))
        {
            clone_family[c] = -1;
        }
    }
    int size = static_cast<int>(family_clones.size());
    for (const int f : clone_family)
    {
        size = std::max(size, f + 1);
    }
    family_clones.assign(size, 0);
    family_population_.assign(size, -1);
    family_log_lift_.resize(size);
    family_pred_stale_.assign(size, 1);
    for (const int f : clone_family)
    {
        if (f >= 0)
        {
            ++family_clones[f];
        }
    }
    index_family_populations();
}

void Chain::index_family_populations()
{
    if (!params.clone_families)
    {
        return;
    }
    family_population_.assign(family_clones.size(), -1);
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (in_family(static_cast<int>(c)))
        {
            family_population_[clone_family[c]] = clone_population[c];
        }
    }
}

void Chain::refresh_family_pred(int family)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    family_members_.resize(family_clones.size());
    auto &members = family_members_[family];
    members.clear();
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (in_family(static_cast<int>(c)) and clone_family[c] == family)
        {
            members.push_back(static_cast<int>(c));
        }
    }
    family_log_lift_[family].resize(num_loci);
    const int k = clone_population[members[0]];
    for (int l = 0; l < num_loci; ++l)
    {
        auto &lift = family_log_lift_[family][l];
        family_locus_log_mass(family, p[k][l], members, -1, l, &lift);
        for (std::size_t a = 0; a < lift.size(); ++a)
        {
            lift[a] = std::log(lift[a]) - std::log(static_cast<double>(p[k][l][a]));
        }
    }
    family_pred_stale_[family] = 0;
    family_lift_stamp_.resize(family_clones.size(), 0);
    family_lift_stamp_[family] = ++family_lift_refreshes_;
}

void Chain::clear_family_entry_sums(int clone)
{
    family_entry_sum_.resize(clone_founders.size());
    family_entry_stamp_.resize(clone_founders.size());
    family_entry_stamp_[clone].clear();
}

double Chain::family_entry_log_weights(int clone)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int k = clone_population[clone];
    int clones = 0;
    int families = 0;
    for (const int n_g : family_clones)
    {
        clones += n_g;
        families += n_g > 0;
    }
    // The clone takes the family process from n to n + 1 clones, and delta
    // with it, so its Ewens terms are ratios of the partition's prior: by
    // family size (n_g) into an existing family, by delta(n + 1) into a
    // new one.
    const double xi = family_joining_rate;
    const double before = family_partition_log_prior(clones, families, xi);
    const double log_join = family_partition_log_prior(clones + 1, families, xi) - before;
    const double log_new = family_partition_log_prior(clones + 1, families + 1, xi) - before;
    // Each family of the clone's population: its Ewens term, and the
    // clone's founders under the family's predictive in place of the
    // table. Then a new family, where the founders keep the table.
    family_options_.clear();
    family_entry_weights_.clear();
    for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
    {
        if (family_clones[g] == 0 or family_population_[g] != k)
        {
            continue;
        }
        if (family_pred_stale_[g])
        {
            refresh_family_pred(g);
        }
        auto &stamps = family_entry_stamp_[clone];
        auto &sums = family_entry_sum_[clone];
        if (stamps.size() < family_clones.size())
        {
            stamps.resize(family_clones.size(), 0);
            sums.resize(family_clones.size());
        }
        if (stamps[g] != family_lift_stamp_[g])
        {
            double sum = 0.0;
            for (int l = 0; l < num_loci; ++l)
            {
                sum += family_log_lift_[g][l][clone_founders[clone][l]];
            }
            sums[g] = sum;
            stamps[g] = family_lift_stamp_[g];
        }
        const double w =
            std::log(static_cast<double>(family_clones[g])) + log_join + sums[g];
        family_options_.push_back(g);
        family_entry_weights_.push_back(static_cast<float>(w));
    }
    family_options_.push_back(-1);
    family_entry_weights_.push_back(static_cast<float>(log_new));
    return UtilFunctions::logSumExp(family_entry_weights_.begin(),
                                    family_entry_weights_.end());
}

void Chain::enter_family(int clone)
{
    family_entry_log_weights(clone);
    int g = family_options_[sampler.sample_categorical_log(family_entry_weights_,
                                                           clone_probs_)];
    if (g < 0)
    {
        g = free_family_id();
    }
    join_family(clone, g);
}

double Chain::new_clone_family_log_weights(int population)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const double theta = urn_law.theta();
    // At each locus, the urn's predictive of a family of n clones of which
    // n_a have founder a is (theta p_a + n_a) / (theta T + n), T the table's
    // total, so the founder summed against the carrier's row x is
    // (theta sum_a p_a e^(x_a) + sum_c e^(x_(F_c))) / (theta T + n): one
    // term per clone, not per allele.
    new_clone_rows_.resize(num_loci);
    new_clone_peak_.resize(num_loci);
    new_clone_mass_.resize(num_loci);
    new_clone_total_.resize(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &table = p[population][l];
        auto &rows = new_clone_rows_[l];
        rows.resize(table.size());
        double peak = -std::numeric_limits<double>::infinity();
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            rows[a] = clone_with_temp_ * clone_with_[l][a];
            peak = std::max(peak, rows[a]);
        }
        double mass = 0.0;
        double total = 0.0;
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            rows[a] -= peak;
            mass += table[a] * std::exp(rows[a]);
            total += table[a];
        }
        new_clone_peak_[l] = peak;
        new_clone_mass_[l] = mass;
        new_clone_total_[l] = total;
    }

    // Each family of the population, by its clones' rows.
    new_family_options_.clear();
    std::vector<int> index(family_clones.size(), -1);
    std::vector<int> sizes;
    std::vector<std::vector<double>> rows_of;
    for (int c = 0; c < static_cast<int>(clone_family.size()); ++c)
    {
        if (!in_family(c) or clone_population[c] != population)
        {
            continue;
        }
        const int g = clone_family[c];
        if (index[g] < 0)
        {
            index[g] = static_cast<int>(new_family_options_.size());
            new_family_options_.push_back(g);
            sizes.push_back(0);
            rows_of.emplace_back(num_loci, 0.0);
        }
        ++sizes[index[g]];
        for (int l = 0; l < num_loci; ++l)
        {
            rows_of[index[g]][l] += std::exp(new_clone_rows_[l][clone_founders[c][l]]);
        }
    }

    // The clone takes the family process from n to n + 1 clones, as in
    // family_entry_log_weights.
    int clones = 0;
    int families = 0;
    for (const int n_g : family_clones)
    {
        clones += n_g;
        families += n_g > 0;
    }
    const double xi = family_joining_rate;
    const double before = family_partition_log_prior(clones, families, xi);
    const double log_join = family_partition_log_prior(clones + 1, families, xi) - before;
    const double log_new = family_partition_log_prior(clones + 1, families + 1, xi) - before;
    std::vector<double> weights;
    for (std::size_t o = 0; o < new_family_options_.size(); ++o)
    {
        double w = std::log(static_cast<double>(sizes[o])) + log_join;
        for (int l = 0; l < num_loci; ++l)
        {
            w += new_clone_peak_[l] +
                 std::log(theta * new_clone_mass_[l] + rows_of[o][l]) -
                 std::log(theta * new_clone_total_[l] + sizes[o]);
        }
        weights.push_back(w);
    }
    double w = log_new;
    for (int l = 0; l < num_loci; ++l)
    {
        w += new_clone_peak_[l] + std::log(new_clone_mass_[l]);
    }
    new_family_options_.push_back(-1);
    weights.push_back(w);
    new_family_weights_.assign(weights.begin(), weights.end());
    return UtilFunctions::logSumExp(weights.begin(), weights.end());
}

int Chain::new_clone_in_family(int population)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const double theta = urn_law.theta();
    int g = new_family_options_[sampler.sample_categorical_log(new_family_weights_,
                                                               clone_probs_)];
    const int id = claim_clone_id(population);
    // The founders from the family's predictive, (theta p_a + n_a), or the
    // table, times the carrier's row (normalised by the draw).
    std::vector<std::vector<int>> counts(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        counts[l].assign(p[population][l].size(), 0);
    }
    for (int c = 0; g >= 0 and c < static_cast<int>(clone_family.size()); ++c)
    {
        if (c != id and in_family(c) and clone_family[c] == g)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                ++counts[l][clone_founders[c][l]];
            }
        }
    }
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &table = p[population][l];
        clone_log_weights_.resize(table.size());
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            const double prior =
                g >= 0 ? theta * table[a] + counts[l][a] : static_cast<double>(table[a]);
            clone_log_weights_[a] =
                static_cast<float>(std::log(prior) + new_clone_rows_[l][a]);
        }
        clone_founders[id][l] =
            sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
    }
    if (g < 0)
    {
        g = free_family_id();
    }
    join_family(id, g);
    return id;
}

void Chain::family_locus_founders(std::vector<int> const &clones, int locus)
{
    family_founders_.clear();
    for (const int c : clones)
    {
        family_founders_.push_back(clone_founders[c][locus]);
    }
}

void Chain::update_group_tables(int iteration)
{
    if (!params.family_urn)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    collect_family_members();
    urn_law.log_tables.assign(family_members_.size(), {});
    for (std::size_t f = 0; f < family_members_.size(); ++f)
    {
        auto const &members = family_members_[f];
        if (members.size() < 2)
        {
            continue;
        }
        const int k = clone_population[members[0]];
        auto &tables = urn_law.log_tables[f];
        tables.resize(num_loci);
        for (int l = 0; l < num_loci; ++l)
        {
            family_locus_founders(members, l);
            urn_law.draw_table(sampler, p[k][l], family_founders_, tables[l]);
        }
    }
    urn_law.held = true;
}

void Chain::update_clone_families(int iteration)
{
    if (!families_active())
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    collect_family_members();
    index_family_populations();
    std::vector<int> order;
    for (int c = 0; c < static_cast<int>(clone_carriers.size()); ++c)
    {
        if (in_family(c))
        {
            order.push_back(c);
        }
    }
    sampler.shuffle_vec(order);
    // Every clone in the order stays in the family process, so n and
    // delta(n) hold through the step: given the others, a clone joins a
    // family by its size or starts one by delta(n), the Ewens conditional.
    const int n = static_cast<int>(order.size());
    const double log_delta =
        n >= 2 ? std::log(family_concentration_at(n, family_joining_rate)) : 0.0;
    std::vector<double> pred;

    for (const int c : order)
    {
        const int k = clone_population[c];
        const int g0 = clone_family[c];
        auto &old_members = family_members_[g0];
        old_members.erase(std::find(old_members.begin(), old_members.end(), c));
        leave_family(c);

        // Each family of c's population, by its clones and the predictive
        // of c's founders; or a new family, c's founders fresh from the
        // table. The Ewens denominator is the same for every option.
        family_options_.clear();
        clone_log_weights_.clear();
        for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
        {
            if (family_clones[g] == 0 or family_population_[g] != k)
            {
                continue;
            }
            double w = std::log(static_cast<double>(family_clones[g]));
            for (int l = 0; l < num_loci; ++l)
            {
                family_locus_log_mass(g, p[k][l], family_members_[g], -1, l, &pred);
                w += std::log(pred[clone_founders[c][l]]);
            }
            family_options_.push_back(g);
            clone_log_weights_.push_back(static_cast<float>(w));
        }
        double w = log_delta;
        for (int l = 0; l < num_loci; ++l)
        {
            w += std::log(static_cast<double>(p[k][l][clone_founders[c][l]]));
        }
        family_options_.push_back(-1);
        clone_log_weights_.push_back(static_cast<float>(w));

        int g1 = family_options_[sampler.sample_categorical_log(
            clone_log_weights_, clone_probs_)];
        if (g1 < 0)
        {
            g1 = free_family_id();
        }
        join_family(c, g1);
        family_members_[g1].push_back(c);
    }

    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

void Chain::update_family_copying(int iteration)
{
    if (!families_active())
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    // A logit random walk on phi / phi_max, which has the Beta prior.
    const float phi_max = params.family_copy_max;
    const auto prop_adj = sampler.sample_constrained(
        star_law.copying_rate / phi_max, family_copying_var, min_sampled,
        max_fraction);
    const float prev = star_law.copying_rate;
    star_law.copying_rate = phi_max * std::get<0>(prop_adj);
    // phi enters only the founder prior and its own prior.
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    const double new_prior = calc_new_prior();
    const bool reject = mh_reject(accepted_tempered_llik() + new_prior - get_posterior() +
                                  std::get<1>(prop_adj));
    if (reject)
    {
        star_law.copying_rate = prev;
        calculate_clone_hyper_prior();
    }
    else
    {
        prior = new_prior;
        ++family_copying_accept;
    }
    for (int l = 0; l < num_loci; ++l)
    {
        if (reject)
        {
            restore_founder_prior(l);
        }
        else
        {
            save_founder_prior(l);
        }
    }
    adapt_logit_step(family_copying_var, family_copying_accept, iteration,
                     families_started_at_);
}

void Chain::update_family_drift(int iteration)
{
    if (!families_active() or !params.family_urn)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    // A logit random walk on F / F_max, which has the Beta prior, floored
    // as the populations' drifts are.
    constexpr float min_family_drift = 1e-6f;
    const float drift_max = params.family_drift_max;
    const auto prop_adj = sampler.sample_constrained(
        urn_law.drift / drift_max, family_drift_var, min_family_drift / drift_max,
        max_fraction);
    const float prev = urn_law.drift;
    urn_law.drift = drift_max * std::get<0>(prop_adj);
    // F enters only the founder prior and its own prior.
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    const double new_prior = calc_new_prior();
    const bool reject = mh_reject(accepted_tempered_llik() + new_prior - get_posterior() +
                                  std::get<1>(prop_adj));
    if (reject)
    {
        urn_law.drift = prev;
        calculate_clone_hyper_prior();
    }
    else
    {
        prior = new_prior;
        ++family_drift_accept;
    }
    for (int l = 0; l < num_loci; ++l)
    {
        if (reject)
        {
            restore_founder_prior(l);
        }
        else
        {
            save_founder_prior(l);
        }
    }
    adapt_logit_step(family_drift_var, family_drift_accept, iteration,
                     families_started_at_);
}

double Chain::family_joining_log_target(double x, int n, int families) const
{
    // xi = expit(x): the partition's prior, xi's Beta prior and the
    // Jacobian xi (1 - xi).
    const double log_xi = -std::log1p(std::exp(-x));
    const double log_not_xi = -std::log1p(std::exp(x));
    const double xi = std::exp(log_xi);
    return family_partition_log_prior(n, families, xi) +
           params.family_join_alpha * log_xi + params.family_join_beta * log_not_xi;
}

// Slice sampling on the logit scale (Neal 2003, stepping out and
// shrinkage), as for co-transmission's psi: xi enters only the partition's
// prior, a few lgamma calls given the number of shared clones and families,
// so a slice step is cheap and leaves xi close to independent of where it
// started.
void Chain::update_family_joining(int iteration)
{
    if (!families_active())
    {
        return;
    }
    int n = 0;
    int families = 0;
    for (const int n_g : family_clones)
    {
        n += n_g;
        families += n_g > 0;
    }
    // Initial width of the slice's bracket and the most steps it may grow
    // by, on the logit scale, where xi's conditional is a few units wide.
    constexpr double width = 1.0;
    constexpr int max_steps = 20;
    const double xi = family_joining_rate;
    const double x0 = std::log(xi) - std::log1p(-xi);
    const auto target = [this, n, families](double x) {
        return family_joining_log_target(x, n, families);
    };
    const double log_y = target(x0) + std::log(sampler.sample_unif());
    double left = x0 - width * sampler.sample_unif();
    double right = left + width;
    int steps_left = static_cast<int>(max_steps * sampler.sample_unif());
    int steps_right = max_steps - 1 - steps_left;
    while (steps_left > 0 and target(left) > log_y)
    {
        left -= width;
        --steps_left;
    }
    while (steps_right > 0 and target(right) > log_y)
    {
        right += width;
        --steps_right;
    }
    double x1 = x0;
    for (int attempt = 0; attempt < 100; ++attempt)
    {
        x1 = left + (right - left) * sampler.sample_unif();
        if (target(x1) > log_y)
        {
            break;
        }
        if (x1 < x0)
        {
            left = x1;
        }
        else
        {
            right = x1;
        }
        x1 = x0;
    }
    family_joining_rate = std::clamp(static_cast<float>(1.0 / (1.0 + std::exp(-x1))),
                                     min_sampled, max_fraction);
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

FamilyGroupLayout Chain::family_group_layout(CloneGroup const &group) const
{
    FamilyGroupLayout layout;
    // The parts: the group's clones linked through carriers of several.
    const int num_clones = static_cast<int>(group.clones.size());
    std::vector<int> parent(num_clones);
    std::iota(parent.begin(), parent.end(), 0);
    const auto local = [&group](int c) {
        return static_cast<int>(
            std::find(group.clones.begin(), group.clones.end(), c) -
            group.clones.begin());
    };
    const auto root = [&parent](int q) {
        while (parent[q] != q)
        {
            parent[q] = parent[parent[q]];
            q = parent[q];
        }
        return q;
    };
    for (const int i : group.samples)
    {
        auto const &carried = carried_clones[i];
        for (std::size_t q = 1; q < carried.size(); ++q)
        {
            parent[root(local(carried[q]))] = root(local(carried[0]));
        }
    }
    std::vector<int> part_of(num_clones, -1);
    for (const int i : group.samples)
    {
        const int r = root(local(carried_clones[i][0]));
        if (part_of[r] < 0)
        {
            part_of[r] = static_cast<int>(layout.parts.size());
            layout.parts.emplace_back();
        }
        layout.parts[part_of[r]].samples.push_back(i);
    }
    // Families of two or more clones, in order of their first clone.
    std::vector<int> index(family_clones.size(), -1);
    layout.family_index.assign(layout.parts.size(), {});
    for (int q = 0; q < num_clones; ++q)
    {
        const int c = group.clones[q];
        const int h = part_of[root(q)];
        const int f = clone_family[c];
        int idx = -1;
        if (f >= 0 and family_clones[f] > 1)
        {
            if (index[f] < 0)
            {
                index[f] = static_cast<int>(layout.families.size());
                layout.families.emplace_back();
                layout.family_ids.push_back(f);
            }
            idx = index[f];
            layout.families[idx].push_back(c);
        }
        layout.parts[h].clones.push_back(c);
        layout.family_index[h].push_back(idx);
    }
    return layout;
}

void Chain::family_group_classes(FamilyGroupLayout const &layout, int locus,
                                 FamilyGroupClasses &out) const
{
    const int num_parts = static_cast<int>(layout.parts.size());
    out.parts.resize(num_parts);
    out.fits = true;
    for (int h = 0; h < num_parts; ++h)
    {
        group_locus_classes(layout.parts[h], locus, out.parts[h]);
        out.fits = out.fits and
                   out.parts[h].configurations <= max_group_founder_classes;
    }
    family_law().family_group_classes(layout, locus,
                                      genotyping_data.num_alleles[locus], out);
    out.fits = out.fits and out.configurations <= max_group_founder_classes;
}

void Chain::score_family_group(FamilyGroupLayout const &layout, int locus, int k,
                               FamilyGroupClasses const &classes,
                               FamilyGroupScore &out)
{
    const auto &table = p[k][locus];
    const int num_parts = static_cast<int>(layout.parts.size());
    const auto class_log_mass = [&table](std::vector<int> const &alleles,
                                         std::vector<int> const &rest,
                                         std::vector<double> &res) {
        res.clear();
        for (const int a : alleles)
        {
            res.push_back(std::log(static_cast<double>(table[a])));
        }
        if (!rest.empty())
        {
            double mass = 0.0;
            for (const int a : rest)
            {
                mass += table[a];
            }
            res.push_back(std::log(mass));
        }
    };

    // Each part's carriers' tempered transmission terms per joint clone
    // class, the rest class represented by any of its alleles.
    out.tx.resize(num_parts);
    out.log_mass.resize(num_parts);
    for (int h = 0; h < num_parts; ++h)
    {
        auto const &part = layout.parts[h];
        auto const &cl = classes.parts[h];
        const int num_clones = static_cast<int>(part.clones.size());
        out.log_mass[h].resize(num_clones);
        for (int r = 0; r < num_clones; ++r)
        {
            class_log_mass(cl.alleles[r], cl.rest[r], out.log_mass[h][r]);
        }
        std::vector<std::vector<int>> held(part.samples.size());
        for (std::size_t s = 0; s < part.samples.size(); ++s)
        {
            for (const int c : carried_clones[part.samples[s]])
            {
                held[s].push_back(static_cast<int>(
                    std::find(part.clones.begin(), part.clones.end(), c) -
                    part.clones.begin()));
            }
        }
        carrier_class_terms(part.samples, held, cl, locus, table);
        out.tx[h].assign(cl.configurations, 0.0);
        std::vector<int> clone_class(num_clones, 0);
        for (int t = 0; t < cl.configurations; ++t)
        {
            int rem = t;
            for (int r = 0; r < num_clones; ++r)
            {
                clone_class[r] = rem % cl.radix[r];
                rem /= cl.radix[r];
            }
            double tx = 0.0;
            for (std::size_t s = 0; s < part.samples.size(); ++s)
            {
                if (!carrier_tx_[s].empty())
                {
                    tx += summand_temp(part.samples[s]) *
                          carrier_tx_[s][carrier_class_key(held[s], cl, clone_class)];
                }
            }
            out.tx[h][t] = sum_temp() * tx;
        }
    }

    family_law().score_family_group(layout, locus, table, classes, out);
}

int Chain::move_family_group(CloneGroup const &group, std::vector<float> &probs)
{
    const int num_populations = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const FamilyGroupLayout layout = family_group_layout(group);
    std::vector<FamilyGroupClasses> classes(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        family_group_classes(layout, l, classes[l]);
        if (!classes[l].fits)
        {
            return -1;
        }
    }

    // The population's conditional: every carrier's label terms, and the
    // founders and family founders summed out locus by locus.
    std::vector<std::vector<FamilyGroupScore>> scores(
        num_populations, std::vector<FamilyGroupScore>(num_loci));
    for (int k = 0; k < num_populations; ++k)
    {
        double w = 0.0;
        for (const int i : group.samples)
        {
            w += std::log(static_cast<double>(pi[k])) + label_log_prior(i, k);
        }
        for (int l = 0; l < num_loci; ++l)
        {
            score_family_group(layout, l, k, classes[l], scores[k][l]);
            w += scores[k][l].total;
        }
        z_log_weights_[k] = static_cast<float>(w);
    }
    const int k_new = sampler.sample_categorical_log(z_log_weights_, probs);

    // Then its founders from their conditional under that population.
    for (int l = 0; l < num_loci; ++l)
    {
        family_law().draw_family_group(layout, l, p[k_new][l], classes[l],
                                       scores[k_new][l], sampler, clone_founders);
    }
    return k_new;
}

void Chain::urn_population_log_weights(CloneGroup const &group,
                                       FamilyGroupLayout const &layout,
                                       std::vector<double> &out)
{
    const int num_populations = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    out.assign(num_populations, 0.0);
    for (int k = 0; k < num_populations; ++k)
    {
        double w = 0.0;
        for (const int i : group.samples)
        {
            w += std::log(static_cast<double>(pi[k])) + label_log_prior(i, k) +
                 sample_temp(i) * transmission_llik(i, p[k]);
        }
        for (int l = 0; l < num_loci; ++l)
        {
            for (auto const &members : layout.families)
            {
                family_locus_founders(members, l);
                w += urn_law.collapsed_log_mass(p[k][l], family_founders_, nullptr);
            }
            for (std::size_t h = 0; h < layout.parts.size(); ++h)
            {
                for (std::size_t r = 0; r < layout.parts[h].clones.size(); ++r)
                {
                    if (layout.family_index[h][r] < 0)
                    {
                        const int c = layout.parts[h].clones[r];
                        w += std::log(static_cast<double>(p[k][l][clone_founders[c][l]]));
                    }
                }
            }
        }
        out[k] = w;
    }
    const double log_total = UtilFunctions::logSumExp(out.begin(), out.end());
    for (double &w : out)
    {
        w -= log_total;
    }
}

double Chain::urn_group_log_mass(CloneGroup const &group, FamilyGroupLayout const &layout,
                                 std::vector<FamilyGroupClasses> const &classes, int k,
                                 std::vector<FamilyGroupScore> &scores)
{
    double res = 0.0;
    for (const int i : group.samples)
    {
        res += std::log(static_cast<double>(pi[k])) + label_log_prior(i, k);
    }
    for (std::size_t l = 0; l < classes.size(); ++l)
    {
        score_family_group(layout, static_cast<int>(l), k, classes[l], scores[l]);
        res += scores[l].total;
    }
    return res;
}

int Chain::move_urn_family_group(CloneGroup const &group, std::vector<float> &probs)
{
    const int num_populations = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const FamilyGroupLayout layout = family_group_layout(group);
    std::vector<FamilyGroupClasses> classes(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        family_group_classes(layout, l, classes[l]);
        if (!classes[l].fits)
        {
            return -1;
        }
    }
    const int k = clone_population[group.clones[0]];
    std::vector<FamilyGroupScore> scores(num_loci);
    const double log_mass_from = urn_group_log_mass(group, layout, classes, k, scores);

    // The population, proposed from its conditional given the founders.
    std::vector<double> rho_from;
    urn_population_log_weights(group, layout, rho_from);
    for (int j = 0; j < num_populations; ++j)
    {
        z_log_weights_[j] = static_cast<float>(rho_from[j]);
    }
    const int j = sampler.sample_categorical_log(z_log_weights_, probs);

    // The families' group tables under it, given the founders.
    const int num_families = static_cast<int>(layout.families.size());
    std::vector<std::vector<std::vector<double>>> tables_from(num_families);
    double log_forward = 0.0;
    for (int f = 0; f < num_families; ++f)
    {
        auto &tables = urn_law.log_tables[layout.family_ids[f]];
        tables_from[f] = tables;
        for (int l = 0; l < num_loci; ++l)
        {
            family_locus_founders(layout.families[f], l);
            log_forward +=
                urn_law.draw_table(sampler, p[j][l], family_founders_, tables[l]);
        }
    }

    // The founders under it, given the tables.
    std::vector<std::vector<int>> founders_from;
    for (const int c : group.clones)
    {
        founders_from.push_back(clone_founders[c]);
    }
    const double log_mass_to = urn_group_log_mass(group, layout, classes, j, scores);
    for (int l = 0; l < num_loci; ++l)
    {
        family_law().draw_family_group(layout, l, p[j][l], classes[l], scores[l],
                                       sampler, clone_founders);
    }

    // The reverse: the population from its conditional given the new
    // founders, the old tables from theirs under it.
    std::vector<double> rho_to;
    urn_population_log_weights(group, layout, rho_to);
    double log_reverse = 0.0;
    for (int f = 0; f < num_families; ++f)
    {
        for (int l = 0; l < num_loci; ++l)
        {
            family_locus_founders(layout.families[f], l);
            log_reverse +=
                urn_law.table_log_density(p[k][l], family_founders_, tables_from[f][l]);
        }
    }

    const double log_ratio = log_mass_to - log_mass_from + log_reverse - log_forward +
                             rho_to[k] - rho_from[j];
    const bool reject = mh_reject(log_ratio);
    if (reject)
    {
        for (int f = 0; f < num_families; ++f)
        {
            urn_law.log_tables[layout.family_ids[f]] = std::move(tables_from[f]);
        }
        for (std::size_t q = 0; q < group.clones.size(); ++q)
        {
            clone_founders[group.clones[q]] = founders_from[q];
        }
    }
    auto const &rho = reject ? rho_from : rho_to;
    probs.resize(num_populations);
    for (int q = 0; q < num_populations; ++q)
    {
        probs[q] = static_cast<float>(std::exp(rho[q]));
    }
    return reject ? k : j;
}
