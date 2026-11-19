// Population-group exchange (ADR-0016, ticket 16): a Metropolis-Hastings
// move between two homes for a kin group, a population of its own and a
// related group inside a larger population. At K > 1 a chain keeps
// whichever home it found first: the population split-merge cannot form
// the group's clones, and the clone moves cannot change a population.
//
// An absorb picks two occupied populations, a smaller one k and a larger
// one m, uniformly over such ordered pairs. Every sample of k moves to m
// and takes one new clone, and the new clones form one new group. Each
// moved sample needs a free slot; otherwise the attempt stays where it is.
// The samples, in sample order, join the new clones so far or start one by
// sequential allocation (Dahl 2003): a clone by its carriers so far and a
// new one by the clone concentration, as the clone partition's Chinese
// restaurant process seats them, each weighted by the clone's founders
// summed out under m's table against its carriers' transmission terms. A
// sample that shares no clone with the others gets a clone of its own,
// which is in the group like any other (ADR-0016, ticket 09). Each new
// clone's founders are then drawn in turn from the urn's predictive given
// the new clones before it, times its carriers' terms. k's drift is drawn
// from its prior (truncated at max_population_drift), its table and
// population parameters from their priors, and the weights from the counts,
// as the population merge draws them. m keeps its table: a group barely
// moves a table of hundreds of samples, and redrawing it cost Zambezi's
// absorbs 150 to 300 of likelihood.
//
// A release picks a group uniformly over the groups and an empty
// population uniformly. The group's linked group (allocation_units: its
// clones, every sample linked to them through carriers or groups) moves to
// the empty population and the group's clones are dropped. It is an
// absorb's reverse when every moved sample carries exactly one clone of
// the group, as an absorb leaves them, and the moved samples are fewer than
// those left, as an absorb's smaller population was; otherwise the
// attempt stays where it is. A clone carried once is dropped like any
// other. The new population's drift is drawn from its prior, its table
// from its members (the population split's proposal), its population
// parameters from their conditional, and the weights from the counts; m
// keeps its table.
//
// Neither proposal reads the moved samples' own population's table, so
// each direction scores the other's allocation and founders in its own
// state. The acceptance ratio is the population split-merge's
// (accept_split_merge) with the clone layer's terms rescored: the slot
// terms, the clone and group partitions and the founders, the group
// tables summed out as every move but the group-label move sums them.

#include "chain.h"

#include <algorithm>
#include <cmath>

#include "mcmc_utils.h"

namespace
{
// Attempts per sweep. Each picks a direction with probability one half.
constexpr int exchange_attempts = 1;

double log_sum_exp(std::vector<double> const &x)
{
    return UtilFunctions::logSumExp(x.begin(), x.end());
}

// Ordered pairs (k, m) of occupied populations with k smaller than m.
int absorb_pairs(std::vector<int> const &sizes)
{
    int res = 0;
    for (const int a : sizes)
    {
        for (const int b : sizes)
        {
            res += a > 0 and a < b;
        }
    }
    return res;
}
}  // namespace

void Chain::update_population_family_exchange(int iteration)
{
    if (!params.group_exchange or !params.clone_families or
        params.num_populations == 1 or params.fixed_labels or
        !families_active())
    {
        return;
    }
    for (int t = 0; t < exchange_attempts; ++t)
    {
        if (sampler.sample_unif() < 0.5)
        {
            propose_absorb();
        }
        else
        {
            propose_release();
        }
    }
}

int Chain::active_family_count() const
{
    int res = 0;
    for (const int n_g : family_clones)
    {
        res += n_g > 0;
    }
    return res;
}

Chain::CarrierRows Chain::exchange_rows(int sample, int pop, int except)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    CarrierRows rows(num_loci);
    const double weight = sample_temp(sample);
    const LineageLaw law = sample_law(sample);
    const double absent = std::log(static_cast<double>(founder_mismatch_rate));
    for (int l = 0; l < num_loci; ++l)
    {
        auto &row = rows[l];
        row.assign(genotyping_data.num_alleles[l], 0.0);
        if (genotyping_data.is_missing(l, sample))
        {
            continue;
        }
        auto const &latent = latent_genotypes_new[l][sample];
        auto const &table = p[pop][l];
        founder_plus_.clear();
        for (const int c : carried_clones[sample])
        {
            if (c != except)
            {
                founder_plus_.push_back(clone_founders[c][l]);
            }
        }
        const double base =
            calc_transmission_process(latent, table, law, founder_plus_);
        // A founder outside the latent genotype cannot be present, so adding
        // it multiplies every lineage term by eta; the term's divisor Z
        // moves from that of the other founders to that of all of them.
        std::fill(row.begin(), row.end(),
                  weight * (absent + base +
                            founder_mass_change(
                                law, static_cast<int>(founder_plus_.size()))));
        founder_plus_.push_back(-1);
        for (const int a : latent)
        {
            founder_plus_.back() = a;
            row[a] = weight * calc_transmission_process(latent, table, law,
                                                        founder_plus_);
        }
    }
    return rows;
}

double Chain::exchange_clones(int pop, std::vector<int> const &samples,
                              std::vector<CarrierRows> const &rows,
                              std::vector<int> &clone_of,
                              std::vector<std::vector<int>> &founders, bool draw)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    std::vector<std::vector<double>> log_table(num_loci);
    std::vector<double> total(num_loci, 0.0);
    for (int l = 0; l < num_loci; ++l)
    {
        for (const float pa : p[pop][l])
        {
            log_table[l].push_back(std::log(static_cast<double>(pa)));
            total[l] += pa;
        }
    }
    // The clones so far: carriers, summed rows, and per locus the log of
    // their founders summed out under the table.
    std::vector<int> size;
    std::vector<CarrierRows> summed;
    std::vector<std::vector<double>> mass;
    if (draw)
    {
        clone_of.assign(samples.size(), 0);
    }
    const double log_gamma = std::log(static_cast<double>(clone_concentration));
    double log_q = 0.0;
    std::vector<double> weight;
    std::vector<double> terms;
    std::vector<std::vector<double>> joined;
    for (std::size_t idx = 0; idx < samples.size(); ++idx)
    {
        auto const &r = rows[idx];
        const int n = static_cast<int>(size.size());
        weight.assign(n + 1, 0.0);
        joined.assign(n + 1, std::vector<double>(num_loci));
        for (int j = 0; j <= n; ++j)
        {
            double w = j < n ? std::log(static_cast<double>(size[j])) : log_gamma;
            for (int l = 0; l < num_loci; ++l)
            {
                terms.resize(log_table[l].size());
                for (std::size_t a = 0; a < terms.size(); ++a)
                {
                    terms[a] = log_table[l][a] + r[l][a] + (j < n ? summed[j][l][a] : 0.0);
                }
                joined[j][l] = log_sum_exp(terms);
                w += joined[j][l] - (j < n ? mass[j][l] : std::log(total[l]));
            }
            weight[j] = w;
        }
        if (draw)
        {
            clone_log_weights_.assign(weight.begin(), weight.end());
            clone_of[idx] = sampler.sample_categorical_log(clone_log_weights_,
                                                           clone_probs_);
        }
        const int chosen = clone_of[idx];
        log_q += weight[chosen] - log_sum_exp(weight);
        if (chosen == n)
        {
            size.push_back(0);
            summed.emplace_back(num_loci);
            for (int l = 0; l < num_loci; ++l)
            {
                summed.back()[l].assign(log_table[l].size(), 0.0);
            }
            mass.emplace_back();
        }
        ++size[chosen];
        for (int l = 0; l < num_loci; ++l)
        {
            for (std::size_t a = 0; a < log_table[l].size(); ++a)
            {
                summed[chosen][l][a] += r[l][a];
            }
        }
        mass[chosen] = joined[chosen];
    }

    // Founders, clone by clone, from the urn's predictive given the new
    // clones before it.
    const int num_new = static_cast<int>(size.size());
    if (draw)
    {
        founders.assign(num_new, std::vector<int>(num_loci, 0));
    }
    std::vector<int> earlier;
    std::vector<double> predictive;
    for (int l = 0; l < num_loci; ++l)
    {
        earlier.clear();
        for (int j = 0; j < num_new; ++j)
        {
            family_law().collapsed_log_mass(p[pop][l], earlier, &predictive);
            terms.resize(predictive.size());
            for (std::size_t a = 0; a < terms.size(); ++a)
            {
                terms[a] = std::log(predictive[a]) + summed[j][l][a];
            }
            if (draw)
            {
                clone_log_weights_.assign(terms.begin(), terms.end());
                founders[j][l] =
                    sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
            }
            log_q += terms[founders[j][l]] - log_sum_exp(terms);
            earlier.push_back(founders[j][l]);
        }
    }
    return log_q;
}

void Chain::propose_absorb()
{
    last_exchange_evaluated_ = false;
    const ExchangeForce *force = exchange_force_;
    const std::vector<int> counts_old = population_counts();
    const int pairs = absorb_pairs(counts_old);
    if (pairs == 0)
    {
        return;
    }
    // (k, m) uniformly over the ordered pairs with k smaller.
    int k = -1;
    int m_pop = -1;
    if (force != nullptr)
    {
        k = force->from;
        m_pop = force->to;
        if (counts_old[k] == 0 or counts_old[k] >= counts_old[m_pop])
        {
            return;
        }
    }
    else
    {
        int pick = sampler.sample_random_int(0, pairs - 1);
        for (int a = 0; a < params.num_populations and k < 0; ++a)
        {
            for (int b = 0; b < params.num_populations; ++b)
            {
                if (counts_old[a] > 0 and counts_old[a] < counts_old[b] and
                    pick-- == 0)
                {
                    k = a;
                    m_pop = b;
                    break;
                }
            }
        }
    }
    ++absorb_attempt;
    last_exchange_from_ = k;
    last_exchange_to_ = m_pop;
    const std::vector<int> moved = samples_by_population_[k];
    for (const int s : moved)
    {
        if (carried_count(s) >= std::min(m[s], params.max_shared_clones))
        {
            return;
        }
    }
    std::vector<CarrierRows> rows;
    rows.reserve(moved.size());
    for (const int s : moved)
    {
        rows.push_back(exchange_rows(s, m_pop, -1));
    }
    std::vector<int> clone_of;
    std::vector<std::vector<int>> founders;
    if (force != nullptr)
    {
        clone_of = force->clone_of;
        founders = force->founders;
    }
    const double log_clones =
        exchange_clones(m_pop, moved, rows, clone_of, founders, force == nullptr);
    const int num_new = static_cast<int>(founders.size());

    // The reverse release draws k's table from k's members in this state.
    const Tables release_shape_k =
        table_proposal_shape(effective_allele_counts(moved), drift_to_theta(drift[k]));
    const int families_after = active_family_count() + 1;
    int empties_after = 1;
    for (const int n : counts_old)
    {
        empties_after += n == 0;
    }

    // Apply the clones: one new group, a new clone per block.
    CloneState saved = save_clone_state();
    const int family = free_family_id();
    last_exchange_family_ = family;
    std::vector<int> carriers_of(num_new, 0);
    for (const int j : clone_of)
    {
        ++carriers_of[j];
    }
    // A clone id is free until it has carriers, so each is claimed with
    // its carriers counted.
    std::vector<int> ids(num_new);
    for (int j = 0; j < num_new; ++j)
    {
        ids[j] = claim_clone_id(m_pop);
        clone_founders[ids[j]] = founders[j];
        clone_carriers[ids[j]] = carriers_of[j];
        join_family(ids[j], family);
    }
    for (std::size_t idx = 0; idx < moved.size(); ++idx)
    {
        const int id = ids[clone_of[idx]];
        auto &held = carried_clones[moved[idx]];
        held.insert(std::upper_bound(held.begin(), held.end(), id), id);
    }

    // m keeps its table; k is emptied, its drift, table and parameters
    // drawn from their priors.
    Tables p_m_new = p[m_pop];
    const float drift_k_new =
        force != nullptr ? force->drift : sample_drift_prior();
    const float theta_k_new = drift_to_theta(drift_k_new);
    Tables prior_shape_k(genotyping_data.num_loci);
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        prior_shape_k[l].resize(p_anc[l].size());
        for (std::size_t a = 0; a < p_anc[l].size(); ++a)
        {
            prior_shape_k[l][a] = params.ancestral_offset + theta_k_new * p_anc[l][a];
        }
    }
    Tables p_k_new = force != nullptr ? force->p_moved : sample_tables(prior_shape_k);
    std::vector<int> counts_new = counts_old;
    counts_new[m_pop] += counts_old[k];
    counts_new[k] = 0;
    std::vector<float> pi_new =
        force != nullptr ? force->pi
                         : sampler.sample_dirichlet(pi_proposal_shape(counts_new), 1e-12f);

    double log_q_forward = -std::log(static_cast<double>(pairs)) + log_clones +
                           log_drift_density(drift_k_new, drift_a, drift_b) +
                           log_tables_density(p_k_new, prior_shape_k) +
                           log_pi_proposal_density(pi_new, counts_new);
    std::vector<float> params_k_new(population_parameters_.size());
    for (std::size_t q = 0; q < population_parameters_.size(); ++q)
    {
        const auto *param = population_parameters_[q];
        params_k_new[q] = force != nullptr ? force->params[q] : param->draw(*this, {});
        log_q_forward += param->log_density(*this, params_k_new[q], {}) -
                         param->log_density(*this, param->value(*this, k), moved);
    }

    // Reverse: release the new group to k, k's drift from the prior and its
    // table from its members.
    const double log_q_reverse =
        -std::log(static_cast<double>(families_after)) -
        std::log(static_cast<double>(empties_after)) +
        log_drift_density(drift[k], drift_a, drift_b) +
        log_tables_density(p[k], release_shape_k) +
        log_pi_proposal_density(pi, counts_old);

    const std::vector<int> new_labels(moved.size(), m_pop);
    last_exchange_evaluated_ = true;
    if (accept_split_merge(m_pop, k, moved, new_labels, std::move(p_m_new),
                           std::move(p_k_new), drift_k_new, params_k_new,
                           std::move(pi_new),
                           static_cast<float>(log_q_reverse - log_q_forward),
                           &saved))
    {
        ++absorb_accept;
    }
}

void Chain::propose_release()
{
    last_exchange_evaluated_ = false;
    const ExchangeForce *force = exchange_force_;
    std::vector<int> families;
    for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
    {
        if (family_clones[g] > 0)
        {
            families.push_back(g);
        }
    }
    std::vector<int> empties;
    for (int kk = 0; kk < params.num_populations; ++kk)
    {
        if (samples_by_population_[kk].empty())
        {
            empties.push_back(kk);
        }
    }
    if (families.empty() or empties.empty())
    {
        return;
    }
    const int family =
        force != nullptr
            ? force->from
            : families[sampler.sample_random_int(0, static_cast<int>(families.size()) - 1)];
    const int k2 =
        force != nullptr
            ? force->to
            : empties[sampler.sample_random_int(0, static_cast<int>(empties.size()) - 1)];
    ++release_attempt;
    last_exchange_family_ = family;
    last_exchange_to_ = k2;

    std::vector<int> clones;
    for (int c = 0; c < static_cast<int>(clone_family.size()); ++c)
    {
        if (in_family(c) and clone_family[c] == family)
        {
            clones.push_back(c);
        }
    }
    const int m_pop = clone_population[clones[0]];
    last_exchange_from_ = m_pop;
    // The group's linked group moves whole, in sample order.
    const AllocationUnits units = allocation_units();
    const int first = clone_carrier_samples(clones[0])[0];
    const std::vector<int> moved = units.samples[units.of[first]];
    const int num_m = static_cast<int>(samples_by_population_[m_pop].size());
    if (2 * static_cast<int>(moved.size()) >= num_m)
    {
        return;
    }
    // Each moved sample's clone of the group, as an absorb gives it one.
    std::vector<int> own(moved.size(), -1);
    for (std::size_t idx = 0; idx < moved.size(); ++idx)
    {
        for (const int c : carried_clones[moved[idx]])
        {
            if (in_family(c) and clone_family[c] == family)
            {
                if (own[idx] >= 0)
                {
                    return;
                }
                own[idx] = c;
            }
        }
        if (own[idx] < 0)
        {
            return;
        }
    }

    // The reverse absorb's allocation (clones numbered by first carrier)
    // and founders, and its rows, scored here: they read m's table and
    // each sample's other clones, which the release leaves as they are.
    std::vector<int> label(clone_founders.size(), -1);
    std::vector<int> clone_of(moved.size());
    std::vector<std::vector<int>> founders;
    std::vector<CarrierRows> rows;
    rows.reserve(moved.size());
    for (std::size_t idx = 0; idx < moved.size(); ++idx)
    {
        const int c = own[idx];
        if (label[c] < 0)
        {
            label[c] = static_cast<int>(founders.size());
            founders.push_back(clone_founders[c]);
        }
        clone_of[idx] = label[c];
        rows.push_back(exchange_rows(moved[idx], m_pop, c));
    }
    last_release_clone_of_ = clone_of;
    last_release_founders_ = founders;
    const double log_clones = exchange_clones(m_pop, moved, rows, clone_of, founders, false);

    std::vector<int> counts_old = population_counts();
    std::vector<int> counts_new = counts_old;
    counts_new[m_pop] -= static_cast<int>(moved.size());
    counts_new[k2] = static_cast<int>(moved.size());
    // Reverse: the absorb of k2 into m, which would draw k2's drift and
    // table from their priors, whose densities at the current values are
    // the stored prior terms.
    float prior_k2_old = drift_prior_new[k2];
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        prior_k2_old += p_prior_new[k2][l];
    }
    const double log_q_reverse =
        -std::log(static_cast<double>(absorb_pairs(counts_new))) + log_clones +
        prior_k2_old + log_pi_proposal_density(pi, counts_old);

    // Apply: drop the group's clones.
    CloneState saved = save_clone_state();
    for (const int c : clones)
    {
        for (const int s : clone_carrier_samples(c))
        {
            auto &held = carried_clones[s];
            held.erase(std::find(held.begin(), held.end(), c));
        }
        leave_family(c);
        clone_carriers[c] = 0;
    }

    // Drift from the prior, table from the members, weights from the
    // counts, as the population split draws them; m keeps its table.
    const float drift_k2_new =
        force != nullptr ? force->drift : sample_drift_prior();
    const Tables shape_k2 = table_proposal_shape(effective_allele_counts(moved),
                                                 drift_to_theta(drift_k2_new));
    Tables p_k2_new = force != nullptr ? force->p_moved : sample_tables(shape_k2);
    Tables p_m_new = p[m_pop];
    std::vector<float> pi_new =
        force != nullptr ? force->pi
                         : sampler.sample_dirichlet(pi_proposal_shape(counts_new), 1e-12f);
    double log_q_forward = -std::log(static_cast<double>(families.size())) -
                           std::log(static_cast<double>(empties.size())) +
                           log_drift_density(drift_k2_new, drift_a, drift_b) +
                           log_tables_density(p_k2_new, shape_k2) +
                           log_pi_proposal_density(pi_new, counts_new);
    std::vector<float> params_k2_new(population_parameters_.size());
    for (std::size_t q = 0; q < population_parameters_.size(); ++q)
    {
        const auto *param = population_parameters_[q];
        params_k2_new[q] = force != nullptr ? force->params[q] : param->draw(*this, moved);
        log_q_forward += param->log_density(*this, params_k2_new[q], moved) -
                         param->log_density(*this, param->value(*this, k2), {});
    }

    last_exchange_evaluated_ = true;
    const std::vector<int> new_labels(moved.size(), k2);
    if (accept_split_merge(m_pop, k2, moved, new_labels, std::move(p_m_new),
                           std::move(p_k2_new), drift_k2_new, params_k2_new,
                           std::move(pi_new),
                           static_cast<float>(log_q_reverse - log_q_forward),
                           &saved))
    {
        ++release_accept;
    }
}
