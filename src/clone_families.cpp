// Clone families (ADR-0015): shared clones related by a recent ancestor.
//
// Shared clones join clone families by a Chinese restaurant process with
// family concentration delta. A family has a family founder at each locus,
// a draw from its population's table p, and a clone's founder copies it with
// the family copying rate phi and is otherwise a fresh draw from p. The
// family founders are summed out: at a locus, a family's clone founders
// have probability
//   Q = sum_a p_a prod_c [phi 1(F_c = a) + (1 - phi) p_(F_c)],
// which for a clone alone is p_(F_c), so a clone alone in its family has
// exactly ADR-0014's founder prior. The founder prior is then the sum over
// families of log Q (calculate_founder_prior). One population only for now.
//
// With the family founder posterior w(a) = p_a prod_c [...] / Q, a further
// clone's founder has the predictive (1 - phi) p_a + phi w(a): it copies a
// family founder drawn from w, or is fresh. The moves use it in three
// places: a clone's family Gibbs step (the predictive of each family at the
// clone's founders), its founders' Gibbs step (the predictive of its family
// without it, in place of p), and a new clone in the slot move (summed over
// its founders for each family it could join).

#include "chain.h"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "mcmc_utils.h"

void Chain::initialize_families()
{
    clone_family.clear();
    family_clones.clear();
    family_pred_.clear();
    family_pred_stale_.clear();
    if (!params.clone_families)
    {
        return;
    }
    // Clones start empty, so families do too, and the rates start at their
    // prior means so that starting the layer spends no draws.
    family_copying_rate = params.family_copy_alpha /
                          (params.family_copy_alpha + params.family_copy_beta);
    family_concentration =
        params.family_concentration_shape / params.family_concentration_rate;
    family_copying_var = 1.0f;
    family_copying_accept = 0;
}

double Chain::family_locus_log_mass(int k, std::vector<int> const &clones,
                                    int except, int locus,
                                    std::vector<double> *predictive)
{
    const auto &table = p[k][locus];
    const std::size_t num_alleles = table.size();
    int n = 0;
    int last = -1;
    for (const int c : clones)
    {
        if (c != except)
        {
            ++n;
            last = clone_founders[c][locus];
        }
    }
    if (n == 0 or (n == 1 and predictive == nullptr))
    {
        if (predictive != nullptr)
        {
            predictive->assign(table.begin(), table.end());
        }
        return n == 0 ? 0.0 : std::log(static_cast<double>(table[last]));
    }
    // Each clone contributes (1 - phi) p_(F_c) at every family founder and
    // a further phi at its own: factor out the first, and the second is a
    // factor 1 + phi / ((1 - phi) p_a) per clone with founder a.
    const double phi = family_copying_rate;
    const double log_fresh = std::log1p(-phi);
    family_allele_counts_.assign(num_alleles, 0);
    double res = 0.0;
    for (const int c : clones)
    {
        if (c != except)
        {
            const int a = clone_founders[c][locus];
            ++family_allele_counts_[a];
            res += log_fresh + std::log(static_cast<double>(table[a]));
        }
    }
    family_log_weights_.resize(num_alleles);
    for (std::size_t a = 0; a < num_alleles; ++a)
    {
        const double pa = table[a];
        family_log_weights_[a] = std::log(pa);
        if (family_allele_counts_[a] > 0)
        {
            family_log_weights_[a] +=
                family_allele_counts_[a] * std::log1p(phi / ((1.0 - phi) * pa));
        }
    }
    const double total =
        UtilFunctions::logSumExp(family_log_weights_.begin(), family_log_weights_.end());
    if (predictive != nullptr)
    {
        predictive->resize(num_alleles);
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            (*predictive)[a] =
                (1.0 - phi) * table[a] +
                phi * std::exp(family_log_weights_[a] - total);
        }
    }
    return res + total;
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
        if (clone_carriers[c] > 0)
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
        family_pred_.emplace_back();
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
    family_pred_stale_[family] = 1;
}

void Chain::count_family_clones()
{
    if (!params.clone_families)
    {
        return;
    }
    int size = static_cast<int>(family_clones.size());
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (clone_carriers[c] > 0)
        {
            size = std::max(size, clone_family[c] + 1);
        }
    }
    family_clones.assign(size, 0);
    family_pred_.resize(size);
    family_pred_stale_.assign(size, 1);
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (clone_carriers[c] > 0)
        {
            ++family_clones[clone_family[c]];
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
        if (clone_carriers[c] > 0 and clone_family[c] == family)
        {
            members.push_back(static_cast<int>(c));
        }
    }
    family_pred_[family].resize(num_loci);
    const int k = clone_population[members[0]];
    for (int l = 0; l < num_loci; ++l)
    {
        family_locus_log_mass(k, members, -1, l, &family_pred_[family][l]);
    }
    family_pred_stale_[family] = 0;
}

void Chain::append_family_options(int population, double log_new_clone)
{
    const std::size_t num_loci = genotyping_data.num_loci;
    // exp(temp * clone_with_ - peak) per locus, shared by every family.
    family_tilt_.resize(num_loci);
    double log_peaks = 0.0;
    double new_lik = 0.0;
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        const auto &with = clone_with_[l];
        const double peak = temp * *std::max_element(with.begin(), with.end());
        log_peaks += peak;
        family_tilt_[l].resize(with.size());
        double mass = 0.0;
        for (std::size_t a = 0; a < with.size(); ++a)
        {
            family_tilt_[l][a] = std::exp(temp * with[a] - peak);
            mass += p[population][l][a] * family_tilt_[l][a];
        }
        new_lik += std::log(mass);
    }
    int clones = 0;
    for (const int n_g : family_clones)
    {
        clones += n_g;
    }
    const double delta = family_concentration;
    const double log_seat = std::log(clones + delta);

    // A new family: the new clone's founders fresh from the table.
    family_options_.assign(1, -1);
    clone_choices_.push_back(new_clone_choice);
    clone_log_weights_.push_back(static_cast<float>(
        log_new_clone + std::log(delta) - log_seat + new_lik + log_peaks));
    // Each family, the new clone's founders from its predictive. All
    // families are in the sample's population at K = 1.
    for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
    {
        if (family_clones[g] == 0)
        {
            continue;
        }
        if (family_pred_stale_[g])
        {
            refresh_family_pred(g);
        }
        double lik = 0.0;
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            const auto &pred = family_pred_[g][l];
            double mass = 0.0;
            for (std::size_t a = 0; a < pred.size(); ++a)
            {
                mass += pred[a] * family_tilt_[l][a];
            }
            lik += std::log(mass);
        }
        clone_choices_.push_back(new_clone_choice -
                                 static_cast<int>(family_options_.size()));
        family_options_.push_back(g);
        clone_log_weights_.push_back(static_cast<float>(
            log_new_clone + std::log(static_cast<double>(family_clones[g])) -
            log_seat + lik + log_peaks));
    }
}

int Chain::new_clone_in_family(int population, int option)
{
    const std::size_t num_loci = genotyping_data.num_loci;
    const int family = family_options_[option];
    const int id = claim_clone_id(population);
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        const auto &table = p[population][l];
        clone_log_weights_.resize(table.size());
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            const double prior = family < 0 ? static_cast<double>(table[a])
                                            : family_pred_[family][l][a];
            clone_log_weights_[a] = static_cast<float>(
                std::log(prior) + temp * clone_with_[l][a]);
        }
        clone_founders[id][l] =
            sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
    }
    join_family(id, family < 0 ? free_family_id() : family);
    return id;
}

void Chain::update_clone_families(int iteration)
{
    if (!params.clone_families)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    collect_family_members();
    std::vector<int> order;
    for (int c = 0; c < static_cast<int>(clone_carriers.size()); ++c)
    {
        if (clone_carriers[c] > 0)
        {
            order.push_back(c);
        }
    }
    sampler.shuffle_vec(order);
    const double log_delta = std::log(static_cast<double>(family_concentration));
    std::vector<double> pred;

    for (const int c : order)
    {
        const int k = clone_population[c];
        const int g0 = clone_family[c];
        auto &old_members = family_members_[g0];
        old_members.erase(std::find(old_members.begin(), old_members.end(), c));
        leave_family(c);

        // Each family, by its clones and the predictive of c's founders;
        // or a new family, c's founders fresh from the table. The Ewens
        // denominator is the same for every option.
        family_options_.clear();
        clone_log_weights_.clear();
        for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
        {
            if (family_clones[g] == 0)
            {
                continue;
            }
            double w = std::log(static_cast<double>(family_clones[g]));
            for (int l = 0; l < num_loci; ++l)
            {
                family_locus_log_mass(k, family_members_[g], -1, l, &pred);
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
    if (!params.clone_families)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const auto prop_adj = sampler.sample_constrained(
        family_copying_rate, family_copying_var, min_sampled, max_fraction);
    const float prev = family_copying_rate;
    family_copying_rate = std::get<0>(prop_adj);
    // phi enters only the founder prior and its own prior.
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    const double new_prior = calc_new_prior();
    const bool reject = mh_reject(llik * temp + new_prior - get_posterior() +
                                  std::get<1>(prop_adj));
    if (reject)
    {
        family_copying_rate = prev;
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
    adapt_logit_step(family_copying_var, family_copying_accept, iteration);
}

// Escobar and West (1995), section 6, as for the clone concentration: given
// an auxiliary x ~ Beta(delta + 1, C) over the C clones, delta is a
// two-component mixture of Gamma draws with rate b - log x, shapes a + F and
// a + F - 1 for F families, weighted (a + F - 1) : C (b - log x).
void Chain::update_family_concentration(int iteration)
{
    if (!params.clone_families)
    {
        return;
    }
    int clones = 0;
    int families = 0;
    for (const int n_g : family_clones)
    {
        if (n_g > 0)
        {
            clones += n_g;
            ++families;
        }
    }
    const float shape = params.family_concentration_shape;
    float rate = params.family_concentration_rate;
    float draw_shape = shape;
    if (clones > 0)
    {
        const float aux = sampler.sample_beta(family_concentration + 1.0f,
                                              static_cast<float>(clones),
                                              min_sampled, max_fraction);
        rate -= std::log(aux);
        const float odds = (shape + families - 1.0f) / (clones * rate);
        draw_shape = shape + families -
                     (sampler.sample_unif() < odds / (1.0f + odds) ? 0.0f : 1.0f);
    }
    family_concentration =
        std::max(sampler.sample_gamma(draw_shape, 1.0f / rate), min_sampled);
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}
