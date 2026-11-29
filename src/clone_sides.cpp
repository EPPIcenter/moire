// Sides (parent law, second version, (b)): with two parents each clone of a
// related group is at side * (a parent chosen afresh at each locus), or at
// side 1 or 2 (that parent at every locus); every clone of one outcross at
// its block's side. See Chain::CloneMeta::side for the state and its prior,
// and UrnFounderLaw::collapsed_log_mass for the law. Here: the prior's terms,
// the draws that moves making members take, the Gibbs step on each unit's
// side and the updates of the two rates.

#include "chain.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "mcmc_utils.h"

double Chain::member_side_log_norm(int members, double zeta)
{
    // The allowed configurations: no member at a side; one at either side;
    // one at each.
    if (members <= 1)
    {
        return 0.0;
    }
    const double n = members;
    const double log_star = std::log1p(-zeta);
    const double log_side = std::log(zeta / 2.0);
    const double none = n * log_star;
    const double one = std::log(2.0 * n) + log_side + (n - 1.0) * log_star;
    const double two = std::log(n * (n - 1.0)) + 2.0 * log_side + (n - 2.0) * log_star;
    const double high = std::max({none, one, two});
    return high + std::log(std::exp(none - high) + std::exp(one - high) + std::exp(two - high));
}

int Chain::count_member_sides(std::vector<int> const &clones, int except,
                              std::array<int, num_parent_sides> &held) const
{
    held = {0, 0, 0};
    int members = 0;
    for (const int c : clones)
    {
        if (c == except or !side_member(c))
        {
            continue;
        }
        ++members;
        ++held[side_index(clones_[c].side)];
    }
    return members;
}

std::vector<int> Chain::side_units() const
{
    std::vector<int> units;
    std::vector<char> seen;
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        if (!in_family(c))
        {
            continue;
        }
        const int s = outcross_of(c);
        if (s != no_outcross)
        {
            if (static_cast<int>(seen.size()) <= s)
            {
                seen.resize(s + 1, 0);
            }
            if (seen[s])
            {
                continue;
            }
            seen[s] = 1;
        }
        units.push_back(c);
    }
    return units;
}

namespace
{
double beta_log_density(double x, double a, double b)
{
    return (a - 1.0) * std::log(x) + (b - 1.0) * std::log1p(-x) + std::lgamma(a + b) -
           std::lgamma(a) - std::lgamma(b);
}
}  // namespace

double Chain::side_log_prior_sum() const
{
    double res = beta_log_density(member_side_rate, params.member_side_alpha,
                                  params.member_side_beta) +
                 beta_log_density(partial_side_rate, params.partial_side_alpha,
                                  params.partial_side_beta);
    for (const int u : side_units())
    {
        const int side = side_index(clones_[u].side);
        res += side_member(u) ? member_side_log_prior(side) : partial_side_log_prior(side);
    }
    // Each family's members: no side twice, and the normaliser.
    std::vector<std::array<int, num_parent_sides>> held(families_.size(), {0, 0, 0});
    for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
    {
        if (side_member(c))
        {
            ++held[clones_[c].family][side_index(clones_[c].side)];
        }
    }
    for (auto const &h : held)
    {
        if (h[side_index(ParentSide::Parent1)] > 1 or
            h[side_index(ParentSide::Parent2)] > 1)
        {
            return -std::numeric_limits<double>::infinity();
        }
        res -= member_side_log_norm(h[0] + h[1] + h[2]);
    }
    return res;
}

double Chain::draw_member_side(int clone, std::vector<int> const &members)
{
    if (!sides_active())
    {
        return 0.0;
    }
    std::array<int, num_parent_sides> held{};
    count_member_sides(members, clone, held);
    clone_log_weights_.resize(num_parent_sides);
    for (int s = 0; s < num_parent_sides; ++s)
    {
        clone_log_weights_[s] =
            s != side_index(ParentSide::Any) and held[s] > 0
                ? -std::numeric_limits<float>::infinity()
                : static_cast<float>(member_side_log_prior(s));
    }
    clones_[clone].side =
        parent_side(sampler.sample_categorical_log(clone_log_weights_, clone_probs_));
    return member_side_log_density(clone, members);
}

double Chain::member_side_log_density(int clone, std::vector<int> const &members) const
{
    if (!sides_active())
    {
        return 0.0;
    }
    std::array<int, num_parent_sides> held{};
    count_member_sides(members, clone, held);
    double free = 0.0;
    for (int s = 0; s < num_parent_sides; ++s)
    {
        if (s == side_index(ParentSide::Any) or held[s] == 0)
        {
            free += std::exp(member_side_log_prior(s));
        }
    }
    return member_side_log_prior(side_index(clones_[clone].side)) - std::log(free);
}

double Chain::draw_member_sides(std::vector<int> const &members)
{
    if (!sides_active())
    {
        return 0.0;
    }
    const int n = static_cast<int>(members.size());
    for (const int c : members)
    {
        clones_[c].side = ParentSide::Any;
    }
    if (n == 0)
    {
        return 0.0;
    }
    // The configuration by its weight (none; one at side 1; one at side 2;
    // one at each), then its members uniformly: each assignment so drawn
    // has its prior product over Z_n.
    const double log_star = member_side_log_prior(side_index(ParentSide::Any));
    const double log_side = member_side_log_prior(side_index(ParentSide::Parent1));
    clone_log_weights_.assign(
        {static_cast<float>(n * log_star),
         static_cast<float>(std::log(static_cast<double>(n)) + log_side + (n - 1) * log_star),
         static_cast<float>(std::log(static_cast<double>(n)) + log_side + (n - 1) * log_star),
         n >= 2 ? static_cast<float>(std::log(static_cast<double>(n) * (n - 1)) +
                                     2.0 * log_side + (n - 2) * log_star)
                : -std::numeric_limits<float>::infinity()});
    const int config = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
    if (config == side_index(ParentSide::Parent1) or
        config == side_index(ParentSide::Parent2))
    {
        clones_[members[sampler.sample_random_int(0, n - 1)]].side = parent_side(config);
    }
    else if (config == 3)
    {
        const int first = sampler.sample_random_int(0, n - 1);
        int second = sampler.sample_random_int(0, n - 2);
        second += second >= first;
        clones_[members[first]].side = ParentSide::Parent1;
        clones_[members[second]].side = ParentSide::Parent2;
    }
    return member_sides_log_density(members);
}

double Chain::member_sides_log_density(std::vector<int> const &members) const
{
    if (!sides_active())
    {
        return 0.0;
    }
    std::array<int, num_parent_sides> held{0, 0, 0};
    double res = 0.0;
    for (const int c : members)
    {
        const int side = side_index(clones_[c].side);
        ++held[side];
        res += member_side_log_prior(side);
    }
    if (held[side_index(ParentSide::Parent1)] > 1 or
        held[side_index(ParentSide::Parent2)] > 1)
    {
        return -std::numeric_limits<double>::infinity();
    }
    return res - member_side_log_norm(static_cast<int>(members.size()));
}

void Chain::update_clone_sides(int iteration)
{
    if (!sides_active() or !families_active())
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    collect_family_members();
    std::vector<int> unit;
    std::vector<int> units;
    std::array<double, num_parent_sides> weights{};
    std::array<int, num_parent_sides> held{};
    for (int g = 0; g < static_cast<int>(families_.size()); ++g)
    {
        auto const &members = family_members_[g];
        if (members.empty())
        {
            continue;
        }
        // The units: each member, each partial member alone in its block,
        // each outcross at its first clone.
        units.clear();
        for (const int c : members)
        {
            const int s = outcross_of(c);
            if (s == no_outcross or std::none_of(units.begin(), units.end(),
                                                 [&](int u) { return clones_[u].outcross == s; }))
            {
                units.push_back(c);
            }
        }
        sampler.shuffle_vec(units);
        const int k = families_[g].population;
        // Alone, its founders do not read the side: the prior.
        const bool read = families_[g].clones >= 2;
        for (const int c : units)
        {
            const int s = outcross_of(c);
            unit.assign(1, c);
            if (s != no_outcross)
            {
                unit.clear();
                for (const int d : members)
                {
                    if (clones_[d].outcross == s)
                    {
                        unit.push_back(d);
                    }
                }
            }
            const bool member = side_member(c);
            if (member)
            {
                count_member_sides(members, c, held);
            }
            for (int side = 0; side < num_parent_sides; ++side)
            {
                if (member and side != side_index(ParentSide::Any) and held[side] > 0)
                {
                    weights[side] = -std::numeric_limits<double>::infinity();
                    continue;
                }
                weights[side] =
                    member ? member_side_log_prior(side) : partial_side_log_prior(side);
                if (!read)
                {
                    continue;
                }
                for (const int d : unit)
                {
                    clones_[d].side = parent_side(side);
                }
                for (int l = 0; l < num_loci; ++l)
                {
                    weights[side] +=
                        family_locus_log_mass(g, p[k][l], members, -1, l, nullptr);
                }
            }
            const double high = *std::max_element(weights.begin(), weights.end());
            clone_log_weights_.clear();
            for (const double w : weights)
            {
                clone_log_weights_.push_back(static_cast<float>(w - high));
            }
            const ParentSide side =
                parent_side(sampler.sample_categorical_log(clone_log_weights_, clone_probs_));
            for (const int d : unit)
            {
                clones_[d].side = side;
            }
        }
    }
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

double Chain::member_side_log_target(double x, int sided, int star,
                                     std::vector<int> const &family_members) const
{
    // zeta = expit(x): its Beta prior, the members' sides and each
    // family's normaliser, and the Jacobian zeta (1 - zeta).
    const double log_zeta = -std::log1p(std::exp(-x));
    const double log_not_zeta = -std::log1p(std::exp(x));
    const double zeta = std::exp(log_zeta);
    double res = (params.member_side_alpha + sided) * log_zeta +
                 (params.member_side_beta + star) * log_not_zeta;
    for (const int n : family_members)
    {
        res -= member_side_log_norm(n, zeta);
    }
    return res;
}

void Chain::update_side_rates(int iteration)
{
    if (!sides_active() or !families_active())
    {
        return;
    }
    // omega from its Beta conditional given the partial units' sides.
    int partial_sided = 0;
    int partial_star = 0;
    int sided = 0;
    int star = 0;
    std::vector<int> members(families_.size(), 0);
    for (const int u : side_units())
    {
        if (side_member(u))
        {
            ++(clones_[u].has_side() ? sided : star);
            ++members[clones_[u].family];
        }
        else
        {
            ++(clones_[u].has_side() ? partial_sided : partial_star);
        }
    }
    partial_side_rate = sampler.sample_beta(params.partial_side_alpha + partial_sided,
                                            params.partial_side_beta + partial_star,
                                            min_sampled, max_fraction);
    // zeta by slice sampling on the logit scale: the families' normalisers
    // read it, so its conditional is not a Beta. Families of two or more
    // members only, as Z_0 = Z_1 = 1.
    members.erase(std::remove_if(members.begin(), members.end(), [](int n) { return n < 2; }),
                  members.end());
    const double zeta = member_side_rate;
    member_side_rate = static_cast<float>(slice_logit(
        std::log(zeta) - std::log1p(-zeta),
        [&](double x) { return member_side_log_target(x, sided, star, members); }));
    member_side_rate = std::clamp(member_side_rate, min_sampled, max_fraction);
    calculate_clone_hyper_prior();
    prior = calc_new_prior();
}

void Chain::fill_side_priors(std::vector<int> const &members, SideTerms &terms) const
{
    terms.sides = sides_active() ? 3 : 1;
    terms.member_prior.fill(0.0);
    terms.partial_prior.fill(0.0);
    if (!sides_active())
    {
        return;
    }
    std::array<int, num_parent_sides> held{};
    const int n = count_member_sides(members, -1, held);
    for (int s = 0; s < 3; ++s)
    {
        terms.member_prior[s] = member_side_join_log_prior(s, n, held);
        terms.partial_prior[s] = partial_side_log_prior(s);
    }
}

void Chain::side_level_products(SideTerms const &terms,
                                std::vector<double> const *const *fresh, int num_fresh,
                                double const *base_logs)
{
    // A side whose parts equal an earlier side's takes its products: with
    // no clone of the family at a side, the parents are exchangeable and
    // every side's predictive is the same.
    level_parts_.clear();
    for (int s = 0; s < terms.sides; ++s)
    {
        side_block_[s] = static_cast<int>(level_parts_.size());
        for (int t = 0; t < s; ++t)
        {
            if (terms.part[s] == terms.part[t])
            {
                side_block_[s] = side_block_[t];
                break;
            }
        }
        if (side_block_[s] == static_cast<int>(level_parts_.size()))
        {
            level_parts_.push_back(&terms.part[s]);
        }
    }
    level_products(fresh, num_fresh, level_parts_.data(), static_cast<int>(level_parts_.size()),
                   base_logs);
}

double Chain::side_level_log_sum_at(SideTerms const &terms, int f, double partial_log_factor)
{
    side_weights_.fill(-std::numeric_limits<double>::infinity());
    const int parts = static_cast<int>(level_parts_.size());
    for (int s = 0; s < terms.sides; ++s)
    {
        const double member = terms.member_log[s] + terms.member_prior[s];
        side_weights_[s] = level_log_sum_at(member, f, f * parts + side_block_[s],
                                            partial_log_factor + terms.partial_prior[s]);
    }
    if (terms.sides == 1)
    {
        return side_weights_[0];
    }
    return UtilFunctions::logSumExp(side_weights_.begin(), side_weights_.end());
}

double Chain::side_level_log_sum(SideTerms const &terms, std::vector<double> const &fresh,
                                 double partial_log_factor)
{
    if (descent_active() and fresh_positive(fresh))
    {
        const std::vector<double> *fresh_ptr = &fresh;
        side_level_products(terms, &fresh_ptr, 1);
        return side_level_log_sum_at(terms, 0, partial_log_factor);
    }
    side_weights_.fill(-std::numeric_limits<double>::infinity());
    for (int s = 0; s < terms.sides; ++s)
    {
        const double member = terms.member_log[s] + terms.member_prior[s];
        side_weights_[s] =
            descent_active()
                ? descent_level_weights(member, terms.part[s], fresh,
                                        partial_log_factor + terms.partial_prior[s])
                : member;
    }
    if (terms.sides == 1)
    {
        return side_weights_[0];
    }
    return UtilFunctions::logSumExp(side_weights_.begin(), side_weights_.end());
}

int Chain::draw_side_level(SideTerms const &terms, std::vector<double> const &fresh,
                           double partial_log_factor, int &level)
{
    int side = side_index(ParentSide::Any);
    if (terms.sides > 1)
    {
        const double high = *std::max_element(side_weights_.begin(), side_weights_.end());
        clone_log_weights_.clear();
        for (const double w : side_weights_)
        {
            clone_log_weights_.push_back(static_cast<float>(w - high));
        }
        side = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
    }
    level = full_member_descent;
    if (descent_active())
    {
        descent_level_weights(terms.member_log[side] + terms.member_prior[side],
                              terms.part[side], fresh,
                              partial_log_factor + terms.partial_prior[side]);
        level = draw_descent_level();
    }
    return side;
}

double Chain::side_outsider_level_log_sum(SideTerms const &terms,
                                          std::vector<std::vector<double>> const &fresh_at,
                                          int origin, double partial_log_factor,
                                          std::vector<double> const *base_logs)
{
    const int sites = static_cast<int>(p.size());
    // The sites whose fresh masses are all positive in one pass.
    level_fresh_.clear();
    level_fresh_site_.assign(sites, -1);
    for (int e = 0; e < sites and descent_active(); ++e)
    {
        if (fresh_positive(fresh_at[e]))
        {
            level_fresh_site_[e] = static_cast<int>(level_fresh_.size());
            level_fresh_.push_back(&fresh_at[e]);
        }
    }
    if (!level_fresh_.empty())
    {
        side_level_products(terms, level_fresh_.data(), static_cast<int>(level_fresh_.size()),
                            fresh_base_logs(base_logs));
    }
    outsider_weights_.resize(sites);
    for (int e = 0; e < sites; ++e)
    {
        const int f = level_fresh_site_[e];
        outsider_weights_[e] =
            outsider_log_prior(e, origin) +
            (f >= 0 ? side_level_log_sum_at(terms, f, partial_log_factor)
                    : side_level_log_sum(terms, fresh_at[e], partial_log_factor));
    }
    return UtilFunctions::logSumExp(outsider_weights_.begin(), outsider_weights_.end());
}

int Chain::draw_side_outsider_level(SideTerms const &terms,
                                    std::vector<std::vector<double>> const &fresh_at,
                                    double partial_log_factor, int &side, int &level)
{
    origin_draw_.assign(outsider_weights_.begin(), outsider_weights_.end());
    const int e = sampler.sample_categorical_log(origin_draw_, origin_probs_);
    side_level_log_sum(terms, fresh_at[e], partial_log_factor);
    side = draw_side_level(terms, fresh_at[e], partial_log_factor, level);
    return e;
}

double Chain::draw_lone_side(int clone)
{
    if (!sides_active())
    {
        return 0.0;
    }
    const bool member = !clone_is_partial(clone);
    clone_log_weights_.resize(num_parent_sides);
    for (int s = 0; s < num_parent_sides; ++s)
    {
        clone_log_weights_[s] = static_cast<float>(member ? member_side_log_prior(s)
                                                          : partial_side_log_prior(s));
    }
    clones_[clone].side =
        parent_side(sampler.sample_categorical_log(clone_log_weights_, clone_probs_));
    return lone_side_log_density(clone);
}

double Chain::lone_side_log_density(int clone) const
{
    if (!sides_active())
    {
        return 0.0;
    }
    const bool member = !clone_is_partial(clone);
    const int side = side_index(clones_[clone].side);
    return member ? member_side_log_prior(side) : partial_side_log_prior(side);
}
