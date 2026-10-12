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
// families of log Q (calculate_founder_prior). A family, its clones and
// their carriers share one population, and Q takes that population's table.
//
// With the family founder posterior w(a) = p_a prod_c [...] / Q, a further
// clone's founder has the predictive (1 - phi) p_a + phi w(a): it copies a
// family founder drawn from w, or is fresh. The moves use it in three
// places: a clone's family Gibbs step (the predictive of each family at the
// clone's founders), its founders' Gibbs step (the predictive of its family
// without it, in place of p), and a new clone in the slot move (summed over
// its founders for each family it could join).
//
// At K > 1 the group-label move acts on family groups: clones linked
// through carriers of several or through a family. Given its family
// founders, a family group's founders factorise over its clone groups
// (parts), so the move sums each family founder over its classes (the
// alleles some clone of the family sees, and one class for the rest), and
// within that each part's clone classes as ADR-0014's move does; a clone's
// factor is (1 - phi) times its class's table mass, plus phi when the
// family founder falls in that class.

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
    family_population_.clear();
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

double Chain::family_locus_log_mass(std::vector<float> const &table,
                                    std::vector<int> const &clones, int except,
                                    int locus, std::vector<double> *predictive)
{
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
        family_population_.push_back(-1);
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
    family_population_[family] = clone_population[clone];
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
    family_population_.assign(size, -1);
    family_pred_.resize(size);
    family_pred_stale_.assign(size, 1);
    for (std::size_t c = 0; c < clone_family.size(); ++c)
    {
        if (clone_carriers[c] > 0)
        {
            ++family_clones[clone_family[c]];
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
        if (clone_carriers[c] > 0)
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
        if (clone_carriers[c] > 0 and clone_family[c] == family)
        {
            members.push_back(static_cast<int>(c));
        }
    }
    family_pred_[family].resize(num_loci);
    const int k = clone_population[members[0]];
    for (int l = 0; l < num_loci; ++l)
    {
        family_locus_log_mass(p[k][l], members, -1, l, &family_pred_[family][l]);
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
    // Each family of the sample's population, the new clone's founders
    // from its predictive.
    for (int g = 0; g < static_cast<int>(family_clones.size()); ++g)
    {
        if (family_clones[g] == 0 or family_population_[g] != population)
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
    index_family_populations();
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
                family_locus_log_mass(p[k][l], family_members_[g], -1, l, &pred);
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

Chain::FamilyGroupLayout Chain::family_group_layout(CloneGroup const &group) const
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
        if (family_clones[f] > 1)
        {
            if (index[f] < 0)
            {
                index[f] = static_cast<int>(layout.families.size());
                layout.families.emplace_back();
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
    const int num_families = static_cast<int>(layout.families.size());
    const int num_alleles = genotyping_data.num_alleles[locus];
    out.parts.resize(num_parts);
    out.fits = true;
    // The alleles each family's clones see, from their part classes.
    std::vector<std::vector<char>> seen(num_families,
                                        std::vector<char>(num_alleles, 0));
    for (int h = 0; h < num_parts; ++h)
    {
        group_locus_classes(layout.parts[h], locus, out.parts[h]);
        out.fits = out.fits and
                   out.parts[h].configurations <= max_group_founder_classes;
        for (std::size_t r = 0; r < layout.parts[h].clones.size(); ++r)
        {
            const int f = layout.family_index[h][r];
            if (f < 0)
            {
                continue;
            }
            for (const int a : out.parts[h].alleles[r])
            {
                seen[f][a] = 1;
            }
        }
    }
    out.alleles.assign(num_families, {});
    out.rest.assign(num_families, {});
    out.radix.assign(num_families, 0);
    out.configurations = 1;
    for (int f = 0; f < num_families; ++f)
    {
        for (int a = 0; a < num_alleles; ++a)
        {
            (seen[f][a] ? out.alleles[f] : out.rest[f]).push_back(a);
        }
        out.radix[f] = static_cast<int>(out.alleles[f].size()) +
                       (out.rest[f].empty() ? 0 : 1);
        // Saturates past the bound rather than overflow.
        out.configurations = std::min(out.configurations * out.radix[f],
                                      max_group_founder_classes + 1);
    }
    out.fits = out.fits and out.configurations <= max_group_founder_classes;
}

double Chain::family_clone_log_factor(FamilyGroupClasses const &classes,
                                      FamilyGroupScore const &score, int part,
                                      int r, int family, int d, int b) const
{
    const double log_mass = score.log_mass[part][r][d];
    if (family < 0)
    {
        return log_mass;
    }
    auto const &seen = classes.parts[part].alleles[r];
    const bool rest_class = d == static_cast<int>(seen.size());
    bool in_class;
    if (b < static_cast<int>(classes.alleles[family].size()))
    {
        // The family founder is allele a: in the clone's class if that is
        // a itself, or is the rest and the clone's carriers do not see a.
        const int a = classes.alleles[family][b];
        in_class = rest_class
                       ? std::find(seen.begin(), seen.end(), a) == seen.end()
                       : seen[d] == a;
    }
    else
    {
        // The family's rest: no clone of the family sees it, so it is in
        // every clone's rest.
        in_class = rest_class;
    }
    const double phi = family_copying_rate;
    return std::log((1.0 - phi) * std::exp(log_mass) + (in_class ? phi : 0.0));
}

void Chain::family_part_log_weights(FamilyGroupLayout const &layout,
                                    FamilyGroupClasses const &classes,
                                    FamilyGroupScore const &score, int part,
                                    std::vector<int> const &family_class,
                                    std::vector<double> &out) const
{
    auto const &cl = classes.parts[part];
    const int num_clones = static_cast<int>(layout.parts[part].clones.size());
    out.assign(score.tx[part].begin(), score.tx[part].end());
    for (int t = 0; t < cl.configurations; ++t)
    {
        int rem = t;
        for (int r = 0; r < num_clones; ++r)
        {
            const int d = rem % cl.radix[r];
            rem /= cl.radix[r];
            const int f = layout.family_index[part][r];
            out[t] += family_clone_log_factor(classes, score, part, r, f, d,
                                              f < 0 ? 0 : family_class[f]);
        }
    }
}

void Chain::score_family_group(FamilyGroupLayout const &layout, int locus, int k,
                               FamilyGroupClasses const &classes,
                               FamilyGroupScore &out)
{
    const auto &table = p[k][locus];
    const int num_parts = static_cast<int>(layout.parts.size());
    const int num_families = static_cast<int>(layout.families.size());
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
    std::vector<int> founders;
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
                const int i = part.samples[s];
                if (genotyping_data.is_missing(locus, i))
                {
                    continue;
                }
                founders.clear();
                for (const int r : held[s])
                {
                    const int d = clone_class[r];
                    founders.push_back(d < static_cast<int>(cl.alleles[r].size())
                                           ? cl.alleles[r][d]
                                           : cl.rest[r][0]);
                }
                tx += calc_transmission_process(latent_genotypes_new[locus][i],
                                                table, sample_law(i), founders);
            }
            out.tx[h][t] = temp * tx;
        }
    }

    // Each joint family founder class: the family founders' masses, and
    // each part summed over its clone classes given them.
    out.family_log_mass.resize(num_families);
    for (int f = 0; f < num_families; ++f)
    {
        class_log_mass(classes.alleles[f], classes.rest[f],
                       out.family_log_mass[f]);
    }
    out.by_family_class.assign(classes.configurations, 0.0);
    std::vector<int> family_class(num_families, 0);
    std::vector<double> part_weights;
    for (int b = 0; b < classes.configurations; ++b)
    {
        int rem = b;
        double w = 0.0;
        for (int f = 0; f < num_families; ++f)
        {
            family_class[f] = rem % classes.radix[f];
            rem /= classes.radix[f];
            w += out.family_log_mass[f][family_class[f]];
        }
        for (int h = 0; h < num_parts; ++h)
        {
            family_part_log_weights(layout, classes, out, h, family_class,
                                    part_weights);
            w += UtilFunctions::logSumExp(part_weights.begin(), part_weights.end());
        }
        out.by_family_class[b] = w;
    }
    out.total = UtilFunctions::logSumExp(out.by_family_class.begin(),
                                         out.by_family_class.end());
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

    // Then, under that population, the family founder classes, each part's
    // clone classes given them, and the founders within their classes.
    const int num_families = static_cast<int>(layout.families.size());
    const double phi = family_copying_rate;
    std::vector<int> family_class(num_families);
    std::vector<int> family_founder(num_families);
    std::vector<double> part_weights;
    for (int l = 0; l < num_loci; ++l)
    {
        auto const &cl = classes[l];
        auto const &score = scores[k_new][l];
        const auto &table = p[k_new][l];
        clone_log_weights_.assign(score.by_family_class.begin(),
                                  score.by_family_class.end());
        int rem = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
        for (int f = 0; f < num_families; ++f)
        {
            family_class[f] = rem % cl.radix[f];
            rem /= cl.radix[f];
            // A family founder in the family's rest is drawn when a clone
            // needs it.
            family_founder[f] =
                family_class[f] < static_cast<int>(cl.alleles[f].size())
                    ? cl.alleles[f][family_class[f]]
                    : -1;
        }
        for (int h = 0; h < static_cast<int>(layout.parts.size()); ++h)
        {
            auto const &part_cl = cl.parts[h];
            family_part_log_weights(layout, cl, score, h, family_class,
                                    part_weights);
            clone_log_weights_.assign(part_weights.begin(), part_weights.end());
            int t = sampler.sample_categorical_log(clone_log_weights_, clone_probs_);
            for (std::size_t r = 0; r < layout.parts[h].clones.size(); ++r)
            {
                const int d = t % part_cl.radix[r];
                t /= part_cl.radix[r];
                const int c = layout.parts[h].clones[r];
                if (d < static_cast<int>(part_cl.alleles[r].size()))
                {
                    clone_founders[c][l] = part_cl.alleles[r][d];
                    continue;
                }
                const int f = layout.family_index[h][r];
                if (f >= 0 and family_founder[f] < 0)
                {
                    clone_log_weights_.clear();
                    for (const int a : cl.rest[f])
                    {
                        clone_log_weights_.push_back(std::log(table[a]));
                    }
                    family_founder[f] = cl.rest[f][sampler.sample_categorical_log(
                        clone_log_weights_, clone_probs_)];
                }
                // Within its rest: from the table, or copying the family
                // founder with phi.
                clone_log_weights_.clear();
                for (const int a : part_cl.rest[r])
                {
                    const double w =
                        f < 0 ? static_cast<double>(table[a])
                              : (1.0 - phi) * table[a] +
                                    (a == family_founder[f] ? phi : 0.0);
                    clone_log_weights_.push_back(static_cast<float>(std::log(w)));
                }
                clone_founders[c][l] = part_cl.rest[r][sampler.sample_categorical_log(
                    clone_log_weights_, clone_probs_)];
            }
        }
    }
    return k_new;
}
