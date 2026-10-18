#include "family_founder_law.h"

#include <algorithm>
#include <array>
#include <cmath>

#include "mcmc_utils.h"

double StarFounderLaw::locus_log_mass(int family, int locus,
                                      std::vector<float> const &table,
                                      std::vector<int> const &founders,
                                      std::vector<double> *predictive)
{
    const std::size_t num_alleles = table.size();
    const int n = static_cast<int>(founders.size());
    if (n == 0 or (n == 1 and predictive == nullptr))
    {
        if (predictive != nullptr)
        {
            predictive->assign(table.begin(), table.end());
        }
        return n == 0 ? 0.0 : std::log(static_cast<double>(table[founders[0]]));
    }
    // Each clone contributes (1 - phi) p_(F_c) at every family founder and
    // a further phi at its own: factor out the first, and the second is a
    // factor 1 + phi / ((1 - phi) p_a) per clone with founder a. So
    // Q / prod_c (1 - phi) p_(F_c) = Z = sum_a p_a (1 + r_a)^(n_a), and an
    // allele no clone holds adds only its table mass.
    const double phi = copying_rate;
    const double log_fresh = std::log1p(-phi);
    allele_counts_.assign(num_alleles, 0);
    held_.clear();
    double res = 0.0;
    for (const int a : founders)
    {
        if (allele_counts_[a]++ == 0)
        {
            held_.push_back(a);
        }
        res += log_fresh + std::log(static_cast<double>(table[a]));
    }
    double rest = 0.0;
    for (std::size_t a = 0; a < num_alleles; ++a)
    {
        if (allele_counts_[a] == 0)
        {
            rest += table[a];
        }
    }
    log_weights_.clear();
    if (rest > 0.0)
    {
        log_weights_.push_back(std::log(rest));
    }
    for (const int a : held_)
    {
        const double pa = table[a];
        log_weights_.push_back(std::log(pa) +
                               allele_counts_[a] * std::log1p(phi / ((1.0 - phi) * pa)));
    }
    const double total =
        UtilFunctions::logSumExp(log_weights_.begin(), log_weights_.end());
    if (predictive != nullptr)
    {
        // A held allele's share of Z is exp(its weight - total); any other
        // allele's is its table mass over Z.
        const double fresh_share = std::exp(-total);
        predictive->resize(num_alleles);
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            (*predictive)[a] = (1.0 - phi) * table[a] + phi * table[a] * fresh_share;
        }
        const std::size_t first = rest > 0.0 ? 1 : 0;
        for (std::size_t h = 0; h < held_.size(); ++h)
        {
            const int a = held_[h];
            (*predictive)[a] =
                (1.0 - phi) * table[a] + phi * std::exp(log_weights_[first + h] - total);
        }
    }
    return res + total;
}

double StarFounderLaw::pieces_locus_log_mass(std::vector<float> const &table,
                                             std::vector<double> const &rows_a,
                                             std::vector<double> const &rows_b) const
{
    // Two clones of one family at the locus, their founders and the family
    // founder G summed out: sum_G p_G prod_piece [phi exp(R(G)) + (1 - phi)
    // sum_F p_F exp(R(F))].
    const std::size_t num_alleles = table.size();
    const double log_phi = std::log(static_cast<double>(copying_rate));
    const double log_fresh = std::log1p(-static_cast<double>(copying_rate));
    std::vector<double> terms(num_alleles);
    std::array<double, 2> log_fresh_mass{};
    std::array<std::vector<double> const *, 2> piece_rows{&rows_a, &rows_b};
    for (int piece = 0; piece < 2; ++piece)
    {
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            terms[a] = std::log(static_cast<double>(table[a])) + (*piece_rows[piece])[a];
        }
        log_fresh_mass[piece] = log_fresh + UtilFunctions::logSumExp(terms.begin(), terms.end());
    }
    for (std::size_t a = 0; a < num_alleles; ++a)
    {
        double w = std::log(static_cast<double>(table[a]));
        for (int piece = 0; piece < 2; ++piece)
        {
            const double copy = log_phi + (*piece_rows[piece])[a];
            const double hi = std::max(copy, log_fresh_mass[piece]);
            w += hi + std::log1p(std::exp(std::min(copy, log_fresh_mass[piece]) - hi));
        }
        terms[a] = w;
    }
    return UtilFunctions::logSumExp(terms.begin(), terms.end());
}

void StarFounderLaw::family_group_classes(FamilyGroupLayout const &layout,
                                          int locus, int num_alleles,
                                          FamilyGroupClasses &out) const
{
    const int num_parts = static_cast<int>(layout.parts.size());
    const int num_families = static_cast<int>(layout.families.size());
    // The alleles each family's clones see, from their part classes.
    std::vector<std::vector<char>> seen(num_families,
                                        std::vector<char>(num_alleles, 0));
    for (int h = 0; h < num_parts; ++h)
    {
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
}

double StarFounderLaw::clone_log_factor(FamilyGroupClasses const &classes,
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
    const double phi = copying_rate;
    return std::log((1.0 - phi) * std::exp(log_mass) + (in_class ? phi : 0.0));
}

void StarFounderLaw::part_log_weights(FamilyGroupLayout const &layout,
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
            out[t] += clone_log_factor(classes, score, part, r, f, d,
                                       f < 0 ? 0 : family_class[f]);
        }
    }
}

void StarFounderLaw::score_family_group(FamilyGroupLayout const &layout, int locus,
                                        std::vector<float> const &table,
                                        FamilyGroupClasses const &classes,
                                        FamilyGroupScore &out)
{
    const int num_parts = static_cast<int>(layout.parts.size());
    const int num_families = static_cast<int>(layout.families.size());
    // Each joint family founder class: the family founders' masses, and
    // each part summed over its clone classes given them.
    out.family_log_mass.resize(num_families);
    for (int f = 0; f < num_families; ++f)
    {
        auto &res = out.family_log_mass[f];
        res.clear();
        for (const int a : classes.alleles[f])
        {
            res.push_back(std::log(static_cast<double>(table[a])));
        }
        if (!classes.rest[f].empty())
        {
            double mass = 0.0;
            for (const int a : classes.rest[f])
            {
                mass += table[a];
            }
            res.push_back(std::log(mass));
        }
    }
    out.by_family_class.assign(classes.configurations, 0.0);
    std::vector<int> family_class(num_families, 0);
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
            part_log_weights(layout, classes, out, h, family_class, part_weights_);
            w += UtilFunctions::logSumExp(part_weights_.begin(), part_weights_.end());
        }
        out.by_family_class[b] = w;
    }
    out.total = UtilFunctions::logSumExp(out.by_family_class.begin(),
                                         out.by_family_class.end());
}

void StarFounderLaw::draw_family_group(FamilyGroupLayout const &layout, int locus,
                                       std::vector<float> const &table,
                                       FamilyGroupClasses const &classes,
                                       FamilyGroupScore const &score, Sampler &sampler,
                                       std::vector<std::vector<int>> &clone_founders)
{
    // The family founder classes, each part's clone classes given them, and
    // the founders within their classes.
    const int num_families = static_cast<int>(layout.families.size());
    const double phi = copying_rate;
    std::vector<int> family_class(num_families);
    std::vector<int> family_founder(num_families);
    draw_weights_.assign(score.by_family_class.begin(), score.by_family_class.end());
    int rem = sampler.sample_categorical_log(draw_weights_, draw_probs_);
    for (int f = 0; f < num_families; ++f)
    {
        family_class[f] = rem % classes.radix[f];
        rem /= classes.radix[f];
        // A family founder in the family's rest is drawn when a clone
        // needs it.
        family_founder[f] = family_class[f] < static_cast<int>(classes.alleles[f].size())
                                ? classes.alleles[f][family_class[f]]
                                : -1;
    }
    for (int h = 0; h < static_cast<int>(layout.parts.size()); ++h)
    {
        auto const &part_cl = classes.parts[h];
        part_log_weights(layout, classes, score, h, family_class, part_weights_);
        draw_weights_.assign(part_weights_.begin(), part_weights_.end());
        int t = sampler.sample_categorical_log(draw_weights_, draw_probs_);
        for (std::size_t r = 0; r < layout.parts[h].clones.size(); ++r)
        {
            const int d = t % part_cl.radix[r];
            t /= part_cl.radix[r];
            const int c = layout.parts[h].clones[r];
            if (d < static_cast<int>(part_cl.alleles[r].size()))
            {
                clone_founders[c][locus] = part_cl.alleles[r][d];
                continue;
            }
            const int f = layout.family_index[h][r];
            if (f >= 0 and family_founder[f] < 0)
            {
                draw_weights_.clear();
                for (const int a : classes.rest[f])
                {
                    draw_weights_.push_back(std::log(table[a]));
                }
                family_founder[f] = classes.rest[f][sampler.sample_categorical_log(
                    draw_weights_, draw_probs_)];
            }
            // Within its rest: from the table, or copying the family
            // founder with phi.
            draw_weights_.clear();
            for (const int a : part_cl.rest[r])
            {
                const double w = f < 0 ? static_cast<double>(table[a])
                                       : (1.0 - phi) * table[a] +
                                             (a == family_founder[f] ? phi : 0.0);
                draw_weights_.push_back(static_cast<float>(std::log(w)));
            }
            clone_founders[c][locus] = part_cl.rest[r][sampler.sample_categorical_log(
                draw_weights_, draw_probs_)];
        }
    }
}

double UrnFounderLaw::collapsed_log_mass(std::vector<float> const &table,
                                         std::vector<int> const &founders,
                                         std::vector<double> *predictive) const
{
    const std::size_t num_alleles = table.size();
    const int n = static_cast<int>(founders.size());
    if (n == 0 or (n == 1 and predictive == nullptr))
    {
        if (predictive != nullptr)
        {
            predictive->assign(table.begin(), table.end());
        }
        return n == 0 ? 0.0 : std::log(static_cast<double>(table[founders[0]]));
    }
    // The urn's sequential product, prod_a prod_(i < n_a) (theta p_a + i)
    // over prod_(i < n) (theta + i), which stays exact at any theta where
    // the Gamma functions' difference would not.
    const double theta = this->theta();
    double total = 0.0;
    for (const float pa : table)
    {
        total += pa;
    }
    counts_.assign(num_alleles, 0);
    double res = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const int a = founders[i];
        res += std::log(theta * table[a] + counts_[a]) - std::log(theta * total + i);
        ++counts_[a];
    }
    if (n == 1)
    {
        res = std::log(static_cast<double>(table[founders[0]]));
    }
    if (predictive != nullptr)
    {
        predictive->resize(num_alleles);
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            (*predictive)[a] = (theta * table[a] + counts_[a]) / (theta * total + n);
        }
    }
    return res;
}

void UrnFounderLaw::table_shape(std::vector<float> const &table,
                                std::vector<int> const &founders,
                                std::vector<double> &shape) const
{
    const double theta = this->theta();
    shape.resize(table.size());
    for (std::size_t a = 0; a < table.size(); ++a)
    {
        shape[a] = theta * table[a];
    }
    for (const int a : founders)
    {
        shape[a] += 1.0;
    }
}

namespace
{
// log Dirichlet(q | shape) at log q.
double dirichlet_log_density(std::vector<double> const &shape,
                             std::vector<double> const &log_q)
{
    double total = 0.0;
    double res = 0.0;
    for (std::size_t a = 0; a < shape.size(); ++a)
    {
        total += shape[a];
        res += (shape[a] - 1.0) * log_q[a] - std::lgamma(shape[a]);
    }
    return res + std::lgamma(total);
}
}  // namespace

double UrnFounderLaw::draw_table(Sampler &sampler, std::vector<float> const &table,
                                 std::vector<int> const &founders,
                                 std::vector<double> &log_table) const
{
    // Normalised Gamma draws, in logs, since a shape as small as theta p_a
    // at high drift gives draws that underflow.
    table_shape(table, founders, shape_);
    log_table.resize(table.size());
    for (std::size_t a = 0; a < table.size(); ++a)
    {
        log_table[a] = sampler.sample_log_gamma(shape_[a]);
    }
    const double log_sum = UtilFunctions::logSumExp(log_table.begin(), log_table.end());
    for (double &v : log_table)
    {
        v -= log_sum;
    }
    return dirichlet_log_density(shape_, log_table);
}

double UrnFounderLaw::table_log_density(std::vector<float> const &table,
                                        std::vector<int> const &founders,
                                        std::vector<double> const &log_table) const
{
    table_shape(table, founders, shape_);
    return dirichlet_log_density(shape_, log_table);
}

double UrnFounderLaw::locus_log_mass(int family, int locus,
                                     std::vector<float> const &table,
                                     std::vector<int> const &founders,
                                     std::vector<double> *predictive)
{
    const bool has_table = held and family < static_cast<int>(log_tables.size()) and
                           !log_tables[family].empty();
    if (!has_table or founders.size() < 2)
    {
        return collapsed_log_mass(table, founders, predictive);
    }
    auto const &log_q = log_tables[family][locus];
    double res = table_log_density(table, {}, log_q);
    for (const int a : founders)
    {
        res += log_q[a];
    }
    if (predictive != nullptr)
    {
        predictive->resize(log_q.size());
        for (std::size_t a = 0; a < log_q.size(); ++a)
        {
            (*predictive)[a] = std::exp(log_q[a]);
        }
    }
    return res;
}

double UrnFounderLaw::pieces_locus_log_mass(std::vector<float> const &table,
                                            std::vector<double> const &rows_a,
                                            std::vector<double> const &rows_b) const
{
    // Two founders of one new family, summed out against the pieces' rows:
    // sum_(a, b) p_a (theta p_b + 1(a = b)) / (theta + 1) exp(R_A(a) + R_B(b)).
    const std::size_t num_alleles = table.size();
    const double theta = this->theta();
    double total = 0.0;
    std::vector<double> terms(num_alleles);
    std::array<double, 3> log_sums{};
    for (int which = 0; which < 3; ++which)
    {
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            const double row = which == 0   ? rows_a[a]
                               : which == 1 ? rows_b[a]
                                            : rows_a[a] + rows_b[a];
            terms[a] = std::log(static_cast<double>(table[a])) + row;
        }
        log_sums[which] = UtilFunctions::logSumExp(terms.begin(), terms.end());
    }
    for (const float pa : table)
    {
        total += pa;
    }
    const double apart = std::log(theta) + log_sums[0] + log_sums[1];
    const double hi = std::max(apart, log_sums[2]);
    return hi + std::log(std::exp(apart - hi) + std::exp(log_sums[2] - hi)) -
           std::log(total) - std::log(theta * total + 1.0);
}

void UrnFounderLaw::family_group_classes(FamilyGroupLayout const &layout,
                                         int locus, int num_alleles,
                                         FamilyGroupClasses &out) const
{
    const int num_families = static_cast<int>(layout.families.size());
    out.alleles.assign(num_families, {});
    out.rest.assign(num_families, {});
    out.radix.assign(num_families, 1);
    out.configurations = 1;
}

void UrnFounderLaw::score_family_group(FamilyGroupLayout const &layout, int locus,
                                       std::vector<float> const &table,
                                       FamilyGroupClasses const &classes,
                                       FamilyGroupScore &out)
{
    // Each family's group table's density, then each part summed over its
    // clone classes, a clone of a family taking its class's mass under the
    // family's group table in place of the table's.
    const int num_parts = static_cast<int>(layout.parts.size());
    const int num_families = static_cast<int>(layout.families.size());
    double total = 0.0;
    out.family_log_mass.resize(num_families);
    for (int f = 0; f < num_families; ++f)
    {
        const double d =
            table_log_density(table, {}, log_tables[layout.family_ids[f]][locus]);
        out.family_log_mass[f].assign(1, d);
        total += d;
    }
    std::vector<double> terms;
    for (int h = 0; h < num_parts; ++h)
    {
        auto const &cl = classes.parts[h];
        for (std::size_t r = 0; r < layout.parts[h].clones.size(); ++r)
        {
            const int f = layout.family_index[h][r];
            if (f < 0)
            {
                continue;
            }
            auto const &log_q = log_tables[layout.family_ids[f]][locus];
            auto &res = out.log_mass[h][r];
            res.clear();
            for (const int a : cl.alleles[r])
            {
                res.push_back(log_q[a]);
            }
            if (!cl.rest[r].empty())
            {
                terms.clear();
                for (const int a : cl.rest[r])
                {
                    terms.push_back(log_q[a]);
                }
                res.push_back(UtilFunctions::logSumExp(terms.begin(), terms.end()));
            }
        }
        part_weights_.assign(out.tx[h].begin(), out.tx[h].end());
        for (int t = 0; t < cl.configurations; ++t)
        {
            int rem = t;
            for (std::size_t r = 0; r < layout.parts[h].clones.size(); ++r)
            {
                const int d = rem % cl.radix[r];
                rem /= cl.radix[r];
                part_weights_[t] += out.log_mass[h][r][d];
            }
        }
        total += UtilFunctions::logSumExp(part_weights_.begin(), part_weights_.end());
    }
    out.by_family_class.assign(1, total);
    out.total = total;
}

void UrnFounderLaw::draw_relative(std::vector<double> const &log_weights)
{
    const double peak = *std::max_element(log_weights.begin(), log_weights.end());
    draw_weights_.resize(log_weights.size());
    for (std::size_t q = 0; q < log_weights.size(); ++q)
    {
        draw_weights_[q] = static_cast<float>(log_weights[q] - peak);
    }
}

void UrnFounderLaw::draw_family_group(FamilyGroupLayout const &layout, int locus,
                                      std::vector<float> const &table,
                                      FamilyGroupClasses const &classes,
                                      FamilyGroupScore const &score, Sampler &sampler,
                                      std::vector<std::vector<int>> &clone_founders)
{
    // Each part's clone classes, then the founders within their classes,
    // from the family's group table or, outside a family, the table.
    for (int h = 0; h < static_cast<int>(layout.parts.size()); ++h)
    {
        auto const &cl = classes.parts[h];
        const int num_clones = static_cast<int>(layout.parts[h].clones.size());
        part_weights_.assign(score.tx[h].begin(), score.tx[h].end());
        for (int t = 0; t < cl.configurations; ++t)
        {
            int rem = t;
            for (int r = 0; r < num_clones; ++r)
            {
                const int d = rem % cl.radix[r];
                rem /= cl.radix[r];
                part_weights_[t] += score.log_mass[h][r][d];
            }
        }
        draw_relative(part_weights_);
        int t = sampler.sample_categorical_log(draw_weights_, draw_probs_);
        for (int r = 0; r < num_clones; ++r)
        {
            const int d = t % cl.radix[r];
            t /= cl.radix[r];
            const int c = layout.parts[h].clones[r];
            if (d < static_cast<int>(cl.alleles[r].size()))
            {
                clone_founders[c][locus] = cl.alleles[r][d];
                continue;
            }
            const int f = layout.family_index[h][r];
            part_weights_.clear();
            for (const int a : cl.rest[r])
            {
                part_weights_.push_back(f < 0 ? std::log(static_cast<double>(table[a]))
                                              : log_tables[layout.family_ids[f]][locus][a]);
            }
            draw_relative(part_weights_);
            clone_founders[c][locus] =
                cl.rest[r][sampler.sample_categorical_log(draw_weights_, draw_probs_)];
        }
    }
}
