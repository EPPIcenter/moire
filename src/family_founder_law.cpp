#include "family_founder_law.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "math_fast.h"
#include "mcmc_utils.h"

double UrnFounderLaw::collapsed_log_mass(std::vector<float> const &table,
                                         std::vector<int> const &founders,
                                         std::vector<double> *predictive,
                                         std::vector<double> const *shares,
                                         std::vector<double> const *fresh,
                                         std::vector<int> const *outcross,
                                         double likeness,
                                         std::vector<int> const *sides,
                                         SidePredictives *side_predictives,
                                         std::vector<double> const *log_table) const
{
    if (parents > 0)
    {
        if ((any_side(sides) or side_predictives != nullptr) and parents != 2)
        {
            throw std::logic_error("a side needs two parents");
        }
        if (likeness > 0.0 and parents == 2)
        {
            return mixed_log_mass(table, founders, predictive, shares, fresh, outcross,
                                  likeness, sides, side_predictives, log_table);
        }
        return parents_log_mass(table, founders, predictive, shares, fresh, outcross, sides,
                                side_predictives, log_table);
    }
    if (any_outcross(outcross))
    {
        throw std::logic_error("an outcross needs the parent law");
    }
    if (any_side(sides))
    {
        throw std::logic_error("a side needs the parent law");
    }
    const std::size_t num_alleles = table.size();
    const int n = static_cast<int>(founders.size());
    if (n == 0 or (n == 1 and predictive == nullptr))
    {
        if (predictive != nullptr)
        {
            predictive->assign(table.begin(), table.end());
        }
        if (n == 0)
        {
            return 0.0;
        }
        return log_table != nullptr
                   ? (*log_table)[founders[0]]
                   : std::log(static_cast<double>(table[founders[0]]));
    }
    // The urn's sequential product, prod_a prod_(i < n_a) (theta p_a + i)
    // over prod_(i < n) (theta + i), which stays exact at any theta where
    // the Gamma functions' difference would not.
    const double theta = this->theta();
    const double log_theta = std::log(theta);
    double total = 0.0;
    if (log_table != nullptr)
    {
        for (const double lp : *log_table)
        {
            total += std::exp(lp);
        }
    }
    else
    {
        for (const float pa : table)
        {
            total += pa;
        }
    }
    counts_.assign(num_alleles, 0);
    double res = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const int a = founders[i];
        double log_num = 0.0;
        if (counts_[a] == 0 && log_table != nullptr)
        {
            log_num = log_theta + (*log_table)[a];
        }
        else
        {
            const double pa =
                log_table != nullptr ? std::exp((*log_table)[a])
                                     : static_cast<double>(table[a]);
            log_num = std::log(theta * pa + counts_[a]);
        }
        res += log_num - std::log(theta * total + i);
        ++counts_[a];
    }
    if (n == 1)
    {
        res = log_table != nullptr
                  ? (*log_table)[founders[0]]
                  : std::log(static_cast<double>(table[founders[0]]));
    }
    if (predictive != nullptr)
    {
        predictive->resize(num_alleles);
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            const double pa =
                log_table != nullptr ? std::exp((*log_table)[a])
                                     : static_cast<double>(table[a]);
            (*predictive)[a] = (theta * pa + counts_[a]) / (theta * total + n);
        }
    }
    return res;
}

bool UrnFounderLaw::any_outcross(std::vector<int> const *outcross)
{
    if (outcross == nullptr)
    {
        return false;
    }
    for (const int s : *outcross)
    {
        if (s > 0)
        {
            return true;
        }
    }
    return false;
}

bool UrnFounderLaw::any_side(std::vector<int> const *sides)
{
    return sides != nullptr and
           std::any_of(sides->begin(), sides->end(), [](int s) { return s != 0; });
}

int UrnFounderLaw::outcross_terms(std::vector<int> const &outcross, int k,
                                  std::vector<double> const *fresh) const
{
    const int n = static_cast<int>(outcross.size());
    outcross_ids_.clear();
    outcross_index_.assign(n, -1);
    for (int i = 0; i < n; ++i)
    {
        if (outcross[i] <= 0)
        {
            continue;
        }
        auto it = std::find(outcross_ids_.begin(), outcross_ids_.end(), outcross[i]);
        outcross_index_[i] = static_cast<int>(it - outcross_ids_.begin());
        if (it == outcross_ids_.end())
        {
            outcross_ids_.push_back(outcross[i]);
        }
    }
    const int num_crosses = static_cast<int>(outcross_ids_.size());
    const double eta = mismatch;
    outcross_given_.assign(static_cast<std::size_t>(num_crosses) * (k + 1), 0.0);
    for (int s = 0; s < num_crosses; ++s)
    {
        // The outsider's allele X is one the outcross shows, of its q mass,
        // or another, of the rest of q's: then no founder of it is X's.
        outcross_shown_.clear();
        outcross_shown_q_.clear();
        double rest = 1.0;
        for (int i = 0; i < n; ++i)
        {
            if (outcross_index_[i] != s or
                std::find(outcross_shown_.begin(), outcross_shown_.end(), shown_of_[i]) !=
                    outcross_shown_.end())
            {
                continue;
            }
            const double q = fresh != nullptr ? (*fresh)[i] : shown_p_[shown_of_[i]];
            outcross_shown_.push_back(shown_of_[i]);
            outcross_shown_q_.push_back(q);
            rest -= q;
        }
        const int m = static_cast<int>(outcross_shown_.size());
        rest = std::max(rest, 0.0);
        for (int j = 0; j <= k; ++j)
        {
            double given = 0.0;
            for (int l = 0; l <= m; ++l)
            {
                const int x = l < m ? outcross_shown_[l] : -1;
                double prod = l < m ? outcross_shown_q_[l] : rest;
                for (int i = 0; i < n and prod > 0.0; ++i)
                {
                    if (outcross_index_[i] != s)
                    {
                        continue;
                    }
                    const int c = shown_of_[i];
                    const double q = fresh != nullptr ? (*fresh)[i] : shown_p_[c];
                    const int carried = (c == j) + (c == x);
                    // A mismatched allele from the two origins' tables
                    // equally, so that one clone of an outcross weighs
                    // them a half each (parent law, second version).
                    prod *= (1.0 - eta) * carried / 2.0 + eta * 0.5 * (q + shown_p_[c]);
                }
                given += prod;
            }
            outcross_given_[static_cast<std::size_t>(s) * (k + 1) + j] = given;
        }
    }
    return num_crosses;
}

double UrnFounderLaw::parents_log_mass(std::vector<float> const &table,
                                       std::vector<int> const &founders,
                                       std::vector<double> *predictive,
                                       std::vector<double> const *shares,
                                       std::vector<double> const *fresh,
                                       std::vector<int> const *outcross,
                                       std::vector<int> const *sides,
                                       SidePredictives *side_predictives,
                                       std::vector<double> const *log_table) const
{
    const std::size_t num_alleles = table.size();
    const int n = static_cast<int>(founders.size());
    double total = 0.0;
    if (log_table != nullptr)
    {
        for (const double lp : *log_table)
        {
            total += std::exp(lp);
        }
    }
    else
    {
        for (const float pa : table)
        {
            total += pa;
        }
    }
    const double log_total = std::log(total);
    // A single founder: its share of the table's chance and the rest of its
    // other alleles' (a member's are the table's, so it has the table's
    // chance whatever the parents; parent law, second version).
    const auto single = [&]() {
        const double pa =
            (log_table != nullptr ? std::exp((*log_table)[founders[0]])
                                  : static_cast<double>(table[founders[0]])) /
            total;
        if (shares == nullptr or fresh == nullptr or std::isnan((*shares)[0]))
        {
            return log_table != nullptr
                       ? ((*log_table)[founders[0]] - log_total)
                       : std::log(pa);
        }
        const double share = (*shares)[0];
        return std::log(share * pa + (1.0 - share) * (*fresh)[0]);
    };
    if (n <= 1)
    {
        if (predictive != nullptr)
        {
            predictive->resize(num_alleles);
            for (std::size_t a = 0; a < num_alleles; ++a)
            {
                const double pa =
                    log_table != nullptr ? std::exp((*log_table)[a])
                                         : static_cast<double>(table[a]);
                (*predictive)[a] = pa / total;
            }
            if (side_predictives != nullptr)
            {
                (*side_predictives)[0] = *predictive;
                (*side_predictives)[1] = *predictive;
            }
        }
        if (n == 0)
        {
            return 0.0;
        }
        if (predictive == nullptr)
        {
            return single();
        }
    }
    // The alleles shown, their counts and normalised masses; the parents'
    // classes are these, then "other" (index k), of the rest's mass.
    shown_.clear();
    shown_counts_.clear();
    shown_of_.clear();
    for (const int a : founders)
    {
        auto it = std::find(shown_.begin(), shown_.end(), a);
        shown_of_.push_back(static_cast<int>(it - shown_.begin()));
        if (it == shown_.end())
        {
            shown_.push_back(a);
            shown_counts_.push_back(1);
        }
        else
        {
            ++shown_counts_[it - shown_.begin()];
        }
    }
    const int k = static_cast<int>(shown_.size());
    shown_p_.resize(k + 1);
    double rest = 1.0;
    for (int j = 0; j < k; ++j)
    {
        const double pj =
            log_table != nullptr ? std::exp((*log_table)[shown_[j]])
                                 : static_cast<double>(table[shown_[j]]);
        shown_p_[j] = pj / total;
        rest -= shown_p_[j];
    }
    shown_p_[k] = std::max(rest, 0.0);
    const int M = parents;
    const double eta = mismatch;
    int num_tuples = 1;
    for (int m = 0; m < M; ++m)
    {
        num_tuples *= k + 1;
    }
    // The logs the tuples take: log shown_p_[j], and for a shown allele the
    // chance of a founder given c of the M parents carry it, c = 0..M.
    log_shown_p_.resize(k + 1);
    log_given_.resize(k * (M + 1));
    for (int j = 0; j < k; ++j)
    {
        log_shown_p_[j] = log_table != nullptr
                              ? ((*log_table)[shown_[j]] - log_total)
                              : std::log(shown_p_[j]);
    }
    log_shown_p_[k] = std::log(shown_p_[k]);
    for (int j = 0; j < k; ++j)
    {
        for (int c = 0; c <= M; ++c)
        {
            if (c == 0 && log_table != nullptr && eta > 0.0)
            {
                log_given_[j * (M + 1) + c] = std::log(eta) + log_shown_p_[j];
            }
            else
            {
                log_given_[j * (M + 1) + c] =
                    std::log((1.0 - eta) * c / M + eta * shown_p_[j]);
            }
        }
    }
    // With shares, outcrosses or sides, the members (share 1 - mismatch)
    // at side * by allele, and the others; the outcrosses' founders by
    // their outcross, each outcross at its founders' side.
    const bool crossed = any_outcross(outcross);
    const bool sided = any_side(sides);
    const int num_crosses = crossed ? outcross_terms(*outcross, k, fresh) : 0;
    const auto side_of = [&](int i) { return sided ? (*sides)[i] : 0; };
    if (shares != nullptr or crossed or sided)
    {
        member_counts_.assign(k, 0);
        partial_.clear();
        outcross_side_.assign(num_crosses, 0);
        for (int i = 0; i < n; ++i)
        {
            if (crossed and outcross_index_[i] >= 0)
            {
                outcross_side_[outcross_index_[i]] = side_of(i);
                continue;
            }
            if ((shares == nullptr or (*shares)[i] == 1.0 - eta) and side_of(i) == 0)
            {
                ++member_counts_[shown_of_[i]];
            }
            else
            {
                partial_.push_back(i);
            }
        }
    }
    tuple_log_.assign(num_tuples, 0.0);
    tuple_.assign(k + 1, 0);
    double peak = -std::numeric_limits<double>::infinity();
    for (int t = 0; t < num_tuples; ++t)
    {
        // tuple_[j]: how many parents are in class j.
        std::fill(tuple_.begin(), tuple_.end(), 0);
        double w = 0.0;
        int rem = t;
        for (int m = 0; m < M; ++m)
        {
            const int j = rem % (k + 1);
            rem /= k + 1;
            ++tuple_[j];
            w += log_shown_p_[j];
        }
        if (shares == nullptr and !crossed and !sided)
        {
            for (int j = 0; j < k and std::isfinite(w); ++j)
            {
                w += shown_counts_[j] * log_given_[j * (M + 1) + tuple_[j]];
            }
        }
        else
        {
            // Members at side * by their counts, as without shares; each
            // other founder by its own descent share: a parent's allele at
            // that share (parent m's at side m, a parent's chosen afresh at
            // *), or a fresh draw, of its own mass if given.
            for (int j = 0; j < k and std::isfinite(w); ++j)
            {
                if (member_counts_[j] > 0)
                {
                    w += member_counts_[j] * log_given_[j * (M + 1) + tuple_[j]];
                }
            }
            for (const int i : partial_)
            {
                if (!std::isfinite(w))
                {
                    break;
                }
                const int j = shown_of_[i];
                const double share = shares != nullptr ? (*shares)[i] : 1.0 - eta;
                const double other = fresh != nullptr ? (*fresh)[i] : shown_p_[j];
                const int side = side_of(i);
                const double carried =
                    side == 0 ? static_cast<double>(tuple_[j]) / M
                              : static_cast<double>(parent_class(t, side - 1, k) == j);
                w += std::log(share * carried + (1.0 - share) * other);
            }
            // Each outcross by its G at the parent on its side: parent m
            // at side m, chosen uniformly at *.
            for (int s = 0; s < num_crosses and std::isfinite(w); ++s)
            {
                const double *given = &outcross_given_[static_cast<std::size_t>(s) * (k + 1)];
                if (sided and outcross_side_[s] != 0)
                {
                    w += std::log(given[parent_class(t, outcross_side_[s] - 1, k)]);
                    continue;
                }
                double side = 0.0;
                int parent = t;
                for (int m = 0; m < M; ++m)
                {
                    side += given[parent % (k + 1)];
                    parent /= k + 1;
                }
                w += std::log(side / M);
            }
        }
        tuple_log_[t] = w;
        peak = std::max(peak, w);
    }
    double sum = 0.0;
    for (const double w : tuple_log_)
    {
        sum += std::exp(w - peak);
    }
    const double res = peak + std::log(sum);
    if (predictive != nullptr)
    {
        // One more founder, given the parents' posterior: a shown allele by
        // the parents carrying it, any other by the parents in "other" in
        // proportion to its mass, and the mismatch draw from the table. At
        // side m only parent m carries it; at * each parent with chance
        // 1 / M. carry_ holds, per parent, its posterior over the classes.
        predictive->resize(num_alleles);
        carry_.assign(static_cast<std::size_t>(M) * (k + 1), 0.0);
        for (int t = 0; t < num_tuples; ++t)
        {
            const double post = std::exp(tuple_log_[t] - res);
            int rem = t;
            for (int m = 0; m < M; ++m)
            {
                carry_[static_cast<std::size_t>(m) * (k + 1) + rem % (k + 1)] += post;
                rem /= k + 1;
            }
        }
        const auto fill = [&](std::vector<double> &out, int side) {
            // The chance that the founder's parent is in class j.
            const auto parent_in = [&](int j) {
                if (side > 0)
                {
                    return carry_[static_cast<std::size_t>(side - 1) * (k + 1) + j];
                }
                double sum = 0.0;
                for (int m = 0; m < M; ++m)
                {
                    sum += carry_[static_cast<std::size_t>(m) * (k + 1) + j];
                }
                return sum / M;
            };
            out.resize(num_alleles);
            const double other = parent_in(k);
            for (std::size_t a = 0; a < num_alleles; ++a)
            {
                const double pa = table[a] / total;
                const double via_other = shown_p_[k] > 0.0 ? other * pa / shown_p_[k] : 0.0;
                out[a] = (1.0 - eta) * via_other + eta * pa;
            }
            for (int j = 0; j < k; ++j)
            {
                out[shown_[j]] = (1.0 - eta) * parent_in(j) + eta * shown_p_[j];
            }
        };
        fill(*predictive, 0);
        if (side_predictives != nullptr)
        {
            fill((*side_predictives)[0], 1);
            fill((*side_predictives)[1], 2);
        }
    }
    last_parents_log_mass_ = res;
    return n == 1 ? single() : res;
}

double UrnFounderLaw::one_parent_log_mass(std::vector<float> const &table,
                                          std::vector<int> const &founders,
                                          std::vector<double> const *shares,
                                          std::vector<double> const *fresh,
                                          std::vector<int> const *outcross,
                                          std::vector<double> *predictive,
                                          std::vector<double> const *log_table) const
{
    const std::size_t num_alleles = table.size();
    double total = 0.0;
    if (log_table != nullptr)
    {
        for (const double lp : *log_table)
        {
            total += std::exp(lp);
        }
    }
    else
    {
        for (const float pa : table)
        {
            total += pa;
        }
    }
    const double log_total = std::log(total);
    const int n = static_cast<int>(founders.size());
    const double eta = mismatch;
    // Without shares every founder is a member, its other alleles the
    // table's; without fresh masses a founder's are the table's.
    const auto share_of = [&](int i) { return shares != nullptr ? (*shares)[i] : 1.0 - eta; };
    const auto fresh_of = [&](int i) {
        if (fresh != nullptr)
        {
            return (*fresh)[i];
        }
        return (log_table != nullptr ? std::exp((*log_table)[founders[i]])
                                     : static_cast<double>(table[founders[i]])) /
               total;
    };
    // The alleles shown, in the order the founders show them; the genome's
    // allele is one of them or another, of the rest's mass.
    shown_.clear();
    shown_of_.clear();
    for (const int a : founders)
    {
        auto it = std::find(shown_.begin(), shown_.end(), a);
        shown_of_.push_back(static_cast<int>(it - shown_.begin()));
        if (it == shown_.end())
        {
            shown_.push_back(a);
        }
    }
    const int k = static_cast<int>(shown_.size());
    shown_p_.resize(k + 1);
    double rest = 1.0;
    for (int j = 0; j < k; ++j)
    {
        const double pj =
            log_table != nullptr ? std::exp((*log_table)[shown_[j]])
                                 : static_cast<double>(table[shown_[j]]);
        shown_p_[j] = pj / total;
        rest -= shown_p_[j];
    }
    shown_p_[k] = std::max(rest, 0.0);
    // An outcross's G by the class of the genome's allele.
    const bool crossed = any_outcross(outcross);
    const int num_crosses = crossed ? outcross_terms(*outcross, k, fresh) : 0;
    // The genome's allele in each class, by its table mass times each
    // founder's chance given it (in "other" every founder is a fresh
    // draw), in logs, since a large group's product leaves a double.
    tuple_log_.assign(k + 1, 0.0);
    for (int j = 0; j <= k; ++j)
    {
        double w = (j < k && log_table != nullptr)
                       ? ((*log_table)[shown_[j]] - log_total)
                       : std::log(shown_p_[j]);
        for (int i = 0; i < n and std::isfinite(w); ++i)
        {
            if (crossed and outcross_index_[i] >= 0)
            {
                continue;
            }
            const double share = share_of(i);
            const double term =
                (shown_of_[i] == j ? share : 0.0) + (1.0 - share) * fresh_of(i);
            if (term > 0.0)
            {
                w += std::log(term);
            }
            else if (shown_of_[i] != j && fresh == nullptr &&
                     log_table != nullptr && (1.0 - share) > 0.0)
            {
                w += std::log(1.0 - share) +
                     ((*log_table)[founders[i]] - log_total);
            }
            else
            {
                w = -std::numeric_limits<double>::infinity();
            }
        }
        for (int s = 0; s < num_crosses and std::isfinite(w); ++s)
        {
            w += std::log(outcross_given_[static_cast<std::size_t>(s) * (k + 1) + j]);
        }
        tuple_log_[j] = w;
    }
    const double res = UtilFunctions::logSumExp(tuple_log_.begin(), tuple_log_.end());
    if (predictive != nullptr)
    {
        // One more member: the genome's allele given the founders, or at
        // rate eta a draw from the table.
        predictive->resize(num_alleles);
        const auto post = [&](int j) {
            return std::isfinite(res) ? std::exp(tuple_log_[j] - res) : 0.0;
        };
        const double other = post(k);
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            const double pa =
                (log_table != nullptr ? std::exp((*log_table)[a])
                                      : static_cast<double>(table[a])) /
                total;
            const double via_other = shown_p_[k] > 0.0 ? other * pa / shown_p_[k] : 0.0;
            (*predictive)[a] = (1.0 - eta) * via_other + eta * pa;
        }
        for (int j = 0; j < k; ++j)
        {
            (*predictive)[shown_[j]] = (1.0 - eta) * post(j) + eta * shown_p_[j];
        }
    }
    return res;
}

double UrnFounderLaw::mixed_log_mass(std::vector<float> const &table,
                                     std::vector<int> const &founders,
                                     std::vector<double> *predictive,
                                     std::vector<double> const *shares,
                                     std::vector<double> const *fresh,
                                     std::vector<int> const *outcross,
                                     double likeness, std::vector<int> const *sides,
                                     SidePredictives *side_predictives,
                                     std::vector<double> const *log_table) const
{
    const int n = static_cast<int>(founders.size());
    // No founder, or one without a predictive: the two readings agree (a
    // single founder's mass is its share of the table and the rest of its
    // fresh mass whatever the parents and its side), so h is not read.
    if (n == 0 or (n == 1 and predictive == nullptr))
    {
        return parents_log_mass(table, founders, predictive, shares, fresh, outcross, sides,
                                side_predictives, log_table);
    }
    const bool by_side = predictive != nullptr and side_predictives != nullptr;
    const double apart = parents_log_mass(
        table, founders, predictive != nullptr ? &apart_predictive_ : nullptr, shares, fresh,
        outcross, sides, by_side ? &apart_side_predictives_ : nullptr, log_table);
    const double alike = one_parent_log_mass(
        table, founders, shares, fresh, outcross,
        predictive != nullptr ? &alike_predictive_ : nullptr, log_table);
    double res = apart;
    // The chance that the parents are one genome given the founders.
    double weight = likeness;
    if (n >= 2)
    {
        const double with = std::log(likeness) + alike;
        const double without = std::log1p(-likeness) + apart;
        const double high = std::max(with, without);
        res = high + std::log(std::exp(with - high) + std::exp(without - high));
        weight = std::exp(with - res);
    }
    if (predictive != nullptr)
    {
        predictive->resize(apart_predictive_.size());
        for (std::size_t a = 0; a < apart_predictive_.size(); ++a)
        {
            (*predictive)[a] =
                weight * alike_predictive_[a] + (1.0 - weight) * apart_predictive_[a];
        }
    }
    // Where the parents are one genome every side reads it.
    for (int m = 0; by_side and m < 2; ++m)
    {
        auto const &apart_m = apart_side_predictives_[m];
        auto &out = (*side_predictives)[m];
        out.resize(apart_m.size());
        for (std::size_t a = 0; a < apart_m.size(); ++a)
        {
            out[a] = weight * alike_predictive_[a] + (1.0 - weight) * apart_m[a];
        }
    }
    return res;
}

void UrnFounderLaw::readings(std::vector<float> const &table,
                             std::vector<int> const &founders,
                             std::vector<double> const *shares,
                             std::vector<double> const *fresh,
                             std::vector<int> const *outcross, double &alike,
                             double &apart, std::vector<int> const *sides,
                             std::vector<double> const *log_table) const
{
    // The sum over the parents, which a predictive asks for one founder too.
    parents_log_mass(table, founders, &apart_predictive_, shares, fresh, outcross, sides,
                     nullptr, log_table);
    apart = founders.empty() ? 0.0 : last_parents_log_mass_;
    alike = founders.empty() ? 0.0
                             : one_parent_log_mass(table, founders, shares, fresh, outcross,
                                                   nullptr, log_table);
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
// Floor on shape passed to sample_log_gamma when theta * exp(log_p) underflows
// below 1e-100, keeping log(U) / shape finite in double.
constexpr double min_urn_draw_shape = 1e-100;

// Exact log Dirichlet(q | theta * p + counts) evaluated from log_q and
// optional log_p_table (using log_alpha - lgamma(alpha + 1) so tiny shapes
// never hit lgamma(0)).
double urn_dirichlet_log_density(double theta, std::vector<float> const &table,
                                 std::vector<double> const *log_p_table,
                                 std::vector<int> const &founders,
                                 std::vector<double> const &log_q,
                                 std::vector<int> &counts_buf)
{
    const std::size_t k = table.size();
    counts_buf.assign(k, 0);
    for (const int a : founders)
    {
        ++counts_buf[a];
    }
    const double log_theta = std::log(theta);
    double alpha_sum = 0.0;
    double q_sum = 0.0;
    for (std::size_t a = 0; a < k; ++a)
    {
        const double pa =
            log_p_table != nullptr ? std::exp((*log_p_table)[a])
                                   : static_cast<double>(table[a]);
        alpha_sum += theta * pa + static_cast<double>(counts_buf[a]);
        q_sum += std::exp(log_q[a]);
    }
    double r_sum = 0.0;
    double d_sum = 0.0;
    math_fast::stirling_residuals_pos(alpha_sum, r_sum, d_sum);
    const double log_alpha_sum = std::log(alpha_sum);
    double res = r_sum - 0.5 * log_alpha_sum + alpha_sum * (q_sum - 1.0);
    for (std::size_t a = 0; a < k; ++a)
    {
        const double lq = log_q[a];
        const double qa = std::exp(lq);
        double aa = 0.0;
        double la = 0.0;
        if (counts_buf[a] == 0 && log_p_table != nullptr)
        {
            la = log_theta + (*log_p_table)[a];
            aa = std::exp(la);
        }
        else
        {
            const double pa =
                log_p_table != nullptr ? std::exp((*log_p_table)[a])
                                       : static_cast<double>(table[a]);
            aa = theta * pa + static_cast<double>(counts_buf[a]);
            la = std::log(aa);
        }
        res += math_fast::dirichlet_term_ilr(la, aa, lq, qa, alpha_sum,
                                             log_alpha_sum) -
               lq;
    }
    return res;
}
}  // namespace

double UrnFounderLaw::draw_table(Sampler &sampler, std::vector<float> const &table,
                                 std::vector<int> const &founders,
                                 std::vector<double> &log_table,
                                 std::vector<double> const *log_p_table) const
{
    // Normalised Gamma draws, in logs, since a shape as small as theta p_a
    // at high drift gives draws that underflow.
    const double theta = this->theta();
    const std::size_t k = table.size();
    shape_.resize(k);
    for (std::size_t a = 0; a < k; ++a)
    {
        const double pa =
            log_p_table != nullptr ? std::exp((*log_p_table)[a])
                                   : static_cast<double>(table[a]);
        shape_[a] = theta * pa;
    }
    for (const int a : founders)
    {
        shape_[a] += 1.0;
    }
    log_table.resize(k);
    for (std::size_t a = 0; a < k; ++a)
    {
        log_table[a] =
            sampler.sample_log_gamma(std::max(shape_[a], min_urn_draw_shape));
    }
    math_fast::normalize_log_simplex(log_table);
    return urn_dirichlet_log_density(theta, table, log_p_table, founders,
                                     log_table, counts_);
}

double UrnFounderLaw::table_log_density(std::vector<float> const &table,
                                        std::vector<int> const &founders,
                                        std::vector<double> const &log_table,
                                        std::vector<double> const *log_p_table) const
{
    return urn_dirichlet_log_density(this->theta(), table, log_p_table,
                                     founders, log_table, counts_);
}

double UrnFounderLaw::locus_log_mass(int family, int locus,
                                     std::vector<float> const &table,
                                     std::vector<int> const &founders,
                                     std::vector<double> *predictive,
                                     std::vector<double> const *shares,
                                     std::vector<double> const *fresh,
                                     std::vector<int> const *outcross,
                                     double likeness, std::vector<int> const *sides,
                                     SidePredictives *side_predictives,
                                     std::vector<double> const *log_table)
{
    const bool has_table = held and family < static_cast<int>(log_tables.size()) and
                           !log_tables[family].empty();
    if (!has_table or founders.size() < 2)
    {
        return collapsed_log_mass(table, founders, predictive, shares, fresh, outcross,
                                  likeness, sides, side_predictives, log_table);
    }
    if (any_outcross(outcross))
    {
        throw std::logic_error("an outcross needs the parent law");
    }
    auto const &log_q = log_tables[family][locus];
    double res = table_log_density(table, {}, log_q, log_table);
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
                                            std::vector<double> const &rows_b,
                                            std::vector<double> const *log_table) const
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
            const double log_pa =
                log_table != nullptr
                    ? (*log_table)[a]
                    : std::log(static_cast<double>(table[a]));
            terms[a] = log_pa + row;
        }
        log_sums[which] = UtilFunctions::logSumExp(terms.begin(), terms.end());
    }
    if (log_table != nullptr)
    {
        for (const double lp : *log_table)
        {
            total += std::exp(lp);
        }
    }
    else
    {
        for (const float pa : table)
        {
            total += pa;
        }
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
                                      std::vector<std::vector<int>> &clone_founders,
                                      std::vector<double> const *log_table)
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
                const double lp =
                    log_table != nullptr
                        ? (*log_table)[a]
                        : std::log(static_cast<double>(table[a]));
                part_weights_.push_back(f < 0 ? lp
                                              : log_tables[layout.family_ids[f]][locus][a]);
            }
            draw_relative(part_weights_);
            clone_founders[c][locus] =
                cl.rest[r][sampler.sample_categorical_log(draw_weights_, draw_probs_)];
        }
    }
}

namespace
{
// Propagate adjoints `d_shown_p[0..k]` (over the k shown alleles and "other"
// at index k) through `shown_p[j] = table[shown[j]] / total` and
// `shown_p[k] = 1 - sum_{j < k} shown_p[j]` into `grad_table`, scaled by
// `weight`.
void accumulate_shown_p_grad(std::vector<double> const &table, double total,
                             std::vector<int> const &shown,
                             std::vector<double> const &shown_p,
                             std::vector<double> const &d_shown_p,
                             std::vector<double> &grad_table, double weight)
{
    const int k = static_cast<int>(shown.size());
    const std::size_t num_alleles = table.size();
    double dot = 0.0;
    for (int j = 0; j < k; ++j)
    {
        dot += shown_p[j] * d_shown_p[j];
    }
    const double d_other = (k < static_cast<int>(num_alleles)) ? d_shown_p[k] : 0.0;
    dot += shown_p[k] * d_other;
    const double inv_total = weight / total;
    const double base = (d_other - dot) * inv_total;
    for (std::size_t a = 0; a < num_alleles; ++a)
    {
        grad_table[a] += base;
    }
    for (int j = 0; j < k; ++j)
    {
        grad_table[shown[j]] += (d_shown_p[j] - d_other) * inv_total;
    }
}
}  // namespace

void UrnFounderLaw::outcross_terms_backward(
    std::vector<int> const &outcross, int k, int num_crosses,
    std::vector<double> const *fresh,
    std::vector<double> const &d_outcross_given, std::vector<double> &d_shown_p,
    std::vector<double> *grad_fresh, double weight) const
{
    const int n = static_cast<int>(outcross.size());
    const double eta = mismatch;
    std::vector<int> rep_i;
    std::vector<int> cross_members;
    std::vector<double> g_vals;
    std::vector<double> pref_p;
    std::vector<double> suff_p;
    for (int s = 0; s < num_crosses; ++s)
    {
        outcross_shown_.clear();
        outcross_shown_q_.clear();
        rep_i.clear();
        cross_members.clear();
        double rest = 1.0;
        for (int i = 0; i < n; ++i)
        {
            if (outcross_index_[i] != s)
            {
                continue;
            }
            cross_members.push_back(i);
            if (std::find(outcross_shown_.begin(), outcross_shown_.end(),
                          shown_of_[i]) != outcross_shown_.end())
            {
                continue;
            }
            const double q =
                fresh != nullptr ? (*fresh)[i] : shown_p_[shown_of_[i]];
            outcross_shown_.push_back(shown_of_[i]);
            outcross_shown_q_.push_back(q);
            rep_i.push_back(i);
            rest -= q;
        }
        const int m = static_cast<int>(outcross_shown_.size());
        const bool has_rest = rest > 0.0;
        const double rest_clamped = has_rest ? rest : 0.0;
        const int cm = static_cast<int>(cross_members.size());
        g_vals.resize(cm);
        pref_p.resize(cm);
        suff_p.resize(cm);

        for (int j = 0; j <= k; ++j)
        {
            const double d_g =
                weight *
                d_outcross_given[static_cast<std::size_t>(s) * (k + 1) + j];
            if (d_g == 0.0)
            {
                continue;
            }
            for (int l = 0; l <= m; ++l)
            {
                const int x = l < m ? outcross_shown_[l] : -1;
                const double q_l = l < m ? outcross_shown_q_[l] : rest_clamped;
                double prod = 1.0;
                for (int r = 0; r < cm; ++r)
                {
                    const int i = cross_members[r];
                    const int c = shown_of_[i];
                    const double q_i =
                        fresh != nullptr ? (*fresh)[i] : shown_p_[c];
                    const int carried = (c == j) + (c == x);
                    const double gv = (1.0 - eta) * carried / 2.0 +
                                      eta * 0.5 * (q_i + shown_p_[c]);
                    g_vals[r] = gv;
                    pref_p[r] = prod;
                    prod *= gv;
                }
                const double d_ql = d_g * prod;
                if (l < m)
                {
                    if (fresh != nullptr)
                    {
                        if (grad_fresh != nullptr)
                        {
                            (*grad_fresh)[rep_i[l]] += d_ql;
                        }
                    }
                    else
                    {
                        d_shown_p[outcross_shown_[l]] += d_ql;
                    }
                }
                else if (has_rest)
                {
                    for (int r = 0; r < m; ++r)
                    {
                        if (fresh != nullptr)
                        {
                            if (grad_fresh != nullptr)
                            {
                                (*grad_fresh)[rep_i[r]] -= d_ql;
                            }
                        }
                        else
                        {
                            d_shown_p[outcross_shown_[r]] -= d_ql;
                        }
                    }
                }
                if (q_l == 0.0)
                {
                    continue;
                }
                double sp = 1.0;
                for (int r = cm - 1; r >= 0; --r)
                {
                    suff_p[r] = sp;
                    sp *= g_vals[r];
                }
                for (int r = 0; r < cm; ++r)
                {
                    const int i = cross_members[r];
                    const int c = shown_of_[i];
                    const double d_gi = d_g * q_l * pref_p[r] * suff_p[r];
                    const double half_eta_d = d_gi * 0.5 * eta;
                    d_shown_p[c] += half_eta_d;
                    if (fresh != nullptr)
                    {
                        if (grad_fresh != nullptr)
                        {
                            (*grad_fresh)[i] += half_eta_d;
                        }
                    }
                    else
                    {
                        d_shown_p[c] += half_eta_d;
                    }
                }
            }
        }
    }
}

double UrnFounderLaw::parents_log_mass_and_grad(
    std::vector<double> const &table, std::vector<int> const &founders,
    std::vector<double> &grad_table, std::vector<double> const *shares,
    std::vector<double> const *fresh, std::vector<double> *grad_fresh,
    std::vector<int> const *outcross, std::vector<int> const *sides,
    double weight) const
{
    const std::size_t num_alleles = table.size();
    const int n = static_cast<int>(founders.size());
    double total = 0.0;
    for (const double pa : table)
    {
        total += pa;
    }
    if (n == 0)
    {
        return 0.0;
    }
    if (n == 1)
    {
        const int a0 = founders[0];
        const double pa = table[a0] / total;
        if (shares == nullptr || fresh == nullptr || std::isnan((*shares)[0]))
        {
            if (!(table[a0] > 0.0))
            {
                return -std::numeric_limits<double>::infinity();
            }
            const double inv_total = weight / total;
            grad_table[a0] += weight / table[a0];
            for (std::size_t a = 0; a < num_alleles; ++a)
            {
                grad_table[a] -= inv_total;
            }
            return std::log(pa);
        }
        const double share = (*shares)[0];
        const double denom = share * pa + (1.0 - share) * (*fresh)[0];
        if (!(denom > 0.0))
        {
            return -std::numeric_limits<double>::infinity();
        }
        const double d_pa = weight * share / denom;
        const double shift = d_pa * pa / total;
        grad_table[a0] += d_pa / total;
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            grad_table[a] -= shift;
        }
        if (grad_fresh != nullptr)
        {
            (*grad_fresh)[0] += weight * (1.0 - share) / denom;
        }
        return std::log(denom);
    }

    shown_.clear();
    shown_counts_.clear();
    shown_of_.clear();
    for (const int a : founders)
    {
        auto it = std::find(shown_.begin(), shown_.end(), a);
        shown_of_.push_back(static_cast<int>(it - shown_.begin()));
        if (it == shown_.end())
        {
            shown_.push_back(a);
            shown_counts_.push_back(1);
        }
        else
        {
            ++shown_counts_[it - shown_.begin()];
        }
    }
    const int k = static_cast<int>(shown_.size());
    shown_p_.resize(k + 1);
    double rest = 1.0;
    for (int j = 0; j < k; ++j)
    {
        shown_p_[j] = table[shown_[j]] / total;
        rest -= shown_p_[j];
    }
    shown_p_[k] = std::max(rest, 0.0);
    const int M = parents;
    const double eta = mismatch;
    int num_tuples = 1;
    for (int m = 0; m < M; ++m)
    {
        num_tuples *= k + 1;
    }

    log_shown_p_.resize(k + 1);
    log_given_.resize(k * (M + 1));
    for (int j = 0; j <= k; ++j)
    {
        log_shown_p_[j] = std::log(shown_p_[j]);
    }
    for (int j = 0; j < k; ++j)
    {
        for (int c = 0; c <= M; ++c)
        {
            log_given_[j * (M + 1) + c] =
                std::log((1.0 - eta) * c / M + eta * shown_p_[j]);
        }
    }

    const bool crossed = any_outcross(outcross);
    const bool sided = any_side(sides);
    const int num_crosses = crossed ? outcross_terms(*outcross, k, fresh) : 0;
    const auto side_of = [&](int i) { return sided ? (*sides)[i] : 0; };
    if (shares != nullptr || crossed || sided)
    {
        member_counts_.assign(k, 0);
        partial_.clear();
        outcross_side_.assign(num_crosses, 0);
        for (int i = 0; i < n; ++i)
        {
            if (crossed && outcross_index_[i] >= 0)
            {
                outcross_side_[outcross_index_[i]] = side_of(i);
                continue;
            }
            if ((shares == nullptr || (*shares)[i] == 1.0 - eta) &&
                side_of(i) == 0)
            {
                ++member_counts_[shown_of_[i]];
            }
            else
            {
                partial_.push_back(i);
            }
        }
    }

    tuple_log_.assign(num_tuples, 0.0);
    tuple_.assign(k + 1, 0);
    double peak = -std::numeric_limits<double>::infinity();
    for (int t = 0; t < num_tuples; ++t)
    {
        std::fill(tuple_.begin(), tuple_.end(), 0);
        double w = 0.0;
        int rem = t;
        for (int m = 0; m < M; ++m)
        {
            const int j = rem % (k + 1);
            rem /= k + 1;
            ++tuple_[j];
            w += log_shown_p_[j];
        }
        if (shares == nullptr && !crossed && !sided)
        {
            for (int j = 0; j < k && std::isfinite(w); ++j)
            {
                w += shown_counts_[j] * log_given_[j * (M + 1) + tuple_[j]];
            }
        }
        else
        {
            for (int j = 0; j < k && std::isfinite(w); ++j)
            {
                if (member_counts_[j] > 0)
                {
                    w += member_counts_[j] *
                         log_given_[j * (M + 1) + tuple_[j]];
                }
            }
            for (const int i : partial_)
            {
                if (!std::isfinite(w))
                {
                    break;
                }
                const int j = shown_of_[i];
                const double share = shares != nullptr ? (*shares)[i] : 1.0 - eta;
                const double other =
                    fresh != nullptr ? (*fresh)[i] : shown_p_[j];
                const int side = side_of(i);
                const double carried =
                    side == 0 ? static_cast<double>(tuple_[j]) / M
                              : static_cast<double>(
                                    parent_class(t, side - 1, k) == j);
                w += std::log(share * carried + (1.0 - share) * other);
            }
            for (int s = 0; s < num_crosses && std::isfinite(w); ++s)
            {
                const double *given =
                    &outcross_given_[static_cast<std::size_t>(s) * (k + 1)];
                if (sided && outcross_side_[s] != 0)
                {
                    w += std::log(
                        given[parent_class(t, outcross_side_[s] - 1, k)]);
                    continue;
                }
                double side_sum = 0.0;
                int parent = t;
                for (int m = 0; m < M; ++m)
                {
                    side_sum += given[parent % (k + 1)];
                    parent /= k + 1;
                }
                w += std::log(side_sum / M);
            }
        }
        tuple_log_[t] = w;
        peak = std::max(peak, w);
    }

    double sum = 0.0;
    for (const double w : tuple_log_)
    {
        sum += std::exp(w - peak);
    }
    const double res = peak + std::log(sum);

    std::vector<double> d_shown_p(k + 1, 0.0);
    std::vector<double> d_outcross_given(
        static_cast<std::size_t>(num_crosses) * (k + 1), 0.0);

    for (int t = 0; t < num_tuples; ++t)
    {
        if (!std::isfinite(tuple_log_[t]))
        {
            continue;
        }
        const double post = std::exp(tuple_log_[t] - res);
        if (post == 0.0)
        {
            continue;
        }
        std::fill(tuple_.begin(), tuple_.end(), 0);
        int rem = t;
        for (int m = 0; m < M; ++m)
        {
            ++tuple_[rem % (k + 1)];
            rem /= k + 1;
        }
        for (int j = 0; j <= k; ++j)
        {
            if (tuple_[j] > 0 && shown_p_[j] > 0.0)
            {
                d_shown_p[j] += post * tuple_[j] / shown_p_[j];
            }
        }
        if (shares == nullptr && !crossed && !sided)
        {
            for (int j = 0; j < k; ++j)
            {
                const double denom =
                    (1.0 - eta) * tuple_[j] / M + eta * shown_p_[j];
                d_shown_p[j] += post * shown_counts_[j] * eta / denom;
            }
        }
        else
        {
            for (int j = 0; j < k; ++j)
            {
                if (member_counts_[j] > 0)
                {
                    const double denom =
                        (1.0 - eta) * tuple_[j] / M + eta * shown_p_[j];
                    d_shown_p[j] += post * member_counts_[j] * eta / denom;
                }
            }
            for (const int i : partial_)
            {
                const int j = shown_of_[i];
                const double share = shares != nullptr ? (*shares)[i] : 1.0 - eta;
                const double other =
                    fresh != nullptr ? (*fresh)[i] : shown_p_[j];
                const int side = side_of(i);
                const double carried =
                    side == 0 ? static_cast<double>(tuple_[j]) / M
                              : static_cast<double>(
                                    parent_class(t, side - 1, k) == j);
                const double denom = share * carried + (1.0 - share) * other;
                const double d_other = post * (1.0 - share) / denom;
                if (fresh != nullptr)
                {
                    if (grad_fresh != nullptr)
                    {
                        (*grad_fresh)[i] += weight * d_other;
                    }
                }
                else
                {
                    d_shown_p[j] += d_other;
                }
            }
            for (int s = 0; s < num_crosses; ++s)
            {
                const std::size_t off = static_cast<std::size_t>(s) * (k + 1);
                const double *given = &outcross_given_[off];
                if (sided && outcross_side_[s] != 0)
                {
                    const int js = parent_class(t, outcross_side_[s] - 1, k);
                    d_outcross_given[off + js] += post / given[js];
                    continue;
                }
                double side_sum = 0.0;
                int parent = t;
                for (int m = 0; m < M; ++m)
                {
                    side_sum += given[parent % (k + 1)];
                    parent /= k + 1;
                }
                const double inv_side = post / side_sum;
                parent = t;
                for (int m = 0; m < M; ++m)
                {
                    d_outcross_given[off + (parent % (k + 1))] += inv_side;
                    parent /= k + 1;
                }
            }
        }
    }

    if (num_crosses > 0)
    {
        // outcross_terms_backward scales grad_fresh by weight, while d_shown_p
        // is scaled by weight inside accumulate_shown_p_grad; handle both
        // consistently by scaling d_shown_p inside outcross_terms_backward by
        // 1.0 and grad_fresh by weight.
        std::vector<double> cross_d_shown(k + 1, 0.0);
        outcross_terms_backward(*outcross, k, num_crosses, fresh,
                                d_outcross_given, cross_d_shown, grad_fresh,
                                weight);
        if (fresh == nullptr)
        {
            const double inv_w = (weight != 0.0) ? (1.0 / weight) : 0.0;
            for (int j = 0; j <= k; ++j)
            {
                d_shown_p[j] += cross_d_shown[j] * inv_w;
            }
        }
        else
        {
            const double inv_w = (weight != 0.0) ? (1.0 / weight) : 0.0;
            for (int j = 0; j < k; ++j)
            {
                d_shown_p[j] += cross_d_shown[j] * inv_w;
            }
        }
    }

    accumulate_shown_p_grad(table, total, shown_, shown_p_, d_shown_p,
                            grad_table, weight);
    return res;
}

double UrnFounderLaw::one_parent_log_mass_and_grad(
    std::vector<double> const &table, std::vector<int> const &founders,
    std::vector<double> &grad_table, std::vector<double> const *shares,
    std::vector<double> const *fresh, std::vector<double> *grad_fresh,
    std::vector<int> const *outcross, double weight) const
{
    double total = 0.0;
    for (const double pa : table)
    {
        total += pa;
    }
    const int n = static_cast<int>(founders.size());
    const double eta = mismatch;
    const auto share_of = [&](int i) {
        return shares != nullptr ? (*shares)[i] : 1.0 - eta;
    };
    const auto fresh_of = [&](int i) {
        return fresh != nullptr ? (*fresh)[i] : table[founders[i]] / total;
    };
    shown_.clear();
    shown_of_.clear();
    for (const int a : founders)
    {
        auto it = std::find(shown_.begin(), shown_.end(), a);
        shown_of_.push_back(static_cast<int>(it - shown_.begin()));
        if (it == shown_.end())
        {
            shown_.push_back(a);
        }
    }
    const int k = static_cast<int>(shown_.size());
    shown_p_.resize(k + 1);
    double rest = 1.0;
    for (int j = 0; j < k; ++j)
    {
        shown_p_[j] = table[shown_[j]] / total;
        rest -= shown_p_[j];
    }
    shown_p_[k] = std::max(rest, 0.0);
    const bool crossed = any_outcross(outcross);
    const int num_crosses = crossed ? outcross_terms(*outcross, k, fresh) : 0;

    tuple_log_.assign(k + 1, 0.0);
    for (int j = 0; j <= k; ++j)
    {
        double w = std::log(shown_p_[j]);
        for (int i = 0; i < n && std::isfinite(w); ++i)
        {
            if (crossed && outcross_index_[i] >= 0)
            {
                continue;
            }
            const double share = share_of(i);
            w += std::log((shown_of_[i] == j ? share : 0.0) +
                          (1.0 - share) * fresh_of(i));
        }
        for (int s = 0; s < num_crosses && std::isfinite(w); ++s)
        {
            w += std::log(
                outcross_given_[static_cast<std::size_t>(s) * (k + 1) + j]);
        }
        tuple_log_[j] = w;
    }
    const double res =
        UtilFunctions::logSumExp(tuple_log_.begin(), tuple_log_.end());

    std::vector<double> d_shown_p(k + 1, 0.0);
    std::vector<double> d_outcross_given(
        static_cast<std::size_t>(num_crosses) * (k + 1), 0.0);

    for (int j = 0; j <= k; ++j)
    {
        if (!std::isfinite(tuple_log_[j]))
        {
            continue;
        }
        const double post = std::exp(tuple_log_[j] - res);
        if (post == 0.0)
        {
            continue;
        }
        if (shown_p_[j] > 0.0)
        {
            d_shown_p[j] += post / shown_p_[j];
        }
        for (int i = 0; i < n; ++i)
        {
            if (crossed && outcross_index_[i] >= 0)
            {
                continue;
            }
            const double share = share_of(i);
            const double denom = (shown_of_[i] == j ? share : 0.0) +
                                 (1.0 - share) * fresh_of(i);
            const double d_other = post * (1.0 - share) / denom;
            if (fresh != nullptr)
            {
                if (grad_fresh != nullptr)
                {
                    (*grad_fresh)[i] += weight * d_other;
                }
            }
            else
            {
                d_shown_p[shown_of_[i]] += d_other;
            }
        }
        for (int s = 0; s < num_crosses; ++s)
        {
            const std::size_t idx =
                static_cast<std::size_t>(s) * (k + 1) + j;
            d_outcross_given[idx] += post / outcross_given_[idx];
        }
    }

    if (num_crosses > 0)
    {
        std::vector<double> cross_d_shown(k + 1, 0.0);
        outcross_terms_backward(*outcross, k, num_crosses, fresh,
                                d_outcross_given, cross_d_shown, grad_fresh,
                                weight);
        const double inv_w = (weight != 0.0) ? (1.0 / weight) : 0.0;
        for (int j = 0; j <= k; ++j)
        {
            d_shown_p[j] += cross_d_shown[j] * inv_w;
        }
    }

    accumulate_shown_p_grad(table, total, shown_, shown_p_, d_shown_p,
                            grad_table, weight);
    return res;
}

double UrnFounderLaw::collapsed_log_mass_and_grad(
    std::vector<double> const &table, std::vector<int> const &founders,
    std::vector<double> &grad_table, std::vector<double> const *shares,
    std::vector<double> const *fresh, std::vector<double> *grad_fresh,
    std::vector<int> const *outcross, double likeness,
    std::vector<int> const *sides) const
{
    if (parents > 0)
    {
        if (any_side(sides) && parents != 2)
        {
            throw std::logic_error("a side needs two parents");
        }
        const int n = static_cast<int>(founders.size());
        if (likeness > 0.0 && parents == 2 && n >= 2)
        {
            std::vector<double> g_apart_tab(table.size(), 0.0);
            std::vector<double> g_alike_tab(table.size(), 0.0);
            std::vector<double> g_apart_fresh;
            std::vector<double> g_alike_fresh;
            if (grad_fresh != nullptr)
            {
                g_apart_fresh.assign(founders.size(), 0.0);
                g_alike_fresh.assign(founders.size(), 0.0);
            }
            const double apart = parents_log_mass_and_grad(
                table, founders, g_apart_tab, shares, fresh,
                grad_fresh != nullptr ? &g_apart_fresh : nullptr, outcross,
                sides, 1.0);
            const double alike = one_parent_log_mass_and_grad(
                table, founders, g_alike_tab, shares, fresh,
                grad_fresh != nullptr ? &g_alike_fresh : nullptr, outcross,
                1.0);
            const double with = std::log(likeness) + alike;
            const double without = std::log1p(-likeness) + apart;
            const double high = std::max(with, without);
            const double res =
                high + std::log(std::exp(with - high) + std::exp(without - high));
            const double w = std::exp(with - res);
            const double one_m_w = 1.0 - w;
            for (std::size_t a = 0; a < table.size(); ++a)
            {
                grad_table[a] += w * g_alike_tab[a] + one_m_w * g_apart_tab[a];
            }
            if (grad_fresh != nullptr)
            {
                for (std::size_t i = 0; i < founders.size(); ++i)
                {
                    (*grad_fresh)[i] +=
                        w * g_alike_fresh[i] + one_m_w * g_apart_fresh[i];
                }
            }
            return res;
        }
        return parents_log_mass_and_grad(table, founders, grad_table, shares,
                                         fresh, grad_fresh, outcross, sides,
                                         1.0);
    }
    if (any_outcross(outcross))
    {
        throw std::logic_error("an outcross needs the parent law");
    }
    if (any_side(sides))
    {
        throw std::logic_error("a side needs the parent law");
    }
    const std::size_t num_alleles = table.size();
    const int n = static_cast<int>(founders.size());
    if (n == 0)
    {
        return 0.0;
    }
    if (n == 1)
    {
        const int a0 = founders[0];
        if (!(table[a0] > 0.0))
        {
            return -std::numeric_limits<double>::infinity();
        }
        grad_table[a0] += 1.0 / table[a0];
        return std::log(table[a0]);
    }
    const double theta = this->theta();
    double total = 0.0;
    for (const double pa : table)
    {
        total += pa;
    }
    counts_.assign(num_alleles, 0);
    double res = 0.0;
    double d_total = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const int a = founders[i];
        const double num = theta * table[a] + counts_[a];
        if (!(num > 0.0))
        {
            return -std::numeric_limits<double>::infinity();
        }
        const double den = theta * total + i;
        res += std::log(num) - std::log(den);
        grad_table[a] += theta / num;
        d_total -= theta / den;
        ++counts_[a];
    }
    for (std::size_t a = 0; a < num_alleles; ++a)
    {
        grad_table[a] += d_total;
    }
    return res;
}
