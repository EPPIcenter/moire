#include "family_founder_law.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "mcmc_utils.h"

double UrnFounderLaw::collapsed_log_mass(std::vector<float> const &table,
                                         std::vector<int> const &founders,
                                         std::vector<double> *predictive,
                                         std::vector<double> const *shares,
                                         std::vector<double> const *fresh,
                                         std::vector<int> const *outcross) const
{
    if (parents > 0)
    {
        return parents_log_mass(table, founders, predictive, shares, fresh, outcross);
    }
    if (any_outcross(outcross))
    {
        Rcpp::stop("an outcross needs the parent law");
    }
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
                    prod *= (1.0 - eta) * carried / 2.0 + eta * q;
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
                                       std::vector<int> const *outcross) const
{
    const std::size_t num_alleles = table.size();
    const int n = static_cast<int>(founders.size());
    double total = 0.0;
    for (const float pa : table)
    {
        total += pa;
    }
    // A single founder has the table's chance, whatever the parents.
    if (n <= 1)
    {
        if (predictive != nullptr)
        {
            predictive->resize(num_alleles);
            for (std::size_t a = 0; a < num_alleles; ++a)
            {
                (*predictive)[a] = table[a] / total;
            }
        }
        if (n == 0)
        {
            return 0.0;
        }
        if (predictive == nullptr)
        {
            return std::log(table[founders[0]] / total);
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
    // The logs the tuples take: log shown_p_[j], and for a shown allele the
    // chance of a founder given c of the M parents carry it, c = 0..M.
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
    // With shares or outcrosses, the members (share 1 - mismatch) by
    // allele, and the others; the outcrosses' founders by their outcross.
    const bool crossed = any_outcross(outcross);
    const int num_crosses = crossed ? outcross_terms(*outcross, k, fresh) : 0;
    if (shares != nullptr or crossed)
    {
        member_counts_.assign(k, 0);
        partial_.clear();
        for (int i = 0; i < n; ++i)
        {
            if (crossed and outcross_index_[i] >= 0)
            {
                continue;
            }
            if (shares == nullptr or (*shares)[i] == 1.0 - eta)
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
        if (shares == nullptr and !crossed)
        {
            for (int j = 0; j < k and std::isfinite(w); ++j)
            {
                w += shown_counts_[j] * log_given_[j * (M + 1) + tuple_[j]];
            }
        }
        else
        {
            // Members by their counts, as without shares; each other
            // founder by its own descent share: a parent's allele at that
            // share, or a fresh draw, of its own mass if given.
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
                const double share = (*shares)[i];
                const double other = fresh != nullptr ? (*fresh)[i] : shown_p_[j];
                w += std::log(share * tuple_[j] / M + (1.0 - share) * other);
            }
            // Each outcross by its G at the parent on its side, chosen
            // uniformly.
            for (int s = 0; s < num_crosses and std::isfinite(w); ++s)
            {
                const double *given = &outcross_given_[static_cast<std::size_t>(s) * (k + 1)];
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
        // proportion to its mass, and the mismatch draw from the table.
        predictive->resize(num_alleles);
        double other = 0.0;
        std::vector<double> carry(k, 0.0);
        for (int t = 0; t < num_tuples; ++t)
        {
            const double post = std::exp(tuple_log_[t] - res);
            int rem = t;
            for (int m = 0; m < M; ++m)
            {
                const int j = rem % (k + 1);
                rem /= k + 1;
                if (j < k)
                {
                    carry[j] += post / M;
                }
                else
                {
                    other += post / M;
                }
            }
        }
        for (std::size_t a = 0; a < num_alleles; ++a)
        {
            const double pa = table[a] / total;
            const double via_other = shown_p_[k] > 0.0 ? other * pa / shown_p_[k] : 0.0;
            (*predictive)[a] = (1.0 - eta) * via_other + eta * pa;
        }
        for (int j = 0; j < k; ++j)
        {
            (*predictive)[shown_[j]] = (1.0 - eta) * carry[j] + eta * shown_p_[j];
        }
    }
    last_parents_log_mass_ = res;
    // One founder is a draw from the table whatever its share: a share
    // matters only among two or more. The sum above, which with a share
    // and another fresh mass is not the table's, was for the predictive.
    return n == 1 ? std::log(table[founders[0]] / total) : res;
}

double UrnFounderLaw::one_parent_log_mass(std::vector<float> const &table,
                                          std::vector<int> const &founders,
                                          std::vector<double> const &shares,
                                          std::vector<double> const &fresh,
                                          std::vector<int> const *outcross) const
{
    double total = 0.0;
    for (const float pa : table)
    {
        total += pa;
    }
    const int n = static_cast<int>(founders.size());
    // An outcross's G by the class of the parent's allele, the alleles
    // shown in the order the sum below meets them.
    const bool crossed = any_outcross(outcross);
    int num_crosses = 0;
    int k = 0;
    if (crossed)
    {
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
        k = static_cast<int>(shown_.size());
        num_crosses = outcross_terms(*outcross, k, &fresh);
    }
    // The parent's allele is one a founder shows, or another: then every
    // founder is a fresh draw.
    double none = 1.0;
    for (int i = 0; i < n; ++i)
    {
        if (crossed and outcross_index_[i] >= 0)
        {
            continue;
        }
        none *= (1.0 - shares[i]) * fresh[i];
    }
    for (int s = 0; s < num_crosses; ++s)
    {
        none *= outcross_given_[static_cast<std::size_t>(s) * (k + 1) + k];
    }
    double mass = 0.0;
    double shown_total = 0.0;
    std::vector<int> shown;
    for (const int a : founders)
    {
        if (std::find(shown.begin(), shown.end(), a) != shown.end())
        {
            continue;
        }
        shown.push_back(a);
        const double pa = table[a] / total;
        shown_total += pa;
        double given = 1.0;
        for (int i = 0; i < n; ++i)
        {
            if (crossed and outcross_index_[i] >= 0)
            {
                continue;
            }
            given *= (founders[i] == a ? shares[i] : 0.0) + (1.0 - shares[i]) * fresh[i];
        }
        const std::size_t j = shown.size() - 1;
        for (int s = 0; s < num_crosses; ++s)
        {
            given *= outcross_given_[static_cast<std::size_t>(s) * (k + 1) + j];
        }
        mass += pa * given;
    }
    mass += std::max(1.0 - shown_total, 0.0) * none;
    return std::log(mass);
}

/// For one related group of two parents: at each locus, the log of its
/// clones' founders' mass were its parents one genome (`alike`) and as
/// the law has them, separate draws from the table (`apart`). `founders`
/// is loci x clones (1-based alleles), `shares` the clones' descent
/// shares, `fresh` (loci x clones) the mass of each founder where its
/// other alleles are drawn from, `tables` one frequency vector a locus,
/// `outcross` if given each clone's outcross id (0 for none; the law's
/// `outcross`). For summarize_shared_clones()'s parent likeness.
// [[Rcpp::export]]
Rcpp::List group_parent_terms(Rcpp::List tables, Rcpp::IntegerMatrix founders,
                              Rcpp::NumericVector shares, Rcpp::NumericMatrix fresh,
                              double mismatch,
                              Rcpp::Nullable<Rcpp::IntegerVector> outcross = R_NilValue)
{
    UrnFounderLaw law;
    law.parents = 2;
    law.mismatch = mismatch;
    const int num_loci = founders.nrow();
    const int clones = founders.ncol();
    const std::vector<double> clone_shares(shares.begin(), shares.end());
    std::vector<int> clone_outcross;
    if (outcross.isNotNull())
    {
        const Rcpp::IntegerVector given(outcross);
        clone_outcross.assign(given.begin(), given.end());
    }
    std::vector<int> const *crosses = outcross.isNotNull() ? &clone_outcross : nullptr;
    Rcpp::NumericVector alike(num_loci);
    Rcpp::NumericVector apart(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        const Rcpp::NumericVector given = tables[l];
        const std::vector<float> table(given.begin(), given.end());
        std::vector<int> at_locus(clones);
        std::vector<double> fresh_at(clones);
        for (int c = 0; c < clones; ++c)
        {
            at_locus[c] = founders(l, c) - 1;
            fresh_at[c] = fresh(l, c);
        }
        alike[l] = law.one_parent_log_mass(table, at_locus, clone_shares, fresh_at, crosses);
        // The law's own mass, by its sum over the parents for one clone too.
        std::vector<double> predictive;
        law.collapsed_log_mass(table, at_locus, &predictive, &clone_shares, &fresh_at,
                               crosses);
        apart[l] = law.last_parents_log_mass();
    }
    return Rcpp::List::create(Rcpp::Named("alike") = alike, Rcpp::Named("apart") = apart);
}

void UrnFounderLaw::open_fresh(std::vector<float> const &table,
                               std::vector<int> const &founders,
                               std::vector<double> const &shares,
                               std::vector<double> const &fresh,
                               std::vector<char> const &open, OpenFresh &out,
                               std::vector<int> const *outcross) const
{
    const int n = static_cast<int>(founders.size());
    const bool crossed = any_outcross(outcross);
    double total = 0.0;
    for (const float pa : table)
    {
        total += pa;
    }
    // The open founders alone (single), each with 1 - its share, and the
    // outcrosses' founders, by outcross in order of first appearance.
    int num_open = 0;
    out.rest.clear();
    out.single.clear();
    outcross_ids_.clear();
    outcross_index_.assign(n, -1);
    for (int i = 0; i < n; ++i)
    {
        if (crossed and (*outcross)[i] > 0)
        {
            if (!open[i])
            {
                Rcpp::stop("open_fresh needs an outcross's founders open");
            }
            auto it = std::find(outcross_ids_.begin(), outcross_ids_.end(), (*outcross)[i]);
            outcross_index_[i] = static_cast<int>(it - outcross_ids_.begin());
            if (it == outcross_ids_.end())
            {
                outcross_ids_.push_back((*outcross)[i]);
            }
        }
        else if (open[i])
        {
            out.rest.push_back(1.0 - shares[i]);
            out.single.push_back(num_open);
        }
        num_open += open[i] != 0;
    }
    const int num_single = static_cast<int>(out.rest.size());
    // The alleles shown and the parents' classes, as parents_log_mass
    // takes them.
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
    const int M = parents;
    int num_tuples = 1;
    for (int m = 0; m < M; ++m)
    {
        num_tuples *= k + 1;
    }
    out.parents = M;
    out.mismatch = mismatch;
    // Each outcross's founders, its classes (the alleles it shows, by the
    // first founder showing each), and each tuple's parents by its class.
    const int num_crosses = static_cast<int>(outcross_ids_.size());
    out.crosses.resize(num_crosses);
    for (int s = 0; s < num_crosses; ++s)
    {
        auto &cross = out.crosses[s];
        cross.founder.clear();
        cross.allele.clear();
        cross.shown.clear();
        outcross_shown_.clear();
        int o = 0;
        for (int i = 0; i < n; ++i)
        {
            if (outcross_index_[i] == s)
            {
                auto it = std::find(outcross_shown_.begin(), outcross_shown_.end(),
                                    shown_of_[i]);
                cross.allele.push_back(static_cast<int>(it - outcross_shown_.begin()));
                if (it == outcross_shown_.end())
                {
                    outcross_shown_.push_back(shown_of_[i]);
                    cross.shown.push_back(o);
                }
                cross.founder.push_back(o);
            }
            o += open[i] != 0;
        }
        const int m = static_cast<int>(outcross_shown_.size());
        cross.parent.resize(static_cast<std::size_t>(num_tuples) * M);
        for (int t = 0; t < num_tuples; ++t)
        {
            int rem = t;
            for (int r = 0; r < M; ++r)
            {
                const int j = rem % (k + 1);
                rem /= k + 1;
                auto it = std::find(outcross_shown_.begin(), outcross_shown_.end(), j);
                cross.parent[static_cast<std::size_t>(t) * M + r] =
                    it != outcross_shown_.end() ? static_cast<int>(it - outcross_shown_.begin())
                                                : m;
            }
        }
        cross.given.resize(m + 1);
    }
    out.weight.assign(num_tuples, 0.0);
    out.carry.assign(static_cast<std::size_t>(num_single) * num_tuples, 0.0);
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
            w += std::log(shown_p_[j]);
        }
        // An outcross's founders are in its G alone.
        int o = 0;
        for (int i = 0; i < n; ++i)
        {
            if (outcross_index_[i] >= 0)
            {
                continue;
            }
            const int j = shown_of_[i];
            const double from_parents = shares[i] * tuple_[j] / M;
            if (open[i])
            {
                out.carry[static_cast<std::size_t>(o) * num_tuples + t] = from_parents;
                ++o;
            }
            else if (std::isfinite(w))
            {
                w += std::log(from_parents + (1.0 - shares[i]) * fresh[i]);
            }
        }
        out.weight[t] = w;
        peak = std::max(peak, w);
    }
    for (double &w : out.weight)
    {
        w = std::exp(w - peak);
    }
    out.peak = peak;
}

double UrnFounderLaw::open_fresh_log_mass(OpenFresh const &sum,
                                          std::vector<double> const &fresh)
{
    const std::size_t tuples = sum.weight.size();
    for (auto const &cross : sum.crosses)
    {
        fill_open_cross(cross, sum.mismatch, fresh);
    }
    const auto M = static_cast<std::size_t>(sum.parents);
    double total = 0.0;
    for (std::size_t t = 0; t < tuples; ++t)
    {
        double w = sum.weight[t];
        for (std::size_t i = 0; i < sum.rest.size(); ++i)
        {
            w *= sum.carry[i * tuples + t] + sum.rest[i] * fresh[sum.single[i]];
        }
        // Each outcross by its G at the parent on its side, chosen
        // uniformly.
        for (auto const &cross : sum.crosses)
        {
            double side = 0.0;
            for (std::size_t r = 0; r < M; ++r)
            {
                side += cross.given[cross.parent[t * M + r]];
            }
            w *= side / static_cast<double>(M);
        }
        total += w;
    }
    return sum.peak + std::log(total);
}

void UrnFounderLaw::fill_open_cross(OpenCross const &cross, double mismatch,
                                    std::vector<double> const &fresh)
{
    // As outcross_terms: the outsider's allele X is one the outcross
    // shows, of its q mass, or another, of the rest of q's.
    const int m = static_cast<int>(cross.shown.size());
    const std::size_t size = cross.founder.size();
    const double eta = mismatch;
    double rest = 1.0;
    for (const int o : cross.shown)
    {
        rest -= fresh[o];
    }
    rest = std::max(rest, 0.0);
    for (int j = 0; j <= m; ++j)
    {
        double given = 0.0;
        for (int l = 0; l <= m; ++l)
        {
            double prod = l < m ? fresh[cross.shown[l]] : rest;
            for (std::size_t c = 0; c < size and prod > 0.0; ++c)
            {
                const int a = cross.allele[c];
                const int carried = (a == j) + (a == l);
                prod *= (1.0 - eta) * carried / 2.0 + eta * fresh[cross.founder[c]];
            }
            given += prod;
        }
        cross.given[j] = given;
    }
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
                                     std::vector<double> *predictive,
                                     std::vector<double> const *shares,
                                     std::vector<double> const *fresh,
                                     std::vector<int> const *outcross)
{
    const bool has_table = held and family < static_cast<int>(log_tables.size()) and
                           !log_tables[family].empty();
    if (!has_table or founders.size() < 2)
    {
        return collapsed_log_mass(table, founders, predictive, shares, fresh, outcross);
    }
    if (any_outcross(outcross))
    {
        Rcpp::stop("an outcross needs the parent law");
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
