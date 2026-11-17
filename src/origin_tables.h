#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

/// The log of a product of factors, each at least zero, taking a log only
/// when the running product nears the ends of a double's range rather than
/// one per factor.
class LogProduct
{
   public:
    void multiply(double factor)
    {
        const double next = product_ * factor;
        if (next < min_product or next > max_product)
        {
            // Too small or too large to carry on, or to have kept its
            // precision: take the logs of both parts and start again.
            logs_ += std::log(product_) + std::log(factor);
            product_ = 1.0;
        }
        else
        {
            product_ = next;
        }
    }
    double log() const { return logs_ + std::log(product_); }

   private:
    // The product stays within these, far enough from the smallest and
    // largest normal doubles (2.2e-308, 1.8e308) that a running product
    // times a factor beyond them is caught before either leaves the range.
    static constexpr double min_product = 1e-150;
    static constexpr double max_product = 1e150;
    double product_{1.0};
    double logs_{0.0};
};

/// The sites' tables laid out for sums over a clone's origin (free_origin,
/// ADR-0017): for a row of weights w_l over the alleles of each locus l,
/// every site d's
///   sum_l log sum_a p[d][l][a] w_l[a],
/// the log mass of a founder drawn at each locus from site d's table and
/// weighted by the row. The slot move's new clone and the kin-table moves'
/// pair and sib kinds each take this sum for every site per proposal.
///
/// Holds a copy of the tables, so it reads them: a move fills it before
/// its first sum and refills a site whose table it changes.
class OriginTables
{
   public:
    using SiteTables = std::vector<std::vector<std::vector<float>>>;  // [site][locus][allele]
    void fill(SiteTables const &tables);
    void refill_site(SiteTables const &tables, int site);
    /// Adds to by_site[d], for each site d, the sum over loci of
    /// peak[l] + log sum_a p[d][l][a] weights[l][a]: the weights are a
    /// locus's row less its peak, exponentiated (relative_weights).
    void add_log_mass(std::vector<std::vector<double>> const &weights,
                      std::vector<double> const &peak, std::vector<double> &by_site);
    /// out[l][d] = sum_a p[d][l][a] weights[l][a], for each locus l and
    /// site d: add_log_mass's factors, apart.
    void locus_masses(std::vector<std::vector<double>> const &weights,
                      std::vector<std::vector<double>> &out) const;
    /// Site d's table's total at locus l.
    double total(std::size_t locus, std::size_t site) const { return totals_[locus][site]; }
    /// The same for rows of log weights, [locus][allele].
    void add_row_log_mass(std::vector<std::vector<double>> const &rows,
                          std::vector<double> &by_site);

   private:
    std::size_t sites_{0};
    // Per locus, the sites' frequencies of allele a at [a * sites_ + d], so
    // that a sum over alleles runs along the sites, and each site's total.
    std::vector<std::vector<double>> columns_{};
    std::vector<std::vector<double>> totals_{};
    std::vector<double> mass_{};
    std::vector<LogProduct> products_{};
    std::vector<std::vector<double>> weights_{};
    std::vector<double> peak_{};
};

/// A row of log weights as weights relative to its largest, exp(row[a] -
/// peak), into `weights`; returns the peak. A row of -inf alone gives
/// weights of zero.
double relative_weights(std::vector<double> const &row, std::vector<double> &weights);
