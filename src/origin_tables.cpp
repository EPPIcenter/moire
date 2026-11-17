#include "origin_tables.h"

#include <algorithm>
#include <limits>

void OriginTables::fill(SiteTables const &tables)
{
    sites_ = tables.size();
    const std::size_t num_loci = tables.empty() ? 0 : tables[0].size();
    columns_.resize(num_loci);
    totals_.resize(num_loci);
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        columns_[l].resize(tables[0][l].size() * sites_);
        totals_[l].resize(sites_);
    }
    for (std::size_t d = 0; d < sites_; ++d)
    {
        refill_site(tables, static_cast<int>(d));
    }
}

void OriginTables::refill_site(SiteTables const &tables, int site)
{
    for (std::size_t l = 0; l < columns_.size(); ++l)
    {
        auto const &table = tables[site][l];
        double total = 0.0;
        for (std::size_t a = 0; a < table.size(); ++a)
        {
            columns_[l][a * sites_ + site] = table[a];
            total += table[a];
        }
        totals_[l][site] = total;
    }
}

void OriginTables::add_log_mass(std::vector<std::vector<double>> const &weights,
                                std::vector<double> const &peak,
                                std::vector<double> &by_site)
{
    mass_.resize(sites_);
    products_.assign(sites_, LogProduct{});
    double *const mass = mass_.data();
    double peaks = 0.0;
    for (std::size_t l = 0; l < columns_.size(); ++l)
    {
        // sum_a p_a w_a = w_min sum_a p_a + sum_a p_a (w_a - w_min). Most
        // alleles share the smallest weight (those outside the carrier's
        // latent genotype), so a site's mass takes its total and a term
        // for each allele above it, every term at least zero.
        auto const &w = weights[l];
        const double low = *std::min_element(w.begin(), w.end());
        const double *const total = totals_[l].data();
        for (std::size_t d = 0; d < sites_; ++d)
        {
            mass[d] = low * total[d];
        }
        const double *column = columns_[l].data();
        for (std::size_t a = 0; a < w.size(); ++a, column += sites_)
        {
            const double above = w[a] - low;
            if (above > 0.0)
            {
                for (std::size_t d = 0; d < sites_; ++d)
                {
                    mass[d] += column[d] * above;
                }
            }
        }
        for (std::size_t d = 0; d < sites_; ++d)
        {
            products_[d].multiply(mass[d]);
        }
        peaks += peak[l];
    }
    for (std::size_t d = 0; d < sites_; ++d)
    {
        by_site[d] += peaks + products_[d].log();
    }
}

void OriginTables::locus_masses(std::vector<std::vector<double>> const &weights,
                                std::vector<std::vector<double>> &out) const
{
    out.resize(columns_.size());
    for (std::size_t l = 0; l < columns_.size(); ++l)
    {
        // As add_log_mass: the smallest weight times each site's total,
        // and a term for each allele above it.
        auto &mass = out[l];
        mass.resize(sites_);
        auto const &w = weights[l];
        const double low = *std::min_element(w.begin(), w.end());
        const double *const total = totals_[l].data();
        for (std::size_t d = 0; d < sites_; ++d)
        {
            mass[d] = low * total[d];
        }
        const double *column = columns_[l].data();
        for (std::size_t a = 0; a < w.size(); ++a, column += sites_)
        {
            const double above = w[a] - low;
            if (above > 0.0)
            {
                for (std::size_t d = 0; d < sites_; ++d)
                {
                    mass[d] += column[d] * above;
                }
            }
        }
    }
}

void OriginTables::add_row_log_mass(std::vector<std::vector<double>> const &rows,
                                    std::vector<double> &by_site)
{
    weights_.resize(rows.size());
    peak_.resize(rows.size());
    for (std::size_t l = 0; l < rows.size(); ++l)
    {
        peak_[l] = relative_weights(rows[l], weights_[l]);
    }
    add_log_mass(weights_, peak_, by_site);
}

double relative_weights(std::vector<double> const &row, std::vector<double> &weights)
{
    const double peak = *std::max_element(row.begin(), row.end());
    weights.resize(row.size());
    if (peak == -std::numeric_limits<double>::infinity())
    {
        std::fill(weights.begin(), weights.end(), 0.0);
        return peak;
    }
    for (std::size_t a = 0; a < row.size(); ++a)
    {
        weights[a] = std::exp(row[a] - peak);
    }
    return peak;
}
