#pragma once

#ifndef SPATIAL_FIELD_H_
#define SPATIAL_FIELD_H_

#include <vector>

// A Gaussian process on fixed knots, evaluated at sample coordinates.
// The neutral field has correlation length ell and unit variance; locus
// baselines and loadings turn it into a frequency table. A resistance
// locus has its own process. Knot values u = L w with w standard normal,
// so the prior on w does not depend on ell. A length move draws from the
// conditional prior of the length given the knot values, then holds those
// values fixed. Weight moves are Crank-Nicolson.
class SpatialField
{
   public:
    int n_samples{0};
    int n_knots{0};
    int n_loci{0};

    std::vector<double> sample_x{};
    std::vector<double> sample_y{};
    std::vector<double> knot_x{};
    std::vector<double> knot_y{};

    double ell{1.0};
    double ell_min{1.0};
    double ell_max{2.0};
    double baseline_sd{2.0};
    double loading_sd{1.0};

    // Whitened neutral field. The field at the knots is L(ell) w.
    std::vector<double> w{};
    // Sum-to-zero logit baseline and loading, indexed [locus][allele].
    // Resistance loci are unused here.
    std::vector<std::vector<double>> alpha{};
    std::vector<std::vector<double>> loading{};
    std::vector<int> n_alleles{};

    // resistance_of_locus[locus] is the resistance index, or -1.
    std::vector<int> resistance_of_locus{};
    std::vector<int> resistance_loci{};
    // Which allele's frequency the resistance logit describes.
    int resistance_allele{1};
    std::vector<std::vector<double>> w_r{};
    std::vector<double> ell_r{};
    // Standard deviation of the resistance field. Half-normal, floored.
    std::vector<double> scale_r{};
    std::vector<double> alpha_r{};

    // Spatial mean of effective complexity. log mu(x) = alpha_coi + h(x),
    // with h a second process of its own length and scale. The scale
    // floor is a single shared mean. Without relatedness, effective
    // complexity is the complexity count and mu is its Poisson mean.
    // With relatedness, mu is the median of an extra log-normal factor on
    // e = 1 + (m - 1)(1 - r); the ZTPois prior on m stays.
    std::vector<double> w_coi{};
    double ell_coi{1.0};
    double scale_coi{min_scale};
    double alpha_coi{0.0};
    // Gamma(shape, scale) prior on exp(alpha_coi), the baseline mean.
    double coi_shape{0.1};
    double coi_scale{10.0};
    // mu(x) at each sample, clamped to the mean bounds.
    std::vector<double> lambda_at{};

    // Crank-Nicolson step for the complexity weights, in (0, 1).
    float coi_w_sd{0.3f};
    int coi_w_accept{0};
    int coi_w_attempt{0};
    int coi_ell_accept{0};
    int coi_ell_attempt{0};
    float coi_scale_sd{0.15f};
    int coi_scale_accept{0};
    int coi_scale_attempt{0};
    float coi_alpha_sd{0.1f};
    int coi_alpha_accept{0};
    int coi_alpha_attempt{0};
    // Log-scale step for a joint rescaling of the complexity weights and scale.
    float coi_amp_sd{0.15f};
    int coi_amp_accept{0};
    int coi_amp_attempt{0};

    // [sample][locus][allele]
    std::vector<std::vector<std::vector<float>>> tables{};

    // Crank-Nicolson step for the neutral weights, in (0, 1).
    float w_sd{0.3f};
    int w_accept{0};
    int w_attempt{0};
    // Log-scale step for a joint rescaling of the weights and the loadings.
    float amp_sd{0.15f};
    int amp_accept{0};
    int amp_attempt{0};
    int ell_accept{0};
    int ell_attempt{0};
    std::vector<float> locus_sd{};
    std::vector<int> locus_accept{};
    std::vector<int> locus_attempt{};
    std::vector<float> r_w_sd{};
    std::vector<int> r_w_accept{};
    std::vector<int> r_w_attempt{};
    std::vector<float> r_amp_sd{};
    std::vector<int> r_amp_accept{};
    std::vector<int> r_amp_attempt{};
    std::vector<int> r_ell_accept{};
    std::vector<int> r_ell_attempt{};
    std::vector<float> r_scale_sd{};
    std::vector<int> r_scale_accept{};
    std::vector<int> r_scale_attempt{};
    std::vector<float> r_alpha_sd{};
    std::vector<int> r_alpha_accept{};
    std::vector<int> r_alpha_attempt{};

    bool is_resistance(int locus) const;
    const std::vector<float> &table(int sample, int locus) const;

    void rebuild();
    // Variable part of the prior density. Constants that do not depend on
    // the state are omitted; Metropolis only sees differences.
    double log_prior() const;
    std::vector<double> neutral_at_knots() const;
    std::vector<double> resistance_at_knots(int r) const;
    // h(x) at the knots, the deviation of log mu from alpha_coi.
    std::vector<double> coi_deviation_at_knots() const;
    void rebuild_coi(double lam_min, double lam_max);
    void write_mean(std::vector<std::vector<float>> &dest) const;

    static constexpr double min_scale = 1e-3;
    static constexpr double jitter = 1e-6;
};

// Field at `x`,`y` given its values at the knots. At a knot this returns
// the knot value up to the jitter that keeps the covariance invertible.
std::vector<double> spatial_values_at(std::vector<double> const &x,
                                      std::vector<double> const &y,
                                      std::vector<double> const &knot_x,
                                      std::vector<double> const &knot_y,
                                      std::vector<double> const &knot_values,
                                      double ell);

#endif  // SPATIAL_FIELD_H_
