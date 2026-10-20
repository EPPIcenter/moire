#include "spatial_field.h"

#include "chain.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
double sqr(double x) { return x * x; }

double distance(double x0, double y0, double x1, double y1)
{
    return std::sqrt(sqr(x0 - x1) + sqr(y0 - y1));
}

// Lower Cholesky of a row-major symmetric matrix. Returns false if it is
// not positive definite.
bool cholesky(std::vector<double> &a, int n)
{
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j <= i; ++j)
        {
            double sum = a[i * n + j];
            for (int k = 0; k < j; ++k)
            {
                sum -= a[i * n + k] * a[j * n + k];
            }
            if (i == j)
            {
                if (!(sum > 0.0))
                {
                    return false;
                }
                a[i * n + j] = std::sqrt(sum);
            }
            else
            {
                a[i * n + j] = sum / a[j * n + j];
            }
        }
        for (int j = i + 1; j < n; ++j)
        {
            a[i * n + j] = 0.0;
        }
    }
    return true;
}

std::vector<double> covariance(std::vector<double> const &knot_x,
                               std::vector<double> const &knot_y, double ell)
{
    const int n = static_cast<int>(knot_x.size());
    std::vector<double> c(n * n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j <= i; ++j)
        {
            const double d =
                distance(knot_x[i], knot_y[i], knot_x[j], knot_y[j]);
            const double v =
                std::exp(-d / ell) + (i == j ? SpatialField::jitter : 0.0);
            c[i * n + j] = v;
            c[j * n + i] = v;
        }
    }
    return c;
}

std::vector<double> chol_multiply(std::vector<double> const &lower,
                                  std::vector<double> const &w)
{
    const int n = static_cast<int>(w.size());
    std::vector<double> u(n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        double sum = 0.0;
        for (int k = 0; k <= i; ++k)
        {
            sum += lower[i * n + k] * w[k];
        }
        u[i] = sum;
    }
    return u;
}

std::vector<double> knot_values_from_w(std::vector<double> const &knot_x,
                                       std::vector<double> const &knot_y,
                                       std::vector<double> const &w, double ell)
{
    auto c = covariance(knot_x, knot_y, ell);
    const int n = static_cast<int>(w.size());
    if (!cholesky(c, n))
    {
        throw std::runtime_error(
            "spatial covariance is not positive definite");
    }
    return chol_multiply(c, w);
}

void softmax(std::vector<double> const &eta, std::vector<float> &out)
{
    const double shift = *std::max_element(eta.begin(), eta.end());
    double sum = 0.0;
    out.resize(eta.size());
    for (std::size_t a = 0; a < eta.size(); ++a)
    {
        out[a] = static_cast<float>(std::exp(eta[a] - shift));
        sum += out[a];
    }
    for (float &p : out)
    {
        p = static_cast<float>(p / sum);
    }
}

float logistic(double x)
{
    if (x > 20.0)
    {
        return 1.0f - 1e-6f;
    }
    if (x < -20.0)
    {
        return 1e-6f;
    }
    const float p = static_cast<float>(1.0 / (1.0 + std::exp(-x)));
    return std::min(1.0f - 1e-6f, std::max(1e-6f, p));
}

void enforce_sum_zero(std::vector<double> &v)
{
    const int last = static_cast<int>(v.size()) - 1;
    double sum = 0.0;
    for (int a = 0; a < last; ++a)
    {
        sum += v[a];
    }
    v[last] = -sum;
}

double normal_quadratic(double x, double sd)
{
    const double z = x / sd;
    return -0.5 * z * z;
}

void adapt_sd(float &sd, int accept, int attempt, int iteration, int burnin)
{
    if (iteration >= burnin or attempt <= 15)
    {
        return;
    }
    const float rate = (accept + 1.0f) / (attempt + 1.0f);
    sd += (rate - 0.23f) / std::sqrt(static_cast<float>(attempt + 1));
    sd = std::max(sd, 0.01f);
}

// Crank–Nicolson step size stays inside (0, 1).
void adapt_beta(float &beta, int accept, int attempt, int iteration, int burnin)
{
    adapt_sd(beta, accept, attempt, iteration, burnin);
    if (beta > 0.99f)
    {
        beta = 0.99f;
    }
}

void cap_sd(float &sd, float cap)
{
    if (sd > cap)
    {
        sd = cap;
    }
}

double whitened_prior(std::vector<double> const &w)
{
    double lp = 0.0;
    for (const double wi : w)
    {
        lp += normal_quadratic(wi, 1.0);
    }
    return lp;
}

// w' = sqrt(1 - beta^2) w + beta xi, xi standard normal. Reversible
// with respect to N(0, I), so a Metropolis ratio uses the likelihood only.
void propose_pcn(std::vector<double> &w, float beta, Sampler &sampler)
{
    const double b = std::min(0.99, std::max(0.0, static_cast<double>(beta)));
    const double rho = std::sqrt(std::max(0.0, 1.0 - b * b));
    for (double &wi : w)
    {
        const double xi =
            static_cast<double>(sampler.sample_epsilon(0.0f, 1.0f));
        wi = rho * wi + b * xi;
    }
}

double log_det_chol(std::vector<double> const &lower, int n)
{
    double ld = 0.0;
    for (int i = 0; i < n; ++i)
    {
        ld += std::log(lower[i * n + i]);
    }
    return ld;
}

std::vector<double> chol_solve_lower(std::vector<double> const &lower,
                                     std::vector<double> const &u)
{
    const int n = static_cast<int>(u.size());
    std::vector<double> w(n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        double sum = u[i];
        for (int k = 0; k < i; ++k)
        {
            sum -= lower[i * n + k] * w[k];
        }
        w[i] = sum / lower[i * n + i];
    }
    return w;
}

// Independence proposal for the log length given knot values u = L(ell) w.
// Equal-width bins on the log length, weighted by the Gaussian-process
// prior of u. The caller supplies the likelihood ratio. log_q_ratio is
// log q(ell) - log q(ell'), ready to add to the acceptance probability.
struct LengthConditional
{
    double ell;
    double log_q_ratio;
};

constexpr int k_length_bins = 32;

int length_bin(double ell, double lam_min, double width)
{
    int bin = static_cast<int>((std::log(ell) - lam_min) / width);
    if (bin < 0)
    {
        bin = 0;
    }
    if (bin >= k_length_bins)
    {
        bin = k_length_bins - 1;
    }
    return bin;
}

LengthConditional sample_length_conditional(
    std::vector<double> const &knot_x, std::vector<double> const &knot_y,
    std::vector<double> const &w, double ell, double ell_min, double ell_max,
    Sampler &sampler)
{
    const double lam_min = std::log(ell_min);
    const double lam_max = std::log(ell_max);
    const double width = (lam_max - lam_min) / k_length_bins;
    const auto u = knot_values_from_w(knot_x, knot_y, w, ell);
    const int n = static_cast<int>(w.size());

    std::vector<double> log_psi(k_length_bins, 0.0);
    for (int k = 0; k < k_length_bins; ++k)
    {
        const double ell_k = std::exp(lam_min + (k + 0.5) * width);
        auto c = covariance(knot_x, knot_y, ell_k);
        if (!cholesky(c, n))
        {
            throw std::runtime_error(
                "spatial covariance is not positive definite");
        }
        const auto wk = chol_solve_lower(c, u);
        double quad = 0.0;
        for (const double wi : wk)
        {
            quad += wi * wi;
        }
        log_psi[k] = -0.5 * quad - log_det_chol(c, n);
    }

    const int bin_cur = length_bin(ell, lam_min, width);
    std::vector<float> log_weights(k_length_bins);
    for (int k = 0; k < k_length_bins; ++k)
    {
        log_weights[k] = static_cast<float>(log_psi[k]);
    }
    std::vector<float> probs;
    const int bin_new =
        sampler.sample_categorical_log(log_weights, probs);
    const double frac = static_cast<double>(sampler.sample_unif());
    const double lam_new = lam_min + (bin_new + frac) * width;
    return LengthConditional{std::exp(lam_new),
                             log_psi[bin_cur] - log_psi[bin_new]};
}

// Replace w so the knot values L(ell) w stay fixed at ell_new.
// Returns log det L(ell_old) - log det L(ell_new).
double transport_whitened(std::vector<double> const &knot_x,
                          std::vector<double> const &knot_y,
                          std::vector<double> &w, double ell_old,
                          double ell_new)
{
    const int n = static_cast<int>(w.size());
    auto cold = covariance(knot_x, knot_y, ell_old);
    auto cnew = covariance(knot_x, knot_y, ell_new);
    if (!cholesky(cold, n) or !cholesky(cnew, n))
    {
        throw std::runtime_error(
            "spatial covariance is not positive definite");
    }
    const double log_jac = log_det_chol(cold, n) - log_det_chol(cnew, n);
    const auto u = chol_multiply(cold, w);
    w = chol_solve_lower(cnew, u);
    return log_jac;
}

int neutral_loading_dim(SpatialField const &field)
{
    int n = 0;
    for (int locus = 0; locus < field.n_loci; ++locus)
    {
        if (field.is_resistance(locus))
        {
            continue;
        }
        n += field.n_alleles[locus] - 1;
    }
    return n;
}
}  // namespace

bool SpatialField::is_resistance(int locus) const
{
    return resistance_of_locus[locus] >= 0;
}

const std::vector<float> &SpatialField::table(int sample, int locus) const
{
    return tables[sample][locus];
}

std::vector<double> spatial_values_at(std::vector<double> const &x,
                                      std::vector<double> const &y,
                                      std::vector<double> const &knot_x,
                                      std::vector<double> const &knot_y,
                                      std::vector<double> const &knot_values,
                                      double ell)
{
    const int n = static_cast<int>(x.size());
    const int m = static_cast<int>(knot_x.size());
    auto c = covariance(knot_x, knot_y, ell);
    if (!cholesky(c, m))
    {
        throw std::runtime_error(
            "spatial covariance is not positive definite");
    }
    // Solve C v = knot_values, C = L L^T. Forward then back substitution.
    std::vector<double> z(m, 0.0);
    for (int i = 0; i < m; ++i)
    {
        double sum = knot_values[i];
        for (int k = 0; k < i; ++k)
        {
            sum -= c[i * m + k] * z[k];
        }
        z[i] = sum / c[i * m + i];
    }
    std::vector<double> v(m, 0.0);
    for (int i = m - 1; i >= 0; --i)
    {
        double sum = z[i];
        for (int k = i + 1; k < m; ++k)
        {
            sum -= c[k * m + i] * v[k];
        }
        v[i] = sum / c[i * m + i];
    }

    std::vector<double> out(n, 0.0);
    for (int s = 0; s < n; ++s)
    {
        double sum = 0.0;
        for (int a = 0; a < m; ++a)
        {
            const double d = distance(x[s], y[s], knot_x[a], knot_y[a]);
            sum += std::exp(-d / ell) * v[a];
        }
        out[s] = sum;
    }
    return out;
}

std::vector<double> SpatialField::neutral_at_knots() const
{
    return knot_values_from_w(knot_x, knot_y, w, ell);
}

std::vector<double> SpatialField::resistance_at_knots(int r) const
{
    auto u = knot_values_from_w(knot_x, knot_y, w_r[r], ell_r[r]);
    for (double &ui : u)
    {
        ui *= scale_r[r];
    }
    return u;
}

std::vector<double> SpatialField::coi_deviation_at_knots() const
{
    auto u = knot_values_from_w(knot_x, knot_y, w_coi, ell_coi);
    for (double &ui : u)
    {
        ui *= scale_coi;
    }
    return u;
}

void SpatialField::rebuild_coi(double lam_min, double lam_max)
{
    const auto h = spatial_values_at(sample_x, sample_y, knot_x, knot_y,
                                     coi_deviation_at_knots(), ell_coi);
    lambda_at.resize(n_samples);
    for (int s = 0; s < n_samples; ++s)
    {
        double lam = std::exp(alpha_coi + h[s]);
        if (lam < lam_min)
        {
            lam = lam_min;
        }
        if (lam > lam_max)
        {
            lam = lam_max;
        }
        lambda_at[s] = lam;
    }
}

void SpatialField::rebuild()
{
    const auto neutral = neutral_at_knots();
    const auto f =
        spatial_values_at(sample_x, sample_y, knot_x, knot_y, neutral, ell);

    std::vector<std::vector<double>> h(resistance_loci.size());
    for (std::size_t r = 0; r < resistance_loci.size(); ++r)
    {
        const auto at_knots = resistance_at_knots(static_cast<int>(r));
        h[r] = spatial_values_at(sample_x, sample_y, knot_x, knot_y, at_knots,
                                 ell_r[r]);
    }

    tables.assign(n_samples, {});
    for (int s = 0; s < n_samples; ++s)
    {
        tables[s].resize(n_loci);
        for (int locus = 0; locus < n_loci; ++locus)
        {
            const int alleles = n_alleles[locus];
            const int r = resistance_of_locus[locus];
            if (r >= 0)
            {
                const float p = logistic(alpha_r[r] + h[r][s]);
                tables[s][locus].assign(alleles, 0.0f);
                tables[s][locus][resistance_allele] = p;
                const float other = (1.0f - p) / static_cast<float>(alleles - 1);
                for (int a = 0; a < alleles; ++a)
                {
                    if (a != resistance_allele)
                    {
                        tables[s][locus][a] = other;
                    }
                }
                continue;
            }
            std::vector<double> eta(alleles);
            for (int a = 0; a < alleles; ++a)
            {
                eta[a] = alpha[locus][a] + loading[locus][a] * f[s];
            }
            softmax(eta, tables[s][locus]);
        }
    }
}

double SpatialField::log_prior() const
{
    double lp = 0.0;
    for (const double wi : w)
    {
        lp += normal_quadratic(wi, 1.0);
    }
    for (int locus = 0; locus < n_loci; ++locus)
    {
        if (is_resistance(locus))
        {
            continue;
        }
        const int last = n_alleles[locus] - 1;
        for (int a = 0; a < last; ++a)
        {
            lp += normal_quadratic(alpha[locus][a], baseline_sd);
            lp += normal_quadratic(loading[locus][a], loading_sd);
        }
    }
    for (std::size_t r = 0; r < resistance_loci.size(); ++r)
    {
        for (const double wi : w_r[r])
        {
            lp += normal_quadratic(wi, 1.0);
        }
        lp += normal_quadratic(scale_r[r], 1.0);
        lp += normal_quadratic(alpha_r[r], baseline_sd);
    }
    for (const double wi : w_coi)
    {
        lp += normal_quadratic(wi, 1.0);
    }
    lp += normal_quadratic(scale_coi, 1.0);
    // Gamma on the baseline mean exp(alpha), with the log Jacobian so the
    // density is over alpha. A flat field is the single shared mean.
    const double lam0 = std::exp(alpha_coi);
    lp += R::dgamma(lam0, coi_shape, coi_scale, 1) + alpha_coi;
    return lp;
}

void SpatialField::write_mean(std::vector<std::vector<float>> &dest) const
{
    if (n_samples == 0)
    {
        return;
    }
    for (int locus = 0; locus < n_loci; ++locus)
    {
        const int alleles = n_alleles[locus];
        dest[locus].assign(alleles, 0.0f);
        for (int s = 0; s < n_samples; ++s)
        {
            for (int a = 0; a < alleles; ++a)
            {
                dest[locus][a] += tables[s][locus][a];
            }
        }
        for (int a = 0; a < alleles; ++a)
        {
            dest[locus][a] /= static_cast<float>(n_samples);
        }
    }
}

namespace
{
std::vector<int> neutral_loci_of(SpatialField const &field)
{
    std::vector<int> loci;
    for (int locus = 0; locus < field.n_loci; ++locus)
    {
        if (!field.is_resistance(locus))
        {
            loci.push_back(locus);
        }
    }
    return loci;
}
}  // namespace

void Chain::recompute_loci(std::vector<int> const &loci)
{
    spatial_field_.rebuild();
    for (const int locus : loci)
    {
        for (int s = 0; s < spatial_field_.n_samples; ++s)
        {
            calculate_genotype_likelihood(s, locus);
        }
    }
}

void Chain::save_loci(std::vector<int> const &loci)
{
    for (const int locus : loci)
    {
        for (int s = 0; s < spatial_field_.n_samples; ++s)
        {
            save_genotype_likelihood(s, locus);
        }
    }
}

void Chain::restore_loci(std::vector<int> const &loci)
{
    spatial_field_.rebuild();
    for (const int locus : loci)
    {
        for (int s = 0; s < spatial_field_.n_samples; ++s)
        {
            restore_genotype_likelihood(s, locus);
        }
    }
}

const std::vector<float> &Chain::frequency_table(int sample, int locus) const
{
    if (params.spatial)
    {
        return spatial_field_.table(sample, locus);
    }
    return p[z[sample]][locus];
}

void Chain::initialize_spatial()
{
    if (!params.spatial)
    {
        return;
    }
    auto &field = spatial_field_;
    const int n = static_cast<int>(genotyping_data.num_samples);
    const int m = static_cast<int>(params.knot_x.size());
    const int n_loci = static_cast<int>(genotyping_data.num_loci);
    if (m < 2 || static_cast<int>(params.spatial_x.size()) != n ||
        static_cast<int>(params.spatial_y.size()) != n ||
        static_cast<int>(params.knot_y.size()) != m ||
        !(params.spatial_ell_min > 0.0f) ||
        !(params.spatial_ell_max > params.spatial_ell_min))
    {
        Rcpp::stop(
            "spatial coordinates must have one row per sample and at least two knots");
    }
    field.n_samples = n;
    field.n_knots = m;
    field.n_loci = n_loci;
    field.sample_x.assign(params.spatial_x.begin(), params.spatial_x.end());
    field.sample_y.assign(params.spatial_y.begin(), params.spatial_y.end());
    field.knot_x.assign(params.knot_x.begin(), params.knot_x.end());
    field.knot_y.assign(params.knot_y.begin(), params.knot_y.end());
    field.ell_min = params.spatial_ell_min;
    field.ell_max = params.spatial_ell_max;
    field.baseline_sd = params.spatial_baseline_sd;
    field.loading_sd = params.spatial_loading_sd;
    field.resistance_allele = params.resistance_allele;
    field.n_alleles.assign(genotyping_data.num_alleles.begin(),
                           genotyping_data.num_alleles.end());
    field.resistance_loci = params.resistance_loci;
    field.resistance_of_locus.assign(n_loci, -1);
    for (std::size_t r = 0; r < field.resistance_loci.size(); ++r)
    {
        const int locus = field.resistance_loci[r];
        if (locus < 0 || locus >= n_loci ||
            field.resistance_allele < 0 ||
            field.resistance_allele >= field.n_alleles[locus])
        {
            Rcpp::stop(
                "a resistance locus is out of range, or its allele index is");
        }
        field.resistance_of_locus[locus] = static_cast<int>(r);
    }

    std::vector<double> gaps;
    for (int i = 0; i < m; ++i)
    {
        for (int j = i + 1; j < m; ++j)
        {
            gaps.push_back(distance(field.knot_x[i], field.knot_y[i],
                                    field.knot_x[j], field.knot_y[j]));
        }
    }
    if (gaps.empty())
    {
        Rcpp::stop("spatial knots must contain at least two locations");
    }
    std::nth_element(gaps.begin(), gaps.begin() + gaps.size() / 2, gaps.end());
    field.ell = gaps[gaps.size() / 2];
    field.ell = std::min(field.ell_max, std::max(field.ell_min, field.ell));

    field.w.assign(m, 0.0);
    field.alpha.assign(n_loci, {});
    field.loading.assign(n_loci, {});
    for (int locus = 0; locus < n_loci; ++locus)
    {
        const int alleles = field.n_alleles[locus];
        auto freq = empirical_allele_frequencies(locus, all_samples_);
        field.alpha[locus].assign(alleles, 0.0);
        field.loading[locus].assign(alleles, 0.0);
        if (field.is_resistance(locus))
        {
            continue;
        }
        double mean_log = 0.0;
        for (int a = 0; a < alleles; ++a)
        {
            field.alpha[locus][a] = std::log(static_cast<double>(freq[a]));
            mean_log += field.alpha[locus][a];
        }
        mean_log /= alleles;
        for (int a = 0; a < alleles; ++a)
        {
            field.alpha[locus][a] -= mean_log;
        }
    }

    const int n_res = static_cast<int>(field.resistance_loci.size());
    field.w_r.assign(n_res, std::vector<double>(m, 0.0));
    field.ell_r.assign(n_res, field.ell);
    field.scale_r.assign(n_res, SpatialField::min_scale);
    field.alpha_r.assign(n_res, 0.0);
    for (int r = 0; r < n_res; ++r)
    {
        const int locus = field.resistance_loci[r];
        auto freq = empirical_allele_frequencies(locus, all_samples_);
        double p = freq[field.resistance_allele];
        p = std::min(1.0 - 1e-4, std::max(1e-4, p));
        field.alpha_r[r] = std::log(p / (1.0 - p));
    }

    field.locus_sd.assign(n_loci, 0.1f);
    field.locus_accept.assign(n_loci, 0);
    field.locus_attempt.assign(n_loci, 0);
    field.r_w_sd.assign(n_res, 0.3f);
    field.r_w_accept.assign(n_res, 0);
    field.r_w_attempt.assign(n_res, 0);
    field.r_amp_sd.assign(n_res, 0.15f);
    field.r_amp_accept.assign(n_res, 0);
    field.r_amp_attempt.assign(n_res, 0);
    field.r_ell_accept.assign(n_res, 0);
    field.r_ell_attempt.assign(n_res, 0);
    field.r_scale_sd.assign(n_res, 0.15f);
    field.r_scale_accept.assign(n_res, 0);
    field.r_scale_attempt.assign(n_res, 0);
    field.r_alpha_sd.assign(n_res, 0.1f);
    field.r_alpha_accept.assign(n_res, 0);
    field.r_alpha_attempt.assign(n_res, 0);

    field.w_coi.assign(m, 0.0);
    field.ell_coi = field.ell;
    field.scale_coi = SpatialField::min_scale;
    double mean_target = std::max(static_cast<double>(mean_coi[0]), 1e-5);
    if (spatial_ecoi())
    {
        double e_sum = 0.0;
        for (int i = 0; i < n; ++i)
        {
            e_sum += sample_effective_coi(i);
        }
        mean_target = std::max(e_sum / static_cast<double>(n), 1.0);
    }
    field.alpha_coi = std::log(mean_target);
    field.coi_shape = params.mean_coi_shape;
    field.coi_scale = params.mean_coi_scale;
    field.coi_w_sd = 0.3f;
    field.coi_w_accept = 0;
    field.coi_w_attempt = 0;
    field.coi_amp_sd = 0.15f;
    field.coi_amp_accept = 0;
    field.coi_amp_attempt = 0;
    field.coi_ell_accept = 0;
    field.coi_ell_attempt = 0;
    field.coi_scale_sd = 0.15f;
    field.coi_scale_accept = 0;
    field.coi_scale_attempt = 0;
    field.coi_alpha_sd = 0.1f;
    field.coi_alpha_accept = 0;
    field.coi_alpha_attempt = 0;

    field.rebuild();
    field.rebuild_coi(spatial_ecoi() ? 1.0 : 1e-5, params.max_coi);
    field.write_mean(p[0]);
    spatial_prior_ = field.log_prior();
    if (!spatial_ecoi())
    {
        double lam_sum = 0.0;
        for (const double lam : field.lambda_at)
        {
            lam_sum += lam;
        }
        mean_coi[0] = static_cast<float>(lam_sum / n);
    }
}

void Chain::update_spatial(int iteration)
{
    auto &field = spatial_field_;
    const auto neutral = neutral_loci_of(field);

    // One Crank-Nicolson proposal for every knot. The covariance couples
    // them, so a knot-wise likelihood pass would repeat the same work.
    // The Gaussian prior cancels, which is the w_prior term below.
    {
        const auto saved = field.w;
        const double saved_w_prior = whitened_prior(saved);
        ++field.w_attempt;
        propose_pcn(field.w, field.w_sd, sampler);
        const double w_prior_ratio = whitened_prior(field.w) - saved_w_prior;
        const double saved_prior = spatial_prior_;
        recompute_loci(neutral);
        spatial_prior_ = field.log_prior();
        const double new_llik = calc_new_likelihood();
        const double new_prior = calc_new_prior();
        const double log_ratio = tempered_llik_change(new_llik) +
                                 (new_prior - prior) - w_prior_ratio;
        if (mh_reject(log_ratio))
        {
            field.w = saved;
            spatial_prior_ = saved_prior;
            restore_loci(neutral);
        }
        else
        {
            accept_llik(new_llik);
            prior = new_prior;
            save_loci(neutral);
            ++field.w_accept;
        }
        adapt_beta(field.w_sd, field.w_accept, field.w_attempt, iteration,
                   params.burnin);
    }

    // loading * (L w) is unchanged if the weights grow and the loadings
    // shrink. The likelihood stays put; the prior and the volume of the map
    // decide the move. n_free is the number of free loading coordinates.
    {
        const int n_free = neutral_loading_dim(field);
        if (n_free > 0)
        {
            ++field.amp_attempt;
            const auto saved_w = field.w;
            const auto saved_loading = field.loading;
            const double c = std::exp(static_cast<double>(
                sampler.sample_epsilon(0.0f, field.amp_sd)));
            bool finite = std::isfinite(c) and c > 0.0;
            if (finite)
            {
                for (double &wi : field.w)
                {
                    wi *= c;
                }
                for (int locus = 0; locus < field.n_loci; ++locus)
                {
                    if (field.is_resistance(locus))
                    {
                        continue;
                    }
                    for (double &b : field.loading[locus])
                    {
                        b /= c;
                    }
                }
                for (const double wi : field.w)
                {
                    finite = finite and std::isfinite(wi);
                }
                for (int locus = 0; locus < field.n_loci and finite; ++locus)
                {
                    for (const double b : field.loading[locus])
                    {
                        finite = finite and std::isfinite(b);
                    }
                }
            }
            if (finite)
            {
                const double saved_spatial = spatial_prior_;
                field.rebuild();
                spatial_prior_ = field.log_prior();
                const double new_prior = calc_new_prior();
                const double log_jac =
                    static_cast<double>(field.n_knots - n_free) * std::log(c);
                if (mh_reject(new_prior - prior + log_jac))
                {
                    field.w = saved_w;
                    field.loading = saved_loading;
                    spatial_prior_ = saved_spatial;
                    field.rebuild();
                }
                else
                {
                    prior = new_prior;
                    ++field.amp_accept;
                }
            }
            else
            {
                field.w = saved_w;
                field.loading = saved_loading;
            }
            adapt_sd(field.amp_sd, field.amp_accept, field.amp_attempt,
                     iteration, params.burnin);
            cap_sd(field.amp_sd, 1.0f);
        }
    }

    // Draw a new length from its conditional prior given the knot values,
    // then retie the weights so those values stay fixed. The likelihood
    // ratio corrects the draw when the interpolant depends on the length.
    {
        const auto saved_w = field.w;
        const double saved_ell = field.ell;
        ++field.ell_attempt;
        const LengthConditional draw = sample_length_conditional(
            field.knot_x, field.knot_y, field.w, saved_ell, field.ell_min,
            field.ell_max, sampler);
        const double log_jac = transport_whitened(
            field.knot_x, field.knot_y, field.w, saved_ell, draw.ell);
        field.ell = draw.ell;
        const double saved_prior = spatial_prior_;
        recompute_loci(neutral);
        spatial_prior_ = field.log_prior();
        const double new_llik = calc_new_likelihood();
        const double new_prior = calc_new_prior();
        const double log_ratio = tempered_llik_change(new_llik) +
                                 (new_prior - prior) + log_jac +
                                 draw.log_q_ratio;
        if (mh_reject(log_ratio))
        {
            field.w = saved_w;
            field.ell = saved_ell;
            spatial_prior_ = saved_prior;
            restore_loci(neutral);
        }
        else
        {
            accept_llik(new_llik);
            prior = new_prior;
            save_loci(neutral);
            ++field.ell_accept;
        }
    }

    for (const int locus : neutral)
    {
        const int last = field.n_alleles[locus] - 1;
        auto saved_alpha = field.alpha[locus];
        auto saved_loading = field.loading[locus];
        ++field.locus_attempt[locus];
        for (int a = 0; a < last; ++a)
        {
            field.alpha[locus][a] = sampler.sample_epsilon(
                static_cast<float>(saved_alpha[a]), field.locus_sd[locus]);
            field.loading[locus][a] = sampler.sample_epsilon(
                static_cast<float>(saved_loading[a]), field.locus_sd[locus]);
        }
        enforce_sum_zero(field.alpha[locus]);
        enforce_sum_zero(field.loading[locus]);
        const double saved_prior = spatial_prior_;
        const std::vector<int> one{locus};
        recompute_loci(one);
        spatial_prior_ = field.log_prior();
        const double new_llik = calc_new_likelihood();
        const double new_prior = calc_new_prior();
        const double log_ratio =
            tempered_llik_change(new_llik) + (new_prior - prior);
        if (mh_reject(log_ratio))
        {
            field.alpha[locus] = std::move(saved_alpha);
            field.loading[locus] = std::move(saved_loading);
            spatial_prior_ = saved_prior;
            restore_loci(one);
        }
        else
        {
            accept_llik(new_llik);
            prior = new_prior;
            save_loci(one);
            ++field.locus_accept[locus];
        }
        adapt_sd(field.locus_sd[locus], field.locus_accept[locus],
                 field.locus_attempt[locus], iteration, params.burnin);
    }

    for (int r = 0; r < static_cast<int>(field.resistance_loci.size()); ++r)
    {
        const int locus = field.resistance_loci[r];
        const std::vector<int> one{locus};

        {
            const auto saved = field.w_r[r];
            const double saved_w_prior = whitened_prior(saved);
            ++field.r_w_attempt[r];
            propose_pcn(field.w_r[r], field.r_w_sd[r], sampler);
            const double w_prior_ratio =
                whitened_prior(field.w_r[r]) - saved_w_prior;
            const double saved_prior = spatial_prior_;
            recompute_loci(one);
            spatial_prior_ = field.log_prior();
            const double new_llik = calc_new_likelihood();
            const double new_prior = calc_new_prior();
            const double log_ratio = tempered_llik_change(new_llik) +
                                     (new_prior - prior) - w_prior_ratio;
            if (mh_reject(log_ratio))
            {
                field.w_r[r] = saved;
                spatial_prior_ = saved_prior;
                restore_loci(one);
            }
            else
            {
                accept_llik(new_llik);
                prior = new_prior;
                save_loci(one);
                ++field.r_w_accept[r];
            }
            adapt_beta(field.r_w_sd[r], field.r_w_accept[r],
                       field.r_w_attempt[r], iteration, params.burnin);
        }

        // scale * (L w) is unchanged if the weights grow and the scale shrinks.
        {
            ++field.r_amp_attempt[r];
            const auto saved_w = field.w_r[r];
            const double saved_scale = field.scale_r[r];
            const double c = std::exp(static_cast<double>(
                sampler.sample_epsilon(0.0f, field.r_amp_sd[r])));
            const double proposed_scale = saved_scale / c;
            if (std::isfinite(c) and c > 0.0 and
                proposed_scale >= SpatialField::min_scale)
            {
                for (double &wi : field.w_r[r])
                {
                    wi *= c;
                }
                field.scale_r[r] = proposed_scale;
                const double saved_spatial = spatial_prior_;
                const double log_jac =
                    static_cast<double>(field.n_knots - 1) * std::log(c);
                spatial_prior_ = field.log_prior();
                const double new_prior = calc_new_prior();
                if (mh_reject(new_prior - prior + log_jac))
                {
                    field.w_r[r] = saved_w;
                    field.scale_r[r] = saved_scale;
                    spatial_prior_ = saved_spatial;
                }
                else
                {
                    prior = new_prior;
                    field.rebuild();
                    ++field.r_amp_accept[r];
                }
            }
            adapt_sd(field.r_amp_sd[r], field.r_amp_accept[r],
                     field.r_amp_attempt[r], iteration, params.burnin);
            cap_sd(field.r_amp_sd[r], 1.0f);
        }

        {
            const auto saved_w = field.w_r[r];
            const double saved_ell = field.ell_r[r];
            ++field.r_ell_attempt[r];
            const LengthConditional draw = sample_length_conditional(
                field.knot_x, field.knot_y, field.w_r[r], saved_ell,
                field.ell_min, field.ell_max, sampler);
            const double log_jac = transport_whitened(
                field.knot_x, field.knot_y, field.w_r[r], saved_ell, draw.ell);
            field.ell_r[r] = draw.ell;
            const double saved_prior = spatial_prior_;
            recompute_loci(one);
            spatial_prior_ = field.log_prior();
            const double new_llik = calc_new_likelihood();
            const double new_prior = calc_new_prior();
            const double log_ratio = tempered_llik_change(new_llik) +
                                     (new_prior - prior) + log_jac +
                                     draw.log_q_ratio;
            if (mh_reject(log_ratio))
            {
                field.w_r[r] = saved_w;
                field.ell_r[r] = saved_ell;
                spatial_prior_ = saved_prior;
                restore_loci(one);
            }
            else
            {
                accept_llik(new_llik);
                prior = new_prior;
                save_loci(one);
                ++field.r_ell_accept[r];
            }
        }

        {
            const double saved_scale = field.scale_r[r];
            ++field.r_scale_attempt[r];
            const double prop = std::exp(
                std::log(saved_scale) +
                sampler.sample_epsilon(0.0f, field.r_scale_sd[r]));
            if (prop >= SpatialField::min_scale)
            {
                field.scale_r[r] = prop;
                const double saved_prior = spatial_prior_;
                recompute_loci(one);
                spatial_prior_ = field.log_prior();
                const double new_llik = calc_new_likelihood();
                const double new_prior = calc_new_prior();
                const double log_ratio =
                    tempered_llik_change(new_llik) + (new_prior - prior) +
                    std::log(prop / saved_scale);
                if (mh_reject(log_ratio))
                {
                    field.scale_r[r] = saved_scale;
                    spatial_prior_ = saved_prior;
                    restore_loci(one);
                }
                else
                {
                    accept_llik(new_llik);
                    prior = new_prior;
                    save_loci(one);
                    ++field.r_scale_accept[r];
                }
            }
            adapt_sd(field.r_scale_sd[r], field.r_scale_accept[r],
                     field.r_scale_attempt[r], iteration, params.burnin);
        }

        {
            const double saved_alpha = field.alpha_r[r];
            ++field.r_alpha_attempt[r];
            field.alpha_r[r] = sampler.sample_epsilon(
                static_cast<float>(saved_alpha), field.r_alpha_sd[r]);
            const double saved_prior = spatial_prior_;
            recompute_loci(one);
            spatial_prior_ = field.log_prior();
            const double new_llik = calc_new_likelihood();
            const double new_prior = calc_new_prior();
            const double log_ratio =
                tempered_llik_change(new_llik) + (new_prior - prior);
            if (mh_reject(log_ratio))
            {
                field.alpha_r[r] = saved_alpha;
                spatial_prior_ = saved_prior;
                restore_loci(one);
            }
            else
            {
                accept_llik(new_llik);
                prior = new_prior;
                save_loci(one);
                ++field.r_alpha_accept[r];
            }
            adapt_sd(field.r_alpha_sd[r], field.r_alpha_accept[r],
                     field.r_alpha_attempt[r], iteration, params.burnin);
        }
    }

    field.write_mean(p[0]);
}

void Chain::rebuild_spatial_coi()
{
    spatial_field_.rebuild_coi(spatial_ecoi() ? 1.0 : 1e-5, params.max_coi);
}

double Chain::spatial_coi_log_ratio(std::vector<double> const &lambda_old)
{
    const auto &field = spatial_field_;
    double ratio = field.log_prior() - spatial_prior_;
    for (int i = 0; i < field.n_samples; ++i)
    {
        const float proposed = static_cast<float>(field.lambda_at[i]);
        const float current = static_cast<float>(lambda_old[i]);
        if (params.co_transmission)
        {
            ratio += jb_log_sum(jb_state_[i], proposed) -
                     jb_log_sum(jb_state_[i], current);
        }
        else if (params.allow_relatedness and m[i] != 1)
        {
            ratio += eff_coi_log_sum(ecoi_state_[i], proposed) -
                     eff_coi_log_sum(ecoi_state_[i], current);
        }
        else
        {
            ratio += sampler.get_coi_log_prior(m[i], proposed) -
                     sampler.get_coi_log_prior(m[i], current);
        }
    }
    return ratio;
}

void Chain::accept_spatial_coi()
{
    auto &field = spatial_field_;
    spatial_prior_ = field.log_prior();
    const int n = field.n_samples;
    if (params.co_transmission)
    {
        for (int i = 0; i < n; ++i)
        {
            const float lam = coi_mean(i);
            jb_commit(i, jb_state_[i], lam, jb_log_sum(jb_state_[i], lam));
        }
    }
    else if (params.allow_relatedness)
    {
        for (int i = 0; i < n; ++i)
        {
            if (m[i] == 1)
            {
                calculate_coi_likelihood(i);
                save_coi_likelihood(i);
            }
            else
            {
                eff_coi_commit(i, ecoi_state_[i],
                               eff_coi_log_sum(ecoi_state_[i], coi_mean(i)));
            }
        }
    }
    else
    {
        for (int i = 0; i < n; ++i)
        {
            calculate_coi_likelihood(i);
            save_coi_likelihood(i);
        }
    }
    double sum = 0.0;
    for (const double lam : field.lambda_at)
    {
        sum += lam;
    }
    mean_coi[0] = static_cast<float>(sum / static_cast<double>(n));
    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}

void Chain::update_spatial_coi(int iteration)
{
    auto &field = spatial_field_;

    auto propose = [&](double log_jacobian) {
        if (spatial_ecoi())
        {
            // The genotype likelihood depends on e, which this proposal
            // leaves where it is. Only the prior mean of e moves.
            const double saved_spatial = spatial_prior_;
            rebuild_spatial_coi();
            spatial_prior_ = field.log_prior();
            const double new_prior = calc_new_prior();
            if (mh_reject(new_prior - prior + log_jacobian))
            {
                spatial_prior_ = saved_spatial;
                return false;
            }
            prior = new_prior;
            return true;
        }
        const auto lambda_old = field.lambda_at;
        rebuild_spatial_coi();
        const double ratio = spatial_coi_log_ratio(lambda_old) + log_jacobian;
        if (mh_reject(ratio))
        {
            return false;
        }
        accept_spatial_coi();
        return true;
    };

    {
        const auto saved_w = field.w_coi;
        const double saved_w_prior = whitened_prior(saved_w);
        ++field.coi_w_attempt;
        propose_pcn(field.w_coi, field.coi_w_sd, sampler);
        const double w_prior_ratio = whitened_prior(field.w_coi) - saved_w_prior;
        // propose() includes the Gaussian prior on w. Crank-Nicolson already
        // accounts for it, so subtract that piece back out.
        if (!propose(-w_prior_ratio))
        {
            field.w_coi = saved_w;
            rebuild_spatial_coi();
        }
        else
        {
            ++field.coi_w_accept;
        }
        adapt_beta(field.coi_w_sd, field.coi_w_accept, field.coi_w_attempt,
                   iteration, params.burnin);
    }

    // scale * (L w) is unchanged. Leave the cached mean where it is so a
    // complexity redraw is not mixed into a reparameterization.
    {
        ++field.coi_amp_attempt;
        const auto saved_w = field.w_coi;
        const double saved_scale = field.scale_coi;
        const double c = std::exp(static_cast<double>(
            sampler.sample_epsilon(0.0f, field.coi_amp_sd)));
        const double proposed_scale = saved_scale / c;
        if (std::isfinite(c) and c > 0.0 and
            proposed_scale >= SpatialField::min_scale)
        {
            for (double &wi : field.w_coi)
            {
                wi *= c;
            }
            field.scale_coi = proposed_scale;
            const double saved_spatial = spatial_prior_;
            const double log_jac =
                static_cast<double>(field.n_knots - 1) * std::log(c);
            spatial_prior_ = field.log_prior();
            const double new_prior = calc_new_prior();
            if (mh_reject(new_prior - prior + log_jac))
            {
                field.w_coi = saved_w;
                field.scale_coi = saved_scale;
                spatial_prior_ = saved_spatial;
            }
            else
            {
                prior = new_prior;
                ++field.coi_amp_accept;
            }
        }
        adapt_sd(field.coi_amp_sd, field.coi_amp_accept, field.coi_amp_attempt,
                 iteration, params.burnin);
        cap_sd(field.coi_amp_sd, 1.0f);
    }

    {
        const auto saved_w = field.w_coi;
        const double saved_ell = field.ell_coi;
        ++field.coi_ell_attempt;
        const LengthConditional draw = sample_length_conditional(
            field.knot_x, field.knot_y, field.w_coi, saved_ell, field.ell_min,
            field.ell_max, sampler);
        const double log_jac = transport_whitened(
            field.knot_x, field.knot_y, field.w_coi, saved_ell, draw.ell);
        field.ell_coi = draw.ell;
        if (!propose(log_jac + draw.log_q_ratio))
        {
            field.w_coi = saved_w;
            field.ell_coi = saved_ell;
            rebuild_spatial_coi();
        }
        else
        {
            ++field.coi_ell_accept;
        }
    }

    {
        const double saved_scale = field.scale_coi;
        ++field.coi_scale_attempt;
        const double prop = std::exp(
            std::log(saved_scale) +
            sampler.sample_epsilon(0.0f, field.coi_scale_sd));
        if (prop >= SpatialField::min_scale)
        {
            field.scale_coi = prop;
            if (!propose(std::log(prop / saved_scale)))
            {
                field.scale_coi = saved_scale;
                rebuild_spatial_coi();
            }
            else
            {
                ++field.coi_scale_accept;
            }
        }
        adapt_sd(field.coi_scale_sd, field.coi_scale_accept,
                 field.coi_scale_attempt, iteration, params.burnin);
    }

    {
        const double saved_alpha = field.alpha_coi;
        ++field.coi_alpha_attempt;
        field.alpha_coi = sampler.sample_epsilon(
            static_cast<float>(saved_alpha), field.coi_alpha_sd);
        if (!propose(0.0))
        {
            field.alpha_coi = saved_alpha;
            rebuild_spatial_coi();
        }
        else
        {
            ++field.coi_alpha_accept;
        }
        adapt_sd(field.coi_alpha_sd, field.coi_alpha_accept,
                 field.coi_alpha_attempt, iteration, params.burnin);
    }
}

// [[Rcpp::export]]
Rcpp::NumericVector spatial_interpolate_rcpp(Rcpp::NumericMatrix coordinates,
                                             Rcpp::NumericMatrix knots,
                                             Rcpp::NumericVector knot_values,
                                             double ell)
{
    std::vector<double> x(coordinates.nrow());
    std::vector<double> y(coordinates.nrow());
    for (int i = 0; i < coordinates.nrow(); ++i)
    {
        x[i] = coordinates(i, 0);
        y[i] = coordinates(i, 1);
    }
    std::vector<double> kx(knots.nrow());
    std::vector<double> ky(knots.nrow());
    for (int i = 0; i < knots.nrow(); ++i)
    {
        kx[i] = knots(i, 0);
        ky[i] = knots(i, 1);
    }
    std::vector<double> u = Rcpp::as<std::vector<double>>(knot_values);
    return Rcpp::wrap(spatial_values_at(x, y, kx, ky, u, ell));
}

// [[Rcpp::export]]
Rcpp::List spatial_transport_rcpp(Rcpp::NumericMatrix knots,
                                  Rcpp::NumericVector w, double ell_old,
                                  double ell_new)
{
    std::vector<double> kx(knots.nrow());
    std::vector<double> ky(knots.nrow());
    for (int i = 0; i < knots.nrow(); ++i)
    {
        kx[i] = knots(i, 0);
        ky[i] = knots(i, 1);
    }
    std::vector<double> ww = Rcpp::as<std::vector<double>>(w);
    const double log_jac =
        transport_whitened(kx, ky, ww, ell_old, ell_new);
    return Rcpp::List::create(Rcpp::Named("w") = Rcpp::wrap(ww),
                              Rcpp::Named("log_jacobian") = log_jac);
}
