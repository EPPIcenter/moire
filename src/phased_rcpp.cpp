#include "phased_folded_is.h"
#include "phased_subset_dp.h"

#include <Rcpp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace moire::phased;

void validate_coi_bounds(int coi, bool dropout_enabled, const char* arg_name) {
    const int cap = max_supported_coi(dropout_enabled);
    if (coi < 1 || coi > cap) {
        if (dropout_enabled) {
            Rcpp::stop(
                "`%s` must be between 1 and %d when `dropout = TRUE` (got %d)",
                arg_name, cap, coi
            );
        }
        Rcpp::stop("`%s` must be between 1 and %d (got %d)", arg_name, cap, coi);
    }
}

void copy_counts_row_major(
    const Rcpp::IntegerMatrix& counts_mat,
    std::vector<int32_t>& out_counts,
    std::vector<int32_t>& out_totals
) {
    const int n_loci = counts_mat.nrow();
    const int max_alleles = counts_mat.ncol();
    out_counts.assign(static_cast<size_t>(n_loci) * max_alleles, 0);
    out_totals.assign(n_loci, 0);
    for (int l = 0; l < n_loci; ++l) {
        int32_t tot = 0;
        for (int a = 0; a < max_alleles; ++a) {
            const int32_t c = std::max(0, static_cast<int32_t>(counts_mat(l, a)));
            out_counts[static_cast<size_t>(l) * max_alleles + a] = c;
            tot += c;
        }
        out_totals[l] = tot;
    }
}

void copy_double_row_major(
    const Rcpp::NumericMatrix& mat,
    std::vector<double>& out
) {
    const int nrow = mat.nrow();
    const int ncol = mat.ncol();
    out.assign(static_cast<size_t>(nrow) * ncol, 0.0);
    for (int r = 0; r < nrow; ++r) {
        for (int c = 0; c < ncol; ++c) {
            out[static_cast<size_t>(r) * ncol + c] = mat(r, c);
        }
    }
}

void unpack_read_disp_vector(
    const Rcpp::NumericVector& kv,
    int num_loci,
    std::vector<double>& out
) {
    out.resize(num_loci);
    if (kv.size() == 1) {
        const double v = kv[0];
        if (!std::isfinite(v) || v <= 0.0) {
            Rcpp::stop("`read_disp` must be positive and finite");
        }
        std::fill(out.begin(), out.end(), v);
    } else if (kv.size() == num_loci) {
        for (int l = 0; l < num_loci; ++l) {
            const double v = kv[l];
            if (!std::isfinite(v) || v <= 0.0) {
                Rcpp::stop("`read_disp` entries must be positive and finite");
            }
            out[l] = v;
        }
    } else {
        Rcpp::stop("`read_disp` must have length 1 or num_loci");
    }
}

Rcpp::List pack_folded_result(const SingleSampleFoldedResult& res, int coi, double runtime_ms) {
    const int n_draws = static_cast<int>(res.draws_eps.size());
    Rcpp::NumericMatrix p_draws(n_draws, coi);
    for (int s = 0; s < n_draws; ++s) {
        for (int k = 0; k < coi; ++k) {
            p_draws(s, k) = res.draws_p[static_cast<size_t>(s) * coi + k];
        }
    }
    return Rcpp::List::create(
        Rcpp::Named("log_z") = res.log_z,
        Rcpp::Named("log_z_se") = res.log_z_se,
        Rcpp::Named("log_z_raw") = res.log_z_raw,
        Rcpp::Named("log_z_psis") = res.log_z_psis,
        Rcpp::Named("psis_k_hat") = res.psis_k_hat,
        Rcpp::Named("ess") = res.ess,
        Rcpp::Named("hit_rate") = res.hit_rate,
        Rcpp::Named("n_modes_found") = res.n_modes_found,
        Rcpp::Named("stabilizer_order") = res.stabilizer_order,
        Rcpp::Named("total_is_draws") = res.total_is_draws,
        Rcpp::Named("map_p") = Rcpp::NumericVector(res.map_p.begin(), res.map_p.end()),
        Rcpp::Named("map_eps") = res.map_eps,
        Rcpp::Named("map_read_disp") = std::isfinite(res.map_log_read_disp) ? std::exp(res.map_log_read_disp) : NA_REAL,
        Rcpp::Named("map_template_scale") = std::isfinite(res.map_template_scale) ? res.map_template_scale : NA_REAL,
        Rcpp::Named("map_urn_r") = std::isfinite(res.map_urn_r) ? res.map_urn_r : NA_REAL,
        Rcpp::Named("p_draws") = p_draws,
        Rcpp::Named("eps_draws") = Rcpp::NumericVector(res.draws_eps.begin(), res.draws_eps.end()),
        Rcpp::Named("read_disp_draws") = Rcpp::NumericVector(res.draws_read_disp.begin(), res.draws_read_disp.end()),
        Rcpp::Named("template_scale_draws") = Rcpp::NumericVector(res.draws_template_scale.begin(), res.draws_template_scale.end()),
        Rcpp::Named("urn_r_draws") = Rcpp::NumericVector(res.draws_urn_r.begin(), res.draws_urn_r.end()),
        Rcpp::Named("runtime_ms") = runtime_ms
    );
}

SingleSamplePriorSpec build_prior_spec(
    const std::string& proportion_prior,
    double proportion_prior_param,
    double eps_fixed,
    double eps_logit_mean,
    double eps_logit_sd,
    double eps_max,
    bool read_disp_free,
    double log_disp_loc,
    double log_disp_scale,
    double log_disp_df,
    double template_scale_fixed,
    double log_template_loc,
    double log_template_scale,
    double urn_r_fixed,
    double urn_r_prior_alpha,
    double urn_r_prior_beta
) {
    SingleSamplePriorSpec prior{};
    prior.p_prior_kind = (proportion_prior == "dirichlet")
        ? ProportionPriorKind::Dirichlet
        : ProportionPriorKind::LogisticNormal;
    prior.p_prior_param = proportion_prior_param;
    prior.eps_fixed = eps_fixed;
    prior.eps_logit_mean = eps_logit_mean;
    prior.eps_logit_sd = eps_logit_sd;
    prior.eps_max = eps_max;
    prior.read_disp_free = read_disp_free;
    prior.log_disp_loc = log_disp_loc;
    prior.log_disp_scale = log_disp_scale;
    prior.log_disp_df = log_disp_df;
    prior.template_scale_fixed = template_scale_fixed;
    prior.log_template_loc = log_template_loc;
    prior.log_template_scale = log_template_scale;
    prior.urn_r_fixed = urn_r_fixed;
    prior.urn_r_prior_alpha = urn_r_prior_alpha;
    prior.urn_r_prior_beta = urn_r_prior_beta;
    return prior;
}

SingleSampleFoldedResult combine_af_draw_results(
    const std::vector<SingleSampleFoldedResult>& sub_res,
    int coi,
    int num_draws_out,
    uint64_t seed
) {
    const int n_af = static_cast<int>(sub_res.size());
    if (n_af == 1) return sub_res[0];

    double max_lz = kNegInf;
    for (const auto& r : sub_res) {
        if (std::isfinite(r.log_z) && r.log_z > max_lz) max_lz = r.log_z;
    }

    SingleSampleFoldedResult out = sub_res[0];
    if (max_lz == kNegInf) {
        out.log_z = kNegInf;
        out.log_z_se = std::numeric_limits<double>::infinity();
        return out;
    }

    std::vector<double> w(n_af, 0.0);
    double sum_w = 0.0;
    for (int s = 0; s < n_af; ++s) {
        if (std::isfinite(sub_res[s].log_z)) {
            w[s] = std::exp(sub_res[s].log_z - max_lz);
            sum_w += w[s];
        }
    }
    out.log_z = max_lz + std::log(sum_w) - std::log(static_cast<double>(n_af));

    double max_lz_raw = kNegInf, max_lz_psis = kNegInf;
    for (const auto& r : sub_res) {
        if (std::isfinite(r.log_z_raw)) max_lz_raw = std::max(max_lz_raw, r.log_z_raw);
        if (std::isfinite(r.log_z_psis)) max_lz_psis = std::max(max_lz_psis, r.log_z_psis);
    }
    double sum_raw = 0.0, sum_psis = 0.0;
    for (const auto& r : sub_res) {
        if (std::isfinite(r.log_z_raw)) sum_raw += std::exp(r.log_z_raw - max_lz_raw);
        if (std::isfinite(r.log_z_psis)) sum_psis += std::exp(r.log_z_psis - max_lz_psis);
    }
    out.log_z_raw = (sum_raw > 0.0) ? (max_lz_raw + std::log(sum_raw) - std::log(static_cast<double>(n_af))) : kNegInf;
    out.log_z_psis = (sum_psis > 0.0) ? (max_lz_psis + std::log(sum_psis) - std::log(static_cast<double>(n_af))) : kNegInf;

    // Law of total variance on Z_bar = (1/S) sum_s Z_s (delta method to log scale):
    //   rel_var_within  = sum_s wn_s^2 * se_s^2
    //   rel_var_between = [1 / (S * (S - 1))] * sum_s (S * wn_s - 1)^2
    double rel_var_within = 0.0;
    double rel_var_between = 0.0;
    double max_k = 0.0;
    double min_ess = std::numeric_limits<double>::infinity();
    double sum_hit = 0.0;
    int max_modes = 1;
    int max_stab = 1;
    int sum_is = 0;
    std::vector<double> cdf(n_af, 0.0);
    double acc = 0.0;
    const double n_af_d = static_cast<double>(n_af);
    for (int s = 0; s < n_af; ++s) {
        const double wn = w[s] / sum_w;
        acc += wn;
        cdf[s] = acc;
        if (wn > 0.0 && std::isfinite(sub_res[s].log_z_se)) {
            rel_var_within += wn * wn * sub_res[s].log_z_se * sub_res[s].log_z_se;
        }
        const double rel_diff = n_af_d * wn - 1.0;
        rel_var_between += rel_diff * rel_diff;
        if (std::isfinite(sub_res[s].psis_k_hat)) max_k = std::max(max_k, sub_res[s].psis_k_hat);
        if (std::isfinite(sub_res[s].ess)) min_ess = std::min(min_ess, sub_res[s].ess);
        sum_hit += wn * sub_res[s].hit_rate;
        max_modes = std::max(max_modes, sub_res[s].n_modes_found);
        max_stab = std::max(max_stab, sub_res[s].stabilizer_order);
        sum_is += sub_res[s].total_is_draws;
    }
    cdf.back() = 1.0;
    rel_var_between /= (n_af_d * (n_af_d - 1.0));

    out.log_z_se = std::sqrt(rel_var_within + rel_var_between);
    out.psis_k_hat = max_k;
    out.ess = std::isfinite(min_ess) ? min_ess : 0.0;
    out.hit_rate = sum_hit;
    out.n_modes_found = max_modes;
    out.stabilizer_order = max_stab;
    out.total_is_draws = sum_is;

    // Resample posterior draws across AF draws proportional to marginal likelihood weights.
    out.draws_p.assign(static_cast<size_t>(num_draws_out) * coi, 0.0);
    out.draws_eps.assign(num_draws_out, 0.0);
    out.draws_read_disp.assign(num_draws_out, NA_REAL);
    out.draws_template_scale.assign(num_draws_out, NA_REAL);
    out.draws_urn_r.assign(num_draws_out, NA_REAL);

    DetRng rng = DetRng::fork(seed, 0xAFD24A5ULL);
    const double u0 = rng.uniform01();
    int ptr = 0;
    for (int d = 0; d < num_draws_out; ++d) {
        const double u = (static_cast<double>(d) + u0) / static_cast<double>(num_draws_out);
        while (ptr + 1 < n_af && cdf[ptr] < u) ++ptr;
        const auto& src = sub_res[ptr];
        const int src_n = static_cast<int>(src.draws_eps.size());
        const int src_row = rng.randint(src_n);
        for (int k = 0; k < coi; ++k) {
            out.draws_p[static_cast<size_t>(d) * coi + k] = src.draws_p[static_cast<size_t>(src_row) * coi + k];
        }
        out.draws_eps[d] = src.draws_eps[src_row];
        out.draws_read_disp[d] = src.draws_read_disp[src_row];
        out.draws_template_scale[d] = src.draws_template_scale[src_row];
        out.draws_urn_r[d] = src.draws_urn_r[src_row];
    }

    return out;
}

}  // namespace

// Evaluate single-sample exact subset DP log-likelihood and analytic gradients.
// [[Rcpp::export]]
Rcpp::List phased_dp_eval_cpp(
    Rcpp::IntegerMatrix counts,
    Rcpp::IntegerVector locus_lengths,
    Rcpp::NumericVector p,
    Rcpp::NumericVector read_disp,
    double eps,
    Rcpp::Nullable<Rcpp::NumericMatrix> allele_freqs = R_NilValue,
    Rcpp::Nullable<Rcpp::LogicalVector> obs_active = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> panel_alleles = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> locus_efficiency = R_NilValue,
    bool dropout_enabled = false,
    double template_scale = 100.0,
    bool relatedness_enabled = false,
    double urn_r = 0.0,
    bool unobs_surv_allowed = true,
    double eps_stab = 1e-12,
    bool want_grad = true
) {
    const int num_loci = counts.nrow();
    const int max_alleles = counts.ncol();
    const int coi = static_cast<int>(p.size());
    validate_coi_bounds(coi, dropout_enabled, "length(p)");
    if (!std::isfinite(eps) || eps < 0.0 || eps >= 1.0) {
        Rcpp::stop("`eps` must be finite in [0, 1)");
    }
    double sum_p = 0.0;
    for (int j = 0; j < coi; ++j) {
        if (!std::isfinite(p[j]) || p[j] <= 0.0) {
            Rcpp::stop("`p` entries must be finite and strictly positive");
        }
        sum_p += p[j];
    }
    // Allow small off-simplex perturbations (e.g. h = 1e-5 in FD gradient tests).
    if (std::abs(sum_p - 1.0) > 1e-4) {
        Rcpp::stop("`p` must sum to 1");
    }
    if (locus_lengths.size() != num_loci) {
        Rcpp::stop("`locus_lengths` must have length nrow(counts)");
    }

    std::vector<int32_t> counts_rm, totals;
    copy_counts_row_major(counts, counts_rm, totals);

    std::vector<int32_t> lengths(num_loci);
    for (int l = 0; l < num_loci; ++l) {
        if (locus_lengths[l] < 1 || locus_lengths[l] > max_alleles) {
            Rcpp::stop("`locus_lengths` entry out of range [1, ncol(counts)]");
        }
        lengths[l] = locus_lengths[l];
    }

    std::vector<double> p_vec(p.begin(), p.end());
    std::vector<double> disp_vec;
    unpack_read_disp_vector(read_disp, num_loci, disp_vec);

    std::vector<double> af_rm;
    const double* af_ptr = nullptr;
    if (allele_freqs.isNotNull()) {
        Rcpp::NumericMatrix af_mat(allele_freqs);
        if (af_mat.nrow() != num_loci || af_mat.ncol() != max_alleles) {
            Rcpp::stop("`allele_freqs` dimensions must match `counts`");
        }
        copy_double_row_major(af_mat, af_rm);
        af_ptr = af_rm.data();
    }

    std::vector<uint8_t> active_vec;
    const uint8_t* active_ptr = nullptr;
    if (obs_active.isNotNull()) {
        Rcpp::LogicalVector av(obs_active);
        if (av.size() != num_loci) Rcpp::stop("`obs_active` must have length nrow(counts)");
        active_vec.resize(num_loci);
        for (int l = 0; l < num_loci; ++l) active_vec[l] = (av[l] == TRUE) ? 1u : 0u;
        active_ptr = active_vec.data();
    }

    std::vector<double> panel_vec;
    const double* panel_ptr = nullptr;
    if (panel_alleles.isNotNull()) {
        Rcpp::NumericVector pv(panel_alleles);
        if (pv.size() != num_loci) Rcpp::stop("`panel_alleles` must have length nrow(counts)");
        panel_vec.assign(pv.begin(), pv.end());
        panel_ptr = panel_vec.data();
    }

    std::vector<double> eff_vec;
    const double* eff_ptr = nullptr;
    if (locus_efficiency.isNotNull()) {
        Rcpp::NumericVector ev(locus_efficiency);
        if (ev.size() != num_loci) Rcpp::stop("`locus_efficiency` must have length nrow(counts)");
        eff_vec.assign(ev.begin(), ev.end());
        eff_ptr = eff_vec.data();
    }

    std::vector<double> gp(coi, 0.0), gdisp(num_loci, 0.0);
    double ge = 0.0, gb = 0.0, gr = 0.0;
    DpScratch sc;

    double ll = 0.0;
    if (relatedness_enabled) {
        if (!std::isfinite(urn_r) || urn_r < 0.0 || urn_r >= 1.0) {
            Rcpp::stop("`urn_r` must be finite and in [0, 1)");
        }
        ll = relatedness_dp_single_sample_val_grad(
            counts_rm.data(), totals.data(), lengths.data(), panel_ptr, active_ptr,
            num_loci, max_alleles, coi, p_vec.data(), disp_vec.data(), eps, eps_stab,
            dropout_enabled, template_scale, eff_ptr, urn_r, 1.0 - urn_r, af_ptr,
            unobs_surv_allowed, kDropoutPruneLambda,
            want_grad ? gp.data() : nullptr,
            want_grad ? gdisp.data() : nullptr,
            want_grad ? &ge : nullptr,
            (want_grad && dropout_enabled) ? &gb : nullptr,
            want_grad ? &gr : nullptr,
            sc
        );
    } else if (dropout_enabled) {
        ll = dropout_dp_single_sample_val_grad(
            counts_rm.data(), totals.data(), lengths.data(), panel_ptr, active_ptr,
            num_loci, max_alleles, coi, p_vec.data(), disp_vec.data(), eps, eps_stab,
            template_scale, eff_ptr, af_ptr, unobs_surv_allowed, kDropoutPruneLambda,
            want_grad ? gp.data() : nullptr,
            want_grad ? gdisp.data() : nullptr,
            want_grad ? &ge : nullptr,
            want_grad ? &gb : nullptr,
            sc
        );
    } else {
        ll = subset_dp_single_sample_val_grad(
            counts_rm.data(), totals.data(), lengths.data(), panel_ptr, active_ptr,
            num_loci, max_alleles, coi, p_vec.data(), disp_vec.data(), eps, eps_stab,
            af_ptr,
            want_grad ? gp.data() : nullptr,
            want_grad ? gdisp.data() : nullptr,
            want_grad ? &ge : nullptr,
            sc
        );
    }

    return Rcpp::List::create(
        Rcpp::Named("log_lik") = ll,
        Rcpp::Named("grad_p") = Rcpp::NumericVector(gp.begin(), gp.end()),
        Rcpp::Named("grad_read_disp") = Rcpp::NumericVector(gdisp.begin(), gdisp.end()),
        Rcpp::Named("grad_eps") = ge,
        Rcpp::Named("grad_template_scale") = gb,
        Rcpp::Named("grad_urn_r") = gr
    );
}

// Single-sample Folded-IS inference at a fixed COI.
// [[Rcpp::export]]
Rcpp::List phased_folded_is_sample_cpp(
    Rcpp::IntegerMatrix counts,
    Rcpp::IntegerVector locus_lengths,
    int coi,
    Rcpp::Nullable<Rcpp::NumericMatrix> allele_freqs = R_NilValue,
    Rcpp::Nullable<Rcpp::LogicalVector> obs_active = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> read_disp = R_NilValue,
    bool dropout_enabled = false,
    bool relatedness_enabled = false,
    std::string proportion_prior = "logistic_normal",
    double proportion_prior_param = 1.25,
    double eps_fixed = -1.0,
    double eps_logit_mean = -1.8718021769015913,
    double eps_logit_sd = 0.8118050189166082,
    double eps_max = 0.05,
    double log_disp_loc = 4.6,
    double log_disp_scale = 1.5,
    double log_disp_df = 4.0,
    double template_scale_fixed = -1.0,
    double log_template_loc = 4.5,
    double log_template_scale = 2.0,
    double urn_r_fixed = -1.0,
    double urn_r_prior_alpha = 1.0,
    double urn_r_prior_beta = 3.0,
    int is_samples = 2048,
    int is_max_samples = 4096,
    double psis_k_threshold = 0.70,
    int num_draws = 500,
    int num_threads = 1,
    int seed = 1
) {
    Rcpp::checkUserInterrupt();

    const int num_loci = counts.nrow();
    const int max_alleles = counts.ncol();
    validate_coi_bounds(coi, dropout_enabled, "coi");
    if (locus_lengths.size() != num_loci) {
        Rcpp::stop("`locus_lengths` must have length nrow(counts)");
    }

    std::vector<int32_t> counts_rm, totals;
    copy_counts_row_major(counts, counts_rm, totals);
    std::vector<int32_t> lengths(num_loci);
    for (int l = 0; l < num_loci; ++l) {
        if (locus_lengths[l] < 1 || locus_lengths[l] > max_alleles) {
            Rcpp::stop("`locus_lengths` entry out of range [1, ncol(counts)]");
        }
        lengths[l] = locus_lengths[l];
    }

    std::vector<double> af_rm;
    const double* af_ptr = nullptr;
    if (allele_freqs.isNotNull()) {
        Rcpp::NumericMatrix af_mat(allele_freqs);
        if (af_mat.nrow() != num_loci || af_mat.ncol() != max_alleles) {
            Rcpp::stop("`allele_freqs` dimensions must match `counts`");
        }
        copy_double_row_major(af_mat, af_rm);
        af_ptr = af_rm.data();
    }

    std::vector<uint8_t> active_vec;
    const uint8_t* active_ptr = nullptr;
    if (obs_active.isNotNull()) {
        Rcpp::LogicalVector av(obs_active);
        if (av.size() != num_loci) Rcpp::stop("`obs_active` must have length nrow(counts)");
        active_vec.resize(num_loci);
        for (int l = 0; l < num_loci; ++l) active_vec[l] = (av[l] == TRUE) ? 1u : 0u;
        active_ptr = active_vec.data();
    }

    std::vector<double> disp_vec;
    const bool disp_free = read_disp.isNull();
    if (!disp_free) {
        Rcpp::NumericVector kv(read_disp);
        unpack_read_disp_vector(kv, num_loci, disp_vec);
    }

    SingleSampleObsView obs{};
    obs.counts = counts_rm.data();
    obs.totals = totals.data();
    obs.locus_lengths = lengths.data();
    obs.obs_active = active_ptr;
    obs.num_loci = num_loci;
    obs.max_alleles = max_alleles;
    obs.read_disp = disp_free ? nullptr : disp_vec.data();
    obs.allele_freqs = af_ptr;
    obs.dropout_enabled = dropout_enabled;
    obs.relatedness_enabled = relatedness_enabled;

    const SingleSamplePriorSpec prior = build_prior_spec(
        proportion_prior, proportion_prior_param,
        eps_fixed, eps_logit_mean, eps_logit_sd, eps_max,
        disp_free, log_disp_loc, log_disp_scale, log_disp_df,
        template_scale_fixed, log_template_loc, log_template_scale,
        urn_r_fixed, urn_r_prior_alpha, urn_r_prior_beta
    );

    SingleSampleFoldedConfig cfg{};
    cfg.is_samples = is_samples;
    cfg.is_max_samples = is_max_samples;
    cfg.psis_k_threshold = psis_k_threshold;
    cfg.num_samples = num_draws;
    cfg.seed = static_cast<uint64_t>(seed);

    const auto t0 = std::chrono::steady_clock::now();
    SingleSampleFoldedResult res;
    if (num_threads > 1) {
        ScopedThreadPool pool(num_threads);
        res = single_sample_folded_is(obs, coi, prior, cfg, &pool);
    } else {
        res = single_sample_folded_is(obs, coi, prior, cfg, nullptr);
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    return pack_folded_result(res, coi, ms);
}

// Batch cohort Folded-IS across all samples and m = 1..max_coi (with optional AF draw averaging).
// Processes samples in main-thread batches so Rcpp::checkUserInterrupt() runs
// safely on the main thread between batches while keeping worker threads busy.
// [[Rcpp::export]]
Rcpp::List phased_folded_is_cohort_cpp(
    Rcpp::List counts_list,
    Rcpp::List active_list,
    Rcpp::IntegerVector locus_lengths,
    Rcpp::List af_draws_list,
    int max_coi,
    Rcpp::Nullable<Rcpp::NumericVector> read_disp = R_NilValue,
    bool dropout_enabled = false,
    bool relatedness_enabled = false,
    std::string proportion_prior = "logistic_normal",
    double proportion_prior_param = 1.25,
    double eps_fixed = -1.0,
    double eps_logit_mean = -1.8718021769015913,
    double eps_logit_sd = 0.8118050189166082,
    double eps_max = 0.05,
    double log_disp_loc = 4.6,
    double log_disp_scale = 1.5,
    double log_disp_df = 4.0,
    double template_scale_fixed = -1.0,
    double log_template_loc = 4.5,
    double log_template_scale = 2.0,
    double urn_r_fixed = -1.0,
    double urn_r_prior_alpha = 1.0,
    double urn_r_prior_beta = 3.0,
    int is_samples = 2048,
    int is_max_samples = 4096,
    double psis_k_threshold = 0.70,
    int num_draws = 500,
    int num_threads = 1,
    int seed = 1,
    Rcpp::Nullable<Rcpp::NumericVector> log_template_loc_vec = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> log_template_scale_vec = R_NilValue
) {
    const int n_samples = static_cast<int>(counts_list.size());
    const int num_loci = static_cast<int>(locus_lengths.size());
    validate_coi_bounds(max_coi, dropout_enabled, "max_coi");
    if (active_list.size() != n_samples || af_draws_list.size() != n_samples) {
        Rcpp::stop("`counts_list`, `active_list`, and `af_draws_list` must have equal lengths");
    }

    std::vector<int32_t> lengths(num_loci);
    for (int l = 0; l < num_loci; ++l) lengths[l] = locus_lengths[l];

    std::vector<double> disp_vec;
    const bool disp_free = read_disp.isNull();
    if (!disp_free) {
        Rcpp::NumericVector kv(read_disp);
        unpack_read_disp_vector(kv, num_loci, disp_vec);
    }

    // Unpack R inputs into plain C++ containers on the main thread before spawning workers.
    struct SampleInput {
        int max_alleles = 0;
        std::vector<int32_t> counts_rm;
        std::vector<int32_t> totals;
        std::vector<uint8_t> active;
        std::vector<std::vector<double>> af_draws;
    };
    std::vector<SampleInput> inputs(n_samples);
    for (int i = 0; i < n_samples; ++i) {
        Rcpp::IntegerMatrix cm = counts_list[i];
        Rcpp::LogicalVector av = active_list[i];
        if (cm.nrow() != num_loci || av.size() != num_loci) {
            Rcpp::stop("Per-sample count matrix and active vector must match `locus_lengths`");
        }
        inputs[i].max_alleles = cm.ncol();
        for (int l = 0; l < num_loci; ++l) {
            if (lengths[l] < 1 || lengths[l] > inputs[i].max_alleles) {
                Rcpp::stop("`locus_lengths` entry out of range [1, ncol(counts)]");
            }
        }
        copy_counts_row_major(cm, inputs[i].counts_rm, inputs[i].totals);
        inputs[i].active.resize(num_loci);
        for (int l = 0; l < num_loci; ++l) inputs[i].active[l] = (av[l] == TRUE) ? 1u : 0u;

        Rcpp::List af_i = af_draws_list[i];
        const int n_af = static_cast<int>(af_i.size());
        if (n_af < 1) Rcpp::stop("Each sample must have at least one allele-frequency matrix");
        inputs[i].af_draws.resize(n_af);
        for (int s = 0; s < n_af; ++s) {
            Rcpp::NumericMatrix af_mat = af_i[s];
            if (af_mat.nrow() != num_loci || af_mat.ncol() != cm.ncol()) {
                Rcpp::stop("Per-sample allele-frequency matrix dimensions must match counts");
            }
            copy_double_row_major(af_mat, inputs[i].af_draws[s]);
        }
    }

    const SingleSamplePriorSpec prior = build_prior_spec(
        proportion_prior, proportion_prior_param,
        eps_fixed, eps_logit_mean, eps_logit_sd, eps_max,
        disp_free, log_disp_loc, log_disp_scale, log_disp_df,
        template_scale_fixed, log_template_loc, log_template_scale,
        urn_r_fixed, urn_r_prior_alpha, urn_r_prior_beta
    );

    std::vector<double> per_sample_tloc;
    std::vector<double> per_sample_tscale;
    if (log_template_loc_vec.isNotNull()) {
        Rcpp::NumericVector v(log_template_loc_vec);
        if (v.size() != n_samples) {
            Rcpp::stop("`log_template_loc_vec` must match `counts_list` length");
        }
        per_sample_tloc.assign(v.begin(), v.end());
    }
    if (log_template_scale_vec.isNotNull()) {
        Rcpp::NumericVector v(log_template_scale_vec);
        if (v.size() != n_samples) {
            Rcpp::stop("`log_template_scale_vec` must match `counts_list` length");
        }
        per_sample_tscale.assign(v.begin(), v.end());
    }

    const uint64_t base_seed = static_cast<uint64_t>(seed);
    const int n_jobs = n_samples * max_coi;
    std::vector<SingleSampleFoldedResult> job_results(n_jobs);
    std::vector<double> job_ms(n_jobs, 0.0);

    auto run_job = [&](int job_idx, ScopedThreadPool* inner_pool) {
        const int i = job_idx / max_coi;
        const int coi = (job_idx % max_coi) + 1;
        const auto& inp = inputs[i];
        const int n_af = static_cast<int>(inp.af_draws.size());
        SingleSamplePriorSpec prior_i = prior;
        if (!per_sample_tloc.empty() && std::isfinite(per_sample_tloc[i])) {
            prior_i.log_template_loc = per_sample_tloc[i];
        }
        if (!per_sample_tscale.empty() && std::isfinite(per_sample_tscale[i]) &&
            per_sample_tscale[i] > 0.0) {
            prior_i.log_template_scale = per_sample_tscale[i];
        }

        const auto t0 = std::chrono::steady_clock::now();
        std::vector<SingleSampleFoldedResult> sub_res(n_af);
        for (int s = 0; s < n_af; ++s) {
            SingleSampleObsView obs{};
            obs.counts = inp.counts_rm.data();
            obs.totals = inp.totals.data();
            obs.locus_lengths = lengths.data();
            obs.obs_active = inp.active.data();
            obs.num_loci = num_loci;
            obs.max_alleles = inp.max_alleles;
            obs.read_disp = disp_free ? nullptr : disp_vec.data();
            obs.allele_freqs = inp.af_draws[s].empty() ? nullptr : inp.af_draws[s].data();
            obs.dropout_enabled = dropout_enabled;
            obs.relatedness_enabled = relatedness_enabled;

            SingleSampleFoldedConfig cfg{};
            cfg.is_samples = is_samples;
            cfg.is_max_samples = is_max_samples;
            cfg.psis_k_threshold = psis_k_threshold;
            cfg.num_samples = num_draws;
            const uint64_t job_seed = DetRng::mix(
                base_seed
                ^ (static_cast<uint64_t>(i + 1) * 0x9e3779b97f4a7c15ULL)
                ^ (static_cast<uint64_t>(coi) * 0xbf58476d1ce4e5b9ULL)
                ^ (static_cast<uint64_t>(s + 1) * 0x94d049bb133111ebULL)
            );
            cfg.seed = job_seed;
            sub_res[s] = single_sample_folded_is(obs, coi, prior_i, cfg, inner_pool);
        }
        const uint64_t combine_seed = DetRng::mix(
            base_seed ^ (static_cast<uint64_t>(i + 1) * 0x517cc1b727220a95ULL) ^ static_cast<uint64_t>(coi)
        );
        job_results[job_idx] = combine_af_draw_results(sub_res, coi, num_draws, combine_seed);
        const auto t1 = std::chrono::steady_clock::now();
        job_ms[job_idx] = std::chrono::duration<double, std::milli>(t1 - t0).count();
    };

    // Process samples in batches of max(1, num_threads) so Rcpp::checkUserInterrupt()
    // runs on the main thread between batches without touching R API from workers.
    const int eff_threads = std::max(1, num_threads);
    const int sample_batch_size = std::max(1, eff_threads);
    if (eff_threads > 1) {
        ScopedThreadPool pool(eff_threads);
        for (int s0 = 0; s0 < n_samples; s0 += sample_batch_size) {
            Rcpp::checkUserInterrupt();
            const int s1 = std::min(n_samples, s0 + sample_batch_size);
            const int j0 = s0 * max_coi;
            const int j_count = (s1 - s0) * max_coi;
            if (j_count == 1) {
                run_job(j0, &pool);
            } else {
                pool.parallel_for(j_count, [&](int local_j) {
                    run_job(j0 + local_j, nullptr);
                });
            }
        }
    } else {
        for (int s0 = 0; s0 < n_samples; ++s0) {
            Rcpp::checkUserInterrupt();
            for (int m = 0; m < max_coi; ++m) {
                run_job(s0 * max_coi + m, nullptr);
            }
        }
    }

    Rcpp::List out_samples(n_samples);
    for (int i = 0; i < n_samples; ++i) {
        Rcpp::List per_coi(max_coi);
        for (int m = 0; m < max_coi; ++m) {
            const int job_idx = i * max_coi + m;
            per_coi[m] = pack_folded_result(job_results[job_idx], m + 1, job_ms[job_idx]);
        }
        out_samples[i] = per_coi;
    }
    return out_samples;
}

// Internal probe: evaluate exact unclamped Folded-IS target log-prior and
// log-likelihood at an unconstrained parameter vector x (for tail/properness tests).
// [[Rcpp::export]]
Rcpp::List phased_target_eval_cpp(
    Rcpp::IntegerMatrix counts,
    Rcpp::IntegerVector locus_lengths,
    int coi,
    Rcpp::NumericVector x,
    Rcpp::Nullable<Rcpp::NumericMatrix> allele_freqs = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> read_disp = R_NilValue,
    bool dropout_enabled = false,
    bool relatedness_enabled = false,
    std::string proportion_prior = "logistic_normal",
    double proportion_prior_param = 1.25,
    double eps_fixed = -1.0,
    double eps_logit_mean = -1.8718021769015913,
    double eps_logit_sd = 0.8118050189166082,
    double eps_max = 0.05,
    double log_disp_loc = 4.6,
    double log_disp_scale = 1.5,
    double log_disp_df = 4.0,
    double template_scale_fixed = -1.0,
    double log_template_loc = 4.5,
    double log_template_scale = 2.0,
    double urn_r_fixed = -1.0,
    double urn_r_prior_alpha = 1.0,
    double urn_r_prior_beta = 3.0
) {
    const int num_loci = counts.nrow();
    const int max_alleles = counts.ncol();
    validate_coi_bounds(coi, dropout_enabled, "coi");
    if (locus_lengths.size() != num_loci) {
        Rcpp::stop("`locus_lengths` must have length nrow(counts)");
    }

    std::vector<int32_t> counts_rm, totals;
    copy_counts_row_major(counts, counts_rm, totals);
    std::vector<int32_t> lengths(num_loci);
    for (int l = 0; l < num_loci; ++l) {
        if (locus_lengths[l] < 1 || locus_lengths[l] > max_alleles) {
            Rcpp::stop("`locus_lengths` entry out of range [1, ncol(counts)]");
        }
        lengths[l] = locus_lengths[l];
    }

    std::vector<double> af_rm;
    const double* af_ptr = nullptr;
    if (allele_freqs.isNotNull()) {
        Rcpp::NumericMatrix af_mat(allele_freqs);
        if (af_mat.nrow() != num_loci || af_mat.ncol() != max_alleles) {
            Rcpp::stop("`allele_freqs` dimensions must match `counts`");
        }
        copy_double_row_major(af_mat, af_rm);
        af_ptr = af_rm.data();
    }
    std::vector<double> disp_vec;
    const bool disp_free = read_disp.isNull();
    if (!disp_free) {
        Rcpp::NumericVector kv(read_disp);
        unpack_read_disp_vector(kv, num_loci, disp_vec);
    }

    SingleSampleObsView obs{};
    obs.counts = counts_rm.data();
    obs.totals = totals.data();
    obs.locus_lengths = lengths.data();
    obs.num_loci = num_loci;
    obs.max_alleles = max_alleles;
    obs.read_disp = disp_free ? nullptr : disp_vec.data();
    obs.allele_freqs = af_ptr;
    obs.dropout_enabled = dropout_enabled;
    obs.relatedness_enabled = relatedness_enabled;

    const SingleSamplePriorSpec prior = build_prior_spec(
        proportion_prior, proportion_prior_param,
        eps_fixed, eps_logit_mean, eps_logit_sd, eps_max,
        disp_free, log_disp_loc, log_disp_scale, log_disp_df,
        template_scale_fixed, log_template_loc, log_template_scale,
        urn_r_fixed, urn_r_prior_alpha, urn_r_prior_beta
    );

    SingleSampleLayout lay;
    lay.init(coi, obs, prior);
    if (static_cast<int>(x.size()) != lay.dim) {
        Rcpp::stop("`x` must have length %d (got %d)", lay.dim, static_cast<int>(x.size()));
    }

    std::vector<double> x_vec(x.begin(), x.end());
    std::vector<double> grad_u(lay.dim, 0.0);
    DpScratch sc;
    double lp = 0.0, ll = 0.0;
    eval_single_sample_log_prior_and_lik(
        obs, lay, prior, lay.dim > 0 ? x_vec.data() : nullptr, sc,
        lp, ll, lay.dim > 0 ? grad_u.data() : nullptr
    );
    return Rcpp::List::create(
        Rcpp::Named("dim") = lay.dim,
        Rcpp::Named("log_prior") = lp,
        Rcpp::Named("log_lik") = ll,
        Rcpp::Named("log_post") = lp + ll,
        Rcpp::Named("grad_u") = Rcpp::NumericVector(grad_u.begin(), grad_u.end())
    );
}

// Internal probe: expose Vehtari (2024) GPD PSIS summary for unit tests.
// [[Rcpp::export]]
Rcpp::List phased_psis_cpp(Rcpp::NumericVector log_weights, int s_total = -1) {
    std::vector<double> lw;
    lw.reserve(log_weights.size());
    for (int i = 0; i < log_weights.size(); ++i) {
        const double v = log_weights[i];
        if (std::isfinite(v)) lw.push_back(v);
    }
    const int tot = (s_total > 0) ? s_total : static_cast<int>(log_weights.size());
    const PsisSummary ps = compute_psis_summary(lw, tot);
    return Rcpp::List::create(
        Rcpp::Named("k_hat") = ps.k_hat,
        Rcpp::Named("log_z_raw") = ps.log_z_raw,
        Rcpp::Named("log_z_psis") = ps.log_z_psis,
        Rcpp::Named("ess") = ps.ess
    );
}

// Internal probe: stress-test ScopedThreadPool across varying batch sizes and worker exceptions.
// [[Rcpp::export]]
Rcpp::List phased_pool_stress_probe_cpp(
    Rcpp::IntegerVector batch_sizes,
    int num_threads = 4,
    int throw_at_batch = -1,
    int throw_at_item = -1
) {
    ScopedThreadPool pool(num_threads);
    const int n_batches = static_cast<int>(batch_sizes.size());
    Rcpp::NumericVector checksums(n_batches);
    for (int b = 0; b < n_batches; ++b) {
        const int n = batch_sizes[b];
        std::vector<double> vals(std::max(0, n), 0.0);
        pool.parallel_for(n, [&](int idx) {
            if (b == throw_at_batch && idx == throw_at_item) {
                throw std::runtime_error("intentional_worker_exception");
            }
            vals[idx] = static_cast<double>(idx + 1) * static_cast<double>(b + 1);
        });
        double acc = 0.0;
        for (double v : vals) acc += v;
        checksums[b] = acc;
    }
    return Rcpp::List::create(
        Rcpp::Named("num_threads") = pool.num_threads(),
        Rcpp::Named("checksums") = checksums
    );
}
