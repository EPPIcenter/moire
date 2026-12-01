#include "phased_folded_is.h"
#include "phased_subset_dp.h"

#include <Rcpp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace {

using namespace moire::phased;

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
        Rcpp::Named("map_kappa") = std::isfinite(res.map_log_kappa) ? std::exp(res.map_log_kappa) : NA_REAL,
        Rcpp::Named("map_biomass") = std::isfinite(res.map_biomass) ? res.map_biomass : NA_REAL,
        Rcpp::Named("map_r_ibd") = std::isfinite(res.map_r_ibd) ? res.map_r_ibd : NA_REAL,
        Rcpp::Named("p_draws") = p_draws,
        Rcpp::Named("eps_draws") = Rcpp::NumericVector(res.draws_eps.begin(), res.draws_eps.end()),
        Rcpp::Named("kappa_draws") = Rcpp::NumericVector(res.draws_kappa.begin(), res.draws_kappa.end()),
        Rcpp::Named("biomass_draws") = Rcpp::NumericVector(res.draws_biomass.begin(), res.draws_biomass.end()),
        Rcpp::Named("r_ibd_draws") = Rcpp::NumericVector(res.draws_r_ibd.begin(), res.draws_r_ibd.end()),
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
    bool kappa_scalar_free,
    double mu_kappa_loc,
    double mu_kappa_scale,
    double mu_kappa_df,
    double biomass_fixed,
    double log_biomass_loc,
    double log_biomass_scale,
    double r_fixed,
    double r_prior_alpha,
    double r_prior_beta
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
    prior.kappa_scalar_free = kappa_scalar_free;
    prior.mu_kappa_loc = mu_kappa_loc;
    prior.mu_kappa_scale = mu_kappa_scale;
    prior.mu_kappa_df = mu_kappa_df;
    prior.biomass_fixed = biomass_fixed;
    prior.log_biomass_loc = log_biomass_loc;
    prior.log_biomass_scale = log_biomass_scale;
    prior.r_fixed = r_fixed;
    prior.r_prior_alpha = r_prior_alpha;
    prior.r_prior_beta = r_prior_beta;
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

    double se_var = 0.0;
    double max_k = 0.0;
    double min_ess = std::numeric_limits<double>::infinity();
    double sum_hit = 0.0;
    int max_modes = 1;
    int max_stab = 1;
    int sum_is = 0;
    std::vector<double> cdf(n_af, 0.0);
    double acc = 0.0;
    for (int s = 0; s < n_af; ++s) {
        const double wn = w[s] / sum_w;
        acc += wn;
        cdf[s] = acc;
        se_var += wn * wn * sub_res[s].log_z_se * sub_res[s].log_z_se;
        if (std::isfinite(sub_res[s].psis_k_hat)) max_k = std::max(max_k, sub_res[s].psis_k_hat);
        if (std::isfinite(sub_res[s].ess)) min_ess = std::min(min_ess, sub_res[s].ess);
        sum_hit += wn * sub_res[s].hit_rate;
        max_modes = std::max(max_modes, sub_res[s].n_modes_found);
        max_stab = std::max(max_stab, sub_res[s].stabilizer_order);
        sum_is += sub_res[s].total_is_draws;
    }
    cdf.back() = 1.0;

    out.log_z_se = std::sqrt(se_var);
    out.psis_k_hat = max_k;
    out.ess = std::isfinite(min_ess) ? min_ess : 0.0;
    out.hit_rate = sum_hit;
    out.n_modes_found = max_modes;
    out.stabilizer_order = max_stab;
    out.total_is_draws = sum_is;

    // Resample posterior draws across AF draws proportional to marginal likelihood weights.
    out.draws_p.assign(static_cast<size_t>(num_draws_out) * coi, 0.0);
    out.draws_eps.assign(num_draws_out, 0.0);
    out.draws_kappa.assign(num_draws_out, NA_REAL);
    out.draws_biomass.assign(num_draws_out, NA_REAL);
    out.draws_r_ibd.assign(num_draws_out, NA_REAL);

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
        out.draws_kappa[d] = src.draws_kappa[src_row];
        out.draws_biomass[d] = src.draws_biomass[src_row];
        out.draws_r_ibd[d] = src.draws_r_ibd[src_row];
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
    Rcpp::NumericVector kappa,
    double eps,
    Rcpp::Nullable<Rcpp::NumericMatrix> allele_freqs = R_NilValue,
    Rcpp::Nullable<Rcpp::LogicalVector> obs_active = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> panel_alleles = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> locus_eta = R_NilValue,
    bool dropout_enabled = false,
    double biomass = 100.0,
    bool relatedness_enabled = false,
    double r_ibd = 0.0,
    bool unobs_surv_allowed = true,
    double eps_stab = 1e-12,
    bool want_grad = true
) {
    const int num_loci = counts.nrow();
    const int max_alleles = counts.ncol();
    const int coi = static_cast<int>(p.size());
    if (coi < 1 || coi > kMaxPhasedCoi) {
        Rcpp::stop("COI must be between 1 and %d", kMaxPhasedCoi);
    }

    std::vector<int32_t> counts_rm, totals;
    copy_counts_row_major(counts, counts_rm, totals);

    std::vector<int32_t> lengths(num_loci);
    for (int l = 0; l < num_loci; ++l) lengths[l] = locus_lengths[l];

    std::vector<double> p_vec(p.begin(), p.end());
    std::vector<double> kap_vec(num_loci);
    if (kappa.size() == 1) {
        std::fill(kap_vec.begin(), kap_vec.end(), kappa[0]);
    } else if (kappa.size() == num_loci) {
        for (int l = 0; l < num_loci; ++l) kap_vec[l] = kappa[l];
    } else {
        Rcpp::stop("`kappa` must have length 1 or num_loci");
    }

    std::vector<double> af_rm;
    const double* af_ptr = nullptr;
    if (allele_freqs.isNotNull()) {
        Rcpp::NumericMatrix af_mat(allele_freqs);
        copy_double_row_major(af_mat, af_rm);
        af_ptr = af_rm.data();
    }

    std::vector<uint8_t> active_vec;
    const uint8_t* active_ptr = nullptr;
    if (obs_active.isNotNull()) {
        Rcpp::LogicalVector av(obs_active);
        active_vec.resize(num_loci);
        for (int l = 0; l < num_loci; ++l) active_vec[l] = (av[l] == TRUE) ? 1u : 0u;
        active_ptr = active_vec.data();
    }

    std::vector<double> panel_vec;
    const double* panel_ptr = nullptr;
    if (panel_alleles.isNotNull()) {
        Rcpp::NumericVector pv(panel_alleles);
        panel_vec.assign(pv.begin(), pv.end());
        panel_ptr = panel_vec.data();
    }

    std::vector<double> eta_vec;
    const double* eta_ptr = nullptr;
    if (locus_eta.isNotNull()) {
        Rcpp::NumericVector ev(locus_eta);
        eta_vec.assign(ev.begin(), ev.end());
        eta_ptr = eta_vec.data();
    }

    std::vector<double> gp(coi, 0.0), gkap(num_loci, 0.0);
    double ge = 0.0, gb = 0.0, gr = 0.0;

    double ll = 0.0;
    if (relatedness_enabled) {
        ll = relatedness_dp_single_sample_val_grad(
            counts_rm.data(), totals.data(), lengths.data(), panel_ptr, active_ptr,
            num_loci, max_alleles, coi, p_vec.data(), kap_vec.data(), eps, eps_stab,
            dropout_enabled, biomass, eta_ptr, r_ibd, af_ptr, unobs_surv_allowed, kDropoutPruneLambda,
            want_grad ? gp.data() : nullptr,
            want_grad ? gkap.data() : nullptr,
            want_grad ? &ge : nullptr,
            (want_grad && dropout_enabled) ? &gb : nullptr,
            want_grad ? &gr : nullptr
        );
    } else if (dropout_enabled) {
        ll = dropout_dp_single_sample_val_grad(
            counts_rm.data(), totals.data(), lengths.data(), panel_ptr, active_ptr,
            num_loci, max_alleles, coi, p_vec.data(), kap_vec.data(), eps, eps_stab,
            biomass, eta_ptr, af_ptr, unobs_surv_allowed, kDropoutPruneLambda,
            want_grad ? gp.data() : nullptr,
            want_grad ? gkap.data() : nullptr,
            want_grad ? &ge : nullptr,
            want_grad ? &gb : nullptr
        );
    } else {
        ll = subset_dp_single_sample_val_grad(
            counts_rm.data(), totals.data(), lengths.data(), panel_ptr, active_ptr,
            num_loci, max_alleles, coi, p_vec.data(), kap_vec.data(), eps, eps_stab,
            af_ptr,
            want_grad ? gp.data() : nullptr,
            want_grad ? gkap.data() : nullptr,
            want_grad ? &ge : nullptr
        );
    }

    return Rcpp::List::create(
        Rcpp::Named("log_lik") = ll,
        Rcpp::Named("grad_p") = Rcpp::NumericVector(gp.begin(), gp.end()),
        Rcpp::Named("grad_kappa") = Rcpp::NumericVector(gkap.begin(), gkap.end()),
        Rcpp::Named("grad_eps") = ge,
        Rcpp::Named("grad_biomass") = gb,
        Rcpp::Named("grad_r") = gr
    );
}

// Microsecond latency benchmark for in-MCMC feasibility probing (Stage 6B).
// [[Rcpp::export]]
Rcpp::List phased_dp_bench_cpp(
    Rcpp::IntegerMatrix counts,
    Rcpp::IntegerVector locus_lengths,
    Rcpp::NumericVector p,
    Rcpp::NumericVector kappa,
    double eps,
    Rcpp::Nullable<Rcpp::NumericMatrix> allele_freqs = R_NilValue,
    bool dropout_enabled = false,
    double biomass = 100.0,
    bool relatedness_enabled = false,
    double r_ibd = 0.0,
    bool want_grad = false,
    int n_reps = 200
) {
    const int num_loci = counts.nrow();
    const int max_alleles = counts.ncol();
    const int coi = static_cast<int>(p.size());

    std::vector<int32_t> counts_rm, totals;
    copy_counts_row_major(counts, counts_rm, totals);
    std::vector<int32_t> lengths(num_loci);
    for (int l = 0; l < num_loci; ++l) lengths[l] = locus_lengths[l];
    std::vector<double> p_vec(p.begin(), p.end());
    std::vector<double> kap_vec(num_loci, kappa.size() == 1 ? kappa[0] : 100.0);
    if (kappa.size() == num_loci) {
        for (int l = 0; l < num_loci; ++l) kap_vec[l] = kappa[l];
    }
    std::vector<double> af_rm;
    const double* af_ptr = nullptr;
    if (allele_freqs.isNotNull()) {
        Rcpp::NumericMatrix af_mat(allele_freqs);
        copy_double_row_major(af_mat, af_rm);
        af_ptr = af_rm.data();
    }

    std::vector<double> gp(coi, 0.0), gkap(num_loci, 0.0);
    double ge = 0.0, gb = 0.0, gr = 0.0;
    double acc = 0.0;

    auto eval_once = [&]() -> double {
        if (relatedness_enabled) {
            return relatedness_dp_single_sample_val_grad(
                counts_rm.data(), totals.data(), lengths.data(), nullptr, nullptr,
                num_loci, max_alleles, coi, p_vec.data(), kap_vec.data(), eps, 1e-12,
                dropout_enabled, biomass, nullptr, r_ibd, af_ptr, true, kDropoutPruneLambda,
                want_grad ? gp.data() : nullptr,
                want_grad ? gkap.data() : nullptr,
                want_grad ? &ge : nullptr,
                (want_grad && dropout_enabled) ? &gb : nullptr,
                want_grad ? &gr : nullptr
            );
        }
        if (dropout_enabled) {
            return dropout_dp_single_sample_val_grad(
                counts_rm.data(), totals.data(), lengths.data(), nullptr, nullptr,
                num_loci, max_alleles, coi, p_vec.data(), kap_vec.data(), eps, 1e-12,
                biomass, nullptr, af_ptr, true, kDropoutPruneLambda,
                want_grad ? gp.data() : nullptr,
                want_grad ? gkap.data() : nullptr,
                want_grad ? &ge : nullptr,
                want_grad ? &gb : nullptr
            );
        }
        return subset_dp_single_sample_val_grad(
            counts_rm.data(), totals.data(), lengths.data(), nullptr, nullptr,
            num_loci, max_alleles, coi, p_vec.data(), kap_vec.data(), eps, 1e-12,
            af_ptr,
            want_grad ? gp.data() : nullptr,
            want_grad ? gkap.data() : nullptr,
            want_grad ? &ge : nullptr
        );
    };

    // Warmup
    acc += eval_once();

    const int reps = std::max(1, n_reps);
    const auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; ++r) {
        acc += eval_once();
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double total_us = std::chrono::duration<double, std::micro>(t1 - t0).count();
    return Rcpp::List::create(
        Rcpp::Named("us_per_eval") = total_us / static_cast<double>(reps),
        Rcpp::Named("total_ms") = total_us / 1000.0,
        Rcpp::Named("last_ll") = acc / static_cast<double>(reps + 1)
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
    Rcpp::Nullable<Rcpp::NumericVector> kappa = R_NilValue,
    bool dropout_enabled = false,
    bool relatedness_enabled = false,
    std::string proportion_prior = "logistic_normal",
    double proportion_prior_param = 1.25,
    double eps_fixed = -1.0,
    double eps_logit_mean = -1.8718021769015913,
    double eps_logit_sd = 0.8118050189166082,
    double eps_max = 0.05,
    double mu_kappa_loc = 4.6,
    double mu_kappa_scale = 1.5,
    double mu_kappa_df = 4.0,
    double biomass_fixed = -1.0,
    double log_biomass_loc = 4.5,
    double log_biomass_scale = 2.0,
    double r_fixed = -1.0,
    double r_prior_alpha = 1.0,
    double r_prior_beta = 3.0,
    int is_samples = 2048,
    int is_max_samples = 4096,
    double psis_k_threshold = 0.70,
    int num_draws = 500,
    int num_threads = 1,
    int seed = 1
) {
    const int num_loci = counts.nrow();
    const int max_alleles = counts.ncol();
    if (coi < 1 || coi > kMaxPhasedCoi) {
        Rcpp::stop("COI must be between 1 and %d", kMaxPhasedCoi);
    }

    std::vector<int32_t> counts_rm, totals;
    copy_counts_row_major(counts, counts_rm, totals);
    std::vector<int32_t> lengths(num_loci);
    for (int l = 0; l < num_loci; ++l) lengths[l] = locus_lengths[l];

    std::vector<double> af_rm;
    const double* af_ptr = nullptr;
    if (allele_freqs.isNotNull()) {
        Rcpp::NumericMatrix af_mat(allele_freqs);
        copy_double_row_major(af_mat, af_rm);
        af_ptr = af_rm.data();
    }

    std::vector<uint8_t> active_vec;
    const uint8_t* active_ptr = nullptr;
    if (obs_active.isNotNull()) {
        Rcpp::LogicalVector av(obs_active);
        active_vec.resize(num_loci);
        for (int l = 0; l < num_loci; ++l) active_vec[l] = (av[l] == TRUE) ? 1u : 0u;
        active_ptr = active_vec.data();
    }

    std::vector<double> kap_vec;
    const bool kappa_free = kappa.isNull();
    if (!kappa_free) {
        Rcpp::NumericVector kv(kappa);
        kap_vec.resize(num_loci);
        if (kv.size() == 1) {
            std::fill(kap_vec.begin(), kap_vec.end(), kv[0]);
        } else if (kv.size() == num_loci) {
            for (int l = 0; l < num_loci; ++l) kap_vec[l] = kv[l];
        } else {
            Rcpp::stop("`kappa` must have length 1 or num_loci");
        }
    }

    SingleSampleObsView obs{};
    obs.counts = counts_rm.data();
    obs.totals = totals.data();
    obs.locus_lengths = lengths.data();
    obs.obs_active = active_ptr;
    obs.num_loci = num_loci;
    obs.max_alleles = max_alleles;
    obs.kappa = kappa_free ? nullptr : kap_vec.data();
    obs.allele_freqs = af_ptr;
    obs.dropout_enabled = dropout_enabled;
    obs.relatedness_enabled = relatedness_enabled;

    const SingleSamplePriorSpec prior = build_prior_spec(
        proportion_prior, proportion_prior_param,
        eps_fixed, eps_logit_mean, eps_logit_sd, eps_max,
        kappa_free, mu_kappa_loc, mu_kappa_scale, mu_kappa_df,
        biomass_fixed, log_biomass_loc, log_biomass_scale,
        r_fixed, r_prior_alpha, r_prior_beta
    );

    SingleSampleFoldedConfig cfg{};
    cfg.is_samples = is_samples;
    cfg.is_max_samples = is_max_samples;
    cfg.psis_k_threshold = psis_k_threshold;
    cfg.num_chains = 1;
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
// [[Rcpp::export]]
Rcpp::List phased_folded_is_cohort_cpp(
    Rcpp::List counts_list,
    Rcpp::List active_list,
    Rcpp::IntegerVector locus_lengths,
    Rcpp::List af_draws_list,
    int max_coi,
    Rcpp::Nullable<Rcpp::NumericVector> kappa = R_NilValue,
    bool dropout_enabled = false,
    bool relatedness_enabled = false,
    std::string proportion_prior = "logistic_normal",
    double proportion_prior_param = 1.25,
    double eps_fixed = -1.0,
    double eps_logit_mean = -1.8718021769015913,
    double eps_logit_sd = 0.8118050189166082,
    double eps_max = 0.05,
    double mu_kappa_loc = 4.6,
    double mu_kappa_scale = 1.5,
    double mu_kappa_df = 4.0,
    double biomass_fixed = -1.0,
    double log_biomass_loc = 4.5,
    double log_biomass_scale = 2.0,
    double r_fixed = -1.0,
    double r_prior_alpha = 1.0,
    double r_prior_beta = 3.0,
    int is_samples = 2048,
    int is_max_samples = 4096,
    double psis_k_threshold = 0.70,
    int num_draws = 500,
    int num_threads = 1,
    int seed = 1
) {
    const int n_samples = static_cast<int>(counts_list.size());
    const int num_loci = static_cast<int>(locus_lengths.size());
    if (max_coi < 1 || max_coi > kMaxPhasedCoi) {
        Rcpp::stop("`max_coi` must be between 1 and %d", kMaxPhasedCoi);
    }

    std::vector<int32_t> lengths(num_loci);
    for (int l = 0; l < num_loci; ++l) lengths[l] = locus_lengths[l];

    std::vector<double> kap_vec;
    const bool kappa_free = kappa.isNull();
    if (!kappa_free) {
        Rcpp::NumericVector kv(kappa);
        kap_vec.resize(num_loci);
        if (kv.size() == 1) {
            std::fill(kap_vec.begin(), kap_vec.end(), kv[0]);
        } else if (kv.size() == num_loci) {
            for (int l = 0; l < num_loci; ++l) kap_vec[l] = kv[l];
        } else {
            Rcpp::stop("`kappa` must have length 1 or num_loci");
        }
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
        inputs[i].max_alleles = cm.ncol();
        copy_counts_row_major(cm, inputs[i].counts_rm, inputs[i].totals);
        inputs[i].active.resize(num_loci);
        for (int l = 0; l < num_loci; ++l) inputs[i].active[l] = (av[l] == TRUE) ? 1u : 0u;

        Rcpp::List af_i = af_draws_list[i];
        const int n_af = static_cast<int>(af_i.size());
        inputs[i].af_draws.resize(n_af);
        for (int s = 0; s < n_af; ++s) {
            Rcpp::NumericMatrix af_mat = af_i[s];
            copy_double_row_major(af_mat, inputs[i].af_draws[s]);
        }
    }

    const SingleSamplePriorSpec prior = build_prior_spec(
        proportion_prior, proportion_prior_param,
        eps_fixed, eps_logit_mean, eps_logit_sd, eps_max,
        kappa_free, mu_kappa_loc, mu_kappa_scale, mu_kappa_df,
        biomass_fixed, log_biomass_loc, log_biomass_scale,
        r_fixed, r_prior_alpha, r_prior_beta
    );

    const uint64_t base_seed = static_cast<uint64_t>(seed);
    const int n_jobs = n_samples * max_coi;
    std::vector<SingleSampleFoldedResult> job_results(n_jobs);
    std::vector<double> job_ms(n_jobs, 0.0);

    auto run_job = [&](int job_idx, ScopedThreadPool* inner_pool) {
        const int i = job_idx / max_coi;
        const int coi = (job_idx % max_coi) + 1;
        const auto& inp = inputs[i];
        const int n_af = static_cast<int>(inp.af_draws.size());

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
            obs.kappa = kappa_free ? nullptr : kap_vec.data();
            obs.allele_freqs = inp.af_draws[s].empty() ? nullptr : inp.af_draws[s].data();
            obs.dropout_enabled = dropout_enabled;
            obs.relatedness_enabled = relatedness_enabled;

            SingleSampleFoldedConfig cfg{};
            cfg.is_samples = is_samples;
            cfg.is_max_samples = is_max_samples;
            cfg.psis_k_threshold = psis_k_threshold;
            cfg.num_chains = 1;
            cfg.num_samples = num_draws;
            const uint64_t job_seed = DetRng::mix(
                base_seed
                ^ (static_cast<uint64_t>(i + 1) * 0x9e3779b97f4a7c15ULL)
                ^ (static_cast<uint64_t>(coi) * 0xbf58476d1ce4e5b9ULL)
                ^ (static_cast<uint64_t>(s + 1) * 0x94d049bb133111ebULL)
            );
            cfg.seed = job_seed;
            sub_res[s] = single_sample_folded_is(obs, coi, prior, cfg, inner_pool);
        }
        const uint64_t combine_seed = DetRng::mix(
            base_seed ^ (static_cast<uint64_t>(i + 1) * 0x517cc1b727220a95ULL) ^ static_cast<uint64_t>(coi)
        );
        job_results[job_idx] = combine_af_draw_results(sub_res, coi, num_draws, combine_seed);
        const auto t1 = std::chrono::steady_clock::now();
        job_ms[job_idx] = std::chrono::duration<double, std::milli>(t1 - t0).count();
    };

    if (num_threads > 1) {
        ScopedThreadPool pool(num_threads);
        if (n_jobs == 1) {
            run_job(0, &pool);
        } else {
            pool.parallel_for(n_jobs, [&](int job_idx) {
                run_job(job_idx, nullptr);
            });
        }
    } else {
        for (int job_idx = 0; job_idx < n_jobs; ++job_idx) {
            run_job(job_idx, nullptr);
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
