#include "block_nuts.h"
#include "chain.h"
#include "count_observation_model.h"
#include "genotyping_data.h"
#include "math_fast.h"
#include "mcmc.h"
#include "parameters.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace
{
constexpr int gaussian_test_dim = 3;
constexpr double potential_probe_delta_ep = 0.35;
constexpr double potential_probe_delta_en = -0.25;
constexpr double potential_probe_delta_k = 0.4;
constexpr double count_dm_rho_floor = 1e-6;
constexpr int trunc_dirichlet_max_tries = 4000;

struct ScratchSnapshot
{
    std::vector<const double *> ptrs;
    std::vector<std::size_t> caps;
};

ScratchSnapshot snapshot_scratch(const block_nuts::BlockNutsScratch &sc)
{
    ScratchSnapshot s;
    auto push = [&](const std::vector<double> &v) {
        s.ptrs.push_back(v.data());
        s.caps.push_back(v.capacity());
    };
    push(sc.g0);
    push(sc.p0);
    push(sc.q_minus);
    push(sc.p_minus);
    push(sc.g_minus);
    push(sc.q_plus);
    push(sc.p_plus);
    push(sc.g_plus);
    push(sc.rho);
    push(sc.search_p0);
    push(sc.search_q1);
    push(sc.search_p1);
    push(sc.search_g1);
    push(sc.blk_buf1);
    push(sc.blk_buf2);
    for (const auto &ts : sc.tree_stack)
    {
        push(ts.q_minus);
        push(ts.p_minus);
        push(ts.g_minus);
        push(ts.q_plus);
        push(ts.p_plus);
        push(ts.g_plus);
        push(ts.q_prop);
        push(ts.rho);
    }
    return s;
}
}  // namespace

class WithinHostNutsProbe
{
   public:
    explicit WithinHostNutsProbe(Chain &chain) : c(chain) {}

    static double fresh_joint_log_posterior(Chain copy)
    {
        copy.index_samples_by_population();
        copy.calculate_co_transmission_hyper_prior();
        copy.calculate_drift_hyper_prior();
        copy.initialize_likelihood();
        double llik = 0.0;
        for (int i = 0; i < static_cast<int>(copy.genotyping_data.num_samples);
             ++i)
        {
            const double w = copy.sample_temp(i);
            for (int l = 0;
                 l < static_cast<int>(copy.genotyping_data.num_loci); ++l)
            {
                if (copy.genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                const double tx = copy.sample_transmission(
                    i, l, copy.frequency_table(i, l));
                const double obs = copy.obs_log_likelihood(
                    i, l, copy.latent_genotypes_new[l][i]);
                llik += w * (tx + obs);
            }
            if (!copy.biomass_capture_llik_new.empty())
            {
                llik += w * static_cast<double>(copy.biomass_capture_llik_new[i]);
            }
        }
        return llik + copy.prior;
    }

    // Check analytic vs central finite-difference gradient for the per-sample
    // observation NUTS potential (3D count, 4D count+biomass, or 3D
    // binary+biomass).
    Rcpp::List check_gradients(int sample, double h)
    {
        Rcpp::List out;

        if (c.obs_.has_evenness() or c.obs_.has_biomass())
        {
            c.prepare_count_eval_cache(sample);
            const bool has_k = c.obs_.has_evenness();
            const bool has_b = c.obs_.has_biomass();
            const int dim = c.within_host_nuts_dim();
            std::vector<double> q0(dim, 0.0);
            q0[0] = math_fast::logit(static_cast<double>(c.eps_pos[sample]));
            q0[1] = math_fast::logit(static_cast<double>(c.eps_neg[sample]));
            int cur = 2;
            if (has_k)
            {
                q0[cur++] = std::log(static_cast<double>(c.obs_.evenness().kappa[sample]));
            }
            if (has_b)
            {
                q0[cur++] = std::log(static_cast<double>(c.obs_.biomass_state().biomass[sample]));
            }
            std::vector<double> g_ana(dim, 0.0);
            std::vector<double> g_fd(dim, 0.0);
            std::vector<double> g_tmp(dim, 0.0);
            const double u0 =
                c.count_sample_potential_and_grad(sample, q0.data(), g_ana.data());
            double max_abs = 0.0;
            double max_rel = 0.0;
            for (int d = 0; d < dim; ++d)
            {
                std::vector<double> qp = q0;
                std::vector<double> qm = q0;
                qp[d] += h;
                qm[d] -= h;
                const double up = c.count_sample_potential_and_grad(
                    sample, qp.data(), g_tmp.data());
                const double um = c.count_sample_potential_and_grad(
                    sample, qm.data(), g_tmp.data());
                g_fd[d] = (up - um) / (2.0 * h);
                const double ae = std::abs(g_ana[d] - g_fd[d]);
                const double re =
                    ae / std::max(1.0, std::max(std::abs(g_ana[d]),
                                                std::abs(g_fd[d])));
                max_abs = std::max(max_abs, ae);
                max_rel = std::max(max_rel, re);
            }
            out["count_sample"] = Rcpp::List::create(
                Rcpp::Named("dim") = dim, Rcpp::Named("u") = u0,
                Rcpp::Named("analytic") = g_ana, Rcpp::Named("fd") = g_fd,
                Rcpp::Named("max_abs_err") = max_abs,
                Rcpp::Named("max_rel_err") = max_rel);
        }

        return out;
    }

    // Check potential differences U(q1) - U(q0) against MOIRE's own fresh
    // posterior assembly + log-Jacobian.
    Rcpp::List check_potentials(int sample)
    {
        Rcpp::List out;

        if (c.obs_.has_evenness() or c.obs_.has_biomass())
        {
            c.prepare_count_eval_cache(sample);
            const bool has_k = c.obs_.has_evenness();
            const bool has_b = c.obs_.has_biomass();
            const int dim = c.within_host_nuts_dim();
            std::vector<double> q0(dim, 0.0);
            std::vector<double> q1(dim, 0.0);
            q0[0] = math_fast::logit(static_cast<double>(c.eps_pos[sample]));
            q0[1] = math_fast::logit(static_cast<double>(c.eps_neg[sample]));
            q1[0] = q0[0] + potential_probe_delta_ep;
            q1[1] = q0[1] + potential_probe_delta_en;
            int k_idx = -1;
            int b_idx = -1;
            int cur = 2;
            if (has_k)
            {
                k_idx = cur++;
                q0[k_idx] = std::log(static_cast<double>(c.obs_.evenness().kappa[sample]));
                q1[k_idx] = q0[k_idx] + potential_probe_delta_k;
            }
            if (has_b)
            {
                b_idx = cur++;
                q0[b_idx] = std::log(static_cast<double>(c.obs_.biomass_state().biomass[sample]));
                q1[b_idx] = q0[b_idx] - 0.3;
            }
            std::vector<double> g(dim, 0.0);
            const double u0 =
                c.count_sample_potential_and_grad(sample, q0.data(), g.data());
            const double u1 =
                c.count_sample_potential_and_grad(sample, q1.data(), g.data());

            auto apply_q = [&](Chain &copy, const std::vector<double> &q) {
                copy.eps_pos[sample] = static_cast<float>(math_fast::sigmoid(q[0]));
                copy.eps_neg[sample] = static_cast<float>(math_fast::sigmoid(q[1]));
                if (has_k)
                {
                    copy.obs_.evenness().kappa[sample] =
                        static_cast<float>(std::exp(q[k_idx]));
                }
                if (has_b)
                {
                    copy.obs_.biomass_state().biomass[sample] =
                        static_cast<float>(std::exp(q[b_idx]));
                }
            };
            Chain copy0 = c;
            apply_q(copy0, q0);
            const double post0 = fresh_joint_log_posterior(copy0);

            Chain copy1 = c;
            apply_q(copy1, q1);
            const double post1 = fresh_joint_log_posterior(copy1);

            auto log_jac = [&](const std::vector<double> &q) {
                double lj = math_fast::log_sigmoid(q[0]) +
                            math_fast::log1m_sigmoid(q[0]) +
                            math_fast::log_sigmoid(q[1]) +
                            math_fast::log1m_sigmoid(q[1]);
                if (has_k) lj += q[k_idx];
                if (has_b) lj += q[b_idx];
                return lj;
            };
            const double du_nuts = u1 - u0;
            const double du_fresh =
                -((post1 + log_jac(q1)) - (post0 + log_jac(q0)));
            out["count_sample"] = Rcpp::List::create(
                Rcpp::Named("dim") = dim,
                Rcpp::Named("du_nuts") = du_nuts,
                Rcpp::Named("du_fresh") = du_fresh,
                Rcpp::Named("abs_err") = std::abs(du_nuts - du_fresh));
        }

        return out;
    }

    void put_exact_start(Rcpp::List start)
    {
        const int num_samples = static_cast<int>(c.z.size());
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        Rcpp::IntegerVector coi = start["coi"];
        Rcpp::NumericVector eps_neg = start["eps_neg"];
        Rcpp::NumericVector eps_pos = start["eps_pos"];
        Rcpp::List latent = start["latent"];
        Rcpp::List freqs = start["freqs"];

        for (int i = 0; i < num_samples; ++i)
        {
            c.m[i] = coi[i];
            c.eps_neg[i] = static_cast<float>(eps_neg[i]);
            c.eps_pos[i] = static_cast<float>(eps_pos[i]);
            if (start.containsElementNamed("r"))
            {
                c.r[i] = static_cast<float>(Rcpp::NumericVector(start["r"])[i]);
            }
            Rcpp::List by_locus = latent[i];
            for (int l = 0; l < num_loci; ++l)
            {
                if (c.genotyping_data.is_missing(l, i))
                {
                    c.latent_genotypes_new[l][i].clear();
                    c.latent_genotypes_old[l][i].clear();
                    continue;
                }
                Rcpp::IntegerVector alleles = by_locus[l];
                c.latent_genotypes_new[l][i].assign(alleles.begin(),
                                                    alleles.end());
                c.latent_genotypes_old[l][i] = c.latent_genotypes_new[l][i];
            }
        }

        for (int l = 0; l < num_loci; ++l)
        {
            Rcpp::NumericVector table = freqs[l];
            c.log_p[0][l].resize(table.size());
            for (R_xlen_t a = 0; a < table.size(); ++a)
            {
                const double v = table[a];
                c.log_p[0][l][a] =
                    v > 0.0 ? std::log(v)
                            : -std::numeric_limits<double>::infinity();
            }
            math_fast::normalize_log_simplex(c.log_p[0][l]);
            c.sync_p_locus_from_log_p(0, l);
        }

        Rcpp::NumericVector lam = start["coi_rate"];
        for (std::size_t g = 0; g < c.mean_coi.size(); ++g)
        {
            c.mean_coi[g] = static_cast<float>(
                lam[g < static_cast<std::size_t>(lam.size()) ? g : 0]);
        }

        if (c.obs_.has_evenness() and start.containsElementNamed("kappa"))
        {
            auto &ev = c.obs_.evenness();
            ev.mu = static_cast<float>(Rcpp::as<double>(start["kappa_mu"]));
            ev.sigma =
                static_cast<float>(Rcpp::as<double>(start["kappa_sigma"]));
            Rcpp::NumericVector kap = start["kappa"];
            for (int i = 0; i < num_samples; ++i)
            {
                ev.kappa[i] = static_cast<float>(kap[i]);
            }
        }

        c.initialize_likelihood();
    }

    // Draw observed calls and read counts conditional on the current latent
    // genotypes and sample parameters under the CountObservationModel
    // factorization (keeping locus depths and depth buckets fixed).
    void redraw_count_observations()
    {
        const auto &model =
            static_cast<const CountObservationModel &>(c.obs_.model());
        const auto &ev = c.obs_.evenness();
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        const int num_samples = static_cast<int>(c.genotyping_data.num_samples);
        const int num_buckets =
            static_cast<int>(GenotypingData::bucket_depths.size());

        std::vector<char> present;
        std::vector<int> called_idx;
        std::vector<double> alphas;
        std::vector<double> props;

        for (int i = 0; i < num_samples; ++i)
        {
            const SampleErrorState est = c.error_state(i);
            const float kappa = ev.kappa[i];
            const double ep = static_cast<double>(c.eps_pos[i]);

            for (int l = 0; l < num_loci; ++l)
            {
                if (c.genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                const int n = c.genotyping_data.num_alleles[l];
                const int bucket = std::min(
                    GenotypingData::depth_bucket[l][i], num_buckets - 1);
                const float bdepth = GenotypingData::bucket_depths[bucket];
                const float depth_f = GenotypingData::depth[l][i];
                const int depth_i = std::max(1, static_cast<int>(std::lround(depth_f)));

                present.assign(n, 0);
                const auto &lat = c.latent_genotypes_new[l][i];
                for (const int a : lat)
                {
                    present[a] = 1;
                }
                const int lat_size = std::min(static_cast<int>(lat.size()),
                                              std::max(1, est.max_latent));
                const float q_neg = model.assay_rate(est, n);
                const double delta = static_cast<double>(
                    model.dropout_probability(kappa, lat_size, bdepth, q_neg));
                const double q_pos =
                    ep * static_cast<double>(c.params.max_eps_pos) /
                    static_cast<double>(n);

                auto &called = GenotypingData::observed_alleles[l][i];
                auto &reads = GenotypingData::read_counts[l][i];
                reads.assign(n, 0.0f);
                called_idx.clear();
                for (int a = 0; a < n; ++a)
                {
                    const double u = static_cast<double>(c.sampler.sample_unif());
                    const int is_call =
                        present[a] ? (u >= delta ? 1 : 0) : (u < q_pos ? 1 : 0);
                    called[a] = is_call;
                    if (is_call)
                    {
                        called_idx.push_back(a);
                    }
                }
                const int reported = static_cast<int>(called_idx.size());
                c.observed_count_[i * num_loci + l] = reported;

                if (reported == 0)
                {
                    continue;
                }
                if (reported == 1)
                {
                    reads[called_idx[0]] = static_cast<float>(depth_i);
                    continue;
                }

                // Draw discrete read counts from Dirichlet-Multinomial(depth_i,
                // alpha_S) conditioned on each reported allele clearing the
                // hard pipeline read floor y_min.
                const double rho = std::max(count_dm_rho_floor, q_pos);
                const double alpha_err = static_cast<double>(kappa) * rho;
                alphas.resize(reported);
                for (int j = 0; j < reported; ++j)
                {
                    alphas[j] = present[called_idx[j]]
                                    ? static_cast<double>(kappa)
                                    : alpha_err;
                }
                const int y_min =
                    model.count_floor_reads(depth_i, depth_i / reported);

                if (reported == 2)
                {
                    // Exact discrete draw of BetaBinomial(depth_i, a0, a1)
                    // truncated to [y_min, depth_i - y_min].
                    const double a0 = alphas[0];
                    const double a1 = alphas[1];
                    const int lo_k = y_min;
                    const int hi_k = depth_i - y_min;
                    int draw0 = depth_i / 2;
                    if (hi_k > lo_k)
                    {
                        const int span = hi_k - lo_k + 1;
                        std::vector<double> log_w(static_cast<std::size_t>(span));
                        double max_lw = -std::numeric_limits<double>::infinity();
                        double cur = 0.0;
                        log_w[0] = 0.0;
                        max_lw = 0.0;
                        for (int k = lo_k; k < hi_k; ++k)
                        {
                            const double r =
                                (static_cast<double>(depth_i - k) * (k + a0)) /
                                ((k + 1.0) * (depth_i - k - 1.0 + a1));
                            cur += std::log(r);
                            log_w[static_cast<std::size_t>(k - lo_k + 1)] = cur;
                            if (cur > max_lw)
                            {
                                max_lw = cur;
                            }
                        }
                        double total_w = 0.0;
                        for (double &lw : log_w)
                        {
                            lw = std::exp(lw - max_lw);
                            total_w += lw;
                        }
                        const double target =
                            static_cast<double>(c.sampler.sample_unif()) *
                            total_w;
                        double acc = 0.0;
                        draw0 = hi_k;
                        for (int idx = 0; idx < span; ++idx)
                        {
                            acc += log_w[static_cast<std::size_t>(idx)];
                            if (acc >= target)
                            {
                                draw0 = lo_k + idx;
                                break;
                            }
                        }
                    }
                    else
                    {
                        draw0 = lo_k;
                    }
                    reads[called_idx[0]] = static_cast<float>(draw0);
                    reads[called_idx[1]] = static_cast<float>(depth_i - draw0);
                    continue;
                }

                props.assign(reported, 0.0);
                std::vector<int> drawn(static_cast<std::size_t>(reported), 0);
                bool accepted = false;
                for (int attempt = 0; attempt < trunc_dirichlet_max_tries;
                     ++attempt)
                {
                    double sum_g = 0.0;
                    for (int j = 0; j < reported; ++j)
                    {
                        std::gamma_distribution<double> gd(alphas[j], 1.0);
                        const double gval = gd(c.sampler.eng);
                        props[j] = gval;
                        sum_g += gval;
                    }
                    if (!(sum_g > 0.0))
                    {
                        continue;
                    }
                    for (int j = 0; j < reported; ++j)
                    {
                        props[j] /= sum_g;
                    }
                    int rem_reads = depth_i;
                    double rem_prob = 1.0;
                    bool ok = true;
                    for (int j = 0; j < reported - 1; ++j)
                    {
                        int d = 0;
                        if (rem_reads > 0 and rem_prob > 0.0)
                        {
                            const double pj =
                                std::clamp(props[j] / rem_prob, 0.0, 1.0);
                            std::binomial_distribution<int> bd(rem_reads, pj);
                            d = bd(c.sampler.eng);
                        }
                        if (d < y_min)
                        {
                            ok = false;
                            break;
                        }
                        drawn[static_cast<std::size_t>(j)] = d;
                        rem_reads -= d;
                        rem_prob -= props[j];
                    }
                    if (ok and rem_reads >= y_min)
                    {
                        drawn[static_cast<std::size_t>(reported - 1)] =
                            rem_reads;
                        accepted = true;
                        break;
                    }
                }
                if (!accepted)
                {
                    // Fallback: allocate y_min to each reported allele and
                    // distribute the remaining reads multinomially.
                    const int rem_total =
                        std::max(0, depth_i - reported * y_min);
                    double sum_a = 0.0;
                    for (int j = 0; j < reported; ++j)
                    {
                        sum_a += alphas[j];
                    }
                    int rem_reads = rem_total;
                    double rem_prob = 1.0;
                    for (int j = 0; j < reported - 1; ++j)
                    {
                        const double pj =
                            sum_a > 0.0 ? alphas[j] / sum_a
                                        : 1.0 / static_cast<double>(reported);
                        int d = 0;
                        if (rem_reads > 0 and rem_prob > 0.0)
                        {
                            std::binomial_distribution<int> bd(
                                rem_reads, std::clamp(pj / rem_prob, 0.0, 1.0));
                            d = bd(c.sampler.eng);
                        }
                        drawn[static_cast<std::size_t>(j)] = y_min + d;
                        rem_reads -= d;
                        rem_prob -= pj;
                    }
                    drawn[static_cast<std::size_t>(reported - 1)] =
                        y_min + std::max(0, rem_reads);
                }
                for (int j = 0; j < reported; ++j)
                {
                    reads[called_idx[j]] =
                        static_cast<float>(drawn[static_cast<std::size_t>(j)]);
                }
            }
        }
        c.initialize_likelihood();
    }

    void set_drop_eps_neg_jacobian(bool drop)
    {
        c.probe_drop_eps_neg_jacobian_ = drop;
    }
    bool has_evenness() const { return c.obs_.has_evenness(); }
    WithinHostEvenness const &evenness() const { return c.obs_.evenness(); }

    Chain &c;
};

// [[Rcpp::export]]
Rcpp::List within_host_nuts_gradient_probe(Rcpp::List args,
                                           int sample_1based = 1,
                                           double eps_fd = 3e-5,
                                           int warmup_sweeps = 5)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &chain = mcmc.chains[0];
    for (int s = 0; s < warmup_sweeps; ++s)
    {
        mcmc.sweep(chain, s, mcmc.phase_for_step(s), mcmc.split_merge_due(s));
    }
    const int idx = sample_1based - 1;
    if (idx < 0 or idx >= static_cast<int>(genotyping_data.num_samples))
    {
        Rcpp::stop("`sample_1based` out of range");
    }
    WithinHostNutsProbe probe(chain);
    return probe.check_gradients(idx, eps_fd);
}

// [[Rcpp::export]]
Rcpp::List within_host_nuts_potential_probe(Rcpp::List args,
                                            int sample_1based = 1,
                                            int warmup_sweeps = 5)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &chain = mcmc.chains[0];
    for (int s = 0; s < warmup_sweeps; ++s)
    {
        mcmc.sweep(chain, s, mcmc.phase_for_step(s), mcmc.split_merge_due(s));
    }
    const int idx = sample_1based - 1;
    if (idx < 0 or idx >= static_cast<int>(genotyping_data.num_samples))
    {
        Rcpp::stop("`sample_1based` out of range");
    }
    WithinHostNutsProbe probe(chain);
    return probe.check_potentials(idx);
}

// [[Rcpp::export]]
Rcpp::List block_nuts_gaussian_probe(Rcpp::NumericVector mu,
                                     Rcpp::NumericMatrix prec,
                                     int burnin = 600, int draws = 2000,
                                     int seed = 42)
{
    const int d = mu.size();
    if (d != gaussian_test_dim or prec.nrow() != d or prec.ncol() != d)
    {
        Rcpp::stop("`mu` must have length 3 and `prec` must be 3x3");
    }
    std::vector<double> mean_v(mu.begin(), mu.end());
    std::vector<double> prec_v(static_cast<std::size_t>(d) * d);
    for (int i = 0; i < d; ++i)
    {
        for (int j = 0; j < d; ++j)
        {
            prec_v[static_cast<std::size_t>(i) * d + j] = prec(i, j);
        }
    }

    auto eval_fn = [&](const double *q, double *g) -> double {
        double u = 0.0;
        for (int i = 0; i < d; ++i)
        {
            double gi = 0.0;
            for (int j = 0; j < d; ++j)
            {
                gi += prec_v[static_cast<std::size_t>(i) * d + j] *
                      (q[j] - mean_v[j]);
            }
            g[i] = gi;
            u += 0.5 * (q[i] - mean_v[i]) * gi;
        }
        return u;
    };

    std::mt19937_64 rng(static_cast<std::uint64_t>(seed));
    std::normal_distribution<double> norm(0.0, 1.0);
    std::uniform_real_distribution<double> unif(0.0, 1.0);
    auto normal01 = [&]() -> double { return norm(rng); };
    auto uniform01 = [&]() -> double { return unif(rng); };

    block_nuts::BlockNutsConfig cfg;
    block_nuts::BlockNutsState state;
    block_nuts::BlockNutsScratch scratch;
    state.init(d, burnin, {{0, 1, 2}}, cfg.initial_step_size);
    std::vector<double> q(d, 0.0);

    for (int it = 0; it < burnin; ++it)
    {
        block_nuts::step(state, q, eval_fn, normal01, uniform01, it, burnin,
                         cfg, scratch);
    }

    // Record exact scratch pointers & capacities and frozen metric after
    // burn-in to assert zero heap reallocations and strict freeze.
    ScratchSnapshot before = snapshot_scratch(scratch);
    std::sort(before.ptrs.begin(), before.ptrs.end());
    const std::size_t pool_cap_before = scratch.tree_stack.capacity();
    const double step_size_frozen = state.step_size;
    const std::vector<double> inv_m_frozen = state.metric.blocks[0].inv_m;
    const std::vector<double> chol_frozen = state.metric.blocks[0].chol;

    int realloc_events = 0;
    Rcpp::NumericMatrix samples(draws, d);
    for (int s = 0; s < draws; ++s)
    {
        block_nuts::step(state, q, eval_fn, normal01, uniform01, burnin + s,
                         burnin, cfg, scratch);
        ScratchSnapshot after = snapshot_scratch(scratch);
        std::sort(after.ptrs.begin(), after.ptrs.end());
        if (scratch.tree_stack.capacity() != pool_cap_before or
            after.ptrs != before.ptrs or after.caps != before.caps)
        {
            ++realloc_events;
        }
        for (int j = 0; j < d; ++j)
        {
            samples(s, j) = q[j];
        }
    }

    const bool metric_frozen =
        state.frozen and state.step_size == step_size_frozen and
        state.metric.blocks[0].inv_m == inv_m_frozen and
        state.metric.blocks[0].chol == chol_frozen;

    // Verify infeasible_starts counter catches a non-finite start cleanly.
    block_nuts::BlockNutsState inf_state;
    inf_state.init(d, 0, {{0, 1, 2}}, cfg.initial_step_size);
    std::vector<double> q_inf(d, std::numeric_limits<double>::quiet_NaN());
    const bool inf_moved = block_nuts::step(
        inf_state, q_inf, eval_fn, normal01, uniform01, 0, 0, cfg, scratch);

    return Rcpp::List::create(
        Rcpp::Named("samples") = samples,
        Rcpp::Named("realloc_events") = realloc_events,
        Rcpp::Named("metric_frozen") = metric_frozen,
        Rcpp::Named("is_dense") = state.metric.blocks[0].is_dense,
        Rcpp::Named("step_size") = state.step_size,
        Rcpp::Named("attempts") = state.attempts,
        Rcpp::Named("accepts") = state.accepts,
        Rcpp::Named("divergences") = state.divergences,
        Rcpp::Named("burnin_divergences") = state.burnin_divergences,
        Rcpp::Named("max_depth_hits") = state.max_depth_hits,
        Rcpp::Named("infeasible_starts") = state.infeasible_starts,
        Rcpp::Named("infeasible_caught") =
            (!inf_moved and inf_state.infeasible_starts == 1));
}

// [[Rcpp::export]]
Rcpp::List within_host_geweke_probe(Rcpp::List args, int burn, int sweeps,
                                    int thin, Rcpp::List start,
                                    bool redraw_obs = true,
                                    bool drop_logit_jacobian = false)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &chain = mcmc.chains[0];
    const int n_samples = static_cast<int>(genotyping_data.num_samples);
    if (params.count_observation)
    {
        // Keep max_reported at max_alleles so the dropout table never
        // truncates latent genotype sizes as observations are redrawn.
        for (int i = 0; i < n_samples; ++i)
        {
            GenotypingData::max_reported[i] = GenotypingData::max_alleles;
        }
    }
    WithinHostNutsProbe probe(chain);
    probe.set_drop_eps_neg_jacobian(drop_logit_jacobian);
    probe.put_exact_start(start);
    if (redraw_obs and params.count_observation)
    {
        probe.redraw_count_observations();
    }

    const int n_rec = sweeps / thin;
    Rcpp::NumericVector mean_coi_out(n_rec);
    Rcpp::NumericVector mean_m_out(n_rec);
    Rcpp::NumericVector mean_r_out(n_rec);
    Rcpp::NumericVector mean_ecoi_out(n_rec);
    Rcpp::NumericVector mean_ep_out(n_rec);
    Rcpp::NumericVector mean_en_out(n_rec);
    Rcpp::NumericVector kappa_mu_out(n_rec);
    Rcpp::NumericVector kappa_sigma_out(n_rec);
    Rcpp::NumericVector mean_log_kappa_out(n_rec);

    int rec = 0;
    for (int step = 0; step < burn + sweeps; ++step)
    {
        mcmc.sweep(chain, step, mcmc.phase_for_step(step),
                   mcmc.split_merge_due(step));
        if (redraw_obs and params.count_observation)
        {
            probe.redraw_count_observations();
        }
        if (step < burn or (step - burn) % thin != 0)
        {
            continue;
        }
        if (rec >= n_rec)
        {
            break;
        }
        mean_coi_out[rec] = chain.mean_coi[0];
        double sm = 0.0, sr = 0.0, se = 0.0, sep = 0.0, sen = 0.0;
        for (int i = 0; i < n_samples; ++i)
        {
            sm += chain.m[i];
            sr += chain.r[i];
            se += chain.sample_law(i).effective_coi();
            sep += chain.eps_pos[i];
            sen += chain.eps_neg[i];
        }
        mean_m_out[rec] = sm / n_samples;
        mean_r_out[rec] = sr / n_samples;
        mean_ecoi_out[rec] = se / n_samples;
        mean_ep_out[rec] = sep / n_samples;
        mean_en_out[rec] = sen / n_samples;
        if (probe.has_evenness())
        {
            const auto &ev = probe.evenness();
            kappa_mu_out[rec] = ev.mu;
            kappa_sigma_out[rec] = ev.sigma;
            double slk = 0.0;
            for (int i = 0; i < n_samples; ++i)
            {
                slk += std::log(static_cast<double>(ev.kappa[i]));
            }
            mean_log_kappa_out[rec] = slk / n_samples;
        }
        ++rec;
    }

    long long total_divs = 0;
    long long total_att = 0;
    long long total_inf = 0;
    if (params.count_observation and params.within_host_use_nuts)
    {
        for (const auto &st : chain.count_sample_nuts_)
        {
            total_divs += st.divergences;
            total_att += st.attempts;
            total_inf += st.infeasible_starts;
        }
    }

    return Rcpp::List::create(
        Rcpp::Named("mean_coi") = mean_coi_out,
        Rcpp::Named("mean_m") = mean_m_out,
        Rcpp::Named("mean_r") = mean_r_out,
        Rcpp::Named("mean_ecoi") = mean_ecoi_out,
        Rcpp::Named("mean_eps_pos") = mean_ep_out,
        Rcpp::Named("mean_eps_neg") = mean_en_out,
        Rcpp::Named("kappa_mu") = kappa_mu_out,
        Rcpp::Named("kappa_sigma") = kappa_sigma_out,
        Rcpp::Named("mean_log_kappa") = mean_log_kappa_out,
        Rcpp::Named("nuts_divergences") = static_cast<double>(total_divs),
        Rcpp::Named("nuts_attempts") = static_cast<double>(total_att),
        Rcpp::Named("nuts_infeasible_starts") = static_cast<double>(total_inf));
}
