#include "chain.h"
#include "count_observation_model.h"
#include "genotyping_data.h"
#include "math_fast.h"
#include "mcmc.h"
#include "parameters.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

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
        }
        return llik + copy.prior;
    }

    // Check analytic vs central finite-difference gradients for all active
    // within-host NUTS potentials.
    Rcpp::List check_gradients(int sample, double h)
    {
        Rcpp::List out;

        if (c.params.count_observation and c.obs_.has_evenness())
        {
            c.prepare_count_eval_cache(sample);
            const auto &ev = c.obs_.evenness();
            std::vector<double> q3 = {
                math_fast::logit(static_cast<double>(c.eps_pos[sample])),
                math_fast::logit(static_cast<double>(c.eps_neg[sample])),
                std::log(static_cast<double>(ev.kappa[sample]))};
            std::vector<double> g_ana(3, 0.0);
            std::vector<double> g_fd(3, 0.0);
            std::vector<double> g_tmp(3, 0.0);
            const double u0 =
                c.count_sample_potential_and_grad(sample, q3.data(), g_ana.data());
            double max_abs = 0.0;
            double max_rel = 0.0;
            for (int d = 0; d < 3; ++d)
            {
                std::vector<double> qp = q3;
                std::vector<double> qm = q3;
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
                Rcpp::Named("u") = u0, Rcpp::Named("analytic") = g_ana,
                Rcpp::Named("fd") = g_fd, Rcpp::Named("max_abs_err") = max_abs,
                Rcpp::Named("max_rel_err") = max_rel);

            // 2D count hyper potential (kappa_mu, log(kappa_sigma)).
            const int n = static_cast<int>(ev.kappa.size());
            double sum_lk = 0.0;
            for (int i = 0; i < n; ++i)
            {
                sum_lk += std::log(static_cast<double>(ev.kappa[i]));
            }
            const double mean_lk = sum_lk / static_cast<double>(n);
            double centered_ss = 0.0;
            for (int i = 0; i < n; ++i)
            {
                const double diff =
                    std::log(static_cast<double>(ev.kappa[i])) - mean_lk;
                centered_ss += diff * diff;
            }
            std::vector<double> q2 = {static_cast<double>(ev.mu),
                                      std::log(static_cast<double>(ev.sigma))};
            std::vector<double> hg_ana(2, 0.0);
            std::vector<double> hg_fd(2, 0.0);
            std::vector<double> hg_tmp(2, 0.0);
            const double hu0 = c.count_hyper_potential_and_grad(
                mean_lk, centered_ss, n, q2.data(), hg_ana.data());
            double h_abs = 0.0;
            double h_rel = 0.0;
            for (int d = 0; d < 2; ++d)
            {
                std::vector<double> qp = q2;
                std::vector<double> qm = q2;
                qp[d] += h;
                qm[d] -= h;
                const double up = c.count_hyper_potential_and_grad(
                    mean_lk, centered_ss, n, qp.data(), hg_tmp.data());
                const double um = c.count_hyper_potential_and_grad(
                    mean_lk, centered_ss, n, qm.data(), hg_tmp.data());
                hg_fd[d] = (up - um) / (2.0 * h);
                const double ae = std::abs(hg_ana[d] - hg_fd[d]);
                const double re =
                    ae / std::max(1.0, std::max(std::abs(hg_ana[d]),
                                                std::abs(hg_fd[d])));
                h_abs = std::max(h_abs, ae);
                h_rel = std::max(h_rel, re);
            }
            out["count_hyper"] = Rcpp::List::create(
                Rcpp::Named("u") = hu0, Rcpp::Named("analytic") = hg_ana,
                Rcpp::Named("fd") = hg_fd, Rcpp::Named("max_abs_err") = h_abs,
                Rcpp::Named("max_rel_err") = h_rel);
        }

        // eff_coi_log_marginal gradient at a non-integer effective COI e.
        if (c.params.allow_relatedness and !c.params.co_transmission)
        {
            const int min_m = c.eff_coi_locus_factors(sample, false);
            const double e_test =
                std::min(static_cast<double>(c.params.max_coi) - 0.35,
                         static_cast<double>(min_m) - 0.35);
            double d_ana = 0.0;
            const double lm0 =
                c.eff_coi_log_marginal_and_grad(sample, e_test, min_m, d_ana);
            double d_tmp = 0.0;
            const double lmp = c.eff_coi_log_marginal_and_grad(
                sample, e_test + h, min_m, d_tmp);
            const double lmm = c.eff_coi_log_marginal_and_grad(
                sample, e_test - h, min_m, d_tmp);
            const double d_fd = (lmp - lmm) / (2.0 * h);
            const double ae = std::abs(d_ana - d_fd);
            const double re =
                ae / std::max(1.0, std::max(std::abs(d_ana), std::abs(d_fd)));
            out["eff_coi"] = Rcpp::List::create(
                Rcpp::Named("e") = e_test, Rcpp::Named("log_marginal") = lm0,
                Rcpp::Named("analytic") = d_ana, Rcpp::Named("fd") = d_fd,
                Rcpp::Named("max_abs_err") = ae,
                Rcpp::Named("max_rel_err") = re);

            // Also check 4D potential if count_observation is on.
            if (c.params.count_observation and c.obs_.has_evenness())
            {
                const auto &ev = c.obs_.evenness();
                const double span = static_cast<double>(c.params.max_coi - 1);
                std::vector<double> q4 = {
                    math_fast::logit(static_cast<double>(c.eps_pos[sample])),
                    math_fast::logit(static_cast<double>(c.eps_neg[sample])),
                    std::log(static_cast<double>(ev.kappa[sample])),
                    math_fast::logit((e_test - 1.0) / span)};
                std::vector<double> g4_ana(4, 0.0);
                std::vector<double> g4_fd(4, 0.0);
                std::vector<double> g4_tmp(4, 0.0);
                const double u40 = c.count_sample_4d_potential_and_grad(
                    sample, min_m, q4.data(), g4_ana.data());
                double a4 = 0.0;
                double r4 = 0.0;
                for (int d = 0; d < 4; ++d)
                {
                    std::vector<double> qp = q4;
                    std::vector<double> qm = q4;
                    qp[d] += h;
                    qm[d] -= h;
                    const double up = c.count_sample_4d_potential_and_grad(
                        sample, min_m, qp.data(), g4_tmp.data());
                    const double um = c.count_sample_4d_potential_and_grad(
                        sample, min_m, qm.data(), g4_tmp.data());
                    g4_fd[d] = (up - um) / (2.0 * h);
                    const double err = std::abs(g4_ana[d] - g4_fd[d]);
                    const double rel =
                        err / std::max(1.0, std::max(std::abs(g4_ana[d]),
                                                     std::abs(g4_fd[d])));
                    a4 = std::max(a4, err);
                    r4 = std::max(r4, rel);
                }
                out["count_sample_4d"] = Rcpp::List::create(
                    Rcpp::Named("u") = u40, Rcpp::Named("analytic") = g4_ana,
                    Rcpp::Named("fd") = g4_fd, Rcpp::Named("max_abs_err") = a4,
                    Rcpp::Named("max_rel_err") = r4);
            }
        }

        if (c.params.co_transmission)
        {
            c.prepare_cotx_eval_cache();
            const int groups = c.num_omega_groups();
            const bool sample_psi = !c.params.fixed_psi;
            const int dim = groups + (sample_psi ? 1 : 0);
            std::vector<double> q(dim);
            for (int k = 0; k < groups; ++k)
            {
                q[k] = math_fast::logit(static_cast<double>(c.omega[k]));
            }
            if (sample_psi)
            {
                q[groups] = math_fast::logit(static_cast<double>(c.psi));
            }
            std::vector<double> g_ana(dim, 0.0);
            std::vector<double> g_fd(dim, 0.0);
            std::vector<double> g_tmp(dim, 0.0);
            const double u0 =
                c.cotx_collapsed_potential_and_grad(q.data(), g_ana.data());
            double max_abs = 0.0;
            double max_rel = 0.0;
            for (int d = 0; d < dim; ++d)
            {
                std::vector<double> qp = q;
                std::vector<double> qm = q;
                qp[d] += h;
                qm[d] -= h;
                const double up = c.cotx_collapsed_potential_and_grad(
                    qp.data(), g_tmp.data());
                const double um = c.cotx_collapsed_potential_and_grad(
                    qm.data(), g_tmp.data());
                g_fd[d] = (up - um) / (2.0 * h);
                const double ae = std::abs(g_ana[d] - g_fd[d]);
                const double re =
                    ae / std::max(1.0, std::max(std::abs(g_ana[d]),
                                                std::abs(g_fd[d])));
                max_abs = std::max(max_abs, ae);
                max_rel = std::max(max_rel, re);
            }
            out["co_transmission"] = Rcpp::List::create(
                Rcpp::Named("u") = u0, Rcpp::Named("analytic") = g_ana,
                Rcpp::Named("fd") = g_fd, Rcpp::Named("max_abs_err") = max_abs,
                Rcpp::Named("max_rel_err") = max_rel);
        }

        return out;
    }

    // Check potential differences U(q1) - U(q0) against MOIRE's own fresh
    // posterior assembly + log-Jacobian.
    Rcpp::List check_potentials(int sample)
    {
        Rcpp::List out;

        if (c.params.count_observation and c.obs_.has_evenness())
        {
            c.prepare_count_eval_cache(sample);
            const auto &ev = c.obs_.evenness();
            const double q0[3] = {
                math_fast::logit(static_cast<double>(c.eps_pos[sample])),
                math_fast::logit(static_cast<double>(c.eps_neg[sample])),
                std::log(static_cast<double>(ev.kappa[sample]))};
            const double q1[3] = {q0[0] + 0.35, q0[1] - 0.25, q0[2] + 0.4};
            double g[3];
            const double u0 =
                c.count_sample_potential_and_grad(sample, q0, g);
            const double u1 =
                c.count_sample_potential_and_grad(sample, q1, g);

            Chain copy0 = c;
            copy0.eps_pos[sample] = static_cast<float>(math_fast::sigmoid(q0[0]));
            copy0.eps_neg[sample] = static_cast<float>(math_fast::sigmoid(q0[1]));
            copy0.obs_.evenness().kappa[sample] =
                static_cast<float>(std::exp(q0[2]));
            const double post0 = fresh_joint_log_posterior(copy0);

            Chain copy1 = c;
            copy1.eps_pos[sample] = static_cast<float>(math_fast::sigmoid(q1[0]));
            copy1.eps_neg[sample] = static_cast<float>(math_fast::sigmoid(q1[1]));
            copy1.obs_.evenness().kappa[sample] =
                static_cast<float>(std::exp(q1[2]));
            const double post1 = fresh_joint_log_posterior(copy1);

            auto log_jac = [](const double *q) {
                return math_fast::log_sigmoid(q[0]) +
                       math_fast::log1m_sigmoid(q[0]) +
                       math_fast::log_sigmoid(q[1]) +
                       math_fast::log1m_sigmoid(q[1]) + q[2];
            };
            const double du_nuts = u1 - u0;
            const double du_fresh =
                -((post1 + log_jac(q1)) - (post0 + log_jac(q0)));
            out["count_sample"] = Rcpp::List::create(
                Rcpp::Named("du_nuts") = du_nuts,
                Rcpp::Named("du_fresh") = du_fresh,
                Rcpp::Named("abs_err") = std::abs(du_nuts - du_fresh));
        }

        if (c.params.co_transmission)
        {
            c.prepare_cotx_eval_cache();
            const int groups = c.num_omega_groups();
            const bool sample_psi = !c.params.fixed_psi;
            const int dim = groups + (sample_psi ? 1 : 0);
            std::vector<double> q0(dim);
            std::vector<double> q1(dim);
            for (int k = 0; k < groups; ++k)
            {
                q0[k] = math_fast::logit(static_cast<double>(c.omega[k]));
                q1[k] = q0[k] + (k % 2 == 0 ? 0.25 : -0.2);
            }
            if (sample_psi)
            {
                q0[groups] = math_fast::logit(static_cast<double>(c.psi));
                q1[groups] = q0[groups] - 0.3;
            }
            std::vector<double> g(dim, 0.0);
            const double u0 =
                c.cotx_collapsed_potential_and_grad(q0.data(), g.data());
            const double u1 =
                c.cotx_collapsed_potential_and_grad(q1.data(), g.data());

            auto fresh_cotx_collapsed = [&](const std::vector<double> &q) {
                Chain copy = c;
                double log_jac = 0.0;
                for (int k = 0; k < groups; ++k)
                {
                    copy.omega[k] =
                        static_cast<float>(math_fast::sigmoid(q[k]));
                    log_jac += math_fast::log_sigmoid(q[k]) +
                               math_fast::log1m_sigmoid(q[k]);
                }
                if (sample_psi)
                {
                    copy.psi =
                        static_cast<float>(math_fast::sigmoid(q[groups]));
                    log_jac += math_fast::log_sigmoid(q[groups]) +
                               math_fast::log1m_sigmoid(q[groups]);
                }
                copy.calculate_co_transmission_hyper_prior();
                double total = copy.co_transmission_hyper_prior_ + log_jac;
                for (int i = 0;
                     i < static_cast<int>(copy.genotyping_data.num_samples);
                     ++i)
                {
                    copy.eff_coi_locus_factors(i, true);
                    Chain::JbTerms tmp;
                    total += copy.jb_log_marginal(i, tmp);
                }
                return total;
            };
            const double du_nuts = u1 - u0;
            const double du_fresh =
                -(fresh_cotx_collapsed(q1) - fresh_cotx_collapsed(q0));

            // Also verify jb_log_marginal_from_cache matches jb_log_marginal.
            double max_cache_err = 0.0;
            if (!c.params.fixed_psi)
            {
                // Populate w_table at current psi.
                c.cotx_collapsed_potential_and_grad(q0.data(), g.data());
            }
            for (int i = 0; i < static_cast<int>(c.genotyping_data.num_samples);
                 ++i)
            {
                Chain::JbTerms cached_terms;
                const double lm_cached =
                    c.jb_log_marginal_from_cache(i, cached_terms);
                c.eff_coi_locus_factors(i, true);
                Chain::JbTerms direct_terms;
                const double lm_direct = c.jb_log_marginal(i, direct_terms);
                max_cache_err =
                    std::max(max_cache_err, std::abs(lm_cached - lm_direct));
            }
            out["co_transmission"] = Rcpp::List::create(
                Rcpp::Named("du_nuts") = du_nuts,
                Rcpp::Named("du_fresh") = du_fresh,
                Rcpp::Named("abs_err") = std::abs(du_nuts - du_fresh),
                Rcpp::Named("max_cache_err") = max_cache_err);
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
            if (c.params.co_transmission and start.containsElementNamed("b"))
            {
                c.b[i] = Rcpp::IntegerVector(start["b"])[i];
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

        if (c.params.num_populations == 1)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                Rcpp::NumericVector table = freqs[l];
                c.p[0][l].assign(table.begin(), table.end());
            }
        }
        else
        {
            Rcpp::IntegerVector z = start["z"];
            Rcpp::NumericVector pi = start["pi"];
            Rcpp::NumericVector drift = start["drift"];
            Rcpp::List p_anc = start["p_anc"];
            Rcpp::List tables = start["tables"];
            c.z.assign(z.begin(), z.end());
            c.pi.assign(pi.begin(), pi.end());
            for (int k = 0; k < c.params.num_populations; ++k)
            {
                c.drift[k] = static_cast<float>(drift[k]);
                Rcpp::List by_locus = tables[k];
                for (int l = 0; l < num_loci; ++l)
                {
                    Rcpp::NumericVector table = by_locus[l];
                    c.p[k][l].assign(table.begin(), table.end());
                }
            }
            for (int l = 0; l < num_loci; ++l)
            {
                Rcpp::NumericVector table = p_anc[l];
                c.p_anc[l].assign(table.begin(), table.end());
            }
            c.index_samples_by_population();
        }

        Rcpp::NumericVector lam = start["coi_rate"];
        for (std::size_t g = 0; g < c.mean_coi.size(); ++g)
        {
            c.mean_coi[g] = static_cast<float>(
                lam[g < static_cast<std::size_t>(lam.size()) ? g : 0]);
        }

        if (c.params.co_transmission)
        {
            Rcpp::NumericVector om = start["omega"];
            for (int k = 0; k < c.num_omega_groups(); ++k)
            {
                c.omega[k] = static_cast<float>(om[k]);
            }
            c.psi = static_cast<float>(Rcpp::as<double>(start["psi"]));
            for (int i = 0; i < num_samples; ++i)
            {
                c.r[i] = c.implied_relatedness(i);
            }
            c.calculate_co_transmission_hyper_prior();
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

    void redraw_binary_observations()
    {
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        const int num_samples = static_cast<int>(c.genotyping_data.num_samples);
        std::vector<char> present;
        for (int l = 0; l < num_loci; ++l)
        {
            const int num_alleles = c.genotyping_data.num_alleles[l];
            for (int i = 0; i < num_samples; ++i)
            {
                if (c.genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                const double fn =
                    c.eps_neg[i] * c.params.max_eps_neg / num_alleles;
                const double fp =
                    c.eps_pos[i] * c.params.max_eps_pos / num_alleles;
                present.assign(num_alleles, 0);
                for (const int a : c.latent_genotypes_new[l][i])
                {
                    present[a] = 1;
                }
                auto &called = GenotypingData::observed_alleles[l][i];
                int count = 0;
                for (int a = 0; a < num_alleles; ++a)
                {
                    const double u = c.sampler.sample_unif();
                    called[a] = present[a] ? (u >= fn) : (u < fp);
                    count += called[a];
                }
                c.observed_count_[i * num_loci + l] = count;
            }
        }
        c.initialize_likelihood();
    }

    int num_omega_groups() const { return c.num_omega_groups(); }
    bool has_evenness() const { return c.obs_.has_evenness(); }
    WithinHostEvenness const &evenness() const { return c.obs_.evenness(); }

    Chain &c;
};

// [[Rcpp::export]]
Rcpp::List within_host_nuts_gradient_probe(Rcpp::List args,
                                           int sample_1based = 1,
                                           double eps_fd = 1e-6,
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
Rcpp::List within_host_geweke_probe(Rcpp::List args, int burn, int sweeps,
                                    int thin, Rcpp::List start,
                                    bool redraw_obs = true,
                                    bool prior_only = false)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &chain = mcmc.chains[0];
    if (prior_only)
    {
        chain.set_temp(0.0f);
    }
    WithinHostNutsProbe probe(chain);
    probe.put_exact_start(start);

    const int n_rec = sweeps / thin;
    const int n_samples = static_cast<int>(genotyping_data.num_samples);
    const int n_omega = params.co_transmission ? probe.num_omega_groups() : 0;

    Rcpp::NumericVector mean_coi_out(n_rec);
    Rcpp::NumericVector mean_m_out(n_rec);
    Rcpp::NumericVector mean_b_out(n_rec);
    Rcpp::NumericVector mean_r_out(n_rec);
    Rcpp::NumericVector mean_ecoi_out(n_rec);
    Rcpp::NumericVector mean_ep_out(n_rec);
    Rcpp::NumericVector mean_en_out(n_rec);
    Rcpp::NumericVector psi_out(n_rec);
    Rcpp::NumericMatrix omega_out(n_rec, std::max(1, n_omega));
    Rcpp::NumericVector kappa_mu_out(n_rec);
    Rcpp::NumericVector kappa_sigma_out(n_rec);
    Rcpp::NumericVector mean_log_kappa_out(n_rec);

    int rec = 0;
    for (int step = 0; step < burn + sweeps; ++step)
    {
        mcmc.sweep(chain, step, mcmc.phase_for_step(step),
                   mcmc.split_merge_due(step));
        if (redraw_obs and !params.count_observation)
        {
            probe.redraw_binary_observations();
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
        double sm = 0.0, sb = 0.0, sr = 0.0, se = 0.0, sep = 0.0, sen = 0.0;
        for (int i = 0; i < n_samples; ++i)
        {
            sm += chain.m[i];
            sb += params.co_transmission ? chain.b[i] : 0.0;
            sr += chain.r[i];
            se += chain.sample_law(i).effective_coi();
            sep += chain.eps_pos[i];
            sen += chain.eps_neg[i];
        }
        mean_m_out[rec] = sm / n_samples;
        mean_b_out[rec] = sb / n_samples;
        mean_r_out[rec] = sr / n_samples;
        mean_ecoi_out[rec] = se / n_samples;
        mean_ep_out[rec] = sep / n_samples;
        mean_en_out[rec] = sen / n_samples;
        if (params.co_transmission)
        {
            psi_out[rec] = chain.psi;
            for (int k = 0; k < n_omega; ++k)
            {
                omega_out(rec, k) = chain.omega[k];
            }
        }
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
    if (params.within_host_use_nuts)
    {
        if (params.count_observation)
        {
            for (const auto &st : chain.count_sample_nuts_)
            {
                total_divs += st.divergences;
                total_att += st.attempts;
            }
            for (const auto &st : chain.count_sample_4d_nuts_)
            {
                total_divs += st.divergences;
                total_att += st.attempts;
            }
            total_divs += chain.count_hyper_nuts_.divergences;
            total_att += chain.count_hyper_nuts_.attempts;
        }
        if (params.co_transmission)
        {
            total_divs += chain.cotx_nuts_.divergences;
            total_att += chain.cotx_nuts_.attempts;
        }
    }

    return Rcpp::List::create(
        Rcpp::Named("mean_coi") = mean_coi_out,
        Rcpp::Named("mean_m") = mean_m_out,
        Rcpp::Named("mean_b") = mean_b_out,
        Rcpp::Named("mean_r") = mean_r_out,
        Rcpp::Named("mean_ecoi") = mean_ecoi_out,
        Rcpp::Named("mean_eps_pos") = mean_ep_out,
        Rcpp::Named("mean_eps_neg") = mean_en_out,
        Rcpp::Named("psi") = psi_out, Rcpp::Named("omega") = omega_out,
        Rcpp::Named("kappa_mu") = kappa_mu_out,
        Rcpp::Named("kappa_sigma") = kappa_sigma_out,
        Rcpp::Named("mean_log_kappa") = mean_log_kappa_out,
        Rcpp::Named("nuts_divergences") = static_cast<double>(total_divs),
        Rcpp::Named("nuts_attempts") = static_cast<double>(total_att));
}
