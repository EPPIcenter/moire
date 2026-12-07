#include "chain.h"
#include "genotyping_data.h"
#include "helmert_ilr.h"
#include "math_fast.h"
#include "mcmc.h"
#include "parameters.h"
#include "smc.h"

#include <Rcpp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <string>
#include <vector>

/// Test hook. Scores the joint log density from scratch, recomputing every
/// likelihood and prior term from the chain's state, so the moves' ratios
/// and the running totals can be checked against it. Not part of the
/// sampler.
class ChainProbe
{
   public:
    ChainProbe(Chain &chain) : c(chain) {}

    /// Direct access to Chain's internal F-model NUTS potential functions for
    /// finite-difference gradient and potential-vs-posterior assembly probes.
    Rcpp::List freq_nuts_grad_check(double eps)
    {
        auto fd_check = [&](std::vector<double> const &q0, auto &&eval_fn) {
            const int d = static_cast<int>(q0.size());
            std::vector<double> g_ana(d, 0.0);
            std::vector<double> g_tmp(d, 0.0);
            const double u0 = eval_fn(q0.data(), g_ana.data());
            double max_abs = 0.0;
            double max_rel = 0.0;
            if (!std::isfinite(u0))
            {
                return Rcpp::List::create(
                    Rcpp::Named("dim") = d,
                    Rcpp::Named("max_abs") = NA_REAL,
                    Rcpp::Named("max_rel") = NA_REAL,
                    Rcpp::Named("finite") = false);
            }
            std::vector<double> qp = q0;
            for (int i = 0; i < d; ++i)
            {
                qp[i] = q0[i] + eps;
                const double up = eval_fn(qp.data(), g_tmp.data());
                qp[i] = q0[i] - eps;
                const double um = eval_fn(qp.data(), g_tmp.data());
                qp[i] = q0[i];
                const double fd = (up - um) / (2.0 * eps);
                const double abs_err = std::abs(g_ana[i] - fd);
                const double scale =
                    std::max(1.0, std::max(std::abs(g_ana[i]), std::abs(fd)));
                max_abs = std::max(max_abs, abs_err);
                max_rel = std::max(max_rel, abs_err / scale);
            }
            return Rcpp::List::create(Rcpp::Named("dim") = d,
                                      Rcpp::Named("max_abs") = max_abs,
                                      Rcpp::Named("max_rel") = max_rel,
                                      Rcpp::Named("finite") = true);
        };

        c.index_samples_by_population();
        if (c.params.clone_sharing && c.params.clone_families)
        {
            c.collect_family_members();
        }
        auto &sc = c.freq_nuts_scratch_;
        const int num_pops = c.params.num_populations;
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        sc.tables_d.resize(num_pops);
        sc.grad_tables_d.resize(num_pops);

        // 1. Per-(pop, locus) p potential
        double p_max_abs = 0.0;
        double p_max_rel = 0.0;
        int p_checked = 0;
        for (int pop = 0; pop < num_pops; ++pop)
        {
            if (c.samples_by_population_[pop].empty())
            {
                continue;
            }
            for (int l = 0; l < num_loci; ++l)
            {
                const int k = c.genotyping_data.num_alleles[l];
                c.build_pop_locus_summary(pop, l, sc.single_summary, true);
                for (int other = 0; other < num_pops; ++other)
                {
                    sc.tables_d[other].resize(k);
                    for (int a = 0; a < k; ++a)
                    {
                        sc.tables_d[other][a] = std::exp(c.log_p[other][l][a]);
                    }
                }
                std::vector<double> w0(k - 1);
                helmert_ilr::log_simplex_to_ilr(c.log_p[pop][l].data(), k,
                                                w0.data());
                Rcpp::List r = fd_check(w0, [&](const double *w, double *g) {
                    return c.freq_nuts_p_potential(pop, l, w, g, false);
                });
                p_max_abs = std::max(p_max_abs, Rcpp::as<double>(r["max_abs"]));
                p_max_rel = std::max(p_max_rel, Rcpp::as<double>(r["max_rel"]));
                ++p_checked;
            }
        }
        Rcpp::List out = Rcpp::List::create(
            Rcpp::Named("p") = Rcpp::List::create(
                Rcpp::Named("blocks") = p_checked,
                Rcpp::Named("max_abs") = p_max_abs,
                Rcpp::Named("max_rel") = p_max_rel));

        if (!c.uses_f_model())
        {
            return out;
        }

        sc.pop_occupied.assign(num_pops, 0);
        bool all_occupied = true;
        for (int pop = 0; pop < num_pops; ++pop)
        {
            sc.pop_occupied[pop] =
                c.samples_by_population_[pop].empty() ? 0 : 1;
            if (!sc.pop_occupied[pop])
            {
                all_occupied = false;
            }
        }

        // 2. p_anc potential
        if (c.params.sample_ancestral)
        {
            double anc_abs = 0.0;
            double anc_rel = 0.0;
            for (int l = 0; l < num_loci; ++l)
            {
                const int k = c.genotyping_data.num_alleles[l];
                std::vector<double> w0(k - 1);
                helmert_ilr::log_simplex_to_ilr(c.log_p_anc[l].data(), k,
                                                w0.data());
                Rcpp::List r = fd_check(w0, [&](const double *w, double *g) {
                    return c.freq_nuts_p_anc_potential(l, w, g, false);
                });
                anc_abs = std::max(anc_abs, Rcpp::as<double>(r["max_abs"]));
                anc_rel = std::max(anc_rel, Rcpp::as<double>(r["max_rel"]));
            }
            out["p_anc"] = Rcpp::List::create(Rcpp::Named("max_abs") = anc_abs,
                                              Rcpp::Named("max_rel") = anc_rel);

            // 3. joint_locus potential (when all populations occupied)
            if (all_occupied)
            {
                c.collect_locus_families(sc.locus_families);
                sc.all_summaries.resize(1);
                sc.all_summaries[0].resize(num_pops);
                double jl_abs = 0.0;
                double jl_rel = 0.0;
                for (int l = 0; l < num_loci; ++l)
                {
                    const int k = c.genotyping_data.num_alleles[l];
                    const int d = k - 1;
                    for (int pop = 0; pop < num_pops; ++pop)
                    {
                        c.build_pop_locus_summary(
                            pop, l, sc.all_summaries[0][pop], false);
                    }
                    std::vector<double> q0(
                        static_cast<std::size_t>(1 + num_pops) * d);
                    helmert_ilr::log_simplex_to_ilr(c.log_p_anc[l].data(), k,
                                                    q0.data());
                    for (int pop = 0; pop < num_pops; ++pop)
                    {
                        helmert_ilr::log_simplex_to_ilr(
                            c.log_p[pop][l].data(), k,
                            q0.data() + static_cast<std::size_t>(pop + 1) * d);
                    }
                    Rcpp::List r = fd_check(q0, [&](const double *q, double *g) {
                        return c.freq_nuts_joint_locus_potential(l, q, g, false);
                    });
                    jl_abs = std::max(jl_abs, Rcpp::as<double>(r["max_abs"]));
                    jl_rel = std::max(jl_rel, Rcpp::as<double>(r["max_rel"]));
                }
                out["joint_locus"] =
                    Rcpp::List::create(Rcpp::Named("max_abs") = jl_abs,
                                       Rcpp::Named("max_rel") = jl_rel);
            }
        }

        // 4. drift_centered and drift_nc potentials
        const bool inc_h = c.params.hierarchical_drift;
        const int ddim = num_pops + (inc_h ? 2 : 0);
        const double lo_f = 1e-6;
        const double hi_f = static_cast<double>(c.params.max_population_drift);
        auto blogit = [](double x, double lo, double hi) {
            const double fr = std::clamp((x - lo) / (hi - lo), 1e-12, 1.0 - 1e-12);
            return std::log(fr) - std::log1p(-fr);
        };
        std::vector<double> q_drift(ddim, 0.0);
        for (int pop = 0; pop < num_pops; ++pop)
        {
            q_drift[pop] = sc.pop_occupied[pop]
                               ? blogit(static_cast<double>(c.drift[pop]), lo_f,
                                        hi_f)
                               : 0.25;
        }
        if (inc_h)
        {
            const double kap =
                static_cast<double>(c.drift_a) + static_cast<double>(c.drift_b);
            const double mu = static_cast<double>(c.drift_a) / kap;
            q_drift[num_pops] = blogit(mu, 1e-3, 1.0 - 1e-3);
            q_drift[num_pops + 1] = std::log(std::max(kap - 1e-3, 1e-12));
        }
        out["drift_centered"] =
            fd_check(q_drift, [&](const double *q, double *g) {
                return c.freq_nuts_drift_centered_potential(q, g, inc_h);
            });

        // Prepare non-centered summaries and residuals.
        c.collect_locus_families(sc.locus_families);
        sc.all_summaries.resize(num_loci);
        sc.nc_w_anc.resize(num_loci);
        sc.nc_u.resize(num_pops);
        for (int pop = 0; pop < num_pops; ++pop)
        {
            sc.nc_u[pop].resize(num_loci);
        }
        for (int l = 0; l < num_loci; ++l)
        {
            const int k = c.genotyping_data.num_alleles[l];
            const int d = k - 1;
            sc.all_summaries[l].resize(num_pops);
            sc.nc_w_anc[l].resize(d);
            helmert_ilr::log_simplex_to_ilr(c.log_p_anc[l].data(), k,
                                            sc.nc_w_anc[l].data());
            for (int pop = 0; pop < num_pops; ++pop)
            {
                if (!sc.pop_occupied[pop])
                {
                    continue;
                }
                c.build_pop_locus_summary(pop, l, sc.all_summaries[l][pop],
                                          false);
                sc.nc_u[pop][l].resize(d);
                helmert_ilr::log_simplex_to_ilr(c.log_p[pop][l].data(), k,
                                                sc.nc_u[pop][l].data());
                const double inv_sf =
                    1.0 / std::sqrt(static_cast<double>(c.drift[pop]));
                for (int j = 0; j < d; ++j)
                {
                    sc.nc_u[pop][l][j] =
                        (sc.nc_u[pop][l][j] - sc.nc_w_anc[l][j]) * inv_sf;
                }
            }
        }
        out["drift_nc"] = fd_check(q_drift, [&](const double *q, double *g) {
            return c.freq_nuts_drift_nc_potential(q, g, inc_h, false);
        });

        if (inc_h)
        {
            std::vector<double> zh = {q_drift[num_pops], q_drift[num_pops + 1]};
            out["drift_hyper"] = fd_check(zh, [&](const double *z, double *g) {
                return c.freq_nuts_drift_hyper_potential(z, g);
            });
        }
        return out;
    }

    /// Potential-vs-posterior assembly probe: verifies
    ///   U(q1) - U(q2) == -[(temp * llik + prior + log_jac)(q1)
    ///                      - (temp * llik + prior + log_jac)(q2)]
    /// against ChainProbe::fresh across p, p_anc, joint_locus, drift_centered,
    /// drift_nc, and drift_hyper.
    Rcpp::List freq_nuts_potential_check()
    {
        c.index_samples_by_population();
        if (c.params.clone_sharing && c.params.clone_families)
        {
            c.collect_family_members();
        }
        auto &sc = c.freq_nuts_scratch_;
        const int num_pops = c.params.num_populations;
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        sc.tables_d.resize(num_pops);
        sc.grad_tables_d.resize(num_pops);

        auto sig = [](double z) {
            return z >= 0.0 ? 1.0 / (1.0 + std::exp(-z))
                            : std::exp(z) / (1.0 + std::exp(z));
        };
        auto lsig = [](double z) {
            return z >= 0.0 ? -std::log1p(std::exp(-z))
                            : z - std::log1p(std::exp(z));
        };
        auto blogit = [](double x, double lo, double hi) {
            const double fr = std::clamp((x - lo) / (hi - lo), 1e-12, 1.0 - 1e-12);
            return std::log(fr) - std::log1p(-fr);
        };

        // 1. p potential vs fresh posterior
        double p_max_err = 0.0;
        for (int pop = 0; pop < num_pops; ++pop)
        {
            if (c.samples_by_population_[pop].empty())
            {
                continue;
            }
            for (int l = 0; l < num_loci; ++l)
            {
                const int k = c.genotyping_data.num_alleles[l];
                const int d = k - 1;
                c.build_pop_locus_summary(pop, l, sc.single_summary, true);
                for (int other = 0; other < num_pops; ++other)
                {
                    sc.tables_d[other].resize(k);
                    for (int a = 0; a < k; ++a)
                    {
                        sc.tables_d[other][a] = std::exp(c.log_p[other][l][a]);
                    }
                }
                std::vector<double> w1(d), w2(d), g(d), lp1(k), lp2(k);
                helmert_ilr::log_simplex_to_ilr(c.log_p[pop][l].data(), k,
                                                w1.data());
                for (int j = 0; j < d; ++j)
                {
                    w2[j] = w1[j] + 0.08 * ((j % 2 == 0) ? 1.0 : -1.0);
                }
                const double slp1 =
                    helmert_ilr::ilr_to_log_simplex(w1.data(), k, lp1.data());
                const double slp2 =
                    helmert_ilr::ilr_to_log_simplex(w2.data(), k, lp2.data());
                const double u1 = c.freq_nuts_p_potential(pop, l, w1.data(), g.data(), false);
                const double u2 = c.freq_nuts_p_potential(pop, l, w2.data(), g.data(), false);

                Chain c1 = c;
                Chain c2 = c;
                c1.log_p[pop][l] = lp1;
                c2.log_p[pop][l] = lp2;
                c1.sync_p_locus_from_log_p(pop, l);
                c2.sync_p_locus_from_log_p(pop, l);
                const double f1 = fresh(c1) + helmert_ilr::ilr_log_det_jacobian(slp1, k);
                const double f2 = fresh(c2) + helmert_ilr::ilr_log_det_jacobian(slp2, k);
                p_max_err = std::max(p_max_err, std::abs((u1 - u2) + (f1 - f2)));
            }
        }
        Rcpp::List out = Rcpp::List::create(Rcpp::Named("p_err") = p_max_err);
        if (!c.uses_f_model())
        {
            return out;
        }

        sc.pop_occupied.assign(num_pops, 0);
        bool all_occupied = true;
        for (int pop = 0; pop < num_pops; ++pop)
        {
            sc.pop_occupied[pop] = c.samples_by_population_[pop].empty() ? 0 : 1;
            if (!sc.pop_occupied[pop])
            {
                all_occupied = false;
            }
        }

        // 2. p_anc potential vs fresh posterior (checked when all pops occupied
        //    so ChainProbe::fresh includes the exact same populations).
        if (c.params.sample_ancestral && all_occupied)
        {
            double anc_err = 0.0;
            double jl_err = 0.0;
            c.collect_locus_families(sc.locus_families);
            sc.all_summaries.resize(1);
            sc.all_summaries[0].resize(num_pops);
            for (int l = 0; l < num_loci; ++l)
            {
                const int k = c.genotyping_data.num_alleles[l];
                const int d = k - 1;
                std::vector<double> w1(d), w2(d), g(d), lp1(k), lp2(k);
                helmert_ilr::log_simplex_to_ilr(c.log_p_anc[l].data(), k,
                                                w1.data());
                for (int j = 0; j < d; ++j)
                {
                    w2[j] = w1[j] + 0.06 * ((j % 2 == 0) ? 1.0 : -1.0);
                }
                const double sl1 =
                    helmert_ilr::ilr_to_log_simplex(w1.data(), k, lp1.data());
                const double sl2 =
                    helmert_ilr::ilr_to_log_simplex(w2.data(), k, lp2.data());
                const double u1 = c.freq_nuts_p_anc_potential(l, w1.data(), g.data(), true);
                const double u2 = c.freq_nuts_p_anc_potential(l, w2.data(), g.data(), true);
                Chain c1 = c;
                Chain c2 = c;
                c1.log_p_anc[l] = lp1;
                c2.log_p_anc[l] = lp2;
                c1.sync_p_anc_locus_from_log_p_anc(l);
                c2.sync_p_anc_locus_from_log_p_anc(l);
                const double f1 = fresh(c1) + helmert_ilr::ilr_log_det_jacobian(sl1, k);
                const double f2 = fresh(c2) + helmert_ilr::ilr_log_det_jacobian(sl2, k);
                anc_err = std::max(anc_err, std::abs((u1 - u2) + (f1 - f2)));

                // Joint locus (w_anc, w_0..w_{K-1})
                for (int pop = 0; pop < num_pops; ++pop)
                {
                    c.build_pop_locus_summary(pop, l, sc.all_summaries[0][pop], false);
                }
                const int jdim = (1 + num_pops) * d;
                std::vector<double> q1(jdim), q2(jdim), gj(jdim);
                helmert_ilr::log_simplex_to_ilr(c.log_p_anc[l].data(), k,
                                                q1.data());
                for (int pop = 0; pop < num_pops; ++pop)
                {
                    helmert_ilr::log_simplex_to_ilr(
                        c.log_p[pop][l].data(), k,
                        q1.data() + static_cast<std::size_t>(pop + 1) * d);
                }
                for (int i = 0; i < jdim; ++i)
                {
                    q2[i] = q1[i] + 0.05 * ((i % 2 == 0) ? 1.0 : -1.0);
                }
                const double uj1 = c.freq_nuts_joint_locus_potential(l, q1.data(), gj.data(), false);
                const double uj2 = c.freq_nuts_joint_locus_potential(l, q2.data(), gj.data(), false);
                Chain jc1 = c;
                Chain jc2 = c;
                double jac1 = 0.0;
                double jac2 = 0.0;
                jac1 += helmert_ilr::ilr_log_det_jacobian(
                    helmert_ilr::ilr_to_log_simplex(q1.data(), k,
                                                    jc1.log_p_anc[l].data()),
                    k);
                jac2 += helmert_ilr::ilr_log_det_jacobian(
                    helmert_ilr::ilr_to_log_simplex(q2.data(), k,
                                                    jc2.log_p_anc[l].data()),
                    k);
                jc1.sync_p_anc_locus_from_log_p_anc(l);
                jc2.sync_p_anc_locus_from_log_p_anc(l);
                for (int pop = 0; pop < num_pops; ++pop)
                {
                    jac1 += helmert_ilr::ilr_log_det_jacobian(
                        helmert_ilr::ilr_to_log_simplex(
                            q1.data() + static_cast<std::size_t>(pop + 1) * d, k,
                            jc1.log_p[pop][l].data()),
                        k);
                    jac2 += helmert_ilr::ilr_log_det_jacobian(
                        helmert_ilr::ilr_to_log_simplex(
                            q2.data() + static_cast<std::size_t>(pop + 1) * d, k,
                            jc2.log_p[pop][l].data()),
                        k);
                    jc1.sync_p_locus_from_log_p(pop, l);
                    jc2.sync_p_locus_from_log_p(pop, l);
                }
                const double jf1 = fresh(jc1) + jac1;
                const double jf2 = fresh(jc2) + jac2;
                jl_err = std::max(jl_err, std::abs((uj1 - uj2) + (jf1 - jf2)));
            }
            out["p_anc_err"] = anc_err;
            out["joint_locus_err"] = jl_err;
        }

        // 3. drift_centered, drift_nc, and drift_hyper vs fresh posterior
        if (all_occupied)
        {
            const bool inc_h = c.params.hierarchical_drift;
            const int ddim = num_pops + (inc_h ? 2 : 0);
            const double lo_f = 1e-6;
            const double hi_f = static_cast<double>(c.params.max_population_drift);
            const double span_f = hi_f - lo_f;
            const double span_mu = (1.0 - 1e-3) - 1e-3;
            std::vector<double> q1(ddim), q2(ddim), gd(ddim);
            for (int pop = 0; pop < num_pops; ++pop)
            {
                q1[pop] = blogit(static_cast<double>(c.drift[pop]), lo_f, hi_f);
                q2[pop] = q1[pop] + 0.12 * ((pop % 2 == 0) ? 1.0 : -1.0);
            }
            if (inc_h)
            {
                const double kap =
                    static_cast<double>(c.drift_a) + static_cast<double>(c.drift_b);
                const double mu = static_cast<double>(c.drift_a) / kap;
                q1[num_pops] = blogit(mu, 1e-3, 1.0 - 1e-3);
                q1[num_pops + 1] = std::log(std::max(kap - 1e-3, 1e-12));
                q2[num_pops] = q1[num_pops] + 0.10;
                q2[num_pops + 1] = q1[num_pops + 1] - 0.10;
            }
            const double uc1 =
                c.freq_nuts_drift_centered_potential(q1.data(), gd.data(), inc_h);
            const double uc2 =
                c.freq_nuts_drift_centered_potential(q2.data(), gd.data(), inc_h);
            auto apply_drift_centered = [&](std::vector<double> const &qv, double &log_jac) {
                Chain cp = c;
                log_jac = 0.0;
                for (int pop = 0; pop < num_pops; ++pop)
                {
                    cp.drift[pop] = static_cast<float>(lo_f + span_f * sig(qv[pop]));
                    log_jac += std::log(span_f) + lsig(qv[pop]) + lsig(-qv[pop]);
                }
                if (inc_h)
                {
                    const double mu = 1e-3 + span_mu * sig(qv[num_pops]);
                    const double kap = 1e-3 + std::exp(qv[num_pops + 1]);
                    cp.drift_a = static_cast<float>(mu * kap);
                    cp.drift_b = static_cast<float>((1.0 - mu) * kap);
                    log_jac += std::log(span_mu) + lsig(qv[num_pops]) +
                               lsig(-qv[num_pops]) + qv[num_pops + 1];
                }
                return fresh(cp);
            };
            double lj1 = 0.0, lj2 = 0.0;
            const double fc1 = apply_drift_centered(q1, lj1) + lj1;
            const double fc2 = apply_drift_centered(q2, lj2) + lj2;
            out["drift_centered_err"] = std::abs((uc1 - uc2) + (fc1 - fc2));

            // Non-centered drift-and-table
            c.collect_locus_families(sc.locus_families);
            sc.all_summaries.resize(num_loci);
            sc.nc_w_anc.resize(num_loci);
            sc.nc_u.resize(num_pops);
            int total_ilr_dim = 0;
            for (int pop = 0; pop < num_pops; ++pop)
            {
                sc.nc_u[pop].resize(num_loci);
            }
            for (int l = 0; l < num_loci; ++l)
            {
                const int k = c.genotyping_data.num_alleles[l];
                const int d = k - 1;
                total_ilr_dim += d;
                sc.all_summaries[l].resize(num_pops);
                sc.nc_w_anc[l].resize(d);
                helmert_ilr::log_simplex_to_ilr(c.log_p_anc[l].data(), k,
                                                sc.nc_w_anc[l].data());
                for (int pop = 0; pop < num_pops; ++pop)
                {
                    c.build_pop_locus_summary(pop, l, sc.all_summaries[l][pop],
                                              false);
                    sc.nc_u[pop][l].resize(d);
                    helmert_ilr::log_simplex_to_ilr(c.log_p[pop][l].data(), k,
                                                    sc.nc_u[pop][l].data());
                    const double inv_sf =
                        1.0 / std::sqrt(static_cast<double>(c.drift[pop]));
                    for (int j = 0; j < d; ++j)
                    {
                        sc.nc_u[pop][l][j] =
                            (sc.nc_u[pop][l][j] - sc.nc_w_anc[l][j]) * inv_sf;
                    }
                }
            }
            const double unc1 =
                c.freq_nuts_drift_nc_potential(q1.data(), gd.data(), inc_h, false);
            const double unc2 =
                c.freq_nuts_drift_nc_potential(q2.data(), gd.data(), inc_h, false);
            auto apply_drift_nc = [&](std::vector<double> const &qv, double &log_jac) {
                Chain cp = c;
                log_jac = 0.0;
                for (int pop = 0; pop < num_pops; ++pop)
                {
                    const double fk = lo_f + span_f * sig(qv[pop]);
                    const double sf = std::sqrt(fk);
                    cp.drift[pop] = static_cast<float>(fk);
                    log_jac += std::log(span_f) + lsig(qv[pop]) + lsig(-qv[pop]) +
                               0.5 * total_ilr_dim * std::log(fk);
                    for (int l = 0; l < num_loci; ++l)
                    {
                        const int k = c.genotyping_data.num_alleles[l];
                        const int d = k - 1;
                        std::vector<double> wl(d);
                        for (int j = 0; j < d; ++j)
                        {
                            wl[j] = sc.nc_w_anc[l][j] + sf * sc.nc_u[pop][l][j];
                        }
                        const double slp = helmert_ilr::ilr_to_log_simplex(
                            wl.data(), k, cp.log_p[pop][l].data());
                        cp.sync_p_locus_from_log_p(pop, l);
                        log_jac += helmert_ilr::ilr_log_det_jacobian(slp, k);
                    }
                }
                if (inc_h)
                {
                    const double mu = 1e-3 + span_mu * sig(qv[num_pops]);
                    const double kap = 1e-3 + std::exp(qv[num_pops + 1]);
                    cp.drift_a = static_cast<float>(mu * kap);
                    cp.drift_b = static_cast<float>((1.0 - mu) * kap);
                    log_jac += std::log(span_mu) + lsig(qv[num_pops]) +
                               lsig(-qv[num_pops]) + qv[num_pops + 1];
                }
                return fresh(cp);
            };
            double nj1 = 0.0, nj2 = 0.0;
            const double fn1 = apply_drift_nc(q1, nj1) + nj1;
            const double fn2 = apply_drift_nc(q2, nj2) + nj2;
            out["drift_nc_err"] = std::abs((unc1 - unc2) + (fn1 - fn2));

            if (inc_h)
            {
                std::vector<double> zh1 = {q1[num_pops], q1[num_pops + 1]};
                std::vector<double> zh2 = {q2[num_pops], q2[num_pops + 1]};
                std::vector<double> gh(2);
                const double uh1 = c.freq_nuts_drift_hyper_potential(zh1.data(), gh.data());
                const double uh2 = c.freq_nuts_drift_hyper_potential(zh2.data(), gh.data());
                auto apply_h = [&](std::vector<double> const &zv, double &lj) {
                    Chain cp = c;
                    const double mu = 1e-3 + span_mu * sig(zv[0]);
                    const double kap = 1e-3 + std::exp(zv[1]);
                    cp.drift_a = static_cast<float>(mu * kap);
                    cp.drift_b = static_cast<float>((1.0 - mu) * kap);
                    lj = std::log(span_mu) + lsig(zv[0]) + lsig(-zv[0]) + zv[1];
                    return fresh(cp);
                };
                double hj1 = 0.0, hj2 = 0.0;
                const double fh1 = apply_h(zh1, hj1) + hj1;
                const double fh2 = apply_h(zh2, hj2) + hj2;
                out["drift_hyper_err"] = std::abs((uh1 - uh2) + (fh1 - fh2));
            }
        }
        return out;
    }

    /// Chain::mh_reject, which is private, with the sampler reseeded first.
    bool mh_reject(std::uint32_t seed, double log_ratio)
    {
        c.sampler.eng.seed(seed);
        return c.mh_reject(log_ratio);
    }

    /// A copy of the chain with every likelihood and prior term recomputed
    /// from its state.
    static Chain rescored(Chain copy)
    {
        copy.sync_linear_from_log();
        copy.index_samples_by_population();
        copy.calculate_co_transmission_hyper_prior();
        copy.calculate_drift_hyper_prior();
        copy.initialize_likelihood();
        return copy;
    }

    /// The tempered likelihood (each sample's at its temperature) plus the
    /// prior, with every term recomputed. The likelihood is summed here
    /// term by term, each transmission part at its sample's temperature and
    /// each observation part at it too, or at 1 with transmission
    /// tempering, so that it does not lean on the totals the moves keep.
    static double fresh(Chain copy)
    {
        Chain r = rescored(std::move(copy));
        double llik = 0.0;
        for (int i = 0; i < static_cast<int>(r.genotyping_data.num_samples); ++i)
        {
            const double w_tx = r.tx_temp();
            const double w_obs = r.obs_temp();
            for (int l = 0; l < static_cast<int>(r.genotyping_data.num_loci); ++l)
            {
                if (r.genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                const double tx = r.sample_transmission(
                    i, l, r.frequency_table(i, l), &r.log_frequency_table(i, l));
                const double obs =
                    r.obs_log_likelihood(i, l, r.latent_genotypes_new[l][i]);
                llik += r.temper_obs_only()
                            ? (tx + (w_obs == 0.0 ? 0.0 : w_obs * obs))
                            : w_tx * (tx + obs);
            }
            if (!r.biomass_capture_llik_new.empty())
            {
                const double cap =
                    static_cast<double>(r.biomass_capture_llik_new[i]);
                llik += (w_obs == 0.0 ? 0.0 : w_obs * cap);
            }
        }
        return llik + r.prior;
    }

    double fresh_current() const { return fresh(c); }

    double fresh_with_label(int i, int k) const
    {
        Chain copy = c;
        copy.z[i] = k;
        return fresh(std::move(copy));
    }

    /// Samples carrying at least one shared clone.
    int carriers() const
    {
        int res = 0;
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            res += c.carried_count(i) > 0 ? 1 : 0;
        }
        return res;
    }

    /// The running totals the moves maintain, against the fresh joint.
    double drift_from_fresh() const
    {
        return std::abs(c.accepted_tempered_llik() + c.prior - fresh_current());
    }

    /// Largest error of the Metropolized label move's log ratio over every
    /// sample and every other label.
    double mh_ratio_error()
    {
        const double base = fresh_current();
        double err = 0.0;
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            // Carriers move only with their clone group.
            if (c.carried_count(i) > 0)
            {
                continue;
            }
            const int k = c.z[i];
            for (int k_new = 0; k_new < c.params.num_populations; ++k_new)
            {
                if (k_new == k)
                {
                    continue;
                }
                // The joint carries log pi[z_i]; the move's ratio does not,
                // pi being its proposal.
                const double exact = fresh_with_label(i, k_new) - base -
                                     (c.log_pi[k_new] - c.log_pi[k]);
                err = std::max(err, std::abs(c.label_mh_log_ratio(i, k_new) - exact));
            }
        }
        return err;
    }

    /// Largest error of the Gibbs pass's memberships against each sample's
    /// exact label conditional. Labels are independent given pi and the
    /// tables, so the conditional each sample was drawn from is the one at
    /// the state the pass leaves.
    double gibbs_membership_error()
    {
        set_label_kernel(true);
        c.update_z(1, false);
        const int num_populations = c.params.num_populations;
        std::vector<double> lw(num_populations);
        double err = 0.0;
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            if (c.carried_count(i) > 0)
            {
                continue;
            }
            for (int k = 0; k < num_populations; ++k)
            {
                lw[k] = fresh_with_label(i, k);
            }
            const double mx = *std::max_element(lw.begin(), lw.end());
            double total = 0.0;
            for (const double v : lw)
            {
                total += std::exp(v - mx);
            }
            for (int k = 0; k < num_populations; ++k)
            {
                const double exact = std::exp(lw[k] - mx) / total;
                err = std::max(err, std::abs(exact - c.membership[i][k]));
            }
        }
        return err;
    }

    /// Whether every clone's carriers share its population.
    bool carriers_share_labels() const
    {
        for (std::size_t i = 0; i < c.carried_clones.size(); ++i)
        {
            for (const int k : c.carried_clones[i])
            {
                if (c.clones_[k].population != c.z[i])
                {
                    return false;
                }
            }
        }
        return true;
    }

    /// Whether every live clone has an in-range population (origin) and every
    /// clone family's clones share one population matching `families_[g].population`.
    bool families_share_population() const
    {
        const int num_pops = static_cast<int>(c.p.size());
        std::vector<int> population(c.families_.size(), Chain::no_population);
        for (std::size_t k = 0; k < c.clones_.size(); ++k)
        {
            const auto &meta = c.clones_[k];
            if (meta.is_live() and
                (meta.population < 0 or meta.population >= num_pops))
            {
                return false;
            }
            const int g = meta.family;
            if (g == Chain::no_family)
            {
                continue;
            }
            int &pop = population[g];
            if (pop != Chain::no_population and pop != meta.population)
            {
                return false;
            }
            pop = meta.population;
        }
        for (std::size_t g = 0; g < c.families_.size(); ++g)
        {
            if (c.families_[g].is_live() and
                c.families_[g].population != population[g])
            {
                return false;
            }
        }
        return true;
    }

    /// Whether every clone's descent level is in range (and at full_member_descent
    /// whenever descent shares are off or families are held).
    bool descent_ok() const
    {
        for (const auto &meta : c.clones_)
        {
            if (!meta.is_live())
            {
                continue;
            }
            if (!c.descent_active() or c.families_held())
            {
                if (meta.descent != Chain::full_member_descent)
                {
                    return false;
                }
            }
            else if (meta.descent < Chain::full_member_descent or
                     meta.descent > c.descent_levels())
            {
                return false;
            }
        }
        return true;
    }

    /// log of the joint with clone group g in population k, its founders
    /// summed out by enumerating every allele at each locus. The joint
    /// factorises over loci given the labels, so one locus at a time.
    double fresh_group_marginal(Chain::CloneGroup const &g, int k) const
    {
        Chain copy = c;
        for (const int i : g.samples)
        {
            copy.z[i] = k;
        }
        const double base = fresh(copy);
        double res = base;
        const int num_clones = static_cast<int>(g.clones.size());
        for (int l = 0; l < static_cast<int>(c.genotyping_data.num_loci); ++l)
        {
            const int num_alleles = c.genotyping_data.num_alleles[l];
            int configurations = 1;
            for (int q = 0; q < num_clones; ++q)
            {
                configurations *= num_alleles;
            }
            std::vector<double> vals(configurations);
            for (int t = 0; t < configurations; ++t)
            {
                int rem = t;
                for (int q = 0; q < num_clones; ++q)
                {
                    copy.clone_founders[g.clones[q]][l] = rem % num_alleles;
                    rem /= num_alleles;
                }
                vals[t] = fresh(copy);
            }
            for (int q = 0; q < num_clones; ++q)
            {
                copy.clone_founders[g.clones[q]][l] = c.clone_founders[g.clones[q]][l];
            }
            const double mx = *std::max_element(vals.begin(), vals.end());
            double total = 0.0;
            for (const double v : vals)
            {
                total += std::exp(v - mx);
            }
            res += mx + std::log(total) - base;
        }
        return res;
    }

    /// log of the joint with clone group g in population k, its founders
    /// as they are and the group tables summed out.
    double fresh_group_given_founders(Chain::CloneGroup const &g, int k) const
    {
        Chain copy = c;
        copy.urn_law.held = false;
        for (const int i : g.samples)
        {
            copy.z[i] = k;
        }
        return fresh(std::move(copy));
    }

    /// Largest error of the clone-group move's conditionals over
    /// populations against the joint with the founders summed out, over
    /// the groups small enough to enumerate. Groups are independent given
    /// the weights and tables, so each conditional is the one at the state
    /// the pass leaves. With families the move's conditional is the
    /// population's given the founders it leaves, with the group tables
    /// summed out, and every group is checked.
    double group_membership_error(int &checked)
    {
        constexpr int max_enumerated = 64;
        const bool families = c.params.clone_families;
        c.update_clone_groups(1);
        const int num_populations = c.params.num_populations;
        std::vector<double> lw(num_populations);
        double err = 0.0;
        checked = 0;
        for (std::size_t g = 0; g < c.clone_groups_seen_.size(); ++g)
        {
            auto const &group = c.clone_groups_seen_[g];
            const auto &probs = c.clone_group_probs_[g];
            const bool fixed_founders =
                families or
                (g < c.clone_group_fixed_founders_.size() and
                 c.clone_group_fixed_founders_[g] != 0);
            int size = 1;
            for (std::size_t q = 0; q < group.clones.size() and size <= max_enumerated; ++q)
            {
                size *= *std::max_element(c.genotyping_data.num_alleles.begin(),
                                          c.genotyping_data.num_alleles.end());
            }
            if (probs.empty() or (!fixed_founders and size > max_enumerated))
            {
                continue;
            }
            ++checked;
            for (int k = 0; k < num_populations; ++k)
            {
                lw[k] = fixed_founders ? fresh_group_given_founders(group, k)
                                       : fresh_group_marginal(group, k);
            }
            const double mx = *std::max_element(lw.begin(), lw.end());
            double total = 0.0;
            for (const double v : lw)
            {
                total += std::exp(v - mx);
            }
            for (int k = 0; k < num_populations; ++k)
            {
                err = std::max(err, std::abs(std::exp(lw[k] - mx) / total - probs[k]));
            }
        }
        return err;
    }

    void run_mh_pass()
    {
        set_label_kernel(false);
        c.update_z(1, false);
    }

    /// Split-merge attempts, with the running totals checked after each.
    /// Returns the largest discrepancy.
    double split_merge_drift(int attempts)
    {
        double err = 0.0;
        for (int t = 0; t < attempts; ++t)
        {
            c.update_split_merge(t);
            err = std::max(err, drift_from_fresh());
        }
        return err;
    }

    /// Between moves every cached term must equal its fresh rescore (no
    /// stale entry left by a move that forgot to rescore something), and
    /// every saved copy must equal its live one (no rejected move left half
    /// rolled back). resync_totals() only rebuilds the sums, so neither is
    /// caught by the running-total checks above.
    struct StateError
    {
        double fresh = 0.0;  // live terms against a fresh rescore
        double saved = 0.0;  // saved copies against the live ones
        std::string fresh_field;
        std::string saved_field;

        void add_fresh(const char *field, double err)
        {
            if (err > fresh)
            {
                fresh = err;
                fresh_field = field;
            }
        }
        void add_saved(const char *field, double err)
        {
            if (err > saved)
            {
                saved = err;
                saved_field = field;
            }
        }
    };

    StateError state_error() const
    {
        const Chain r = rescored(c);
        StateError e;
        const auto both = [&](const char *field, auto const &live,
                              auto const &saved, auto const &rescore) {
            e.add_fresh(field, diff(live, rescore));
            e.add_saved(field, diff(saved, live));
        };
        both("genotyping_llik", c.genotyping_llik_new, c.genotyping_llik_old, r.genotyping_llik_new);
        both("genotyping_tx_part", c.genotyping_tx_part_new, c.genotyping_tx_part_old,
             r.genotyping_tx_part_new);
        both("genotyping_obs_part", c.genotyping_obs_part_new, c.genotyping_obs_part_old,
             r.genotyping_obs_part_new);
        both("eps_neg_prior", c.eps_neg_prior_new, c.eps_neg_prior_old, r.eps_neg_prior_new);
        both("eps_pos_prior", c.eps_pos_prior_new, c.eps_pos_prior_old, r.eps_pos_prior_new);
        both("kappa_prior", c.kappa_prior_new, c.kappa_prior_old, r.kappa_prior_new);
        if (c.obs_.has_biomass())
        {
            both("biomass_prior", c.biomass_prior_new, c.biomass_prior_old,
                 r.biomass_prior_new);
            if (!c.biomass_capture_llik_new.empty())
            {
                both("biomass_capture_llik", c.biomass_capture_llik_new,
                     c.biomass_capture_llik_old, r.biomass_capture_llik_new);
            }
        }
        both("coi_prior", c.coi_prior_new, c.coi_prior_old, r.coi_prior_new);
        both("relatedness_prior", c.relatedness_prior_new, c.relatedness_prior_old, r.relatedness_prior_new);
        both("mean_coi_hyper_prior", c.mean_coi_hyper_prior_new, c.mean_coi_hyper_prior_old,
             r.mean_coi_hyper_prior_new);
        both("population_prior", c.population_prior_new, c.population_prior_old, r.population_prior_new);
        if (c.uses_f_model())
        {
            both("drift_prior", c.drift_prior_new, c.drift_prior_old, r.drift_prior_new);
            both("p_prior", c.p_prior_new, c.p_prior_old, r.p_prior_new);
        }
        if (c.params.site_field)
        {
            e.add_fresh("site_field_prior",
                        diff(c.site_field_prior_, r.site_field_prior_));
            e.add_fresh("site_field_term",
                        diff(c.site_field_.term, r.site_field_.term));
            e.add_fresh("site_field_quad",
                        diff(c.site_field_.quad, r.site_field_.quad));
        }
        e.add_fresh("drift_hyper_prior",
                    diff(c.drift_hyper_prior_new, r.drift_hyper_prior_new));
        e.add_fresh("co_transmission_hyper_prior",
                    diff(c.co_transmission_hyper_prior_, r.co_transmission_hyper_prior_));
        if (c.params.clone_sharing)
        {
            both("clone_slot_prior", c.clone_slot_prior_new, c.clone_slot_prior_old,
                 r.clone_slot_prior_new);
            both("founder_prior", c.founder_prior_new, c.founder_prior_old,
                 r.founder_prior_new);
            e.add_fresh("clone_hyper_prior",
                        diff(c.clone_hyper_prior_, r.clone_hyper_prior_));
            bool carriers_ok = c.clones_.size() == c.clone_founders.size() and
                               c.clones_.size() == r.clones_.size();
            for (std::size_t k = 0; carriers_ok and k < c.clones_.size(); ++k)
            {
                carriers_ok = c.clones_[k].carriers == r.clones_[k].carriers;
            }
            e.add_fresh("clone_carriers", mismatch(carriers_ok));
            e.add_fresh("clone_population",
                        mismatch(c.params.free_origin ? families_share_population()
                                                      : carriers_share_labels()));
            // A filled clone slot is one of the m strains, and a sample
            // holds a clone at most once.
            bool slots_ok = true;
            for (std::size_t i = 0; i < c.carried_clones.size(); ++i)
            {
                auto ids = c.carried_clones[i];
                std::sort(ids.begin(), ids.end());
                slots_ok = slots_ok and
                           static_cast<int>(ids.size()) <=
                               std::min(c.m[i], c.params.max_shared_clones) and
                           std::adjacent_find(ids.begin(), ids.end()) == ids.end();
            }
            e.add_fresh("carried_clones", mismatch(slots_ok));
        }
        if (c.params.clone_families)
        {
            // Every clone in the family process is in a family and no other
            // clone is, or no clone at all while families are held, and the
            // family counts are the recount.
            bool families_ok = c.clones_.size() == c.clone_founders.size();
            for (std::size_t k = 0; families_ok and k < c.clones_.size(); ++k)
            {
                const bool in_one = c.families_active() and
                                    c.clone_joins_families(static_cast<int>(k));
                families_ok = in_one
                                  ? c.clones_[k].family >= 0 and
                                        c.clones_[k].family <
                                            static_cast<int>(c.families_.size())
                                  : c.clones_[k].family == Chain::no_family;
            }
            bool family_counts_ok =
                families_ok and c.families_.size() == r.families_.size();
            for (std::size_t g = 0; family_counts_ok and g < c.families_.size(); ++g)
            {
                family_counts_ok = c.families_[g].clones == r.families_[g].clones;
            }
            e.add_fresh("clone_family", mismatch(families_ok));
            e.add_fresh("family_population",
                        mismatch(families_ok and families_share_population()));
            e.add_fresh("family_clones", mismatch(family_counts_ok));
            // The group tables live only inside the group-label move, and the
            // family predictive cache only inside a FamilyPredictiveScope.
            e.add_fresh("group_tables", mismatch(!c.urn_law.held));
            e.add_fresh("family_predictives", mismatch(!c.family_predictives_open_));
            if (c.outcross_active())
            {
                e.add_fresh("clone_outcross", mismatch(families_ok and outcross_ok()));
            }
            e.add_fresh("clone_outsider", mismatch(outsiders_ok()));
            e.add_fresh("clone_descent", mismatch(descent_ok()));
            e.add_fresh("family_likeness", mismatch(likeness_ok()));
            e.add_fresh("clone_side", mismatch(sides_ok()));
        }
        // The moves keep each population's members in no particular order.
        auto members = c.samples_by_population_;
        for (auto &m : members)
        {
            std::sort(m.begin(), m.end());
        }
        e.add_fresh("samples_by_population", mismatch(members == r.samples_by_population_));
        e.add_saved("latent_genotypes",
                    mismatch(c.latent_genotypes_old == c.latent_genotypes_new));
        // Log-simplex canonical state and linear float-view sync invariants.
        constexpr double log_norm_tol = 1e-12;
        bool log_p_ok = c.log_p.size() == c.p.size();
        for (std::size_t pop = 0; log_p_ok && pop < c.log_p.size(); ++pop)
        {
            log_p_ok = c.log_p[pop].size() == c.p[pop].size();
            for (std::size_t l = 0; log_p_ok && l < c.log_p[pop].size(); ++l)
            {
                auto const &lp = c.log_p[pop][l];
                auto const &lin = c.p[pop][l];
                log_p_ok = lp.size() == lin.size() && !lp.empty();
                if (!log_p_ok)
                {
                    break;
                }
                const double lse = math_fast::log_sum_exp(lp.data(), lp.size());
                log_p_ok = std::isfinite(lse) && std::abs(lse) <= log_norm_tol;
                for (std::size_t a = 0; log_p_ok && a < lp.size(); ++a)
                {
                    const bool entry_ok =
                        c.params.fixed_site_freqs
                            ? (!std::isnan(lp[a]) && lp[a] <= 1e-9)
                            : std::isfinite(lp[a]);
                    log_p_ok = entry_ok &&
                               lin[a] == static_cast<float>(std::exp(lp[a]));
                }
            }
        }
        e.add_fresh("log_p_sync", mismatch(log_p_ok));
        if (c.uses_f_model() || c.params.site_field)
        {
            bool log_p_anc_ok = c.log_p_anc.size() == c.p_anc.size() &&
                                c.log_p_anc.size() == c.genotyping_data.num_loci;
            for (std::size_t l = 0; log_p_anc_ok && l < c.log_p_anc.size(); ++l)
            {
                auto const &lp = c.log_p_anc[l];
                auto const &lin = c.p_anc[l];
                log_p_anc_ok = lp.size() == lin.size() && !lp.empty();
                if (!log_p_anc_ok)
                {
                    break;
                }
                const double lse = math_fast::log_sum_exp(lp.data(), lp.size());
                log_p_anc_ok =
                    std::isfinite(lse) && std::abs(lse) <= log_norm_tol;
                for (std::size_t a = 0; log_p_anc_ok && a < lp.size(); ++a)
                {
                    log_p_anc_ok =
                        std::isfinite(lp[a]) &&
                        lin[a] == static_cast<float>(std::exp(lp[a]));
                }
            }
            e.add_fresh("log_p_anc_sync", mismatch(log_p_anc_ok));
        }
        {
            bool log_pi_ok = c.log_pi.size() == c.pi.size() &&
                             c.log_pi.size() ==
                                 static_cast<std::size_t>(c.params.num_populations);
            if (log_pi_ok && c.params.num_populations > 1)
            {
                const double lse =
                    math_fast::log_sum_exp(c.log_pi.data(), c.log_pi.size());
                log_pi_ok = std::isfinite(lse) && std::abs(lse) <= log_norm_tol;
            }
            for (std::size_t k = 0; log_pi_ok && k < c.log_pi.size(); ++k)
            {
                const bool entry_ok =
                    c.params.fixed_labels
                        ? !std::isnan(c.log_pi[k])
                        : std::isfinite(c.log_pi[k]);
                log_pi_ok = entry_ok &&
                            c.pi[k] == static_cast<float>(std::exp(c.log_pi[k]));
            }
            e.add_fresh("log_pi_sync", mismatch(log_pi_ok));
        }
        const int num_samples = static_cast<int>(c.z.size());
        for (int i = 0; i < num_samples; ++i)
        {
            const SampleObservation &live = c.obs_.live(i);
            const SampleObservation &saved = c.obs_.saved(i);
            both("obs_cache", live.cache.values, saved.cache.values,
                 r.obs_.live(i).cache.values);
            both("obs_proposal_floor", live.cache.proposal_floor,
                 saved.cache.proposal_floor,
                 r.obs_.live(i).cache.proposal_floor);
            for (std::size_t l = 0; l < live.terms.size(); ++l)
            {
                e.add_saved("obs_terms", terms_diff(saved.terms[l], live.terms[l]));
                e.add_fresh("obs_terms", terms_diff(live.terms[l], r.obs_.live(i).terms[l]));
            }
        }
        return e;
    }

    /// The exact posterior over the clone state, defined below.
    class CloneStateEnumeration;
    /// The exact joint of COI, latent genotypes and the clone state,
    /// defined below.
    class CoiStateEnumeration;
    /// Fix the clone moves' scenario: each sample's COI, label and latent
    /// genotypes ([sample][locus], 0-based), and rho, gamma, eta, and with
    /// families the group drift F and xi.
    void set_clone_scenario(Rcpp::IntegerVector coi, Rcpp::IntegerVector z,
                            Rcpp::List latent, double rho, double gamma,
                            double eta, double drift, double xi)
    {
        c.urn_law.drift = static_cast<float>(drift);
        c.family_joining_rate = static_cast<float>(xi);
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            c.m[i] = coi[i];
            c.z[i] = z[i];
            Rcpp::List by_locus = latent[i];
            for (int l = 0; l < num_loci; ++l)
            {
                if (c.params.marginalize_latents)
                {
                    c.latent_genotypes_new[l][i].clear();
                    c.latent_genotypes_old[l][i].clear();
                }
                else
                {
                    Rcpp::IntegerVector alleles = by_locus[l];
                    c.latent_genotypes_new[l][i].assign(alleles.begin(), alleles.end());
                    c.latent_genotypes_old[l][i] = c.latent_genotypes_new[l][i];
                }
            }
        }
        c.index_samples_by_population();
        c.clone_fill_rate = static_cast<float>(rho);
        c.clone_concentration = static_cast<float>(gamma);
        c.founder_mismatch_rate = static_cast<float>(eta);
    }

    void run_clone_moves(bool slots, bool families, bool split_merge,
                         bool founders, int iteration, bool kin = false,
                         bool outcross = false, bool outsiders = false,
                         bool likeness = false, bool sides = false,
                         bool status = false, bool phase = false)
    {
        if (kin)
        {
            c.update_kin_tables(iteration);
        }
        if (slots)
        {
            c.update_clone_slots(iteration);
        }
        if (families)
        {
            c.update_clone_families(iteration);
            c.update_clone_origins(iteration);
        }
        if (outcross)
        {
            c.update_outcross_exchange(iteration);
        }
        if (split_merge)
        {
            c.update_clone_split_merge(iteration);
        }
        if (outsiders)
        {
            c.update_clone_outsiders(iteration);
        }
        if (likeness)
        {
            c.update_parent_likeness(iteration);
        }
        if (sides)
        {
            c.update_clone_sides(iteration);
        }
        if (status)
        {
            c.update_group_status(iteration);
        }
        if (founders)
        {
            c.update_founders(iteration);
        }
        if (phase)
        {
            c.update_founder_phase(iteration);
        }
    }

    float sample_unif() { return c.sampler.sample_unif(); }

    /// With two parents, every parent likeness one of `points`, of prior
    /// masses `prior` (normalised), in place of its Beta prior, so that the
    /// exact probes can enumerate it: one point holds every h there.
    static void set_likeness_points(Chain &c, Rcpp::NumericVector points,
                                    Rcpp::NumericVector prior)
    {
        if (!c.likeness_active())
        {
            return;
        }
        if (points.size() != prior.size() or points.size() == 0)
        {
            Rcpp::stop("`likeness` and `likeness_prior` must be of one positive length");
        }
        double total = 0.0;
        for (const double m : prior)
        {
            total += m;
        }
        c.likeness_points_.assign(points.begin(), points.end());
        c.likeness_point_log_prior_.clear();
        for (const double m : prior)
        {
            c.likeness_point_log_prior_.push_back(std::log(m / total));
        }
    }

    /// Whether the outsider origins hold their invariants
    /// (Chain::CloneMeta::outsider): with two origins a site per live clone,
    /// shared by the clones of each outcross; no_population otherwise.
    bool outsiders_ok() const
    {
        const int num_clones = static_cast<int>(c.clones_.size());
        if (!c.two_origins())
        {
            for (int k = 0; k < num_clones; ++k)
            {
                if (c.clones_[k].outsider != Chain::no_population)
                {
                    return false;
                }
            }
            return true;
        }
        const int sites = static_cast<int>(c.p.size());
        for (int k = 0; k < num_clones; ++k)
        {
            if (!c.clones_[k].is_live())
            {
                continue;
            }
            if (c.clones_[k].outsider < 0 or c.clones_[k].outsider >= sites)
            {
                return false;
            }
            const int s = c.outcross_of(k);
            for (int d = 0; s != Chain::no_outcross and d < num_clones; ++d)
            {
                if (c.clones_[d].outcross == s and
                    c.clones_[d].outsider != c.clones_[k].outsider)
                {
                    return false;
                }
            }
        }
        return true;
    }

    /// Whether the sides hold their invariants (Chain::CloneMeta::side): with
    /// sides each 0, 1 or 2, shared by the clones of each outcross, and no
    /// two members of a family at one side; ParentSide::Any otherwise.
    bool sides_ok() const
    {
        const int num_clones = static_cast<int>(c.clones_.size());
        if (!c.sides_active())
        {
            for (int k = 0; k < num_clones; ++k)
            {
                if (c.clones_[k].side != Chain::ParentSide::Any)
                {
                    return false;
                }
            }
            return true;
        }
        std::map<std::pair<int, int>, int> held;
        for (int k = 0; k < num_clones; ++k)
        {
            const int side = Chain::side_index(c.clones_[k].side);
            if (side < 0 or side >= Chain::num_parent_sides)
            {
                return false;
            }
            if (!c.clones_[k].is_live() or !c.in_family(k))
            {
                continue;
            }
            if (c.side_member(k) and side != Chain::side_index(Chain::ParentSide::Any) and
                ++held[{c.clones_[k].family, side}] > 1)
            {
                return false;
            }
            const int s = c.outcross_of(k);
            for (int d = 0; s != Chain::no_outcross and d < num_clones; ++d)
            {
                if (c.clones_[d].outcross == s and c.clones_[d].side != c.clones_[k].side)
                {
                    return false;
                }
            }
        }
        return true;
    }

    /// Whether the parent likenesses hold their invariants
    /// (Chain::FamilyMeta::likeness): with two parents each live family's
    /// inside (0, 1), or one of the probes' points.
    bool likeness_ok() const
    {
        if (!c.likeness_active())
        {
            return true;
        }
        for (auto const &fam : c.families_)
        {
            const double h = fam.likeness;
            if (fam.is_live() and
                !(h > 0.0 and h < 1.0 and std::isfinite(c.likeness_log_prior(h))))
            {
                return false;
            }
        }
        return true;
    }

    /// Whether the outcrosses hold their invariants
    /// (Chain::CloneMeta::outcross): a positive id held by two or more
    /// clones, all partial members of one family, and no_outcross for every
    /// other clone.
    bool outcross_ok() const
    {
        const int num_clones = static_cast<int>(c.clones_.size());
        for (int k = 0; k < num_clones; ++k)
        {
            const int s = c.clones_[k].outcross;
            if (s < Chain::no_outcross)
            {
                return false;
            }
            if (s == Chain::no_outcross)
            {
                continue;
            }
            if (!c.in_family(k) or !c.clones_[k].is_partial())
            {
                return false;
            }
            int held = 0;
            for (int d = 0; d < num_clones; ++d)
            {
                if (c.clones_[d].outcross == s)
                {
                    ++held;
                    if (!c.in_family(d) or c.clones_[d].family != c.clones_[k].family)
                    {
                        return false;
                    }
                }
            }
            if (held < 2)
            {
                return false;
            }
        }
        return true;
    }
    /// Outcrosses (blocks of two or more) at the current state.
    int outcrosses() const
    {
        std::vector<int> ids;
        for (auto const &meta : c.clones_)
        {
            const int s = meta.outcross;
            if (s != Chain::no_outcross and std::find(ids.begin(), ids.end(), s) == ids.end())
            {
                ids.push_back(s);
            }
        }
        return static_cast<int>(ids.size());
    }
    /// Clones in an outcross at the current state.
    int outcross_clones() const
    {
        int res = 0;
        for (auto const &meta : c.clones_)
        {
            res += meta.in_outcross();
        }
        return res;
    }

    /// Shared clones, and clones in a family, at the current state.
    int shared_clones() const
    {
        int res = 0;
        for (std::size_t k = 0; k < c.clones_.size(); ++k)
        {
            res += c.clone_is_shared(static_cast<int>(k));
        }
        return res;
    }
    int clones_in_families() const
    {
        int res = 0;
        for (std::size_t k = 0; k < c.clones_.size(); ++k)
        {
            res += c.in_family(static_cast<int>(k));
        }
        return res;
    }

    /// Fresh data given the latent genotypes, from the presence/absence
    /// observation model, at every observed locus of every sample, and
    /// every term rescored: the data half of a successive-conditional
    /// (Geweke 2004) step.
    void redraw_observations()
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
                // The per-allele rates as the binary observation model
                // scales them.
                const double fn = c.eps_neg[i] * c.params.max_eps_neg / num_alleles;
                const double fp = c.eps_pos[i] * c.params.max_eps_pos / num_alleles;
                present.assign(num_alleles, 0);
                if (c.params.marginalize_latents)
                {
                    // Draw a fresh latent genotype from the generative model
                    // P(g | law', founders, eta, table), where
                    // law' = law.with_clone_strains(|founders|) gives each
                    // clone its own lineage so t <= |founders| <= d always.
                    const auto &founders = c.founders_at(i, l);
                    const int f = static_cast<int>(founders.size());
                    const LineageLaw law =
                        c.sample_law(i).with_clone_strains(f);
                    const double eta = c.founder_mismatch_rate;
                    int d = law.base;
                    for (int tr = 0; tr < law.trials; ++tr)
                    {
                        if (c.sampler.sample_unif() < law.rate)
                        {
                            ++d;
                        }
                    }
                    int t = 0;
                    for (int j = 0; j < f; ++j)
                    {
                        if (c.sampler.sample_unif() >= eta)
                        {
                            present[founders[j]] = 1;
                            ++t;
                        }
                    }
                    const auto &table = c.frequency_table(i, l);
                    for (int draw = 0; draw < d - t; ++draw)
                    {
                        const int a = c.sampler.sample_categorical(table);
                        present[a] = 1;
                    }
                }
                else
                {
                    for (const int a : c.latent_genotypes_new[l][i])
                    {
                        present[a] = 1;
                    }
                }
                auto &called = GenotypingData::observed_alleles[l][i];
                int count = 0;
                for (int a = 0; a < num_alleles; ++a)
                {
                    const double u = c.sampler.sample_unif();
                    called[a] = present[a] ? u >= fn : u < fp;
                    count += called[a];
                }
                c.observed_count_[i * num_loci + l] = count;
            }
        }
        // The kin moves' partner lists come from the data.
        c.build_kin_neighbours();
        c.initialize_likelihood();
    }

    /// The observed barcodes, [locus][sample] of 0/1 per allele, as
    /// run_mcmc's `data` takes them.
    static Rcpp::List observations()
    {
        const auto &obs = GenotypingData::observed_alleles;
        Rcpp::List loci(obs.size());
        for (std::size_t l = 0; l < obs.size(); ++l)
        {
            Rcpp::List samples(obs[l].size());
            for (std::size_t i = 0; i < obs[l].size(); ++i)
            {
                samples[i] = Rcpp::IntegerVector(obs[l][i].begin(), obs[l][i].end());
            }
            loci[l] = samples;
        }
        return loci;
    }

    /// Put a clone state in the chain (each clone's carriers and founders,
    /// and with families each clone's family, -1 for none) and rescore
    /// every term; see CloneStateEnumeration::set_chain_state for the ids.
    static void put_clone_state(Chain &c,
                                std::vector<std::vector<int>> const &carriers,
                                std::vector<std::vector<int>> const &founders,
                                std::vector<int> const &family, bool shuffle_ids,
                                std::vector<int> const &origin = {},
                                std::vector<int> const &descent = {},
                                std::vector<int> const &outcross = {},
                                std::vector<int> const &outsider = {},
                                std::vector<int> const &likeness = {},
                                std::vector<double> const &likeness_values = {},
                                std::vector<int> const &side = {})
    {
        const int num_clones = static_cast<int>(carriers.size());
        std::vector<int> id(num_clones);
        std::iota(id.begin(), id.end(), 0);
        if (shuffle_ids)
        {
            c.sampler.shuffle_vec(id);
        }
        c.carried_clones.assign(c.z.size(), {});
        c.clone_founders.assign(num_clones, {});
        c.clones_.assign(num_clones, Chain::CloneMeta{});
        for (auto &meta : c.clones_)
        {
            // With free origins a clone's population is its origin, state that
            // initialize_likelihood keeps.
            meta.population = 0;
        }
        // With shuffled ids, each outcross under a random id of 1 to twice
        // their number, so that ids leave gaps.
        std::map<int, int> outcross_id;
        for (const int s : outcross)
        {
            if (s > 0)
            {
                outcross_id.emplace(s, s);
            }
        }
        if (shuffle_ids and !outcross_id.empty())
        {
            std::vector<int> labels(2 * outcross_id.size());
            std::iota(labels.begin(), labels.end(), 1);
            c.sampler.shuffle_vec(labels);
            std::size_t next = 0;
            for (auto &kv : outcross_id)
            {
                kv.second = labels[next++];
            }
        }
        for (int b = 0; b < num_clones; ++b)
        {
            auto &meta = c.clones_[id[b]];
            c.clone_founders[id[b]] = founders[b];
            if (c.descent_active() and !descent.empty())
            {
                meta.descent = descent[b];
            }
            if (c.outcross_active() and !outcross.empty())
            {
                meta.outcross = outcross[b] > 0 ? outcross_id.at(outcross[b])
                                                : Chain::no_outcross;
            }
            if (!origin.empty())
            {
                meta.population = origin[b];
            }
            // With two origins each clone's outsider origin: at its origin
            // unless `outsider` gives it, and from its prior where
            // `outsider` gives -1 (CloneStateEnumeration, which sums out
            // the outsider origins the law does not read).
            if (c.two_origins())
            {
                meta.outsider = outsider.empty() ? meta.population : outsider[b];
                if (meta.outsider == Chain::no_population)
                {
                    c.draw_outsider(id[b]);
                }
            }
            for (const int i : carriers[b])
            {
                c.carried_clones[i].push_back(id[b]);
            }
        }
        if (c.params.clone_families)
        {
            // Family ids are as arbitrary as clone ids.
            const int num_families =
                family.empty()
                    ? 0
                    : *std::max_element(family.begin(), family.end()) + 1;
            std::vector<int> family_id(num_families);
            std::iota(family_id.begin(), family_id.end(), 0);
            if (shuffle_ids)
            {
                c.sampler.shuffle_vec(family_id);
            }
            // With families held a state has none.
            c.families_.assign(num_families,
                               Chain::FamilyMeta{0, Chain::no_population, c.likeness_prior_mean()});
            for (int b = 0; b < num_clones and !family.empty(); ++b)
            {
                c.clones_[id[b]].family =
                    family[b] < 0 ? Chain::no_family : family_id[family[b]];
            }
            // With two parents each family's parent likeness: the point
            // `likeness` gives a clone of it (CloneStateEnumeration), or
            // the value `likeness_values` gives the family (a prior
            // simulator's draw), else from its prior.
            if (c.likeness_active())
            {
                std::vector<char> set(num_families, 0);
                for (int b = 0; b < num_clones and !family.empty(); ++b)
                {
                    const int f = family[b];
                    if (f < 0 or set[f])
                    {
                        continue;
                    }
                    if (!likeness.empty() and likeness[b] >= 0)
                    {
                        c.families_[family_id[f]].likeness = c.likeness_points_[likeness[b]];
                    }
                    else if (!likeness_values.empty())
                    {
                        c.families_[family_id[f]].likeness = likeness_values[f];
                    }
                    else
                    {
                        c.draw_likeness(family_id[f]);
                    }
                    set[f] = 1;
                }
            }
            // With sides each clone's side: as `side` gives it, else for a
            // family of one from its prior (CloneStateEnumeration sums it
            // out, the law not reading it) and otherwise *.
            if (c.sides_active())
            {
                std::vector<int> size(num_families, 0);
                for (int b = 0; b < num_clones and !family.empty(); ++b)
                {
                    size[family[b]] += family[b] >= 0;
                }
                for (int b = 0; b < num_clones; ++b)
                {
                    if (!side.empty() and side[b] >= 0)
                    {
                        c.clones_[id[b]].side = Chain::parent_side(side[b]);
                    }
                    else if (!family.empty() and family[b] >= 0 and size[family[b]] == 1)
                    {
                        c.draw_lone_side(id[b]);
                    }
                }
            }
        }
        if (shuffle_ids)
        {
            for (auto &held : c.carried_clones)
            {
                c.sampler.shuffle_vec(held);
            }
        }
        c.initialize_likelihood();
    }

    /// Put a draw of a prior simulator's state in the chain, rescored (see
    /// geweke_probe for `start`'s fields).
    void put_start_state(Rcpp::List start)
    {
        const int num_samples = static_cast<int>(c.z.size());
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        Rcpp::IntegerVector coi = start["coi"];
        Rcpp::List latent = start["latent"];
        Rcpp::List carried = start["carried"];
        Rcpp::IntegerMatrix founders = start["founders"];
        Rcpp::IntegerVector family = start["family"];
        Rcpp::List freqs = start["freqs"];
        Rcpp::NumericVector eps_neg = start["eps_neg"];
        Rcpp::NumericVector eps_pos = start["eps_pos"];
        for (int i = 0; i < num_samples; ++i)
        {
            c.m[i] = coi[i];
            // Relatedness, with the related-strains model.
            if (c.params.allow_relatedness and start.containsElementNamed("r"))
            {
                c.r[i] = static_cast<float>(Rcpp::NumericVector(start["r"])[i]);
            }
            c.eps_neg[i] = static_cast<float>(eps_neg[i]);
            c.eps_pos[i] = static_cast<float>(eps_pos[i]);
            Rcpp::List by_locus = latent[i];
            for (int l = 0; l < num_loci; ++l)
            {
                if (c.params.marginalize_latents)
                {
                    c.latent_genotypes_new[l][i].clear();
                    c.latent_genotypes_old[l][i].clear();
                }
                else
                {
                    Rcpp::IntegerVector alleles = by_locus[l];
                    c.latent_genotypes_new[l][i].assign(alleles.begin(), alleles.end());
                    c.latent_genotypes_old[l][i] = c.latent_genotypes_new[l][i];
                }
            }
        }
        auto set_log_from_linear = [](Rcpp::NumericVector const &src,
                                      std::vector<double> &dst) {
            dst.resize(src.size());
            for (R_xlen_t a = 0; a < src.size(); ++a)
            {
                const double v = src[a];
                dst[a] = v > 0.0 ? std::log(v)
                                 : -std::numeric_limits<double>::infinity();
            }
            math_fast::normalize_log_simplex(dst);
        };
        if (c.params.num_populations == 1)
        {
            const bool has_log_freqs = start.containsElementNamed("log_freqs");
            Rcpp::List log_freqs =
                has_log_freqs ? Rcpp::as<Rcpp::List>(start["log_freqs"])
                              : Rcpp::List();
            for (int l = 0; l < num_loci; ++l)
            {
                if (has_log_freqs)
                {
                    Rcpp::NumericVector lt = log_freqs[l];
                    c.log_p[0][l].assign(lt.begin(), lt.end());
                    math_fast::normalize_log_simplex(c.log_p[0][l]);
                }
                else
                {
                    Rcpp::NumericVector table = freqs[l];
                    set_log_from_linear(table, c.log_p[0][l]);
                }
            }
            c.sync_linear_from_log();
        }
        else
        {
            // Labels, weights, drifts, the ancestral table and each
            // population's tables.
            Rcpp::IntegerVector z = start["z"];
            Rcpp::NumericVector pi = start["pi"];
            Rcpp::NumericVector drift = start["drift"];
            Rcpp::List p_anc = start["p_anc"];
            Rcpp::List tables = start["tables"];
            const bool has_log_pi = start.containsElementNamed("log_pi");
            const bool has_log_p_anc = start.containsElementNamed("log_p_anc");
            const bool has_log_tables = start.containsElementNamed("log_tables");
            Rcpp::List log_p_anc_in =
                has_log_p_anc ? Rcpp::as<Rcpp::List>(start["log_p_anc"])
                              : Rcpp::List();
            Rcpp::List log_tables_in =
                has_log_tables ? Rcpp::as<Rcpp::List>(start["log_tables"])
                               : Rcpp::List();
            c.z.assign(z.begin(), z.end());
            if (has_log_pi)
            {
                Rcpp::NumericVector lpi = start["log_pi"];
                c.log_pi.assign(lpi.begin(), lpi.end());
                math_fast::normalize_log_simplex(c.log_pi);
            }
            else
            {
                set_log_from_linear(pi, c.log_pi);
            }
            for (int k = 0; k < c.params.num_populations; ++k)
            {
                c.drift[k] = static_cast<float>(drift[k]);
                Rcpp::List by_locus =
                    has_log_tables ? Rcpp::as<Rcpp::List>(log_tables_in[k])
                                   : Rcpp::as<Rcpp::List>(tables[k]);
                for (int l = 0; l < num_loci; ++l)
                {
                    Rcpp::NumericVector table = by_locus[l];
                    if (has_log_tables)
                    {
                        c.log_p[k][l].assign(table.begin(), table.end());
                        math_fast::normalize_log_simplex(c.log_p[k][l]);
                    }
                    else
                    {
                        set_log_from_linear(table, c.log_p[k][l]);
                    }
                }
            }
            for (int l = 0; l < num_loci; ++l)
            {
                if (has_log_p_anc)
                {
                    Rcpp::NumericVector lt = log_p_anc_in[l];
                    c.log_p_anc[l].assign(lt.begin(), lt.end());
                    math_fast::normalize_log_simplex(c.log_p_anc[l]);
                }
                else
                {
                    Rcpp::NumericVector table = p_anc[l];
                    set_log_from_linear(table, c.log_p_anc[l]);
                }
            }
            c.sync_linear_from_log();
            c.index_samples_by_population();
        }
        c.mean_coi.assign(c.mean_coi.size(), static_cast<float>(Rcpp::as<double>(start["coi_rate"])));
        c.clone_fill_rate = static_cast<float>(Rcpp::as<double>(start["rho"]));
        c.clone_concentration = static_cast<float>(Rcpp::as<double>(start["gamma"]));
        c.founder_mismatch_rate = static_cast<float>(Rcpp::as<double>(start["eta"]));
        if (c.params.clone_families)
        {
            c.urn_law.drift = static_cast<float>(Rcpp::as<double>(start["group_drift"]));
            c.family_joining_rate = static_cast<float>(Rcpp::as<double>(start["xi"]));
        }
        std::vector<int> descent;
        if (c.descent_active() and start.containsElementNamed("descent"))
        {
            Rcpp::IntegerVector levels = start["descent"];
            descent.assign(levels.begin(), levels.end());
            c.partial_member_rate =
                static_cast<float>(Rcpp::as<double>(start["partial_member_rate"]));
        }
        std::vector<int> outcross;
        if (c.outcross_active() and start.containsElementNamed("outcross"))
        {
            Rcpp::IntegerVector ids = start["outcross"];
            outcross.assign(ids.begin(), ids.end());
        }
        const int num_clones = founders.ncol();
        std::vector<std::vector<int>> carriers(num_clones);
        for (int i = 0; i < num_samples; ++i)
        {
            for (const int k : Rcpp::IntegerVector(carried[i]))
            {
                carriers[k].push_back(i);
            }
        }
        std::vector<std::vector<int>> clone_founders(num_clones,
                                                     std::vector<int>(num_loci));
        for (int k = 0; k < num_clones; ++k)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                clone_founders[k][l] = founders(l, k);
            }
        }
        std::vector<int> clone_family(family.begin(), family.end());
        // With two parents, each family's parent likeness (0-based family).
        std::vector<double> likeness;
        if (c.likeness_active() and start.containsElementNamed("likeness"))
        {
            Rcpp::NumericVector given = start["likeness"];
            likeness.assign(given.begin(), given.end());
        }
        // With sides, each clone's side and the two rates.
        std::vector<int> side;
        if (c.sides_active() and start.containsElementNamed("side"))
        {
            Rcpp::IntegerVector given = start["side"];
            side.assign(given.begin(), given.end());
            c.member_side_rate =
                static_cast<float>(Rcpp::as<double>(start["member_side_rate"]));
            c.partial_side_rate =
                static_cast<float>(Rcpp::as<double>(start["partial_side_rate"]));
        }
        put_clone_state(c, carriers, clone_founders, clone_family, true, {}, descent,
                        outcross, {}, {}, likeness, side);
    }

    /// Label-free summaries of the state, as geweke_probe records them.
    static std::vector<std::string> summary_names()
    {
        return {"clone_fill_rate", "clone_concentration", "founder_mismatch_rate",
                "group_drift", "family_joining_rate", "coi_rate",
                "mean_coi", "filled_slots", "clones", "shared_clones",
                "families_2plus", "clones_in_families_2plus",
                "once_in_families_2plus", "founders_at_allele_1",
                "near_duplicates", "occupied_populations", "largest_population",
                "partial_member_rate", "partial_members", "partial_share_sum",
                "partial_in_families_2plus", "outcrosses", "outcross_clones",
                "mean_relatedness", "relatedness_carriers", "coi_carriers",
                "relatedness_multi", "extra_strains_multi",
                "relatedness_multi_extra", "outsider_local_rate", "outsider_local_clones",
                "likeness_sum_2plus", "likeness_square_sum_2plus",
                "member_side_rate", "partial_side_rate", "members_sided_2plus",
                "members_sided_expected", "members_both_sides_2plus",
                "members_both_sides_expected", "partial_sided_2plus",
                "partial_sided_expected"};
    }
    std::vector<double> summaries() const
    {
        const bool families = c.params.clone_families;
        int clones = 0;
        int filled = 0;
        int at_first = 0;
        for (std::size_t k = 0; k < c.clones_.size(); ++k)
        {
            if (c.clones_[k].is_live())
            {
                ++clones;
                filled += c.clones_[k].carriers;
                at_first += static_cast<int>(
                    std::count(c.clone_founders[k].begin(), c.clone_founders[k].end(), 0));
            }
        }
        int families_2plus = 0;
        int in_families_2plus = 0;
        // With two parents, the parent likeness summed, and squared, over
        // the families of two or more clones: under the prior each is a
        // draw of its Beta whatever the families, so the sums' means are
        // the families' count times its moments.
        double likeness_sum = 0.0;
        double likeness_square_sum = 0.0;
        for (auto const &fam : c.families_)
        {
            const int n_g = fam.clones;
            if (n_g >= 2)
            {
                ++families_2plus;
                in_families_2plus += n_g;
                if (c.likeness_active())
                {
                    likeness_sum += fam.likeness;
                    likeness_square_sum += fam.likeness * fam.likeness;
                }
            }
        }
        // Clones carried once in families of two or more, as
        // co_family_exact.R counts them.
        int once_in_families_2plus = 0;
        for (std::size_t k = 0; families and k < c.clones_.size(); ++k)
        {
            once_in_families_2plus +=
                c.clones_[k].carriers == 1 and c.in_family(static_cast<int>(k)) and
                c.families_[c.clones_[k].family].clones >= 2;
        }
        // Pairs of shared clones of one family whose founders differ at
        // one locus or none: the pieces of one clone a family can hold.
        int near_duplicates = 0;
        for (std::size_t a = 0; families and a < c.clones_.size(); ++a)
        {
            if (!c.in_family(static_cast<int>(a)))
            {
                continue;
            }
            for (std::size_t b = a + 1; b < c.clones_.size(); ++b)
            {
                if (c.clones_[b].family != c.clones_[a].family)
                {
                    continue;
                }
                int differ = 0;
                for (std::size_t l = 0; l < c.clone_founders[a].size(); ++l)
                {
                    differ += c.clone_founders[a][l] != c.clone_founders[b][l];
                }
                near_duplicates += differ <= 1;
            }
        }
        int occupied = 0;
        int largest = 0;
        for (auto const &members : c.samples_by_population_)
        {
            occupied += !members.empty();
            largest = std::max(largest, static_cast<int>(members.size()));
        }
        double coi = 0.0;
        for (const int m : c.m)
        {
            coi += m;
        }
        // Relatedness over the samples, and relatedness and COI summed over
        // the samples carrying a clone. Over those carrying two or more,
        // where each clone's strain holding a lineage of its own changes
        // the law (ADR-0014, amended 2026-11-29): their relatedness, their
        // strains beyond the clones, and the relatedness of those with such
        // strains.
        const bool related = c.params.allow_relatedness;
        double relatedness = 0.0;
        double carrier_relatedness = 0.0;
        double carrier_coi = 0.0;
        double multi_relatedness = 0.0;
        double multi_extra_strains = 0.0;
        double multi_extra_relatedness = 0.0;
        for (std::size_t i = 0; i < c.m.size(); ++i)
        {
            relatedness += c.r[i];
            const int carried =
                c.carried_clones.empty() ? 0 : static_cast<int>(c.carried_clones[i].size());
            if (carried > 0)
            {
                carrier_relatedness += c.r[i];
                carrier_coi += c.m[i];
            }
            if (carried >= 2)
            {
                multi_relatedness += c.r[i];
                multi_extra_strains += c.m[i] - carried;
                if (c.m[i] > carried)
                {
                    multi_extra_relatedness += c.r[i];
                }
            }
        }
        // Descent shares: the partial members among the clones in
        // families, their shares' sum, and those in families of two or
        // more, where the share enters the founders.
        int partial = 0;
        int partial_2plus = 0;
        double partial_share = 0.0;
        for (std::size_t k = 0; c.descent_active() and k < c.clones_.size(); ++k)
        {
            if (c.in_family(static_cast<int>(k)) and c.clones_[k].is_partial())
            {
                ++partial;
                partial_share += c.descent_share_of(static_cast<int>(k));
                partial_2plus += c.families_[c.clones_[k].family].clones >= 2;
            }
        }
        // With two origins, the clones whose outsider origin is their
        // group's origin.
        int outsider_local_clones = 0;
        for (std::size_t k = 0; c.two_origins() and k < c.clones_.size(); ++k)
        {
            outsider_local_clones +=
                c.clones_[k].is_live() and c.clones_[k].outsider == c.clones_[k].population;
        }
        // With sides, in families of two or more clones, where the law reads
        // them: the members at a side and the families with a member at
        // each, and the partial units (a partial member alone in its block,
        // an outcross) at a side, each beside its exact mean given the
        // families' members and units and the rates. Under the prior the
        // members' sides given their family are the restricted product, so
        // the count less its mean has mean 0.
        double members_sided = 0.0;
        double members_sided_mean = 0.0;
        double both_sides = 0.0;
        double both_sides_mean = 0.0;
        double partial_sided = 0.0;
        double partial_sided_mean = 0.0;
        if (c.sides_active() and c.families_active())
        {
            const double zeta = c.member_side_rate;
            std::vector<std::array<int, Chain::num_parent_sides>> held(c.families_.size(),
                                                                       {0, 0, 0});
            for (const int u : c.side_units())
            {
                const int g = c.clones_[u].family;
                if (c.families_[g].clones < 2)
                {
                    continue;
                }
                if (c.side_member(u))
                {
                    ++held[g][Chain::side_index(c.clones_[u].side)];
                }
                else
                {
                    partial_sided += c.clones_[u].has_side();
                    partial_sided_mean += c.partial_side_rate;
                }
            }
            for (auto const &h : held)
            {
                const int n = h[0] + h[1] + h[2];
                if (n == 0)
                {
                    continue;
                }
                members_sided += h[1] + h[2];
                both_sides += h[1] > 0 and h[2] > 0;
                const double log_z = Chain::member_side_log_norm(n, zeta);
                const double one =
                    n * zeta * std::pow(1.0 - zeta, n - 1.0) / std::exp(log_z);
                const double two =
                    n >= 2 ? n * (n - 1.0) * zeta * zeta / 4.0 * std::pow(1.0 - zeta, n - 2.0) /
                                 std::exp(log_z)
                           : 0.0;
                members_sided_mean += one + 2.0 * two;
                both_sides_mean += two;
            }
        }
        return {c.clone_fill_rate,
                c.clone_concentration,
                c.founder_mismatch_rate,
                families ? c.urn_law.drift : 0.0,
                families ? c.family_joining_rate : 0.0,
                c.mean_coi[0],
                coi / static_cast<double>(c.m.size()),
                static_cast<double>(filled),
                static_cast<double>(clones),
                static_cast<double>(shared_clones()),
                static_cast<double>(families_2plus),
                static_cast<double>(in_families_2plus),
                static_cast<double>(once_in_families_2plus),
                static_cast<double>(at_first),
                static_cast<double>(near_duplicates),
                static_cast<double>(occupied),
                static_cast<double>(largest),
                c.descent_active() ? c.partial_member_rate : 0.0,
                static_cast<double>(partial),
                partial_share,
                static_cast<double>(partial_2plus),
                static_cast<double>(outcrosses()),
                static_cast<double>(outcross_clones()),
                related ? relatedness / static_cast<double>(c.m.size()) : 0.0,
                related ? carrier_relatedness : 0.0,
                carrier_coi,
                related ? multi_relatedness : 0.0,
                multi_extra_strains,
                related ? multi_extra_relatedness : 0.0,
                c.two_origins() ? c.outsider_local_rate : 0.0,
                static_cast<double>(outsider_local_clones),
                likeness_sum,
                likeness_square_sum,
                c.sides_active() ? c.member_side_rate : 0.0,
                c.sides_active() ? c.partial_side_rate : 0.0,
                members_sided,
                members_sided_mean,
                both_sides,
                both_sides_mean,
                partial_sided,
                partial_sided_mean};
    }

    /// The group-label move's draws against the enumerated conditional of
    /// one group; see group_label_probe.
    Rcpp::List group_label_draws(Rcpp::List carried, Rcpp::IntegerVector family,
                                 int draws);

    /// The moves against the exact joint of COI, latent genotypes and the
    /// clone state; see coi_slot_probe.
    Rcpp::List coi_state_draws(int draws, std::vector<std::string> const &moves);

    /// Inject an extreme rare allele (log_p == rare_log_p, where float p == 0)
    /// into every locus/population table (and ancestral table if present),
    /// rescore, and check eff_coi_log_marginal, founder_prior, NUTS gradients,
    /// and a sequence of full sweeps for finite state and zero state_error.
    Rcpp::List inject_rare_allele_and_check(double rare_log_p)
    {
        const int num_pops = c.params.num_populations;
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        // Set the last allele at every locus to rare_log_p and renormalize
        // the remaining alleles so log_sum_exp == 0.
        auto inject_vec = [&](std::vector<double> &lp) {
            const std::size_t k = lp.size();
            if (k < 2)
            {
                return;
            }
            const double log_rem = std::log1p(-std::exp(rare_log_p));
            const double lse_rest =
                math_fast::log_sum_exp(lp.data(), k - 1);
            for (std::size_t a = 0; a < k - 1; ++a)
            {
                lp[a] += log_rem - lse_rest;
            }
            lp[k - 1] = rare_log_p;
            math_fast::normalize_log_simplex(lp);
        };
        if (c.uses_f_model() || c.params.site_field)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                inject_vec(c.log_p_anc[l]);
                c.sync_p_anc_locus_from_log_p_anc(l);
            }
        }
        for (int pop = 0; pop < num_pops; ++pop)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                inject_vec(c.log_p[pop][l]);
                c.sync_p_locus_from_log_p(pop, l);
            }
        }
        c.canonicalize();

        // Check eff_coi_log_marginal across all samples.
        bool ecoi_finite = true;
        Chain::EffCoiTerms terms;
        for (int i = 0; i < static_cast<int>(c.genotyping_data.num_samples);
             ++i)
        {
            const int min_m = c.eff_coi_locus_factors(i, false);
            const int base = c.lineage_base(i);
            if (base < c.params.max_coi)
            {
                const double val = c.eff_coi_log_marginal(
                    i, static_cast<float>(base) + 0.5f, min_m, terms);
                ecoi_finite = ecoi_finite && std::isfinite(val);
            }
        }
        const bool llik_finite = std::isfinite(c.get_llik());
        const bool prior_finite = std::isfinite(c.get_prior());
        const auto err = state_error();
        return Rcpp::List::create(
            Rcpp::Named("ecoi_finite") = ecoi_finite,
            Rcpp::Named("llik_finite") = llik_finite,
            Rcpp::Named("prior_finite") = prior_finite,
            Rcpp::Named("min_float_p") =
                static_cast<double>(c.p[0][0].back()),
            Rcpp::Named("min_log_p") = c.log_p[0][0].back(),
            Rcpp::Named("fresh_err") = err.fresh,
            Rcpp::Named("fresh_field") = err.fresh_field,
            Rcpp::Named("saved_err") = err.saved,
            Rcpp::Named("saved_field") = err.saved_field);
    }

    Chain &c;

   private:
    static double terms_diff(ObservationErrorTerms const &a,
                             ObservationErrorTerms const &b)
    {
        const bool same_layout = a.by_size == b.by_size and
                                 a.max_size == b.max_size and
                                 a.dm_alleles == b.dm_alleles and
                                 a.dm_norm == b.dm_norm and
                                 a.num_reported == b.num_reported;
        return std::max({mismatch(same_layout),
                         diff(a.log_true_positive, b.log_true_positive),
                         diff(a.log_false_negative, b.log_false_negative),
                         diff(a.log_true_negative, b.log_true_negative),
                         diff(a.log_false_positive, b.log_false_positive)});
    }
    static double mismatch(bool same)
    {
        return same ? 0.0 : std::numeric_limits<double>::infinity();
    }
    static double diff(double a, double b)
    {
        if (a == b)
        {
            return 0.0;  // including matching infinities
        }
        const double d = std::abs(a - b);
        return std::isnan(d) ? std::numeric_limits<double>::infinity() : d;
    }
    template <typename T>
    static double diff(std::vector<T> const &a, std::vector<T> const &b)
    {
        if (a.size() != b.size())
        {
            return std::numeric_limits<double>::infinity();
        }
        double err = 0.0;
        for (std::size_t i = 0; i < a.size(); ++i)
        {
            err = std::max(err, diff(a[i], b[i]));
        }
        return err;
    }

    void set_label_kernel(bool gibbs)
    {
        c.params.label_gibbs_auto = false;
        c.params.label_gibbs_interval = gibbs ? 1 : 1000;
    }
};

/// Runs `sweeps` burn-in sweeps of a single chain built from run_mcmc's
/// argument list, then checks the label kernels against the joint.
// [[Rcpp::export]]
Rcpp::List label_kernel_probe(Rcpp::List args, int sweeps, int split_merge_attempts)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (params.num_populations < 2)
    {
        Rcpp::stop("the probe needs num_populations > 1");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    MCMC::PoolSession pool_session(mcmc);
    for (int s = 0; s < sweeps; ++s)
    {
        mcmc.burnin(s);
    }
    ChainProbe probe(mcmc.chains[0]);
    const int splits_before = probe.c.split_accept;
    const int merges_before = probe.c.merge_accept;

    const double start_drift = probe.drift_from_fresh();
    const double mh_ratio = probe.mh_ratio_error();
    const double gibbs_membership = probe.gibbs_membership_error();
    const double after_gibbs = probe.drift_from_fresh();
    const int accepts_before = probe.c.label_accept;
    probe.run_mh_pass();
    const double after_mh = probe.drift_from_fresh();
    const int mh_accepts = probe.c.label_accept - accepts_before;
    int groups_checked = 0;
    const int group_moves_before = probe.c.clone_group_moves;
    const double group_membership =
        params.clone_sharing ? probe.group_membership_error(groups_checked) : 0.0;
    const double after_groups = probe.drift_from_fresh();
    const double after_split_merge = probe.split_merge_drift(split_merge_attempts);
    const int carriers = probe.carriers();

    return Rcpp::List::create(
        Rcpp::Named("start_drift") = start_drift,
        Rcpp::Named("mh_ratio") = mh_ratio,
        Rcpp::Named("gibbs_membership") = gibbs_membership,
        Rcpp::Named("after_gibbs") = after_gibbs,
        Rcpp::Named("after_mh") = after_mh,
        Rcpp::Named("mh_accepts") = mh_accepts,
        Rcpp::Named("group_membership") = group_membership,
        Rcpp::Named("after_groups") = after_groups,
        Rcpp::Named("groups_checked") = groups_checked,
        Rcpp::Named("group_moves") = probe.c.clone_group_moves - group_moves_before,
        Rcpp::Named("carriers_share_labels") = probe.carriers_share_labels(),
        Rcpp::Named("after_split_merge") = after_split_merge,
        Rcpp::Named("split_accepts") = probe.c.split_accept - splits_before,
        Rcpp::Named("merge_accepts") = probe.c.merge_accept - merges_before,
        Rcpp::Named("carriers") = carriers);
}

/// Runs `sweeps` sweeps of a single chain built from run_mcmc's argument
/// list, checking the cached state after every move (see
/// ChainProbe::state_error). One row per move, with its worst errors, and
/// the most shared clones, clones in a family and clones in an outcross it
/// left; the outcross exchange's attempts and acceptances by direction in
/// the attribute "outcross_exchange". With `reload_every` > 0 the run saves
/// its state every that many sweeps via MCMC::save_state() and loads it into
/// a freshly constructed load-mode MCMC (MCMC::for_load()), and the state
/// after each load is checked as the row "reload".
// [[Rcpp::export]]
Rcpp::DataFrame sweep_state_probe(Rcpp::List args, int sweeps,
                                  int reload_every = 0,
                                  double obs_temp = -1.0)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    auto mcmc = std::make_unique<MCMC>(genotyping_data, params);
    struct UniqueMcmcShutdownGuard
    {
        std::unique_ptr<MCMC> &m;
        ~UniqueMcmcShutdownGuard()
        {
            if (m)
            {
                m->shutdown_pool();
            }
        }
    } shutdown_guard{mcmc};
    if (mcmc->initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    if (obs_temp >= 0.0)
    {
        mcmc->chains[0].set_temp(static_cast<float>(obs_temp));
        mcmc->chains[0].set_temper_obs_only(true);
    }
    auto probe = std::make_unique<ChainProbe>(mcmc->chains[0]);
    std::vector<std::string> moves;
    std::vector<double> fresh;
    std::vector<double> saved;
    std::vector<double> total;
    std::vector<std::string> fresh_field;
    std::vector<std::string> saved_field;
    std::vector<int> shared;
    std::vector<int> in_family;
    std::vector<int> in_outcross;
    const MCMC::MoveHook check = [&](const char *move) {
        const auto e = probe->state_error();
        const double t = probe->drift_from_fresh();
        const int n_shared = params.clone_sharing ? probe->shared_clones() : 0;
        const int n_in_family = probe->clones_in_families();
        const int n_in_outcross = probe->outcross_clones();
        auto at = std::find(moves.begin(), moves.end(), move);
        if (at == moves.end())
        {
            moves.emplace_back(move);
            fresh.push_back(e.fresh);
            saved.push_back(e.saved);
            total.push_back(t);
            fresh_field.push_back(e.fresh_field);
            saved_field.push_back(e.saved_field);
            shared.push_back(n_shared);
            in_family.push_back(n_in_family);
            in_outcross.push_back(n_in_outcross);
            return;
        }
        const auto i = at - moves.begin();
        shared[i] = std::max(shared[i], n_shared);
        in_family[i] = std::max(in_family[i], n_in_family);
        in_outcross[i] = std::max(in_outcross[i], n_in_outcross);
        if (e.fresh > fresh[i])
        {
            fresh[i] = e.fresh;
            fresh_field[i] = e.fresh_field;
        }
        if (e.saved > saved[i])
        {
            saved[i] = e.saved;
            saved_field[i] = e.saved_field;
        }
        total[i] = std::max(total[i], t);
    };
    for (int s = 0; s < sweeps; ++s)
    {
        if (obs_temp >= 0.0)
        {
            SmcEngine::update_latent_genotypes_from_prior(probe->c);
            check("prior_latent_genotypes");
        }
        mcmc->sweep(probe->c, s, mcmc->phase_for_step(s),
                    mcmc->split_merge_due(s), check);
        if (reload_every > 0 and (s + 1) % reload_every == 0)
        {
            Rcpp::List state = mcmc->save_state();
            probe.reset();
            mcmc = MCMC::for_load(genotyping_data, params);
            mcmc->load_state(state);
            probe = std::make_unique<ChainProbe>(mcmc->chains[0]);
            check("reload");
        }
    }
    Rcpp::DataFrame res = Rcpp::DataFrame::create(
        Rcpp::Named("move") = moves, Rcpp::Named("fresh") = fresh,
        Rcpp::Named("saved") = saved, Rcpp::Named("total") = total,
        Rcpp::Named("fresh_field") = fresh_field,
        Rcpp::Named("saved_field") = saved_field,
        Rcpp::Named("shared") = shared, Rcpp::Named("in_family") = in_family,
        Rcpp::Named("in_outcross") = in_outcross,
        Rcpp::Named("stringsAsFactors") = false);
    Chain const &c = probe->c;
    res.attr("outcross_exchange") = Rcpp::IntegerVector::create(
        Rcpp::Named("absorb_attempt") = c.outcross_absorb_attempt,
        Rcpp::Named("absorb_accept") = c.outcross_absorb_accept,
        Rcpp::Named("release_attempt") = c.outcross_release_attempt,
        Rcpp::Named("release_accept") = c.outcross_release_accept);
    return res;
}

/// A successive-conditional (Geweke 2004) chain on a single chain built
/// from run_mcmc's argument list: each step is one sweep given the data,
/// then fresh data given the latent genotypes from the presence/absence
/// observation model (redraw_observations). Its draws of the state then
/// follow the prior, so their summaries can be compared with draws from a
/// prior simulator; a move that does not keep its conditional shows as a
/// gap. After `burn` steps, every `thin`-th of `sweeps` steps records the
/// state's summaries (a row of `summaries`; see ChainProbe::summaries)
/// and, with `keep_data`, the data (an element of `data`, as run_mcmc's
/// `data` takes it). With `continue_sweeps` > 0 the chain then also
/// continues from each recorded state with the data frozen, as a fit
/// started from an exact draw of the posterior of those data would: its
/// summaries every `continue_thin` sweeps are an element of `continued`.
/// The Geweke chain resumes from where the continuation stopped, which is
/// still a step of the joint. Sweeps are counted as run_mcmc counts them,
/// so clone formation and adaptation follow the arguments' burn-in. The
/// moves named in `skip` (MCMC::skipped_moves) are left out of every sweep.
/// With `reload_every` > 0 the run saves its state after every that many
/// successive-conditional steps via MCMC::save_state() and loads it into a
/// freshly constructed load-mode MCMC (MCMC::for_load()), reusing the
/// existing GenotypingData so the reloaded run sees the redrawn data: a
/// field the checkpoint misses, or a load that changes the target, shows as
/// a gap in the summaries.
///
/// The chain starts where run_mcmc's initialisation puts it, unless `start`
/// gives the state of a prior simulator's draw whose data `args` holds:
/// `coi`, `eps_neg` and `eps_pos` per sample; `latent`, [sample][locus] of
/// 0-based alleles; `carried`, [sample] of 0-based clone ids; `founders`, a
/// loci x clones matrix of 0-based alleles; `family`, 0-based per clone
/// (-1 for none); `freqs`, [locus] (K = 1), or at K > 1 `z` (0-based),
/// `pi`, `drift` per population, `p_anc` [locus] and `tables`
/// [population][locus]; and `coi_rate`, `rho`, `gamma`, `eta`, with clone
/// families `group_drift` (F) and `xi`; with descent shares, optionally
/// `descent` (each clone's level) with `partial_member_rate`, and with
/// outcrosses `outcross` (each clone's id, 0 outside a block of two or
/// more), and with two parents optionally `likeness` (each family's parent
/// likeness, by 0-based family; drawn from its prior if not given). With
/// related strains (`allow_relatedness`) it needs `r` per
/// sample too. The chain is then a draw of the joint from its first
/// sweep, so its summaries follow the prior from the start however slowly
/// it mixes. Run it with no burn-in in `args`, so that no move adapts and
/// families are not held.
// [[Rcpp::export]]
Rcpp::List geweke_probe(Rcpp::List args, int burn, int sweeps, int thin,
                        bool keep_data = false, int continue_sweeps = 0,
                        int continue_thin = 1,
                        Rcpp::CharacterVector skip = Rcpp::CharacterVector::create(),
                        Rcpp::Nullable<Rcpp::List> start = R_NilValue,
                        int reload_every = 0)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (params.count_observation)
    {
        Rcpp::stop("the probe redraws presence/absence data");
    }
    if (thin < 1 or continue_thin < 1 or sweeps < 0 or burn < 0 or
        continue_sweeps < 0 or reload_every < 0)
    {
        Rcpp::stop("`thin` and `continue_thin` must be positive, the counts non-negative");
    }
    const auto skipped = Rcpp::as<std::vector<std::string>>(skip);
    auto mcmc = std::make_unique<MCMC>(genotyping_data, params);
    struct UniqueMcmcShutdownGuard
    {
        std::unique_ptr<MCMC> &m;
        ~UniqueMcmcShutdownGuard()
        {
            if (m)
            {
                m->shutdown_pool();
            }
        }
    } shutdown_guard{mcmc};
    if (mcmc->initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    mcmc->skipped_moves = skipped;
    auto probe = std::make_unique<ChainProbe>(mcmc->chains[0]);
    if (start.isNotNull())
    {
        const Rcpp::List given(start);
        if ((params.allow_relatedness and !given.containsElementNamed("r")) or
            params.co_transmission or !params.clone_sharing or
            (params.num_populations > 1 and
             (params.hierarchical_drift or params.population_coi)))
        {
            Rcpp::stop(
                "`start` takes clone sharing with independent strains or related "
                "strains given `r`, and at K > 1 a fixed drift prior and one mean COI");
        }
        probe->put_start_state(Rcpp::List(start));
    }
    const auto names = ChainProbe::summary_names();
    const int num_columns = static_cast<int>(names.size());
    const auto as_matrix = [&](std::vector<std::vector<double>> const &rows) {
        Rcpp::NumericMatrix out(static_cast<int>(rows.size()), num_columns);
        for (int r = 0; r < static_cast<int>(rows.size()); ++r)
        {
            for (int q = 0; q < num_columns; ++q)
            {
                out(r, q) = rows[r][q];
            }
        }
        Rcpp::colnames(out) = Rcpp::wrap(names);
        return out;
    };

    std::vector<std::vector<double>> recorded;
    // With the site field: its hyperparameters, locus 1's ancestral table's
    // first entry and the first and last sites' locus 1 tables' first
    // entries.
    std::vector<std::vector<double>> field_rows;
    Rcpp::List data;
    Rcpp::List continued;
    int iteration = 0;
    for (int step = 0; step < burn + sweeps; ++step)
    {
        mcmc->sweep(probe->c, iteration, mcmc->phase_for_step(iteration),
                    mcmc->split_merge_due(iteration));
        ++iteration;
        probe->redraw_observations();
        if (reload_every > 0 and (step + 1) % reload_every == 0)
        {
            // Reuse genotyping_data so its static members keep the redrawn data.
            Rcpp::List state = mcmc->save_state();
            probe.reset();
            mcmc = MCMC::for_load(genotyping_data, params);
            mcmc->skipped_moves = skipped;
            mcmc->load_state(state);
            probe = std::make_unique<ChainProbe>(mcmc->chains[0]);
        }
        if (step < burn or (step - burn) % thin != 0)
        {
            continue;
        }
        recorded.push_back(probe->summaries());
        if (params.site_field)
        {
            auto const &f = probe->c.site_field();
            field_rows.push_back({f.variance, f.length, f.nugget, probe->c.p_anc[0][0],
                                  probe->c.p[0][0][0],
                                  probe->c.p[params.num_populations - 1][0][0]});
        }
        if (keep_data)
        {
            data.push_back(ChainProbe::observations());
        }
        if (continue_sweeps > 0)
        {
            std::vector<std::vector<double>> rows;
            for (int t = 1; t <= continue_sweeps; ++t)
            {
                mcmc->sweep(probe->c, iteration, mcmc->phase_for_step(iteration),
                            mcmc->split_merge_due(iteration));
                ++iteration;
                if (t % continue_thin == 0)
                {
                    rows.push_back(probe->summaries());
                }
            }
            continued.push_back(as_matrix(rows));
        }
    }
    Rcpp::NumericMatrix field(static_cast<int>(field_rows.size()), 6);
    for (int r = 0; r < field.nrow(); ++r)
    {
        for (int q = 0; q < 6; ++q)
        {
            field(r, q) = field_rows[r][q];
        }
    }
    Rcpp::colnames(field) = Rcpp::CharacterVector::create(
        "variance", "length", "nugget", "anc", "first_site", "last_site");
    return Rcpp::List::create(Rcpp::Named("summaries") = as_matrix(recorded),
                              Rcpp::Named("data") = data,
                              Rcpp::Named("continued") = continued,
                              Rcpp::Named("site_field") = field);
}

/// Runs `sweeps` sweeps of a single chain built from run_mcmc's argument
/// list (counted as run_mcmc counts them, burn-in first) and times each
/// move after the first `warmup` sweeps: the wall time from the previous
/// move's end to its own, so the first move carries the sweep's resync. One
/// row per move, with its total seconds and how many timed sweeps ran it.
// [[Rcpp::export]]
Rcpp::DataFrame sweep_timing_probe(Rcpp::List args, int warmup, int sweeps)
{
    using clock = std::chrono::steady_clock;
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    MCMC::PoolSession pool_session(mcmc);
    Chain &chain = mcmc.chains[0];
    std::vector<std::string> moves;
    std::vector<double> seconds;
    std::vector<int> runs;
    auto last = clock::now();
    const MCMC::MoveHook time = [&](const char *move) {
        const auto now = clock::now();
        const double t = std::chrono::duration<double>(now - last).count();
        auto at = std::find(moves.begin(), moves.end(), move);
        if (at == moves.end())
        {
            moves.emplace_back(move);
            seconds.push_back(t);
            runs.push_back(1);
        }
        else
        {
            seconds[at - moves.begin()] += t;
            runs[at - moves.begin()] += 1;
        }
        last = clock::now();
    };
    for (int s = 0; s < warmup; ++s)
    {
        mcmc.sweep(chain, s, mcmc.phase_for_step(s), mcmc.split_merge_due(s));
    }
    for (int s = warmup; s < warmup + sweeps; ++s)
    {
        last = clock::now();
        mcmc.sweep(chain, s, mcmc.phase_for_step(s), mcmc.split_merge_due(s),
                   time);
    }
    return Rcpp::DataFrame::create(
        Rcpp::Named("move") = moves, Rcpp::Named("seconds") = seconds,
        Rcpp::Named("runs") = runs, Rcpp::Named("stringsAsFactors") = false);
}

/// The exact posterior over the clone state of a tiny chain, everything
/// else fixed (see clone_slot_probe).
class ChainProbe::CloneStateEnumeration
{
   public:
    /// A clone state without slot positions or ids: each clone's carriers
    /// and founders, and with families each clone's family (any numbering).
    struct State
    {
        std::vector<std::vector<int>> carriers;
        std::vector<std::vector<int>> founders;
        std::vector<int> family;
        // With free origins, each clone's origin; empty otherwise.
        std::vector<int> origin;
        // With descent shares, each clone's level (0 outside the family
        // process); empty otherwise.
        std::vector<int> descent;
        // With outcrosses, each clone's block among its family's partial
        // members: 0 for a block of one (and for a member or a clone in no
        // family), else an id its block of two or more shares (any
        // numbering); empty otherwise.
        std::vector<int> outcross;
        // With two origins, each clone's outsider origin where the law
        // reads it (a partial member in a family, one for the clones of an
        // outcross), -1 where it enters only its prior and is summed out;
        // empty otherwise.
        std::vector<int> outsider;
        // With two parents, each clone's family's parent likeness where the
        // law reads it (a family of two or more clones), as an index into
        // the chain's likeness points (Chain::likeness_points_), -1 where
        // it enters only its prior and is summed out; empty otherwise.
        std::vector<int> likeness;
        // With sides, each clone's side where the law reads it (a family
        // of two or more clones; one for the clones of an outcross), -1
        // where it enters only its prior and is summed out; empty
        // otherwise.
        std::vector<int> side;
    };

    explicit CloneStateEnumeration(Chain &chain) : c(chain)
    {
        const int num_samples = static_cast<int>(c.z.size());
        for (int i = 0; i < num_samples; ++i)
        {
            const int n = std::min(c.m[i], c.params.max_shared_clones);
            for (int s = 0; s < n; ++s)
            {
                slot_sample.push_back(i);
            }
        }
        assign.assign(slot_sample.size(), -1);
        enumerate(0, 0);
        double mx = -std::numeric_limits<double>::infinity();
        for (auto const &kv : log_weight)
        {
            mx = std::max(mx, log_sum(kv.second));
        }
        double total = 0.0;
        for (auto const &kv : log_weight)
        {
            total += std::exp(log_sum(kv.second) - mx);
        }
        for (auto const &kv : log_weight)
        {
            keys.push_back(kv.first);
            log_marginal.push_back(log_sum(kv.second));
            prob.push_back(std::exp(log_sum(kv.second) - mx) / total);
            states.push_back(rep.at(kv.first));
        }
    }

    /// Canonical key of a state: its clones as (carriers, founders), sorted,
    /// and with families, after a "|", each family as its clones' keys,
    /// and with outcrosses, after a "/" in the family, each block of two or
    /// more as its clones' keys in brackets. A positive outcross id outside
    /// any family is marked "!", which no enumerated state has.
    static std::string key_of(State const &s)
    {
        std::vector<std::string> parts;
        for (std::size_t b = 0; b < s.carriers.size(); ++b)
        {
            parts.push_back(part_key(s, b));
        }
        std::vector<std::string> families;
        bool stray = false;
        if (!s.family.empty())
        {
            // A clone outside the family process is in no family (-1).
            std::map<int, std::vector<std::string>> members;
            std::map<std::pair<int, int>, std::vector<std::string>> blocks;
            for (std::size_t b = 0; b < parts.size(); ++b)
            {
                const int cross = s.outcross.empty() ? 0 : s.outcross[b];
                if (s.family[b] >= 0)
                {
                    members[s.family[b]].push_back(parts[b]);
                    if (cross > 0)
                    {
                        blocks[{s.family[b], cross}].push_back(parts[b]);
                    }
                }
                stray = stray or (s.family[b] < 0 and cross > 0);
            }
            for (auto &kv : members)
            {
                std::sort(kv.second.begin(), kv.second.end());
                std::string fam = "(";
                for (auto const &part : kv.second)
                {
                    fam += part + "+";
                }
                if (!s.outcross.empty())
                {
                    std::vector<std::string> crosses;
                    for (auto &bl : blocks)
                    {
                        if (bl.first.first != kv.first)
                        {
                            continue;
                        }
                        std::sort(bl.second.begin(), bl.second.end());
                        std::string cross = "[";
                        for (auto const &part : bl.second)
                        {
                            cross += part + "+";
                        }
                        crosses.push_back(cross + "]");
                    }
                    std::sort(crosses.begin(), crosses.end());
                    fam += "/";
                    for (auto const &cross : crosses)
                    {
                        fam += cross;
                    }
                }
                families.push_back(fam + ")");
            }
            std::sort(families.begin(), families.end());
        }
        std::sort(parts.begin(), parts.end());
        std::string res = stray ? "!" : "";
        for (auto const &part : parts)
        {
            res += part + ";";
        }
        if (!s.family.empty())
        {
            res += "|";
            for (auto const &fam : families)
            {
                res += fam;
            }
        }
        return res;
    }

    State chain_state() const
    {
        State s;
        for (std::size_t k = 0; k < c.clones_.size(); ++k)
        {
            if (!c.clones_[k].is_live())
            {
                continue;
            }
            std::vector<int> carriers;
            for (std::size_t i = 0; i < c.carried_clones.size(); ++i)
            {
                auto const &held = c.carried_clones[i];
                if (std::find(held.begin(), held.end(), static_cast<int>(k)) !=
                    held.end())
                {
                    carriers.push_back(static_cast<int>(i));
                }
            }
            s.carriers.push_back(carriers);
            s.founders.push_back(c.clone_founders[k]);
            if (c.families_active())
            {
                s.family.push_back(c.clones_[k].family);
            }
            if (c.params.free_origin)
            {
                s.origin.push_back(c.clones_[k].population);
            }
            if (c.descent_active())
            {
                s.descent.push_back(c.in_family(static_cast<int>(k))
                                        ? c.clones_[k].descent
                                        : Chain::full_member_descent);
            }
            // The id as the chain holds it: key_of reads the blocks.
            if (c.outcross_active())
            {
                s.outcross.push_back(c.clones_[k].outcross);
            }
            if (c.two_origins())
            {
                const bool read = c.families_active() and
                                  c.in_family(static_cast<int>(k)) and
                                  c.clones_[k].is_partial();
                s.outsider.push_back(read ? c.clones_[k].outsider : Chain::no_population);
            }
            if (c.likeness_active() and c.families_active())
            {
                const int g = c.clones_[k].family;
                int index = -1;
                if (g != Chain::no_family and c.families_[g].clones >= 2)
                {
                    auto const &points = c.likeness_points_;
                    index = static_cast<int>(
                        std::find(points.begin(), points.end(), c.families_[g].likeness) -
                        points.begin());
                }
                s.likeness.push_back(index);
            }
            if (c.sides_active() and c.families_active())
            {
                const int g = c.clones_[k].family;
                s.side.push_back(g != Chain::no_family and c.families_[g].clones >= 2
                                     ? Chain::side_index(c.clones_[k].side)
                                     : -1);
            }
        }
        return s;
    }

    /// The chain's prior of what the law does not read, which the
    /// enumeration sums out: the outsider origins of the units whose
    /// outsider origin it does not read, and the parent likeness of each
    /// family of one clone.
    static double unread_log_prior(Chain const &c)
    {
        double res = 0.0;
        for (std::size_t g = 0; c.likeness_active() and g < c.families_.size(); ++g)
        {
            if (c.families_[g].clones == 1)
            {
                res += c.likeness_log_prior(c.families_[g].likeness);
            }
        }
        // The side of a family of one's clone.
        for (int k = 0; c.sides_active() and k < static_cast<int>(c.clones_.size()); ++k)
        {
            if (c.in_family(k) and c.families_[c.clones_[k].family].clones == 1)
            {
                res += c.lone_side_log_density(k);
            }
        }
        if (!c.two_origins())
        {
            return res;
        }
        for (const int u : c.outsider_units())
        {
            if (!(c.families_active() and c.in_family(u) and c.clones_[u].is_partial()))
            {
                res += c.outsider_log_prior(c.clones_[u].outsider, c.clones_[u].population);
            }
        }
        return res;
    }

    /// Put a state in the chain under clone ids 0, 1, ... and rescore every
    /// term: uniformly random ids, or with `shuffle_ids` false the ids in
    /// the state's own order. The chain does not keep its ids exchangeable
    /// (a new clone takes the lowest free id), so a move must keep the
    /// posterior over the clone state whatever the ids say: fixed ids test
    /// that, where random ids would hide a move that visits clones in id
    /// order.
    void set_chain_state(State const &s, bool shuffle_ids = true)
    {
        put_clone_state(c, s.carriers, s.founders, s.family, shuffle_ids, s.origin,
                        s.descent, s.outcross, s.outsider, s.likeness, {}, s.side);
    }

    // With two parents (parent law, second version, (c)), every parent
    // likeness, one of the chain's points, of each family of two or more
    // clones, s.likeness set for each and -1 for the other clones: a family
    // of one's founders do not read it, so its prior sums to 1. One call
    // otherwise.
    template <class Emit>
    void each_likeness(State &s, Emit &&emit)
    {
        s.likeness.clear();
        if (!c.likeness_active() or s.family.empty())
        {
            each_side(s, emit);
            return;
        }
        const int n = static_cast<int>(s.carriers.size());
        std::map<int, int> size;
        for (int b = 0; b < n; ++b)
        {
            if (s.family[b] >= 0)
            {
                ++size[s.family[b]];
            }
        }
        std::vector<int> read;
        for (auto const &[g, count] : size)
        {
            if (count >= 2)
            {
                read.push_back(g);
            }
        }
        const int points = static_cast<int>(c.likeness_points_.size());
        long combos = 1;
        for (std::size_t q = 0; q < read.size(); ++q)
        {
            combos *= points;
        }
        for (long t = 0; t < combos; ++t)
        {
            s.likeness.assign(n, -1);
            long rem = t;
            for (const int g : read)
            {
                const int j = static_cast<int>(rem % points);
                rem /= points;
                for (int b = 0; b < n; ++b)
                {
                    if (s.family[b] == g)
                    {
                        s.likeness[b] = j;
                    }
                }
            }
            each_side(s, emit);
        }
        s.likeness.clear();
    }

    // With sides (parent law, second version, (b)), every side of each
    // unit of a family of two or more clones (a member, a partial member
    // alone in its block, an outcross), but none with two members of one
    // family at one side, s.side set for each and -1 for the other clones:
    // a family of one's founders do not read its clone's side, whose prior
    // then sums to 1. One call otherwise.
    template <class Emit>
    void each_side(State &s, Emit &&emit)
    {
        s.side.clear();
        if (!c.sides_active() or s.family.empty())
        {
            emit();
            return;
        }
        const int n = static_cast<int>(s.carriers.size());
        std::map<int, int> size;
        for (int b = 0; b < n; ++b)
        {
            if (s.family[b] >= 0)
            {
                ++size[s.family[b]];
            }
        }
        std::vector<std::vector<int>> units;
        std::map<std::pair<int, int>, int> unit_of_block;
        for (int b = 0; b < n; ++b)
        {
            if (s.family[b] < 0 or size[s.family[b]] < 2)
            {
                continue;
            }
            const int block = s.outcross.empty() ? 0 : s.outcross[b];
            if (block > 0)
            {
                const auto at = unit_of_block.find({s.family[b], block});
                if (at != unit_of_block.end())
                {
                    units[at->second].push_back(b);
                    continue;
                }
                unit_of_block[{s.family[b], block}] = static_cast<int>(units.size());
            }
            units.push_back({b});
        }
        long combos = 1;
        for (std::size_t u = 0; u < units.size(); ++u)
        {
            combos *= 3;
        }
        for (long t = 0; t < combos; ++t)
        {
            s.side.assign(n, -1);
            long rem = t;
            std::map<std::pair<int, int>, int> held;
            bool allowed = true;
            for (auto const &unit : units)
            {
                const int side = static_cast<int>(rem % 3);
                rem /= 3;
                for (const int b : unit)
                {
                    s.side[b] = side;
                }
                const int b = unit[0];
                const bool member = s.descent.empty() or s.descent[b] == 0;
                if (member and side != 0 and ++held[{s.family[b], side}] > 1)
                {
                    allowed = false;
                }
            }
            if (allowed)
            {
                emit();
            }
        }
        s.side.clear();
    }

    // The sides' prior of family g's clones in `s` (each_side): each
    // unit's side, and the members' normaliser Z_n; 0 where the sides are
    // summed out.
    double side_log_weight(State const &s, int g) const
    {
        if (s.side.empty())
        {
            return 0.0;
        }
        double w = 0.0;
        int members = 0;
        std::set<int> blocks;
        for (std::size_t b = 0; b < s.side.size(); ++b)
        {
            if (s.family[b] != g or s.side[b] < 0)
            {
                continue;
            }
            const bool member = s.descent.empty() or s.descent[b] == 0;
            const int block = s.outcross.empty() ? 0 : s.outcross[b];
            members += member;
            if (block > 0 and !blocks.insert(block).second)
            {
                continue;
            }
            w += member ? c.member_side_log_prior(s.side[b])
                        : c.partial_side_log_prior(s.side[b]);
        }
        return w - c.member_side_log_norm(members);
    }

    // Every assignment of descent levels to the clones in families (with
    // descent shares; one call otherwise), s.descent set for each.
    template <class Emit>
    void each_descent(State &s, bool families, Emit &&emit)
    {
        const int n = static_cast<int>(s.carriers.size());
        s.descent.clear();
        if (!c.descent_active())
        {
            each_likeness(s, emit);
            return;
        }
        std::vector<int> in;
        for (int b = 0; families and b < n; ++b)
        {
            if (s.family[b] >= 0)
            {
                in.push_back(b);
            }
        }
        const int levels = c.descent_levels() + 1;
        long combos = 1;
        for (std::size_t q = 0; q < in.size(); ++q)
        {
            combos *= levels;
        }
        for (long t = 0; t < combos; ++t)
        {
            s.descent.assign(n, 0);
            long rem = t;
            for (const int b : in)
            {
                s.descent[b] = static_cast<int>(rem % levels);
                rem /= levels;
            }
            each_outcross(s, families, emit);
        }
        s.descent.clear();
    }

    // With outcrosses (ADR-0017, step 8), every partition of each family's
    // partial members (level above 0) into blocks, s.outcross set for each:
    // a block of one is 0, a block of two or more an id of its own. One
    // call otherwise.
    template <class Emit>
    void each_outcross(State &s, bool families, Emit &&emit)
    {
        s.outcross.clear();
        if (!c.outcross_active())
        {
            each_outsider(s, emit);
            return;
        }
        const int n = static_cast<int>(s.carriers.size());
        std::map<int, std::vector<int>> partial;
        for (int b = 0; families and b < n; ++b)
        {
            if (s.family[b] >= 0 and s.descent[b] != 0)
            {
                partial[s.family[b]].push_back(b);
            }
        }
        std::vector<std::vector<int>> clones;
        std::vector<std::vector<std::vector<int>>> partitions;
        for (auto const &kv : partial)
        {
            clones.push_back(kv.second);
            partitions.push_back(set_partitions(static_cast<int>(kv.second.size())));
        }
        std::vector<std::size_t> pick(clones.size(), 0);
        while (true)
        {
            s.outcross.assign(n, 0);
            int next_id = 1;
            for (std::size_t f = 0; f < clones.size(); ++f)
            {
                auto const &part = partitions[f][pick[f]];
                const int blocks =
                    part.empty() ? 0 : *std::max_element(part.begin(), part.end()) + 1;
                for (std::size_t q = 0; q < part.size(); ++q)
                {
                    if (std::count(part.begin(), part.end(), part[q]) >= 2)
                    {
                        s.outcross[clones[f][q]] = next_id + part[q];
                    }
                }
                next_id += blocks;
            }
            each_outsider(s, emit);
            std::size_t f = 0;
            while (f < pick.size() and ++pick[f] == partitions[f].size())
            {
                pick[f++] = 0;
            }
            if (f == pick.size())
            {
                break;
            }
        }
        s.outcross.clear();
    }

    // With two origins (parent law, second version, (a)), every outsider
    // origin of each unit whose founders read it, a partial member in a
    // family outside an outcross or an outcross, s.outsider set for each
    // and -1 for the other clones: a member's or a clone's in no family
    // enters only its prior, which sums to 1. One call otherwise.
    template <class Emit>
    void each_outsider(State &s, Emit &&emit)
    {
        s.outsider.clear();
        if (!c.two_origins())
        {
            each_likeness(s, emit);
            return;
        }
        const int n = static_cast<int>(s.carriers.size());
        const int sites = static_cast<int>(c.p.size());
        std::vector<std::vector<int>> units;
        std::map<int, int> unit_of_block;
        for (int b = 0; b < n; ++b)
        {
            if (s.family.empty() or s.family[b] < 0 or s.descent[b] == 0)
            {
                continue;
            }
            const int block = s.outcross.empty() ? 0 : s.outcross[b];
            if (block > 0)
            {
                const auto at = unit_of_block.find(block);
                if (at != unit_of_block.end())
                {
                    units[at->second].push_back(b);
                    continue;
                }
                unit_of_block[block] = static_cast<int>(units.size());
            }
            units.push_back({b});
        }
        long combos = 1;
        for (std::size_t u = 0; u < units.size(); ++u)
        {
            combos *= sites;
        }
        for (long t = 0; t < combos; ++t)
        {
            s.outsider.assign(n, -1);
            long rem = t;
            for (auto const &unit : units)
            {
                const int e = static_cast<int>(rem % sites);
                rem /= sites;
                for (const int b : unit)
                {
                    s.outsider[b] = e;
                }
            }
            each_likeness(s, emit);
        }
        s.outsider.clear();
    }

    // The outsider origins' prior, once for each unit (each_outsider)
    // given its origin; 0 without two origins.
    double outsider_log_weight(State const &s) const
    {
        double w = 0.0;
        std::set<int> blocks;
        for (std::size_t b = 0; b < s.outsider.size(); ++b)
        {
            const int block = s.outcross.empty() ? 0 : s.outcross[b];
            if (s.outsider[b] < 0 or (block > 0 and !blocks.insert(block).second))
            {
                continue;
            }
            w += c.outsider_log_prior(s.outsider[b], s.origin[b]);
        }
        return w;
    }

    /// log of the number of permutations of identical clones (same
    /// carriers and founders) that keep the families, and with outcrosses
    /// the blocks of two or more: without families, the
    /// product of k! over each class of k identical clones. The positioned
    /// states a state stands for are fewer by that factor than the slot
    /// term's falling factorials count, and of the family partitions of a
    /// positioned state's clones, that many give one state.
    static double log_automorphisms(State const &s)
    {
        const int n = static_cast<int>(s.carriers.size());
        std::vector<std::string> parts;
        for (int b = 0; b < n; ++b)
        {
            parts.push_back(part_key(s, b));
        }
        std::vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 0);
        int count = 0;
        do
        {
            bool keeps = true;
            for (int a = 0; keeps and a < n; ++a)
            {
                keeps = parts[perm[a]] == parts[a];
                for (int b = 0; keeps and b < n and !s.family.empty(); ++b)
                {
                    keeps = (s.family[a] == s.family[b]) ==
                            (s.family[perm[a]] == s.family[perm[b]]);
                }
                for (int b = 0; keeps and b < n and !s.outcross.empty(); ++b)
                {
                    const auto crossed = [&](int x, int y) {
                        return s.outcross[x] > 0 and s.outcross[x] == s.outcross[y];
                    };
                    keeps = crossed(a, b) == crossed(perm[a], perm[b]);
                }
            }
            count += keeps;
        } while (std::next_permutation(perm.begin(), perm.end()));
        return std::log(static_cast<double>(count));
    }

    std::vector<std::string> keys;
    std::vector<double> log_marginal;
    std::vector<double> prob;
    std::vector<State> states;
    int positioned_states = 0;

   private:
    static std::string part_key(State const &s, std::size_t b)
    {
        std::string res = clone_key(s.carriers[b], s.founders[b]);
        if (!s.origin.empty())
        {
            res += "@" + std::to_string(s.origin[b]);
        }
        if (!s.descent.empty())
        {
            res += "~" + std::to_string(s.descent[b]);
        }
        if (!s.outsider.empty() and s.outsider[b] >= 0)
        {
            res += "^" + std::to_string(s.outsider[b]);
        }
        if (!s.likeness.empty() and s.likeness[b] >= 0)
        {
            res += "h" + std::to_string(s.likeness[b]);
        }
        if (!s.side.empty() and s.side[b] >= 0)
        {
            res += "s" + std::to_string(s.side[b]);
        }
        return res;
    }

    static std::string clone_key(std::vector<int> carriers,
                                 std::vector<int> const &founders)
    {
        std::sort(carriers.begin(), carriers.end());
        std::string res = "{";
        for (std::size_t q = 0; q < carriers.size(); ++q)
        {
            res += (q ? "," : "") + std::to_string(carriers[q]);
        }
        res += "}";
        for (const int f : founders)
        {
            res += ":" + std::to_string(f);
        }
        return res;
    }

    static double log_sum(std::vector<double> const &x)
    {
        double mx = -std::numeric_limits<double>::infinity();
        for (const double v : x)
        {
            mx = std::max(mx, v);
        }
        double total = 0.0;
        for (const double v : x)
        {
            total += std::exp(v - mx);
        }
        return mx + std::log(total);
    }

    // Each slot in turn either empty (-1) or a block of a set partition of
    // the filled slots in restricted-growth form; a block takes at most one
    // slot of a sample, and samples of one population.
    void enumerate(std::size_t pos, int num_blocks)
    {
        if (pos == slot_sample.size())
        {
            score_partition(num_blocks);
            return;
        }
        const int i = slot_sample[pos];
        for (int b = -1; b <= num_blocks; ++b)
        {
            bool ok = true;
            for (std::size_t q = 0; q < pos and b >= 0; ++q)
            {
                if (assign[q] == b)
                {
                    ok = ok and slot_sample[q] != i and
                         (c.params.free_origin or c.z[slot_sample[q]] == c.z[i]);
                }
            }
            if (!ok)
            {
                continue;
            }
            assign[pos] = b;
            enumerate(pos + 1, b == num_blocks ? num_blocks + 1 : num_blocks);
        }
        assign[pos] = -1;
    }

    // The positioned model: each slot filled with probability rho, the
    // filled slots partitioned by the Chinese restaurant process, each
    // block's founders drawn from its population's table, and each
    // sample's transmission terms taking the founders of its blocks.
    void score_partition(int num_blocks)
    {
        const double rho = c.clone_fill_rate;
        const double gamma = c.clone_concentration;
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        const int num_samples = static_cast<int>(c.z.size());
        State s;
        s.carriers.assign(num_blocks, {});
        int filled = 0;
        for (std::size_t q = 0; q < assign.size(); ++q)
        {
            if (assign[q] >= 0)
            {
                s.carriers[assign[q]].push_back(slot_sample[q]);
                ++filled;
            }
        }
        const int empty = static_cast<int>(assign.size()) - filled;
        double prior = filled * std::log(rho) + empty * std::log1p(-rho) +
                       num_blocks * std::log(gamma) + std::lgamma(gamma) -
                       std::lgamma(gamma + filled);
        for (auto const &carriers : s.carriers)
        {
            prior += std::lgamma(static_cast<double>(carriers.size()));
        }
        int combos = 1;
        for (int b = 0; b < num_blocks; ++b)
        {
            for (int l = 0; l < num_loci; ++l)
            {
                combos *= c.genotyping_data.num_alleles[l];
            }
        }
        // Every clone with a carrier joins a family; while families are held
        // no clone is in one (-1).
        const bool families = c.families_active();
        const std::size_t min_carriers = 1;
        std::vector<int> shared;
        for (int b = 0; b < num_blocks; ++b)
        {
            if (s.carriers[b].size() >= min_carriers)
            {
                shared.push_back(b);
            }
        }
        std::vector<std::vector<int>> family_partitions(1);
        if (families)
        {
            family_partitions.clear();
            for (auto const &part : set_partitions(static_cast<int>(shared.size())))
            {
                std::vector<int> family(num_blocks, -1);
                for (std::size_t q = 0; q < shared.size(); ++q)
                {
                    family[shared[q]] = part[q];
                }
                family_partitions.push_back(family);
            }
        }
        s.founders.assign(num_blocks, std::vector<int>(num_loci, 0));
        std::vector<int> founders;
        for (int t = 0; t < combos; ++t)
        {
            int rem = t;
            double w = prior;
            for (int b = 0; b < num_blocks; ++b)
            {
                const int k = c.z[s.carriers[b][0]];
                for (int l = 0; l < num_loci; ++l)
                {
                    const int a = rem % c.genotyping_data.num_alleles[l];
                    rem /= c.genotyping_data.num_alleles[l];
                    s.founders[b][l] = a;
                    if (!families and !c.params.free_origin)
                    {
                        w += std::log(static_cast<double>(c.p[k][l][a]));
                    }
                }
            }
            for (int i = 0; i < num_samples; ++i)
            {
                for (int l = 0; l < num_loci; ++l)
                {
                    if (c.genotyping_data.is_missing(l, i))
                    {
                        continue;
                    }
                    founders.clear();
                    for (int b = 0; b < num_blocks; ++b)
                    {
                        auto const &cs = s.carriers[b];
                        if (std::find(cs.begin(), cs.end(), i) != cs.end())
                        {
                            founders.push_back(s.founders[b][l]);
                        }
                    }
                    w += c.sample_temp(i) * c.calc_transmission_process(
                                      c.latent_genotypes_new[l][i],
                                      c.p[c.z[i]][l], c.sample_law(i), founders);
                }
            }
            for (auto const &family : family_partitions)
            {
                if (c.params.free_origin)
                {
                    add_origins(s, family, families, w);
                    continue;
                }
                // A family's clones share a population.
                bool one_population = true;
                for (int b = 0; families and one_population and b < num_blocks; ++b)
                {
                    for (int b2 = 0; one_population and b2 < b; ++b2)
                    {
                        one_population = family[b] < 0 or family[b] != family[b2] or
                                         c.z[s.carriers[b][0]] ==
                                             c.z[s.carriers[b2][0]];
                    }
                }
                if (!one_population)
                {
                    continue;
                }
                s.family = family;
                each_descent(s, families, [&] {
                    const double wf = families ? w + family_log_weight(s) : w;
                    const std::string key = key_of(s);
                    log_weight[key].push_back(wf);
                    rep.emplace(key, s);
                    ++positioned_states;
                });
            }
        }
    }

    // With free origins: every origin of each family (or, while families
    // are held, of each clone), each 1 / D, and the state's weight with its
    // founders' table terms under those origins.
    void add_origins(State &s, std::vector<int> const &family, bool families,
                     double w)
    {
        const int num_blocks = static_cast<int>(s.carriers.size());
        const int sites = static_cast<int>(c.p.size());
        const int units =
            families ? (num_blocks == 0
                            ? 0
                            : *std::max_element(family.begin(), family.end()) + 1)
                     : num_blocks;
        int combos = 1;
        for (int u = 0; u < units; ++u)
        {
            combos *= sites;
        }
        s.family = family;
        if (!families)
        {
            s.family.clear();
        }
        for (int t = 0; t < combos; ++t)
        {
            int rem = t;
            std::vector<int> unit_origin(units);
            for (int u = 0; u < units; ++u)
            {
                unit_origin[u] = rem % sites;
                rem /= sites;
            }
            s.origin.assign(num_blocks, 0);
            double wf = w - units * std::log(static_cast<double>(sites));
            for (int b = 0; b < num_blocks; ++b)
            {
                s.origin[b] = unit_origin[families ? family[b] : b];
                if (!families)
                {
                    for (std::size_t l = 0; l < c.genotyping_data.num_loci; ++l)
                    {
                        wf += std::log(
                            static_cast<double>(c.p[s.origin[b]][l][s.founders[b][l]]));
                    }
                }
            }
            each_descent(s, families, [&] {
                const double with_families =
                    (families ? wf + family_log_weight(s) : wf) + outsider_log_weight(s);
                const std::string key = key_of(s);
                log_weight[key].push_back(with_families);
                rep.emplace(key, s);
                ++positioned_states;
            });
        }
        s.origin.clear();
    }

    // Every partition of n clones into families, in restricted-growth form.
    static std::vector<std::vector<int>> set_partitions(int n)
    {
        std::vector<std::vector<int>> out;
        std::vector<int> f(n, 0);
        const auto grow = [&](auto &&self, int pos, int blocks) -> void {
            if (pos == n)
            {
                out.push_back(f);
                return;
            }
            for (int g = 0; g <= blocks; ++g)
            {
                f[pos] = g;
                self(self, pos + 1, g == blocks ? blocks + 1 : blocks);
            }
        };
        grow(grow, 0, 0);
        return out;
    }

    // The families' terms: the Chinese restaurant process over the n clones
    // in the family process with concentration delta(n) = (n - 1)(1 - xi) /
    // xi (one partition for n <= 1), and at each locus each family's
    // founders with the group table summed out, the Dirichlet-multinomial
    // with concentration theta = (1 - F) / F, and a family of one's
    // founders from the table.
    // A clone in no family has its founders from the table.
    double family_log_weight(State const &s) const
    {
        const double theta = (1.0 - c.urn_law.drift) / c.urn_law.drift;
        const double xi = c.family_joining_rate;
        const int n = static_cast<int>(s.family.size());
        const int num_families =
            n == 0 ? 0 : *std::max_element(s.family.begin(), s.family.end()) + 1;
        const int num_shared = static_cast<int>(
            std::count_if(s.family.begin(), s.family.end(),
                          [](int f) { return f >= 0; }));
        double w = 0.0;
        if (num_shared >= 2)
        {
            const double delta = (num_shared - 1) * (1.0 - xi) / xi;
            w = num_families * std::log(delta) + std::lgamma(delta) -
                std::lgamma(delta + num_shared);
        }
        // Each clone's descent level, in the family process.
        for (int b = 0; b < n and !s.descent.empty(); ++b)
        {
            if (s.family[b] >= 0)
            {
                w += c.descent_log_prior(s.descent[b]);
            }
        }
        for (int b = 0; b < n; ++b)
        {
            if (s.family[b] >= 0)
            {
                continue;
            }
            const int k = s.origin.empty() ? c.z[s.carriers[b][0]] : s.origin[b];
            for (std::size_t l = 0; l < c.genotyping_data.num_loci; ++l)
            {
                w += std::log(static_cast<double>(c.p[k][l][s.founders[b][l]]));
            }
        }
        for (int g = 0; g < num_families; ++g)
        {
            const int size = static_cast<int>(
                std::count(s.family.begin(), s.family.end(), g));
            w += std::lgamma(static_cast<double>(size));
            // With outcrosses (ADR-0017, step 8), the blocks of the family's
            // n partial members, a Chinese restaurant process at theta =
            // outcross_concentration:
            //   theta^blocks prod_blocks (size - 1)! / prod_(i < n) (theta + i).
            if (!s.outcross.empty())
            {
                const double theta = c.params.outcross_concentration;
                int partial_members = 0;
                int blocks = 0;
                std::map<int, int> block_size;
                for (int b = 0; b < n; ++b)
                {
                    if (s.family[b] != g or s.descent[b] == 0)
                    {
                        continue;
                    }
                    ++partial_members;
                    if (s.outcross[b] == 0)
                    {
                        ++blocks;
                    }
                    else
                    {
                        ++block_size[s.outcross[b]];
                    }
                }
                blocks += static_cast<int>(block_size.size());
                w += blocks * std::log(theta);
                for (auto const &kv : block_size)
                {
                    w += std::lgamma(static_cast<double>(kv.second));
                }
                for (int i = 0; i < partial_members; ++i)
                {
                    w -= std::log(theta + i);
                }
            }
            int k = -1;
            int likeness = -1;
            for (int b = 0; b < n; ++b)
            {
                if (s.family[b] == g)
                {
                    k = s.origin.empty() ? c.z[s.carriers[b][0]] : s.origin[b];
                    likeness = s.likeness.empty() ? -1 : s.likeness[b];
                }
            }
            // Its parent likeness's prior, where the law reads it, and its
            // clones' sides'.
            if (likeness >= 0)
            {
                w += c.likeness_point_log_prior_[likeness];
            }
            w += side_log_weight(s, g);
            for (std::size_t l = 0; l < c.genotyping_data.num_loci; ++l)
            {
                auto const &table = c.p[k][l];
                // The parent law, through the chain's law (its mass is
                // tested against enumeration in test-parent-law).
                if (c.urn_law.parents > 0)
                {
                    // With descent shares (ADR-0017, step 6) each clone's
                    // share; a member's other alleles are drawn from the
                    // family's origin's table, a partial member's from its
                    // outsider origin's with two origins (parent law,
                    // second version, (a)), for one clone alone too. With
                    // outcrosses each clone's block: an outcross's clones
                    // pass their block's id and a share of NaN, as the law
                    // must not read their levels; their other alleles' mass
                    // is a partial member's.
                    std::vector<int> founders;
                    std::vector<double> shares;
                    std::vector<double> fresh;
                    std::vector<int> crosses;
                    std::vector<int> sides;
                    bool crossed = false;
                    bool partial = false;
                    bool sided = false;
                    double total = 0.0;
                    for (const float pa : table)
                    {
                        total += pa;
                    }
                    for (int b = 0; b < n; ++b)
                    {
                        if (s.family[b] != g)
                        {
                            continue;
                        }
                        const int a = s.founders[b][l];
                        founders.push_back(a);
                        if (!s.side.empty())
                        {
                            sides.push_back(std::max(s.side[b], 0));
                            sided = sided or s.side[b] > 0;
                        }
                        if (!s.descent.empty())
                        {
                            const int level = s.descent[b];
                            shares.push_back(level == 0 ? 1.0 - c.urn_law.mismatch
                                                        : c.descent_grid_share(level));
                            if (level != 0 and !s.outsider.empty() and s.outsider[b] >= 0)
                            {
                                auto const &outside = c.p[s.outsider[b]][l];
                                double outside_total = 0.0;
                                for (const float pa : outside)
                                {
                                    outside_total += pa;
                                }
                                fresh.push_back(outside[a] / outside_total);
                            }
                            else
                            {
                                fresh.push_back(table[a] / total);
                            }
                            partial = partial or level != 0;
                        }
                        if (!s.outcross.empty())
                        {
                            crosses.push_back(s.outcross[b]);
                            if (s.outcross[b] > 0)
                            {
                                crossed = true;
                                shares.back() = std::numeric_limits<double>::quiet_NaN();
                            }
                        }
                    }
                    // With two parents, the family's parent likeness.
                    const double h = likeness >= 0 ? c.likeness_points_[likeness] : 0.0;
                    w += c.urn_law.collapsed_log_mass(table, founders, nullptr,
                                                      partial ? &shares : nullptr,
                                                      partial ? &fresh : nullptr,
                                                      crossed ? &crosses : nullptr, h,
                                                      sided ? &sides : nullptr);
                    continue;
                }
                std::vector<int> counts(table.size(), 0);
                for (int b = 0; b < n; ++b)
                {
                    if (s.family[b] == g)
                    {
                        ++counts[s.founders[b][l]];
                    }
                }
                if (size == 1)
                {
                    const int a = static_cast<int>(
                        std::max_element(counts.begin(), counts.end()) -
                        counts.begin());
                    w += std::log(static_cast<double>(table[a]));
                    continue;
                }
                double shape = 0.0;
                for (std::size_t a = 0; a < table.size(); ++a)
                {
                    const double alpha = theta * table[a];
                    shape += alpha;
                    w += std::lgamma(alpha + counts[a]) - std::lgamma(alpha);
                }
                w += std::lgamma(shape) - std::lgamma(shape + size);
            }
        }
        return w;
    }

    Chain &c;
    std::vector<int> slot_sample;
    std::vector<int> assign;
    std::map<std::string, std::vector<double>> log_weight;
    std::map<std::string, State> rep;
};

/// The clone moves against the exact posterior over the clone state, on a
/// tiny chain built from run_mcmc's argument list with its COI, labels and
/// latent genotypes set as given and everything else fixed (rho, gamma
/// and eta as given, the tables as initialised). The posterior is
/// enumerated from the positioned model (slots filled with rho, the
/// Chinese restaurant process over filled slots, at most one slot of a
/// sample per clone, founders from the table, the founder-aware
/// transmission terms), then positions are forgotten. With clone families,
/// every partition of the clones into families is enumerated too (the
/// Chinese restaurant process over the n clones with a carrier with
/// delta(n) = (n - 1)(1 - xi) / xi, F and xi as given), and the founders'
/// table term is the families': each family's founders take the
/// Dirichlet-multinomial with the group drift F = `group_drift`, the group
/// tables summed out as the clone moves sum them out. `draws` times, an exact draw goes
/// into the chain, `move` ("slots", "founders", "families", "split_merge"
/// for the clone split-merge, "kin" for the kin moves, "both" for the
/// first two, "all" for the four clone moves in the sweep's order, or
/// "sweep" for those and the kin moves) runs once, and the state it
/// leaves is counted: a kernel that keeps the
/// posterior leaves exact draws, so the counts are multinomial with the
/// enumerated probabilities. Several moves are run one after another on
/// one enumeration, `draws` each, and `count`, `outside`, `moved` and
/// `drift` are then lists by move. With descent shares every clone's
/// level is enumerated, and with outcrosses every partition of each
/// family's partial members into blocks (ADR-0017, steps 6 and 8);
/// `outcross_clones` gives each state's clones in a block of two or more,
/// `outcross_beside` whether a family holds an outcross beside another
/// clone, `absorbable` the families of two or more members beside another
/// family and `releasable` the outcrosses beside another clone of their
/// family (the outcross exchange's choices); "outcross" runs the outcross exchange, whose
/// attempts and acceptances by direction are in `exchange`.
/// `latent` is [sample][locus] of 0-based
/// alleles, `z` 0-based. With `shuffle_ids` false each draw keeps the ids
/// of its state's own order (see ChainProbe::set_chain_state). With
/// `hold_families`, families are held as in clone formation: the posterior
/// is clone sharing alone's, and the moves must keep it with every clone in
/// no family.
// [[Rcpp::export]]
Rcpp::List clone_slot_probe(Rcpp::List args, Rcpp::IntegerVector coi,
                            Rcpp::IntegerVector z, Rcpp::List latent,
                            double rho, double gamma, double eta, int draws,
                            Rcpp::CharacterVector move, double xi = 0.5,
                            bool shuffle_ids = true, bool hold_families = false,
                            double group_drift = 0.5,
                            Rcpp::NumericVector likeness = Rcpp::NumericVector::create(0.4),
                            Rcpp::NumericVector likeness_prior =
                                Rcpp::NumericVector::create(1.0),
                            double member_side = 0.3, double partial_side = 0.5)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_sharing)
    {
        Rcpp::stop("the probe needs clone_sharing = TRUE");
    }
    // Each move's flags: slots, founders, families, split_merge, kin,
    // outcross. "sweep" is every clone move, the kin moves too; "kin" the
    // kin moves alone (update_kin_tables, which needs kin_table_moves), a
    // few attempts a draw; "outcross" the outcross exchange alone
    // (update_outcross_exchange, which needs outcross), which "all" and
    // "sweep" run too when outcross is on.
    struct Kernel
    {
        bool slots, founders, families, split_merge, kin, outcross, outsiders, likeness,
            sides, status, phase;
    };
    std::vector<Kernel> kernels;
    for (const auto &name : move)
    {
        const std::string m = Rcpp::as<std::string>(name);
        const bool every = m == "all" or m == "sweep";
        const Kernel k{m == "slots" or m == "both" or every,
                       m == "founders" or m == "both" or every,
                       m == "families" or every,
                       m == "split_merge" or every,
                       m == "kin" or m == "sweep",
                       m == "outcross" or (every and params.outcross),
                       m == "outsiders" or every,
                       m == "likeness" or every,
                       m == "sides" or every,
                       m == "status" or (every and !params.outcross),
                       m == "phase" or every};
        if (k.kin and !params.kin_table_moves)
        {
            Rcpp::stop("the kin moves need kin_table_moves = TRUE");
        }
        if (m == "outcross" and !params.outcross)
        {
            Rcpp::stop("the outcross exchange needs outcross = TRUE");
        }
        if (!k.slots and !k.founders and !k.families and !k.split_merge and !k.kin and
            !k.outcross and !k.outsiders and !k.likeness and !k.sides and !k.status and
            !k.phase)
        {
            Rcpp::stop(
                "move must be \"slots\", \"founders\", \"families\", "
                "\"split_merge\", \"kin\", \"outcross\", \"outsiders\", "
                "\"likeness\", \"sides\", \"status\", \"phase\", \"both\", \"all\" or "
                "\"sweep\"");
        }
        if ((k.families or k.split_merge) and !params.clone_families)
        {
            Rcpp::stop("the family moves need clone_families = TRUE");
        }
        kernels.push_back(k);
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &c = mcmc.chains[0];
    ChainProbe probe(c);
    probe.set_clone_scenario(coi, z, latent, rho, gamma, eta, group_drift, xi);
    ChainProbe::set_likeness_points(c, likeness, likeness_prior);
    c.member_side_rate = static_cast<float>(member_side);
    c.partial_side_rate = static_cast<float>(partial_side);
    if (hold_families)
    {
        c.hold_families();
    }
    using Enumeration = ChainProbe::CloneStateEnumeration;

    Enumeration exact(c);
    const int num_keys = static_cast<int>(exact.keys.size());

    // The joint the sampler scores against the enumeration: a state's
    // joint is its positioned weight times the permutations of identical
    // clones, so the difference is one constant over states.
    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (int q = 0; q < num_keys; ++q)
    {
        exact.set_chain_state(exact.states[q]);
        const double d = ChainProbe::fresh(c) - Enumeration::unread_log_prior(c) -
                         Enumeration::log_automorphisms(exact.states[q]) -
                         exact.log_marginal[q];
        lo = std::min(lo, d);
        hi = std::max(hi, d);
    }

    // Each state's clones in an outcross (a block of two or more), and
    // whether a family holds an outcross beside another clone, where the
    // law weighs the outcross against the family's other founders.
    std::vector<int> outcross_clones(num_keys, 0);
    std::vector<int> outcross_beside(num_keys, 0);
    // And the outcross exchange's choices: the families of two or more
    // members beside another family, which it may absorb (the probe's
    // settings have free origins or one population, so any other family
    // will do), and the outcrosses beside another clone of their family,
    // which it may release.
    std::vector<int> absorbable(num_keys, 0);
    std::vector<int> releasable(num_keys, 0);
    for (int q = 0; q < num_keys; ++q)
    {
        auto const &st = exact.states[q];
        if (!st.descent.empty())
        {
            std::map<int, int> size;
            std::map<int, int> partial;
            std::map<std::pair<int, int>, int> block;
            for (std::size_t b = 0; b < st.family.size(); ++b)
            {
                if (st.family[b] >= 0)
                {
                    ++size[st.family[b]];
                    partial[st.family[b]] += st.descent[b] != 0;
                    if (!st.outcross.empty() and st.outcross[b] > 0)
                    {
                        ++block[{st.family[b], st.outcross[b]}];
                    }
                }
            }
            for (auto const &[g, n] : size)
            {
                absorbable[q] += n >= 2 and partial[g] == 0 and size.size() >= 2;
            }
            for (auto const &[gb, n] : block)
            {
                releasable[q] += n < size[gb.first];
            }
        }
        for (std::size_t b = 0; b < st.outcross.size(); ++b)
        {
            outcross_clones[q] += st.outcross[b] > 0;
            for (std::size_t b2 = 0; st.outcross[b] > 0 and b2 < st.outcross.size(); ++b2)
            {
                outcross_beside[q] = outcross_beside[q] or
                                     (st.family[b2] == st.family[b] and
                                      st.outcross[b2] != st.outcross[b]);
            }
        }
    }

    std::vector<double> cumulative(num_keys);
    std::partial_sum(exact.prob.begin(), exact.prob.end(), cumulative.begin());
    std::map<std::string, int> index;
    for (int q = 0; q < num_keys; ++q)
    {
        index[exact.keys[q]] = q;
    }
    Rcpp::List count_of;
    Rcpp::List outside_of;
    Rcpp::List moved_of;
    Rcpp::List drift_of;
    Rcpp::List exchange_of;
    for (std::size_t m = 0; m < kernels.size(); ++m)
    {
        auto const &k = kernels[m];
        const int exchange_before[4] = {c.outcross_absorb_attempt, c.outcross_absorb_accept,
                                        c.outcross_release_attempt,
                                        c.outcross_release_accept};
        std::vector<int> counts(num_keys, 0);
        int outside = 0;
        // Draws the moves changed, so that a move that never fires cannot
        // pass.
        int moved = 0;
        double drift = 0.0;
        for (int d = 0; d < draws; ++d)
        {
            const double u = probe.sample_unif() * cumulative.back();
            const int q = std::min(
                static_cast<int>(
                    std::upper_bound(cumulative.begin(), cumulative.end(), u) -
                    cumulative.begin()),
                num_keys - 1);
            exact.set_chain_state(exact.states[q], shuffle_ids);
            probe.run_clone_moves(k.slots, k.families, k.split_merge, k.founders, d, k.kin,
                                  k.outcross, k.outsiders, k.likeness, k.sides, k.status,
                                  k.phase);
            if (d % 500 == 0)
            {
                drift = std::max(drift, probe.drift_from_fresh());
            }
            const std::string left = Enumeration::key_of(exact.chain_state());
            moved += left != exact.keys[q];
            const auto at = index.find(left);
            if (at == index.end())
            {
                ++outside;
            }
            else
            {
                ++counts[at->second];
            }
        }
        const std::string name = Rcpp::as<std::string>(move[m]);
        count_of[name] = counts;
        outside_of[name] = outside;
        moved_of[name] = moved;
        drift_of[name] = drift;
        exchange_of[name] = Rcpp::IntegerVector::create(
            Rcpp::Named("absorb_attempt") = c.outcross_absorb_attempt - exchange_before[0],
            Rcpp::Named("absorb_accept") = c.outcross_absorb_accept - exchange_before[1],
            Rcpp::Named("release_attempt") = c.outcross_release_attempt - exchange_before[2],
            Rcpp::Named("release_accept") = c.outcross_release_accept - exchange_before[3]);
    }

    // One move: its counts as vectors; several: lists by move.
    const bool one = kernels.size() == 1;
    return Rcpp::List::create(
        Rcpp::Named("key") = exact.keys, Rcpp::Named("prob") = exact.prob,
        Rcpp::Named("count") = one ? count_of[0] : SEXP(count_of),
        Rcpp::Named("outside") = one ? outside_of[0] : SEXP(outside_of),
        Rcpp::Named("moved") = one ? moved_of[0] : SEXP(moved_of),
        Rcpp::Named("positioned_states") = exact.positioned_states,
        Rcpp::Named("joint_spread") = hi - lo,
        Rcpp::Named("drift") = one ? drift_of[0] : SEXP(drift_of),
        Rcpp::Named("outcross_clones") = outcross_clones,
        Rcpp::Named("outcross_beside") = outcross_beside,
        Rcpp::Named("absorbable") = absorbable, Rcpp::Named("releasable") = releasable,
        Rcpp::Named("exchange") = one ? exchange_of[0] : SEXP(exchange_of));
}

/// The group-label move against the exact conditional of one group's
/// population and founders, on a tiny chain built from run_mcmc's argument
/// list with its COI, labels, latent genotypes, the clones each sample
/// carries (`carried`, [sample] of 0-based clone ids) and, with clone
/// families, each clone's family (`family`, 0-based) and each
/// population's tables (`tables`, [population][locus]) set as given, and
/// everything else fixed (eta and the group drift F = `group_drift` as
/// given, the weights as initialised). The clones must form one group. Every population and
/// every founder of every clone at every locus is enumerated with the
/// joint rescored from scratch; the move's conditional does not depend on
/// the group's current population or founders, so each of `draws` runs of
/// it is an exact draw, and the counts of the states it leaves are
/// multinomial with the enumerated probabilities.
///
/// With clone families the enumerated conditional has the group tables
/// summed out, and the move, which draws
/// the tables from their conditional (Chain::update_group_tables) and then
/// takes a Metropolis-Hastings step given them, depends on the state it
/// starts from: each run starts from an exact draw of the population and
/// founders, so that a move that keeps the joint leaves exact draws of the
/// population and founders. `group_table` is
/// the mean of the drawn group table of the first family of two or more
/// clones at the first locus and allele, and `group_table_expected` the
/// mean of its conditional mean, (theta p_a + n_a) / (theta + n), over the
/// draws; `group_table_sd` the drawn values' standard deviation.
// [[Rcpp::export]]
Rcpp::List group_label_probe(Rcpp::List args, Rcpp::IntegerVector coi,
                             Rcpp::IntegerVector z, Rcpp::List latent,
                             Rcpp::List carried, Rcpp::IntegerVector family,
                             Rcpp::List tables, double eta, int draws,
                             double group_drift = 0.5)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_sharing or params.num_populations < 2)
    {
        Rcpp::stop("the probe needs clone_sharing = TRUE and num_populations > 1");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &c = mcmc.chains[0];
    ChainProbe probe(c);
    probe.set_clone_scenario(coi, z, latent, c.clone_fill_rate,
                             c.clone_concentration, eta, group_drift,
                             c.family_joining_rate);
    for (int k = 0; k < params.num_populations; ++k)
    {
        Rcpp::List by_locus = tables[k];
        for (int l = 0; l < static_cast<int>(by_locus.size()); ++l)
        {
            Rcpp::NumericVector table = by_locus[l];
            c.log_p[k][l].resize(table.size());
            c.p[k][l].resize(table.size());
            for (R_xlen_t a = 0; a < table.size(); ++a)
            {
                const double v = table[a];
                c.log_p[k][l][a] =
                    v > 0.0 ? std::log(v)
                            : -std::numeric_limits<double>::infinity();
            }
            math_fast::normalize_log_simplex(c.log_p[k][l]);
            for (std::size_t a = 0; a < c.log_p[k][l].size(); ++a)
            {
                c.p[k][l][a] = static_cast<float>(std::exp(c.log_p[k][l][a]));
            }
        }
    }
    return probe.group_label_draws(carried, family, draws);
}

Rcpp::List ChainProbe::group_label_draws(Rcpp::List carried,
                                         Rcpp::IntegerVector family, int draws)
{
    const Parameters &params = c.params;
    const int num_clones = family.size();
    const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
    c.carried_clones.assign(c.z.size(), {});
    for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
    {
        Rcpp::IntegerVector held = carried[i];
        c.carried_clones[i].assign(held.begin(), held.end());
    }
    c.clone_founders.assign(num_clones, std::vector<int>(num_loci, 0));
    c.clones_.assign(num_clones, Chain::CloneMeta{});
    if (params.clone_families)
    {
        for (int q = 0; q < num_clones; ++q)
        {
            c.clones_[q].family = family[q];
        }
        c.families_.assign(*std::max_element(family.begin(), family.end()) + 1,
                           Chain::FamilyMeta{0, Chain::no_population, c.likeness_prior_mean()});
    }
    c.initialize_likelihood();
    const auto groups = c.find_clone_groups();
    if (groups.size() != 1 or static_cast<int>(groups[0].clones.size()) != num_clones)
    {
        Rcpp::stop("the clones must form one group");
    }
    const auto group = groups[0];

    // Every population and joint founder state, its key and fresh joint.
    int founder_states = 1;
    for (int l = 0; l < num_loci; ++l)
    {
        for (int q = 0; q < num_clones; ++q)
        {
            founder_states *= c.genotyping_data.num_alleles[l];
        }
    }
    const auto key_of = [&](Chain const &chain) {
        std::string res = std::to_string(chain.z[group.samples[0]]);
        for (int q = 0; q < num_clones; ++q)
        {
            res += ":";
            for (int l = 0; l < num_loci; ++l)
            {
                res += std::to_string(chain.clone_founders[q][l]);
            }
        }
        return res;
    };
    std::vector<std::string> keys;
    std::vector<double> log_weight;
    std::vector<int> population_of;
    std::vector<std::vector<std::vector<int>>> founders_of;
    Chain copy = c;
    for (int k = 0; k < params.num_populations; ++k)
    {
        for (const int i : group.samples)
        {
            copy.z[i] = k;
        }
        for (int t = 0; t < founder_states; ++t)
        {
            int rem = t;
            for (int l = 0; l < num_loci; ++l)
            {
                for (int q = 0; q < num_clones; ++q)
                {
                    copy.clone_founders[q][l] = rem % c.genotyping_data.num_alleles[l];
                    rem /= c.genotyping_data.num_alleles[l];
                }
            }
            keys.push_back(key_of(copy));
            log_weight.push_back(ChainProbe::fresh(copy));
            population_of.push_back(k);
            founders_of.push_back(copy.clone_founders);
        }
    }
    const double mx = *std::max_element(log_weight.begin(), log_weight.end());
    double total = 0.0;
    for (const double v : log_weight)
    {
        total += std::exp(v - mx);
    }
    std::vector<double> prob(keys.size());
    std::map<std::string, int> index;
    for (std::size_t q = 0; q < keys.size(); ++q)
    {
        prob[q] = std::exp(log_weight[q] - mx) / total;
        index[keys[q]] = static_cast<int>(q);
    }

    std::vector<int> counts(keys.size(), 0);
    int outside = 0;
    double drift = 0.0;
    const int capped_before = c.clone_group_capped;
    const int moves_before = c.clone_group_moves;
    const bool urn = params.clone_families;
    std::vector<double> cumulative(prob.size());
    std::partial_sum(prob.begin(), prob.end(), cumulative.begin());
    int watched = Chain::no_family;
    for (int f = 0; urn and f < static_cast<int>(c.families_.size()); ++f)
    {
        if (c.families_[f].clones >= 2)
        {
            watched = f;
            break;
        }
    }
    double table_sum = 0.0;
    double table_sq = 0.0;
    double expected_sum = 0.0;
    for (int d = 0; d < draws; ++d)
    {
        if (urn)
        {
            const double u = c.sampler.sample_unif() * cumulative.back();
            const int q = std::min(
                static_cast<int>(std::upper_bound(cumulative.begin(), cumulative.end(), u) -
                                 cumulative.begin()),
                static_cast<int>(keys.size()) - 1);
            for (const int i : group.samples)
            {
                c.z[i] = population_of[q];
            }
            c.clone_founders = founders_of[q];
            c.urn_law.held = false;
            c.index_samples_by_population();
            c.initialize_likelihood();
            c.update_group_tables(d);
            if (watched != Chain::no_family)
            {
                const int k = population_of[q];
                const double theta = (1.0 - c.urn_law.drift) / c.urn_law.drift;
                auto const &table = c.p[k][0];
                const double total =
                    std::accumulate(table.begin(), table.end(), 0.0);
                int n = 0;
                int n_first = 0;
                for (int b = 0; b < num_clones; ++b)
                {
                    if (c.clones_[b].family == watched)
                    {
                        ++n;
                        n_first += c.clone_founders[b][0] == 0;
                    }
                }
                const double v = std::exp(c.urn_law.log_tables[watched][0][0]);
                table_sum += v;
                table_sq += v * v;
                expected_sum += (theta * table[0] + n_first) / (theta * total + n);
            }
        }
        c.update_clone_groups(d);
        if (d % 500 == 0)
        {
            drift = std::max(drift, drift_from_fresh());
        }
        const auto at = index.find(key_of(c));
        if (at == index.end() or !carriers_share_labels())
        {
            ++outside;
        }
        else
        {
            ++counts[at->second];
        }
    }
    const double mean = table_sum / draws;
    return Rcpp::List::create(
        Rcpp::Named("key") = keys, Rcpp::Named("prob") = prob,
        Rcpp::Named("count") = counts, Rcpp::Named("outside") = outside,
        Rcpp::Named("capped") = c.clone_group_capped - capped_before,
        Rcpp::Named("moves") = c.clone_group_moves - moves_before,
        Rcpp::Named("drift") = drift,
        Rcpp::Named("group_table") = watched != Chain::no_family ? mean : NA_REAL,
        Rcpp::Named("group_table_expected") =
            watched != Chain::no_family ? expected_sum / draws : NA_REAL,
        Rcpp::Named("group_table_sd") =
            watched != Chain::no_family
                ? std::sqrt(std::max(0.0, table_sq / draws - mean * mean))
                : NA_REAL);
}

/// The exact joint of every sample's COI, its latent genotypes and the
/// clone state on a tiny chain (see coi_slot_probe), at the chain's
/// temperature.
class ChainProbe::CoiStateEnumeration
{
   public:
    using Enumeration = CloneStateEnumeration;

    explicit CoiStateEnumeration(Chain &chain)
        : c(chain),
          num_samples(static_cast<int>(chain.z.size())),
          num_loci(static_cast<int>(chain.genotyping_data.num_loci))
    {
        options.resize(num_samples);
        for (int i = 0; i < num_samples; ++i)
        {
            for (int m = 1; m <= c.params.max_coi; ++m)
            {
                std::vector<std::vector<std::vector<int>>> per_locus(num_loci);
                for (int l = 0; l < num_loci; ++l)
                {
                    if (c.genotyping_data.is_missing(l, i))
                    {
                        per_locus[l].push_back(c.latent_genotypes_new[l][i]);
                        continue;
                    }
                    const int num_alleles = c.genotyping_data.num_alleles[l];
                    for (int mask = 1; mask < (1 << num_alleles); ++mask)
                    {
                        std::vector<int> latent;
                        for (int a = 0; a < num_alleles; ++a)
                        {
                            if (mask & (1 << a))
                            {
                                latent.push_back(a);
                            }
                        }
                        if (static_cast<int>(latent.size()) <= m)
                        {
                            per_locus[l].push_back(latent);
                        }
                    }
                }
                std::vector<int> at(num_loci, 0);
                while (true)
                {
                    SampleState s{m, {}};
                    for (int l = 0; l < num_loci; ++l)
                    {
                        s.latent.push_back(per_locus[l][at[l]]);
                    }
                    options[i].push_back(s);
                    int l = 0;
                    while (l < num_loci and ++at[l] == static_cast<int>(per_locus[l].size()))
                    {
                        at[l++] = 0;
                    }
                    if (l == num_loci)
                    {
                        break;
                    }
                }
            }
        }
        // Every (COI, latent genotypes) of every sample, and under each the
        // clone states enumerated as clone_slot_probe does: the joint is the
        // clone enumeration's weight (slots, Chinese restaurant processes,
        // founders, transmission terms) times each sample's COI prior and
        // observation terms.
        std::vector<int> pick(num_samples, 0);
        while (true)
        {
            set_samples(pick);
            double base = 0.0;
            double obs_sum = 0.0;
            for (int i = 0; i < num_samples; ++i)
            {
                base += c.sampler.get_coi_log_prior(c.m[i], c.coi_mean(i));
                for (int l = 0; l < num_loci; ++l)
                {
                    if (!c.genotyping_data.is_missing(l, i))
                    {
                        const double obs = c.obs_log_likelihood(
                            i, l, c.latent_genotypes_new[l][i]);
                        obs_sum += obs;
                        base += c.obs_temp() * obs;
                    }
                }
            }
            auto exact = std::make_unique<Enumeration>(c);
            const std::string prefix = sample_key();
            for (std::size_t q = 0; q < exact->keys.size(); ++q)
            {
                keys.push_back(prefix + exact->keys[q]);
                log_weight.push_back(base + exact->log_marginal[q]);
                obs_llik.push_back(obs_sum);
                picks.push_back(pick);
                clone_states.push_back(exact->states[q]);
            }
            setter = std::move(exact);
            int i = 0;
            while (i < num_samples and ++pick[i] == static_cast<int>(options[i].size()))
            {
                pick[i++] = 0;
            }
            if (i == num_samples)
            {
                break;
            }
        }
        const int num_keys = static_cast<int>(keys.size());
        const double peak = *std::max_element(log_weight.begin(), log_weight.end());
        prob.resize(num_keys);
        double total = 0.0;
        for (int q = 0; q < num_keys; ++q)
        {
            prob[q] = std::exp(log_weight[q] - peak);
            total += prob[q];
        }
        for (auto &p : prob)
        {
            p /= total;
        }
        cumulative.resize(num_keys);
        std::partial_sum(prob.begin(), prob.end(), cumulative.begin());
        for (int q = 0; q < num_keys; ++q)
        {
            index[keys[q]] = q;
        }
    }

    /// Put state q in the chain.
    void put(int q, bool shuffle_ids)
    {
        set_samples(picks[q]);
        setter->set_chain_state(clone_states[q], shuffle_ids);
    }
    /// The state a uniform draw u in [0, 1) picks.
    int pick_state(double u) const
    {
        return std::min(
            static_cast<int>(std::upper_bound(cumulative.begin(), cumulative.end(),
                                              u * cumulative.back()) -
                             cumulative.begin()),
            static_cast<int>(keys.size()) - 1);
    }
    /// The key of the chain's state.
    std::string key() const
    {
        return sample_key() + Enumeration::key_of(setter->chain_state());
    }
    /// The index of the chain's state, -1 outside the enumeration.
    int index_of_chain_state() const
    {
        const auto at = index.find(key());
        return at == index.end() ? -1 : at->second;
    }

    std::vector<std::string> keys;
    std::vector<double> log_weight;
    std::vector<double> obs_llik;
    std::vector<double> prob;
    std::vector<Enumeration::State> clone_states;
    std::vector<std::vector<int>> picks;

    int sample_coi_at(int q, int sample) const
    {
        return options[sample][picks[q][sample]].coi;
    }

   private:
    // What each sample can take: a COI and, at each observed locus, a
    // latent genotype of 1 to COI alleles (a missing locus keeps its own).
    struct SampleState
    {
        int coi;
        std::vector<std::vector<int>> latent;
    };

    void set_samples(std::vector<int> const &pick)
    {
        for (int i = 0; i < num_samples; ++i)
        {
            auto const &s = options[i][pick[i]];
            c.m[i] = s.coi;
            for (int l = 0; l < num_loci; ++l)
            {
                c.latent_genotypes_new[l][i] = s.latent[l];
                c.latent_genotypes_old[l][i] = s.latent[l];
            }
        }
    }
    std::string sample_key() const
    {
        std::string res;
        for (int i = 0; i < num_samples; ++i)
        {
            res += "m" + std::to_string(c.m[i]);
            for (int l = 0; l < num_loci; ++l)
            {
                auto latent = c.latent_genotypes_new[l][i];
                std::sort(latent.begin(), latent.end());
                res += "/";
                for (const int a : latent)
                {
                    res += std::to_string(a);
                }
            }
            res += " ";
        }
        return res + "# ";
    }

    Chain &c;
    int num_samples;
    int num_loci;
    std::vector<std::vector<SampleState>> options;
    std::unique_ptr<Enumeration> setter;
    std::vector<double> cumulative;
    std::map<std::string, int> index;
};

Rcpp::List ChainProbe::coi_state_draws(int draws, std::vector<std::string> const &moves)
{
    const auto runs = [&](const char *move) {
        return std::find(moves.begin(), moves.end(), move) != moves.end();
    };
    CoiStateEnumeration exact(c);
    const int num_keys = static_cast<int>(exact.keys.size());

    // The sampler's joint against the enumeration, over the states that
    // carry 1e-6 of the mass or more.
    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (int q = 0; q < num_keys; ++q)
    {
        if (exact.prob[q] < 1e-6)
        {
            continue;
        }
        exact.put(q, false);
        const double d = fresh(c) -
                         CloneStateEnumeration::log_automorphisms(exact.clone_states[q]) -
                         exact.log_weight[q];
        lo = std::min(lo, d);
        hi = std::max(hi, d);
    }

    std::vector<int> counts(num_keys, 0);
    int outside = 0;
    int moved = 0;
    double drift = 0.0;
    for (int d = 0; d < draws; ++d)
    {
        const int q = exact.pick_state(sample_unif());
        exact.put(q, true);
        if (runs("latent"))
        {
            c.update_latent_genotypes(d);
        }
        if (runs("m"))
        {
            c.update_m(d);
        }
        run_clone_moves(runs("slots"), runs("families"), runs("split_merge"),
                        runs("founders"), d);
        if (d % 500 == 0)
        {
            drift = std::max(drift, drift_from_fresh());
        }
        const int left = exact.index_of_chain_state();
        moved += left != q;
        if (left < 0)
        {
            ++outside;
        }
        else
        {
            ++counts[left];
        }
    }
    return Rcpp::List::create(
        Rcpp::Named("key") = exact.keys, Rcpp::Named("prob") = exact.prob,
        Rcpp::Named("count") = counts, Rcpp::Named("outside") = outside,
        Rcpp::Named("moved") = moved, Rcpp::Named("joint_spread") = hi - lo,
        Rcpp::Named("drift") = drift);
}

namespace
{
/// coi_slot_probe's scenario on chain `c`: its labels `z`, rho, gamma, eta,
/// xi and the group drift as given, each sample's COI and latent genotypes
/// as initialised, and the COI rate as given when positive.
void set_coi_scenario(Chain &c, Rcpp::IntegerVector z, double rho, double gamma,
                      double eta, double xi, double group_drift, double coi_rate)
{
    const int num_samples = static_cast<int>(c.z.size());
    const std::size_t num_loci = c.latent_genotypes_new.size();
    Rcpp::IntegerVector coi(num_samples, 1);
    Rcpp::List latent(num_samples);
    for (int i = 0; i < num_samples; ++i)
    {
        Rcpp::List by_locus(num_loci);
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            by_locus[l] = Rcpp::wrap(c.latent_genotypes_new[l][i]);
        }
        latent[i] = by_locus;
        coi[i] = c.m[i];
    }
    ChainProbe(c).set_clone_scenario(coi, z, latent, rho, gamma, eta, group_drift, xi);
    if (coi_rate > 0.0)
    {
        c.mean_coi.assign(c.mean_coi.size(), static_cast<float>(coi_rate));
    }
}
}  // namespace

/// The COI and latent-genotype moves with the clone moves, against the
/// exact joint of every sample's COI, its latent genotypes and the clone
/// state, on a tiny chain built from run_mcmc's argument list with its
/// labels as given, rho, gamma and eta (and the group drift F and xi with
/// clone families) as given, the COI rate as given when positive,
/// and the tables and error rates as initialised. COI runs from 1 to the arguments' max_coi and each
/// observed latent genotype over every set of 1 to COI alleles; under each,
/// the clone state is enumerated as clone_slot_probe enumerates it, and
/// the joint adds the COI prior and the observation terms. `moves` names
/// what runs once on each of `draws` exact draws, in the sweep's order:
/// "latent" (update_latent_genotypes), "m" (update_m), then "slots",
/// "families", "split_merge", "founders". The counts of the states left
/// are multinomial with the enumerated probabilities when the moves keep
/// the joint. update_samples moves the error rates too, which the
/// enumeration holds fixed, so it is not offered.
// [[Rcpp::export]]
Rcpp::List coi_slot_probe(Rcpp::List args, Rcpp::IntegerVector z, double rho,
                          double gamma, double eta, int draws,
                          std::vector<std::string> moves, double xi = 0.5,
                          double group_drift = 0.5, double coi_rate = 0.0)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_sharing)
    {
        Rcpp::stop("the probe needs clone_sharing = TRUE");
    }
    for (auto const &move : moves)
    {
        if (move != "latent" and move != "m" and move != "slots" and
            move != "families" and move != "split_merge" and move != "founders")
        {
            Rcpp::stop("unknown move \"" + move + "\"");
        }
        if ((move == "families" or move == "split_merge") and !params.clone_families)
        {
            Rcpp::stop("the family moves need clone_families = TRUE");
        }
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &c = mcmc.chains[0];
    set_coi_scenario(c, z, rho, gamma, eta, xi, group_drift, coi_rate);
    // With two parents every parent likeness held, as clone_slot_probe's
    // default holds it.
    ChainProbe::set_likeness_points(c, Rcpp::NumericVector::create(0.4),
                                    Rcpp::NumericVector::create(1.0));
    return ChainProbe(c).coi_state_draws(draws, moves);
}

/// Exact marginal log-likelihood and posterior expectations over (COI,
/// latent genotypes, clone state) for coi_slot_probe's scenario, holding
/// allele frequencies, error rates and clone hyperparameters fixed.
// [[Rcpp::export]]
Rcpp::List exact_coi_slot_log_z(Rcpp::List args, Rcpp::IntegerVector z,
                                double rho, double gamma, double eta,
                                double xi = 0.5, double group_drift = 0.5,
                                double coi_rate = 0.0)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (!params.clone_sharing)
    {
        Rcpp::stop("the probe needs clone_sharing = TRUE");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    Chain &c = mcmc.chains[0];
    set_coi_scenario(c, z, rho, gamma, eta, xi, group_drift, coi_rate);
    ChainProbe::set_likeness_points(c, Rcpp::NumericVector::create(0.4),
                                    Rcpp::NumericVector::create(1.0));
    ChainProbe::CoiStateEnumeration exact(c);
    const int num_keys = static_cast<int>(exact.keys.size());
    const double post_peak =
        *std::max_element(exact.log_weight.begin(), exact.log_weight.end());
    double post_sum = 0.0;
    double prior_peak = -std::numeric_limits<double>::infinity();
    for (int q = 0; q < num_keys; ++q)
    {
        post_sum += std::exp(exact.log_weight[q] - post_peak);
        prior_peak = std::max(prior_peak, exact.log_weight[q] - exact.obs_llik[q]);
    }
    double prior_sum = 0.0;
    for (int q = 0; q < num_keys; ++q)
    {
        prior_sum +=
            std::exp((exact.log_weight[q] - exact.obs_llik[q]) - prior_peak);
    }
    const double log_z =
        (post_peak + std::log(post_sum)) - (prior_peak + std::log(prior_sum));

    const int num_samples = static_cast<int>(c.z.size());
    std::vector<double> mean_coi(num_samples, 0.0);
    double mean_clones = 0.0;
    double mean_shared = 0.0;
    double mean_families_2plus = 0.0;
    for (int q = 0; q < num_keys; ++q)
    {
        const double w = exact.prob[q];
        for (int i = 0; i < num_samples; ++i)
        {
            mean_coi[i] += w * exact.sample_coi_at(q, i);
        }
        auto const &st = exact.clone_states[q];
        const int n_clones = static_cast<int>(st.carriers.size());
        mean_clones += w * n_clones;
        int n_shared = 0;
        for (auto const &carriers : st.carriers)
        {
            n_shared += static_cast<int>(carriers.size()) >= 2;
        }
        mean_shared += w * n_shared;
        if (params.clone_families)
        {
            std::map<int, int> fam_sizes;
            for (const int f : st.family)
            {
                if (f >= 0)
                {
                    ++fam_sizes[f];
                }
            }
            int f2 = 0;
            for (auto const &kv : fam_sizes)
            {
                f2 += kv.second >= 2;
            }
            mean_families_2plus += w * f2;
        }
    }

    // Export the fixed scenario parameters so smc_oracle_probe can evaluate
    // the identical conditional target.
    Rcpp::List p_list(params.num_populations);
    for (int k = 0; k < params.num_populations; ++k)
    {
        Rcpp::List by_locus(genotyping_data.num_loci);
        for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
        {
            by_locus[l] = Rcpp::wrap(c.p[k][l]);
        }
        p_list[k] = by_locus;
    }
    return Rcpp::List::create(
        Rcpp::Named("log_z") = log_z,
        Rcpp::Named("num_states") = num_keys,
        Rcpp::Named("mean_coi") = mean_coi,
        Rcpp::Named("mean_clones") = mean_clones,
        Rcpp::Named("mean_shared_clones") = mean_shared,
        Rcpp::Named("mean_families_2plus") = mean_families_2plus,
        Rcpp::Named("scenario") = Rcpp::List::create(
            Rcpp::Named("p") = p_list,
            Rcpp::Named("eps_pos") = c.eps_pos,
            Rcpp::Named("eps_neg") = c.eps_neg,
            Rcpp::Named("z") = c.z,
            Rcpp::Named("mean_coi") = c.mean_coi,
            Rcpp::Named("rho") = c.clone_fill_rate,
            Rcpp::Named("gamma") = c.clone_concentration,
            Rcpp::Named("eta") = c.founder_mismatch_rate,
            Rcpp::Named("xi") = c.family_joining_rate,
            Rcpp::Named("group_drift") = c.urn_law.drift));
}

/// The founder law of related groups on its own (FamilyFounderLaw's
/// collapsed_log_mass): the log mass of `founders` (1-based alleles) at a
/// locus of table `table`, and the predictive of one more founder, under
/// the parent law with `parents` M and `mismatch`, or the urn at `drift`
/// with `parents` 0. For tests against data-raw/kin_parents/parent_law.R.
/// `shares`, if given, holds each founder's descent share (ADR-0017,
/// step 6) and `fresh` the mass of its allele where its other alleles are
/// drawn from (the table's if not given); `share` and `share_fresh` (by
/// allele) are those of the one more founder that `share_predictive` is
/// for (`predictive` is at 1 - mismatch, from the table). `outcross`, if
/// given, holds each founder's outcross id (0 for none). With two parents,
/// `likeness` is the group's parent likeness h, and `alike` and `apart`
/// are the founders' log masses were the parents one genome and separate
/// draws (UrnFounderLaw::readings). `sides`, if given, holds each
/// founder's side (0 for *, 1 or 2), and `side_predictive` and
/// `side_share_predictive` are then the predictive and share predictive of
/// one more founder at sides 1 and 2 (a list of two).
// [[Rcpp::export]]
Rcpp::List founder_law_probe(std::vector<float> table, std::vector<int> founders,
                             int parents, double mismatch, double drift = 0.5,
                             Rcpp::Nullable<Rcpp::NumericVector> shares = R_NilValue,
                             double share = 1.0,
                             Rcpp::Nullable<Rcpp::NumericVector> fresh = R_NilValue,
                             Rcpp::Nullable<Rcpp::NumericVector> share_fresh = R_NilValue,
                             Rcpp::Nullable<Rcpp::IntegerVector> outcross = R_NilValue,
                             double likeness = 0.0,
                             Rcpp::Nullable<Rcpp::IntegerVector> sides = R_NilValue)
{
    UrnFounderLaw law;
    law.parents = parents;
    law.mismatch = mismatch;
    law.drift = static_cast<float>(drift);
    for (int &a : founders)
    {
        --a;
    }
    std::vector<double> predictive;
    std::vector<double> founder_shares;
    if (shares.isNotNull())
    {
        const Rcpp::NumericVector given(shares);
        founder_shares.assign(given.begin(), given.end());
    }
    std::vector<double> founder_fresh;
    if (fresh.isNotNull())
    {
        const Rcpp::NumericVector given(fresh);
        founder_fresh.assign(given.begin(), given.end());
    }
    std::vector<int> founder_outcross;
    if (outcross.isNotNull())
    {
        const Rcpp::IntegerVector given(outcross);
        founder_outcross.assign(given.begin(), given.end());
    }
    std::vector<int> const *crosses = outcross.isNotNull() ? &founder_outcross : nullptr;
    auto const *given_shares = founder_shares.empty() ? nullptr : &founder_shares;
    auto const *given_fresh = founder_fresh.empty() ? nullptr : &founder_fresh;
    std::vector<int> founder_sides;
    if (sides.isNotNull())
    {
        const Rcpp::IntegerVector given(sides);
        founder_sides.assign(given.begin(), given.end());
    }
    auto const *given_sides = sides.isNotNull() ? &founder_sides : nullptr;
    SidePredictives by_side;
    const double mass =
        law.collapsed_log_mass(table, founders, &predictive, given_shares, given_fresh,
                               crosses, likeness, given_sides,
                               parents == 2 ? &by_side : nullptr);
    // The mass alone, which for a single founder takes its own path.
    const double mass_alone =
        law.collapsed_log_mass(table, founders, nullptr, given_shares, given_fresh, crosses,
                               likeness, given_sides);
    double alike = 0.0;
    double apart = 0.0;
    if (parents == 2)
    {
        law.readings(table, founders, given_shares, given_fresh, crosses, alike, apart,
                     given_sides);
    }
    double total = 0.0;
    for (const float pa : table)
    {
        total += pa;
    }
    const auto at_share_of = [&](std::vector<double> const &pred) {
        std::vector<double> res(pred.size());
        for (std::size_t a = 0; a < pred.size(); ++a)
        {
            const double pa = table[a] / total;
            const double other =
                share_fresh.isNotNull() ? Rcpp::NumericVector(share_fresh)[a] : pa;
            res[a] = law.share_predictive(pred[a], pa, share, other);
        }
        return res;
    };
    Rcpp::List side_pred;
    Rcpp::List side_share;
    if (parents == 2)
    {
        side_pred = Rcpp::List::create(by_side[0], by_side[1]);
        side_share = Rcpp::List::create(at_share_of(by_side[0]), at_share_of(by_side[1]));
    }
    return Rcpp::List::create(Rcpp::Named("log_mass") = mass,
                              Rcpp::Named("log_mass_alone") = mass_alone,
                              Rcpp::Named("predictive") = predictive,
                              Rcpp::Named("share_predictive") = at_share_of(predictive),
                              Rcpp::Named("theta") = law.theta(),
                              Rcpp::Named("alike") = alike, Rcpp::Named("apart") = apart,
                              Rcpp::Named("side_predictive") = side_pred,
                              Rcpp::Named("side_share_predictive") = side_share);
}

/// OriginTables on its own: for `tables`, a list per site of one frequency
/// vector per locus, and `rows`, one vector of log weights per locus, each
/// site's sum over loci of log sum_a p_a exp(row_a). With `refill` (a
/// 1-based site, or 0 for none) that site's tables are first filled with
/// the next site's and then refilled with its own. For tests against the
/// sum taken directly.
// [[Rcpp::export]]
std::vector<double> origin_log_mass_probe(Rcpp::List tables, Rcpp::List rows,
                                          int refill = 0)
{
    OriginTables::SiteTables p;
    for (R_xlen_t d = 0; d < tables.size(); ++d)
    {
        const Rcpp::List site = tables[d];
        p.emplace_back();
        for (R_xlen_t l = 0; l < site.size(); ++l)
        {
            p.back().push_back(Rcpp::as<std::vector<float>>(site[l]));
        }
    }
    std::vector<std::vector<double>> log_rows;
    for (R_xlen_t l = 0; l < rows.size(); ++l)
    {
        log_rows.push_back(Rcpp::as<std::vector<double>>(rows[l]));
    }
    OriginTables origin;
    if (refill > 0)
    {
        auto other = p;
        other[refill - 1] = p[refill % p.size()];
        origin.fill(other);
        origin.refill_site(p, refill - 1);
    }
    else
    {
        origin.fill(p);
    }
    std::vector<double> by_site(p.size(), 0.0);
    origin.add_row_log_mass(log_rows, by_site);
    return by_site;
}

/// LogProduct on its own: the log of the product of `factors`. For tests
/// against the sum of their logs.
// [[Rcpp::export]]
double log_product_probe(std::vector<double> factors)
{
    LogProduct product;
    for (const double x : factors)
    {
        product.multiply(x);
    }
    return product.log();
}

/// One MH decision on its own: the chain's sampler is reseeded with
/// `seed`, then Chain::mh_reject decides on `log_ratio`. Also returns the
/// first uniform a sampler seeded with `seed` draws, the one the decision
/// reads. For the test that a uniform of exactly zero (log u = -inf, about
/// once in 2^24 draws) does not accept a state of zero target.
// [[Rcpp::export]]
Rcpp::List mh_reject_probe(Rcpp::List args, int seed, double log_ratio)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    ChainProbe probe(mcmc.chains[0]);
    Sampler fresh(static_cast<std::uint32_t>(seed));
    const float u = fresh.sample_unif();
    const bool reject =
        probe.mh_reject(static_cast<std::uint32_t>(seed), log_ratio);
    return Rcpp::List::create(Rcpp::Named("u") = u,
                              Rcpp::Named("reject") = reject);
}

/// Finite-difference gradient parity probe for F-model and allele-frequency
/// NUTS potentials (`p`, `p_anc`, `joint_locus`, `drift_centered`, `drift_nc`,
/// `drift_hyper`).
// [[Rcpp::export]]
Rcpp::List f_model_nuts_grad_probe(Rcpp::List args, int warmup_sweeps = 10,
                                   double eps = 1e-6)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    for (int s = 0; s < warmup_sweeps; ++s)
    {
        const bool sm = params.split_merge_interval > 0 &&
                        (s % params.split_merge_interval == 0);
        mcmc.sweep(mcmc.chains[0], s, MCMC::SweepPhase::Burnin, sm);
    }
    ChainProbe probe(mcmc.chains[0]);
    return probe.freq_nuts_grad_check(eps);
}

/// Potential-vs-posterior assembly probe comparing U(q1) - U(q2) directly
/// against ChainProbe::fresh(q1) - ChainProbe::fresh(q2) + log-Jacobian change.
// [[Rcpp::export]]
Rcpp::List f_model_nuts_potential_probe(Rcpp::List args, int warmup_sweeps = 10)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    for (int s = 0; s < warmup_sweeps; ++s)
    {
        const bool sm = params.split_merge_interval > 0 &&
                        (s % params.split_merge_interval == 0);
        mcmc.sweep(mcmc.chains[0], s, MCMC::SweepPhase::Burnin, sm);
    }
    ChainProbe probe(mcmc.chains[0]);
    return probe.freq_nuts_potential_check();
}

/// Verify math_fast::lgamma_digamma_pos against R::lgammafn and R::digamma.
// [[Rcpp::export]]
Rcpp::List math_fast_probe(Rcpp::NumericVector xs)
{
    const R_xlen_t n = xs.size();
    Rcpp::NumericVector lg_err(n);
    Rcpp::NumericVector dg_err(n);
    for (R_xlen_t i = 0; i < n; ++i)
    {
        const double x = xs[i];
        double lg = 0.0;
        double dg = 0.0;
        math_fast::lgamma_digamma_pos(x, lg, dg);
        const double ref_lg = R::lgammafn(x);
        const double ref_dg = R::digamma(x);
        lg_err[i] = std::abs(lg - ref_lg) / std::max(1.0, std::abs(ref_lg));
        dg_err[i] = std::abs(dg - ref_dg) / std::max(1.0, std::abs(ref_dg));
    }
    return Rcpp::List::create(Rcpp::Named("lg_rel_err") = lg_err,
                              Rcpp::Named("dg_rel_err") = dg_err);
}

/// Draw `n_draws` normalized log-Dirichlet vectors from Sampler::sample_log_dirichlet.
// [[Rcpp::export]]
Rcpp::List log_dirichlet_probe(Rcpp::NumericVector alpha, int n_draws = 5000,
                               int seed = 1)
{
    const int k = static_cast<int>(alpha.size());
    std::vector<double> alpha_v(alpha.begin(), alpha.end());
    Sampler sampler(static_cast<std::uint32_t>(seed));
    Rcpp::NumericMatrix draws(n_draws, k);
    std::vector<double> buf;
    double max_lse_err = 0.0;
    bool all_fin = true;
    for (int i = 0; i < n_draws; ++i)
    {
        sampler.sample_log_dirichlet(alpha_v, buf);
        const double lse = math_fast::log_sum_exp(buf.data(), buf.size());
        if (!std::isfinite(lse))
        {
            all_fin = false;
        }
        else
        {
            max_lse_err = std::max(max_lse_err, std::abs(lse));
        }
        for (int a = 0; a < k; ++a)
        {
            if (!std::isfinite(buf[a]))
            {
                all_fin = false;
            }
            draws(i, a) = buf[a];
        }
    }
    return Rcpp::List::create(Rcpp::Named("draws") = draws,
                              Rcpp::Named("all_finite") = all_fin,
                              Rcpp::Named("max_lse_err") = max_lse_err);
}

/// Round-trip Helmert ILR in log-space: w -> (log_p, p) -> w_rt.
// [[Rcpp::export]]
Rcpp::List helmert_log_ilr_probe(Rcpp::NumericVector w_in)
{
    const int d = static_cast<int>(w_in.size());
    const int k = d + 1;
    std::vector<double> w(w_in.begin(), w_in.end());
    std::vector<double> log_p(k, 0.0);
    std::vector<double> p(k, 0.0);
    std::vector<double> w_rt(d, 0.0);
    const double sum_log_p =
        helmert_ilr::ilr_to_log_simplex(w.data(), k, log_p.data(), p.data());
    helmert_ilr::log_simplex_to_ilr(log_p.data(), k, w_rt.data());
    const double lse = math_fast::log_sum_exp(log_p.data(), k);
    double max_abs_err = 0.0;
    double max_rel_err = 0.0;
    for (int j = 0; j < d; ++j)
    {
        const double ae = std::abs(w_rt[j] - w[j]);
        max_abs_err = std::max(max_abs_err, ae);
        max_rel_err = std::max(max_rel_err, ae / std::max(1.0, std::abs(w[j])));
    }
    return Rcpp::List::create(Rcpp::Named("log_p") = log_p,
                              Rcpp::Named("p") = p,
                              Rcpp::Named("w_rt") = w_rt,
                              Rcpp::Named("sum_log_p") = sum_log_p,
                              Rcpp::Named("lse") = lse,
                              Rcpp::Named("max_abs_err") = max_abs_err,
                              Rcpp::Named("max_rel_err") = max_rel_err);
}

/// Finite-difference verification of the log-space F-model Dirichlet density
/// and gradients (w.r.t. ILR w_p, ILR w_anc, and drift F) at extreme log_p /
/// log_p_anc values (down to -800) for both ancestral_offset == 0 and > 0.
// [[Rcpp::export]]
Rcpp::List f_model_extreme_grad_probe(Rcpp::NumericVector log_p_in,
                                      Rcpp::NumericVector log_p_anc_in,
                                      double drift, double ancestral_offset,
                                      double eps = 1e-6)
{
    const int k = static_cast<int>(log_p_in.size());
    const int d = k - 1;
    std::vector<double> lp0(log_p_in.begin(), log_p_in.end());
    std::vector<double> la0(log_p_anc_in.begin(), log_p_anc_in.end());
    math_fast::normalize_log_simplex(lp0);
    math_fast::normalize_log_simplex(la0);

    std::vector<double> wp0(d), wa0(d);
    helmert_ilr::log_simplex_to_ilr(lp0.data(), k, wp0.data());
    helmert_ilr::log_simplex_to_ilr(la0.data(), k, wa0.data());

    auto eval_all = [&](std::vector<double> const &wp,
                        std::vector<double> const &wa, double fk,
                        std::vector<double> *g_wp, std::vector<double> *g_wa,
                        double *g_f) -> double {
        std::vector<double> lp(k), pv(k), la(k), pa(k);
        const double slp =
            helmert_ilr::ilr_to_log_simplex(wp.data(), k, lp.data(), pv.data());
        const double sla =
            helmert_ilr::ilr_to_log_simplex(wa.data(), k, la.data(), pa.data());
        const double theta = (1.0 - fk) / fk;
        const double log_theta = std::log(theta);
        double alpha_sum = 0.0;
        for (int a = 0; a < k; ++a)
        {
            alpha_sum += ancestral_offset + theta * pa[a];
        }
        double r_sum = 0.0;
        double d_sum = 0.0;
        math_fast::stirling_residuals_pos(alpha_sum, r_sum, d_sum);
        const double log_alpha_sum = std::log(alpha_sum);
        const double psi_alpha_sum = d_sum + log_alpha_sum;
        double val = sla + r_sum - 0.5 * log_alpha_sum;
        std::vector<double> gv_p(k, 0.0);
        std::vector<double> d_log_anc(k, 0.0);
        double d_log_theta = 0.0;
        for (int a = 0; a < k; ++a)
        {
            double log_alpha_a = 0.0;
            double alpha_a = 0.0;
            double w_a = 1.0;
            if (ancestral_offset == 0.0)
            {
                log_alpha_a = log_theta + la[a];
                alpha_a = std::exp(log_alpha_a);
            }
            else
            {
                const double tp_anc = theta * pa[a];
                alpha_a = ancestral_offset + tp_anc;
                log_alpha_a = std::log(alpha_a);
                w_a = tp_anc / alpha_a;
            }
            double lt = 0.0;
            double g_la = 0.0;
            math_fast::dirichlet_term_and_grad_log_alpha(
                log_alpha_a, alpha_a, lp[a], pv[a], alpha_sum, log_alpha_sum,
                psi_alpha_sum, d_sum, lt, g_la);
            val += lt;
            gv_p[a] = alpha_a - alpha_sum * pv[a];
            d_log_anc[a] = w_a * g_la;
            d_log_theta += w_a * g_la;
        }
        (void)slp;
        if (g_wp != nullptr)
        {
            g_wp->resize(d);
            helmert_ilr::helmert_adj(gv_p.data(), k, g_wp->data());
        }
        if (g_wa != nullptr)
        {
            std::vector<double> gv_a(k, 0.0);
            double sum_da = 0.0;
            for (int a = 0; a < k; ++a)
            {
                sum_da += d_log_anc[a];
            }
            for (int a = 0; a < k; ++a)
            {
                gv_a[a] = d_log_anc[a] - pa[a] * sum_da;
            }
            helmert_ilr::add_ilr_jacobian_grad_clr(pa.data(), k, gv_a.data());
            g_wa->resize(d);
            helmert_ilr::helmert_adj(gv_a.data(), k, g_wa->data());
        }
        if (g_f != nullptr)
        {
            *g_f = (-1.0 / (fk * (1.0 - fk))) * d_log_theta;
        }
        return val;
    };

    std::vector<double> g_wp, g_wa;
    double g_f = 0.0;
    const double val0 = eval_all(wp0, wa0, drift, &g_wp, &g_wa, &g_f);
    const double prior0 = math_fast::f_model_dirichlet_log_prior(
        lp0, la0, (1.0 - drift) / drift, ancestral_offset);

    double wp_max_rel = 0.0;
    double wa_max_rel = 0.0;
    std::vector<double> wp = wp0;
    std::vector<double> wa = wa0;
    for (int j = 0; j < d; ++j)
    {
        wp[j] = wp0[j] + eps;
        const double vp = eval_all(wp, wa0, drift, nullptr, nullptr, nullptr);
        wp[j] = wp0[j] - eps;
        const double vm = eval_all(wp, wa0, drift, nullptr, nullptr, nullptr);
        wp[j] = wp0[j];
        const double fd = (vp - vm) / (2.0 * eps);
        const double err = std::abs(g_wp[j] - fd) /
                           std::max(1.0, std::max(std::abs(g_wp[j]), std::abs(fd)));
        wp_max_rel = std::max(wp_max_rel, err);

        wa[j] = wa0[j] + eps;
        const double ap = eval_all(wp0, wa, drift, nullptr, nullptr, nullptr);
        wa[j] = wa0[j] - eps;
        const double am = eval_all(wp0, wa, drift, nullptr, nullptr, nullptr);
        wa[j] = wa0[j];
        const double fda = (ap - am) / (2.0 * eps);
        const double erra =
            std::abs(g_wa[j] - fda) /
            std::max(1.0, std::max(std::abs(g_wa[j]), std::abs(fda)));
        wa_max_rel = std::max(wa_max_rel, erra);
    }
    const double df_eps = std::min(eps, 0.1 * std::min(drift, 1.0 - drift));
    const double fp =
        eval_all(wp0, wa0, drift + df_eps, nullptr, nullptr, nullptr);
    const double fm =
        eval_all(wp0, wa0, drift - df_eps, nullptr, nullptr, nullptr);
    const double fdf = (fp - fm) / (2.0 * df_eps);
    const double f_rel =
        std::abs(g_f - fdf) /
        std::max(1.0, std::max(std::abs(g_f), std::abs(fdf)));

    return Rcpp::List::create(Rcpp::Named("val") = val0,
                              Rcpp::Named("prior") = prior0,
                              Rcpp::Named("wp_max_rel") = wp_max_rel,
                              Rcpp::Named("wa_max_rel") = wa_max_rel,
                              Rcpp::Named("f_rel") = f_rel,
                              Rcpp::Named("all_finite") =
                                  std::isfinite(val0) && std::isfinite(prior0) &&
                                  std::isfinite(g_f));
}

/// Inject an extreme rare allele (where float p == 0.0f) into a chain and run
/// eff_coi, NUTS/SALT, split-merge, and state_error checks.
// [[Rcpp::export]]
Rcpp::List extreme_rare_allele_probe(Rcpp::List args, double rare_log_p = -120.0,
                                     int n_sweeps = 6)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    ChainProbe probe(mcmc.chains[0]);
    Rcpp::List before = probe.inject_rare_allele_and_check(rare_log_p);
    Rcpp::List grads = Rcpp::List::create();
    if (params.freq_use_nuts)
    {
        grads = probe.freq_nuts_grad_check(1e-6);
    }
    for (int s = 0; s < n_sweeps; ++s)
    {
        const bool sm = params.split_merge_interval > 0 &&
                        (s % params.split_merge_interval == 0);
        mcmc.sweep(mcmc.chains[0], s, MCMC::SweepPhase::Burnin, sm);
    }
    const auto after_err = probe.state_error();
    return Rcpp::List::create(
        Rcpp::Named("before") = before,
        Rcpp::Named("grads") = grads,
        Rcpp::Named("after_fresh_err") = after_err.fresh,
        Rcpp::Named("after_fresh_field") = after_err.fresh_field,
        Rcpp::Named("after_saved_err") = after_err.saved,
        Rcpp::Named("after_saved_field") = after_err.saved_field,
        Rcpp::Named("after_llik_finite") =
            std::isfinite(mcmc.chains[0].get_llik()),
        Rcpp::Named("after_prior_finite") =
            std::isfinite(mcmc.chains[0].get_prior()));
}
