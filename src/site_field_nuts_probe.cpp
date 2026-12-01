#include "chain.h"
#include "dense_linalg.h"
#include "family_founder_law.h"
#include "genotyping_data.h"
#include "helmert_ilr.h"
#include "mcmc.h"
#include "parameters.h"
#include "transmission_process.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace
{
double logit_p(double x) noexcept { return std::log(x) - std::log1p(-x); }

double bounded_logit_p(double x, double lo, double hi) noexcept
{
    const double frac = std::clamp((x - lo) / (hi - lo), 1e-12, 1.0 - 1e-12);
    return std::log(frac) - std::log1p(-frac);
}
}  // namespace

class SiteFieldNutsProbe
{
   public:
    static Rcpp::List check_all_potentials(Chain &c, double eps)
    {
        auto &f = c.site_field_;
        const int n = f.num_sites;
        const int num_loci = static_cast<int>(c.genotyping_data.num_loci);
        if (c.params.clone_sharing && c.params.clone_families)
        {
            c.collect_family_members();
        }

        auto check_fn = [&](std::vector<double> const &q0, auto &&fn) {
            const int d = static_cast<int>(q0.size());
            std::vector<double> g_ana(d, 0.0);
            std::vector<double> g_fd(d, 0.0);
            std::vector<double> g_tmp(d, 0.0);
            const double u0 = fn(q0.data(), g_ana.data());
            std::vector<double> qp = q0;
            std::vector<double> qm = q0;
            double max_abs = 0.0;
            double max_rel = 0.0;
            for (int i = 0; i < d; ++i)
            {
                qp[i] = q0[i] + eps;
                qm[i] = q0[i] - eps;
                const double up = fn(qp.data(), g_tmp.data());
                const double um = fn(qm.data(), g_tmp.data());
                qp[i] = q0[i];
                qm[i] = q0[i];
                g_fd[i] = (up - um) / (2.0 * eps);
                const double ae = std::abs(g_ana[i] - g_fd[i]);
                const double scale =
                    std::max(1.0, std::max(std::abs(g_ana[i]), std::abs(g_fd[i])));
                max_abs = std::max(max_abs, ae);
                max_rel = std::max(max_rel, ae / scale);
            }
            return Rcpp::List::create(Rcpp::Named("u0") = u0,
                                      Rcpp::Named("max_abs_err") = max_abs,
                                      Rcpp::Named("max_rel_err") = max_rel,
                                      Rcpp::Named("grad_analytic") = g_ana,
                                      Rcpp::Named("grad_fd") = g_fd);
        };

        // 1. Per-locus tables-held w_anc_l
        double anc_max_abs = 0.0;
        double anc_max_rel = 0.0;
        for (int l = 0; l < num_loci; ++l)
        {
            const int k = static_cast<int>(c.p_anc[l].size());
            std::vector<double> ones_pg(k, 0.0);
            std::vector<double> log_anc0(k);
            std::vector<double> anc_d(k);
            double s_anc = 0.0;
            for (int a = 0; a < k; ++a)
            {
                anc_d[a] = static_cast<double>(c.p_anc[l][a]);
                s_anc += anc_d[a];
                log_anc0[a] = std::log(anc_d[a]);
                for (int d = 0; d < n; ++d)
                {
                    ones_pg[a] += f.precision_g[l][a][d];
                }
            }
            for (int a = 0; a < k; ++a)
            {
                anc_d[a] /= s_anc;
            }
            std::vector<double> w0(k - 1);
            helmert_ilr::simplex_to_ilr(anc_d.data(), k, w0.data());
            Rcpp::List res = check_fn(w0, [&](const double *w, double *g) {
                return c.site_field_anc_held_potential(l, ones_pg, log_anc0, w,
                                                       g);
            });
            anc_max_abs =
                std::max(anc_max_abs, Rcpp::as<double>(res["max_abs_err"]));
            anc_max_rel =
                std::max(anc_max_rel, Rcpp::as<double>(res["max_rel_err"]));
        }

        // 2. 3D centered hyperparameters
        std::vector<double> sg(static_cast<std::size_t>(n) * n, 0.0);
        int total_alleles = 0;
        for (int l = 0; l < num_loci; ++l)
        {
            const int k = static_cast<int>(c.p_anc[l].size());
            total_alleles += k;
            for (int a = 0; a < k; ++a)
            {
                const double wt = std::max(static_cast<double>(c.p_anc[l][a]),
                                           SiteField::scale_floor);
                auto const &x = f.g[l][a];
                for (int i = 0; i < n; ++i)
                {
                    for (int j = 0; j < n; ++j)
                    {
                        sg[static_cast<std::size_t>(i) * n + j] +=
                            wt * x[i] * x[j];
                    }
                }
            }
        }
        const double log_lmin = std::log(f.length_min);
        const double log_lmax = std::log(f.length_max);
        std::vector<double> z0 = {
            logit_p(f.variance),
            bounded_logit_p(std::log(f.length), log_lmin, log_lmax),
            logit_p(f.nugget)};
        Rcpp::List centered_res = check_fn(z0, [&](const double *z, double *g) {
            return c.site_field_hyper_centered_potential(sg, total_alleles, z,
                                                         g);
        });

        // 3. Full joint potential (u_all, w_anc_all, z_var, z_len, z_nugget)
        std::vector<double> q_joint;
        for (int l = 0; l < num_loci; ++l)
        {
            const int k = static_cast<int>(c.p_anc[l].size());
            std::vector<double> anc_d(k);
            double s_anc = 0.0;
            for (int a = 0; a < k; ++a)
            {
                anc_d[a] = static_cast<double>(c.p_anc[l][a]);
                s_anc += anc_d[a];
            }
            for (int a = 0; a < k; ++a)
            {
                anc_d[a] /= s_anc;
                const double inv_rs = 1.0 / std::sqrt(f.scale(anc_d[a]));
                const auto u = dense::chol_solve_lower(f.lower, f.g[l][a]);
                for (int d = 0; d < n; ++d)
                {
                    q_joint.push_back(u[d] * inv_rs);
                }
            }
            std::vector<double> w_l(k - 1);
            helmert_ilr::simplex_to_ilr(anc_d.data(), k, w_l.data());
            q_joint.insert(q_joint.end(), w_l.begin(), w_l.end());
        }
        q_joint.push_back(z0[0]);
        q_joint.push_back(z0[1]);
        q_joint.push_back(z0[2]);
        Rcpp::List joint_res = check_fn(q_joint, [&](const double *q, double *g) {
            return c.site_field_joint_potential(q, g);
        });

        return Rcpp::List::create(
            Rcpp::Named("joint") = joint_res,
            Rcpp::Named("anc_held_max_abs_err") = anc_max_abs,
            Rcpp::Named("anc_held_max_rel_err") = anc_max_rel,
            Rcpp::Named("hyper_centered") = centered_res);
    }
};

// [[Rcpp::export]]
Rcpp::List helmert_ilr_probe(Rcpp::NumericVector p_in, double eps = 1e-6)
{
    const int k = static_cast<int>(p_in.size());
    std::vector<double> p(p_in.begin(), p_in.end());
    double sum_p = 0.0;
    for (double v : p)
    {
        sum_p += v;
    }
    for (double &v : p)
    {
        v /= sum_p;
    }

    std::vector<double> w(std::max(0, k - 1), 0.0);
    std::vector<double> v(k, 0.0);
    std::vector<double> p_rt(k, 0.0);
    helmert_ilr::simplex_to_ilr(p.data(), k, w.data());
    const double sum_log_p =
        helmert_ilr::ilr_to_simplex(w.data(), k, v.data(), p_rt.data());
    double rt_err = 0.0;
    for (int a = 0; a < k; ++a)
    {
        rt_err = std::max(rt_err, std::abs(p[a] - p_rt[a]));
    }

    // Check Q^T Q = I_{k - 1} and Q^T 1 = 0.
    const int d = k - 1;
    double ortho_err = 0.0;
    std::vector<double> e(d, 0.0);
    std::vector<double> col(k, 0.0);
    std::vector<double> back(d, 0.0);
    for (int j = 0; j < d; ++j)
    {
        std::fill(e.begin(), e.end(), 0.0);
        e[j] = 1.0;
        helmert_ilr::helmert_fwd(e.data(), k, col.data());
        double col_sum = 0.0;
        for (int a = 0; a < k; ++a)
        {
            col_sum += col[a];
        }
        ortho_err = std::max(ortho_err, std::abs(col_sum));
        helmert_ilr::helmert_adj(col.data(), k, back.data());
        for (int i = 0; i < d; ++i)
        {
            ortho_err = std::max(ortho_err,
                                 std::abs(back[i] - (i == j ? 1.0 : 0.0)));
        }
    }

    // Check log |det d(p_0..p_{k-2})/dw| against numerical Jacobian matrix.
    const double log_jac_ana = helmert_ilr::ilr_log_det_jacobian(sum_log_p, k);
    Rcpp::NumericMatrix jac(d, d);
    std::vector<double> wp = w;
    std::vector<double> wm = w;
    std::vector<double> pp(k), pm(k), vt(k);
    for (int j = 0; j < d; ++j)
    {
        wp[j] = w[j] + eps;
        wm[j] = w[j] - eps;
        helmert_ilr::ilr_to_simplex(wp.data(), k, vt.data(), pp.data());
        helmert_ilr::ilr_to_simplex(wm.data(), k, vt.data(), pm.data());
        wp[j] = w[j];
        wm[j] = w[j];
        for (int i = 0; i < d; ++i)
        {
            jac(i, j) = (pp[i] - pm[i]) / (2.0 * eps);
        }
    }

    // Check VJP of f(w) = sum_a c_a p_a + ilr_log_det_jacobian(w).
    std::vector<double> c(k);
    for (int a = 0; a < k; ++a)
    {
        c[a] = 0.3 * (a + 1) - 0.1 * ((a * a) % 5);
    }
    auto eval_f = [&](std::vector<double> const &ww) {
        std::vector<double> vv(k), qq(k);
        const double slp =
            helmert_ilr::ilr_to_simplex(ww.data(), k, vv.data(), qq.data());
        double val = helmert_ilr::ilr_log_det_jacobian(slp, k);
        for (int a = 0; a < k; ++a)
        {
            val += c[a] * qq[a];
        }
        return val;
    };
    std::vector<double> gv(k, 0.0), gw_ana(d, 0.0), gw_fd(d, 0.0);
    helmert_ilr::softmax_vjp(p_rt.data(), c.data(), k, gv.data());
    helmert_ilr::add_ilr_jacobian_grad_clr(p_rt.data(), k, gv.data());
    helmert_ilr::helmert_adj(gv.data(), k, gw_ana.data());
    double vjp_err = 0.0;
    double vjp_rel_err = 0.0;
    for (int j = 0; j < d; ++j)
    {
        wp[j] = w[j] + eps;
        wm[j] = w[j] - eps;
        gw_fd[j] = (eval_f(wp) - eval_f(wm)) / (2.0 * eps);
        wp[j] = w[j];
        wm[j] = w[j];
        const double ae = std::abs(gw_ana[j] - gw_fd[j]);
        const double sc =
            std::max(1.0, std::max(std::abs(gw_ana[j]), std::abs(gw_fd[j])));
        vjp_err = std::max(vjp_err, ae);
        vjp_rel_err = std::max(vjp_rel_err, ae / sc);
    }

    return Rcpp::List::create(Rcpp::Named("roundtrip_err") = rt_err,
                              Rcpp::Named("ortho_err") = ortho_err,
                              Rcpp::Named("log_jac_analytic") = log_jac_ana,
                              Rcpp::Named("jacobian_matrix") = jac,
                              Rcpp::Named("vjp_err") = vjp_err,
                              Rcpp::Named("vjp_rel_err") = vjp_rel_err);
}

// [[Rcpp::export]]
Rcpp::List transmission_grad_probe(Rcpp::IntegerVector latent_in,
                                   Rcpp::NumericVector freq_in, int base,
                                   int trials, double rate,
                                   Rcpp::IntegerVector founders_in,
                                   double mismatch_rate, double eps = 1e-6)
{
    std::vector<int> latent(latent_in.begin(), latent_in.end());
    std::vector<double> freqs(freq_in.begin(), freq_in.end());
    std::vector<float> freqs_f(freqs.size());
    for (std::size_t i = 0; i < freqs.size(); ++i)
    {
        freqs_f[i] = static_cast<float>(freqs[i]);
    }
    std::vector<int> founders(founders_in.begin(), founders_in.end());

    const int max_coi = std::max(base + trials, 20);
    TransmissionProcess tx(max_coi, false);
    const LineageLaw law{base, trials, rate};

    std::vector<double> grad_ana(freqs.size(), 0.0);
    const double ll = tx.log_likelihood_and_grad(latent, freqs, law, founders,
                                                 mismatch_rate, grad_ana, 1.0);
    const double ll_float_ref = static_cast<double>(
        tx.log_likelihood(latent, freqs_f, law, founders, mismatch_rate));

    std::vector<double> grad_fd(freqs.size(), 0.0);
    std::vector<double> tmp_grad(freqs.size(), 0.0);
    std::vector<double> fp = freqs;
    std::vector<double> fm = freqs;
    double max_abs = 0.0;
    double max_rel = 0.0;
    for (std::size_t a = 0; a < freqs.size(); ++a)
    {
        const double h = std::min(eps, 0.25 * freqs[a]);
        fp[a] = freqs[a] + h;
        fm[a] = freqs[a] - h;
        tmp_grad.assign(freqs.size(), 0.0);
        const double lp = tx.log_likelihood_and_grad(latent, fp, law, founders,
                                                     mismatch_rate, tmp_grad);
        tmp_grad.assign(freqs.size(), 0.0);
        const double lm = tx.log_likelihood_and_grad(latent, fm, law, founders,
                                                     mismatch_rate, tmp_grad);
        fp[a] = freqs[a];
        fm[a] = freqs[a];
        grad_fd[a] = (lp - lm) / (2.0 * h);
        const double ae = std::abs(grad_ana[a] - grad_fd[a]);
        const double sc =
            std::max(1.0, std::max(std::abs(grad_ana[a]), std::abs(grad_fd[a])));
        max_abs = std::max(max_abs, ae);
        max_rel = std::max(max_rel, ae / sc);
    }

    return Rcpp::List::create(Rcpp::Named("log_lik") = ll,
                              Rcpp::Named("log_lik_float_ref") = ll_float_ref,
                              Rcpp::Named("grad_analytic") = grad_ana,
                              Rcpp::Named("grad_fd") = grad_fd,
                              Rcpp::Named("max_abs_err") = max_abs,
                              Rcpp::Named("max_rel_err") = max_rel);
}

// [[Rcpp::export]]
Rcpp::List founder_law_grad_probe(
    Rcpp::NumericVector table_in, Rcpp::IntegerVector founders_in, int parents,
    double drift, double mismatch, Rcpp::Nullable<Rcpp::NumericVector> shares_in,
    Rcpp::Nullable<Rcpp::NumericVector> fresh_in,
    Rcpp::Nullable<Rcpp::IntegerVector> outcross_in, double likeness,
    Rcpp::Nullable<Rcpp::IntegerVector> sides_in, double eps = 1e-6)
{
    UrnFounderLaw law;
    law.parents = parents;
    law.drift = static_cast<float>(drift);
    law.mismatch = mismatch;

    std::vector<double> table(table_in.begin(), table_in.end());
    std::vector<float> table_f(table.size());
    for (std::size_t a = 0; a < table.size(); ++a)
    {
        table_f[a] = static_cast<float>(table[a]);
    }
    std::vector<int> founders(founders_in.begin(), founders_in.end());

    std::vector<double> shares_v, fresh_v;
    std::vector<int> outcross_v, sides_v;
    const std::vector<double> *shares = nullptr;
    const std::vector<double> *fresh = nullptr;
    const std::vector<int> *outcross = nullptr;
    const std::vector<int> *sides = nullptr;
    if (shares_in.isNotNull())
    {
        Rcpp::NumericVector sv(shares_in);
        if (sv.size() > 0)
        {
            shares_v.assign(sv.begin(), sv.end());
            shares = &shares_v;
        }
    }
    if (fresh_in.isNotNull())
    {
        Rcpp::NumericVector fv(fresh_in);
        if (fv.size() > 0)
        {
            fresh_v.assign(fv.begin(), fv.end());
            fresh = &fresh_v;
        }
    }
    if (outcross_in.isNotNull())
    {
        Rcpp::IntegerVector ov(outcross_in);
        if (ov.size() > 0)
        {
            outcross_v.assign(ov.begin(), ov.end());
            outcross = &outcross_v;
        }
    }
    if (sides_in.isNotNull())
    {
        Rcpp::IntegerVector sv(sides_in);
        if (sv.size() > 0)
        {
            sides_v.assign(sv.begin(), sv.end());
            sides = &sides_v;
        }
    }

    std::vector<double> grad_tab(table.size(), 0.0);
    std::vector<double> grad_fresh(founders.size(), 0.0);
    const double val = law.collapsed_log_mass_and_grad(
        table, founders, grad_tab, shares, fresh,
        fresh != nullptr ? &grad_fresh : nullptr, outcross, likeness, sides);
    const double val_ref = law.collapsed_log_mass(
        table_f, founders, nullptr, shares, fresh, outcross, likeness, sides);

    std::vector<double> grad_tab_fd(table.size(), 0.0);
    std::vector<double> tmp_tab(table.size(), 0.0);
    std::vector<double> tmp_fr(founders.size(), 0.0);
    std::vector<double> tp = table, tm = table;
    double tab_max_abs = 0.0, tab_max_rel = 0.0;
    for (std::size_t a = 0; a < table.size(); ++a)
    {
        const double h = std::min(eps, 0.25 * table[a]);
        tp[a] = table[a] + h;
        tm[a] = table[a] - h;
        tmp_tab.assign(table.size(), 0.0);
        const double vp = law.collapsed_log_mass_and_grad(
            tp, founders, tmp_tab, shares, fresh, nullptr, outcross, likeness,
            sides);
        tmp_tab.assign(table.size(), 0.0);
        const double vm = law.collapsed_log_mass_and_grad(
            tm, founders, tmp_tab, shares, fresh, nullptr, outcross, likeness,
            sides);
        tp[a] = table[a];
        tm[a] = table[a];
        grad_tab_fd[a] = (vp - vm) / (2.0 * h);
        const double ae = std::abs(grad_tab[a] - grad_tab_fd[a]);
        const double sc = std::max(
            1.0, std::max(std::abs(grad_tab[a]), std::abs(grad_tab_fd[a])));
        tab_max_abs = std::max(tab_max_abs, ae);
        tab_max_rel = std::max(tab_max_rel, ae / sc);
    }

    std::vector<double> grad_fr_fd(founders.size(), 0.0);
    double fr_max_abs = 0.0, fr_max_rel = 0.0;
    if (fresh != nullptr)
    {
        std::vector<double> fp = fresh_v, fm = fresh_v;
        for (std::size_t i = 0; i < founders.size(); ++i)
        {
            const double h = std::min(eps, 0.25 * fresh_v[i]);
            fp[i] = fresh_v[i] + h;
            fm[i] = fresh_v[i] - h;
            tmp_tab.assign(table.size(), 0.0);
            const double vp = law.collapsed_log_mass_and_grad(
                table, founders, tmp_tab, shares, &fp, nullptr, outcross,
                likeness, sides);
            tmp_tab.assign(table.size(), 0.0);
            const double vm = law.collapsed_log_mass_and_grad(
                table, founders, tmp_tab, shares, &fm, nullptr, outcross,
                likeness, sides);
            fp[i] = fresh_v[i];
            fm[i] = fresh_v[i];
            grad_fr_fd[i] = (vp - vm) / (2.0 * h);
            const double ae = std::abs(grad_fresh[i] - grad_fr_fd[i]);
            const double sc = std::max(
                1.0, std::max(std::abs(grad_fresh[i]), std::abs(grad_fr_fd[i])));
            fr_max_abs = std::max(fr_max_abs, ae);
            fr_max_rel = std::max(fr_max_rel, ae / sc);
        }
    }

    return Rcpp::List::create(
        Rcpp::Named("log_mass") = val,
        Rcpp::Named("log_mass_ref") = val_ref,
        Rcpp::Named("grad_table_analytic") = grad_tab,
        Rcpp::Named("grad_table_fd") = grad_tab_fd,
        Rcpp::Named("table_max_abs_err") = tab_max_abs,
        Rcpp::Named("table_max_rel_err") = tab_max_rel,
        Rcpp::Named("grad_fresh_analytic") = grad_fresh,
        Rcpp::Named("grad_fresh_fd") = grad_fr_fd,
        Rcpp::Named("fresh_max_abs_err") = fr_max_abs,
        Rcpp::Named("fresh_max_rel_err") = fr_max_rel);
}

// [[Rcpp::export]]
Rcpp::List site_field_grad_probe(Rcpp::List args, int sweeps_before = 5,
                                 double eps = 1e-6)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    for (int s = 0; s < sweeps_before; ++s)
    {
        mcmc.burnin(s);
    }
    return SiteFieldNutsProbe::check_all_potentials(mcmc.chains[0], eps);
}
