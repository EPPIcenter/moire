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
double sigmoid_p(double z) noexcept
{
    if (z >= 0.0)
    {
        return 1.0 / (1.0 + std::exp(-z));
    }
    const double ez = std::exp(z);
    return ez / (1.0 + ez);
}

double log_sigmoid_p(double z) noexcept
{
    if (z >= 0.0)
    {
        return -std::log1p(std::exp(-z));
    }
    return z - std::log1p(std::exp(z));
}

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

        // 4. Live clone/family coverage diagnostics so tests verify non-empty
        //    parent-law terms (families, partial members, cross-site outsiders).
        int num_live_clones = 0;
        int num_families = 0;
        int num_partial = 0;
        int num_outsiders = 0;
        int num_outcross = 0;
        if (c.params.clone_sharing)
        {
            for (std::size_t cid = 0; cid < c.clones_.size(); ++cid)
            {
                if (c.clones_[cid].is_live())
                {
                    ++num_live_clones;
                }
            }
            if (c.params.clone_families)
            {
                for (auto const &members : c.family_members_)
                {
                    if (members.size() >= 2)
                    {
                        ++num_families;
                    }
                    if (members.empty())
                    {
                        continue;
                    }
                    const int origin = c.clones_[members[0]].population;
                    for (const int cid : members)
                    {
                        if (c.clones_[cid].is_partial())
                        {
                            ++num_partial;
                            if (c.two_origins() &&
                                c.clones_[cid].outsider != origin)
                            {
                                ++num_outsiders;
                            }
                        }
                        if (c.clones_[cid].in_outcross())
                        {
                            ++num_outcross;
                        }
                    }
                }
            }
        }

        // 5. Potential-vs-posterior assembly checks after actual Chain write-back:
        //    verify U(q2) - U(q1) == -[(temp * llik + prior + log_jac)(q2)
        //                            - (temp * llik + prior + log_jac)(q1)]
        //    for all three potentials (joint, anc_held, hyper_centered).
        const int num_samples = static_cast<int>(c.genotyping_data.num_samples);
        auto write_joint_and_score = [&](std::vector<double> const &q) -> double {
            const int h_off = static_cast<int>(q.size()) - 3;
            const double v_new = sigmoid_p(q[h_off]);
            const double s_len = sigmoid_p(q[h_off + 1]);
            const double len_new =
                std::exp(log_lmin + s_len * (log_lmax - log_lmin));
            const double nu_new = sigmoid_p(q[h_off + 2]);
            if (!f.build_kernel(len_new, nu_new))
            {
                Rcpp::stop("assembly probe: build_kernel failed");
            }
            f.variance = v_new;

            double log_jac =
                (log_sigmoid_p(q[h_off]) + log_sigmoid_p(-q[h_off])) +
                (std::log(len_new) + log_sigmoid_p(q[h_off + 1]) +
                 log_sigmoid_p(-q[h_off + 1])) +
                (log_sigmoid_p(q[h_off + 2]) + log_sigmoid_p(-q[h_off + 2]));
            const double log_det_l = dense::log_det_chol(f.lower, n);

            int off = 0;
            for (int l = 0; l < num_loci; ++l)
            {
                const int k = static_cast<int>(c.p_anc[l].size());
                const int u_dim = n * k;
                const double *q_u = q.data() + off;
                const double *q_w = q_u + u_dim;
                off += u_dim + (k - 1);

                std::vector<double> v_anc(k), p_anc_d(k);
                const double sum_log_anc = helmert_ilr::ilr_to_simplex(
                    q_w, k, v_anc.data(), p_anc_d.data());
                log_jac += sum_log_anc;
                for (int a = 0; a < k; ++a)
                {
                    c.p_anc[l][a] = static_cast<float>(p_anc_d[a]);
                    const double s_a = f.scale(c.p_anc[l][a]);
                    const double root_s = std::sqrt(s_a);
                    log_jac += 0.5 * n * std::log(s_a) + log_det_l;
                    const double *u_a = q_u + static_cast<std::size_t>(a) * n;
                    for (int d = 0; d < n; ++d)
                    {
                        double lv = 0.0;
                        for (int col = 0; col <= d; ++col)
                        {
                            lv += f.lower[static_cast<std::size_t>(d) * n + col] *
                                  u_a[col];
                        }
                        f.g[l][a][d] = root_s * lv;
                    }
                }
                if (!c.site_field_locus_tables(l))
                {
                    Rcpp::stop("assembly probe: table below floor");
                }
            }
            double total_sf = f.hyper_log_prior();
            for (int l = 0; l < num_loci; ++l)
            {
                for (std::size_t a = 0; a < f.g[l].size(); ++a)
                {
                    f.refresh(l, static_cast<int>(a));
                    f.term[l][a] =
                        f.log_density(f.quad[l][a], f.scale(c.p_anc[l][a]));
                    total_sf += f.term[l][a];
                }
                for (int i = 0; i < num_samples; ++i)
                {
                    c.calculate_genotype_likelihood(i, l);
                    c.save_genotype_likelihood(i, l);
                }
                c.calculate_founder_prior(l);
                c.save_founder_prior(l);
            }
            c.site_field_prior_ = total_sf;
            const double ll = c.calc_new_likelihood();
            c.accept_llik(ll);
            c.prior = c.calc_new_prior();
            return c.tempered_llik(ll) + c.prior + log_jac;
        };

        std::vector<double> g_tmp(q_joint.size(), 0.0);
        std::vector<double> q_joint2 = q_joint;
        const int h_off = static_cast<int>(q_joint2.size()) - 3;
        for (int i = 0; i < h_off; ++i)
        {
            q_joint2[i] += ((i % 2 == 0) ? 0.04 : -0.04);
        }
        q_joint2[h_off] += 0.08;
        q_joint2[h_off + 1] -= 0.07;
        q_joint2[h_off + 2] += 0.06;

        const double u_j1 = c.site_field_joint_potential(q_joint.data(), g_tmp.data());
        const double u_j2 = c.site_field_joint_potential(q_joint2.data(), g_tmp.data());
        const double lp_j1 = write_joint_and_score(q_joint);
        const double lp_j2 = write_joint_and_score(q_joint2);
        write_joint_and_score(q_joint);  // restore q1
        const double joint_assembly_err =
            std::abs((u_j2 - u_j1) + (lp_j2 - lp_j1));

        // Ancestral-held assembly check on locus 0 (tables held fixed).
        double anc_held_assembly_err = 0.0;
        {
            const int l = 0;
            const int k = static_cast<int>(c.p_anc[l].size());
            std::vector<double> ones_pg(k, 0.0), log_anc0(k), anc_d(k);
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
            std::vector<double> w1(k - 1), w2(k - 1), gw(k - 1);
            helmert_ilr::simplex_to_ilr(anc_d.data(), k, w1.data());
            for (int j = 0; j < k - 1; ++j)
            {
                w2[j] = w1[j] + ((j % 2 == 0) ? 0.05 : -0.05);
            }
            const double u_a1 = c.site_field_anc_held_potential(
                l, ones_pg, log_anc0, w1.data(), gw.data());
            const double u_a2 = c.site_field_anc_held_potential(
                l, ones_pg, log_anc0, w2.data(), gw.data());
            const auto saved_g0 = f.g[l];
            const auto saved_anc0 = c.p_anc[l];
            const double saved_sf_prior = c.site_field_prior_;
            auto score_anc_held = [&](std::vector<double> const &w) -> double {
                std::vector<double> va(k), pa(k);
                const double sl = helmert_ilr::ilr_to_simplex(
                    w.data(), k, va.data(), pa.data());
                double prior_delta = 0.0;
                for (int a = 0; a < k; ++a)
                {
                    const float new_anc = static_cast<float>(pa[a]);
                    const double shift =
                        std::log(static_cast<double>(new_anc)) - log_anc0[a];
                    c.p_anc[l][a] = new_anc;
                    for (int d = 0; d < n; ++d)
                    {
                        f.g[l][a][d] = saved_g0[a][d] - shift;
                    }
                    f.refresh(l, a);
                    const double term_new =
                        f.log_density(f.quad[l][a], f.scale(c.p_anc[l][a]));
                    prior_delta += term_new - f.term[l][a];
                }
                c.site_field_prior_ = saved_sf_prior + prior_delta;
                return c.calc_new_prior() + sl;
            };
            const double lp_a1 = score_anc_held(w1);
            const double lp_a2 = score_anc_held(w2);
            // Restore locus 0 cleanly.
            f.g[l] = saved_g0;
            c.p_anc[l] = saved_anc0;
            for (int a = 0; a < k; ++a)
            {
                f.refresh(l, a);
                f.term[l][a] = f.log_density(f.quad[l][a], f.scale(c.p_anc[l][a]));
            }
            c.site_field_prior_ = saved_sf_prior;
            c.prior = c.calc_new_prior();
            anc_held_assembly_err =
                std::abs((u_a2 - u_a1) + (lp_a2 - lp_a1));
        }

        // Hyper-centered assembly check (g and tables held fixed).
        double hyper_centered_assembly_err = 0.0;
        {
            std::vector<double> z2 = {z0[0] + 0.08, z0[1] - 0.07, z0[2] + 0.06};
            std::vector<double> gz(3, 0.0);
            const double u_h1 = c.site_field_hyper_centered_potential(
                sg, total_alleles, z0.data(), gz.data());
            const double u_h2 = c.site_field_hyper_centered_potential(
                sg, total_alleles, z2.data(), gz.data());
            const double old_v = f.variance;
            const double old_l = f.length;
            const double old_nu = f.nugget;
            auto score_hyper = [&](std::vector<double> const &z) -> double {
                const double v_n = sigmoid_p(z[0]);
                const double s_l = sigmoid_p(z[1]);
                const double len_n =
                    std::exp(log_lmin + s_l * (log_lmax - log_lmin));
                const double nu_n = sigmoid_p(z[2]);
                if (!f.build_kernel(len_n, nu_n))
                {
                    Rcpp::stop("build_kernel failed in score_hyper");
                }
                f.variance = v_n;
                double tot = f.hyper_log_prior();
                for (int l = 0; l < num_loci; ++l)
                {
                    for (std::size_t a = 0; a < f.g[l].size(); ++a)
                    {
                        f.refresh(l, static_cast<int>(a));
                        f.term[l][a] =
                            f.log_density(f.quad[l][a], f.scale(c.p_anc[l][a]));
                        tot += f.term[l][a];
                    }
                }
                c.site_field_prior_ = tot;
                const double lj =
                    (log_sigmoid_p(z[0]) + log_sigmoid_p(-z[0])) +
                    (std::log(len_n) + log_sigmoid_p(z[1]) +
                     log_sigmoid_p(-z[1])) +
                    (log_sigmoid_p(z[2]) + log_sigmoid_p(-z[2]));
                return c.calc_new_prior() + lj;
            };
            const double lp_h1 = score_hyper(z0);
            const double lp_h2 = score_hyper(z2);
            if (!f.build_kernel(old_l, old_nu))
            {
                Rcpp::stop("build_kernel restore failed in score_hyper");
            }
            f.variance = old_v;
            score_hyper(z0);
            c.prior = c.calc_new_prior();
            hyper_centered_assembly_err =
                std::abs((u_h2 - u_h1) + (lp_h2 - lp_h1));
        }

        return Rcpp::List::create(
            Rcpp::Named("joint") = joint_res,
            Rcpp::Named("anc_held_max_abs_err") = anc_max_abs,
            Rcpp::Named("anc_held_max_rel_err") = anc_max_rel,
            Rcpp::Named("hyper_centered") = centered_res,
            Rcpp::Named("num_live_clones") = num_live_clones,
            Rcpp::Named("num_families") = num_families,
            Rcpp::Named("num_partial") = num_partial,
            Rcpp::Named("num_outsiders") = num_outsiders,
            Rcpp::Named("num_outcross") = num_outcross,
            Rcpp::Named("joint_assembly_err") = joint_assembly_err,
            Rcpp::Named("anc_held_assembly_err") = anc_held_assembly_err,
            Rcpp::Named("hyper_centered_assembly_err") =
                hyper_centered_assembly_err);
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
                                 double eps = 1e-6, double temperature = 1.0)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    if (temperature > 0.0 && temperature != 1.0)
    {
        mcmc.chains[0].temp = static_cast<float>(temperature);
    }
    for (int s = 0; s < sweeps_before; ++s)
    {
        mcmc.burnin(s);
    }
    return SiteFieldNutsProbe::check_all_potentials(mcmc.chains[0], eps);
}
