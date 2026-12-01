#pragma once

#ifndef SITE_FIELD_H_
#define SITE_FIELD_H_

#include "block_nuts.h"

#include <vector>

// The site field (ADR-0017, step 4): with known sites, a prior on the
// sites' tables that lets nearby sites' frequencies agree, in place of the
// F-model's independent drift from the ancestral table. Site d's table at
// locus l is
//
//   p_d,l = softmax_a(log anc_l,a + g_l,a(d)),
//
// and each g_l,a is an independent Gaussian process across the sites,
// mean 0 and covariance s_l,a R, with
//
//   R(d, e) = (1 - nugget) exp(-dist(d, e) / length) + nugget [d = e]
//   s_l,a   = variance / a,  a = max(anc_l,a, scale_floor).
//
// The scale is the delta method's through the softmax: to first order
// p_a - a_a = a_a (g_a - sum_b a_b g_b), so with the fields independent
// across alleles Var p_a = a_a^2 ((1 - a_a)^2 s_a + sum_{b != a} a_b^2 s_b),
// which is the F-model's F a_a (1 - a_a) exactly when s_b = F / a_b. So
// `variance` reads as F at distance 0, and variance (1 - nugget)
// exp(-dist / length) as the drift two sites share. The nugget is a site's
// own drift. (Until 2026-11-18 the scale was variance (1 - a) / a, the
// delta method on log p without the renormalisation, which gave common
// alleles less spread than F: half of it at two equal alleles; model
// review, D1.) The floor keeps a rare ancestral allele's log-scale spread
// at most 100 times the variance: at anc 1e-4 the delta method gives a
// standard deviation 100 times sqrt(variance), which would leave that
// allele's site frequencies free. Priors: variance and nugget
// uniform on (0, 1), length log-uniform on [length_min, length_max], the
// ancestral table flat Dirichlet.
//
// The state is g ([locus][allele][site]) and the hyperparameters; the
// chain's p[site][locus] is derived and p_anc is the ancestral table.
// Cached per locus and allele: q = g' R^{-1} g and R^{-1} g, so a change
// at one site rescores in O(sites).
class SiteField
{
   public:
    static constexpr double scale_floor = 0.01;

    int num_sites{0};
    // Site distances, row-major num_sites x num_sites.
    std::vector<double> dist{};

    double variance{0.05};
    double length{1.0};
    double nugget{0.5};
    double length_min{1.0};
    double length_max{2.0};

    // [locus][allele][site]
    std::vector<std::vector<std::vector<double>>> g{};
    // [locus][allele][site]: R^{-1} g
    std::vector<std::vector<std::vector<double>>> precision_g{};
    // [locus][allele]: g' R^{-1} g, and its log prior term.
    std::vector<std::vector<double>> quad{};
    std::vector<std::vector<double>> term{};

    // R's lower Cholesky factor and inverse, at (length, nugget).
    std::vector<double> lower{};
    std::vector<double> precision{};
    // R^{-1} 1 and 1' R^{-1} 1, for the ancestral move.
    std::vector<double> precision_ones{};
    double ones_quad{0.0};
    // log det R.
    double log_det{0.0};

    // Proposal scales: the Crank-Nicolson step per [locus][allele], the
    // hyperparameters' random walks.
    std::vector<std::vector<float>> pcn_beta{};
    std::vector<std::vector<int>> pcn_accept{};
    std::vector<std::vector<int>> pcn_attempt{};
    // variance, length, nugget; held (prior only) then transported.
    float hyper_sd[2][3]{{0.5f, 0.5f, 0.5f}, {0.2f, 0.2f, 0.2f}};
    int hyper_accept[2][3]{};
    int hyper_attempt[2][3]{};
    // The ancestral move's random-walk scales, [held or moving][locus][allele].
    std::vector<std::vector<float>> anc_sd[2]{};
    std::vector<std::vector<int>> anc_accept[2]{};
    std::vector<std::vector<int>> anc_attempt[2]{};

    // NUTS block states (empty unless params.site_field_use_nuts):
    //   nuts_joint          joint (u_all, w_anc_all, z_var, z_len, z_nugget)
    //   nuts_anc_held[l]    tables-held w_anc[l] per locus (prior only)
    //   nuts_hyper_centered 3D dense-mass (z_var, z_len, z_nugget), g held
    block_nuts::BlockNutsState nuts_joint{};
    std::vector<block_nuts::BlockNutsState> nuts_anc_held{};
    block_nuts::BlockNutsState nuts_hyper_centered{};

    // Scratch buffers for NUTS updates (non-state, never serialized).
    block_nuts::BlockNutsScratch nuts_scratch{};
    std::vector<double> nuts_q{};
    std::vector<double> nuts_v_anc{};
    std::vector<double> nuts_log_p_anc{};
    std::vector<double> nuts_p_anc{};
    std::vector<double> nuts_grad_v_anc{};
    std::vector<double> nuts_grad_w_anc{};
    std::vector<std::vector<double>> nuts_log_tables{};
    std::vector<std::vector<double>> nuts_tables{};
    std::vector<std::vector<double>> nuts_grad_tables{};
    std::vector<std::vector<double>> nuts_grad_x{};
    std::vector<double> nuts_u_buf{};
    std::vector<double> nuts_g_buf{};
    std::vector<double> nuts_gx_buf{};
    std::vector<double> nuts_gu_buf{};
    std::vector<double> nuts_grad_fresh{};
    std::vector<double> nuts_h_vals{};
    std::vector<double> nuts_d_log_p{};
    std::vector<double> nuts_lower{};
    std::vector<double> nuts_exp_d{};
    std::vector<double> nuts_grad_lower{};
    std::vector<double> nuts_grad_r{};
    // Deterministic per-locus reduction buffers for parallel site-field NUTS.
    std::vector<int> nuts_locus_off{};
    std::vector<char> nuts_valid_l{};
    std::vector<double> nuts_log_post_l{};
    std::vector<double> nuts_dot_gx_g_l{};
    std::vector<double> nuts_grad_lower_l{};

    // R(length, nugget) factored into lower, precision, precision_ones,
    // ones_quad and log_det. False, leaving them as they were, if R is
    // not positive definite.
    bool build_kernel(double new_length, double new_nugget);
    // The prior scale s of an allele at ancestral frequency a.
    double scale(double anc) const;
    // log N(g | 0, s R) given q = g' R^{-1} g.
    double log_density(double q, double s) const;
    // Recompute precision_g and quad of one locus and allele from g.
    void refresh(int locus, int allele);
    // The hyperparameters' log prior: length is log-uniform.
    double hyper_log_prior() const;
};

#endif  // SITE_FIELD_H_
