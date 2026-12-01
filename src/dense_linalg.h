#pragma once

#ifndef DENSE_LINALG_H_
#define DENSE_LINALG_H_

#include <cmath>
#include <vector>

// Small dense linear algebra on row-major n x n matrices, for the site
// Gaussian-process field (site_field.cpp).
namespace dense
{
// Lower Cholesky of a symmetric matrix, in place. Returns false if it is
// not positive definite.
inline bool cholesky(std::vector<double> &a, int n)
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

// L w for a lower Cholesky factor L.
inline std::vector<double> chol_multiply(std::vector<double> const &lower,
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

// L^{-1} u for a lower Cholesky factor L.
inline std::vector<double> chol_solve_lower(std::vector<double> const &lower,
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

// log det(L) for a lower Cholesky factor L: half the log determinant of
// the matrix it factors.
inline double log_det_chol(std::vector<double> const &lower, int n)
{
    double ld = 0.0;
    for (int i = 0; i < n; ++i)
    {
        ld += std::log(lower[i * n + i]);
    }
    return ld;
}

// The inverse of L L' from its lower Cholesky factor L.
inline std::vector<double> chol_inverse(std::vector<double> const &lower, int n)
{
    // L^{-1}, column by column.
    std::vector<double> inv_lower(n * n, 0.0);
    std::vector<double> e(n, 0.0);
    for (int j = 0; j < n; ++j)
    {
        e.assign(n, 0.0);
        e[j] = 1.0;
        const auto col = chol_solve_lower(lower, e);
        for (int i = 0; i < n; ++i)
        {
            inv_lower[i * n + j] = col[i];
        }
    }
    // (L L')^{-1} = L^{-T} L^{-1}.
    std::vector<double> out(n * n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j <= i; ++j)
        {
            double sum = 0.0;
            for (int k = i; k < n; ++k)
            {
                sum += inv_lower[k * n + i] * inv_lower[k * n + j];
            }
            out[i * n + j] = sum;
            out[j * n + i] = sum;
        }
    }
    return out;
}

// Lower-triangular transpose multiply: y = L^T x.
inline void chol_transpose_multiply(std::vector<double> const &lower,
                                    const double *x, int n,
                                    double *y) noexcept
{
    for (int j = 0; j < n; ++j)
    {
        double sum = 0.0;
        for (int i = j; i < n; ++i)
        {
            sum += lower[static_cast<std::size_t>(i) * n + j] * x[i];
        }
        y[j] = sum;
    }
}

// Reverse-mode Cholesky VJP: given lower-triangular L (L L^T = R) and
// lower-triangular adjoint grad_lower (dF / dL_{ij} for i >= j), writes
// symmetric grad_r (dF / dR) such that tr(grad_r * dR) = tr(grad_lower^T * dL).
inline void chol_vjp(std::vector<double> const &lower,
                     std::vector<double> const &grad_lower, int n,
                     std::vector<double> &grad_r)
{
    const std::size_t nn = static_cast<std::size_t>(n) * n;
    // S = 0.5 * (Phi(L^T * grad_lower) + Phi(L^T * grad_lower)^T), where Phi
    // takes the lower triangle with the diagonal halved.
    std::vector<double> s(nn, 0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j <= i; ++j)
        {
            double acc = 0.0;
            for (int k = i; k < n; ++k)
            {
                acc += lower[static_cast<std::size_t>(k) * n + i] *
                       grad_lower[static_cast<std::size_t>(k) * n + j];
            }
            const double val = 0.5 * acc;
            s[static_cast<std::size_t>(i) * n + j] = val;
            s[static_cast<std::size_t>(j) * n + i] = val;
        }
    }
    // W = L^{-1} (lower triangular), column by column.
    std::vector<double> w(nn, 0.0);
    std::vector<double> e(n, 0.0);
    for (int j = 0; j < n; ++j)
    {
        e.assign(n, 0.0);
        e[j] = 1.0;
        const auto col = chol_solve_lower(lower, e);
        for (int i = j; i < n; ++i)
        {
            w[static_cast<std::size_t>(i) * n + j] = col[i];
        }
    }
    // T = S * W, then grad_r = W^T * T.
    std::vector<double> t(nn, 0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            double acc = 0.0;
            for (int k = j; k < n; ++k)
            {
                acc += s[static_cast<std::size_t>(i) * n + k] *
                       w[static_cast<std::size_t>(k) * n + j];
            }
            t[static_cast<std::size_t>(i) * n + j] = acc;
        }
    }
    grad_r.assign(nn, 0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j <= i; ++j)
        {
            double acc = 0.0;
            for (int k = i; k < n; ++k)
            {
                acc += w[static_cast<std::size_t>(k) * n + i] *
                       t[static_cast<std::size_t>(k) * n + j];
            }
            grad_r[static_cast<std::size_t>(i) * n + j] = acc;
            grad_r[static_cast<std::size_t>(j) * n + i] = acc;
        }
    }
}
}  // namespace dense

#endif  // DENSE_LINALG_H_
