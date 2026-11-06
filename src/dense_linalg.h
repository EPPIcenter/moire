#pragma once

#ifndef DENSE_LINALG_H_
#define DENSE_LINALG_H_

#include <cmath>
#include <vector>

// Small dense linear algebra on row-major n x n matrices, for the spatial
// surface (spatial_field.cpp) and the site field (site_field.cpp).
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
}  // namespace dense

#endif  // DENSE_LINALG_H_
