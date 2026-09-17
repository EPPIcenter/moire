#pragma once

#ifndef MCMC_UTILS_H_
#define MCMC_UTILS_H_

#include <Rcpp.h>
#include <algorithm>

// #include <boost/math/distributions.hpp>
#include <boost/math/special_functions/binomial.hpp>
#include <boost/random.hpp>
#include <boost/range/algorithm.hpp>

#if !defined(WIN32) && !defined(__WIN32) && !defined(__WIN32__)
#include <Rinterface.h>
#endif

#define OVERFLO 1e100
#define UNDERFLO 1e-100

namespace UtilFunctions
{
float fastlog2(float x);

float fastlog(float x);

int r_to_bool(SEXP x);

int r_to_int(SEXP x);

long int r_to_long_int(SEXP x);

float r_to_float(SEXP x);

std::string r_to_string(SEXP x);

std::vector<bool> r_to_vector_bool(SEXP x);

std::vector<int> r_to_vector_int(SEXP x);

std::vector<float> r_to_vector_float(SEXP x);

std::vector<std::string> r_to_vector_string(SEXP x);

template <class T>
std::vector<std::vector<T>> r_to_mat(
    Rcpp::Matrix<Rcpp::traits::r_sexptype_traits<T>::rtype> x)
{
    std::size_t nrow = x.nrow();
    std::size_t ncol = x.ncol();
    std::vector<std::vector<T>> x_mat(nrow);

    for (size_t i = 0; i < nrow; i++)
    {
        for (size_t j = 0; j < ncol; j++)
        {
            x_mat[i].push_back(x.at(i, j));
        }
    }

    return x_mat;
};

std::vector<std::vector<bool>> r_to_mat_bool(
    Rcpp::Matrix<Rcpp::traits::r_sexptype_traits<bool>::rtype> x);

std::vector<std::vector<int>> r_to_mat_int(
    Rcpp::Matrix<Rcpp::traits::r_sexptype_traits<int>::rtype> x);

std::vector<std::vector<float>> r_to_mat_float(
    Rcpp::Matrix<Rcpp::traits::r_sexptype_traits<float>::rtype> x);

template <class T>
std::vector<std::vector<std::vector<T>>> r_to_array(Rcpp::List x)
{
    std::size_t n_elements = x.size();
    std::vector<std::vector<std::vector<T>>> x_mat(n_elements);

    for (size_t i = 0; i < n_elements; i++)
    {
        Rcpp::List x_i(x[i]);
        std::size_t nrows = x_i.size();
        x_mat[i] = std::vector<std::vector<T>>(nrows);
        for (size_t j = 0; j < nrows; j++)
        {
            Rcpp::NumericVector x_i_j(x_i[j]);
            x_mat[i][j] = Rcpp::as<std::vector<T>>(x_i_j);
        }
    }

    return x_mat;
};

std::vector<std::vector<std::vector<bool>>> r_to_array_bool(Rcpp::List x);

std::vector<std::vector<std::vector<int>>> r_to_array_int(Rcpp::List x);

std::vector<std::vector<std::vector<float>>> r_to_array_float(Rcpp::List x);

template <class T>
void print(T x)
{
    Rcpp::Rcout << x << "\n";
#if !defined(WIN32) && !defined(__WIN32) && !defined(__WIN32__)
    R_FlushConsole();
#endif
};

template <class T>
void rewrite_line(T x)
{
    Rcpp::Rcout << "\r" << x;
#if !defined(WIN32) && !defined(__WIN32) && !defined(__WIN32__)
    R_FlushConsole();
#endif
}

template <class T>
void message(T x)
{   
    SEXP x_ = Rcpp::CharacterVector(x);
    Rcpp::message(x_);
};

template <class T, class... Args>
void print(T first, Args... args)
{
    Rcpp::Rcout << first << " ";
    print(args...);
}

template <class T>
void print_vector(std::vector<T> v)
{
    if (v.size() == 0)
    {
        Rcpp::Rcout << "[]\n";
    }
    else
    {
        Rcpp::Rcout << '[';
        for (size_t i = 0; i < v.size() - 1; i++)
        {
            Rcpp::Rcout << v[i] << ", ";
        }
        Rcpp::Rcout << v[v.size() - 1] << "]\n";
    }
}

template <class T>
inline float logit(const T x)
{
    if (x < .5)
    {
        return std::log(x) - std::log1p(-x);
    }
    else
    {
        return std::log(x / (1 - x));
    }
}

template <class T>
inline std::vector<float> logitVec(const std::vector<T> &x)
{
    std::vector<float> res;
    std::transform(x.begin(), x.end(), std::back_inserter(res),
                   UtilFunctions::logit<T>);
    return res;
}

template <class T>
inline std::pair<std::vector<float>, std::vector<float>> log_pq(
    const std::vector<T> &x)
{
    std::vector<float> logp;
    logp.reserve(x.size());
    std::vector<float> logq;
    logq.reserve(x.size());

    for (const auto el : x)
    {
        float ex = std::exp(el);
        if (el < 0)
        {
            logq.push_back(-std::log1p(ex));
            logp.push_back(logq.back() + el);
        }
        else
        {
            logp.push_back(-std::log1p(1 / ex));
            logq.push_back(logp.back() - el);
        }
    }

    return std::pair<std::vector<float>, std::vector<float>>(logp, logq);
}

template <class T>
inline std::pair<float, float> log_pq(const T x)
{
    float ex = std::exp(x);
    float logp;
    float logq;
    if (x < 0)
    {
        logq = -std::log1p(ex);
        logp = logq + x;
    }
    else
    {
        logp = -std::log1p(1 / ex);
        logq = logp - x;
    }

    return std::pair<float, float>(logp, logq);
}

/// logitVec into `out`.
template <class T>
inline void logitVec(const std::vector<T> &x, std::vector<float> &out)
{
    out.resize(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        out[i] = UtilFunctions::logit<T>(x[i]);
    }
}

/// Scratch for logitSum() so the hot path does not allocate.
struct LogitSumScratch
{
    std::vector<float> sorted{};
    std::vector<float> logp{};
    std::vector<float> logq{};
};

/// logitSum() computing into scratch; the same arithmetic as the allocating
/// form.
inline float logitSum(const std::vector<float> &x, LogitSumScratch &scratch)
{
    auto &x_sorted = scratch.sorted;
    x_sorted = x;
    std::sort(x_sorted.rbegin(), x_sorted.rend());
    auto &logp = scratch.logp;
    auto &logq = scratch.logq;
    logp.resize(x_sorted.size());
    logq.resize(x_sorted.size());
    for (std::size_t i = 0; i < x_sorted.size(); ++i)
    {
        const float el = x_sorted[i];
        float ex = std::exp(el);
        if (el < 0)
        {
            logq[i] = -std::log1p(ex);
            logp[i] = logq[i] + el;
        }
        else
        {
            logp[i] = -std::log1p(1 / ex);
            logq[i] = logp[i] - el;
        }
    }

    float out;
    float cumsum = 0;

    if (x_sorted[0] < 0)
    {
        float lp1 = logp[0];
        for (std::size_t i = 1; i < logp.size(); ++i)
        {
            cumsum += std::exp(logp[i] - lp1);
        }
        out = lp1 + std::log1p(cumsum);
    }
    else
    {
        float lq1 = logq[0];
        for (std::size_t i = 1; i < logp.size(); ++i)
        {
            cumsum += std::exp(logp[i]);
        }
        out = std::log1p(-std::exp(lq1) + cumsum);
    }

    return out;
}

inline float logitSum(const std::vector<float> &x)
{
    auto x_sorted = x;
    std::sort(x_sorted.rbegin(), x_sorted.rend());
    auto lpq = log_pq(x_sorted);

    float out;
    float cumsum = 0;

    if (x_sorted[0] < 0)
    {
        float lp1 = lpq.first[0];
        for (std::size_t i = 1; i < lpq.first.size(); ++i)
        {
            cumsum += std::exp(lpq.first[i] - lp1);
        }
        out = lp1 + std::log1p(cumsum);
    }
    else
    {
        float lq1 = lpq.second[0];
        for (std::size_t i = 1; i < lpq.first.size(); ++i)
        {
            cumsum += std::exp(lpq.first[i]);
        }
        out = std::log1p(-std::exp(lq1) + cumsum);
    }

    return out;
}

inline std::vector<float> logitScale(std::vector<float> &x, float scale)
{
    std::vector<float> out;
    out.reserve(x.size());
    std::vector<float> l2;
    l2.reserve(x.size());

    std::vector<float> u;
    u.reserve(x.size());
    std::vector<float> v;
    v.reserve(x.size());
    std::vector<float> ev;
    ev.reserve(x.size());
    std::vector<float> eumo;
    eumo.reserve(x.size());

    bool ok;
    for (std::size_t ii = 0; ii < x.size(); ++ii)
    {
        ok = (scale < std::log(2)) and
             (std::abs(scale) < std::abs(x[ii] + scale));
        u.push_back(-scale - (!ok) * x[ii]);
        v.push_back(-scale - ok * x[ii]);
        ev.push_back(std::exp(v.back()));
        eumo.push_back(std::expm1(u.back()));

        if (std::isinf(eumo.back()))
        {
            l2.push_back(std::max(u.back(), v.back()) +
                         std::log1p(std::exp(-std::abs(u.back() - v.back()))));
        }
        else
        {
            l2.push_back(std::log(eumo.back() + ev.back()));
        }

        if (v.back() > std::log(2 * std::abs(eumo.back())))
        {
            out.push_back(-(v.back() + std::log1p(eumo.back() / ev.back())));
        }
        else
        {
            out.push_back(-l2.back());
        }
    }

    return out;
}

/// logitScale() in place; the same arithmetic as the allocating form.
inline void logitScaleInPlace(std::vector<float> &x, float scale)
{
    for (std::size_t ii = 0; ii < x.size(); ++ii)
    {
        const bool ok = (scale < std::log(2)) and
                        (std::abs(scale) < std::abs(x[ii] + scale));
        const float u = -scale - (!ok) * x[ii];
        const float v = -scale - ok * x[ii];
        const float ev = std::exp(v);
        const float eumo = std::expm1(u);

        float l2;
        if (std::isinf(eumo))
        {
            l2 = std::max(u, v) + std::log1p(std::exp(-std::abs(u - v)));
        }
        else
        {
            l2 = std::log(eumo + ev);
        }

        if (v > std::log(2 * std::abs(eumo)))
        {
            x[ii] = -(v + std::log1p(eumo / ev));
        }
        else
        {
            x[ii] = -l2;
        }
    }
}

template <class T>
inline float expit(const T x)
{
    return 1 / (1 + std::exp(-x));
}

template <class T>
inline std::vector<T> expitVec(std::vector<T> x)
{
    std::vector<float> out;
    out.reserve(x.size());
    std::transform(x.begin(), x.end(), std::back_inserter(out),
                   UtilFunctions::expit<T>);
    return out;
}

/// expitVec into `out`.
template <class T>
inline void expitVec(const std::vector<T> &x, std::vector<float> &out)
{
    out.resize(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        out[i] = UtilFunctions::expit<T>(x[i]);
    }
}

template <typename Engine>
std::vector<int> randomSequence(int min, int max, Engine rng)
{
    assert(min < max);
    std::vector<int> indices(max - min);
    std::iota(std::begin(indices), std::end(indices), min);

    auto int_generator = [=](int max_val)
    {
        boost::random::uniform_int_distribution<> dist_{0, max_val - 1};
        return dist_(*rng);
    };

    boost::range::random_shuffle(indices, int_generator);
    return indices;
}

inline float logSumExp(const float a, const float b)
{
    float max_el = std::max(a, b);
    if (max_el == -std::numeric_limits<float>::infinity())
    {
        return -std::numeric_limits<float>::infinity();
    }
    float sum = std::exp(a - max_el) + std::exp(b - max_el);
    return max_el + std::log(sum);
}

/**
 * Numerically stable log(∑(exp(a)))
 * Does not assume the iterable is sorted.
 * @tparam Iter implements iterable
 * @param begin iterator pointer to beginning
 * @param end iterator pointer to end
 * @return
 */
template <typename Iter>
typename std::iterator_traits<Iter>::value_type logSumExp(const Iter &begin,
                                                          const Iter &end)
{
    using ValueType = typename std::iterator_traits<Iter>::value_type;

    if (begin == end)
    {
        return ValueType{};
    }

    auto max_el = *std::max_element(begin, end);

    if (max_el == -std::numeric_limits<ValueType>::infinity())
    {
        return -std::numeric_limits<ValueType>::infinity();
    }

    auto sum = std::accumulate(begin, end, ValueType{},
                               [max_el](ValueType a, ValueType b)
                               { return a + std::exp(b - max_el); });
    return max_el + std::log(sum);
}

template <typename It,
          typename T = std::decay_t<decltype(*begin(std::declval<It>()))>>
float logSumExp(const It &x)
{
    return logSumExp(x.begin(), x.end());
}

inline float logSumExp(const std::vector<float> &x)
{
    float max_el = *std::max_element(x.begin(), x.end());
    if (max_el == -std::numeric_limits<float>::infinity())
    {
        return -std::numeric_limits<float>::infinity();
    }

    float sum = 0;
#pragma omp simd reduction(+ : sum)
    for (size_t i = 0; i < x.size(); ++i)
    {
        sum += std::exp(x[i] - max_el);
    }
    return max_el + std::log(sum);
}

template <typename T>
constexpr const T &clamp(T &el, T &low, T &high)
{
    return el < low ? low : el > high ? high : el;
}

}  // namespace UtilFunctions

#endif  // MCMC_UTILS_H_
