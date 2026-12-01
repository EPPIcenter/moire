#include "det_rng.h"
#include "thread_pool.h"

#include <Rcpp.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

// [[Rcpp::export]]
int hardware_concurrency_rcpp()
{
    const unsigned int n = std::thread::hardware_concurrency();
    return n > 0 ? static_cast<int>(n) : 1;
}

// [[Rcpp::export]]
Rcpp::List thread_pool_stress_probe(int num_threads = 8, int iterations = 20000)
{
    if (num_threads < 1)
    {
        Rcpp::stop("`num_threads` must be at least 1");
    }
    if (iterations < 1)
    {
        Rcpp::stop("`iterations` must be at least 1");
    }

    moire_parallel::ThreadPool pool(static_cast<std::size_t>(num_threads));
    const std::size_t sizes[5] = {0, 1, 2, 3, 64};
    std::vector<std::uint64_t> buf(64, 0);
    bool sums_ok = true;
    std::size_t total_dispatches = 0;

    for (int iter = 0; iter < iterations; ++iter)
    {
        for (const std::size_t n : sizes)
        {
            std::fill(buf.begin(), buf.begin() + n, 0ULL);
            const std::uint64_t tag = static_cast<std::uint64_t>(iter + 1);
            pool.parallel_for(n, [&](std::size_t i, std::size_t tid) {
                if (tid >= static_cast<std::size_t>(num_threads))
                {
                    throw std::runtime_error("invalid thread_id");
                }
                buf[i] = tag * (static_cast<std::uint64_t>(i) + 1ULL);
            });
            std::uint64_t got = 0;
            for (std::size_t i = 0; i < n; ++i)
            {
                got += buf[i];
            }
            const std::uint64_t expected =
                tag * (static_cast<std::uint64_t>(n) *
                       (static_cast<std::uint64_t>(n) + 1ULL) / 2ULL);
            if (got != expected)
            {
                sums_ok = false;
            }
            ++total_dispatches;
        }
    }

    // Verify exception propagation from a worker thread without aborting R,
    // and verify the pool remains usable afterwards.
    bool caught_worker_exception = false;
    std::string exception_message;
    try
    {
        pool.parallel_for(16, [](std::size_t i, std::size_t) {
            if (i == 11)
            {
                throw std::runtime_error("worker_exception_probe");
            }
        });
    }
    catch (std::runtime_error const &e)
    {
        caught_worker_exception = true;
        exception_message = e.what();
    }

    // Verify recovery after exception.
    std::vector<int> post(32, 0);
    pool.parallel_for(32, [&](std::size_t i, std::size_t) {
        post[i] = static_cast<int>(i + 1);
    });
    int post_sum = 0;
    for (const int v : post)
    {
        post_sum += v;
    }
    const bool post_exception_ok = (post_sum == 32 * 33 / 2);

    // Explicit shutdown leaves zero live worker threads.
    pool.shutdown();
    const bool shutdown_clean = !pool.workers_running();

    return Rcpp::List::create(
        Rcpp::Named("sums_ok") = sums_ok,
        Rcpp::Named("total_dispatches") = static_cast<double>(total_dispatches),
        Rcpp::Named("caught_worker_exception") = caught_worker_exception,
        Rcpp::Named("exception_message") = exception_message,
        Rcpp::Named("post_exception_ok") = post_exception_ok,
        Rcpp::Named("shutdown_clean") = shutdown_clean);
}

// [[Rcpp::export]]
Rcpp::List det_rng_probe(int n = 50000, int seed = 42)
{
    if (n < 1)
    {
        Rcpp::stop("`n` must be positive");
    }
    moire_parallel::DetRng rng(static_cast<std::uint64_t>(seed), 0ULL, 1u, 0u);

    Rcpp::NumericVector unif_d(n);
    Rcpp::NumericVector unif_f(n);
    Rcpp::NumericVector norm_v(n);
    Rcpp::NumericVector gamma_lt1(n);
    Rcpp::NumericVector gamma_gt1(n);
    Rcpp::NumericVector beta_v(n);
    Rcpp::NumericMatrix dir_m(n, 3);

    bool float_strictly_lt_one = true;
    const std::vector<double> dir_alpha = {1.0, 2.0, 3.0};
    std::vector<double> log_dv(3, 0.0);
    for (int i = 0; i < n; ++i)
    {
        unif_d[i] = rng.uniform01();
        const float uf = rng.sample_unif();
        if (!(uf >= 0.0f && uf < 1.0f))
        {
            float_strictly_lt_one = false;
        }
        unif_f[i] = static_cast<double>(uf);
        norm_v[i] = rng.normal01();
        gamma_lt1[i] = static_cast<double>(rng.sample_gamma(0.5f, 2.0f));
        gamma_gt1[i] = static_cast<double>(rng.sample_gamma(3.5f, 2.0f));
        beta_v[i] = static_cast<double>(
            rng.sample_beta(2.0f, 5.0f, 1e-30f, 1.0f - 1e-7f));
        rng.sample_log_dirichlet(dir_alpha, log_dv);
        dir_m(i, 0) = std::exp(log_dv[0]);
        dir_m(i, 1) = std::exp(log_dv[1]);
        dir_m(i, 2) = std::exp(log_dv[2]);
    }

    // mh_reject guards on -inf and NaN.
    const bool reject_neginf =
        rng.mh_reject(-std::numeric_limits<double>::infinity());
    const bool reject_nan =
        rng.mh_reject(std::numeric_limits<double>::quiet_NaN());
    const bool accept_posinf =
        !rng.mh_reject(std::numeric_limits<double>::infinity());

    // Degenerate all -inf log-weights must throw cleanly.
    bool caught_degenerate_log = false;
    try
    {
        std::vector<float> lw = {-std::numeric_limits<float>::infinity(),
                                 -std::numeric_limits<float>::infinity()};
        std::vector<float> probs;
        (void)rng.sample_categorical_log(lw, probs);
    }
    catch (std::runtime_error const &)
    {
        caught_degenerate_log = true;
    }

    // Stream independence check across unit_id.
    moire_parallel::DetRng r0(static_cast<std::uint64_t>(seed), 7ULL, 11u, 0u);
    moire_parallel::DetRng r1(static_cast<std::uint64_t>(seed), 7ULL, 11u, 1u);
    moire_parallel::DetRng r0_again(static_cast<std::uint64_t>(seed), 7ULL, 11u,
                                    0u);
    const std::uint64_t a0 = r0.next_u64();
    const std::uint64_t a1 = r1.next_u64();
    const std::uint64_t a0_b = r0_again.next_u64();
    const bool deterministic_same_key = (a0 == a0_b);
    const bool distinct_units = (a0 != a1);

    return Rcpp::List::create(
        Rcpp::Named("unif_d") = unif_d,
        Rcpp::Named("unif_f") = unif_f,
        Rcpp::Named("float_strictly_lt_one") = float_strictly_lt_one,
        Rcpp::Named("norm") = norm_v,
        Rcpp::Named("gamma_lt1") = gamma_lt1,
        Rcpp::Named("gamma_gt1") = gamma_gt1,
        Rcpp::Named("beta") = beta_v,
        Rcpp::Named("dirichlet") = dir_m,
        Rcpp::Named("reject_neginf") = reject_neginf,
        Rcpp::Named("reject_nan") = reject_nan,
        Rcpp::Named("accept_posinf") = accept_posinf,
        Rcpp::Named("caught_degenerate_log") = caught_degenerate_log,
        Rcpp::Named("deterministic_same_key") = deterministic_same_key,
        Rcpp::Named("distinct_units") = distinct_units);
}
