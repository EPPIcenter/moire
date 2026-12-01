#ifndef MOIRE_PHASED_FOLDED_IS_H
#define MOIRE_PHASED_FOLDED_IS_H

#include "phased_subset_dp.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <exception>
#include <functional>
#include <limits>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

namespace moire {
namespace phased {

inline constexpr double kPi = 3.14159265358979323846;

// Hard numerical support bound for unconstrained log/logit coordinates.
// exp(300) ~= 1.94e130 stays far below DBL_MAX (~1.8e308) with zero overflow;
// outside [-kMaxUnconstrainedCoord, +kMaxUnconstrainedCoord] the target returns
// -INFINITY (strictly proper, never a clamped plateau).
inline constexpr double kMaxUnconstrainedCoord = 300.0;

// Numerically stable logistic transform returning sig(u), 1 - sig(u), log sig(u),
// and log(1 - sig(u)) without clamping u or losing precision in either tail.
inline void stable_sigmoid(
    double u,
    double& sig,
    double& one_m_sig,
    double& log_sig,
    double& log_1m_sig
) noexcept {
    if (u >= 0.0) {
        const double e = std::exp(-u);
        const double inv = 1.0 / (1.0 + e);
        sig = inv;
        one_m_sig = e * inv;
        const double l1p = std::log1p(e);
        log_sig = -l1p;
        log_1m_sig = -u - l1p;
    } else {
        const double e = std::exp(u);
        const double inv = 1.0 / (1.0 + e);
        sig = e * inv;
        one_m_sig = inv;
        const double l1p = std::log1p(e);
        log_sig = u - l1p;
        log_1m_sig = -l1p;
    }
}

// ===========================================================================
// 1. Deterministic Counter-Forked RNG (SplitMix64)
// ===========================================================================

struct DetRng {
    uint64_t state;
    bool has_spare = false;
    double spare = 0.0;

    explicit DetRng(uint64_t seed) noexcept : state(seed) {}

    static uint64_t mix(uint64_t x) noexcept {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    static DetRng fork(uint64_t base_seed, uint64_t stream_a, uint64_t stream_b = 0) noexcept {
        uint64_t h = mix(base_seed ^ 0x243f6a8885a308d3ULL);
        h = mix(h ^ (stream_a + 0x9e3779b97f4a7c15ULL));
        h = mix(h ^ (stream_b * 0xbf58476d1ce4e5b9ULL));
        return DetRng(h);
    }

    uint64_t next_u64() noexcept {
        state += 0x9e3779b97f4a7c15ULL;
        uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    // Strictly in (0, 1) so log(u) is always finite.
    double uniform01() noexcept {
        constexpr double kInvTwoPow53 = 1.0 / 9007199254740992.0;
        return (static_cast<double>(next_u64() >> 11) + 0.5) * kInvTwoPow53;
    }

    int randint(int n) noexcept {
        return static_cast<int>(next_u64() % static_cast<uint64_t>(n));
    }

    double normal01() noexcept {
        if (has_spare) {
            has_spare = false;
            return spare;
        }
        const double u1 = uniform01();
        const double u2 = uniform01();
        const double r = std::sqrt(-2.0 * std::log(u1));
        const double theta = 2.0 * kPi * u2;
        spare = r * std::sin(theta);
        has_spare = true;
        return r * std::cos(theta);
    }

    // Marsaglia-Tsang Gamma(shape, 1.0).
    double gamma1(double shape) noexcept {
        if (shape < 1.0) {
            const double g = gamma1(shape + 1.0);
            return g * std::pow(uniform01(), 1.0 / shape);
        }
        const double d = shape - 1.0 / 3.0;
        const double c = 1.0 / std::sqrt(9.0 * d);
        constexpr double kSqueezeCoeff = 0.0331;
        for (;;) {
            double x = 0.0, v = 0.0;
            do {
                x = normal01();
                v = 1.0 + c * x;
            } while (v <= 0.0);
            v = v * v * v;
            const double u = uniform01();
            if (u < 1.0 - kSqueezeCoeff * (x * x) * (x * x)) return d * v;
            if (std::log(u) < 0.5 * x * x + d * (1.0 - v + std::log(v))) return d * v;
        }
    }

    double chisq(double df) noexcept {
        return 2.0 * gamma1(0.5 * df);
    }
};

// ===========================================================================
// 2. Scoped Fork-Safe, Exception-Safe C++17 Worker Pool
// ===========================================================================

// Scoped worker pool that joins all threads on destruction, leaving zero
// background threads live across R fork() boundaries. Every live worker
// acknowledges every epoch (including when n_items < num_threads or when a
// task throws), and any exception from a worker or the main thread is captured
// and rethrown on the main thread after the epoch barrier completes.
class ScopedThreadPool {
public:
    static constexpr unsigned kDefaultFallbackThreads = 4u;
    static constexpr unsigned kMaxPoolThreads = 32u;

    explicit ScopedThreadPool(int num_threads) {
        const unsigned hc = std::thread::hardware_concurrency();
        const int max_hw = static_cast<int>(
            std::min(hc == 0u ? kDefaultFallbackThreads : hc, kMaxPoolThreads)
        );
        active_threads_ = std::clamp(num_threads, 1, max_hw);
        const int spawn = std::max(0, active_threads_ - 1);
        workers_.reserve(spawn);
        try {
            for (int w = 0; w < spawn; ++w) {
                workers_.emplace_back([this] { worker_loop(); });
            }
        } catch (...) {
            shutdown_workers();
            throw;
        }
    }

    ScopedThreadPool(const ScopedThreadPool&) = delete;
    ScopedThreadPool& operator=(const ScopedThreadPool&) = delete;

    ~ScopedThreadPool() {
        shutdown_workers();
    }

private:
    void shutdown_workers() noexcept {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
        }
        cv_start_.notify_all();
        for (auto& t : workers_) {
            if (t.joinable()) t.join();
        }
        workers_.clear();
    }

public:

    int num_threads() const noexcept { return active_threads_; }

    template <typename F>
    void parallel_for(int n_items, F&& fn) {
        if (n_items <= 0) return;
        if (n_items == 1 || active_threads_ <= 1 || in_worker_thread_) {
            for (int i = 0; i < n_items; ++i) fn(i);
            return;
        }

        std::exception_ptr rethrow_exc = nullptr;
        {
            std::lock_guard<std::mutex> dispatch_lock(dispatch_mu_);
            std::function<void(int)> task_fn = [&](int idx) { fn(idx); };

            {
                std::lock_guard<std::mutex> exc_lk(exc_mu_);
                first_exc_ = nullptr;
            }
            failed_.store(false, std::memory_order_relaxed);

            {
                std::lock_guard<std::mutex> lk(mu_);
                current_fn_ = &task_fn;
                total_items_.store(n_items, std::memory_order_relaxed);
                next_idx_.store(0, std::memory_order_relaxed);
                pending_workers_.store(static_cast<int>(workers_.size()), std::memory_order_relaxed);
                ++epoch_;
            }
            cv_start_.notify_all();

            // Main thread participates as one worker under an RAII nested-dispatch guard.
            {
                InWorkerGuard guard;
                try {
                    while (!failed_.load(std::memory_order_acquire)) {
                        const int i = next_idx_.fetch_add(1, std::memory_order_relaxed);
                        if (i >= n_items) break;
                        task_fn(i);
                    }
                } catch (...) {
                    record_exception(std::current_exception());
                }
            }

            // Wait unconditionally for every live worker to finish the epoch before
            // task_fn leaves scope or any exception is rethrown.
            {
                std::unique_lock<std::mutex> lk(mu_);
                cv_done_.wait(lk, [&] {
                    return pending_workers_.load(std::memory_order_acquire) == 0;
                });
                current_fn_ = nullptr;
            }

            {
                std::lock_guard<std::mutex> exc_lk(exc_mu_);
                rethrow_exc = first_exc_;
                first_exc_ = nullptr;
            }
        }

        if (rethrow_exc) {
            std::rethrow_exception(rethrow_exc);
        }
    }

private:
    // Trivial POD thread_local flag (no non-trivial destructor in DLL code).
    static inline thread_local bool in_worker_thread_ = false;

    struct InWorkerGuard {
        bool prev;
        InWorkerGuard() noexcept : prev(in_worker_thread_) { in_worker_thread_ = true; }
        ~InWorkerGuard() noexcept { in_worker_thread_ = prev; }
    };

    void record_exception(std::exception_ptr e) noexcept {
        failed_.store(true, std::memory_order_release);
        std::lock_guard<std::mutex> lk(exc_mu_);
        if (!first_exc_) first_exc_ = e;
    }

    void worker_loop() {
        InWorkerGuard guard;
        uint64_t seen_epoch = 0;
        while (true) {
            const std::function<void(int)>* fn_ptr = nullptr;
            int total = 0;
            {
                std::unique_lock<std::mutex> lk(mu_);
                cv_start_.wait(lk, [&] {
                    return stop_ || epoch_ != seen_epoch;
                });
                if (stop_ && epoch_ == seen_epoch) return;
                seen_epoch = epoch_;
                fn_ptr = current_fn_;
                total = total_items_.load(std::memory_order_relaxed);
            }

            try {
                if (fn_ptr != nullptr) {
                    while (!failed_.load(std::memory_order_acquire)) {
                        const int i = next_idx_.fetch_add(1, std::memory_order_relaxed);
                        if (i >= total) break;
                        (*fn_ptr)(i);
                    }
                }
            } catch (...) {
                record_exception(std::current_exception());
            }

            if (pending_workers_.fetch_sub(1, std::memory_order_acq_rel) == 1) {
                std::lock_guard<std::mutex> lk(mu_);
                cv_done_.notify_one();
            }
        }
    }

    int active_threads_ = 1;
    std::mutex dispatch_mu_;
    std::mutex mu_;
    std::condition_variable cv_start_;
    std::condition_variable cv_done_;
    std::vector<std::thread> workers_;
    uint64_t epoch_ = 0;
    bool stop_ = false;
    std::atomic<int> next_idx_{0};
    std::atomic<int> total_items_{0};
    std::atomic<int> pending_workers_{0};
    std::atomic<bool> failed_{false};
    std::mutex exc_mu_;
    std::exception_ptr first_exc_{nullptr};
    const std::function<void(int)>* current_fn_{nullptr};
};

template <typename F>
inline void run_parallel(ScopedThreadPool* pool, int n_items, F&& fn) {
    if (pool != nullptr && pool->num_threads() > 1 && n_items > 1) {
        pool->parallel_for(n_items, std::forward<F>(fn));
    } else {
        for (int i = 0; i < n_items; ++i) fn(i);
    }
}

// ===========================================================================
// 3. Small Dense Linear Algebra (dim <= kMaxPhasedParamDim)
// ===========================================================================

inline void jacobi_eigen_sym(
    const std::vector<double>& a_in,
    int dim,
    std::vector<double>& evals,
    std::vector<double>& vecs
) {
    evals.assign(dim, 0.0);
    vecs.assign(static_cast<size_t>(dim) * dim, 0.0);
    if (dim <= 0) return;
    std::vector<double> a = a_in;
    for (int i = 0; i < dim; ++i) {
        vecs[static_cast<size_t>(i) * dim + i] = 1.0;
        for (int j = i + 1; j < dim; ++j) {
            const double avg = 0.5 * (a[static_cast<size_t>(i) * dim + j] + a[static_cast<size_t>(j) * dim + i]);
            a[static_cast<size_t>(i) * dim + j] = avg;
            a[static_cast<size_t>(j) * dim + i] = avg;
        }
    }
    constexpr int kMaxJacobiSweeps = 60;
    constexpr double kOffDiagRelTol = 1e-13;
    constexpr double kPivotSkipEps = 1e-16;
    for (int sweep = 0; sweep < kMaxJacobiSweeps; ++sweep) {
        double off_max = 0.0;
        double diag_max = 1.0;
        for (int p = 0; p < dim; ++p) {
            diag_max = std::max(diag_max, std::abs(a[static_cast<size_t>(p) * dim + p]));
            for (int q = p + 1; q < dim; ++q) {
                off_max = std::max(off_max, std::abs(a[static_cast<size_t>(p) * dim + q]));
            }
        }
        if (off_max < kOffDiagRelTol * diag_max) break;
        for (int p = 0; p < dim - 1; ++p) {
            for (int q = p + 1; q < dim; ++q) {
                const double apq = a[static_cast<size_t>(p) * dim + q];
                if (std::abs(apq) < kPivotSkipEps) continue;
                const double app = a[static_cast<size_t>(p) * dim + p];
                const double aqq = a[static_cast<size_t>(q) * dim + q];
                const double tau = (aqq - app) / (2.0 * apq);
                const double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                    : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;
                a[static_cast<size_t>(p) * dim + p] = app - t * apq;
                a[static_cast<size_t>(q) * dim + q] = aqq + t * apq;
                a[static_cast<size_t>(p) * dim + q] = 0.0;
                a[static_cast<size_t>(q) * dim + p] = 0.0;
                for (int r = 0; r < dim; ++r) {
                    if (r == p || r == q) continue;
                    const double arp = a[static_cast<size_t>(r) * dim + p];
                    const double arq = a[static_cast<size_t>(r) * dim + q];
                    const double nrp = c * arp - s * arq;
                    const double nrq = s * arp + c * arq;
                    a[static_cast<size_t>(r) * dim + p] = nrp;
                    a[static_cast<size_t>(p) * dim + r] = nrp;
                    a[static_cast<size_t>(r) * dim + q] = nrq;
                    a[static_cast<size_t>(q) * dim + r] = nrq;
                }
                for (int r = 0; r < dim; ++r) {
                    const double vrp = vecs[static_cast<size_t>(r) * dim + p];
                    const double vrq = vecs[static_cast<size_t>(r) * dim + q];
                    vecs[static_cast<size_t>(r) * dim + p] = c * vrp - s * vrq;
                    vecs[static_cast<size_t>(r) * dim + q] = s * vrp + c * vrq;
                }
            }
        }
    }
    for (int i = 0; i < dim; ++i) evals[i] = a[static_cast<size_t>(i) * dim + i];
}

inline bool cholesky_spd(const std::vector<double>& a, int dim, std::vector<double>& l_mat, double& logdet_out) {
    l_mat.assign(static_cast<size_t>(dim) * dim, 0.0);
    if (dim <= 0) {
        logdet_out = 0.0;
        return true;
    }
    constexpr int kMaxJitterAttempts = 8;
    constexpr double kDiagPosTol = 1e-15;
    constexpr double kInitJitter = 1e-9;
    constexpr double kJitterFactor = 10.0;
    constexpr double kEigFloorFallback = 1e-6;

    double jitter = 0.0;
    for (int attempt = 0; attempt < kMaxJitterAttempts; ++attempt) {
        std::fill(l_mat.begin(), l_mat.end(), 0.0);
        bool ok = true;
        for (int i = 0; i < dim; ++i) {
            for (int j = 0; j <= i; ++j) {
                double s = a[static_cast<size_t>(i) * dim + j];
                if (i == j) s += jitter;
                for (int k = 0; k < j; ++k) {
                    s -= l_mat[static_cast<size_t>(i) * dim + k] * l_mat[static_cast<size_t>(j) * dim + k];
                }
                if (i == j) {
                    if (s <= kDiagPosTol) {
                        ok = false;
                        break;
                    }
                    l_mat[static_cast<size_t>(i) * dim + i] = std::sqrt(s);
                } else {
                    l_mat[static_cast<size_t>(i) * dim + j] = s / l_mat[static_cast<size_t>(j) * dim + j];
                }
            }
            if (!ok) break;
        }
        if (ok) {
            double ld = 0.0;
            for (int i = 0; i < dim; ++i) ld += 2.0 * std::log(l_mat[static_cast<size_t>(i) * dim + i]);
            logdet_out = ld;
            return (attempt == 0);
        }
        jitter = (jitter == 0.0) ? kInitJitter : jitter * kJitterFactor;
    }
    std::vector<double> ev, vecs;
    jacobi_eigen_sym(a, dim, ev, vecs);
    std::vector<double> a_fix(static_cast<size_t>(dim) * dim, 0.0);
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
            double s = 0.0;
            for (int k = 0; k < dim; ++k) {
                s += vecs[static_cast<size_t>(i) * dim + k]
                   * std::max(ev[k], kEigFloorFallback)
                   * vecs[static_cast<size_t>(j) * dim + k];
            }
            a_fix[static_cast<size_t>(i) * dim + j] = s;
        }
    }
    return cholesky_spd(a_fix, dim, l_mat, logdet_out);
}

inline void solve_lower_tri(const std::vector<double>& l_mat, int dim, const double* b, double* y) noexcept {
    for (int i = 0; i < dim; ++i) {
        double s = b[i];
        for (int j = 0; j < i; ++j) s -= l_mat[static_cast<size_t>(i) * dim + j] * y[j];
        y[i] = s / l_mat[static_cast<size_t>(i) * dim + i];
    }
}

// ===========================================================================
// 4. Isometric Helmert ILR, Weyl-Cone & Local-Stabilizer Reynolds Averaging
// ===========================================================================

// Forward v = Q_m * w in O(m) with zero matrix allocation.
inline void helmert_fwd(const double* w, int m, double* v) noexcept {
    if (m <= 1) {
        if (m == 1) v[0] = 0.0;
        return;
    }
    double suffix = 0.0;
    for (int i = m - 1; i >= 0; --i) {
        if (i > 0) {
            const double ci = 1.0 / std::sqrt(static_cast<double>(i) * static_cast<double>(i + 1));
            const double term = ci * w[i - 1];
            v[i] = suffix - static_cast<double>(i) * term;
            suffix += term;
        } else {
            v[0] = suffix;
        }
    }
}

// Adjoint / inverse w = Q_m^T * v in O(m).
inline void helmert_adj(const double* v, int m, double* w) noexcept {
    if (m <= 1) return;
    double prefix = v[0];
    for (int j = 0; j < m - 1; ++j) {
        const double cj = 1.0 / std::sqrt(static_cast<double>(j + 1) * static_cast<double>(j + 2));
        w[j] = cj * (prefix - static_cast<double>(j + 1) * v[j + 1]);
        prefix += v[j + 1];
    }
}

// Softmax from CLR v -> simplex p, returning sum_{k=0}^{m-1} log(p_k).
inline double softmax_from_clr(const double* v, int m, double* p) noexcept {
    if (m == 1) {
        p[0] = 1.0;
        return 0.0;
    }
    double mx = v[0];
    for (int k = 1; k < m; ++k) mx = std::max(mx, v[k]);
    double s = 0.0;
    for (int k = 0; k < m; ++k) {
        p[k] = std::exp(v[k] - mx);
        s += p[k];
    }
    const double inv_s = 1.0 / s;
    const double log_z = mx + std::log(s);
    double sum_log_p = 0.0;
    for (int k = 0; k < m; ++k) {
        p[k] *= inv_s;
        sum_log_p += (v[k] - log_z);
    }
    return sum_log_p;
}

inline void simplex_to_ilr(const double* p, int m, double* w) noexcept {
    if (m <= 1) return;
    constexpr double kSimplexLogFloor = 1e-300;
    double lp[kMaxPhasedCoiClassic];
    for (int k = 0; k < m; ++k) lp[k] = std::log(std::max(p[k], kSimplexLogFloor));
    helmert_adj(lp, m, w);
}

// Check membership of ILR vector w in the fundamental Weyl cone F_{S_m}: v[0] < v[1] < ... < v[m-1].
inline bool in_weyl_cone_single(const double* x, int m) noexcept {
    if (m <= 1) return true;
    double v[kMaxPhasedCoiClassic];
    helmert_fwd(x, m, v);
    for (int k = 1; k < m; ++k) {
        if (!(v[k - 1] < v[k])) return false;
    }
    return true;
}

// Measure-preserving canonicalization C_{S_m}: maps w into F_{S_m} in-place.
inline void canonicalize_single(double* x, int m) noexcept {
    if (m <= 1) return;
    double v[kMaxPhasedCoiClassic];
    helmert_fwd(x, m, v);
    std::sort(v, v + m);
    helmert_adj(v, m, x);
}

// Local stabilizer subgroup H_c <= S_m represented as contiguous clusters [lo, hi).
struct SingleSubgroupSpec {
    std::vector<std::pair<int, int>> clusters;
    double log_order = 0.0;

    // Measure-preserving folding C_{H_c}: R^{m-1} -> F_{H_c} supset F_{S_m}.
    void fold_ilr(double* x, int m) const noexcept {
        if (m <= 1) return;
        double v[kMaxPhasedCoiClassic];
        helmert_fwd(x, m, v);
        for (const auto& cl : clusters) {
            if (cl.second - cl.first >= 2) std::sort(v + cl.first, v + cl.second);
        }
        helmert_adj(v, m, x);
    }
};

// Exact O((m + d_eta)^2) H_c-Reynolds averaging of (mu, Sigma) in ILR + nuisance space.
inline void reynolds_average_single(
    const SingleSubgroupSpec& h_spec,
    int m,
    int dim,
    const std::vector<double>& mu_in,
    const std::vector<double>& sig_in,
    std::vector<double>& mu_out,
    std::vector<double>& sig_out
) {
    const int d_w = std::max(0, m - 1);
    const int d_eta = dim - d_w;
    const int mz = m + d_eta;

    std::vector<double> q_mat(static_cast<size_t>(mz) * dim, 0.0);
    if (m > 1) {
        for (int j = 0; j < m - 1; ++j) {
            const double cj = 1.0 / std::sqrt(static_cast<double>(j + 1) * static_cast<double>(j + 2));
            for (int i = 0; i <= j; ++i) {
                q_mat[static_cast<size_t>(i) * dim + j] = cj;
            }
            q_mat[static_cast<size_t>(j + 1) * dim + j] = -static_cast<double>(j + 1) * cj;
        }
    }
    for (int e = 0; e < d_eta; ++e) {
        q_mat[static_cast<size_t>(m + e) * dim + (d_w + e)] = 1.0;
    }

    // Lift mu_z = Q * mu_in, Sig_z = Q * Sig_in * Q^T + mu_z * mu_z^T (exact second moment).
    std::vector<double> mu_z(mz, 0.0);
    for (int i = 0; i < mz; ++i) {
        double s = 0.0;
        for (int k = 0; k < dim; ++k) s += q_mat[static_cast<size_t>(i) * dim + k] * mu_in[k];
        mu_z[i] = s;
    }
    std::vector<double> qs(static_cast<size_t>(mz) * dim, 0.0);
    for (int i = 0; i < mz; ++i) {
        for (int j = 0; j < dim; ++j) {
            double s = 0.0;
            for (int k = 0; k < dim; ++k) {
                s += q_mat[static_cast<size_t>(i) * dim + k] * sig_in[static_cast<size_t>(k) * dim + j];
            }
            qs[static_cast<size_t>(i) * dim + j] = s;
        }
    }
    std::vector<double> sig_z(static_cast<size_t>(mz) * mz, 0.0);
    for (int i = 0; i < mz; ++i) {
        for (int j = 0; j < mz; ++j) {
            double s = 0.0;
            for (int k = 0; k < dim; ++k) {
                s += qs[static_cast<size_t>(i) * dim + k] * q_mat[static_cast<size_t>(j) * dim + k];
            }
            sig_z[static_cast<size_t>(i) * mz + j] = s + mu_z[i] * mu_z[j];
        }
    }

    struct ZGroup {
        int cid;
        std::vector<int> idx;
    };
    std::vector<ZGroup> groups;
    int next_cid = 0;
    for (const auto& cl : h_spec.clusters) {
        ZGroup g{next_cid++, {}};
        for (int k = cl.first; k < cl.second; ++k) g.idx.push_back(k);
        groups.push_back(std::move(g));
    }
    for (int e = 0; e < d_eta; ++e) {
        groups.push_back(ZGroup{next_cid++, {m + e}});
    }

    std::vector<double> mu_z_bar(mz, 0.0);
    for (const auto& g : groups) {
        double mean = 0.0;
        for (int idx : g.idx) mean += mu_z[idx];
        mean /= static_cast<double>(g.idx.size());
        for (int idx : g.idx) mu_z_bar[idx] = mean;
    }

    std::vector<double> sig_z_bar(static_cast<size_t>(mz) * mz, 0.0);
    for (const auto& g1 : groups) {
        for (const auto& g2 : groups) {
            const int l1 = static_cast<int>(g1.idx.size());
            const int l2 = static_cast<int>(g2.idx.size());
            if (g1.cid != g2.cid) {
                double sum = 0.0;
                for (int a : g1.idx) {
                    for (int b : g2.idx) sum += sig_z[static_cast<size_t>(a) * mz + b];
                }
                const double avg = sum / static_cast<double>(l1 * l2);
                for (int a : g1.idx) {
                    for (int b : g2.idx) sig_z_bar[static_cast<size_t>(a) * mz + b] = avg;
                }
            } else {
                const int len = l1;
                double diag_sum = 0.0;
                double off_sum = 0.0;
                for (int r = 0; r < len; ++r) {
                    diag_sum += sig_z[static_cast<size_t>(g1.idx[r]) * mz + g2.idx[r]];
                    for (int s = 0; s < len; ++s) {
                        if (r != s) off_sum += sig_z[static_cast<size_t>(g1.idx[r]) * mz + g2.idx[s]];
                    }
                }
                const double diag_avg = diag_sum / static_cast<double>(len);
                const double off_avg = (len >= 2) ? (off_sum / static_cast<double>(len * (len - 1))) : 0.0;
                for (int r = 0; r < len; ++r) {
                    for (int s = 0; s < len; ++s) {
                        sig_z_bar[static_cast<size_t>(g1.idx[r]) * mz + g2.idx[s]] = (r == s) ? diag_avg : off_avg;
                    }
                }
            }
        }
    }

    for (int i = 0; i < mz; ++i) {
        for (int j = 0; j < mz; ++j) {
            sig_z_bar[static_cast<size_t>(i) * mz + j] -= mu_z_bar[i] * mu_z_bar[j];
        }
    }

    mu_out.assign(dim, 0.0);
    for (int i = 0; i < dim; ++i) {
        double s = 0.0;
        for (int k = 0; k < mz; ++k) s += q_mat[static_cast<size_t>(k) * dim + i] * mu_z_bar[k];
        mu_out[i] = s;
    }
    std::vector<double> qts(static_cast<size_t>(dim) * mz, 0.0);
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < mz; ++j) {
            double s = 0.0;
            for (int k = 0; k < mz; ++k) {
                s += q_mat[static_cast<size_t>(k) * dim + i] * sig_z_bar[static_cast<size_t>(k) * mz + j];
            }
            qts[static_cast<size_t>(i) * mz + j] = s;
        }
    }
    sig_out.assign(static_cast<size_t>(dim) * dim, 0.0);
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
            double s = 0.0;
            for (int k = 0; k < mz; ++k) {
                s += qts[static_cast<size_t>(i) * mz + k] * q_mat[static_cast<size_t>(k) * dim + j];
            }
            sig_out[static_cast<size_t>(i) * dim + j] = s;
        }
    }
    for (int i = 0; i < dim; ++i) {
        for (int j = i + 1; j < dim; ++j) {
            const double avg = 0.5 * (sig_out[static_cast<size_t>(i) * dim + j] + sig_out[static_cast<size_t>(j) * dim + i]);
            sig_out[static_cast<size_t>(i) * dim + j] = avg;
            sig_out[static_cast<size_t>(j) * dim + i] = avg;
        }
    }
}

// ===========================================================================
// 5. Dense BFGS Optimizer & Vehtari (2024) PSIS Summary
// ===========================================================================

inline constexpr int kBfgsDefaultMaxIter = 120;
inline constexpr double kBfgsDefaultGradTol = 1e-7;

template <typename EvalFn>
inline std::pair<double, std::vector<double>> run_dense_bfgs(
    int dim,
    std::vector<double> x,
    EvalFn&& eval_fn,
    int max_iter = kBfgsDefaultMaxIter,
    double gtol = kBfgsDefaultGradTol
) {
    if (dim <= 0) {
        return {eval_fn(nullptr, nullptr), {}};
    }
    std::vector<double> g(dim), g_next(dim), x_next(dim), dir(dim), s_vec(dim), y_vec(dim), hy(dim);
    std::vector<double> h_inv(static_cast<size_t>(dim) * dim, 0.0);
    for (int i = 0; i < dim; ++i) h_inv[static_cast<size_t>(i) * dim + i] = 1.0;

    double f = eval_fn(x.data(), g.data());
    if (!std::isfinite(f)) return {std::numeric_limits<double>::infinity(), x};

    // Per-step trust radius and line-search box guard used solely during BFGS
    // optimization (never applied to the importance-sampling target density).
    constexpr double kBfgsMaxStepCoord = 4.0;
    constexpr double kBfgsSearchBoxBound = 35.0;
    constexpr double kBfgsArmijoC1 = 1e-4;
    constexpr int kBfgsMaxLineSearch = 20;
    constexpr double kBfgsCurvatureEps = 1e-13;
    constexpr double kBfgsFuncChangeTol = 1e-11;
    constexpr double kBfgsNearConvGradTol = 1e-6;

    for (int iter = 0; iter < max_iter; ++iter) {
        double gnorm = 0.0;
        for (int i = 0; i < dim; ++i) gnorm = std::max(gnorm, std::abs(g[i]));
        if (gnorm < gtol) break;

        double dir_dot_g = 0.0;
        for (int i = 0; i < dim; ++i) {
            double di = 0.0;
            for (int j = 0; j < dim; ++j) di -= h_inv[static_cast<size_t>(i) * dim + j] * g[j];
            dir[i] = di;
            dir_dot_g += di * g[i];
        }
        if (!(dir_dot_g < 0.0)) {
            std::fill(h_inv.begin(), h_inv.end(), 0.0);
            dir_dot_g = 0.0;
            for (int i = 0; i < dim; ++i) {
                h_inv[static_cast<size_t>(i) * dim + i] = 1.0;
                dir[i] = -g[i];
                dir_dot_g -= g[i] * g[i];
            }
        }

        double max_step = 0.0;
        for (int i = 0; i < dim; ++i) max_step = std::max(max_step, std::abs(dir[i]));
        double step = (max_step > kBfgsMaxStepCoord) ? (kBfgsMaxStepCoord / max_step) : 1.0;

        double f_next = f;
        bool accepted = false;
        for (int ls = 0; ls < kBfgsMaxLineSearch; ++ls) {
            bool oob = false;
            for (int i = 0; i < dim; ++i) {
                x_next[i] = x[i] + step * dir[i];
                if (std::abs(x_next[i]) > kBfgsSearchBoxBound) oob = true;
            }
            if (!oob) {
                f_next = eval_fn(x_next.data(), g_next.data());
                if (std::isfinite(f_next) && f_next <= f + kBfgsArmijoC1 * step * dir_dot_g) {
                    accepted = true;
                    break;
                }
            }
            step *= 0.5;
        }
        if (!accepted) break;

        double sy = 0.0;
        for (int i = 0; i < dim; ++i) {
            s_vec[i] = x_next[i] - x[i];
            y_vec[i] = g_next[i] - g[i];
            sy += s_vec[i] * y_vec[i];
        }
        const double df = std::abs(f - f_next);
        x = x_next;
        g = g_next;
        f = f_next;

        if (sy > kBfgsCurvatureEps) {
            double yhy = 0.0;
            for (int i = 0; i < dim; ++i) {
                double h = 0.0;
                for (int j = 0; j < dim; ++j) h += h_inv[static_cast<size_t>(i) * dim + j] * y_vec[j];
                hy[i] = h;
                yhy += y_vec[i] * h;
            }
            const double inv_sy = 1.0 / sy;
            const double scale_ss = (sy + yhy) * inv_sy * inv_sy;
            for (int i = 0; i < dim; ++i) {
                for (int j = 0; j < dim; ++j) {
                    h_inv[static_cast<size_t>(i) * dim + j] +=
                        scale_ss * s_vec[i] * s_vec[j]
                        - inv_sy * (hy[i] * s_vec[j] + s_vec[i] * hy[j]);
                }
            }
        }
        if (df < kBfgsFuncChangeTol && gnorm < kBfgsNearConvGradTol) break;
    }
    return {f, x};
}

struct PsisSummary {
    double k_hat = 0.0;
    double log_z_raw = kNegInf;
    double log_z_psis = kNegInf;
    double ess = 0.0;
};

// Vehtari et al. (2024) Zhang-Stephens GPD PSIS k_hat and smoothed log-evidence.
inline PsisSummary compute_psis_summary(const std::vector<double>& lw_pos, int s_total) {
    PsisSummary out{};
    const int s_pos = static_cast<int>(lw_pos.size());
    if (s_pos == 0 || s_total <= 0) {
        out.k_hat = std::numeric_limits<double>::infinity();
        return out;
    }

    std::vector<double> lw = lw_pos;
    std::sort(lw.begin(), lw.end());
    const double lw_max = lw.back();

    double sum_w = 0.0, sum_w2 = 0.0;
    for (double v : lw) {
        const double w = std::exp(v - lw_max);
        sum_w += w;
        sum_w2 += w * w;
    }
    out.log_z_raw = lw_max + std::log(sum_w) - std::log(static_cast<double>(s_total));
    out.ess = (sum_w2 > 0.0) ? ((sum_w * sum_w) / sum_w2) : 0.0;

    // Vehtari et al. (2024) tail size rule: M = min(S/5, floor(3 * sqrt(S))), requiring M >= 10.
    constexpr int kMinTailSize = 10;
    constexpr double kTailSqrtMult = 3.0;
    constexpr double kFlatTailTol = 1e-12;
    constexpr double kPosXstarTol = 1e-15;
    constexpr int kBaseProfileGrid = 30;
    constexpr double kPriorWeightN = 10.0;
    constexpr double kPriorCenterK = 0.5;
    constexpr double kZeroShapeTol = 1e-8;

    const int tail_m = std::min(
        s_pos / 5,
        static_cast<int>(std::floor(kTailSqrtMult * std::sqrt(static_cast<double>(s_pos))))
    );
    if (tail_m < kMinTailSize || s_pos <= tail_m) {
        out.k_hat = std::numeric_limits<double>::infinity();
        out.log_z_psis = out.log_z_raw;
        return out;
    }

    const double cutoff = lw[s_pos - tail_m - 1];
    std::vector<double> y(tail_m);
    for (int i = 0; i < tail_m; ++i) {
        y[i] = std::expm1(lw[s_pos - tail_m + i] - cutoff);
    }
    const double y_max = y.back();
    if (!(y_max > kFlatTailTol)) {
        out.k_hat = 0.0;
        out.log_z_psis = out.log_z_raw;
        return out;
    }

    const int q_idx = std::max(0, static_cast<int>(std::floor(tail_m / 4.0 + 0.5)) - 1);
    double xstar = y[q_idx];
    if (!(xstar > kPosXstarTol)) {
        for (double yi : y) {
            if (yi > kPosXstarTol) { xstar = yi; break; }
        }
        if (!(xstar > kPosXstarTol)) xstar = y_max * 1e-3;
    }

    const int n_grid = kBaseProfileGrid + static_cast<int>(std::floor(std::sqrt(static_cast<double>(tail_m))));
    std::vector<double> b_grid(n_grid), log_l(n_grid);
    const double b_upper = (1.0 - kFlatTailTol) / y_max;
    double y_mean = 0.0;
    for (double yi : y) y_mean += yi;
    y_mean /= static_cast<double>(tail_m);

    for (int j = 1; j <= n_grid; ++j) {
        double bj = (1.0 / y_max)
                  + (1.0 - std::sqrt(static_cast<double>(n_grid) / (static_cast<double>(j) - 0.5)))
                    / (3.0 * xstar);
        if (bj > b_upper) bj = b_upper;
        b_grid[j - 1] = bj;
        if (std::abs(bj) < kFlatTailTol) {
            log_l[j - 1] = -static_cast<double>(tail_m) * (std::log(std::max(y_mean, 1e-300)) + 1.0);
        } else {
            double k_j = 0.0;
            for (double yi : y) k_j += std::log1p(-bj * yi);
            k_j /= static_cast<double>(tail_m);
            const double sig_j = -k_j / bj;
            if (sig_j <= 0.0 || !std::isfinite(sig_j)) {
                log_l[j - 1] = kNegInf;
            } else {
                log_l[j - 1] = static_cast<double>(tail_m) * (-std::log(sig_j) - k_j - 1.0);
            }
        }
    }

    const double lm = *std::max_element(log_l.begin(), log_l.end());
    double wsum = 0.0, b_hat = 0.0;
    for (int j = 0; j < n_grid; ++j) {
        if (log_l[j] == kNegInf) continue;
        const double w = std::exp(log_l[j] - lm);
        wsum += w;
        b_hat += w * b_grid[j];
    }
    b_hat = (wsum > 0.0) ? (b_hat / wsum) : 0.0;
    if (b_hat > b_upper) b_hat = b_upper;

    double k_raw = 0.0;
    double sigma_hat = y_mean;
    if (std::abs(b_hat) >= kFlatTailTol) {
        for (double yi : y) k_raw += std::log1p(-b_hat * yi);
        k_raw /= static_cast<double>(tail_m);
        sigma_hat = -k_raw / b_hat;
    }
    // Weakly informative shrinkage toward 0.5 with prior weight 10 (Vehtari et al. 2024).
    out.k_hat = (static_cast<double>(tail_m) * k_raw + kPriorWeightN * kPriorCenterK)
              / (static_cast<double>(tail_m) + kPriorWeightN);

    const double k_smooth = out.k_hat;
    double sum_smooth = 0.0;
    for (int i = 0; i < s_pos - tail_m; ++i) {
        sum_smooth += std::exp(lw[i] - lw_max);
    }
    for (int i = 1; i <= tail_m; ++i) {
        const double p_q = (static_cast<double>(i) - 0.5) / static_cast<double>(tail_m);
        double y_q = 0.0;
        if (std::abs(k_smooth) < kZeroShapeTol) {
            y_q = -sigma_hat * std::log1p(-p_q);
        } else {
            y_q = (sigma_hat / k_smooth) * (std::pow(1.0 - p_q, -k_smooth) - 1.0);
        }
        const double lw_s = std::min(lw_max, cutoff + std::log1p(std::max(0.0, y_q)));
        sum_smooth += std::exp(lw_s - lw_max);
    }
    out.log_z_psis = lw_max + std::log(sum_smooth) - std::log(static_cast<double>(s_total));
    return out;
}

// ===========================================================================
// 6. Single-Sample Folded Student-t Importance Sampling Engine
// ===========================================================================

enum class ProportionPriorKind : int {
    LogisticNormal = 0,
    Dirichlet = 1,
};

struct SingleSampleObsView {
    const int32_t* counts = nullptr;           // (num_loci, max_alleles)
    const int32_t* totals = nullptr;           // (num_loci,)
    const int32_t* locus_lengths = nullptr;    // (num_loci,)
    const uint8_t* obs_active = nullptr;       // (num_loci,) or nullptr
    int num_loci = 0;
    int max_alleles = 0;
    const double* read_disp = nullptr;         // (num_loci,) when fixed; ignored if read_disp_free
    const double* allele_freqs = nullptr;      // (num_loci, max_alleles) or nullptr
    double eps_stab = 1e-12;
    const double* panel_alleles = nullptr;     // (num_loci,) or nullptr
    const double* locus_efficiency = nullptr;  // (num_loci,) or nullptr
    bool dropout_enabled = false;
    bool unobs_surv_allowed = true;
    double dropout_prune_lam = kDropoutPruneLambda;
    bool relatedness_enabled = false;
};

struct SingleSamplePriorSpec {
    ProportionPriorKind p_prior_kind = ProportionPriorKind::LogisticNormal;
    double p_prior_param = 1.25;               // sigma_w for LogisticNormal, alpha for Dirichlet
    double eps_fixed = -1.0;                   // >= 0 => fixed; < 0 => free bounded logit-normal
    // Logit-normal prior centered around eps ~= 0.0067 when eps_max = 0.05 (logit(0.133) = -1.872).
    double eps_logit_mean = -1.8718021769015913;
    double eps_logit_sd = 0.8118050189166082;
    double eps_max = 0.05;
    bool read_disp_free = true;                // true => global scalar log_read_disp ~ StudentT(df, loc, scale)
    double log_disp_loc = 4.6;                 // exp(4.6) ~= 100 read overdispersion concentration
    double log_disp_scale = 1.5;
    double log_disp_df = 4.0;
    double template_scale_fixed = -1.0;        // > 0 => fixed scale; <= 0 => free log scale ~ N(loc, scale^2)
    double log_template_loc = 4.5;             // exp(4.5) ~= 90 expected input templates
    double log_template_scale = 2.0;
    double urn_r_fixed = -1.0;                 // >= 0 => fixed urn r; < 0 => free Beta(a, b)
    double urn_r_prior_alpha = 1.0;
    double urn_r_prior_beta = 3.0;
};

struct SingleSampleFoldedConfig {
    int is_samples = 2048;
    int is_max_samples = 4096;
    double student_t_df = 4.0;                 // Student-t proposal df (<= log_disp_df so tails cover prior)
    double cov_inflate = 1.15;                 // Proposal covariance inflation factor for tail coverage
    double psis_k_threshold = 0.70;            // Vehtari et al. (2024) PSIS diagnostic threshold
    double mahal_thresh = 3.5;                 // Adjacent-swap Mahalanobis distance for tie clustering
    int num_samples = 500;
    uint64_t seed = 20261130ULL;
    const double* p_init = nullptr;
};

struct SingleSampleLayout {
    int coi = 1;
    int d_w = 0;
    int off_eps = -1;
    int off_disp = -1;
    int off_tscale = -1;
    int off_r = -1;
    int dim = 0;
    bool dropout_enabled = false;
    bool relatedness_enabled = false;
    double log_coi_fact = 0.0;
    double log_dir_c = 0.0;
    double log_beta_r = 0.0;
    double log_t_disp_c = 0.0;

    void init(int coi_in, const SingleSampleObsView& obs, const SingleSamplePriorSpec& prior) {
        coi = coi_in;
        d_w = std::max(0, coi - 1);
        dropout_enabled = obs.dropout_enabled;
        relatedness_enabled = obs.relatedness_enabled;
        int cur = d_w;
        off_eps = (prior.eps_fixed < 0.0) ? cur++ : -1;
        off_disp = prior.read_disp_free ? cur++ : -1;
        off_tscale = (dropout_enabled && prior.template_scale_fixed <= 0.0) ? cur++ : -1;
        off_r = (relatedness_enabled && coi >= 2 && prior.urn_r_fixed < 0.0) ? cur++ : -1;
        dim = cur;
        log_coi_fact = (coi >= 2) ? math_fast::fast_lgamma_pos(static_cast<double>(coi) + 1.0) : 0.0;
        if (prior.p_prior_kind == ProportionPriorKind::Dirichlet && coi > 1) {
            const double a = prior.p_prior_param;
            log_dir_c = math_fast::fast_lgamma_pos(coi * a)
                      - coi * math_fast::fast_lgamma_pos(a)
                      + 0.5 * std::log(static_cast<double>(coi));
        }
        if (off_r >= 0) {
            log_beta_r = math_fast::fast_lgamma_pos(prior.urn_r_prior_alpha)
                       + math_fast::fast_lgamma_pos(prior.urn_r_prior_beta)
                       - math_fast::fast_lgamma_pos(prior.urn_r_prior_alpha + prior.urn_r_prior_beta);
        }
        if (off_disp >= 0) {
            const double df = prior.log_disp_df;
            log_t_disp_c = math_fast::fast_lgamma_pos(0.5 * (df + 1.0))
                         - math_fast::fast_lgamma_pos(0.5 * df)
                         - 0.5 * std::log(df * kPi)
                         - std::log(prior.log_disp_scale);
        }
    }
};

struct SingleSampleFoldedResult {
    double log_z = 0.0;
    double log_z_se = 0.0;
    double log_z_raw = 0.0;
    double log_z_psis = 0.0;
    double psis_k_hat = 0.0;
    double ess = 0.0;
    double hit_rate = 1.0;
    int n_modes_found = 0;
    int stabilizer_order = 1;
    int total_is_draws = 0;
    int dim = 0;
    std::vector<double> map_p;
    double map_eps = 0.0;
    double map_log_read_disp = std::numeric_limits<double>::quiet_NaN();
    double map_template_scale = std::numeric_limits<double>::quiet_NaN();
    double map_urn_r = std::numeric_limits<double>::quiet_NaN();
    // Decoded posterior draws (num_samples):
    std::vector<double> draws_p;              // (num_samples * coi)
    std::vector<double> draws_eps;            // (num_samples)
    std::vector<double> draws_read_disp;      // (num_samples)
    std::vector<double> draws_template_scale; // (num_samples)
    std::vector<double> draws_urn_r;          // (num_samples)
};

inline void decode_single_sample_params(
    const SingleSampleLayout& lay,
    const SingleSamplePriorSpec& prior,
    const double* x,
    double* p_out,
    double& eps_out,
    double& log_disp_out,
    double& tscale_out,
    double& urn_r_out
) noexcept {
    if (lay.coi == 1) {
        p_out[0] = 1.0;
    } else {
        double v_local[kMaxPhasedCoiClassic];
        helmert_fwd(x, lay.coi, v_local);
        softmax_from_clr(v_local, lay.coi, p_out);
    }

    eps_out = prior.eps_fixed;
    if (lay.off_eps >= 0) {
        double sig_e = 0.0, oms_e = 0.0, ls_e = 0.0, l1ms_e = 0.0;
        stable_sigmoid(x[lay.off_eps], sig_e, oms_e, ls_e, l1ms_e);
        eps_out = prior.eps_max * sig_e;
    }

    log_disp_out = std::numeric_limits<double>::quiet_NaN();
    if (lay.off_disp >= 0) {
        log_disp_out = x[lay.off_disp];
    }

    tscale_out = lay.dropout_enabled
        ? ((prior.template_scale_fixed > 0.0) ? prior.template_scale_fixed : std::exp(x[lay.off_tscale]))
        : std::numeric_limits<double>::quiet_NaN();

    if (!lay.relatedness_enabled) {
        urn_r_out = std::numeric_limits<double>::quiet_NaN();
    } else if (lay.coi < 2) {
        urn_r_out = 0.0;
    } else if (lay.off_r >= 0) {
        double s = 0.0, oms = 0.0, ls = 0.0, l1ms = 0.0;
        stable_sigmoid(x[lay.off_r], s, oms, ls, l1ms);
        urn_r_out = s;
    } else {
        urn_r_out = prior.urn_r_fixed;
    }
}

// Evaluates the exact unclamped proper log-prior and log-likelihood on R^dim
// (and optional analytic gradient of U(x) = -(log_prior + log_lik)).
// Never clamps x before evaluating prior or likelihood; returns log_lik = -Inf
// strictly outside [-kMaxUnconstrainedCoord, +kMaxUnconstrainedCoord] so the
// target density is strictly integrable.
inline void eval_single_sample_log_prior_and_lik(
    const SingleSampleObsView& obs,
    const SingleSampleLayout& lay,
    const SingleSamplePriorSpec& prior,
    const double* x,
    DpScratch& sc,
    double& log_prior_out,
    double& log_lik_out,
    double* grad_u_out,
    double* p_buf = nullptr,
    double* eps_out = nullptr,
    double* log_disp_out = nullptr,
    double* tscale_out = nullptr,
    double* urn_r_out = nullptr
) {
    const int coi = lay.coi;
    const int dim = lay.dim;
    const bool want_grad = (grad_u_out != nullptr && dim > 0);
    if (want_grad) std::memset(grad_u_out, 0, sizeof(double) * dim);

    // Reject non-finite coordinates or coordinates outside finite numerical support.
    if (dim > 0) {
        for (int j = 0; j < dim; ++j) {
            if (!std::isfinite(x[j]) || std::abs(x[j]) > kMaxUnconstrainedCoord) {
                log_prior_out = kNegInf;
                log_lik_out = kNegInf;
                return;
            }
        }
    }

    double p_local[kMaxPhasedCoiClassic];
    double v_local[kMaxPhasedCoiClassic];
    double* p = (p_buf != nullptr) ? p_buf : p_local;
    double log_pi = 0.0;

    if (coi == 1) {
        p[0] = 1.0;
    } else {
        helmert_fwd(x, coi, v_local);
        const double sum_log_p = softmax_from_clr(v_local, coi, p);
        if (prior.p_prior_kind == ProportionPriorKind::LogisticNormal) {
            const double sig = prior.p_prior_param;
            const double inv_s2 = 1.0 / (sig * sig);
            double norm2 = 0.0;
            for (int j = 0; j < coi - 1; ++j) {
                norm2 += x[j] * x[j];
                if (want_grad) grad_u_out[j] = x[j] * inv_s2;
            }
            log_pi += -static_cast<double>(coi - 1) * (kHalfLog2Pi + std::log(sig)) - 0.5 * norm2 * inv_s2;
        } else {
            const double alpha = prior.p_prior_param;
            log_pi += lay.log_dir_c + alpha * sum_log_p;
            if (want_grad) {
                double tmp_w[kMaxPhasedCoiClassic];
                helmert_adj(p, coi, tmp_w);
                const double scale = alpha * static_cast<double>(coi);
                for (int j = 0; j < coi - 1; ++j) grad_u_out[j] = scale * tmp_w[j];
            }
        }
    }

    // Contamination rate eps = eps_max * sigmoid(u_eps), unclamped Normal prior on u_eps.
    double eps = prior.eps_fixed;
    double sig_e = 0.0;
    double one_m_sig_e = 1.0;
    if (lay.off_eps >= 0) {
        const double u = x[lay.off_eps];
        double ls_e = 0.0, l1ms_e = 0.0;
        stable_sigmoid(u, sig_e, one_m_sig_e, ls_e, l1ms_e);
        eps = prior.eps_max * sig_e;
        const double z = (u - prior.eps_logit_mean) / prior.eps_logit_sd;
        log_pi += -kHalfLog2Pi - std::log(prior.eps_logit_sd) - 0.5 * z * z;
        if (want_grad) {
            grad_u_out[lay.off_eps] = (u - prior.eps_logit_mean) / (prior.eps_logit_sd * prior.eps_logit_sd);
        }
    }
    if (eps_out != nullptr) *eps_out = eps;

    // Read overdispersion (fixed per-locus vector or unclamped scalar Student-t on log scale).
    const double* disp_ptr = obs.read_disp;
    double log_disp = std::numeric_limits<double>::quiet_NaN();
    double disp_scalar = 0.0;
    if (lay.off_disp >= 0) {
        log_disp = x[lay.off_disp];
        disp_scalar = std::exp(log_disp);
        if (!std::isfinite(disp_scalar) || disp_scalar <= 0.0) {
            log_prior_out = kNegInf;
            log_lik_out = kNegInf;
            return;
        }
        sc.disp_vec.assign(obs.num_loci, disp_scalar);
        disp_ptr = sc.disp_vec.data();
        const double df = prior.log_disp_df;
        const double diff = log_disp - prior.log_disp_loc;
        const double s2 = prior.log_disp_scale * prior.log_disp_scale;
        const double q = (diff * diff) / (df * s2);
        log_pi += lay.log_t_disp_c - 0.5 * (df + 1.0) * std::log1p(q);
        if (want_grad) {
            grad_u_out[lay.off_disp] = ((df + 1.0) * diff) / (df * s2 + diff * diff);
        }
    }
    if (log_disp_out != nullptr) *log_disp_out = log_disp;

    // Template scale (unclamped Normal prior on log scale).
    double tscale = (prior.template_scale_fixed > 0.0) ? prior.template_scale_fixed : 1.0;
    if (lay.off_tscale >= 0) {
        const double lb = x[lay.off_tscale];
        tscale = std::exp(lb);
        if (!std::isfinite(tscale) || tscale <= 0.0) {
            log_prior_out = kNegInf;
            log_lik_out = kNegInf;
            return;
        }
        const double z = (lb - prior.log_template_loc) / prior.log_template_scale;
        log_pi += -kHalfLog2Pi - std::log(prior.log_template_scale) - 0.5 * z * z;
        if (want_grad) {
            grad_u_out[lay.off_tscale] =
                (lb - prior.log_template_loc) / (prior.log_template_scale * prior.log_template_scale);
        }
    }
    if (tscale_out != nullptr) {
        *tscale_out = lay.dropout_enabled ? tscale : std::numeric_limits<double>::quiet_NaN();
    }

    // Urn relatedness r = sigmoid(u_r), unclamped logit-Beta prior with exact Jacobian.
    double urn_r = (prior.urn_r_fixed >= 0.0) ? prior.urn_r_fixed : 0.0;
    double one_m_urn_r = 1.0 - urn_r;
    if (lay.off_r >= 0) {
        const double u = x[lay.off_r];
        double log_s = 0.0, log_1ms = 0.0;
        stable_sigmoid(u, urn_r, one_m_urn_r, log_s, log_1ms);
        log_pi += -lay.log_beta_r + prior.urn_r_prior_alpha * log_s + prior.urn_r_prior_beta * log_1ms;
        if (want_grad) {
            grad_u_out[lay.off_r] = -(prior.urn_r_prior_alpha * one_m_urn_r - prior.urn_r_prior_beta * urn_r);
        }
    }
    if (urn_r_out != nullptr) {
        *urn_r_out = lay.relatedness_enabled ? ((coi < 2) ? 0.0 : urn_r) : std::numeric_limits<double>::quiet_NaN();
    }

    log_prior_out = log_pi;

    double gp[kMaxPhasedCoiClassic];
    double ge = 0.0;
    double gb = 0.0;
    double gr = 0.0;
    double* gp_ptr = (want_grad && coi >= 2) ? gp : nullptr;
    double* gdisp_ptr = nullptr;
    if (want_grad && lay.off_disp >= 0) {
        sc.g_disp.assign(obs.num_loci, 0.0);
        gdisp_ptr = sc.g_disp.data();
    }
    double* ge_ptr = (want_grad && lay.off_eps >= 0) ? &ge : nullptr;
    double* gb_ptr = (want_grad && lay.off_tscale >= 0) ? &gb : nullptr;
    double* gr_ptr = (want_grad && lay.off_r >= 0) ? &gr : nullptr;

    double ll = 0.0;
    if (lay.relatedness_enabled) {
        ll = relatedness_dp_single_sample_val_grad(
            obs.counts, obs.totals, obs.locus_lengths, obs.panel_alleles, obs.obs_active,
            obs.num_loci, obs.max_alleles, coi, p, disp_ptr, eps, obs.eps_stab,
            lay.dropout_enabled, tscale, obs.locus_efficiency, urn_r, one_m_urn_r,
            obs.allele_freqs, obs.unobs_surv_allowed, obs.dropout_prune_lam,
            gp_ptr, gdisp_ptr, ge_ptr, gb_ptr, gr_ptr, sc
        );
    } else if (lay.dropout_enabled) {
        ll = dropout_dp_single_sample_val_grad(
            obs.counts, obs.totals, obs.locus_lengths, obs.panel_alleles, obs.obs_active,
            obs.num_loci, obs.max_alleles, coi, p, disp_ptr, eps, obs.eps_stab,
            tscale, obs.locus_efficiency, obs.allele_freqs, obs.unobs_surv_allowed, obs.dropout_prune_lam,
            gp_ptr, gdisp_ptr, ge_ptr, gb_ptr, sc
        );
    } else {
        ll = subset_dp_single_sample_val_grad(
            obs.counts, obs.totals, obs.locus_lengths, obs.panel_alleles, obs.obs_active,
            obs.num_loci, obs.max_alleles, coi, p, disp_ptr, eps, obs.eps_stab,
            obs.allele_freqs, gp_ptr, gdisp_ptr, ge_ptr, sc
        );
    }
    log_lik_out = ll;

    if (want_grad) {
        if (coi >= 2) {
            double dot_pg = 0.0;
            for (int k = 0; k < coi; ++k) dot_pg += p[k] * gp[k];
            double gv[kMaxPhasedCoiClassic], gw[kMaxPhasedCoiClassic];
            for (int k = 0; k < coi; ++k) gv[k] = p[k] * (gp[k] - dot_pg);
            helmert_adj(gv, coi, gw);
            for (int j = 0; j < coi - 1; ++j) grad_u_out[j] -= gw[j];
        }
        if (lay.off_eps >= 0) {
            grad_u_out[lay.off_eps] -= ge * prior.eps_max * sig_e * one_m_sig_e;
        }
        if (lay.off_disp >= 0) {
            double sum_gk = 0.0;
            for (int l = 0; l < obs.num_loci; ++l) sum_gk += sc.g_disp[l];
            grad_u_out[lay.off_disp] -= disp_scalar * sum_gk;
        }
        if (lay.off_tscale >= 0) {
            grad_u_out[lay.off_tscale] -= tscale * gb;
        }
        if (lay.off_r >= 0) {
            grad_u_out[lay.off_r] -= gr * urn_r * one_m_urn_r;
        }
    }
}

// Detect local stabilizer H_c <= S_m by adjacent-swap Mahalanobis distance in ILR space.
inline SingleSubgroupSpec detect_single_sample_stabilizer(
    int coi,
    int dim,
    const std::vector<double>& mu,
    const std::vector<double>& cov,
    double mahal_thresh
) {
    SingleSubgroupSpec sub;
    if (coi <= 1) {
        sub.log_order = 0.0;
        return sub;
    }
    constexpr double kCovRegEps = 1e-10;
    const int d_w = coi - 1;
    std::vector<double> cov_w(static_cast<size_t>(d_w) * d_w, 0.0);
    for (int i = 0; i < d_w; ++i) {
        for (int j = 0; j < d_w; ++j) {
            cov_w[static_cast<size_t>(i) * d_w + j] = cov[static_cast<size_t>(i) * dim + j];
        }
        cov_w[static_cast<size_t>(i) * d_w + i] += kCovRegEps;
    }
    std::vector<double> evals, evecs;
    jacobi_eigen_sym(cov_w, d_w, evals, evecs);
    std::vector<double> prec_w(static_cast<size_t>(d_w) * d_w, 0.0);
    for (int i = 0; i < d_w; ++i) {
        for (int j = 0; j < d_w; ++j) {
            double s = 0.0;
            for (int r = 0; r < d_w; ++r) {
                const double inv_ev = 1.0 / std::max(evals[r], kCovRegEps);
                s += evecs[static_cast<size_t>(i) * d_w + r]
                   * inv_ev
                   * evecs[static_cast<size_t>(j) * d_w + r];
            }
            prec_w[static_cast<size_t>(i) * d_w + j] = s;
        }
    }

    double v[kMaxPhasedCoiClassic], v_sw[kMaxPhasedCoiClassic];
    double w_sw[kMaxPhasedCoiClassic], dx[kMaxPhasedCoiClassic];
    helmert_fwd(mu.data(), coi, v);

    int start = 0;
    for (int k = 0; k < coi - 1; ++k) {
        std::memcpy(v_sw, v, sizeof(double) * coi);
        std::swap(v_sw[k], v_sw[k + 1]);
        helmert_adj(v_sw, coi, w_sw);
        for (int j = 0; j < d_w; ++j) dx[j] = w_sw[j] - mu[j];
        double q = 0.0;
        for (int i = 0; i < d_w; ++i) {
            double row_s = 0.0;
            for (int j = 0; j < d_w; ++j) row_s += prec_w[static_cast<size_t>(i) * d_w + j] * dx[j];
            q += dx[i] * row_s;
        }
        const double d_mahal = std::sqrt(std::max(0.0, q));
        if (d_mahal > mahal_thresh) {
            sub.clusters.push_back({start, k + 1});
            start = k + 1;
        }
    }
    sub.clusters.push_back({start, coi});
    sub.log_order = 0.0;
    for (const auto& cl : sub.clusters) {
        sub.log_order += math_fast::fast_lgamma_pos(static_cast<double>(cl.second - cl.first) + 1.0);
    }
    return sub;
}

inline SingleSampleFoldedResult single_sample_folded_is(
    const SingleSampleObsView& obs,
    int coi,
    const SingleSamplePriorSpec& prior,
    const SingleSampleFoldedConfig& cfg,
    ScopedThreadPool* pool = nullptr
) {
    const int coi_cap = max_supported_coi(obs.dropout_enabled);
    if (coi < 1 || coi > coi_cap) {
        throw std::invalid_argument("COI exceeds mode limit in single_sample_folded_is");
    }

    SingleSampleLayout lay;
    lay.init(coi, obs, prior);
    const int dim = lay.dim;
    const int d_w = lay.d_w;

    SingleSampleFoldedResult out{};
    out.dim = dim;
    out.map_p.assign(coi, 1.0 / static_cast<double>(coi));

    const int n_samples_out = std::max(1, cfg.num_samples);

    // Edge case dim == 0 (COI = 1 with all nuisance parameters fixed).
    if (dim == 0) {
        DpScratch sc;
        double lp = 0.0, ll = 0.0;
        double eps_v = prior.eps_fixed;
        double ld_v = std::numeric_limits<double>::quiet_NaN();
        double ts_v = lay.dropout_enabled ? prior.template_scale_fixed : std::numeric_limits<double>::quiet_NaN();
        double r_v = lay.relatedness_enabled ? 0.0 : std::numeric_limits<double>::quiet_NaN();
        eval_single_sample_log_prior_and_lik(
            obs, lay, prior, nullptr, sc, lp, ll, nullptr,
            out.map_p.data(), &eps_v, &ld_v, &ts_v, &r_v
        );
        out.log_z = lp + ll;
        out.log_z_raw = out.log_z;
        out.log_z_psis = out.log_z;
        out.log_z_se = 0.0;
        out.psis_k_hat = 0.0;
        out.ess = static_cast<double>(n_samples_out);
        out.hit_rate = 1.0;
        out.n_modes_found = 1;
        out.stabilizer_order = 1;
        out.total_is_draws = 1;
        out.map_eps = eps_v;
        out.map_log_read_disp = ld_v;
        out.map_template_scale = ts_v;
        out.map_urn_r = r_v;
        out.draws_p.assign(static_cast<size_t>(n_samples_out) * coi, 1.0);
        out.draws_eps.assign(n_samples_out, eps_v);
        out.draws_read_disp.assign(n_samples_out, std::numeric_limits<double>::quiet_NaN());
        out.draws_template_scale.assign(n_samples_out, ts_v);
        out.draws_urn_r.assign(n_samples_out, r_v);
        return out;
    }

    // 1. Build diverse deterministic optimization seeds inside F_{S_m}.
    constexpr double kSeedRPriorMin = 0.02;
    constexpr double kSeedRPriorMax = 0.95;
    constexpr double kSeedLinearHalfSpan = 0.8;   // Moderate linear spread in CLR (~5x ratio)
    constexpr double kSeedSteepMinorClr = -2.2;   // Minor strain ~10% vs equal major strains
    constexpr double kSeedPInitFloor = 1e-6;
    constexpr int kSeedRandomCount = 4;
    constexpr double kSeedJitterIlr = 0.9;        // Random ILR restart dispersion
    constexpr double kSeedJitterEps = 0.35;       // Random logit-eps restart dispersion
    constexpr double kSeedJitterDisp = 0.25;      // Random log-dispersion restart dispersion
    constexpr double kSeedJitterTScale = 0.5;     // Random log-template-scale restart dispersion
    constexpr double kSeedMonoLowEpsLogit = -4.0; // Low-contamination restart for m = 1

    std::vector<std::vector<double>> seeds;
    auto make_base_seed = [&]() {
        std::vector<double> s(dim, 0.0);
        if (lay.off_eps >= 0) s[lay.off_eps] = prior.eps_logit_mean;
        if (lay.off_disp >= 0) s[lay.off_disp] = prior.log_disp_loc;
        if (lay.off_tscale >= 0) s[lay.off_tscale] = prior.log_template_loc;
        if (lay.off_r >= 0) {
            const double r0 = std::clamp(
                prior.urn_r_prior_alpha / (prior.urn_r_prior_alpha + prior.urn_r_prior_beta),
                kSeedRPriorMin, kSeedRPriorMax
            );
            s[lay.off_r] = std::log(r0 / (1.0 - r0));
        }
        return s;
    };

    seeds.push_back(make_base_seed());
    if (coi >= 2) {
        {
            auto s = make_base_seed();
            double v[kMaxPhasedCoiClassic];
            double mean_v = 0.0;
            for (int k = 0; k < coi; ++k) {
                v[k] = -kSeedLinearHalfSpan
                     + (2.0 * kSeedLinearHalfSpan) * static_cast<double>(k) / static_cast<double>(coi - 1);
                mean_v += v[k];
            }
            mean_v /= static_cast<double>(coi);
            for (int k = 0; k < coi; ++k) v[k] -= mean_v;
            helmert_adj(v, coi, s.data());
            seeds.push_back(std::move(s));
        }
        {
            auto s = make_base_seed();
            double v[kMaxPhasedCoiClassic] = {0.0};
            v[0] = kSeedSteepMinorClr;
            const double mean_v = v[0] / static_cast<double>(coi);
            for (int k = 0; k < coi; ++k) v[k] -= mean_v;
            helmert_adj(v, coi, s.data());
            seeds.push_back(std::move(s));
        }
        if (cfg.p_init != nullptr) {
            auto s = make_base_seed();
            double p_tmp[kMaxPhasedCoiClassic];
            double sum_p = 0.0;
            for (int k = 0; k < coi; ++k) {
                p_tmp[k] = std::max(cfg.p_init[k], kSeedPInitFloor);
                sum_p += p_tmp[k];
            }
            for (int k = 0; k < coi; ++k) p_tmp[k] /= sum_p;
            std::sort(p_tmp, p_tmp + coi);
            simplex_to_ilr(p_tmp, coi, s.data());
            seeds.push_back(std::move(s));
        }
        DetRng s_rng = DetRng::fork(cfg.seed, 0x53454544ULL);
        for (int r = 0; r < kSeedRandomCount; ++r) {
            auto s = make_base_seed();
            for (int j = 0; j < d_w; ++j) s[j] = kSeedJitterIlr * s_rng.normal01();
            canonicalize_single(s.data(), coi);
            if (lay.off_eps >= 0) s[lay.off_eps] += kSeedJitterEps * s_rng.normal01();
            if (lay.off_disp >= 0) s[lay.off_disp] += kSeedJitterDisp * s_rng.normal01();
            if (lay.off_tscale >= 0) s[lay.off_tscale] += kSeedJitterTScale * s_rng.normal01();
            seeds.push_back(std::move(s));
        }
    } else {
        auto s = make_base_seed();
        if (lay.off_eps >= 0) s[lay.off_eps] = kSeedMonoLowEpsLogit;
        seeds.push_back(std::move(s));
    }

    // 2. Parallel BFGS optimization from all seeds (each worker owns a local DpScratch).
    const int n_seeds = static_cast<int>(seeds.size());
    std::vector<std::pair<double, std::vector<double>>> opt_results(n_seeds);
    run_parallel(pool, n_seeds, [&](int r) {
        DpScratch sc;
        auto eval_u_local = [&](const double* x, double* grad_u) -> double {
            double lp = 0.0, ll = 0.0;
            eval_single_sample_log_prior_and_lik(obs, lay, prior, x, sc, lp, ll, grad_u);
            const double tot = lp + ll;
            if (!std::isfinite(tot)) return std::numeric_limits<double>::infinity();
            return -tot;
        };
        auto opt_pair = run_dense_bfgs(dim, seeds[r], eval_u_local, kBfgsDefaultMaxIter, kBfgsDefaultGradTol);
        std::vector<double>& x_opt = opt_pair.second;
        if (coi >= 2) canonicalize_single(x_opt.data(), coi);
        double lp = 0.0, ll = 0.0;
        eval_single_sample_log_prior_and_lik(obs, lay, prior, x_opt.data(), sc, lp, ll, nullptr);
        const double tot = lp + ll;
        opt_results[r] = {std::isfinite(tot) ? -tot : std::numeric_limits<double>::infinity(), std::move(x_opt)};
    });

    std::stable_sort(opt_results.begin(), opt_results.end(), [](const auto& a, const auto& b) {
        return a.first < b.first;
    });
    const double best_u = opt_results[0].first;

    // 3. Deduplicate modes, compute Hessian via central diff of analytic gradient,
    //    detect local stabilizer H_c <= S_m, and build Reynolds-averaged Student-t proposals.
    struct FoldedComponent {
        std::vector<double> mu_bar;
        std::vector<double> l_chol;
        double log_det = 0.0;
        double log_mvt_const = 0.0;
        SingleSubgroupSpec sub;
    };

    std::vector<std::vector<double>> mode_centers;
    std::vector<FoldedComponent> comps;
    int max_stab_order = 1;
    const double df = cfg.student_t_df;
    const double log_df_pi = std::log(df * kPi);
    const double mvt_gamma_term = math_fast::fast_lgamma_pos(0.5 * (df + static_cast<double>(dim)))
                                - math_fast::fast_lgamma_pos(0.5 * df)
                                - 0.5 * static_cast<double>(dim) * log_df_pi;

    // Mode retention window (25 nats ~= 1e-11 relative height), merge radius in
    // unconstrained space, central-diff step for analytic gradient, and floors.
    constexpr double kModeWindowNats = 25.0;
    constexpr double kModeMergeRadius = 0.15;
    constexpr double kHessianFdStep = 1e-4;
    constexpr double kHessianEigFloor = 1e-4;
    constexpr double kProposalCovJitter = 1e-8;
    constexpr double kProposalCovEigFloor = 1e-6;

    DpScratch mode_sc;
    auto add_mode_component = [&](const std::vector<double>& xc) {
        mode_centers.push_back(xc);

        std::vector<double> hess(static_cast<size_t>(dim) * dim, 0.0);
        std::vector<double> xp = xc, xm = xc;
        std::vector<double> gp(dim), gm(dim);
        for (int j = 0; j < dim; ++j) {
            xp[j] = xc[j] + kHessianFdStep;
            xm[j] = xc[j] - kHessianFdStep;
            double lp_p = 0.0, ll_p = 0.0, lp_m = 0.0, ll_m = 0.0;
            eval_single_sample_log_prior_and_lik(obs, lay, prior, xp.data(), mode_sc, lp_p, ll_p, gp.data());
            eval_single_sample_log_prior_and_lik(obs, lay, prior, xm.data(), mode_sc, lp_m, ll_m, gm.data());
            xp[j] = xc[j];
            xm[j] = xc[j];
            for (int i = 0; i < dim; ++i) {
                hess[static_cast<size_t>(i) * dim + j] = (gp[i] - gm[i]) / (2.0 * kHessianFdStep);
            }
        }
        for (int i = 0; i < dim; ++i) {
            for (int j = i + 1; j < dim; ++j) {
                const double avg = 0.5 * (hess[static_cast<size_t>(i) * dim + j] + hess[static_cast<size_t>(j) * dim + i]);
                hess[static_cast<size_t>(i) * dim + j] = avg;
                hess[static_cast<size_t>(j) * dim + i] = avg;
            }
        }

        std::vector<double> evals, evecs;
        jacobi_eigen_sym(hess, dim, evals, evecs);
        std::vector<double> cov(static_cast<size_t>(dim) * dim, 0.0);
        for (int i = 0; i < dim; ++i) {
            for (int j = 0; j < dim; ++j) {
                double s = 0.0;
                for (int r = 0; r < dim; ++r) {
                    const double ev = std::max(evals[r], kHessianEigFloor);
                    s += evecs[static_cast<size_t>(i) * dim + r]
                       * (1.0 / ev)
                       * evecs[static_cast<size_t>(j) * dim + r];
                }
                cov[static_cast<size_t>(i) * dim + j] = s;
            }
        }

        SingleSubgroupSpec sub = detect_single_sample_stabilizer(coi, dim, xc, cov, cfg.mahal_thresh);
        int stab_ord = 1;
        for (const auto& cl : sub.clusters) {
            int f = 1;
            for (int t = 2; t <= (cl.second - cl.first); ++t) f *= t;
            stab_ord *= f;
        }
        max_stab_order = std::max(max_stab_order, stab_ord);

        std::vector<double> mu_bar, cov_bar;
        if (coi >= 2) {
            reynolds_average_single(sub, coi, dim, xc, cov, mu_bar, cov_bar);
        } else {
            mu_bar = xc;
            cov_bar = cov;
        }

        std::vector<double> cov_inf(static_cast<size_t>(dim) * dim, 0.0);
        for (int i = 0; i < dim; ++i) {
            for (int j = 0; j < dim; ++j) {
                cov_inf[static_cast<size_t>(i) * dim + j] = cfg.cov_inflate * cov_bar[static_cast<size_t>(i) * dim + j];
            }
            cov_inf[static_cast<size_t>(i) * dim + i] += kProposalCovJitter;
        }
        std::vector<double> l_mat;
        double ld = 0.0;
        if (!cholesky_spd(cov_inf, dim, l_mat, ld)) {
            std::vector<double> ev2, vec2;
            jacobi_eigen_sym(cov_inf, dim, ev2, vec2);
            for (int i = 0; i < dim; ++i) {
                for (int j = 0; j < dim; ++j) {
                    double s = 0.0;
                    for (int r = 0; r < dim; ++r) {
                        s += vec2[static_cast<size_t>(i) * dim + r]
                           * std::max(ev2[r], kProposalCovEigFloor)
                           * vec2[static_cast<size_t>(j) * dim + r];
                    }
                    cov_inf[static_cast<size_t>(i) * dim + j] = s;
                }
            }
            cholesky_spd(cov_inf, dim, l_mat, ld);
        }

        FoldedComponent fc;
        fc.mu_bar = std::move(mu_bar);
        fc.l_chol = std::move(l_mat);
        fc.log_det = ld;
        fc.log_mvt_const = mvt_gamma_term - 0.5 * ld;
        fc.sub = std::move(sub);
        comps.push_back(std::move(fc));
    };

    for (const auto& opt_item : opt_results) {
        const double u_val = opt_item.first;
        const std::vector<double>& xc = opt_item.second;
        if (!std::isfinite(u_val) || (u_val - best_u) > kModeWindowNats) continue;
        bool dup = false;
        for (const auto& prev : mode_centers) {
            double dist2 = 0.0;
            for (int j = 0; j < dim; ++j) {
                const double dj = xc[j] - prev[j];
                dist2 += dj * dj;
            }
            if (dist2 < kModeMergeRadius * kModeMergeRadius) {
                dup = true;
                break;
            }
        }
        if (!dup) add_mode_component(xc);
    }
    if (mode_centers.empty()) {
        add_mode_component(seeds[0]);
    }

    {
        double lp = 0.0, ll = 0.0;
        eval_single_sample_log_prior_and_lik(
            obs, lay, prior, mode_centers[0].data(), mode_sc, lp, ll, nullptr,
            out.map_p.data(), &out.map_eps, &out.map_log_read_disp, &out.map_template_scale, &out.map_urn_r
        );
    }

    const int n_modes = static_cast<int>(comps.size());
    out.n_modes_found = n_modes;
    out.stabilizer_order = max_stab_order;

    // 4. Chunked parallel IS evaluation so each chunk reuses one local DpScratch
    //    (zero thread_local non-trivial objects, bitwise identical across thread counts).
    constexpr int kChunksPerThread = 4;
    constexpr double kChiSqFloor = 1e-12;

    auto eval_batch = [&](
        int batch_offset,
        int s_batch,
        std::vector<double>& draws_out,
        std::vector<uint8_t>& in_cone_out,
        std::vector<double>& lw_out
    ) {
        draws_out.assign(static_cast<size_t>(s_batch) * dim, 0.0);
        in_cone_out.assign(s_batch, 0u);
        lw_out.assign(s_batch, kNegInf);
        const double log_m = std::log(static_cast<double>(n_modes));

        const int n_t = (pool != nullptr) ? pool->num_threads() : 1;
        const int n_chunks = (n_t > 1) ? std::min(s_batch, n_t * kChunksPerThread) : 1;

        run_parallel(pool, n_chunks, [&](int chunk_id) {
            DpScratch sc;
            const int start = (chunk_id * s_batch) / n_chunks;
            const int end = ((chunk_id + 1) * s_batch) / n_chunks;
            for (int idx = start; idx < end; ++idx) {
                const int draw_id = batch_offset + idx;
                const int comp_id = draw_id % n_modes;
                const auto& fc = comps[comp_id];
                DetRng rng = DetRng::fork(cfg.seed, 0x464F4C44ULL, static_cast<uint64_t>(draw_id));

                double z[kMaxPhasedParamDim];
                for (int j = 0; j < dim; ++j) z[j] = rng.normal01();
                const double chi = rng.chisq(df);
                const double scale = 1.0 / std::sqrt(std::max(chi / df, kChiSqFloor));

                double* y = draws_out.data() + static_cast<size_t>(idx) * dim;
                for (int i = 0; i < dim; ++i) {
                    double s = 0.0;
                    for (int j = 0; j <= i; ++j) {
                        s += fc.l_chol[static_cast<size_t>(i) * dim + j] * z[j];
                    }
                    y[i] = fc.mu_bar[i] + scale * s;
                }
                if (coi >= 2) {
                    fc.sub.fold_ilr(y, coi);
                    if (!in_weyl_cone_single(y, coi)) continue;
                }
                in_cone_out[idx] = 1u;

                double lp = 0.0, ll = 0.0;
                eval_single_sample_log_prior_and_lik(obs, lay, prior, y, sc, lp, ll, nullptr);
                const double log_f = lp + ll;
                if (!std::isfinite(log_f)) continue;

                // Exact O(n_modes) folded mixture density on F_{S_m} subset F_{H_j}:
                // q_mix(y) = (1/n_modes) * sum_{j=1}^{n_modes} |H_j| * t_df(y; mu_bar_j, cov_inf_j).
                double log_q_acc = kNegInf;
                double diff[kMaxPhasedParamDim], sol[kMaxPhasedParamDim];
                for (int j = 0; j < n_modes; ++j) {
                    const auto& cj = comps[j];
                    for (int d = 0; d < dim; ++d) diff[d] = y[d] - cj.mu_bar[d];
                    solve_lower_tri(cj.l_chol, dim, diff, sol);
                    double quad = 0.0;
                    for (int d = 0; d < dim; ++d) quad += sol[d] * sol[d];
                    const double lq_j = cj.sub.log_order + cj.log_mvt_const
                                      - 0.5 * (df + static_cast<double>(dim)) * std::log1p(quad / df);
                    log_q_acc = dp_log_add_exp(log_q_acc, lq_j);
                }
                const double log_q_mix = log_q_acc - log_m;
                lw_out[idx] = lay.log_coi_fact + log_f - log_q_mix;
            }
        });
    };

    // First IS pass + optional adaptive doubling if k_hat >= threshold.
    constexpr int kMinIsSamples = 64;
    int s_total = std::max(kMinIsSamples, cfg.is_samples);
    std::vector<double> all_draws, all_lw;
    std::vector<uint8_t> all_in_cone;
    eval_batch(0, s_total, all_draws, all_in_cone, all_lw);

    auto collect_pos = [&]() {
        std::vector<double> lw_pos;
        std::vector<int> pos_idx;
        lw_pos.reserve(s_total);
        pos_idx.reserve(s_total);
        for (int i = 0; i < s_total; ++i) {
            if (all_in_cone[i] && std::isfinite(all_lw[i])) {
                lw_pos.push_back(all_lw[i]);
                pos_idx.push_back(i);
            }
        }
        return std::make_pair(std::move(lw_pos), std::move(pos_idx));
    };

    auto pos_pair = collect_pos();
    std::vector<double>& lw_pos = pos_pair.first;
    std::vector<int>& pos_idx = pos_pair.second;
    PsisSummary psis = compute_psis_summary(lw_pos, s_total);

    if (psis.k_hat >= cfg.psis_k_threshold && cfg.is_max_samples > s_total) {
        const int s_extra = cfg.is_max_samples - s_total;
        std::vector<double> d2, lw2;
        std::vector<uint8_t> in2;
        eval_batch(s_total, s_extra, d2, in2, lw2);
        all_draws.insert(all_draws.end(), d2.begin(), d2.end());
        all_in_cone.insert(all_in_cone.end(), in2.begin(), in2.end());
        all_lw.insert(all_lw.end(), lw2.begin(), lw2.end());
        s_total += s_extra;
        pos_pair = collect_pos();
        psis = compute_psis_summary(lw_pos, s_total);
    }

    const int s_pos = static_cast<int>(lw_pos.size());
    out.total_is_draws = s_total;
    out.hit_rate = static_cast<double>(s_pos) / static_cast<double>(s_total);
    out.log_z_raw = psis.log_z_raw;
    out.log_z_psis = psis.log_z_psis;
    out.log_z = (std::isfinite(psis.log_z_psis) && psis.k_hat < cfg.psis_k_threshold)
                    ? psis.log_z_psis
                    : psis.log_z_raw;
    out.psis_k_hat = psis.k_hat;
    out.ess = psis.ess;

    out.draws_p.assign(static_cast<size_t>(n_samples_out) * coi, 1.0 / static_cast<double>(coi));
    out.draws_eps.assign(n_samples_out, out.map_eps);
    out.draws_read_disp.assign(
        n_samples_out,
        std::isfinite(out.map_log_read_disp) ? std::exp(out.map_log_read_disp) : std::numeric_limits<double>::quiet_NaN()
    );
    out.draws_template_scale.assign(n_samples_out, out.map_template_scale);
    out.draws_urn_r.assign(n_samples_out, out.map_urn_r);

    if (s_pos > 0) {
        double lw_max = kNegInf;
        for (double v : lw_pos) lw_max = std::max(lw_max, v);
        double sum_w = 0.0;
        for (double v : lw_pos) sum_w += std::exp(v - lw_max);
        double sum_wn2 = 0.0;
        std::vector<double> cdf(s_pos, 0.0);
        double acc = 0.0;
        for (int i = 0; i < s_pos; ++i) {
            const double wn = std::exp(lw_pos[i] - lw_max) / sum_w;
            sum_wn2 += wn * wn;
            acc += wn;
            cdf[i] = acc;
        }
        cdf.back() = 1.0;
        const double rel_var = std::max(sum_wn2 - 1.0 / static_cast<double>(s_total), 0.0);
        out.log_z_se = std::sqrt(rel_var);

        // 5. Low-variance deterministic systematic SIR resampling.
        DetRng r_rng = DetRng::fork(cfg.seed, 0x53495243ULL, 0ULL);
        const double u0 = r_rng.uniform01();
        std::vector<int> chosen(n_samples_out);
        int ptr = 0;
        for (int s = 0; s < n_samples_out; ++s) {
            const double u = (static_cast<double>(s) + u0) / static_cast<double>(n_samples_out);
            while (ptr + 1 < s_pos && cdf[ptr] < u) ++ptr;
            chosen[s] = pos_idx[ptr];
        }
        for (int s = n_samples_out - 1; s > 0; --s) {
            const int swap_i = r_rng.randint(s + 1);
            std::swap(chosen[s], chosen[swap_i]);
        }
        for (int s = 0; s < n_samples_out; ++s) {
            const double* src = all_draws.data() + static_cast<size_t>(chosen[s]) * dim;
            double eps_s = 0.0, ld_s = 0.0, ts_s = 0.0, r_s = 0.0;
            decode_single_sample_params(
                lay, prior, src,
                out.draws_p.data() + static_cast<size_t>(s) * coi,
                eps_s, ld_s, ts_s, r_s
            );
            out.draws_eps[s] = eps_s;
            out.draws_read_disp[s] = std::isfinite(ld_s) ? std::exp(ld_s) : std::numeric_limits<double>::quiet_NaN();
            out.draws_template_scale[s] = ts_s;
            out.draws_urn_r[s] = r_s;
        }
    } else {
        out.log_z_se = std::numeric_limits<double>::infinity();
    }

    return out;
}

}  // namespace phased
}  // namespace moire

#endif  // MOIRE_PHASED_FOLDED_IS_H
