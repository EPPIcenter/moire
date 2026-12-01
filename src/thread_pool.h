#pragma once

#ifndef THREAD_POOL_H_
#define THREAD_POOL_H_

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

namespace moire_parallel
{

inline void cpu_relax() noexcept
{
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__)
    __builtin_ia32_pause();
#elif defined(__aarch64__) || defined(__arm__)
    asm volatile("yield" ::: "memory");
#else
    std::this_thread::yield();
#endif
}

/// Epoch-safe C++17 worker pool for within-chain MCMC parallelism (ADR-0027).
///
/// Key invariants:
/// 1. Every live worker acknowledges every dispatched epoch, even when
///    `n_items < num_threads` (workers with `tid > active_limit` decrement
///    `pending_workers_` without claiming items), so no worker can lag behind
///    an epoch or dereference a finished stack callable.
/// 2. Any exception thrown on a worker or the calling thread is captured into
///    `first_error_`; the calling thread waits for all workers to finish the
///    epoch before rethrowing, preventing `std::terminate` and dangling state.
/// 3. No permanent `pthread_atfork` handler is installed. Callers own the pool
///    and invoke `shutdown()` before returning to R (and on destruction), so
///    `parallel::mclapply()` always forks with zero live worker threads.
class ThreadPool
{
   public:
    // Short bounded spin (~1-3 us) avoids condition-variable wakeup latency
    // between back-to-back parallel moves while sleeping promptly during
    // serial moves so idle CPU overhead stays negligible.
    static constexpr int kSpinIters = 1000;

    explicit ThreadPool(std::size_t num_threads)
        : num_threads_(std::max<std::size_t>(1, num_threads))
    {
    }

    ~ThreadPool() { shutdown(); }

    ThreadPool(ThreadPool const &) = delete;
    ThreadPool &operator=(ThreadPool const &) = delete;
    ThreadPool(ThreadPool &&) = delete;
    ThreadPool &operator=(ThreadPool &&) = delete;

    std::size_t num_threads() const noexcept { return num_threads_; }
    bool workers_running() const noexcept { return !workers_.empty(); }

    /// Join all worker threads cleanly. Safe to call repeatedly; subsequent
    /// `parallel_for()` calls lazily restart workers if needed.
    void shutdown() noexcept
    {
        if (workers_.empty())
        {
            return;
        }
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
            stop_atomic_.store(true, std::memory_order_release);
        }
        cv_work_.notify_all();
        for (auto &w : workers_)
        {
            if (w.joinable())
            {
                w.join();
            }
        }
        workers_.clear();
    }

    /// Execute `fn(item_index, thread_id)` for every `item_index` in
    /// `[0, n_items)`. `thread_id` is `0` on the calling thread and
    /// `1 .. num_threads() - 1` on worker threads.
    template <typename Fn>
    void parallel_for(std::size_t n_items, Fn &&fn, std::size_t chunk_size = 1)
    {
        if (n_items == 0)
        {
            return;
        }
        if (num_threads_ <= 1 || n_items == 1)
        {
            for (std::size_t i = 0; i < n_items; ++i)
            {
                fn(i, 0);
            }
            return;
        }

        if (workers_.empty())
        {
            start_workers();
        }

        struct Dispatch
        {
            typename std::remove_reference<Fn>::type *fn_ptr;
            static void run(const void *ctx, std::size_t begin, std::size_t end,
                            std::size_t tid)
            {
                auto const *self = static_cast<const Dispatch *>(ctx);
                for (std::size_t i = begin; i < end; ++i)
                {
                    (*(self->fn_ptr))(i, tid);
                }
            }
        } dispatch{&fn};

        const std::size_t effective_chunk = std::max<std::size_t>(1, chunk_size);
        const std::size_t n_workers = workers_.size();
        const std::size_t limit = std::min(n_workers, n_items - 1);

        std::uint64_t my_epoch = 0;
        bool need_notify = false;
        {
            std::lock_guard<std::mutex> lk(mu_);
            task_trampoline_ = &Dispatch::run;
            task_ctx_ = &dispatch;
            total_items_ = n_items;
            chunk_size_ = effective_chunk;
            active_limit_ = limit;
            next_item_.store(0, std::memory_order_relaxed);
            first_error_ = nullptr;
            pending_workers_.store(n_workers, std::memory_order_relaxed);
            my_epoch = ++epoch_;
            epoch_atomic_.store(my_epoch, std::memory_order_release);
            need_notify = (sleeping_workers_ > 0);
        }
        if (need_notify)
        {
            cv_work_.notify_all();
        }

        // Calling thread participates as slot 0.
        try
        {
            while (true)
            {
                const std::size_t begin = next_item_.fetch_add(
                    effective_chunk, std::memory_order_relaxed);
                if (begin >= n_items)
                {
                    break;
                }
                const std::size_t end =
                    std::min(begin + effective_chunk, n_items);
                Dispatch::run(&dispatch, begin, end, 0);
            }
        }
        catch (...)
        {
            capture_error(std::current_exception());
        }

        // Wait until every live worker has acknowledged `my_epoch`.
        for (int s = 0;
             s < kSpinIters &&
             epoch_done_atomic_.load(std::memory_order_acquire) != my_epoch;
             ++s)
        {
            cpu_relax();
        }
        if (epoch_done_atomic_.load(std::memory_order_acquire) != my_epoch)
        {
            std::unique_lock<std::mutex> lk(mu_);
            if (epoch_done_ != my_epoch)
            {
                main_sleeping_ = true;
                cv_done_.wait(
                    lk, [this, my_epoch] { return epoch_done_ == my_epoch; });
                main_sleeping_ = false;
            }
        }

        task_trampoline_ = nullptr;
        task_ctx_ = nullptr;

        if (first_error_)
        {
            std::exception_ptr err = first_error_;
            first_error_ = nullptr;
            std::rethrow_exception(err);
        }
    }

   private:
    using Trampoline = void (*)(const void *, std::size_t, std::size_t,
                                std::size_t);

    void start_workers()
    {
        stop_ = false;
        stop_atomic_.store(false, std::memory_order_relaxed);
        epoch_ = 0;
        epoch_atomic_.store(0, std::memory_order_relaxed);
        epoch_done_ = 0;
        epoch_done_atomic_.store(0, std::memory_order_relaxed);
        sleeping_workers_ = 0;
        main_sleeping_ = false;
        const std::size_t n_workers = num_threads_ - 1;
        workers_.reserve(n_workers);
        try
        {
            for (std::size_t tid = 1; tid <= n_workers; ++tid)
            {
                workers_.emplace_back(&ThreadPool::worker_loop, this, tid);
            }
        }
        catch (...)
        {
            shutdown();
            throw;
        }
    }

    void capture_error(std::exception_ptr err) noexcept
    {
        std::lock_guard<std::mutex> lk(err_mu_);
        if (!first_error_)
        {
            first_error_ = std::move(err);
        }
    }

    void worker_loop(std::size_t tid) noexcept
    {
        std::uint64_t seen_epoch = 0;
        while (true)
        {
            std::uint64_t cur_epoch =
                epoch_atomic_.load(std::memory_order_acquire);
            for (int s = 0; s < kSpinIters && cur_epoch == seen_epoch; ++s)
            {
                if (stop_atomic_.load(std::memory_order_acquire))
                {
                    return;
                }
                cpu_relax();
                cur_epoch = epoch_atomic_.load(std::memory_order_acquire);
            }
            if (cur_epoch == seen_epoch)
            {
                std::unique_lock<std::mutex> lk(mu_);
                if (!stop_ && epoch_ == seen_epoch)
                {
                    ++sleeping_workers_;
                    cv_work_.wait(lk, [this, seen_epoch] {
                        return stop_ || epoch_ != seen_epoch;
                    });
                    --sleeping_workers_;
                }
                if (stop_)
                {
                    return;
                }
                cur_epoch = epoch_;
            }
            seen_epoch = cur_epoch;

            const Trampoline trampoline = task_trampoline_;
            const void *ctx = task_ctx_;
            const std::size_t total_items = total_items_;
            const std::size_t chunk_size = chunk_size_;
            const std::size_t active_limit = active_limit_;

            if (tid <= active_limit && trampoline != nullptr)
            {
                try
                {
                    while (true)
                    {
                        const std::size_t begin = next_item_.fetch_add(
                            chunk_size, std::memory_order_relaxed);
                        if (begin >= total_items)
                        {
                            break;
                        }
                        const std::size_t end =
                            std::min(begin + chunk_size, total_items);
                        trampoline(ctx, begin, end, tid);
                    }
                }
                catch (...)
                {
                    capture_error(std::current_exception());
                }
            }

            // Every live worker acknowledges every epoch unconditionally.
            if (pending_workers_.fetch_sub(1, std::memory_order_acq_rel) == 1)
            {
                bool notify = false;
                {
                    std::lock_guard<std::mutex> lk(mu_);
                    epoch_done_ = seen_epoch;
                    epoch_done_atomic_.store(seen_epoch,
                                             std::memory_order_release);
                    notify = main_sleeping_;
                }
                if (notify)
                {
                    cv_done_.notify_one();
                }
            }
        }
    }

    std::size_t num_threads_{1};
    std::vector<std::thread> workers_{};

    std::mutex mu_{};
    std::condition_variable cv_work_{};
    std::condition_variable cv_done_{};

    std::uint64_t epoch_{0};
    std::atomic<std::uint64_t> epoch_atomic_{0};
    std::uint64_t epoch_done_{0};
    std::atomic<std::uint64_t> epoch_done_atomic_{0};
    bool stop_{false};
    std::atomic<bool> stop_atomic_{false};
    std::size_t sleeping_workers_{0};
    bool main_sleeping_{false};
    std::atomic<std::size_t> pending_workers_{0};

    std::atomic<std::size_t> next_item_{0};
    Trampoline task_trampoline_{nullptr};
    const void *task_ctx_{nullptr};
    std::size_t total_items_{0};
    std::size_t chunk_size_{1};
    std::size_t active_limit_{0};

    std::mutex err_mu_{};
    std::exception_ptr first_error_{nullptr};
};

}  // namespace moire_parallel

#endif  // THREAD_POOL_H_
