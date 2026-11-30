#pragma once

#ifndef DRIVER_H_
#define DRIVER_H_

#include "genotyping_data.h"
#include "mcmc.h"
#include "parameters.h"
#include "window_buffer.h"

#include <Rcpp.h>

#include <chrono>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>

/// Owns one MCMC ensemble and steps it one Window at a time.
class MCMCDriver
{
   public:
    enum class SinkMode
    {
        Accumulate,
        Window,
    };

    struct StepReport
    {
        int window = 0;
        std::string phase{};
        int first_iteration = 0;
        int last_iteration = 0;
        int sweeps = 0;
        std::string status{};
        bool done = false;
        bool burn_in_ended = false;
        double seconds = 0.0;
    };

    /// Called after each completed sweep with (is_sampling, phase_sweeps_done).
    using SweepCallback = std::function<void(bool, int)>;

    MCMCDriver(const Rcpp::List &args, int window_size, SinkMode sink);
    MCMCDriver(Parameters params, GenotypingData genotyping_data,
               int window_size, SinkMode sink, int interrupt_after = -1);

    static int parse_window_arg(SEXP window);
    static int parse_interrupt_after_arg(const Rcpp::List &args);
    static std::unique_ptr<MCMCDriver> restore(const Rcpp::List &args,
                                               const Rcpp::List &checkpoint,
                                               int window_size, SinkMode sink);

    bool initialization_failed() const { return mcmc_->initialization_failed; }
    Rcpp::List initialization_failure_list() const;

    bool is_done() const { return done_; }
    bool max_runtime_reached() const { return max_runtime_reached_; }
    int window_size() const { return window_size_; }
    bool has_window() const { return window_size_ > 0; }
    SinkMode sink() const { return sink_; }

    const Parameters &params() const { return params_; }
    MCMC &mcmc() { return *mcmc_; }
    const MCMC &mcmc() const { return *mcmc_; }

    void check_data_generation() const;

    StepReport step(const SweepCallback &on_sweep = nullptr);
    Rcpp::List step_r();
    Rcpp::List checkpoint() const;
    void extend(int new_samples_target);
    Rcpp::List result() const;

    float elapsed_minutes() const;

   private:
    struct LoadMode {};
    MCMCDriver(Parameters params, GenotypingData genotyping_data,
               int window_size, SinkMode sink, std::string input_sha256,
               std::string run_id, int interrupt_after, LoadMode);

    void check_interrupt() const;
    bool max_runtime_exceeded() const;
    int next_window_target(int phase_done, int phase_target) const;

    Parameters params_;
    GenotypingData genotyping_data_;
    std::uint64_t data_generation_ = 0;
    int window_size_ = 0;
    SinkMode sink_ = SinkMode::Accumulate;
    std::string input_sha256_{};
    std::string run_id_{};
    std::unique_ptr<MCMC> mcmc_{};
    std::unique_ptr<WindowBuffer> window_buffer_{};

    int burnin_done_ = 0;
    int samples_done_ = 0;
    int samples_target_ = 0;
    int next_window_ = 0;
    int interrupt_after_ = -1;
    int driver_sweeps_done_ = 0;
    bool burn_in_ended_ = false;
    bool max_runtime_reached_ = false;
    bool done_ = false;

    std::chrono::steady_clock::time_point start_time_{};
};

#endif  // DRIVER_H_
