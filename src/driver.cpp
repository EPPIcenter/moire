#include "driver.h"

#include "main.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace
{
constexpr const char *kGoneMessage =
    "the sampler for this run is gone; open the store and call resume_mcmc()";

SEXP driver_xptr_tag() { return Rf_install("moire_mcmc_driver"); }

int parse_window_arg(SEXP window)
{
    if (Rf_isNull(window))
    {
        return 0;
    }
    if (Rf_length(window) != 1)
    {
        Rcpp::stop("window must be a positive integer or NA");
    }
    switch (TYPEOF(window))
    {
        case LGLSXP:
        {
            if (LOGICAL(window)[0] == NA_LOGICAL)
            {
                return 0;
            }
            Rcpp::stop("window must be a positive integer or NA");
        }
        case INTSXP:
        {
            const int v = INTEGER(window)[0];
            if (v == NA_INTEGER)
            {
                return 0;
            }
            if (v <= 0)
            {
                Rcpp::stop("window must be a positive integer or NA");
            }
            return v;
        }
        case REALSXP:
        {
            const double v = REAL(window)[0];
            if (ISNA(v))
            {
                return 0;
            }
            if (!std::isfinite(v) || v <= 0.0 || std::floor(v) != v ||
                v > static_cast<double>(std::numeric_limits<int>::max()))
            {
                Rcpp::stop("window must be a positive integer or NA");
            }
            return static_cast<int>(v);
        }
        default:
            Rcpp::stop("window must be a positive integer or NA");
    }
}

MCMCDriver::SinkMode parse_sink_arg(const std::string &sink)
{
    if (sink == "accumulate")
    {
        return MCMCDriver::SinkMode::Accumulate;
    }
    if (sink == "window")
    {
        return MCMCDriver::SinkMode::Window;
    }
    Rcpp::stop("Unsupported sink '%s'; expected \"accumulate\" or \"window\"",
               sink.c_str());
}

MCMCDriver &require_driver(SEXP driver_sexp)
{
    if (Rf_isNull(driver_sexp))
    {
        Rcpp::stop("%s", kGoneMessage);
    }
    if (TYPEOF(driver_sexp) != EXTPTRSXP)
    {
        Rcpp::stop(
            "driver must be an external pointer returned by mcmc_driver_new()");
    }
    void *raw = R_ExternalPtrAddr(driver_sexp);
    if (raw == nullptr)
    {
        Rcpp::stop("%s", kGoneMessage);
    }
    if (R_ExternalPtrTag(driver_sexp) != driver_xptr_tag())
    {
        Rcpp::stop(
            "driver must be an external pointer returned by mcmc_driver_new()");
    }
    return *static_cast<MCMCDriver *>(raw);
}
}  // namespace

MCMCDriver::MCMCDriver(const Rcpp::List &args, int window_size, SinkMode sink)
    : params_(args),
      genotyping_data_(args),
      data_generation_(GenotypingData::generation()),
      window_size_(window_size),
      sink_(sink),
      mcmc_(std::make_unique<MCMC>(genotyping_data_, params_)),
      samples_target_(params_.samples),
      start_time_(std::chrono::steady_clock::now())
{
    if (sink_ == SinkMode::Window && !mcmc_->initialization_failed)
    {
        window_buffer_ =
            std::make_unique<WindowBuffer>(params_, genotyping_data_);
        mcmc_->set_window_buffer(window_buffer_.get());
    }
}

MCMCDriver::MCMCDriver(Parameters params, GenotypingData genotyping_data,
                       int window_size, SinkMode sink)
    : params_(std::move(params)),
      genotyping_data_(std::move(genotyping_data)),
      data_generation_(GenotypingData::generation()),
      window_size_(window_size),
      sink_(sink),
      mcmc_(std::make_unique<MCMC>(genotyping_data_, params_)),
      samples_target_(params_.samples),
      start_time_(std::chrono::steady_clock::now())
{
    if (sink_ == SinkMode::Window && !mcmc_->initialization_failed)
    {
        window_buffer_ =
            std::make_unique<WindowBuffer>(params_, genotyping_data_);
        mcmc_->set_window_buffer(window_buffer_.get());
    }
}

Rcpp::List MCMCDriver::initialization_failure_list() const
{
    return Rcpp::List::create(
        Rcpp::Named("initialization_failed") = true,
        Rcpp::Named("diagnostics") =
            mcmc_->initialization_diagnostics.to_list());
}

void MCMCDriver::check_data_generation() const
{
    if (GenotypingData::generation() != data_generation_)
    {
        Rcpp::stop(
            "GenotypingData has changed since this driver was built; only one "
            "live driver may run at a time in a process");
    }
}

float MCMCDriver::elapsed_minutes() const
{
    return static_cast<float>(
        std::chrono::duration_cast<std::chrono::minutes>(
            std::chrono::steady_clock::now() - start_time_)
            .count());
}

bool MCMCDriver::max_runtime_exceeded() const
{
    const auto elapsed = std::chrono::duration_cast<std::chrono::minutes>(
                             std::chrono::steady_clock::now() - start_time_)
                             .count();
    return !(elapsed < params_.max_runtime);
}

int MCMCDriver::next_window_target(int phase_done, int phase_target) const
{
    if (window_size_ <= 0)
    {
        return phase_target;
    }
    const long long next_boundary =
        (static_cast<long long>(phase_done) / window_size_ + 1LL) *
        window_size_;
    return static_cast<int>(std::min<long long>(
        static_cast<long long>(phase_target), next_boundary));
}

MCMCDriver::StepReport MCMCDriver::step(const SweepCallback &on_sweep)
{
    check_data_generation();
    if (done_)
    {
        Rcpp::stop("mcmc_driver_step() called on a completed driver");
    }

    const auto step_start = std::chrono::steady_clock::now();
    const int start_total = burnin_done_ + samples_done_;

    const bool in_burnin = (burnin_done_ < params_.burnin);
    int sweeps_in_window = 0;
    bool hit_max_runtime = false;

    if (window_buffer_ != nullptr)
    {
        window_buffer_->begin_window(*mcmc_);
        if (!burn_in_ended_ && params_.burnin == 0)
        {
            window_buffer_->emit_burn_in_ended(*mcmc_, 0);
        }
    }

    if (in_burnin)
    {
        const int target = next_window_target(burnin_done_, params_.burnin);
        while (burnin_done_ < target)
        {
            if (max_runtime_exceeded())
            {
                hit_max_runtime = true;
                break;
            }
            Rcpp::checkUserInterrupt();
            mcmc_->burnin(burnin_done_);
            ++burnin_done_;
            ++sweeps_in_window;
            if (on_sweep)
            {
                on_sweep(false, burnin_done_);
            }
        }
    }
    else
    {
        const int target = next_window_target(samples_done_, samples_target_);
        while (samples_done_ < target)
        {
            if (max_runtime_exceeded())
            {
                hit_max_runtime = true;
                break;
            }
            Rcpp::checkUserInterrupt();
            mcmc_->sample(samples_done_);
            ++samples_done_;
            ++sweeps_in_window;
            if (on_sweep)
            {
                on_sweep(true, samples_done_);
            }
        }
    }

    const int end_total = burnin_done_ + samples_done_;
    const bool burn_in_just_ended =
        !burn_in_ended_ && (burnin_done_ >= params_.burnin);
    if (burn_in_just_ended)
    {
        burn_in_ended_ = true;
        if (window_buffer_ != nullptr && params_.burnin > 0)
        {
            window_buffer_->emit_burn_in_ended(*mcmc_, burnin_done_);
        }
    }

    if (window_buffer_ != nullptr && sweeps_in_window > 0)
    {
        window_buffer_->finish_window(*mcmc_);
    }

    StepReport report;
    report.window = next_window_++;
    report.phase = in_burnin ? "burn_in" : "sampling";
    report.first_iteration =
        sweeps_in_window > 0 ? (start_total + 1) : start_total;
    report.last_iteration = end_total;
    report.sweeps = sweeps_in_window;
    report.burn_in_ended = burn_in_just_ended;

    if (hit_max_runtime)
    {
        max_runtime_reached_ = true;
        done_ = true;
        report.status = "max_runtime";
        report.done = true;
    }
    else if (burnin_done_ >= params_.burnin && samples_done_ >= samples_target_)
    {
        done_ = true;
        report.status = "completed";
        report.done = true;
    }
    else
    {
        report.status = "running";
        report.done = false;
    }

    const auto step_end = std::chrono::steady_clock::now();
    report.seconds =
        std::chrono::duration<double>(step_end - step_start).count();
    return report;
}

Rcpp::List MCMCDriver::step_r()
{
    const StepReport report = step();
    Rcpp::List tables = Rcpp::List::create();
    Rcpp::List events = Rcpp::List::create();
    if (window_buffer_ != nullptr)
    {
        tables = window_buffer_->take_tables();
        events = window_buffer_->take_events();
        window_buffer_->clear();
    }
    return Rcpp::List::create(
        Rcpp::Named("window") = report.window,
        Rcpp::Named("phase") = report.phase,
        Rcpp::Named("first_iteration") = report.first_iteration,
        Rcpp::Named("last_iteration") = report.last_iteration,
        Rcpp::Named("sweeps") = report.sweeps,
        Rcpp::Named("status") = report.status,
        Rcpp::Named("done") = report.done,
        Rcpp::Named("burn_in_ended") = report.burn_in_ended,
        Rcpp::Named("seconds") = report.seconds,
        Rcpp::Named("tables") = tables,
        Rcpp::Named("events") = events);
}

Rcpp::List MCMCDriver::result() const
{
    check_data_generation();
    if (sink_ != SinkMode::Accumulate)
    {
        Rcpp::stop(
            "mcmc_driver_result() is only available for the \"accumulate\" "
            "sink");
    }
    mcmc_->finalize();
    return build_mcmc_result(*mcmc_, max_runtime_reached_, elapsed_minutes());
}

// [[Rcpp::export]]
Rcpp::List mcmc_driver_new(Rcpp::List args, SEXP window = R_NilValue,
                           std::string sink = "accumulate")
{
    const int window_size = parse_window_arg(window);
    const MCMCDriver::SinkMode sink_mode = parse_sink_arg(sink);

    auto driver = std::make_unique<MCMCDriver>(args, window_size, sink_mode);
    if (driver->initialization_failed())
    {
        return driver->initialization_failure_list();
    }

    Rcpp::XPtr<MCMCDriver> xptr(driver.release(), true, driver_xptr_tag());
    return Rcpp::List::create(Rcpp::Named("driver") = xptr);
}

// [[Rcpp::export]]
Rcpp::List mcmc_driver_step(SEXP driver)
{
    return require_driver(driver).step_r();
}

// [[Rcpp::export]]
Rcpp::List mcmc_driver_result(SEXP driver)
{
    return require_driver(driver).result();
}
