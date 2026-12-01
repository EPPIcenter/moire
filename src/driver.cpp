#include "driver.h"

#include "input_hash.h"
#include "main.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>

namespace
{
constexpr const char *kGoneMessage =
    "the sampler for this run is gone; open the store and call resume_mcmc()";

constexpr int kCheckpointFormatVersion = 1;

SEXP driver_xptr_tag() { return Rf_install("moire_mcmc_driver"); }

std::string current_compiler_id()
{
#if defined(__apple_build_version__)
    return std::string("apple-clang ") + __clang_version__;
#elif defined(__clang__)
    return std::string("clang ") + __clang_version__;
#elif defined(__GNUC__)
    return std::string("gcc ") + std::to_string(__GNUC__) + "." +
           std::to_string(__GNUC_MINOR__) + "." +
           std::to_string(__GNUC_PATCHLEVEL__);
#elif defined(_MSC_VER)
    return std::string("msvc ") + std::to_string(_MSC_VER);
#else
    return "unknown";
#endif
}

std::string current_stdlib_id()
{
#if defined(_LIBCPP_VERSION)
    return std::string("libc++ ") + std::to_string(_LIBCPP_VERSION);
#elif defined(__GLIBCXX__)
    return std::string("libstdc++ ") + std::to_string(__GLIBCXX__);
#elif defined(_MSVC_STL_VERSION)
    return std::string("msvc-stl ") + std::to_string(_MSVC_STL_VERSION);
#else
    return "unknown";
#endif
}

std::string current_package_version()
{
    Rcpp::Environment utils = Rcpp::Environment::namespace_env("utils");
    Rcpp::Function pkg_ver = utils["packageVersion"];
    Rcpp::Environment base = Rcpp::Environment::base_env();
    Rcpp::Function as_char = base["as.character"];
    return Rcpp::as<std::string>(as_char(pkg_ver("moire")));
}

std::string format_window(int window_size)
{
    return window_size > 0 ? std::to_string(window_size) : "NA";
}

std::string read_optional_run_id(const Rcpp::List &list)
{
    if (!list.containsElementNamed("run_id"))
    {
        return {};
    }
    SEXP raw = list["run_id"];
    if (Rf_isNull(raw) || TYPEOF(raw) != STRSXP || Rf_length(raw) != 1 ||
        STRING_ELT(raw, 0) == NA_STRING)
    {
        return {};
    }
    return Rcpp::as<std::string>(raw);
}

int parse_nonneg_int_arg(SEXP x, const char *name)
{
    if (Rf_isNull(x) || Rf_length(x) != 1)
    {
        Rcpp::stop("`%s` must be a single non-negative integer", name);
    }
    switch (TYPEOF(x))
    {
        case INTSXP:
        {
            const int v = INTEGER(x)[0];
            if (v == NA_INTEGER || v < 0)
            {
                Rcpp::stop("`%s` must be a single non-negative integer", name);
            }
            return v;
        }
        case REALSXP:
        {
            const double v = REAL(x)[0];
            if (!std::isfinite(v) || v < 0.0 || std::floor(v) != v ||
                v > static_cast<double>(std::numeric_limits<int>::max()))
            {
                Rcpp::stop("`%s` must be a single non-negative integer", name);
            }
            return static_cast<int>(v);
        }
        default:
            Rcpp::stop("`%s` must be a single non-negative integer", name);
    }
}

SEXP require_ckpt_field(const Rcpp::List &ckpt, const char *name)
{
    if (!ckpt.containsElementNamed(name))
    {
        Rcpp::stop("checkpoint is missing required field `%s`", name);
    }
    SEXP val = ckpt[name];
    if (Rf_isNull(val))
    {
        Rcpp::stop("checkpoint field `%s` must not be NULL", name);
    }
    return val;
}

int read_ckpt_int(const Rcpp::List &ckpt, const char *name)
{
    SEXP val = require_ckpt_field(ckpt, name);
    if (Rf_length(val) != 1)
    {
        Rcpp::stop("checkpoint field `%s` must be a single integer", name);
    }
    switch (TYPEOF(val))
    {
        case INTSXP:
        {
            const int v = INTEGER(val)[0];
            if (v == NA_INTEGER)
            {
                Rcpp::stop("checkpoint field `%s` must not be NA", name);
            }
            return v;
        }
        case REALSXP:
        {
            const double v = REAL(val)[0];
            if (!std::isfinite(v) || std::floor(v) != v ||
                v < static_cast<double>(std::numeric_limits<int>::min() + 1) ||
                v > static_cast<double>(std::numeric_limits<int>::max()))
            {
                Rcpp::stop("checkpoint field `%s` must be a single integer",
                           name);
            }
            return static_cast<int>(v);
        }
        default:
            Rcpp::stop("checkpoint field `%s` must be a single integer", name);
    }
}

std::string read_ckpt_string(const Rcpp::List &ckpt, const char *name)
{
    SEXP val = require_ckpt_field(ckpt, name);
    if (TYPEOF(val) != STRSXP || Rf_length(val) != 1 ||
        STRING_ELT(val, 0) == NA_STRING)
    {
        Rcpp::stop("checkpoint field `%s` must be a single string", name);
    }
    return Rcpp::as<std::string>(val);
}

bool read_ckpt_bool(const Rcpp::List &ckpt, const char *name)
{
    SEXP val = require_ckpt_field(ckpt, name);
    if (TYPEOF(val) != LGLSXP || Rf_length(val) != 1 ||
        LOGICAL(val)[0] == NA_LOGICAL)
    {
        Rcpp::stop("checkpoint field `%s` must be a single logical", name);
    }
    return LOGICAL(val)[0] != 0;
}

Rcpp::NumericVector read_ckpt_doubles(const Rcpp::List &ckpt, const char *name,
                                      std::size_t expected_len)
{
    SEXP val = require_ckpt_field(ckpt, name);
    if (TYPEOF(val) != REALSXP)
    {
        Rcpp::stop("checkpoint field `%s` must be a double vector", name);
    }
    Rcpp::NumericVector out(val);
    if (static_cast<std::size_t>(out.size()) != expected_len)
    {
        Rcpp::stop(
            "checkpoint field `%s` has length %d (expected %zu)", name,
            static_cast<int>(out.size()), expected_len);
    }
    return out;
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

int MCMCDriver::parse_window_arg(SEXP window)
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

int MCMCDriver::parse_interrupt_after_arg(const Rcpp::List &args)
{
    if (!args.containsElementNamed("interrupt_after"))
    {
        return -1;
    }
    SEXP raw = args["interrupt_after"];
    if (Rf_isNull(raw))
    {
        return -1;
    }
    if (Rf_length(raw) == 1)
    {
        switch (TYPEOF(raw))
        {
            case LGLSXP:
                if (LOGICAL(raw)[0] == NA_LOGICAL)
                {
                    return -1;
                }
                break;
            case INTSXP:
                if (INTEGER(raw)[0] == NA_INTEGER)
                {
                    return -1;
                }
                break;
            case REALSXP:
                if (ISNA(REAL(raw)[0]))
                {
                    return -1;
                }
                break;
            default:
                break;
        }
    }
    return parse_nonneg_int_arg(raw, "interrupt_after");
}

MCMCDriver::MCMCDriver(const Rcpp::List &args, int window_size, SinkMode sink)
    : params_(args),
      genotyping_data_(args),
      data_generation_(GenotypingData::generation()),
      window_size_(window_size),
      sink_(sink),
      input_sha256_(input_sha256(args)),
      run_id_(read_optional_run_id(args)),
      mcmc_(std::make_unique<MCMC>(genotyping_data_, params_)),
      samples_target_(params_.samples),
      interrupt_after_(parse_interrupt_after_arg(args)),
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
                       int window_size, SinkMode sink, int interrupt_after)
    : params_(std::move(params)),
      genotyping_data_(std::move(genotyping_data)),
      data_generation_(GenotypingData::generation()),
      window_size_(window_size),
      sink_(sink),
      mcmc_(std::make_unique<MCMC>(genotyping_data_, params_)),
      samples_target_(params_.samples),
      interrupt_after_(interrupt_after),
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
                       int window_size, SinkMode sink, std::string input_sha256,
                       std::string run_id, int interrupt_after, LoadMode)
    : params_(std::move(params)),
      genotyping_data_(std::move(genotyping_data)),
      data_generation_(GenotypingData::generation()),
      window_size_(window_size),
      sink_(sink),
      input_sha256_(std::move(input_sha256)),
      run_id_(std::move(run_id)),
      mcmc_(MCMC::for_load(genotyping_data_, params_)),
      samples_target_(params_.samples),
      interrupt_after_(interrupt_after),
      start_time_(std::chrono::steady_clock::now())
{
    if (sink_ == SinkMode::Window)
    {
        window_buffer_ =
            std::make_unique<WindowBuffer>(params_, genotyping_data_);
        mcmc_->set_window_buffer(window_buffer_.get());
    }
}

std::unique_ptr<MCMCDriver> MCMCDriver::restore(const Rcpp::List &args,
                                                const Rcpp::List &checkpoint,
                                                int window_size, SinkMode sink)
{
    const int format_version = read_ckpt_int(checkpoint, "format_version");
    if (format_version != kCheckpointFormatVersion)
    {
        Rcpp::stop(
            "checkpoint format_version (%d) is not supported (expected %d)",
            format_version, kCheckpointFormatVersion);
    }

    const std::string ckpt_pkg = read_ckpt_string(checkpoint, "package_version");
    const std::string cur_pkg = current_package_version();
    if (ckpt_pkg != cur_pkg)
    {
        Rcpp::stop(
            "checkpoint package_version ('%s') does not match current "
            "package_version ('%s')",
            ckpt_pkg.c_str(), cur_pkg.c_str());
    }

    const std::string ckpt_compiler =
        read_ckpt_string(checkpoint, "compiler_id");
    const std::string cur_compiler = current_compiler_id();
    if (ckpt_compiler != cur_compiler)
    {
        Rcpp::stop(
            "checkpoint compiler_id ('%s') does not match current build ('%s')",
            ckpt_compiler.c_str(), cur_compiler.c_str());
    }

    const std::string ckpt_stdlib = read_ckpt_string(checkpoint, "stdlib_id");
    const std::string cur_stdlib = current_stdlib_id();
    if (ckpt_stdlib != cur_stdlib)
    {
        Rcpp::stop(
            "checkpoint stdlib_id ('%s') does not match current build ('%s')",
            ckpt_stdlib.c_str(), cur_stdlib.c_str());
    }

    if (!checkpoint.containsElementNamed("window"))
    {
        Rcpp::stop("checkpoint is missing required field `window`");
    }
    const int ckpt_window = parse_window_arg(checkpoint["window"]);
    if (ckpt_window != window_size)
    {
        Rcpp::stop(
            "checkpoint window (%s) does not match requested window (%s)",
            format_window(ckpt_window).c_str(),
            format_window(window_size).c_str());
    }

    const std::string ckpt_sha = read_ckpt_string(checkpoint, "input_sha256");
    const std::string actual_sha = input_sha256(args);
    if (ckpt_sha != actual_sha)
    {
        Rcpp::stop(
            "checkpoint input_sha256 ('%s') does not match input data ('%s')",
            ckpt_sha.c_str(), actual_sha.c_str());
    }

    const int sweeps_done = read_ckpt_int(checkpoint, "sweeps_done");
    const int burnin_done = read_ckpt_int(checkpoint, "burnin_done");
    const int samples_done = read_ckpt_int(checkpoint, "samples_done");
    const int samples_target = read_ckpt_int(checkpoint, "samples_target");
    const int last_closed_window =
        read_ckpt_int(checkpoint, "last_closed_window");
    const bool burn_in_ended = read_ckpt_bool(checkpoint, "burn_in_ended");

    if (burnin_done < 0 || samples_done < 0 || samples_target < 0 ||
        samples_done > samples_target ||
        sweeps_done != burnin_done + samples_done || last_closed_window < -1)
    {
        Rcpp::stop("checkpoint sweep counters are inconsistent");
    }

    const int num_tempered_chains =
        read_ckpt_int(checkpoint, "num_tempered_chains");
    const int num_samples = read_ckpt_int(checkpoint, "num_samples");
    const int num_loci = read_ckpt_int(checkpoint, "num_loci");
    const int num_populations = read_ckpt_int(checkpoint, "num_populations");

    if (num_tempered_chains < 1 || num_samples < 0 || num_loci < 0 ||
        num_populations < 1)
    {
        Rcpp::stop("checkpoint dimensions are invalid");
    }

    const Rcpp::NumericVector check_llik = read_ckpt_doubles(
        checkpoint, "check_llik", static_cast<std::size_t>(num_tempered_chains));
    const Rcpp::NumericVector check_prior = read_ckpt_doubles(
        checkpoint, "check_prior",
        static_cast<std::size_t>(num_tempered_chains));

    SEXP raw_state = require_ckpt_field(checkpoint, "state");
    if (TYPEOF(raw_state) != VECSXP)
    {
        Rcpp::stop("checkpoint field `state` must be a list");
    }
    Rcpp::List state(raw_state);

    Parameters params(args);
    if (num_tempered_chains != static_cast<int>(params.pt_chains.size()))
    {
        Rcpp::stop(
            "checkpoint num_tempered_chains (%d) does not match args (%zu)",
            num_tempered_chains, params.pt_chains.size());
    }
    if (num_populations != params.num_populations)
    {
        Rcpp::stop("checkpoint num_populations (%d) does not match args (%d)",
                   num_populations, params.num_populations);
    }
    if (burnin_done > params.burnin)
    {
        Rcpp::stop(
            "checkpoint burnin_done (%d) exceeds args burnin (%d)",
            burnin_done, params.burnin);
    }
    if (burn_in_ended && burnin_done != params.burnin)
    {
        Rcpp::stop(
            "checkpoint has burn_in_ended = TRUE with burnin_done (%d) != "
            "args burnin (%d)",
            burnin_done, params.burnin);
    }
    if (!burn_in_ended && samples_done > 0)
    {
        Rcpp::stop(
            "checkpoint has burn_in_ended = FALSE with samples_done (%d) > 0",
            samples_done);
    }
    if (!burn_in_ended && params.burnin > 0 && burnin_done >= params.burnin)
    {
        Rcpp::stop(
            "checkpoint has burn_in_ended = FALSE with burnin_done (%d) >= "
            "args burnin (%d)",
            burnin_done, params.burnin);
    }

    Rcpp::List data_list(args["data"]);
    const int actual_loci = static_cast<int>(data_list.size());
    const int actual_samples =
        actual_loci > 0 ? static_cast<int>(Rcpp::List(data_list[0]).size()) : 0;
    if (num_loci != actual_loci)
    {
        Rcpp::stop("checkpoint num_loci (%d) does not match input data (%d)",
                   num_loci, actual_loci);
    }
    if (num_samples != actual_samples)
    {
        Rcpp::stop("checkpoint num_samples (%d) does not match input data (%d)",
                   num_samples, actual_samples);
    }

    GenotypingData genotyping_data(args);
    std::string run_id = read_optional_run_id(checkpoint);
    if (run_id.empty())
    {
        run_id = read_optional_run_id(args);
    }

    const int interrupt_after = parse_interrupt_after_arg(args);
    std::unique_ptr<MCMCDriver> driver(new MCMCDriver(
        std::move(params), std::move(genotyping_data), window_size, sink,
        actual_sha, std::move(run_id), interrupt_after, LoadMode{}));

    driver->mcmc_->load_state(state);

    for (std::size_t i = 0; i < driver->mcmc_->chains.size(); ++i)
    {
        const double got_llik = driver->mcmc_->chains[i].llik;
        const double want_llik = check_llik[static_cast<R_xlen_t>(i)];
        if (!(got_llik == want_llik))
        {
            Rcpp::stop(
                "checkpoint check_llik mismatch on tempered chain %zu "
                "(expected %.17g, rebuilt %.17g)",
                i, want_llik, got_llik);
        }
        const double got_prior = driver->mcmc_->chains[i].prior;
        const double want_prior = check_prior[static_cast<R_xlen_t>(i)];
        if (!(got_prior == want_prior))
        {
            Rcpp::stop(
                "checkpoint check_prior mismatch on tempered chain %zu "
                "(expected %.17g, rebuilt %.17g)",
                i, want_prior, got_prior);
        }
    }

    driver->burnin_done_ = burnin_done;
    driver->samples_done_ = samples_done;
    driver->samples_target_ = samples_target;
    driver->next_window_ = last_closed_window + 1;
    driver->burn_in_ended_ = burn_in_ended;
    driver->max_runtime_reached_ = false;
    driver->done_ = (burnin_done >= driver->params_.burnin &&
                     samples_done >= samples_target);
    return driver;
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

void MCMCDriver::check_interrupt() const
{
    if (interrupt_after_ >= 0 && driver_sweeps_done_ >= interrupt_after_)
    {
        throw Rcpp::internal::InterruptedException();
    }
    Rcpp::checkUserInterrupt();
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

    MCMC::PoolSession pool_session(*mcmc_);
    const auto step_start = std::chrono::steady_clock::now();
    const int start_total = burnin_done_ + samples_done_;

    const bool in_burnin = (burnin_done_ < params_.burnin);
    int sweeps_in_window = 0;
    bool hit_max_runtime = false;
    bool hit_interrupt = false;

    if (window_buffer_ != nullptr)
    {
        window_buffer_->begin_window(*mcmc_);
        if (!burn_in_ended_ && params_.burnin == 0)
        {
            window_buffer_->emit_burn_in_ended(*mcmc_, 0);
        }
    }

    auto run_sweeps = [&]() {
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
                check_interrupt();
                mcmc_->burnin(burnin_done_);
                ++burnin_done_;
                ++driver_sweeps_done_;
                ++sweeps_in_window;
                if (on_sweep)
                {
                    on_sweep(false, burnin_done_);
                }
            }
        }
        else
        {
            const int target =
                next_window_target(samples_done_, samples_target_);
            while (samples_done_ < target)
            {
                if (max_runtime_exceeded())
                {
                    hit_max_runtime = true;
                    break;
                }
                check_interrupt();
                mcmc_->sample(samples_done_);
                ++samples_done_;
                ++driver_sweeps_done_;
                ++sweeps_in_window;
                if (on_sweep)
                {
                    on_sweep(true, samples_done_);
                }
            }
        }
    };

    if (sink_ == SinkMode::Window)
    {
        try
        {
            run_sweeps();
        }
        catch (const Rcpp::internal::InterruptedException &)
        {
            hit_interrupt = true;
        }
    }
    else
    {
        run_sweeps();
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

    // Canonicalize unconditionally at the end of every closed Window (full or
    // partial, both sinks) whenever a Window size is active, so checkpoints
    // always observe post-canonicalize double llik/prior and live vs. resumed
    // runs take the exact same cache-rebuild path.
    if (has_window())
    {
        mcmc_->canonicalize();
    }

    StepReport report;
    report.window = next_window_++;
    report.phase = in_burnin ? "burn_in" : "sampling";
    report.first_iteration =
        sweeps_in_window > 0 ? (start_total + 1) : start_total;
    report.last_iteration = end_total;
    report.sweeps = sweeps_in_window;
    report.burn_in_ended = burn_in_just_ended;

    if (hit_interrupt)
    {
        done_ = true;
        report.status = "interrupted";
        report.done = true;
    }
    else if (hit_max_runtime)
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

Rcpp::List MCMCDriver::checkpoint() const
{
    check_data_generation();

    const std::size_t n_chains = mcmc_->chains.size();
    Rcpp::NumericVector check_llik(n_chains);
    Rcpp::NumericVector check_prior(n_chains);
    for (std::size_t i = 0; i < n_chains; ++i)
    {
        check_llik[static_cast<R_xlen_t>(i)] = mcmc_->chains[i].llik;
        check_prior[static_cast<R_xlen_t>(i)] = mcmc_->chains[i].prior;
    }

    Rcpp::IntegerVector win_val =
        has_window() ? Rcpp::IntegerVector::create(window_size_)
                     : Rcpp::IntegerVector::create(NA_INTEGER);

    Rcpp::List out(20);
    Rcpp::CharacterVector names(20);
    int idx = 0;
    auto add = [&](const char *name, SEXP val) {
        names[idx] = name;
        out[idx] = val;
        ++idx;
    };

    add("format_version", Rcpp::wrap(kCheckpointFormatVersion));
    add("run_id", Rcpp::wrap(run_id_));
    add("input_sha256", Rcpp::wrap(input_sha256_));
    add("package_version", Rcpp::wrap(current_package_version()));
    add("compiler_id", Rcpp::wrap(current_compiler_id()));
    add("stdlib_id", Rcpp::wrap(current_stdlib_id()));
    add("window", win_val);
    add("sweeps_done", Rcpp::wrap(burnin_done_ + samples_done_));
    add("burnin_done", Rcpp::wrap(burnin_done_));
    add("samples_done", Rcpp::wrap(samples_done_));
    add("samples_target", Rcpp::wrap(samples_target_));
    add("last_closed_window", Rcpp::wrap(next_window_ - 1));
    add("burn_in_ended", Rcpp::wrap(burn_in_ended_));
    add("num_tempered_chains", Rcpp::wrap(static_cast<int>(n_chains)));
    add("num_samples",
        Rcpp::wrap(static_cast<int>(genotyping_data_.num_samples)));
    add("num_loci", Rcpp::wrap(static_cast<int>(genotyping_data_.num_loci)));
    add("num_populations", Rcpp::wrap(params_.num_populations));
    add("check_llik", check_llik);
    add("check_prior", check_prior);
    add("state", mcmc_->save_state());
    out.names() = names;
    return out;
}

void MCMCDriver::extend(int new_samples_target)
{
    check_data_generation();
    if (new_samples_target < samples_target_)
    {
        Rcpp::stop(
            "mcmc_driver_extend(): target samples (%d) is smaller than "
            "current target (%d)",
            new_samples_target, samples_target_);
    }
    samples_target_ = new_samples_target;
    if (samples_done_ < samples_target_ || burnin_done_ < params_.burnin)
    {
        done_ = false;
        max_runtime_reached_ = false;
    }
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
    const int window_size = MCMCDriver::parse_window_arg(window);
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
Rcpp::List mcmc_driver_checkpoint(SEXP driver)
{
    return require_driver(driver).checkpoint();
}

// [[Rcpp::export]]
Rcpp::List mcmc_driver_restore(Rcpp::List args, Rcpp::List checkpoint,
                               SEXP window = R_NilValue,
                               std::string sink = "accumulate")
{
    const int window_size = MCMCDriver::parse_window_arg(window);
    const MCMCDriver::SinkMode sink_mode = parse_sink_arg(sink);

    auto driver = MCMCDriver::restore(args, checkpoint, window_size, sink_mode);
    Rcpp::XPtr<MCMCDriver> xptr(driver.release(), true, driver_xptr_tag());
    return Rcpp::List::create(Rcpp::Named("driver") = xptr);
}

// [[Rcpp::export]]
void mcmc_driver_extend(SEXP driver, SEXP samples)
{
    const int target = parse_nonneg_int_arg(samples, "samples");
    require_driver(driver).extend(target);
}

// [[Rcpp::export]]
Rcpp::List mcmc_driver_result(SEXP driver)
{
    return require_driver(driver).result();
}
