# Does parallel tempering change what a fit concludes? One case, one arm:
# four independent chains, either single (pt_chains = 1) or tempered (an
# adapted ladder of MOIRE_CHECK_REPLICAS replicas, default 32). The
# summaries are saved; compare.R sets the two arms of a case side by side.
#
#   Rscript data-raw/pt_necessity/run.R <lib> <case> <single|pt> <out.rds>
#
# <lib> is the library holding the moire build to test. Cases:
#   demo             the shipped simulated_data, 100 samples, K = 1
#   namibia_hf       Nyangana DH (336 samples), K = 1, as the vignette fits
#                    each health facility
#   namibia_zambezi  the Zambezi region (457 samples), num_populations = 4
#   k3               simulated, 3 populations x 50 samples,
#                    num_populations = 6
#   co               simulated co-transmission, 100 samples,
#                    co_transmission = TRUE
# MOIRE_CHECK_SWEEPS sets burn-in and samples (default 2000 each).

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
case <- match.arg(args[2], c("demo", "namibia_hf", "namibia_zambezi", "k3", "co"))
arm <- match.arg(args[3], c("single", "pt"))
out <- args[4]
suppressMessages(library(moire, lib.loc = lib))

sweeps <- as.integer(Sys.getenv("MOIRE_CHECK_SWEEPS", "2000"))
replicas <- as.integer(Sys.getenv("MOIRE_CHECK_REPLICAS", "32"))

namibia <- function(column, value) {
  load_long_form_data(
    moire::namibia_data[moire::namibia_data[[column]] == value,
                        c("sample_id", "locus", "allele")]
  )
}

simulated_k3 <- function() {
  set.seed(31)
  freqs <- simulate_f_model_freqs(
    num_loci = 24, num_alleles = 6, drift = 0.1, num_populations = 3
  )
  pops <- lapply(seq_along(freqs), function(k) {
    simulate_data(
      coi_rate = 2.5, num_samples = 50, epsilon_pos = 0.005,
      epsilon_neg = 0.1, allele_freqs = freqs[[k]],
      internal_relatedness_alpha = 0.1, internal_relatedness_beta = 1,
      sample_ids = paste0("P", k, "_", seq_len(50))
    )
  })
  do.call(combine_simulated_data, pops)
}

simulated_co <- function() {
  set.seed(32)
  simulate_data(
    coi_rate = 2.5, num_samples = 100,
    locus_freq_alphas = replicate(24, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3
  )
}

spec <- switch(case,
  demo = list(data = moire::simulated_data, options = list()),
  namibia_hf = list(data = namibia("HealthFacility", "Nyangana DH"), options = list()),
  namibia_zambezi = list(data = namibia("Region", "Zambezi"),
                         options = list(num_populations = 4)),
  k3 = list(data = simulated_k3(), options = list(num_populations = 6)),
  co = list(data = simulated_co(), options = list(co_transmission = TRUE))
)

tempering <- if (arm == "single") {
  list(pt_chains = 1, num_cores = 4, pt_num_threads = 1)
} else {
  list(pt_chains = replicas, num_cores = 2, pt_num_threads = 6)
}

started <- Sys.time()
fit <- do.call(run_mcmc, c(
  list(spec$data, burnin = sweeps, samples_per_chain = sweeps,
       num_chains = 4, seed = 2026L, verbose = TRUE),
  tempering, spec$options
))
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))

flags <- check_fit(fit)
k <- fit$model$num_populations
swap <- if (arm == "pt") {
  sapply(fit$chains, function(chain) {
    acc <- chain$swap_acceptances / (sweeps / 2)
    c(median = median(acc), min = min(acc), barrier = sum(1 - acc))
  })
}

res <- list(
  case = case, arm = arm, lib = lib, sweeps = sweeps, minutes = minutes,
  replicas = if (arm == "pt") replicas else 1L,
  num_samples = length(spec$data$sample_ids),
  flags = flags,
  effective_coi = summarize_effective_coi(fit, merge_chains = FALSE),
  effective_coi_pooled = summarize_effective_coi(fit),
  parameters = summarize_fit(fit, merge_chains = FALSE)$parameters,
  membership = if (k > 1) summarize_population_membership(fit, merge_chains = FALSE),
  log_likelihood = lapply(fit$chains, `[[`, "llik_sample"),
  swap = swap
)
saveRDS(res, out)
cat(sprintf("%s %s: %.1f minutes, %d flags\n", case, arm, minutes, nrow(flags)))
