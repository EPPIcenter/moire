# The read-count term against spurious calls that clear the floor (model
# review, A1 and A2, design/specs/model-review.md). simulate_data() gives
# a spurious allele a read share of order 1e-4, so it almost never clears
# the floor and the count-against-binary comparison (make_figures.R) never
# meets one. Real amplicon data do: contamination and index hopping put a
# few percent of reads on an allele the host does not carry. Here, after
# simulating reads, a fraction SPURIOUS of the observed (sample, locus)
# pairs gain one allele the host does not carry, with a read fraction
# log-uniform between the reporting floor and 10%, the depth grown to hold
# it. Each data set is fitted by the count model of every library named on
# the command line, and each sample's posterior mean effective COI and COI
# are compared with the truth.
#
#   Rscript data-raw/count_vs_binary/spurious_calls.R <out.rds> <label>=<lib>
#
# One library per run: a package cannot be swapped inside one R process,
# and the forked workers inherit the parent's. Run once per library into
# separate files and bind them; the simulator and seeds are the same, so
# the data sets are too.
#
# REPS (default 4) data sets, SPURIOUS (default 0.05), CORES (default 8).
# Each data set is also fitted without the added calls, as the reference.

args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
if (length(args) != 2L) stop("give one <label>=<lib>")
libs <- strsplit(args[-1], "=", fixed = TRUE)
libs <- stats::setNames(vapply(libs, `[`, "", 2), vapply(libs, `[`, "", 1))
reps <- as.integer(Sys.getenv("REPS", "4"))
spurious_rate <- as.numeric(Sys.getenv("SPURIOUS", "0.05"))
cores <- as.integer(Sys.getenv("CORES", "8"))

N <- 100L
N_LOCI <- 50L
N_ALLELES <- 8L
BURN <- 1000L
SAMP <- 500L

simulate <- function(seed, lib) {
  suppressMessages(library(moire, lib.loc = lib))
  set.seed(seed)
  freqs <- moire::simulate_f_model_freqs(
    num_loci = N_LOCI, num_alleles = N_ALLELES, drift = 0.1, num_populations = 1
  )
  moire::simulate_data(
    coi_rate = 2, num_samples = N, epsilon_pos = 0.005, epsilon_neg = 0.1,
    allele_freqs = freqs,
    internal_relatedness_alpha = 2, internal_relatedness_beta = 1.6,
    within_host_evenness = 0.6, read_depth = c(150, 8000),
    detection_floor = 0.01, detection_reads = 20
  )
}

add_spurious <- function(sim, rate, seed) {
  set.seed(seed + 1000L)
  added <- 0L
  for (l in seq_along(sim$data)) {
    for (i in seq_along(sim$data[[l]])) {
      y <- sim$read_counts[[l]][[i]]
      d <- sum(y)
      absent <- which(y == 0 & sim$true_genotypes[[l]][[i]] == 0)
      if (d == 0 || !length(absent) || stats::runif(1) >= rate) next
      tau <- max(0.01, 19.5 / d)
      if (tau >= 0.1) next
      frac <- exp(stats::runif(1, log(tau), log(0.1)))
      # Reads r with r / (d + r) = frac.
      r <- ceiling(frac * d / (1 - frac))
      a <- absent[sample.int(length(absent), 1L)]
      y[a] <- r
      sim$read_counts[[l]][[i]] <- y
      sim$depth[l, i] <- sum(y)
      sim$data[[l]][[i]] <- as.integer(y > 0)
      added <- added + 1L
    }
  }
  attr(sim, "added") <- added
  sim
}

true_ecoi <- function(sim) {
  # The truth's effective COI: 1 + (m - 1)(1 - r).
  1 + (sim$sample_cois - 1) * (1 - sim$sample_relatedness)
}

fit_one <- function(job) {
  suppressMessages(library(moire, lib.loc = job$lib))
  fit <- moire::run_mcmc(
    job$sim, is_missing = job$sim$is_missing, burnin = BURN,
    samples_per_chain = SAMP, thin = 1, verbose = FALSE, seed = job$seed,
    pt_chains = 1
  )
  coi <- moire::summarize_coi(fit)
  ecoi <- moire::summarize_effective_coi(fit)
  data.frame(
    rep = job$rep, data = job$data, lib = job$label, sample = seq_len(N),
    coi_true = job$sim$sample_cois, ecoi_true = true_ecoi(job$sim),
    coi_mean = coi$post_coi_mean, ecoi_mean = ecoi$post_effective_coi_mean
  )
}

jobs <- list()
for (rep in seq_len(reps)) {
  sim <- simulate(rep, libs[[1]])
  spur <- add_spurious(sim, spurious_rate, rep)
  cat(sprintf("rep %d: %d spurious calls added\n", rep, attr(spur, "added")))
  for (label in names(libs)) {
    jobs[[length(jobs) + 1L]] <- list(rep = rep, data = "clean", label = label,
                                      lib = libs[[label]], sim = sim, seed = rep)
    jobs[[length(jobs) + 1L]] <- list(rep = rep, data = "spurious", label = label,
                                      lib = libs[[label]], sim = spur, seed = rep)
  }
}
started <- Sys.time()
res <- do.call(rbind, parallel::mclapply(jobs, fit_one, mc.cores = cores,
                                         mc.preschedule = FALSE))
cat(sprintf("%d fits, %.1f minutes\n", length(jobs),
            as.numeric(difftime(Sys.time(), started, units = "mins"))))
res$ecoi_err <- res$ecoi_mean - res$ecoi_true
res$coi_err <- res$coi_mean - res$coi_true
summary_table <- stats::aggregate(
  cbind(ecoi_err, coi_err) ~ data + lib, res,
  function(x) c(mean = mean(x), median = stats::median(x), rmse = sqrt(mean(x^2)))
)
print(summary_table, digits = 3)
saveRDS(res, out)
