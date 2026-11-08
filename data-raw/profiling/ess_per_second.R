# Effective draws per CPU second, build against build: one chain per seed
# on Namibia (namibia_data), K = 1, timed by the process's user time, with
# the effective sample size (coda) of the mean COI, the log-likelihood, 30
# allele frequencies (the commonest allele and a rare one at each of 15
# loci) and 30 samples' effective COI. A faster sweep that mixes worse
# shows here and not in cpu_per_sweep.R. Run from the package root:
#
#   Rscript data-raw/profiling/ess_per_second.R <lib> [<lib> ...] \
#     [--n=2585] [--burnin=1000] [--draws=2000] [--seeds=2]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) as.integer(sub(".*=", "", hit)) else default
}
libs <- grep("^--", args, value = TRUE, invert = TRUE)
n <- opt("n", 2585L); burnin <- opt("burnin", 1000L)
draws <- opt("draws", 2000L); seeds <- opt("seeds", 2L)

if (length(libs) >= 1 && libs[1] == "run") {
  suppressMessages(library(moire, lib.loc = libs[2]))
  seed <- as.integer(libs[3])
  long <- as.data.frame(moire::namibia_data)
  ids <- unique(long$sample_id)
  set.seed(1)
  ids <- sample(ids, min(n, length(ids)))
  data <- load_long_form_data(long[long$sample_id %in% ids,
                                   c("sample_id", "locus", "allele")])
  t <- system.time(fit <- run_mcmc(data, burnin = burnin,
                                   samples_per_chain = draws, pt_chains = 1,
                                   verbose = FALSE, seed = seed))
  chain <- fit$chains[[1]]
  freqs <- chain$allele_freqs[[1]]
  set.seed(2)
  loci <- sample(seq_along(freqs), min(15, length(freqs)))
  freq_series <- do.call(cbind, lapply(loci, function(l) {
    m <- do.call(rbind, freqs[[l]])
    o <- order(colMeans(m))
    m[, c(o[length(o)], o[max(1, length(o) - 3)]), drop = FALSE]
  }))
  set.seed(3)
  picked <- sample(length(chain$coi), 30)
  ecoi <- sapply(picked, function(i) {
    1 + (chain$coi[[i]] - 1) * (1 - chain$relatedness[[i]])
  })
  ess <- function(x) {
    x <- as.matrix(x)
    apply(x, 2, function(v) if (var(v) > 0) coda::effectiveSize(v) else NA)
  }
  saveRDS(list(
    seconds = t[["user.self"]],
    mean_coi = ess(unlist(chain$mean_coi)),
    llik = ess(chain$llik_sample),
    freqs = ess(freq_series),
    ecoi = ess(ecoi)
  ), libs[4])
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
jobs <- expand.grid(lib = libs, seed = seq_len(seeds), stringsAsFactors = FALSE)
jobs$file <- vapply(seq_len(nrow(jobs)), function(i) tempfile(fileext = ".rds"), "")
for (i in seq_len(nrow(jobs))) {
  system2("Rscript", c(script, "run", jobs$lib[i], jobs$seed[i], jobs$file[i],
                       paste0("--n=", n), paste0("--burnin=", burnin),
                       paste0("--draws=", draws)), wait = FALSE)
}
while (!all(file.exists(jobs$file))) Sys.sleep(5)
Sys.sleep(2)
res <- lapply(jobs$file, readRDS)
for (lib in libs) {
  r <- res[jobs$lib == lib]
  secs <- mean(vapply(r, `[[`, numeric(1), "seconds"))
  per_sec <- function(field) {
    median(unlist(lapply(r, function(x) x[[field]])), na.rm = TRUE) / secs
  }
  cat(sprintf("%s\n  %.0f s per chain; median ESS per CPU second: mean COI %.3f, log-lik %.3f, frequencies %.3f, eCOI %.3f\n",
              lib, secs, per_sec("mean_coi"), per_sec("llik"), per_sec("freqs"),
              per_sec("ecoi")))
  cat(sprintf("  median ESS: mean COI %.0f, log-lik %.0f, frequencies %.0f, eCOI %.0f\n",
              median(unlist(lapply(r, `[[`, "mean_coi")), na.rm = TRUE),
              median(unlist(lapply(r, `[[`, "llik")), na.rm = TRUE),
              median(unlist(lapply(r, `[[`, "freqs")), na.rm = TRUE),
              median(unlist(lapply(r, `[[`, "ecoi")), na.rm = TRUE)))
}
