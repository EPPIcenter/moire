# Two builds that should sample the same posterior: long chains of each on
# one simulated data set (60 polyclonal samples, 8 loci of 6 alleles, so
# that latent genotypes of several alleles are common), several seeds per
# build, then each allele frequency's and the mean COI's posterior mean
# compared between builds against batch-means standard errors. For changes
# that keep the target but not the chain (how a move proposes, accepts or
# orders its updates, or rounding-level changes to the likelihood), which
# neither bit identity nor a prior-only run can check. Run from the
# package root:
#
#   Rscript data-raw/profiling/same_posterior.R <lib_a> <lib_b> [--sweeps=20000] [--seeds=4]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) as.integer(sub(".*=", "", hit)) else default
}
libs <- grep("^--", args, value = TRUE, invert = TRUE)
sweeps <- opt("sweeps", 20000L)
seeds <- opt("seeds", 4L)

if (length(libs) >= 1 && libs[1] == "run") {
  suppressMessages(library(moire, lib.loc = libs[2]))
  set.seed(11)
  sim <- simulate_data(
    coi_rate = 2.5, num_samples = 60,
    locus_freq_alphas = replicate(8, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05
  )
  fit <- run_mcmc(sim, is_missing = sim$is_missing, verbose = FALSE,
                  burnin = 2000, samples_per_chain = sweeps, thin = 5,
                  pt_chains = 1, max_coi = 12, seed = as.integer(libs[3]))
  chain <- fit$chains[[1]]
  freqs <- do.call(cbind, lapply(chain$allele_freqs[[1]], function(l) {
    do.call(rbind, l)
  }))
  colnames(freqs) <- paste0("freq_", seq_len(ncol(freqs)))
  saveRDS(list(freqs = freqs, mean_coi = unlist(chain$mean_coi)), libs[4])
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
jobs <- expand.grid(lib = libs, seed = seq_len(seeds), stringsAsFactors = FALSE)
jobs$file <- vapply(seq_len(nrow(jobs)), function(i) tempfile(fileext = ".rds"), "")
for (i in seq_len(nrow(jobs))) {
  system2("Rscript", c(script, "run", jobs$lib[i], jobs$seed[i], jobs$file[i],
                       paste0("--sweeps=", sweeps)), wait = FALSE)
}
while (!all(file.exists(jobs$file))) Sys.sleep(5)
Sys.sleep(2)
res <- lapply(jobs$file, readRDS)

# Per build: the mean over its chains, and its standard error from batch
# means within each chain, pooled over chains.
summarise <- function(lib) {
  r <- res[jobs$lib == lib]
  series <- lapply(r, function(x) cbind(x$freqs, mean_coi = x$mean_coi))
  batch_means <- do.call(rbind, lapply(series, function(s) {
    b <- cut(seq_len(nrow(s)), 20)
    apply(s, 2, function(col) tapply(col, b, mean))
  }))
  list(mean = colMeans(batch_means),
       se = apply(batch_means, 2, sd) / sqrt(nrow(batch_means)))
}
a <- summarise(libs[1])
b <- summarise(libs[2])
z <- (b$mean - a$mean) / sqrt(a$se^2 + b$se^2)
cat(sprintf("%d quantities; |z| > 2: %d, > 3: %d; largest |z| %.2f (%s)\n",
            length(z), sum(abs(z) > 2), sum(abs(z) > 3), max(abs(z)),
            names(z)[which.max(abs(z))]))
cat(sprintf("mean COI: %.3f vs %.3f (z %.2f)\n", a$mean[["mean_coi"]],
            b$mean[["mean_coi"]], z[["mean_coi"]]))
