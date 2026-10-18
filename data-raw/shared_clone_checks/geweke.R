# Geweke's (2004) joint-distribution test of the clone-sharing and
# clone-family moves: successive-conditional chains (geweke_probe in
# src/chain_probe.cpp: a sweep given the data, then fresh data given the
# latent genotypes) against draws of family_calibration.R's prior
# simulator, on its setting (K = 1, 30 samples, 10 loci of 5 alleles, its
# priors). A sampler that keeps every conditional leaves the chain's draws
# of the state distributed as the prior, so each summary's mean must agree
# with the simulator's; a gap of several standard errors points at a move.
# The standard error of the chain means comes from the spread between
# chains (batch means), so use several long chains. Run from the package
# root:
#
#   Rscript data-raw/shared_clone_checks/geweke.R <lib> [chains] [sweeps] [families] [prior_draws] [out.rds]
#
# Defaults: 6 chains of 20000 sweeps after 2000 of burn-in, thinned by 10;
# families TRUE; 20000 simulator draws. On 2026-10-13, 8 chains of 200000
# sweeps with families matched the prior on every summary, |z| < 1.3.
# With [families] FALSE the sampler runs clone sharing alone; the simulator
# still copies family founders, which leaves each founder a table draw at
# the margin, so the means the test compares are unchanged. SEED_OFF in the
# environment shifts the chains' seeds (default 100), so that runs saved to
# [out.rds] can be pooled: the COI rate, and with it the clone counts, mix
# slowly in these chains, and 6 chains give a rough standard error.
# FAMILY_LAW=urn runs the sampler and the simulator under ADR-0016's urn
# (family_calibration.R's setting takes it), F in place of phi.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
chains <- if (length(a) >= 2) as.integer(a[2]) else 6L
sweeps <- if (length(a) >= 3) as.integer(a[3]) else 20000L
families <- if (length(a) >= 4) as.logical(a[4]) else TRUE
prior_draws <- if (length(a) >= 5) as.integer(a[5]) else 20000L
out <- if (length(a) >= 6) a[6] else NA
burn <- 2000L
thin <- 10L

# family_calibration.R's setting, prior and simulator, without running it.
source_calibration_setting <- function(lib) {
  exprs <- parse("data-raw/shared_clone_checks/family_calibration.R")
  stop_at <- which(vapply(exprs, function(e) {
    grepl("^if \\(prior_check\\)", deparse(e)[1])
  }, logical(1)))
  env <- globalenv()
  # family_calibration.R reads its own arguments into cores, out and the
  # like; keep this script's.
  own <- mget(ls(env), envir = env)
  assign("commandArgs", function(...) c(lib, "0", "1"), envir = env)
  for (e in exprs[seq_len(max(stop_at) - 1)]) eval(e, env)
  rm("commandArgs", envir = env)
  invisible(list2env(own, envir = env))
}
source_calibration_setting(lib)
source("tests/testthat/helper-probe.R")

# The probe's summaries (ChainProbe::summaries) of a simulator draw.
truth_summaries <- function(truth) {
  ids <- sort(unique(unlist(truth$carried)))
  carriers <- tabulate(unlist(truth$carried), max(c(0L, ids)))
  family <- if (families) truth$family else rep(NA_integer_, length(carriers))
  sizes <- table(family[ids])
  shared <- ids[carriers[ids] >= 2]
  # The probe counts pairs of clones in one family, which under the urn
  # holds clones carried once too.
  in_family <- if (urn) ids else shared
  near <- 0
  if (families && length(in_family) >= 2) {
    pairs <- utils::combn(in_family, 2)
    same <- family[pairs[1, ]] == family[pairs[2, ]]
    differ <- colSums(truth$founders[, pairs[1, ], drop = FALSE] !=
                        truth$founders[, pairs[2, ], drop = FALSE])
    near <- sum(same & differ <= 1)
  }
  rate <- if (!families) 0 else if (urn) truth$drift else truth$phi
  c(clone_fill_rate = truth$rho, clone_concentration = truth$gamma,
    founder_mismatch_rate = truth$eta,
    stats::setNames(rate, if (urn) "family_drift" else "family_copying_rate"),
    family_joining_rate = if (families) truth$xi else 0,
    coi_rate = truth$lambda, mean_coi = mean(truth$coi),
    filled_slots = sum(lengths(truth$carried)), clones = length(ids),
    shared_clones = length(shared), families_2plus = sum(sizes >= 2),
    clones_in_families_2plus = sum(sizes[sizes >= 2]),
    founders_at_allele_1 = sum(truth$founders[, ids] == 1L),
    near_duplicates = near)
}

set.seed(1)
draws <- t(vapply(seq_len(prior_draws), function(i) truth_summaries(draw_truth()),
                  numeric(14)))

data <- simulate_observations(draw_truth())
sampler_prior <- if (families) prior else prior[!grepl("^family_", names(prior))]
args <- do.call(probe_args, c(
  list(data, is_missing = data$is_missing, clone_sharing = TRUE,
       clone_families = families, allow_relatedness = FALSE, max_coi = max_coi,
       burnin = burn, samples_per_chain = sweeps, thin = thin),
  sampler_prior
))
started <- Sys.time()
runs <- parallel::mclapply(seq_len(chains), function(k) {
  args$seed <- as.integer(Sys.getenv("SEED_OFF", "100")) + k
  moire:::geweke_probe(args, burn, sweeps, thin)$summaries
}, mc.cores = chains)
cat(sprintf("%d chains x %d sweeps (families %s), %.1f minutes\n", chains, sweeps,
            families, as.numeric(difftime(Sys.time(), started, units = "mins"))))

chain_means <- t(vapply(runs, colMeans, numeric(ncol(runs[[1]]))))
quantities <- colnames(draws)
report <- data.frame(
  prior = colMeans(draws[, quantities]),
  prior_se = apply(draws[, quantities], 2, sd) / sqrt(nrow(draws)),
  geweke = colMeans(chain_means[, quantities, drop = FALSE]),
  geweke_se = apply(chain_means[, quantities, drop = FALSE], 2, sd) / sqrt(chains)
)
report$z <- (report$geweke - report$prior) / sqrt(report$prior_se^2 + report$geweke_se^2)
print(report, digits = 4)
if (!is.na(out)) saveRDS(list(draws = draws, runs = runs, report = report), out)
