# Fresh fits against chains continued from an exact draw, on the same data
# (ADR-0015, ticket 07's diagnosis). Geweke chains (geweke_probe in
# src/chain_probe.cpp, on family_calibration.R's setting with clone
# families) give pairs of a state and data drawn from the joint, so the
# state is an exact draw of the posterior given those data. For each pair,
# B continues the Geweke chain from that state with the data frozen; A is a
# fresh run_mcmc() fit of the same data, from the usual start and at
# family_calibration.R's length. Both sample the same posterior, so A
# minus B averages 0 over pairs on every summary unless the fresh fit has
# not left its start: shared clones, clones, the clone fill rate, families
# of two or more clones, and near duplicates (pairs of shared clones of one
# family whose founders differ at one locus or none, the pieces of one
# clone a family can hold). Reports the mean difference and its standard
# error over pairs. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/fresh_vs_continued.R <lib> [chains] [pairs_per_chain] [cores] [out.rds] [length]
#
# Defaults: 6 Geweke chains of 40 pairs each (240 pairs), snapshots 200
# sweeps apart after 5000 of burn-in, B 5000 sweeps recorded every 25, 6
# cores. [length] multiplies A's burn-in, samples and thinning (default 1).
# SEED_OFF in the environment shifts every seed (default 900), and
# FAMILY_LAW=urn selects the urn founder law. On
# 2026-10-13, before families waited for clones, 480 pairs gave near
# duplicates +0.138 +/- 0.037, shared clones +0.090 +/- 0.022 and families
# of two or more +0.038 +/- 0.010.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
chains <- if (length(a) >= 2) as.integer(a[2]) else 6L
per_chain <- if (length(a) >= 3) as.integer(a[3]) else 40L
cores <- if (length(a) >= 4) as.integer(a[4]) else 6L
out <- if (length(a) >= 5) a[5] else NA
length_factor <- if (length(a) >= 6) as.numeric(a[6]) else 1
seed_off <- as.integer(Sys.getenv("SEED_OFF", "900"))
geweke_burn <- 5000L
between <- 200L
continue_sweeps <- 5000L
continue_thin <- 25L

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

# Pairs of shared clones of one family whose founders differ at one locus
# or none, at one recorded step of a fit.
near_duplicates <- function(carried, founders, family) {
  ids <- sort(unique(unlist(carried)))
  carriers <- tabulate(unlist(carried), max(c(0L, ids)))
  shared <- ids[carriers[ids] >= 2]
  if (length(shared) < 2) return(0)
  pairs <- utils::combn(shared, 2)
  same <- family[pairs[1, ]] == family[pairs[2, ]]
  differ <- colSums(founders[, pairs[1, ], drop = FALSE] !=
                      founders[, pairs[2, ], drop = FALSE])
  sum(same & differ <= 1)
}

set.seed(1)
data0 <- simulate_observations(draw_truth())
# FAMILY_LAW=urn in the environment runs both chains under ADR-0016's urn
# founder law, at its default prior on the family drift F. data0 only
# shapes the data, so the star's simulator draws it either way.
if (Sys.getenv("FAMILY_LAW", "star") == "urn") {
  prior[c("family_copy_alpha", "family_copy_beta", "family_copy_max")] <- NULL
  prior$family_founder_law <- "urn"
}
args <- do.call(probe_args, c(
  list(data0, is_missing = data0$is_missing, clone_sharing = TRUE,
       clone_families = TRUE, allow_relatedness = FALSE, max_coi = max_coi,
       burnin = burnin, samples_per_chain = samples, thin = thin),
  prior
))
started <- Sys.time()
snapshots <- parallel::mclapply(seq_len(chains), function(k) {
  args$seed <- seed_off + k
  moire:::geweke_probe(args, geweke_burn, between * per_chain, between,
                       keep_data = TRUE, continue_sweeps = continue_sweeps,
                       continue_thin = continue_thin)
}, mc.cores = min(chains, cores))
pairs <- unlist(lapply(snapshots, function(s) {
  lapply(seq_len(nrow(s$summaries)), function(j) {
    list(data = s$data[[j]], truth = s$summaries[j, ], continued = s$continued[[j]])
  })
}), recursive = FALSE)

res <- parallel::mclapply(seq_along(pairs), function(q) {
  pair <- pairs[[q]]
  d <- data0
  d$data <- pair$data
  fit <- do.call(run_mcmc, fit_args(d, seed = 20000L + seed_off + q,
                                    burnin = burnin * length_factor,
                                    samples_per_chain = samples * length_factor,
                                    thin = thin * length_factor))
  chain <- fit$chains[[1]]
  post <- chain_statistics(chain)
  dup <- vapply(seq_along(chain$clone_founders), function(t) {
    near_duplicates(lapply(chain$carried_clones, `[[`, t), chain$clone_founders[[t]],
                    chain$clone_family[[t]])
  }, numeric(1))
  b <- pair$continued
  c(truth_shared = pair$truth[["shared_clones"]],
    A_shared = mean(post[, "shared_clones"]), B_shared = mean(b[, "shared_clones"]),
    A_clones = mean(vapply(chain$clone_founders, ncol, integer(1))),
    B_clones = mean(b[, "clones"]),
    A_rho = mean(chain$clone_fill_rate), B_rho = mean(b[, "clone_fill_rate"]),
    A_families = mean(post[, "families_2plus"]), B_families = mean(b[, "families_2plus"]),
    A_near = mean(dup), B_near = mean(b[, "near_duplicates"]))
}, mc.cores = cores, mc.preschedule = FALSE)
r <- do.call(rbind, res)
cat(sprintf("%d pairs, %.1f minutes\n", nrow(r),
            as.numeric(difftime(Sys.time(), started, units = "mins"))))
differences <- cbind(
  shared_clones = r[, "A_shared"] - r[, "B_shared"],
  clones = r[, "A_clones"] - r[, "B_clones"],
  clone_fill_rate = r[, "A_rho"] - r[, "B_rho"],
  families_2plus = r[, "A_families"] - r[, "B_families"],
  near_duplicates = r[, "A_near"] - r[, "B_near"],
  A_minus_truth_shared = r[, "A_shared"] - r[, "truth_shared"],
  B_minus_truth_shared = r[, "B_shared"] - r[, "truth_shared"]
)
print(data.frame(mean = colMeans(differences),
                 se = apply(differences, 2, sd) / sqrt(nrow(differences))), digits = 3)
cat(sprintf("mean near duplicates: fresh %.4f, continued %.4f\n",
            mean(r[, "A_near"]), mean(r[, "B_near"])))
if (!is.na(out)) saveRDS(list(pairs = r, differences = differences), out)
