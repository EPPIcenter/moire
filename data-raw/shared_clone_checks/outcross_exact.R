# The clone moves against the exact posterior with outcrosses (ADR-0017,
# step 8; clone_slot_probe in src/chain_probe.cpp), longer and wider than
# tests/testthat/test-outcross-exact.R. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/outcross_exact.R [setting] [draws] [seed]
#
# setting is one of
#   sites   the test's setting (two sites with distinct tables, free
#           origins, one partial level; 119,899 states, about 20 s to
#           enumerate) with every move, at another seed;
#   levels  the same at two partial levels (667,456 states, about 100 s
#           and 1.7 GB), where the level a clone that joins a block draws
#           from its prior, and a level that the law does not read while
#           the clone is in an outcross, are seen;
#   one     one population without free origins, where an outcross's
#           outsider and mismatches are its group's table's draws;
#   loci    the sites setting at two loci of two alleles, where the moves'
#           sums over loci are seen.
# Defaults: sites, 1,000,000 draws a move, seed 7. It prints, for each move,
# the three statistics of the test (every state; states pooled by their
# clones in outcrosses; states where a group holds an outcross beside
# another clone, the rest pooled), a fourth with states pooled by their
# clones in outcrosses and their clones at each level, a fifth with states
# pooled by the outcross exchange's choices (the groups of two or more
# members it may absorb and the outcrosses it may release), z of the share of draws in
# outcross states against its exact value, and the outcross exchange's
# attempts and acceptances by direction. A fourth argument names the moves
# (comma-separated; default every move).

suppressMessages(devtools::load_all(quiet = TRUE))
source("tests/testthat/helper-probe.R")

argv <- commandArgs(TRUE)
setting <- if (length(argv) >= 1) argv[1] else "sites"
draws <- if (length(argv) >= 2) as.integer(argv[2]) else 1000000L
seed <- if (length(argv) >= 3) as.integer(argv[3]) else 7L
stopifnot(setting %in% c("sites", "levels", "one", "loci"))
moves <- if (length(argv) >= 4) {
  strsplit(argv[4], ",")[[1]]
} else {
  c("slots", "founders", "families", "split_merge", "kin", "outcross", "all", "sweep")
}
two_loci <- setting == "loci"

set.seed(1)
data <- moire::simulate_data(
  coi_rate = 1, num_samples = 3,
  locus_freq_alphas = if (two_loci) list(rep(1, 2), rep(1, 2)) else list(rep(1, 3)),
  epsilon_pos = 0.01, epsilon_neg = 0.1
)
common <- list(
  clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
  group_parents = 2L, descent_share = TRUE,
  descent_share_levels = if (setting == "levels") 2L else 1L,
  descent_share_alpha = 2, descent_share_beta = 1,
  outcross = TRUE, outcross_concentration = 0.25, seed = seed
)
sites <- list(
  population_labels = setNames(c(1L, 1L, 2L), data$sample_ids), free_origin = TRUE,
  site_freqs = if (two_loci) {
    list(list(c(0.8, 0.2), c(0.3, 0.7)), list(c(0.2, 0.8), c(0.6, 0.4)))
  } else {
    list(list(c(0.7, 0.2, 0.1)), list(c(0.1, 0.2, 0.7)))
  }
)
args <- do.call(probe_args, c(list(data), common, if (setting != "one") sites))

chisq_p <- function(prob, count) {
  expected <- prob * sum(count)
  big <- expected >= 5
  obs <- c(count[big], if (any(!big)) sum(count[!big]))
  ex <- c(expected[big], if (any(!big)) sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}

started <- proc.time()[["elapsed"]]
res <- moire:::clone_slot_probe(args,
  coi = c(2L, 1L, 1L), z = c(0L, 0L, if (setting == "one") 0L else 1L),
  latent = if (two_loci) {
    list(list(c(0L, 1L), c(0L, 1L)), list(0L, 1L), list(1L, 0L))
  } else {
    list(list(c(0L, 1L)), list(0L), list(1L))
  },
  rho = 0.9, gamma = 3, eta = 0.2, draws = draws, move = moves, xi = 0.6
)
crossed <- res$outcross_clones
beside <- ifelse(res$outcross_beside == 1, seq_along(res$key), 0L)
mass <- sum(res$prob[crossed > 0])
# A clone's level is "~level;" in the clones' list that starts its key.
clones_part <- sub("\\|.*", "", res$key)
at_level <- function(level) {
  lengths(regmatches(clones_part, gregexpr(paste0("~", level, ";"), clones_part)))
}
by_level <- paste(crossed, at_level(1), at_level(2))
choices <- paste(res$absorbable, res$releasable)
cat(sprintf(
  "%s, seed %d: %d states, joint spread %.2g; mass with an outcross %.4f, of three or more %.4f, beside another clone %.4f, absorbable %.4f\n",
  setting, seed, length(res$key), res$joint_spread, mass,
  sum(res$prob[crossed >= 3]), sum(res$prob[res$outcross_beside == 1]),
  sum(res$prob[res$absorbable > 0])
))
one <- length(moves) == 1
for (move in moves) {
  pick <- function(x) if (one) x else x[[move]]
  count <- pick(res$count)
  share <- sum(count[crossed > 0]) / draws
  cat(sprintf(
    "%-12s outside %d, moved %d, drift %.1g | p every state %.3g, by outcross clones %.3g, beside %.3g, by levels %.3g, by choices %.3g | outcross share %.4f, z %.2f\n",
    move, pick(res$outside), pick(res$moved), pick(res$drift),
    chisq_p(res$prob, count),
    chisq_p(as.vector(tapply(res$prob, crossed, sum)), as.vector(tapply(count, crossed, sum))),
    chisq_p(as.vector(tapply(res$prob, beside, sum)), as.vector(tapply(count, beside, sum))),
    chisq_p(as.vector(tapply(res$prob, by_level, sum)), as.vector(tapply(count, by_level, sum))),
    chisq_p(as.vector(tapply(res$prob, choices, sum)), as.vector(tapply(count, choices, sum))),
    share, (share - mass) / sqrt(mass * (1 - mass) / draws)
  ))
  ex <- pick(res$exchange)
  if (sum(ex) > 0) {
    cat(sprintf("%-12s absorb %d of %d accepted, release %d of %d\n", "",
                ex[["absorb_accept"]], ex[["absorb_attempt"]],
                ex[["release_accept"]], ex[["release_attempt"]]))
  }
}
cat(sprintf("%.0f s\n", proc.time()[["elapsed"]] - started))
