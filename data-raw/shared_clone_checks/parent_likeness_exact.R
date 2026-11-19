# The clone moves against the exact posterior with each related group's
# parent likeness h (parent law, second version, (c); clone_slot_probe in
# src/chain_probe.cpp). h's prior is two points, which the probe
# enumerates for every group of two or more clones (a group of one does
# not read it, so its prior sums out), so the moves meet groups of either
# h, the moves that make a group draw its h from that prior, and the
# likeness move draws each group's h from its conditional over the
# points. Run from the package root, with an installed library (R CMD
# INSTALL --preclean into a scratch library):
#
#   Rscript data-raw/shared_clone_checks/parent_likeness_exact.R <lib> [setting] [moves] [draws] [rho]
#
# setting is `parents` (tests/testthat/test-clone-slot-conditional.R's:
# three samples, two loci, two parents without descent shares; 34,504
# states), `descent` (test-descent-share.R's: two sites with distinct
# tables, free origins, one partial level) or `outcross` (that with
# outcrosses, test-outcross-exact.R's). moves is comma-separated (default
# every move of the setting, the kin moves among them), draws a move
# 40,000, rho 0.9. h's points are 0.15 and 0.8 at prior masses 0.3 and
# 0.7 (LIKENESS_POINTS=held holds every h at 0.4, as the tests of the
# `descent` and `outcross` settings do).
#
# It prints each move's p-value on every state, on the states pooled by
# their clones, by their clones in outcrosses and by the outcross
# exchange's choices (the groups it may absorb, the outcrosses it may
# release), and the z of the share
# of draws left with a group at h = 0.8 against its exact probability.
# data-raw/shared_clone_checks/parent_likeness_planted.sh builds the
# planted errors this was run against, each into its own library; their
# results are in ADR-0017's amendment of 2026-11-19 (parent likeness).

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
setting <- if (length(a) >= 2) a[2] else "parents"
every <- c("slots", "founders", "families", "split_merge", "likeness", "kin",
           if (setting != "parents") "outsiders", if (setting == "outcross") "outcross",
           "sweep")
moves <- if (length(a) >= 3) strsplit(a[3], ",")[[1]] else every
draws <- if (length(a) >= 4) as.integer(a[4]) else 40000L
rho <- if (length(a) >= 5) as.numeric(a[5]) else 0.9
held <- Sys.getenv("LIKENESS_POINTS", "") == "held"
points <- if (held) 0.4 else c(0.15, 0.8)
point_prior <- if (held) 1 else c(0.3, 0.7)
suppressMessages(library(moire, lib.loc = lib))
source("tests/testthat/helper-probe.R")
source("tests/testthat/helper-slot-probe.R")

chisq_p <- function(prob, count) {
  expected <- prob * sum(count)
  big <- expected >= 5
  obs <- c(count[big], if (any(!big)) sum(count[!big]))
  ex <- c(expected[big], if (any(!big)) sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}

if (setting == "parents") {
  args <- probe_args(slot_probe_data(),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    group_parents = 2L, descent_share = FALSE
  )
  scenario <- list(coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
                   latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
                   gamma = 3, eta = 0.1)
} else {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 3, locus_freq_alphas = list(rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  common <- list(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    population_labels = setNames(c(1L, 1L, 2L), data$sample_ids),
    group_parents = 2L, free_origin = TRUE,
    site_freqs = list(list(c(0.7, 0.2, 0.1)), list(c(0.1, 0.2, 0.7))),
    descent_share = TRUE, descent_share_levels = 1L,
    outsider_local_alpha = 1, outsider_local_beta = 4
  )
  args <- if (setting == "descent") {
    do.call(probe_args, c(common, descent_share_alpha = 1, descent_share_beta = 1))
  } else {
    do.call(probe_args, c(common, descent_share_alpha = 2, descent_share_beta = 1,
                          outcross = TRUE, outcross_concentration = 0.25))
  }
  scenario <- list(coi = c(2L, 1L, 1L), z = c(0L, 0L, 1L),
                   latent = list(list(c(0L, 1L)), list(0L), list(1L)),
                   gamma = 3, eta = 0.2)
}
started <- Sys.time()
res <- moire:::clone_slot_probe(args,
  coi = scenario$coi, z = scenario$z, latent = scenario$latent,
  rho = rho, gamma = scenario$gamma, eta = scenario$eta, draws = draws,
  move = moves, xi = 0.6, likeness = points, likeness_prior = point_prior
)
high <- grepl(paste0("h", length(points) - 1L), res$key)
cat(sprintf(paste("%s: %d states, joint spread %.2g, P(a group at h = %.2f) %.3f,",
                  "%d draws a move at rho %.2f, %.1f minutes\n"),
            setting, length(res$key), res$joint_spread, max(points), sum(res$prob[high]),
            draws, rho, as.numeric(difftime(Sys.time(), started, units = "mins"))))
# Each state's clones (the parts of its key before the groups), and its
# clones in groups of two or more (the clones of each group's part).
clones <- lengths(regmatches(res$key, gregexpr(";", sub("\\|.*", "", res$key))))
pooled <- function(g, count) {
  if (length(unique(g)) < 2) {
    return(NA_real_)
  }
  chisq_p(as.vector(tapply(res$prob, g, sum)), as.vector(tapply(count, g, sum)))
}
for (m in moves) {
  count <- if (length(moves) == 1) res$count else res$count[[m]]
  moved <- if (length(moves) == 1) res$moved else res$moved[[m]]
  outside <- if (length(moves) == 1) res$outside else res$outside[[m]]
  p_high <- sum(res$prob[high])
  z <- (sum(count[high]) - p_high * sum(count)) / sqrt(p_high * (1 - p_high) * sum(count))
  cat(sprintf(paste("  %-12s every %.2g  by clones %.2g  outcross %.2g  choices %.2g",
                    " at h high z %6.2f  moved %d  outside %d\n"),
              m, chisq_p(res$prob, count), pooled(clones, count),
              pooled(res$outcross_clones, count),
              pooled(paste(res$absorbable, res$releasable), count), z, moved, outside))
}
