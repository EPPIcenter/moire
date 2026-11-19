# The clone moves against the exact posterior with a side on each clone of
# a related group (parent law, second version, (b); clone_slot_probe in
# src/chain_probe.cpp). The probe enumerates the side of every unit (a
# member, a partial member alone in its block, an outcross) of each group
# of two or more clones, but no two members of one group at one side,
# each group's sides under their prior product over its normaliser Z_n; a
# group of one's founders do not read its clone's side, whose prior sums
# out. Members are at a side with chance MEMBER_SIDE (default 0.5),
# partial units with PARTIAL_SIDE (default 0.6), and every group's parent
# likeness is held at 0.4. Run from the package root, with an installed
# library (R CMD INSTALL --preclean into a scratch library):
#
#   Rscript data-raw/shared_clone_checks/sides_exact.R <lib> [setting] [moves] [draws] [rho]
#
# setting is `parents` (test-clone-slot-conditional-sides.R's: three
# samples, two loci, two parents without descent shares; 210,919 states),
# `descent` (one locus of three alleles, one site, one partial level at
# prior chance 2/3; 331,099 states), `outcross` (that with outcrosses at
# concentration 1/4) or `sites` (`descent` at two sites of distinct
# tables with free origins, so with two origins). moves is
# comma-separated (default every move of the setting, the kin moves among
# them), draws a move 40,000, rho 0.9 (0.5 makes the kin births common).
#
# It prints each move's p-value on every state, and on the states pooled
# by their units at a side, by their clones, by their clones in
# outcrosses and by the outcross exchange's choices, and the z of the
# share of draws left with a member at a side against its exact
# probability. data-raw/shared_clone_checks/sides_planted.sh builds the
# planted errors this was run against, each into its own library; their
# results are in ADR-0017's amendment for sides.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
setting <- if (length(a) >= 2) a[2] else "parents"
every <- c("slots", "founders", "families", "split_merge", "sides", "kin",
           if (setting == "sites") "outsiders", if (setting == "outcross") "outcross",
           "sweep")
moves <- if (length(a) >= 3) strsplit(a[3], ",")[[1]] else every
draws <- if (length(a) >= 4) as.integer(a[4]) else 40000L
rho <- if (length(a) >= 5) as.numeric(a[5]) else 0.9
member_side <- as.numeric(Sys.getenv("MEMBER_SIDE", "0.5"))
partial_side <- as.numeric(Sys.getenv("PARTIAL_SIDE", "0.6"))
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
  sites <- setting == "sites"
  args <- do.call(probe_args, c(
    list(data, clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
         group_parents = 2L, descent_share = TRUE, descent_share_levels = 1L,
         descent_share_alpha = 2, descent_share_beta = 1,
         outcross = setting == "outcross", outcross_concentration = 0.25),
    if (sites) {
      list(population_labels = setNames(c(1L, 1L, 2L), data$sample_ids),
           free_origin = TRUE,
           site_freqs = list(list(c(0.7, 0.2, 0.1)), list(c(0.1, 0.2, 0.7))),
           outsider_local_alpha = 1, outsider_local_beta = 4)
    }
  ))
  scenario <- list(coi = c(2L, 1L, 1L), z = if (sites) c(0L, 0L, 1L) else c(0L, 0L, 0L),
                   latent = list(list(c(0L, 1L)), list(0L), list(1L)),
                   gamma = 3, eta = 0.2)
}
started <- Sys.time()
res <- moire:::clone_slot_probe(args,
  coi = scenario$coi, z = scenario$z, latent = scenario$latent,
  rho = rho, gamma = scenario$gamma, eta = scenario$eta, draws = draws,
  move = moves, xi = 0.6, member_side = member_side, partial_side = partial_side
)
sided <- lengths(regmatches(res$key, gregexpr("s[12]", res$key)))
# A member at a side: a clone part "~0" (or, without levels, any part)
# followed by its side.
member_sided <- grepl(if (setting == "parents") "s[12]" else "~0[^;|+]*s[12]", res$key)
cat(sprintf(paste("%s: %d states, joint spread %.2g, P(a unit at a side) %.3f,",
                  "P(a member at a side) %.3f, %d draws a move at rho %.2f, %.1f minutes\n"),
            setting, length(res$key), res$joint_spread, sum(res$prob[sided > 0]),
            sum(res$prob[member_sided]), draws, rho,
            as.numeric(difftime(Sys.time(), started, units = "mins"))))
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
  p_member <- sum(res$prob[member_sided])
  z <- (sum(count[member_sided]) - p_member * sum(count)) /
    sqrt(p_member * (1 - p_member) * sum(count))
  cat(sprintf(paste("  %-12s every %.2g  by sides %.2g  by clones %.2g  outcross %.2g",
                    " choices %.2g  member at a side z %6.2f  moved %d  outside %d\n"),
              m, chisq_p(res$prob, count), pooled(sided, count), pooled(clones, count),
              pooled(res$outcross_clones, count),
              pooled(paste(res$absorbable, res$releasable), count), z, moved, outside))
}
