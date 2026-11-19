# The clone moves against the exact posterior with two origins per clone
# (parent law, second version, (a); clone_slot_probe in
# src/chain_probe.cpp), with more draws and a lower fill rate than
# tests/testthat/test-descent-share.R and test-outcross-exact.R. Run from
# the package root, with an installed library (R CMD INSTALL --preclean
# into a scratch library; the enumeration is too slow unoptimised):
#
#   Rscript data-raw/shared_clone_checks/two_origins_exact.R <lib> [setting] [moves] [draws] [rho]
#
# setting is `descent` (the descent test's: two sites with distinct
# tables, free origins, one partial level; 399,394 states) or `outcross`
# (the outcross test's; 526,570 states). moves is comma-separated (default
# every move of the setting), draws a move 30,000, rho 0.9. The outsider
# local rate is held at 0.2: at a half with two sites every outsider
# origin's prior is a half and a move that leaves it out goes unseen.
#
# It prints each move's p-values on every state, on states pooled by
# their partial members, by their partial members and those whose
# outsider origin is their group's origin, by their clones in outcrosses,
# and by the outcross exchange's choices. Planted errors, each built into
# its own library (2026-11-19): the family step without the outsider
# origin's prior (families, p 1e-216 on every state), the origin step
# without it (families, p 0), the founders' step taking a partial member
# alone in its group as its table's draw (founders, p 7e-262 at 100,000
# draws), the clone split-merge without the new clone's outsider density
# (split_merge, p 2e-16), the absorb without the outcross's outsider
# density (outcross setting, outcross, choices p 3e-28 at 300,000 draws),
# and the kin births without the new clones' outsider densities (kin, at
# rho 0.5 and 300,000 draws choices p 4e-10; unseen at the test's 0.9 and
# 30,000, where births are rare). The unplanted library's p-values were
# all above 0.01.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
setting <- if (length(a) >= 2) a[2] else "descent"
every <- c("slots", "founders", "families", "split_merge", "kin", "outsiders",
           if (setting == "outcross") "outcross", "sweep")
moves <- if (length(a) >= 3) strsplit(a[3], ",")[[1]] else every
draws <- if (length(a) >= 4) as.integer(a[4]) else 30000L
rho <- if (length(a) >= 5) as.numeric(a[5]) else 0.9
suppressMessages(library(moire, lib.loc = lib))
source("tests/testthat/helper-probe.R")

chisq_p <- function(prob, count) {
  expected <- prob * sum(count)
  big <- expected >= 5
  obs <- c(count[big], if (any(!big)) sum(count[!big]))
  ex <- c(expected[big], if (any(!big)) sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}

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
res <- moire:::clone_slot_probe(args,
  coi = c(2L, 1L, 1L), z = c(0L, 0L, 1L),
  latent = list(list(c(0L, 1L)), list(0L), list(1L)),
  rho = rho, gamma = 3, eta = 0.2, draws = draws, move = moves, xi = 0.6
)
# The key holds "@origin~level^outsider" for each partial member.
partial <- lengths(regmatches(res$key, gregexpr("~[1-9]", res$key)))
local <- vapply(regmatches(res$key, gregexpr("@[0-9]+~[1-9]\\^[0-9]+", res$key)),
                function(parts) {
                  sum(vapply(strsplit(sub("^@", "", parts), "~[1-9]\\^"),
                             function(x) x[1] == x[2], logical(1)))
                }, numeric(1))
pooled <- function(g, count) {
  chisq_p(as.vector(tapply(res$prob, g, sum)), as.vector(tapply(count, g, sum)))
}
cat(sprintf("%s: %d states, joint spread %.2g, %d draws a move at rho %.2f\n",
            setting, length(res$key), res$joint_spread, draws, rho))
for (m in moves) {
  count <- if (length(moves) == 1) res$count else res$count[[m]]
  moved <- if (length(moves) == 1) res$moved else res$moved[[m]]
  cat(sprintf(paste("  %-12s every %.2g  partial %.2g  outsider %.2g  outcross %.2g",
                    " choices %.2g  moved %d\n"), m,
              chisq_p(res$prob, count), pooled(partial, count),
              pooled(paste(partial, local), count), pooled(res$outcross_clones, count),
              pooled(paste(res$absorbable, res$releasable), count), moved))
}
