# Summary of cross_recovery.sh's runs (ADR-0016, ticket 06; ADR-0015's
# check 6): recovery by scenario, recall by cross size, and the group drift
# by cross within the mixed data sets. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/cross_recovery_summary.R <outdir>
#
# Reads every <scenario>.rds present, so it reports partial runs. Check 6's
# criteria: clone ARI >= 0.95, family ARI >= 0.9, allele-frequency error
# against the population's frequencies no worse than the dedup fit's
# (deduplicating by the true clones), and with no crosses no family of two
# or more clones in the posterior majority. The error against each clone
# counted once is reported beside it.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: cross_recovery_summary.R <outdir>")
dir <- args[1]
files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE)
runs <- lapply(files, readRDS)
if (length(runs) == 0) stop("no runs in ", dir)
bind <- function(name) do.call(rbind, lapply(runs, `[[`, name))
chains <- bind("chains")
crosses <- bind("crosses")
errors <- bind("errors")
truth <- unique(bind("truth"))
order <- c("cross3", "cross6", "cross11", "cross20", "mixed", "clones")
scenarios <- intersect(order, unique(chains$scenario))
burnins <- unique(errors[errors$fit == "clone_families", c("scenario", "burnin")])

dedup <- errors[errors$fit == "dedup", ]
fits <- errors[errors$fit == "clone_families", ]
dedup_of <- match(paste(fits$scenario, fits$data_seed), paste(dedup$scenario, dedup$data_seed))
fits$dedup_strains <- dedup$error_strains[dedup_of]
fits$dedup_population <- dedup$error_population[dedup_of]

cat("== Recovery by scenario (chains pooled over data seeds and fit seeds)\n")
rows <- list()
for (s in scenarios) {
  ch <- chains[chains$scenario == s, ]
  fe <- fits[fits$scenario == s, ]
  rows[[length(rows) + 1]] <- data.frame(
    scenario = s,
    burnin = burnins$burnin[burnins$scenario == s][1],
    chains = nrow(ch),
    clone_ari = sprintf("%.3f (%d)", stats::median(ch$clone_ari), sum(ch$clone_ari >= 0.95)),
    clone_ari_min = round(min(ch$clone_ari), 3),
    family_ari = sprintf("%.3f (%d)", stats::median(ch$family_ari), sum(ch$family_ari >= 0.9)),
    family_ari_min = round(min(ch$family_ari), 3),
    freq_err_pop = sprintf("%.4f / %.4f (%d of %d)", stats::median(fe$error_population),
                           stats::median(fe$dedup_population),
                           sum(fe$error_population <= fe$dedup_population), nrow(fe)),
    freq_err = sprintf("%.4f / %.4f (%d of %d)", stats::median(fe$error_strains),
                       stats::median(fe$dedup_strains),
                       sum(fe$error_strains <= fe$dedup_strains), nrow(fe)),
    drift = sprintf("%.2f (%.2f-%.2f; CI %.2f-%.2f)", stats::median(ch$drift), min(ch$drift),
                    max(ch$drift), min(ch$drift_lo), max(ch$drift_hi)),
    xi = sprintf("%.2f (%.2f-%.2f)", stats::median(ch$xi), min(ch$xi), max(ch$xi)),
    majority_2 = sum(ch$majority_families_2 > 0))
}
print(do.call(rbind, rows), right = FALSE, row.names = FALSE)
cat("clone_ari / family_ari: median (chains at >= 0.95 / >= 0.9); freq_err_pop (the population's,",
    "the criterion) and freq_err (each clone once): median fit / dedup (fits no worse than dedup);",
    "drift: F, median of chain means (range; 90% intervals' span); majority_2: chains with a",
    "posterior-majority family of two or more clones\n")

cat("\n== Recall by cross size: mean co-family probability over sibling carrier pairs\n")
if (!is.null(crosses)) {
  crosses$where <- ifelse(crosses$scenario == "mixed", "mixed", "alone")
  rec <- stats::aggregate(cbind(recall, false_links, group_steps) ~ where + offspring,
                          crosses, function(x) round(stats::median(x), 3))
  low <- stats::aggregate(recall ~ where + offspring, crosses, function(x) sum(x < 0.9))
  rec$recall_below_0.9 <- low$recall
  rec$chains <- stats::aggregate(recall ~ where + offspring, crosses, length)$recall
  print(rec[order(rec$where, rec$offspring), ], row.names = FALSE)
}

cat("\n== Group drift by cross within one data set (mixed)\n")
mixed <- crosses[!is.null(crosses) & crosses$scenario == "mixed", ]
if (!is.null(mixed) && nrow(mixed) > 0) {
  wide <- stats::reshape(
    mixed[, c("data_seed", "fit_seed", "chain", "offspring", "group_drift_mean",
              "group_drift_lo", "group_drift_hi")],
    idvar = c("data_seed", "fit_seed", "chain"), timevar = "offspring",
    direction = "wide")
  sizes <- sort(unique(mixed$offspring))
  disjoint <- function(r, a, b) {
    lo <- function(k) r[[paste0("group_drift_lo.", k)]]
    hi <- function(k) r[[paste0("group_drift_hi.", k)]]
    !is.na(lo(a)) & !is.na(lo(b)) & (lo(a) > hi(b) | lo(b) > hi(a))
  }
  wide$any_disjoint <- Reduce(`|`, lapply(utils::combn(sizes, 2, simplify = FALSE),
                                          function(p) disjoint(wide, p[1], p[2])))
  wide$disjoint_3_20 <- disjoint(wide, min(sizes), max(sizes))
  cat(sprintf("%d chains; some pair of crosses with disjoint 90%% intervals in %d; 3 and 20 disjoint in %d\n",
              nrow(wide), sum(wide$any_disjoint), sum(wide$disjoint_3_20)))
  for (k in sizes) {
    m <- wide[[paste0("group_drift_mean.", k)]]
    cat(sprintf("  cross of %2d: group drift median %.2f (chain means %.2f-%.2f), median interval %.2f-%.2f\n",
                k, stats::median(m, na.rm = TRUE), min(m, na.rm = TRUE), max(m, na.rm = TRUE),
                stats::median(wide[[paste0("group_drift_lo.", k)]], na.rm = TRUE),
                stats::median(wide[[paste0("group_drift_hi.", k)]], na.rm = TRUE)))
  }
  tm <- truth[truth$scenario == "mixed", ]
  cat("True offspring at the true frequencies (the data's own group drift):\n")
  print(stats::aggregate(cbind(drift_mean, drift_lo, drift_hi) ~ offspring, tm,
                         function(x) round(stats::median(x), 2)), row.names = FALSE)
  cat(sprintf("data sets with 3 and 20 disjoint on the truth: %d of %d\n",
              sum(tapply(seq_len(nrow(tm)), tm$data_seed, function(i) {
                a <- tm[i, ][tm$offspring[i] == min(tm$offspring[i]), ]
                b <- tm[i, ][tm$offspring[i] == max(tm$offspring[i]), ]
                a$drift_lo > b$drift_hi || b$drift_lo > a$drift_hi
              })), length(unique(tm$data_seed))))
}

cat("\n== The truth's group drift by scenario (one cross size per data set)\n")
sized <- truth[truth$scenario != "mixed", ]
if (nrow(sized) > 0) {
  print(stats::aggregate(cbind(drift_mean, drift_lo, drift_hi) ~ scenario + offspring, sized,
                         function(x) round(stats::median(x), 2)), row.names = FALSE)
}
