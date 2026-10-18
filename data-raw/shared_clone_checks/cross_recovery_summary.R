# Summary of cross_recovery.sh's runs (ADR-0016, ticket 06): recovery by
# scenario and law, recall by cross size, the group drift by cross within
# the mixed data sets, and the verdict rule. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/cross_recovery_summary.R <outdir>
#
# Reads every <scenario>-<law>.rds present, so it reports partial runs. The
# dedup fits (frequency reference) come from the star's runs.
#
# Verdict rule (ticket 06): the urn is kept if it recovers crosses of 6 or
# more at least as well as the star and better at 11 and 20. Read on family
# ARI per data set (the mean over its 8 chains), paired by data set: "at
# least as well" is a mean paired difference (urn - star) no lower than
# -0.01 with the share of chains at family ARI >= 0.9 no lower; "better" is
# a mean paired difference above +0.01 with the urn ahead in at least 4 of
# 5 data sets. Clone ARI, frequency error and recall are reported beside it.

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1) args[1] else "/tmp/rg-06/runs"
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
burnins <- unique(errors[errors$fit == "clone_families", c("scenario", "law", "burnin")])

dedup <- errors[errors$fit == "dedup", ]
fits <- errors[errors$fit == "clone_families", ]
dedup_of <- match(paste(fits$scenario, fits$data_seed), paste(dedup$scenario, dedup$data_seed))
fits$dedup_strains <- dedup$error_strains[dedup_of]
fits$dedup_population <- dedup$error_population[dedup_of]

cat("== Recovery by scenario and law (chains pooled over data seeds and fit seeds)\n")
rows <- list()
for (s in scenarios) for (l in c("star", "urn")) {
  ch <- chains[chains$scenario == s & chains$law == l, ]
  if (nrow(ch) == 0) next
  fe <- fits[fits$scenario == s & fits$law == l, ]
  rows[[length(rows) + 1]] <- data.frame(
    scenario = s, law = l,
    burnin = burnins$burnin[burnins$scenario == s & burnins$law == l][1],
    chains = nrow(ch),
    clone_ari = sprintf("%.3f (%d)", stats::median(ch$clone_ari), sum(ch$clone_ari >= 0.95)),
    clone_ari_min = round(min(ch$clone_ari), 3),
    family_ari = sprintf("%.3f (%d)", stats::median(ch$family_ari), sum(ch$family_ari >= 0.9)),
    family_ari_min = round(min(ch$family_ari), 3),
    freq_err = sprintf("%.4f / %.4f (%d of %d)", stats::median(fe$error_strains),
                       stats::median(fe$dedup_strains),
                       sum(fe$error_strains <= fe$dedup_strains), nrow(fe)),
    freq_err_pop = sprintf("%.4f / %.4f (%d of %d)", stats::median(fe$error_population),
                           stats::median(fe$dedup_population),
                           sum(fe$error_population <= fe$dedup_population), nrow(fe)),
    drift = sprintf("%.2f (%.2f-%.2f; CI %.2f-%.2f)", stats::median(ch$drift), min(ch$drift),
                    max(ch$drift), min(ch$drift_lo), max(ch$drift_hi)),
    xi = sprintf("%.2f (%.2f-%.2f)", stats::median(ch$xi), min(ch$xi), max(ch$xi)),
    majority_2 = sum(ch$majority_families_2 > 0))
}
print(do.call(rbind, rows), right = FALSE, row.names = FALSE)
cat("clone_ari / family_ari: median (chains at >= 0.95 / >= 0.9); freq_err (each clone once)",
    "and freq_err_pop (the population's): median fit / dedup (fits no worse than dedup); drift: phi (star) or F (urn), median of chain means (range;",
    "90% intervals' span); majority_2: chains with a posterior-majority family of two or more clones\n")

cat("\n== Recall by cross size: mean co-family probability over sibling carrier pairs\n")
if (!is.null(crosses)) {
  crosses$where <- ifelse(crosses$scenario == "mixed", "mixed", "alone")
  rec <- stats::aggregate(cbind(recall, false_links, group_steps) ~ where + offspring + law,
                          crosses, function(x) round(stats::median(x), 3))
  low <- stats::aggregate(recall ~ where + offspring + law, crosses,
                          function(x) sum(x < 0.9))
  rec$recall_below_0.9 <- low$recall
  rec$chains <- stats::aggregate(recall ~ where + offspring + law, crosses, length)$recall
  print(rec[order(rec$where, rec$offspring, rec$law), ], row.names = FALSE)
}

cat("\n== Verdict: paired by data set, family ARI (mean over chains), urn - star\n")
verdict <- list()
for (s in c("cross3", "cross6", "cross11", "cross20")) {
  st <- chains[chains$scenario == s & chains$law == "star", ]
  ur <- chains[chains$scenario == s & chains$law == "urn", ]
  if (nrow(st) == 0 || nrow(ur) == 0) next
  ms <- tapply(st$family_ari, st$data_seed, mean)
  mu <- tapply(ur$family_ari, ur$data_seed, mean)
  seeds <- intersect(names(ms), names(mu))
  d <- mu[seeds] - ms[seeds]
  cs <- tapply(st$clone_ari, st$data_seed, mean)[seeds]
  cu <- tapply(ur$clone_ari, ur$data_seed, mean)[seeds]
  fs <- fits[fits$scenario == s & fits$law == "star", ]
  fu <- fits[fits$scenario == s & fits$law == "urn", ]
  as_well <- mean(d) >= -0.01 && mean(ur$family_ari >= 0.9) >= mean(st$family_ari >= 0.9)
  better <- mean(d) > 0.01 && sum(d > 0) >= 4
  verdict[[s]] <- data.frame(
    scenario = s, data_sets = length(seeds),
    family_star = round(mean(ms[seeds]), 3), family_urn = round(mean(mu[seeds]), 3),
    diff_mean = round(mean(d), 3), urn_ahead = sum(d > 0), urn_behind = sum(d < 0),
    clone_diff = round(mean(cu - cs), 3),
    freq_err_diff = round(stats::median(fu$error_strains) - stats::median(fs$error_strains), 4),
    freq_err_pop_diff = round(stats::median(fu$error_population) -
                                stats::median(fs$error_population), 4),
    at_least_as_well = as_well, better = better)
}
if (length(verdict)) {
  v <- do.call(rbind, verdict)
  print(v, row.names = FALSE)
  need <- c("cross6", "cross11", "cross20")
  if (all(need %in% v$scenario)) {
    kept <- all(v$at_least_as_well[v$scenario %in% need]) &&
      all(v$better[v$scenario %in% c("cross11", "cross20")])
    cat(sprintf("Rule: the urn is %s\n", if (kept) "KEPT" else "NOT KEPT"))
  } else {
    cat("Rule: not all of cross6, cross11, cross20 are in yet\n")
  }
}

cat("\n== Group drift by cross within one data set (mixed)\n")
mixed <- crosses[!is.null(crosses) & crosses$scenario == "mixed", ]
if (!is.null(mixed) && nrow(mixed) > 0) {
  wide <- stats::reshape(
    mixed[, c("law", "data_seed", "fit_seed", "chain", "offspring", "group_drift_mean",
              "group_drift_lo", "group_drift_hi")],
    idvar = c("law", "data_seed", "fit_seed", "chain"), timevar = "offspring",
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
  for (l in unique(wide$law)) {
    w <- wide[wide$law == l, ]
    cat(sprintf("%s: %d chains; some pair of crosses with disjoint 90%% intervals in %d; 3 and 20 disjoint in %d\n",
                l, nrow(w), sum(w$any_disjoint), sum(w$disjoint_3_20)))
    for (k in sizes) {
      m <- w[[paste0("group_drift_mean.", k)]]
      cat(sprintf("  cross of %2d: group drift median %.2f (chain means %.2f-%.2f), median interval %.2f-%.2f\n",
                  k, stats::median(m, na.rm = TRUE), min(m, na.rm = TRUE), max(m, na.rm = TRUE),
                  stats::median(w[[paste0("group_drift_lo.", k)]], na.rm = TRUE),
                  stats::median(w[[paste0("group_drift_hi.", k)]], na.rm = TRUE)))
    }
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

cat("\n== Shared drift by scenario (one cross size per data set) and the truth's group drift\n")
sized <- truth[truth$scenario != "mixed", ]
if (nrow(sized) > 0) {
  print(stats::aggregate(cbind(drift_mean, drift_lo, drift_hi) ~ scenario + offspring, sized,
                         function(x) round(stats::median(x), 2)), row.names = FALSE)
}
