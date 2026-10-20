# ADR-0016, ticket 15: do a fit's chains agree on where the plain fit's
# 22- and 11-sample groups go, within their Monte Carlo error? States per
# recorded step as zambezi_switches.R classifies them ("group", "group in
# a population", "population", "other"). For each state and chain, its
# share of recorded steps and a batch-means standard error (BATCHES batches,
# default 20); then, per state, the chains' spread against those errors:
# chi2 = sum_c (share_c - pooled)^2 / se_c^2 on chains - 1 degrees of
# freedom, and its p-value. A small p says the chains disagree by more than
# their own error explains; a chain stuck in one state has se 0 and is
# floored at 1 / records, so it counts as disagreeing unless the others
# match it.
#
#   Rscript data-raw/targeted_tempering/zambezi_agreement.R <lib> <plain_fit.rds> <label>=<fit.rds> ...

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
batches <- as.integer(Sys.getenv("BATCHES", "20"))
plain_fit <- readRDS(a[2])
labels <- moire:::label_matrix(plain_fit$chains[[1]])
labels <- labels[(nrow(labels) %/% 2):nrow(labels), , drop = FALSE]
plain <- apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
sizes <- sort(table(plain), decreasing = TRUE)
groups <- lapply(names(sizes)[-1], function(p) which(plain == as.integer(p)))
names(groups) <- as.integer(sizes[-1])
groups <- groups[c("22", "11")]

route_trace <- function(chain, members) {
  labels <- moire:::label_matrix(chain)
  steps <- seq_along(chain$carried_clones[[1]])
  pairs <- utils::combn(members, 2)
  t(vapply(steps, function(t) {
    carried <- lapply(chain$carried_clones[members], `[[`, t)
    # Recorded clone ids and families are 1-based.
    carried <- lapply(carried, function(c) chain$clone_family[[t]][c])
    names(carried) <- members
    co_family <- vapply(seq_len(ncol(pairs)), function(j) {
      length(intersect(carried[[as.character(pairs[1, j])]],
                       carried[[as.character(pairs[2, j])]])) > 0
    }, logical(1))
    z <- labels[t, ]
    sizes <- tabulate(z)
    minor <- sizes[z] < max(sizes)
    co_population <- z[pairs[1, ]] == z[pairs[2, ]] & minor[pairs[1, ]] & minor[pairs[2, ]]
    c(co_family = mean(co_family), co_population = mean(co_population))
  }, numeric(2)))
}
states <- c("group", "group in a population", "population", "other")
classify <- function(tr) {
  ifelse(tr[, 1] > 0.5 & tr[, 2] > 0.5, states[2],
         ifelse(tr[, 1] > 0.5, states[1], ifelse(tr[, 2] > 0.5, states[3], states[4])))
}
batch_se <- function(x) {
  n <- length(x)
  b <- split(x, cut(seq_len(n), batches, labels = FALSE))
  means <- vapply(b, mean, numeric(1))
  max(sd(means) / sqrt(batches), 1 / n)
}
for (spec in a[-(1:2)]) {
  parts <- strsplit(spec, "=", fixed = TRUE)[[1]]
  fit <- readRDS(parts[2])
  cat(sprintf("\n%s (%d chains, %d records each)\n", parts[1], length(fit$chains),
              length(fit$chains[[1]]$carried_clones[[1]])))
  for (g in names(groups)) {
    s <- lapply(fit$chains, function(chain) classify(route_trace(chain, groups[[g]])))
    cat(sprintf("  %s-sample group\n", g))
    for (st in states) {
      x <- lapply(s, function(v) as.numeric(v == st))
      share <- vapply(x, mean, numeric(1))
      if (all(share == 0)) next
      se <- vapply(x, batch_se, numeric(1))
      pooled <- sum(share / se^2) / sum(1 / se^2)
      chi2 <- sum((share - pooled)^2 / se^2)
      cat(sprintf("    %-22s %s; chi2 %.1f on %d df, p %.2g\n", st,
                  paste(sprintf("%.2f (%.2f)", share, se), collapse = ", "),
                  chi2, length(share) - 1,
                  stats::pchisq(chi2, length(share) - 1, lower.tail = FALSE)))
    }
  }
}
