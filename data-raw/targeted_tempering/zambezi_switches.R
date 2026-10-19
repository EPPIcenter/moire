# ADR-0016, ticket 14: per chain, where the plain fit's 22- and 11-sample
# groups are at each recorded step, and how often that changes. A step is
# "group" when most of the group's pairs are co-family and few share a
# population other than the main one, "population" the reverse, "group in
# a population" when most pairs are both, else "other" (pairs as
# zambezi_groups.R's route_trace counts them). Switches count changes
# between the three named states, "other" steps dropped.
#
#   Rscript data-raw/targeted_tempering/zambezi_switches.R <lib> <plain_fit.rds> <label>=<fit.rds> ...

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
plain_fit <- readRDS(a[2])
ids <- plain_fit$args$data$sample_ids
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
for (spec in a[-(1:2)]) {
  parts <- strsplit(spec, "=", fixed = TRUE)[[1]]
  fit <- readRDS(parts[2])
  cat(sprintf("\n%s (%d chains)\n", parts[1], length(fit$chains)))
  for (g in names(groups)) {
    cat(sprintf("  %s-sample group\n", g))
    for (i in seq_along(fit$chains)) {
      s <- classify(route_trace(fit$chains[[i]], groups[[g]]))
      shares <- table(factor(s, states)) / length(s)
      named <- s[s != "other"]
      cat(sprintf("    chain %d: %s; switches %d\n", i,
                  paste(sprintf("%s %.2f", states, shares)[shares > 0], collapse = ", "),
                  sum(named[-1] != named[-length(named)])))
    }
  }
}
