# ADR-0016, ticket 16: the population-group exchange's attempts and
# acceptances by direction and chain, over the whole run (burn-in
# included), of fits run with group_exchange = TRUE.
#
#   Rscript data-raw/exchange_move/acceptance.R <lib> <label>=<fit.rds> ...

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
for (arg in a[-1]) {
  parts <- strsplit(arg, "=", fixed = TRUE)[[1]]
  fit <- readRDS(parts[2])
  if (!is.null(fit$fit)) fit <- fit$fit
  rows <- t(vapply(fit$chains, function(chain) {
    r <- chain$acceptance_rates[[1]]
    c(absorb_accept = r$absorb_accept, absorb_attempt = r$absorb_attempt,
      release_accept = r$release_accept, release_attempt = r$release_attempt)
  }, numeric(4)))
  rows <- cbind(rows,
                absorb_rate = rows[, 1] / rows[, 2],
                release_rate = rows[, 3] / rows[, 4])
  cat(parts[1], "\n")
  print(signif(rows, 3))
}
