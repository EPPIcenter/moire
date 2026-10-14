# What a panel can tell about clone families, before any prior: the Bayes
# factor for "two shared clones are of one family" against "unrelated",
# from their founders alone, and how often it clears the bar a prior link
# probability sets.
#
# Under ADR-0015 a clone's founder copies its family founder with
# probability phi, so two clones of one family are identical by descent at a
# locus with probability phi^2 and otherwise independent draws from the
# frequencies: per locus P(x, y) = (1 - phi^2) p_x p_y + phi^2 p_x [x = y].
# The pair's likelihood ratio is a product over loci of (1 - s + s / p_x) on
# a match and (1 - s) on a mismatch, s = phi^2. Founders are taken as known
# (clones with several carriers pin them down) and the founder mismatch
# rate is ignored.
#
# Pairs are drawn at a per-locus IBD rate r: 0 (unrelated), 0.25 (half
# siblings), 0.5 (full siblings by meiosis, ticket 10), and phi^2 for the
# model's own families at phi = 0.6 and 0.85. A pair is linked in the
# posterior majority when its Bayes factor exceeds the prior odds against a
# link, (1 - pi) / pi, with pi the prior probability that two given clones
# share a family: 1 / (1 + delta) under the Chinese restaurant process.
#
# Panels: Zambezi's 26 loci with frequencies from a clone-family fit, and
# Dcifer's Mozambique panel (87 microhaplotypes, MozAfreq.csv), also cut to
# 26 and 50 of its loci. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/family_bayes_factor.R <zambezi_fit.rds> [draws] [phi]
#
# <zambezi_fit.rds> is a run_mcmc() fit of Zambezi with clone families (for
# example zambezi.R's [fit.rds]); [draws] pairs per relationship (default
# 1e6); [phi] the copying rate the Bayes factor is scored at (default 0.65,
# Zambezi's posterior).

suppressMessages(library(moire, lib.loc = Sys.getenv("MOIRE_LIB", .libPaths()[1])))
args <- commandArgs(trailingOnly = TRUE)
fit_path <- args[1]
draws <- if (length(args) >= 2) as.numeric(args[2]) else 1e6
phi <- if (length(args) >= 3) as.numeric(args[3]) else 0.65
s <- phi^2
set.seed(1)

# The fit's frequencies are per population; take the one chain 1 weights
# most (Zambezi's K = 8 fits occupy one).
fit <- readRDS(fit_path)
weights <- rowMeans(do.call(cbind, fit$chains[[1]]$population_weights))
zambezi <- lapply(calculate_med_allele_freqs(fit)[[which.max(weights)]], function(f) {
  f / sum(f)
})
rm(fit)
moz <- read.csv(system.file("extdata", "MozAfreq.csv", package = "dcifer"))
moz <- lapply(split(moz$freq, moz$locus), function(f) f / sum(f))
panels <- list(
  "Zambezi, 26 loci" = zambezi,
  "Mozambique, 26 of 87" = moz[sample.int(length(moz), 26)],
  "Mozambique, 50 of 87" = moz[sample.int(length(moz), 50)],
  "Mozambique, 87 loci" = moz
)

# Log Bayes factors of `draws` pairs at per-locus IBD rate r: at each locus
# the pair matches on allele a with probability r p_a + (1 - r) p_a^2.
log_bf <- function(freqs, r) {
  total <- numeric(draws)
  for (p in freqs) {
    match <- r * p + (1 - r) * p^2
    outcome <- sample.int(length(p) + 1L, draws, replace = TRUE,
                          prob = c(match, max(0, 1 - sum(match))))
    term <- c(log(1 - s + s / p), log(1 - s))
    total <- total + term[outcome]
  }
  total
}

relationships <- c(unrelated = 0, half_siblings = 0.25, full_siblings = 0.5,
                   "family, phi 0.6" = 0.36, "family, phi 0.85" = 0.7225)
# Per-pair prior link probabilities: delta 20 (the default), 100, 1000, and
# delta = c n at n = 100 shared clones for psi = 1 / (1 + c) of 0.1 and 0.3.
pis <- c("delta 20" = 1 / 21, "delta 100" = 1 / 101, "delta 1000" = 1 / 1001,
         "psi 0.3, n 100" = 1 / (1 + 100 * 7 / 3), "psi 0.1, n 100" = 1 / (1 + 100 * 9))

for (name in names(panels)) {
  freqs <- panels[[name]]
  p_match <- mean(vapply(freqs, function(p) sum(p^2), numeric(1)))
  cat(sprintf("\n== %s (mean P(match | unrelated) per locus %.2f), scored at phi %.2f\n",
              name, p_match, phi))
  bf <- lapply(relationships, function(r) log_bf(freqs, r))
  cat("log10 Bayes factor, median [5%, 95%]:\n")
  for (rel in names(bf)) {
    q <- quantile(bf[[rel]], c(0.05, 0.5, 0.95)) / log(10)
    cat(sprintf("  %-18s %6.1f [%6.1f, %6.1f]\n", rel, q[2], q[1], q[3]))
  }
  cat("Share of pairs linked at each prior (false-link rate for unrelated):\n")
  tab <- sapply(pis, function(pi) {
    bar <- log((1 - pi) / pi)
    vapply(bf, function(b) mean(b > bar), numeric(1))
  })
  print(signif(tab, 2))
  cat(sprintf("Expected chance links among 10 / 100 shared clones (45 / 4950 pairs): %s\n",
              paste(sprintf("%s: %.2g / %.2g", names(pis), 45 * tab["unrelated", ],
                            4950 * tab["unrelated", ]), collapse = "; ")))
}
