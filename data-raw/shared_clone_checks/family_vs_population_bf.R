# How well can a group of related strains tell a clone family from a small
# population of its own? Best case: every member monoclonal, no genotyping
# error, frequencies known. A family is ADR-0015's star (one family founder
# per locus, each member copying it with probability phi, else a draw from p);
# a population is a Dirichlet(theta p) table, members drawn from it (a Polya
# urn, drift F = 1 / (1 + theta)). At F = phi^2 the two give the same pairwise
# identity, so only third and higher moments separate them. Each model's
# parameter is marginalised over a uniform grid. A third truth, offspring of
# one cross (each locus from either of two unrelated parents), is in neither.
#
#   Rscript data-raw/shared_clone_checks/family_vs_population_bf.R

set.seed(1)
num_loci <- 26
num_alleles <- 10
reps <- 400
phi_grid <- seq(0.025, 0.95, by = 0.025)
f_grid <- seq(0.025, 0.975, by = 0.025)

draw_freqs <- function() {
  lapply(seq_len(num_loci), function(l) {
    p <- rgamma(num_alleles, 0.8)
    p / sum(p)
  })
}

star_loglik <- function(x, p, phi) {
  vapply(phi, function(ph) {
    terms <- vapply(seq_along(p), function(f) {
      log(p[f]) + sum(log(ph * (x == f) + (1 - ph) * p[x]))
    }, numeric(1))
    m <- max(terms)
    m + log(sum(exp(terms - m)))
  }, numeric(1))
}

polya_loglik <- function(x, p, f) {
  counts <- tabulate(x, length(p))
  n <- length(x)
  vapply(f, function(ff) {
    theta <- (1 - ff) / ff
    lgamma(theta) - lgamma(theta + n) +
      sum(lgamma(theta * p + counts) - lgamma(theta * p))
  }, numeric(1))
}

log_marginal <- function(ll_by_locus) {
  total <- Reduce(`+`, ll_by_locus)
  m <- max(total)
  m + log(mean(exp(total - m)))
}

simulate_group <- function(truth, n, p, par) {
  lapply(p, function(pl) {
    k <- length(pl)
    switch(truth,
      star = {
        f <- sample.int(k, 1, prob = pl)
        ifelse(runif(n) < par, f, sample.int(k, n, TRUE, pl))
      },
      polya = {
        theta <- (1 - par) / par
        q <- rgamma(k, theta * pl)
        sample.int(k, n, TRUE, q / sum(q))
      },
      cross = {
        parents <- sample.int(k, 2, TRUE, pl)
        parents[sample.int(2, n, TRUE)]
      }
    )
  })
}

log_bf_star <- function(truth, n, par) {
  replicate(reps, {
    p <- draw_freqs()
    x <- simulate_group(truth, n, p, par)
    star <- log_marginal(Map(star_loglik, x, p, MoreArgs = list(phi = phi_grid)))
    polya <- log_marginal(Map(polya_loglik, x, p, MoreArgs = list(f = f_grid)))
    star - polya
  })
}

scenarios <- expand.grid(
  n = c(3, 6, 11, 22),
  truth = c("star", "polya", "cross"),
  stringsAsFactors = FALSE
)
scenarios$par <- c(star = 0.75, polya = 0.75^2, cross = NA)[scenarios$truth]
res <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
  s <- scenarios[i, ]
  bf <- log_bf_star(s$truth, s$n, s$par)
  data.frame(
    truth = s$truth, n = s$n,
    median_log_bf = round(median(bf), 2),
    q10 = round(quantile(bf, 0.1), 2), q90 = round(quantile(bf, 0.9), 2),
    share_right = round(mean(if (s$truth == "star") bf > log(10) else bf < -log(10)), 2)
  )
}))
rownames(res) <- NULL
cat("log Bayes factor, family (star) over population (Polya), 26 loci of 10 alleles\n")
cat("share_right: share with |log BF| > log 10 favouring the truth (cross: favouring Polya)\n")
print(res)
