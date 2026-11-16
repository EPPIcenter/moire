# What a panel lets the model call a relative when the descent share is
# summed out (ADR-0017, step 6). One clone against a related group's two
# known parents: at each locus its founder is one of the parents' alleles
# with probability kappa + (1 - kappa) c, c the chance an unrelated
# strain's allele is one of them. The evidence for "a relative, kappa
# unknown" (kappa uniform on (0, 1), summed out on a grid) against
# "unrelated" (kappa = 0), simulated at true kappa 0 to 1, for panels of
# 12, 26 and 100 loci whose c is spread as on the Namibia panel (mean
# 0.45, 0.15 to 0.83) and for 26 SNPs at minor allele frequency 0.3. The
# last column is the smallest kappa whose median evidence passes prior
# odds of 100 to 1. Idealised: the clone's founders and the parents are
# taken as known.
#
#   Rscript data-raw/sampling_frame/descent_share_evidence.R

set.seed(1)
cl26 <- c(0.15, 0.2, 0.22, 0.25, 0.28, 0.3, 0.32, 0.35, 0.36, 0.38, 0.4, 0.42, 0.44, 0.45, 0.47, 0.5, 0.52, 0.55, 0.57, 0.6, 0.62, 0.65, 0.7, 0.75, 0.8, 0.83)  # spread like the Namibia panel, mean 0.45
grid <- (seq_len(400) - 0.5) / 400
lbf <- function(hit, cl) {
  ll <- vapply(grid, function(k) sum(ifelse(hit, log(k + (1 - k) * cl), log((1 - k) * (1 - cl)))), 0)
  l0 <- sum(ifelse(hit, log(cl), log(1 - cl)))
  m <- max(ll); (m + log(mean(exp(ll - m)))) - l0
}
panels <- list("12 loci" = sample(cl26, 12), "26 loci (this panel)" = cl26, "100 loci" = rep(cl26, length.out = 100), "26 SNPs" = rep(1 - (0.3 * 0.49 + 0.7 * 0.09), 26))
cat(sprintf("%-22s %s\n", "", "true kappa:    0      0.25     0.5     0.75     1    | smallest kappa called a relative half the time at prior odds 100:1"))
for (p in names(panels)) { cl <- panels[[p]]
  res <- sapply(c(0, .25, .5, .75, 1), function(k) { b <- replicate(1500, lbf(runif(length(cl)) < k + (1 - k) * cl, cl)); c(median(b), mean(b > log(100))) })
  ks <- seq(0.05, 1, by = 0.05)
  half <- ks[which(sapply(ks, function(k) median(replicate(300, lbf(runif(length(cl)) < k + (1 - k) * cl, cl))) > log(100)))[1]]
  cat(sprintf("%-22s median log BF %6.1f %7.1f %7.1f %7.1f %7.1f | %.2f\n", p, res[1, 1], res[1, 2], res[1, 3], res[1, 4], res[1, 5], half))
  cat(sprintf("%-22s share above 100:1 %5.3f %7.2f %7.2f %7.2f %7.2f\n", "", res[2, 1], res[2, 2], res[2, 3], res[2, 4], res[2, 5])) }
