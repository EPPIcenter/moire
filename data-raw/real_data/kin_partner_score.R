# Can a fixed score from the data, computed once, find a sample's kin
# among thousands? The kin moves (src/kin_tables.cpp) draw a pair's
# partner, or a carrier's clone, uniformly, so their chance of proposing
# true kin falls as one over the sample count. A partner drawn from a
# fixed, data-only score keeps the moves exact (the proposal does not
# depend on the state). This scores every pair and asks where the pairs a
# fit calls kin in every chain rank among each sample's candidates.
#
# The score of j for i: over loci observed in both, -log of the chance
# that a random host of j's allele count shares an allele with i at that
# locus when they share one, and log(eps) when they share none (dropout
# and error). The chance is 1 - prod_{a in A_i} (1 - f_a)^{n_j}, with f
# the alleles' frequencies from presence counts and n_j j's allele count
# at the locus. Symmetrised by taking the mean of (i, j) and (j, i).
#
#   Rscript data-raw/real_data/kin_partner_score.R <lib> <fit.rds> <agreement.rds>

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
x <- readRDS(a[2])
agree <- readRDS(a[3])
long <- as.data.frame(moire::namibia_data)
if (x$region != "all") long <- long[long$Region == x$region, ]
data <- load_long_form_data(long[, c("sample_id", "locus", "allele")],
                            warn_uninformative = FALSE)
stopifnot(identical(as.character(data$sample_ids),
                    as.character(x$fit$args$data$sample_ids)))
n <- length(data$sample_ids)
log_eps <- as.numeric(Sys.getenv("LOG_EPS", "-3"))

score <- matrix(0, n, n)
for (l in seq_along(data$loci)) {
  X <- t(vapply(data$data[[l]], function(v) as.numeric(v > 0), numeric(length(data$data[[l]][[1]]))))
  seen <- !data$is_missing[l, ] & rowSums(X) > 0
  f <- colSums(X[seen, , drop = FALSE]) + 0.5
  f <- f / sum(f)
  s_i <- as.vector(X %*% log1p(-f))       # log prod_{a in A_i} (1 - f_a)
  n_j <- rowSums(X)
  chance <- -expm1(outer(s_i, n_j))        # [i, j]: 1 - prod (1 - f_a)^{n_j}
  shared <- tcrossprod(X) > 0
  term <- ifelse(shared, -log(pmax(chance, 1e-12)), log_eps)
  both <- outer(seen, seen, `&`)
  term[!both] <- 0
  score <- score + (term + t(term)) / 2
}
diag(score) <- -Inf

kin <- matrix(FALSE, n, n)
up <- which(upper.tri(kin), arr.ind = TRUE)
all_kin <- apply(agree$per_pair, 1, min) > 0.5
kin[up[all_kin, , drop = FALSE]] <- TRUE
kin <- kin | t(kin)
cat(sprintf("%s: %d samples; %d kin pairs (every chain above 0.5); samples with kin %d\n",
            x$region, n, sum(all_kin), sum(rowSums(kin) > 0)))

rank_in_row <- t(apply(-score, 1, rank, ties.method = "average"))
r <- rank_in_row[kin]
for (k in c(5, 10, 20, 50, 100)) {
  cat(sprintf("  kin within the top %3d of their partner's list: %.3f (uniform %.3f)\n",
              k, mean(r <= k), k / (n - 1)))
}
cat(sprintf("  median rank of a kin partner %.0f of %d\n", median(r), n - 1))
# Per sample with kin: the share of a draw's probability on its kin, for
# a draw from the top K uniformly.
for (k in c(10, 20, 50)) {
  hit <- vapply(which(rowSums(kin) > 0), function(i) {
    mean(kin[i, order(-score[i, ])[seq_len(k)]])
  }, numeric(1))
  cat(sprintf("  draw uniformly from the top %d: chance of a kin partner, median over samples %.2f, mean %.2f (uniform: %.4f)\n",
              k, median(hit), mean(hit), mean(rowSums(kin)[rowSums(kin) > 0]) / (n - 1)))
}
