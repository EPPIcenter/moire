# How much between-host relatedness is there, and is it clonal? Pairwise
# IBD between infections with Dcifer (Gerlovina et al. 2022), given
# MOIRE's estimates of COI and allele frequencies from a K = 1 fit.
#
#   Rscript data-raw/between_host_relatedness/dcifer.R <lib> <region> <out.rds> [n] [k_fit.rds]
#
# <lib> holds the moire build; <region> is a Region of namibia_data. With
# [n], a random n of the region's samples are used (seed 1), so regions
# compare at equal size. With [k_fit.rds], a fit with num_populations > 1 on
# the same samples (data-raw/population_mixing/fit.R), the report also
# gives the mean relatedness within each of its chain-1 populations.
# MOIRE_CHECK_SWEEPS sets the K = 1 fit's burn-in and samples (default
# 5000 each). Needs the dcifer package.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
region <- args[2]
out <- args[3]
n_keep <- if (length(args) >= 4 && args[4] != "all") as.integer(args[4]) else NA
k_fit_path <- if (length(args) >= 5) args[5] else NA
suppressMessages({
  library(moire, lib.loc = lib)
  library(dcifer)
})
sweeps <- as.integer(Sys.getenv("MOIRE_CHECK_SWEEPS", "5000"))

long <- as.data.frame(moire::namibia_data)
long <- long[long$Region == region, c("sample_id", "locus", "allele")]
if (!is.na(n_keep)) {
  set.seed(1)
  ids <- unique(long$sample_id)
  long <- long[long$sample_id %in% sample(ids, min(n_keep, length(ids))), ]
}
data <- load_long_form_data(long)

# MOIRE at K = 1: per-sample COI and the population's allele frequencies.
started <- Sys.time()
fit <- run_mcmc(data, burnin = sweeps, samples_per_chain = sweeps, thin = 5,
                seed = 2026L, verbose = FALSE)
coi_moire <- summarize_coi(fit)
freqs <- calculate_med_allele_freqs(fit)
afreq <- lapply(seq_along(data$loci), function(l) {
  f <- freqs[[l]] / sum(freqs[[l]])
  setNames(f, names(data$data[[l]][[1]]))
})
names(afreq) <- data$loci

# Dcifer's data, on the loci MOIRE kept. Its likelihood has no genotyping
# error, so a sample's COI is at least its Dcifer estimate (the second
# largest allele count over loci).
dsmp <- formatDat(long, "sample_id", "locus", "allele")
dsmp <- lapply(dsmp, function(s) s[data$loci])
dsmp <- dsmp[as.character(data$sample_ids)]
matched <- matchAfreq(dsmp, afreq)
dsmp <- matched$dsmp
afreq <- matched$afreq
coi <- pmax(round(coi_moire$post_coi_med), getCOI(dsmp, lrank = 2), 1L)
names(coi) <- names(dsmp)

res <- ibdDat(dsmp, coi, afreq, pval = TRUE, rnull = 0, nr = 1000)
rhat <- res[, , "estimate"]
pval <- res[, , "p_value"]
pairs <- which(lower.tri(rhat), arr.ind = TRUE)
r <- rhat[pairs]
p <- pval[pairs]
q <- p.adjust(p, "BH")
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))

# Near-clonal clusters: connected components of significant pairs with
# relatedness at least 0.9.
clonal_components <- function(threshold) {
  keep <- q < 0.05 & r >= threshold
  edges <- pairs[keep, , drop = FALSE]
  parent <- seq_len(nrow(rhat))
  find <- function(x) {
    while (parent[x] != x) x <- parent[x]
    x
  }
  for (e in seq_len(nrow(edges))) {
    a <- find(edges[e, 1])
    b <- find(edges[e, 2])
    if (a != b) parent[a] <- b
  }
  roots <- vapply(seq_along(parent), find, integer(1))
  sizes <- table(roots)
  list(roots = roots, sizes = sort(as.integer(sizes[sizes > 1]), decreasing = TRUE))
}
clonal <- clonal_components(0.9)

cat(sprintf("%s: %d samples, %d pairs, %.1f minutes\n",
            region, nrow(rhat), length(r), minutes))
cat(sprintf("  MOIRE mean COI %.2f; Dcifer COI used: mean %.2f\n",
            mean(coi_moire$post_coi_med), mean(coi)))
cat(sprintf("  pairs related (BH q < 0.05): %.2f%%; with r >= 0.5: %.2f%%; r >= 0.9: %.2f%%\n",
            100 * mean(q < 0.05), 100 * mean(q < 0.05 & r >= 0.5),
            100 * mean(q < 0.05 & r >= 0.9)))
cat(sprintf("  samples with at least one related partner: %.1f%%; near-clonal partner: %.1f%%\n",
            100 * mean(seq_len(nrow(rhat)) %in% pairs[q < 0.05, ]),
            100 * mean(seq_len(nrow(rhat)) %in% pairs[q < 0.05 & r >= 0.9, ])))
cat(sprintf("  near-clonal clusters (r >= 0.9): %d, holding %d samples; sizes %s\n",
            length(clonal$sizes), sum(clonal$sizes),
            paste(head(clonal$sizes, 15), collapse = " ")))

within_population <- NULL
if (!is.na(k_fit_path)) {
  kfit <- readRDS(k_fit_path)
  ch <- kfit$chains[[1]]
  steps <- length(ch$population_labels[[1]])
  z <- setNames(vapply(ch$population_labels, `[[`, integer(1), steps),
                kfit$args$data$sample_ids)[names(dsmp)]
  within_population <- do.call(rbind, lapply(sort(unique(z)), function(k) {
    idx <- which(z == k)
    in_pairs <- pairs[, 1] %in% idx & pairs[, 2] %in% idx
    data.frame(population = k, samples = length(idx),
               mean_r = mean(r[in_pairs]),
               near_clonal = mean(q[in_pairs] < 0.05 & r[in_pairs] >= 0.9))
  }))
  cat("  relatedness within the populations of the K > 1 fit (chain 1, last draw):\n")
  print(within_population, row.names = FALSE, digits = 2)
}

saveRDS(list(region = region, coi = coi, afreq = afreq, rhat = rhat,
             pval = pval, clonal = clonal, within_population = within_population,
             minutes = minutes), out)
