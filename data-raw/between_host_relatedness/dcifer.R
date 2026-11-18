# How much between-host relatedness is there, and is it clonal? Pairwise
# IBD between infections with Dcifer (Gerlovina et al. 2022), given
# MOIRE's estimates of COI and allele frequencies from a K = 1 fit, or
# with ESTIMATES=dcifer Dcifer's own (getCOI() and calcAfreq()), so that
# nothing of MOIRE's is in it.
#
#   Rscript data-raw/between_host_relatedness/dcifer.R <lib> <region> <out.rds> [n] [k_fit.rds]
#
# <lib> holds the moire build; <region> is a Region of namibia_data, or
# all. With [n], a random n of the region's samples are used (seed 1), so
# regions compare at equal size. With [k_fit.rds], a fit with num_populations > 1 on
# the same samples (data-raw/population_mixing/fit.R), the report also
# gives the mean relatedness within each of its chain-1 populations.
# MOIRE_CHECK_SWEEPS sets the K = 1 fit's burn-in and samples (default
# 5000 each); the fit is kept beside <out.rds> as <out>_k1.rds and read
# from there if it exists. CORES (default 1) processes share Dcifer's
# pairs, and VERBOSE=true prints the fit's progress and the pairs'. Needs
# the dcifer package.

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
cores <- as.integer(Sys.getenv("CORES", "1"))
verbose <- Sys.getenv("VERBOSE") == "true"

long <- as.data.frame(moire::namibia_data)
if (region != "all") long <- long[long$Region == region, ]
long <- long[, c("sample_id", "locus", "allele")]
if (!is.na(n_keep)) {
  set.seed(1)
  ids <- unique(long$sample_id)
  long <- long[long$sample_id %in% sample(ids, min(n_keep, length(ids))), ]
}
data <- load_long_form_data(long, warn_uninformative = FALSE)

started <- Sys.time()
own <- Sys.getenv("ESTIMATES", "moire") == "dcifer"
# Dcifer's data, on the loci MOIRE kept.
dsmp <- formatDat(long, "sample_id", "locus", "allele")
dsmp <- lapply(dsmp, function(s) s[data$loci])
dsmp <- dsmp[as.character(data$sample_ids)]
if (own) {
  coi <- getCOI(dsmp, lrank = 2)
  afreq <- calcAfreq(dsmp, coi, tol = 1e-5)
  coi_source <- "Dcifer's own COI and frequencies"
} else {
  # MOIRE at K = 1: per-sample COI and the population's allele frequencies.
  k1_path <- sub("\\.rds$", "_k1.rds", out)
  if (file.exists(k1_path)) {
    fit <- readRDS(k1_path)
  } else {
    fit <- run_mcmc(data, burnin = sweeps, samples_per_chain = sweeps, thin = 5,
                    seed = 2026L, verbose = verbose)
    saveRDS(fit, k1_path)
  }
  coi_moire <- summarize_coi(fit)
  freqs <- calculate_med_allele_freqs(fit)
  afreq <- lapply(seq_along(data$loci), function(l) {
    f <- freqs[[l]] / sum(freqs[[l]])
    setNames(f, names(data$data[[l]][[1]]))
  })
  names(afreq) <- data$loci

  # Dcifer's likelihood has no genotyping error, so a sample's COI is at
  # least its Dcifer estimate (the second largest allele count over loci).
  matched <- matchAfreq(dsmp, afreq)
  dsmp <- matched$dsmp
  afreq <- matched$afreq
  coi <- pmax(round(coi_moire$post_coi_med), getCOI(dsmp, lrank = 2), 1L)
  coi_source <- sprintf("MOIRE mean COI %.2f", mean(coi_moire$post_coi_med))
}
names(coi) <- names(dsmp)

# ibdDat(dsmp, coi, afreq, pval = TRUE, rnull = 0, nr = 1000), its pairs a
# sample's row at a time over `cores` processes: the rows are dealt out in
# turn, since a later row has more pairs.
ibd_rows <- function(dsmp, coi, afreq, cores, nr = 1000) {
  log_afreq <- lapply(afreq, log)
  n <- length(dsmp)
  one_row <- function(ix) {
    vapply(seq_len(ix - 1), function(iy) {
      rxy <- ibdPair(list(dsmp[[ix]], dsmp[[iy]]), c(coi[ix], coi[iy]), log_afreq,
                     M = 1, pval = TRUE, confreg = FALSE, rnull = 0, side = "right",
                     mnewton = TRUE, freqlog = TRUE, tol = 1 / nr,
                     nloc = length(log_afreq))
      c(rxy$rhat, rxy$pval)
    }, numeric(2))
  }
  batches <- split(2:n, rep_len(seq_len(ceiling((n - 1) / 40)), n - 1))
  done <- parallel::mclapply(seq_along(batches), function(b) {
    rows <- lapply(batches[[b]], one_row)
    if (verbose) message(sprintf("pairs: batch %d of %d", b, length(batches)))
    rows
  }, mc.cores = cores, mc.preschedule = FALSE)
  failed <- vapply(done, inherits, logical(1), "try-error")
  if (any(failed)) stop(done[[which(failed)[1]]])
  res <- array(NA_real_, c(n, n, 2),
               dimnames = list(names(dsmp), names(dsmp), c("estimate", "p_value")))
  for (b in seq_along(batches)) {
    for (k in seq_along(batches[[b]])) {
      ix <- batches[[b]][k]
      res[ix, seq_len(ix - 1), ] <- t(done[[b]][[k]])
    }
  }
  res
}
res <- ibd_rows(dsmp, coi, afreq, cores)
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
cat(sprintf("  %s; Dcifer COI used: mean %.2f\n", coi_source, mean(coi)))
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

saveRDS(list(region = region, estimates = if (own) "dcifer" else "moire",
             coi = coi, afreq = afreq, rhat = rhat,
             pval = pval, clonal = clonal, within_population = within_population,
             minutes = minutes), out)
