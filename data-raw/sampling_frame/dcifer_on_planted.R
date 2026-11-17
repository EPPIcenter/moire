# Dcifer on a planted_kin.R data set, run as data-raw/between_host_relatedness/
# dcifer.R runs it on the Namibia data: COI and allele frequencies from a
# one-population MOIRE fit with no clone sharing, then Dcifer's pairwise
# estimate and p-value for every pair. For summary_gate.R, which reads it
# beside shared descent against the planted kin: on the real data the two
# differ and neither is the truth, here the truth is known.
#
#   Rscript data-raw/sampling_frame/dcifer_on_planted.R <lib> <sim.rds> <out.rds>
#
# MOIRE_CHECK_SWEEPS sets the fit's burn-in and samples (default 5000 each).

a <- commandArgs(trailingOnly = TRUE)
suppressMessages({
  library(moire, lib.loc = a[1])
  library(dcifer)
})
sim <- readRDS(a[2])
sweeps <- as.integer(Sys.getenv("MOIRE_CHECK_SWEEPS", "5000"))

started <- Sys.time()
fit <- run_mcmc(sim, is_missing = sim$is_missing, burnin = sweeps, samples_per_chain = sweeps,
                thin = 5, seed = 2026L, verbose = FALSE)
ids <- as.character(fit$args$data$sample_ids)
loci <- fit$args$data$loci
at <- match(ids, sim$sample_ids)
freqs <- calculate_med_allele_freqs(fit)
afreq <- lapply(seq_along(loci), function(l) {
  f <- freqs[[l]] / sum(freqs[[l]])
  stats::setNames(f, names(sim$data[[match(loci[l], sim$loci)]][[1]]))
})
names(afreq) <- loci

# Dcifer's data: per sample, per locus, the alleles seen (1) or not (0).
dsmp <- lapply(at, function(i) {
  stats::setNames(lapply(match(loci, sim$loci), function(l) sim$data[[l]][[i]]), loci)
})
names(dsmp) <- ids
matched <- matchAfreq(dsmp, afreq)
dsmp <- matched$dsmp
afreq <- matched$afreq
# Dcifer's likelihood has no genotyping error, so a sample's COI is at
# least Dcifer's own estimate of it.
coi <- pmax(round(summarize_coi(fit)$post_coi_med), getCOI(dsmp, lrank = 2), 1L)
names(coi) <- ids

res <- ibdDat(dsmp, coi, afreq, pval = TRUE, rnull = 0, nr = 1000)
rhat <- res[, , "estimate"]
pval <- res[, , "p_value"]
dimnames(rhat) <- dimnames(pval) <- list(ids, ids)
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
saveRDS(list(coi = coi, afreq = afreq, rhat = rhat, pval = pval, minutes = minutes), a[3])
cat(sprintf("%d samples, %.1f minutes\n", length(ids), minutes))
