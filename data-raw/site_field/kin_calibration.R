# Calibration of pairwise relatedness on the planted-kin fits in a directory:
# pairs binned by posterior related probability (all chains pooled), against
# the share that are planted kin (same kin set). Compares fit floors, e.g. the
# formation hold (os1f) against none (os1fn) (ADR-0015 check 4 failed in the
# middle bins at K = 1 without the hold).
# Usage: Rscript kin_calibration.R <lib> <dir> <floor> [<floor> ...], each
# floor as in the fit files (fp2b100000os1f) or without the f.
a <- commandArgs(TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
d <- a[2]
floors <- sub("^f?", "f", a[-(1:2)])  # the fit files name the floor with an f
breaks <- c(0, 0.05, 0.2, 0.4, 0.6, 0.8, 0.95, 1)
for (fl in floors) {
  rows <- list()
  for (f in list.files(d, sprintf("^kinfit_r\\d_(even|uneven)_planted_%s\\.rds$", fl))) {
    rep <- as.integer(sub("kinfit_r(\\d).*", "\\1", f)); frame <- sub("kinfit_r\\d_([a-z]+)_.*", "\\1", f)
    fit <- readRDS(file.path(d, f))$fit
    sim <- readRDS(file.path(d, sprintf("kin_r%d_%s_planted.rds", rep, frame)))
    ids <- match(fit$args$data$sample_ids, sim$sample_ids); ks <- sim$kin_set[ids]; n <- length(ids)
    R <- moire:::related_matrix(fit$chains, n, TRUE, FALSE)
    up <- upper.tri(R)
    truth <- outer(ks, ks, "==")
    truth[is.na(truth)] <- FALSE
    rows[[length(rows) + 1]] <- data.frame(p = R[up], kin = truth[up])
    rm(fit); gc()
  }
  x <- do.call(rbind, rows)
  x$bin <- cut(x$p, breaks, include.lowest = TRUE)
  t <- do.call(rbind, lapply(split(x, x$bin), function(b)
    data.frame(pairs = nrow(b), mean_p = if (nrow(b)) mean(b$p) else NA, kin = if (nrow(b)) mean(b$kin) else NA)))
  cat("\n==", fl, "==\n"); print(t, digits = 3)
}
