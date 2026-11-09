# Per-chain relatedness of planted kin sets, fits started from kin (os1fk)
# against fresh fits (os1f). Usage: edit d and lib.loc, then Rscript.

suppressMessages(library(moire, lib.loc = "/tmp/sf/lib_now"))
d <- "/tmp/sf/kstart"
out <- list()
for (f in list.files(d, "^kinfit_r\\d_(even|uneven)_planted_fp2b100000os1fk?\\.rds$")) {
  rep <- as.integer(sub("kinfit_r(\\d).*", "\\1", f)); frame <- sub("kinfit_r\\d_([a-z]+)_.*", "\\1", f)
  start <- if (grepl("fk\\.rds$", f)) "kin" else "fresh"
  fit <- readRDS(file.path(d, f))$fit
  sim <- readRDS(file.path(d, sprintf("kin_r%d_%s_planted.rds", rep, frame)))
  ids <- match(fit$args$data$sample_ids, sim$sample_ids); ks <- sim$kin_set[ids]; n <- length(ids)
  for (c in seq_along(fit$chains)) {
    R <- moire:::related_matrix(fit$chains[c], n, TRUE, FALSE)
    for (s in sort(unique(na.omit(ks)))) {
      m <- which(ks == s); v <- R[m, m][upper.tri(R[m, m])]
      out[[length(out) + 1]] <- data.frame(rep, frame, start, chain = c, set = s, related = mean(v))
    }
  }
  rm(fit); gc(); cat(f, "\n")
}
out <- do.call(rbind, out)
saveRDS(out, file.path(d, "per_chain.rds"))
w <- reshape(out, idvar = c("rep", "frame", "set", "start"), timevar = "chain", direction = "wide")
w$mean <- rowMeans(w[, grep("related", names(w))])
w <- w[order(w$frame, w$rep, w$set, w$start), ]
keep <- with(w, ave(mean, rep, frame, set, FUN = min) < 0.5)
print(w[keep, ], digits = 2, row.names = FALSE)
