# Per-chain relatedness of planted kin sets for the os1f fits in /tmp/sf/kstart:
# fresh (os1f), from kin (os1fk), kin-table moves (os1fx), moves without the
# shift (os1fx0), no formation hold (os1fn), the moves with the sib kind and
# no hold (os1fx0n). Edit d and lib.loc, then Rscript.

suppressMessages(library(moire, lib.loc = "/tmp/sf/lib_sib"))
d <- "/tmp/sf/kstart"
out <- list()
for (f in list.files(d, "^kinfit_r\\d_(even|uneven)_planted_fp2b100000os1f(k|x|x0|n|x0n)?\\.rds$")) {
  rep <- as.integer(sub("kinfit_r(\\d).*", "\\1", f)); frame <- sub("kinfit_r\\d_([a-z]+)_.*", "\\1", f)
  start <- if (grepl("fx0n\\.rds$", f)) "moves_nohold" else if (grepl("fk\\.rds$", f)) "kin" else if (grepl("fx\\.rds$", f)) "moves" else if (grepl("fx0\\.rds$", f)) "noshift" else if (grepl("fn\\.rds$", f)) "nohold" else "fresh"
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
saveRDS(out, file.path(d, "per_chain6.rds"))
w <- reshape(out, idvar = c("rep", "frame", "set", "start"), timevar = "chain", direction = "wide")
w$mean <- rowMeans(w[, grep("related", names(w))])
w <- w[order(w$frame, w$rep, w$set, w$start), ]
keep <- with(w, ave(mean, rep, frame, set, FUN = min) < 0.5)
print(w[keep, ], digits = 2, row.names = FALSE)
