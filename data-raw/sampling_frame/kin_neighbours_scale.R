# Do the kin moves' partner lists (`kin_neighbours`) recover planted kin
# better than uniform draws, and does the difference grow with the number
# of hosts? Reads planted_kin.R's fits of the same data sets fitted in two
# or more arms (one <out> per arm, the data sets identical) and reports
# continuous measures, per fit and per arm, no thresholds:
#
#   kin      mean post_related over planted kin pairs (clone, sibship)
#   false    expected false kin pairs: post_related summed over pairs that
#            aren't planted kin
#   spread   between-chain sd of post_related over planted kin pairs,
#            averaged over pairs: how much chains disagree on the truth
#   minutes  wall time of the fit
#
#   Rscript data-raw/sampling_frame/kin_neighbours_scale.R <lib> <label>=<out>:<floor> ...
#
# e.g. lists0=datas1000n0:p2b100000os1fx0n lists20=datas1000n20:p2b100000os1fx0n.

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
rows <- list()
for (spec in a[-1]) {
  label <- sub("=.*", "", spec)
  out <- sub(":.*", "", sub("^[^=]*=", "", spec))
  floor <- sub(".*:", "", spec)
  files <- list.files(out, sprintf("^kinfit_r\\d_(even|uneven)_planted_f%s\\.rds$", floor))
  for (f in files) {
    rep <- as.integer(sub("kinfit_r(\\d).*", "\\1", f))
    frame <- sub("kinfit_r\\d_([a-z]+)_.*", "\\1", f)
    x <- readRDS(file.path(out, f))
    fit <- x$fit
    sim <- readRDS(file.path(out, sprintf("kin_r%d_%s_planted.rds", rep, frame)))
    ids <- match(fit$args$data$sample_ids, sim$sample_ids)
    sets <- sim$kin_set[ids]
    kinds <- sim$kin_kind[ids]
    n <- length(ids)
    up <- upper.tri(matrix(0, n, n))
    same <- outer(sets, sets, "==")
    kin <- !is.na(same) & same
    kind <- outer(kinds, kinds, function(u, v) ifelse(u == v, u, NA))
    per_chain <- vapply(seq_along(fit$chains), function(r) {
      moire:::related_matrix(fit$chains[r], n, TRUE, FALSE)[up]
    }, numeric(sum(up)))
    pooled <- rowMeans(per_chain)
    k <- kin[up]
    accept <- Reduce(`+`, lapply(fit$chains, function(ch) {
      ar <- unlist(ch$acceptance_rates)
      ar[grepl("^kin_.*_accept$", names(ar))]
    }))
    rows[[length(rows) + 1]] <- data.frame(
      arm = label, rep = rep, frame = frame, hosts = n,
      kin_clone = mean(pooled[k & kind[up] %in% "clone"]),
      kin_sib = mean(pooled[k & kind[up] %in% "sibship"]),
      false = sum(pooled[!k]),
      spread = mean(apply(per_chain[k, , drop = FALSE], 1, stats::sd)),
      kin_accepts = sum(accept),
      minutes = x$minutes
    )
    rm(fit, x, per_chain)
    gc()
  }
}
d <- do.call(rbind, rows)
d <- d[order(d$rep, d$frame, d$arm), ]
cat("Per fit\n")
print(d, digits = 3, row.names = FALSE)
cat("\nPer arm, mean over fits\n")
print(stats::aggregate(cbind(kin_clone, kin_sib, false, spread, kin_accepts, minutes) ~ arm + hosts,
                       data = d, FUN = mean), digits = 3, row.names = FALSE)
arms <- unique(d$arm)
if (length(arms) == 2) {
  w <- merge(d[d$arm == arms[1], ], d[d$arm == arms[2], ], by = c("rep", "frame", "hosts"))
  cat(sprintf("\nPaired, %s minus %s, over %d data sets: mean (min to max)\n",
              arms[2], arms[1], nrow(w)))
  for (m in c("kin_clone", "kin_sib", "false", "spread")) {
    diff <- w[[paste0(m, ".y")]] - w[[paste0(m, ".x")]]
    cat(sprintf("  %-10s %+.3f (%+.3f to %+.3f)\n", m, mean(diff), min(diff), max(diff)))
  }
}
