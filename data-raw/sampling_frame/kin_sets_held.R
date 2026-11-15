# Planted kin sets held, per chain and by a majority of chains, for
# planted_kin.R's fits of one or more floors in one or more <out>
# directories (ADR-0017, step 4). A chain holds a set when its pairs' mean
# post_related is 0.5 or more; a fit holds it when most of its chains do.
#
#   Rscript data-raw/sampling_frame/kin_sets_held.R <lib> <label>=<out>:<floor> ...
#
# e.g. lists0=datan0:p2b100000os1fx0n lists20=datan20:p2b100000os1fx0n.
# Prints sets held of all, chain-sets held, and minutes per fit, per arm,
# then the sets whose holding differs between the arms.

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
    for (r in seq_along(fit$chains)) {
      R <- moire:::related_matrix(fit$chains[r], n, TRUE, FALSE)
      for (s in sort(unique(stats::na.omit(sets)))) {
        m <- which(sets == s)
        rows[[length(rows) + 1]] <- data.frame(
          arm = label, rep = rep, frame = frame, set = s, kind = kinds[m[1]],
          size = length(m), chain = r, related = mean(R[m, m][upper.tri(R[m, m])]),
          minutes = x$minutes
        )
      }
    }
    rm(fit, x)
    gc()
  }
}
d <- do.call(rbind, rows)
d$held <- d$related >= 0.5
by_set <- stats::aggregate(cbind(held, related) ~ arm + rep + frame + set + kind + size,
                           data = d, FUN = mean)
by_set$majority <- by_set$held > 0.5
for (arm in unique(d$arm)) {
  s <- by_set[by_set$arm == arm, ]
  c <- d[d$arm == arm, ]
  cat(sprintf("%-10s sets held %d of %d; chain-sets held %d of %d; %.1f minutes a fit (%.1f to %.1f)\n",
              arm, sum(s$majority), nrow(s), sum(c$held), nrow(c),
              mean(unique(c$minutes)), min(c$minutes), max(c$minutes)))
}
if (length(unique(d$arm)) > 1) {
  w <- stats::reshape(by_set[, c("arm", "rep", "frame", "set", "kind", "size", "held")],
                      idvar = c("rep", "frame", "set", "kind", "size"), timevar = "arm",
                      direction = "wide")
  h <- w[, grep("^held\\.", names(w)), drop = FALSE]
  differ <- apply(h, 1, function(v) length(unique(round(v, 3))) > 1)
  cat("\nSets whose share of chains holding them differs between arms:\n")
  print(w[differ, ], digits = 2, row.names = FALSE)
}
