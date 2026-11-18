# The simulation gate of descent shares (ADR-0017, step 6), parts (a) and
# (b): on planted_kin.R's data with no kin and with planted clones and
# full sibships, does a fit with `descent_share` call more false close kin
# than one without, and does it keep the planted kin? Reads planted_kin.R's
# fits of one floor from one <out> per arm (DESCENT_SHARE=true or not) and
# reports, per arm and kind of data (kin planted or none), means over
# fits:
#
#   clones, sibs   mean share of steps planted clone pairs and sibship
#                  pairs are close kin (relatedness 0.3 or more; see
#                  descent_relatedness.R)
#   false_close    pairs that aren't planted kin, summed over their share
#                  of steps as close kin
#   false_linked   the same for being in one related group at all
#   by distance    the share of not-kin pairs that are close kin, by the
#                  hosts' distance (km)
#   partial        clones a step at a descent share below a member's
#   outcross       clones a step in an outcross (`outcross`, step 8)
#   coi_mae        mean absolute error of the posterior mean COI
#
#   Rscript data-raw/sampling_frame/descent_gate.R <lib> <floor> <label>=<out> ...
#
# e.g. p2b100000os1fx0n off=datad0 off=datan0 on=datad1 (an arm may read
# several directories).

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
source("data-raw/sampling_frame/descent_relatedness.R")
floor <- a[2]
rows <- list()
for (spec in a[-(1:2)]) {
  label <- sub("=.*", "", spec)
  out <- sub("^[^=]*=", "", spec)
  files <- list.files(out, sprintf("^kinfit_r\\d_(even|uneven)_(planted|none)_f%s\\.rds$", floor))
  for (f in files) {
    m <- regmatches(f, regexec("kinfit_r(\\d)_([a-z]+)_([a-z]+)_", f))[[1]]
    x <- readRDS(file.path(out, f))
    fit <- x$fit
    sim <- readRDS(file.path(out, sprintf("kin_r%s_%s_%s.rds", m[2], m[3], m[4])))
    ids <- match(fit$args$data$sample_ids, sim$sample_ids)
    n <- length(ids)
    sets <- sim$kin_set[ids]
    kinds <- sim$kin_kind[ids]
    R <- lapply(fit$chains, chain_relatedness, n = n)
    close <- Reduce(`+`, lapply(R, `[[`, "close")) / length(R)
    linked <- Reduce(`+`, lapply(R, `[[`, "linked")) / length(R)
    up <- upper.tri(close)
    same <- outer(sets, sets, "==")
    kin <- !is.na(same) & same
    kind <- outer(kinds, kinds, function(u, v) ifelse(u == v, u, NA))
    d <- as.matrix(stats::dist(sim$coordinates[ids, , drop = FALSE]))
    bin <- cut(d[up], c(-Inf, 5, 15, 30, Inf), labels = c("km_0_5", "km_5_15", "km_15_30", "km_30"))
    not_kin <- !kin[up]
    by_bin <- tapply(close[up][not_kin], bin[not_kin], mean)
    partial <- if (is.null(fit$chains[[1]]$clone_descent_share)) {
      0
    } else {
      mean(unlist(lapply(fit$chains, function(ch) {
        vapply(ch$clone_descent_share, function(v) sum(v < 0.97), 0)
      })))
    }
    outcross <- mean(unlist(lapply(fit$chains, function(ch) {
      vapply(ch$clone_outcross, function(v) sum(v > 0L), 0)
    })))
    if (is.nan(outcross)) outcross <- 0
    coi <- summarize_coi(fit)$post_coi_mean
    rows[[length(rows) + 1]] <- data.frame(
      arm = label, data = m[4], rep = as.integer(m[2]), frame = m[3],
      clones = if (any(kind[up] %in% "clone" & kin[up])) mean(close[up][kin[up] & kind[up] %in% "clone"]) else NA,
      sibs = if (any(kind[up] %in% "sibship" & kin[up])) mean(close[up][kin[up] & kind[up] %in% "sibship"]) else NA,
      false_close = sum(close[up][not_kin]), false_linked = sum(linked[up][not_kin]),
      t(by_bin), partial = partial, outcross = outcross,
      coi_mae = mean(abs(coi - sim$sample_cois[ids])), minutes = x$minutes
    )
    rm(fit, x, R)
    gc()
  }
}
d <- do.call(rbind, rows)
d <- d[order(d$data, d$rep, d$frame, d$arm), ]
cat("Per fit\n")
print(d, digits = 3, row.names = FALSE)
cat("\nPer arm and data, mean over fits\n")
measures <- setdiff(names(d), c("arm", "data", "rep", "frame"))
agg <- stats::aggregate(d[measures], d[c("arm", "data")], mean, na.rm = TRUE)
agg$fits <- as.vector(table(paste(d$arm, d$data))[paste(agg$arm, agg$data)])
print(agg[order(agg$data, agg$arm), ], digits = 3, row.names = FALSE)
