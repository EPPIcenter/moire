#!/usr/bin/env Rscript
# How often a sample's relatedness interval holds the pedigree's value, by
# that value, for the equal-tailed 95% interval summarize_relatedness()
# reports and for the shortest 95% interval of the same draws (highest
# posterior density, for a unimodal posterior). A truth of 0 sits on the
# boundary, where an equal-tailed interval cannot reach it; the shortest
# interval can (ADR-0014, amended 2026-11-29).
#
# Reads the whole fits and the rich summaries paper1_rich.R writes, from
# <dir>/fits and <dir>/rich. Samples with every strain above 5% of its reads
# only (below that the data drop strains, a separate failure).
#
# Usage, from the package root:
#   Rscript data-raw/transmission_sim/paper1_interval_compare.R <lib> <dir> [scheme] [loci] [arm]

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
dir <- args[2]
scheme <- if (length(args) >= 3) args[3] else "facility"
loci <- if (length(args) >= 4) as.integer(args[4]) else 26L
arm <- if (length(args) >= 5) args[5] else "paper_cnt"
if (nzchar(lib) && lib != "-") suppressMessages(library(moire, lib.loc = lib)) else suppressMessages(library(moire))

shortest <- function(x, level = 0.95) {
  x <- sort(x[is.finite(x)])
  n <- length(x)
  if (!n) return(c(NA_real_, NA_real_))
  k <- max(1L, ceiling(level * n))
  if (k >= n) return(range(x))
  width <- x[k:n] - x[1:(n - k + 1L)]
  i <- which.min(width)
  c(x[i], x[i + k - 1L])
}

pattern <- sprintf("^rich_paper1_%s_s[0-9]+_l%03d_%s\\.rds$", scheme, loci, arm)
rich_files <- sort(list.files(file.path(dir, "rich"), pattern, full.names = TRUE))
if (!length(rich_files)) stop("no rich files for this cell in ", dir)

rows <- do.call(rbind, lapply(rich_files, function(rf) {
  ff <- file.path(dir, "fits", sub("^rich_", "fit_", basename(rf)))
  if (!file.exists(ff)) {
    message("no fit for ", basename(rf))
    return(NULL)
  }
  r <- readRDS(rf)
  fit <- readRDS(ff)
  model <- getFromNamespace("fit_model", "moire")(fit)
  draws_of <- getFromNamespace("multi_strain_relatedness", "moire")
  st <- r$extras$strain_table
  idx <- as.integer(sub("^L", "", r$loci))
  coi <- r$true_coi
  lin <- r$extras$lineages$depth_20[, idx, drop = FALSE]
  truth <- rowMeans((coi - lin) / pmax(coi - 1, 1))
  min_weight <- as.numeric(tapply(st$weight, st$sample, min)[as.character(seq_along(coi))])
  # Sample order of the fit is the order of r$sample_ids.
  s_fit <- match(r$sample_ids, fit$args$data$sample_ids)
  out <- lapply(seq_along(coi), function(i) {
    if (coi[i] < 2 || min_weight[i] <= 0.05) return(NULL)
    d <- unlist(lapply(fit$chains, function(ch) draws_of(ch, s_fit[i], model)))
    d <- d[is.finite(d)]
    if (length(d) < 20) return(NULL)
    et <- unname(quantile(d, c(0.025, 0.975)))
    hd <- shortest(d)
    data.frame(seed = r$meta$seed, truth = truth[i], mean = mean(d),
               et_lo = et[1], et_hi = et[2], hd_lo = hd[1], hd_hi = hd[2])
  })
  message("done ", basename(ff))
  do.call(rbind, out)
}))

rows$bin <- cut(rows$truth, c(-Inf, 0.01, 0.1, 0.25, 0.5, Inf),
                labels = c("< 0.01", "0.01-0.1", "0.1-0.25", "0.25-0.5", "> 0.5"))
held <- function(lo, hi) rows$truth >= lo & rows$truth <= hi
rows$et_cover <- held(rows$et_lo, rows$et_hi)
rows$hd_cover <- held(rows$hd_lo, rows$hd_hi)

cat(sprintf("%s sampling, %d loci, %s: %d polyclonal samples with every strain above 5%%\n\n",
            scheme, loci, arm, nrow(rows)))
tab <- do.call(rbind, lapply(split(rows, rows$bin), function(x) {
  c(n = nrow(x), truth = mean(x$truth), post_mean = mean(x$mean),
    et_cover = mean(x$et_cover), et_width = mean(x$et_hi - x$et_lo),
    hd_cover = mean(x$hd_cover), hd_width = mean(x$hd_hi - x$hd_lo))
}))
print(round(tab, 3))
cat(sprintf("\nall: equal-tailed cover %.3f (width %.3f), shortest cover %.3f (width %.3f)\n",
            mean(rows$et_cover), mean(rows$et_hi - rows$et_lo),
            mean(rows$hd_cover), mean(rows$hd_hi - rows$hd_lo)))
out <- Sys.getenv("PAPER1_INTERVAL_OUT")
if (nzchar(out)) saveRDS(rows, out)
