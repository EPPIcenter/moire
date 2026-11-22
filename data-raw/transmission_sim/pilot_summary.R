# Summarize the pilot grid (pilot_s<seed>_l<loci>_<model>.rds) by loci
# and model: mean and range over the fields for pairs and calls by kind,
# false calls on pairs with no shared ancestor in 20 steps, shared
# descent in the pilot's depth-20 bands for pairs unrelated one step
# back, COI mean absolute error, and runtime in minutes.
#
#   Rscript data-raw/transmission_sim/pilot_summary.R [pilot_out_dir]

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L) args[1] else "data-raw/transmission_sim/pilot_out"
options(width = 140L)

files <- list.files(out_dir, "^pilot_s[0-9]+_l[0-9]+_(none|paper)\\.rds$", full.names = TRUE)
if (!length(files)) stop("no pilot_s<seed>_l<loci>_<model>.rds files found in ", out_dir)

parse_meta <- function(path) {
  m <- regmatches(basename(path), regexec("^pilot_s([0-9]+)_l([0-9]+)_(none|paper)\\.rds$", basename(path)))[[1]]
  list(path = path, seed = as.integer(m[2]), loci = as.integer(m[3]), model = m[4])
}

runs <- lapply(files, function(f) {
  meta <- parse_meta(f)
  x <- readRDS(f)
  c(meta, x)
})

ord <- order(vapply(runs, `[[`, integer(1), "loci"),
             match(vapply(runs, `[[`, character(1), "model"), c("none", "paper")),
             vapply(runs, `[[`, integer(1), "seed"))
runs <- runs[ord]

fmt_num <- function(v, digits = 3L) {
  v <- v[is.finite(v)]
  if (!length(v)) return("NA")
  sprintf("%.*f (%.*f-%.*f)", digits, mean(v), digits, min(v), digits, max(v))
}

fmt_count <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return("NA")
  sprintf("%.1f (%d-%d)", mean(v), as.integer(min(v)), as.integer(max(v)))
}

coi_mae_one <- function(r) {
  ids <- paste0("S", seq_along(r$true_coi))
  idx <- if (all(ids %in% r$coi$sample_id)) match(ids, r$coi$sample_id) else seq_along(r$true_coi)
  mean(abs(r$coi$post_coi_mean[idx] - r$true_coi))
}

canonical_kinds <- c("clone", "full siblings", "half siblings", "parent and offspring", "other", "unrelated")
all_kinds <- unique(unlist(lapply(runs, function(r) unique(r$truth$kind))))
kinds <- c(intersect(canonical_kinds, all_kinds), setdiff(all_kinds, canonical_kinds))

band_breaks <- c(-Inf, 0, 0.05, 0.125, 0.25, Inf)
band_labels <- c("0", "up to 0.05", "0.05 to 0.125", "0.125 to 0.25", "over 0.25")

groups <- split(runs, interaction(
  factor(vapply(runs, `[[`, integer(1), "loci"), levels = sort(unique(vapply(runs, `[[`, integer(1), "loci")))),
  factor(vapply(runs, `[[`, character(1), "model"), levels = c("none", "paper")),
  drop = TRUE, lex.order = TRUE
))

for (g in groups) {
  loci <- g[[1]]$loci
  model <- g[[1]]$model
  seeds <- vapply(g, `[[`, integer(1), "seed")
  minutes <- vapply(g, `[[`, numeric(1), "minutes")
  maes <- vapply(g, coi_mae_one, numeric(1))

  cat(sprintf("=== %d loci, model %s (%d fields: seeds %s) ===\n",
              loci, model, length(g), paste(seeds, collapse = ", ")))
  cat(sprintf("Minutes: %s  [per seed: %s]\n",
              fmt_num(minutes, 2L), paste(sprintf("%.2f", minutes), collapse = ", ")))
  cat(sprintf("COI MAE: %s\n", fmt_num(maes, 3L)))

  zero_pairs <- vapply(g, function(r) sum(r$truth$descent_20 == 0), integer(1))
  zero_called <- vapply(g, function(r) sum(r$truth$descent_20 == 0 & r$truth$post_related > 0.5), integer(1))
  zero_share <- zero_called / zero_pairs
  cat(sprintf("No shared ancestor in 20 steps (descent_20 == 0): pairs %s; called %s; share %s\n",
              fmt_count(zero_pairs), fmt_count(zero_called), fmt_num(zero_share, 4L)))

  cat("By kind of closest pair one step back (mean and range over fields):\n")
  kind_tab <- data.frame(
    pairs = vapply(kinds, function(k) {
      fmt_count(vapply(g, function(r) sum(r$truth$kind == k), integer(1)))
    }, character(1)),
    called = vapply(kinds, function(k) {
      fmt_count(vapply(g, function(r) sum(r$truth$kind == k & r$truth$post_related > 0.5), integer(1)))
    }, character(1)),
    row.names = kinds,
    stringsAsFactors = FALSE
  )
  print(kind_tab, right = TRUE)

  cat("Pairs unrelated one step back, by shared descent 20 steps back (mean and range over fields):\n")
  band_tab <- data.frame(
    pairs = vapply(band_labels, function(b) {
      fmt_count(vapply(g, function(r) {
        far <- r$truth[r$truth$kind == "unrelated", ]
        band <- cut(far$descent_20, band_breaks, labels = band_labels)
        sum(band == b)
      }, integer(1)))
    }, character(1)),
    truth_20 = vapply(band_labels, function(b) {
      fmt_num(vapply(g, function(r) {
        far <- r$truth[r$truth$kind == "unrelated", ]
        band <- cut(far$descent_20, band_breaks, labels = band_labels)
        x <- far$descent_20[band == b]
        if (length(x)) mean(x) else NA_real_
      }, numeric(1)), 4L)
    }, character(1)),
    model = vapply(band_labels, function(b) {
      fmt_num(vapply(g, function(r) {
        far <- r$truth[r$truth$kind == "unrelated", ]
        band <- cut(far$descent_20, band_breaks, labels = band_labels)
        x <- far$post_descent[band == b]
        if (length(x)) mean(x) else NA_real_
      }, numeric(1)), 4L)
    }, character(1)),
    called = vapply(band_labels, function(b) {
      fmt_count(vapply(g, function(r) {
        far <- r$truth[r$truth$kind == "unrelated", ]
        band <- cut(far$descent_20, band_breaks, labels = band_labels)
        sum(far$post_related[band == b] > 0.5)
      }, integer(1)))
    }, character(1)),
    row.names = band_labels,
    stringsAsFactors = FALSE
  )
  print(band_tab, right = TRUE)
  cat("\n")
}
