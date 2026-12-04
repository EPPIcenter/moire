#!/usr/bin/env Rscript
# One worked example for Paper 1: a set of samples joined by shared clone
# lines, at least one of them carrying two, as the truth has it, as the
# model's posterior clones have it, and as Dcifer's significant pairs
# joined into clusters have it.
#
# Usage:
#   Rscript data-raw/transmission_sim/make_paper1_rich_example.R [rich_dir] [bundle_dir] [fig_dir] [scheme] [loci] [seed]
#
# Without a seed, takes from the cell's refitted fields the true set with
# the most samples carrying two shared clone lines (5 to 16 samples).
# Writes rich8_example_<scheme>_l<loci>.

source("data-raw/transmission_sim/paper1_fig_common.R")
args <- commandArgs(trailingOnly = TRUE)
arg <- function(k, d) if (length(args) >= k && nzchar(args[k])) args[k] else d
rich_dir <- arg(1L, "data-raw/transmission_sim/pilot_out/paper1_v2_rich")
bundle_dir <- arg(2L, "data-raw/transmission_sim/pilot_out/paper1_v2_interim/bundles")
fig_dir <- arg(3L, "manuscript/figures")
scheme <- arg(4L, "facility"); loci <- as.integer(arg(5L, "100")); seed_arg <- arg(6L, "")
clone_cut <- 0.9

files <- list.files(file.path(rich_dir, "rich"), sprintf("^rich_paper1_%s_s[0-9]+_l%03d_paper_cnt\\.rds$", scheme, loci), full.names = TRUE)
if (nzchar(seed_arg)) files <- files[grepl(sprintf("_s%02d_", as.integer(seed_arg)), files)]
if (!length(files)) stop("no refitted field for this cell")

# The sets of samples joined through shared clone lines: components of the
# graph of samples and the clone lines two or more of them carry.
clone_components <- function(st) {
  by_root <- lapply(split(st$sample, st$root), unique)
  shared <- by_root[lengths(by_root) >= 2L]
  if (!length(shared)) return(list())
  label <- seq_along(shared)
  repeat {
    changed <- FALSE
    for (a in seq_along(shared)) for (b in seq_along(shared)) {
      if (label[a] != label[b] && length(intersect(shared[[a]], shared[[b]]))) {
        label[label == max(label[a], label[b])] <- min(label[a], label[b]); changed <- TRUE
      }
    }
    if (!changed) break
  }
  lapply(split(seq_along(shared), label), function(idx) {
    list(roots = as.integer(names(shared)[idx]), samples = sort(unique(unlist(shared[idx]))))
  })
}

best <- NULL
for (f in files) {
  r <- readRDS(f)
  st <- r$extras$strain_table
  for (comp in clone_components(st)) {
    if (length(comp$roots) < 2L || length(comp$samples) < 5L || length(comp$samples) > 16L) next
    lines_held <- vapply(comp$samples, function(i) sum(st$root[st$sample == i] %in% comp$roots), integer(1))
    score <- 100 * sum(lines_held >= 2L) + length(comp$samples)
    if (sum(lines_held >= 2L) >= 1L && (is.null(best) || score > best$score)) best <- list(score = score, file = f, comp = comp)
  }
}
if (is.null(best)) stop("no set of 5 to 16 samples with a sample carrying two shared clone lines")
r <- readRDS(best$file); comp <- best$comp; st <- r$extras$strain_table
bfile <- file.path(bundle_dir, sprintf("paper1_%s_s%02d_l%03d.rds", scheme, r$meta$seed, loci))
b <- if (file.exists(bfile)) readRDS(bfile) else NULL
ids <- r$sample_ids

# Truth: one column a clone line, shaded by the strain's share of the sample.
truth <- do.call(rbind, lapply(seq_along(comp$roots), function(k) {
  rows <- st[st$root == comp$roots[k] & st$sample %in% comp$samples, ]
  data.frame(panel = "Truth\nclone lines", set = k, sample = rows$sample, value = rows$weight)
}))
# The model: every posterior clone a sample of the set carries.
ca <- r$shared$carriers; ca$sample <- match(ca$sample_id, ids)
mine <- unique(ca$clone[ca$sample %in% comp$samples])
overlap_root <- function(s) which.max(vapply(comp$roots, function(rt) sum(s %in% st$sample[st$root == rt]), numeric(1)))
mine <- mine[order(vapply(mine, function(cl) overlap_root(ca$sample[ca$clone == cl]), integer(1)))]
model <- do.call(rbind, lapply(seq_along(mine), function(k) {
  rows <- ca[ca$clone == mine[k], ]
  data.frame(panel = "MOIRE\nposterior clones", set = k, sample = rows$sample, value = rows$post_carriage)
}))
panels <- list(truth, model)
# Dcifer: significant pairs at the clone cutoff, joined.
if (!is.null(b)) {
  dp <- b$arms$dcifer_pooled$pairs
  e <- dp$called_bh & dp$est_descent >= clone_cut
  parent <- seq_along(ids)
  find <- function(x) { while (parent[x] != x) x <- parent[x]; x }
  for (k in which(e)) { a <- find(dp$i[k]); bb <- find(dp$j[k]); if (a != bb) parent[a] <- bb }
  root <- vapply(seq_along(ids), find, integer(1))
  sets <- split(seq_along(ids), root); sets <- sets[lengths(sets) >= 2L]
  sets <- sets[vapply(sets, function(s) any(s %in% comp$samples), logical(1))]
  if (length(sets)) {
    sets <- sets[order(vapply(sets, overlap_root, integer(1)))]
    panels[[3L]] <- do.call(rbind, lapply(seq_along(sets), function(k) {
      data.frame(panel = "Dcifer\nclusters", set = k, sample = sets[[k]], value = 1)
    }))
  }
}
long <- do.call(rbind, panels)
long$panel <- factor(long$panel, unique(long$panel))
# Rows: the set's samples by the first clone line each carries, then any
# sample outside the set that a reported set takes in.
first_line <- vapply(comp$samples, function(i) min(which(comp$roots %in% st$root[st$sample == i])), integer(1))
inside <- comp$samples[order(first_line, comp$samples)]
outside <- setdiff(unique(long$sample), inside)
# Samples outside the set that only Dcifer's clusters take in share one row.
dcifer_only <- setdiff(outside, long$sample[long$panel != "Dcifer\nclusters"])
outside <- setdiff(outside, dcifer_only)
others <- sprintf("%d other sample%s, not in the set", length(dcifer_only), if (length(dcifer_only) == 1L) "" else "s")
row_lab <- function(i) ifelse(i %in% dcifer_only, others,
                              sprintf("%s  (COI %d)%s", ids[i], r$true_coi[i], ifelse(i %in% outside, "  not in the set", "")))
long$row <- factor(row_lab(long$sample), rev(unique(c(row_lab(c(inside, outside)), if (length(dcifer_only)) others))))
long <- long[!duplicated(long[c("panel", "set", "row")]), ]
long$set <- factor(long$set)

p <- ggplot(long, aes(set, row, fill = value)) +
  geom_tile(color = "white", linewidth = 1.2) +
  facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "#C6DBEF", high = "#08306B", limits = c(0, 1), breaks = c(0, 0.5, 1),
                      name = "Truth: the strain's share of the sample\nMOIRE: posterior probability of carriage",
                      guide = guide_colourbar(title.position = "top", barwidth = grid::unit(5, "cm"))) +
  scale_y_discrete(drop = FALSE) +
  labs(title = "One set of samples joined by shared clone lines",
       subtitle = sprintf(paste0("%s sampling, %d loci, field %d. Rows: samples; columns: clone lines or reported sets.\n",
                                 "A sample in two columns carries two shared clones. Dcifer: significant pairs (null 0)\n",
                                 "with an estimate of %.1f or more, joined into clusters"),
                          tools::toTitleCase(scheme), loci, r$meta$seed, clone_cut),
       x = NULL, y = NULL) +
  theme_genetics() +
  theme(panel.grid = element_blank(), panel.grid.major.y = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_blank(), legend.position = "bottom", legend.title = element_text(size = 8, face = "plain"))
save_fig(p, fig_dir, sprintf("rich8_example_%s_l%03d", scheme, loci),
         width = max(6.5, 2.4 + 0.62 * length(unique(paste(long$panel, long$set))) + 2.2),
         height = 2.2 + 0.27 * nlevels(long$row))
