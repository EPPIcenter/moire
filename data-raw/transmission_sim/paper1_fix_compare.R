#!/usr/bin/env Rscript
# Paper 1 fits before and after a clone's strain held a lineage of its own
# (ADR-0014, amended 2026-11-29): the same cells, data, seeds and settings
# fitted with two builds, compared field by field on what the manuscript
# reads. Each directory holds the rich summaries paper1_rich.R writes
# (rich/rich_<prefix>_<arm>.rds).
#
# Usage, from the package root:
#   Rscript data-raw/transmission_sim/paper1_fix_compare.R <before_dir> <after_dir> [scheme] [loci] [arm]
#
# Prints, per build, the mean over fields of: run time; filled clone slots,
# and those holding a clone carried once, per sample; posterior clones;
# pairwise, the Brier score and calibration of the posterior probability of
# being related against true shared descent over 20 steps of 0.3 or more,
# and the posterior probability of one shared clone by true kind;
# within a polyclonal sample, relatedness and effective COI against the
# pedigree (true relatedness: lineages lost to shared descent per strain
# after the first, averaged over the observed loci).

args <- commandArgs(trailingOnly = TRUE)
before_dir <- args[1]
after_dir <- args[2]
scheme <- if (length(args) >= 3) args[3] else "facility"
loci <- if (length(args) >= 4) as.integer(args[4]) else 26L
arm <- if (length(args) >= 5) args[5] else "paper_cnt"

files_in <- function(dir) {
  sort(list.files(file.path(dir, "rich"),
                  sprintf("^rich_paper1_%s_s[0-9]+_l%03d_%s\\.rds$", scheme, loci, arm),
                  full.names = TRUE))
}

kind_class <- function(tr) {
  out <- ifelse(tr$descent_20 == 0, "unrelated", "distant")
  out[tr$kind == "clone"] <- "clone"
  out[tr$kind == "parent and offspring"] <- "parent-offspring"
  out[tr$kind %in% c("full siblings", "meiotic siblings")] <- "siblings"
  out[tr$kind == "half siblings"] <- "half siblings"
  out
}

field_summary <- function(f) {
  r <- readRDS(f)
  tr <- r$truth
  sp <- r$shared$pairs[r$pair_match, ]
  related <- tr$descent_20 >= 0.3
  cls <- kind_class(tr)
  band <- cut(sp$post_related, c(-Inf, 0.1, 0.5, 0.9, Inf))
  calib <- tapply(related, band, mean)
  ps <- r$groups_by_sample$per_sample
  # Truth within a sample, over the loci the cell observes.
  idx <- as.integer(sub("^L", "", r$loci))
  coi <- r$true_coi
  lin <- r$extras$lineages$depth_20[, idx, drop = FALSE]
  poly <- coi >= 2
  true_rel <- rowMeans((coi - lin) / pmax(coi - 1, 1))
  true_lin <- rowMeans(lin)
  rel <- r$relatedness[match(r$sample_ids, r$relatedness$sample_id), ]
  ecoi <- r$effective_coi[match(r$sample_ids, r$effective_coi$sample_id), ]
  in_rel <- poly & !is.na(rel$post_relatedness_mean)
  data.frame(
    seed = r$meta$seed,
    minutes = r$meta$minutes,
    slots = mean(ps$post_clone_slots),
    once_slots = mean(ps$post_clone_slots - ps$post_shared_slots),
    posterior_clones = nrow(r$shared$clones),
    brier = mean((sp$post_related - related)^2),
    related_hi = calib[["(0.9, Inf]"]],
    related_lo = calib[["(-Inf,0.1]"]],
    clone_as_clone = mean(sp$post_co_carriage[cls == "clone"]),
    sib_as_clone = mean(sp$post_co_carriage[cls == "siblings"]),
    po_as_clone = mean(sp$post_co_carriage[cls == "parent-offspring"]),
    unrel_related = mean(sp$post_related[cls == "unrelated"]),
    rel_r = cor(rel$post_relatedness_mean[in_rel], true_rel[in_rel]),
    rel_bias = mean(rel$post_relatedness_mean[in_rel] - true_rel[in_rel]),
    rel_cover = mean(true_rel[in_rel] >= rel$post_relatedness_lower[in_rel] &
                       true_rel[in_rel] <= rel$post_relatedness_upper[in_rel]),
    rel_width = mean(rel$post_relatedness_upper[in_rel] - rel$post_relatedness_lower[in_rel]),
    ecoi_bias = mean(ecoi$post_effective_coi_mean[poly] - true_lin[poly]),
    ecoi_cover = mean(true_lin[poly] >= ecoi$post_effective_coi_lower[poly] &
                        true_lin[poly] <= ecoi$post_effective_coi_upper[poly])
  )
}

summaries <- lapply(c(before = before_dir, after = after_dir), function(d) {
  fs <- files_in(d)
  if (!length(fs)) stop("no rich files for this cell in ", d)
  do.call(rbind, lapply(fs, field_summary))
})
common <- intersect(summaries$before$seed, summaries$after$seed)
cat(sprintf("%s sampling, %d loci, %s: %d fields in both builds\n\n", scheme, loci, arm, length(common)))
table <- t(vapply(summaries, function(s) colMeans(s[s$seed %in% common, -1], na.rm = TRUE),
                  numeric(ncol(summaries$before) - 1)))
print(round(table, 3))
