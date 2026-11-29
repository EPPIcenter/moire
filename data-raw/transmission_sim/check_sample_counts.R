# Characterize 300-host pair counts across 10 simulated fields:
# `facility` (explicit 3 x 3 = 9 facility grid) vs `reactive` (index = 20, radius = 2).
# Fast non-MCMC check (no sampler runs).
#
#   Rscript data-raw/transmission_sim/check_sample_counts.R [n_fields] [out.rds]

args <- commandArgs(trailingOnly = TRUE)
n_fields <- if (length(args) >= 1L) as.integer(args[1]) else 10L
out_rds <- if (length(args) >= 2L) args[2] else "data-raw/transmission_sim/pilot_out/sample_counts_300.rds"
options(width = 140L)

suppressMessages(library(pfsim))

panel <- pfsim::mad4hatter_d1
r <- recombination_fractions(panel)
field_loci <- nrow(panel)

side <- 6L
spacing <- 10
extent <- (side - 1) * spacing # 50 km x 50 km
# Regular 3 x 3 = 9 facility grid centered in the 3 x 3 equal Voronoi cells
grid_pts <- seq(extent / 6, extent - extent / 6, length.out = 3L)
facilities <- as.matrix(expand.grid(x = grid_pts, y = grid_pts))
rownames(facilities) <- paste0("F", seq_len(nrow(facilities)))

canonical_kinds <- c("clone", "full siblings", "half siblings", "parent and offspring", "other", "unrelated")
band_breaks <- c(-Inf, 0, 0.05, 0.125, 0.25, Inf)
band_labels <- c("0", "up to 0.05", "0.05 to 0.125", "0.125 to 0.25", "over 0.25")

summarize_one <- function(pt, sampled, site_col) {
  site <- sampled[[site_col]]
  same_site <- site[pt$i] == site[pt$j]

  kind_counts <- stats::setNames(integer(length(canonical_kinds)), canonical_kinds)
  for (k in canonical_kinds) kind_counts[k] <- sum(pt$kind == k)

  kind_within <- stats::setNames(integer(length(canonical_kinds)), canonical_kinds)
  for (k in canonical_kinds) kind_within[k] <- sum(pt$kind == k & same_site)

  band_all <- cut(pt$descent_20, band_breaks, labels = band_labels)
  band_all_counts <- stats::setNames(as.integer(table(band_all)[band_labels]), band_labels)

  far <- pt[pt$kind == "unrelated", , drop = FALSE]
  band_far <- cut(far$descent_20, band_breaks, labels = band_labels)
  band_far_counts <- stats::setNames(as.integer(table(band_far)[band_labels]), band_labels)

  kin1 <- pt$kind != "unrelated"
  kin20_30 <- pt$descent_20 >= 0.3
  kin20_pos <- pt$descent_20 > 0

  list(
    n_sampled = nrow(sampled),
    n_sites_occupied = length(unique(site)),
    min_site_n = min(table(site)),
    max_site_n = max(table(site)),
    n_pairs = nrow(pt),
    n_within_pairs = sum(same_site),
    n_between_pairs = sum(!same_site),
    kind_counts = kind_counts,
    kind_within = kind_within,
    band_all_counts = band_all_counts,
    band_far_counts = band_far_counts,
    kin1_total = sum(kin1),
    kin1_within = sum(kin1 & same_site),
    kin1_between = sum(kin1 & !same_site),
    kin20_30_total = sum(kin20_30),
    kin20_30_within = sum(kin20_30 & same_site),
    kin20_30_between = sum(kin20_30 & !same_site),
    kin20_pos_total = sum(kin20_pos),
    kin20_pos_within = sum(kin20_pos & same_site),
    kin20_pos_between = sum(kin20_pos & !same_site)
  )
}

started <- Sys.time()
records <- vector("list", n_fields)

for (seed in seq_len(n_fields)) {
  set.seed(seed)
  landscape <- simulate_landscape(
    side = side, size = 100L, num_loci = field_loci,
    num_alleles = sample(4:12, field_loci, replace = TRUE), generations = 600L
  )
  hosts <- make_hosts(2000L, side, spacing, villages = 16L)
  field <- simulate_field(hosts, landscape, r, dispersal = 2, bite_rate = 0.6, cotransmission = 0.5)
  n_infected <- sum(lengths(field$infections) > 0)
  mean_coi_inf <- mean(lengths(field$infections)[lengths(field$infections) > 0])

  set.seed(10000L + seed)
  s_fac <- sample_field(field, "facility", n = 300L, facilities = facilities, attend = 0.5)
  pt_fac <- pair_table(field, s_fac)

  set.seed(20000L + seed)
  s_rea <- sample_field(field, "reactive", n = 300L, index = 20L, radius = 2)
  pt_rea <- pair_table(field, s_rea)

  # Also check reactive with index = 40L, radius = 2 in case index = 20L caps below 300
  set.seed(30000L + seed)
  s_rea40 <- sample_field(field, "reactive", n = 300L, index = 40L, radius = 2)
  pt_rea40 <- pair_table(field, s_rea40)

  records[[seed]] <- list(
    seed = seed,
    n_infected = n_infected,
    mean_coi_inf = mean_coi_inf,
    facility = summarize_one(pt_fac, s_fac, "facility"),
    reactive_20 = summarize_one(pt_rea, s_rea, "village"),
    reactive_40 = summarize_one(pt_rea40, s_rea40, "village")
  )
  cat(sprintf(
    "seed %2d: infected=%d (mean COI %.2f) | fac n=%d (FS=%d, PO=%d, HS=%d, cl=%d) | rea20 n=%d (FS=%d, PO=%d, HS=%d, cl=%d) | rea40 n=%d (FS=%d)\n",
    seed, n_infected, mean_coi_inf,
    records[[seed]]$facility$n_sampled,
    records[[seed]]$facility$kind_counts["full siblings"],
    records[[seed]]$facility$kind_counts["parent and offspring"],
    records[[seed]]$facility$kind_counts["half siblings"],
    records[[seed]]$facility$kind_counts["clone"],
    records[[seed]]$reactive_20$n_sampled,
    records[[seed]]$reactive_20$kind_counts["full siblings"],
    records[[seed]]$reactive_20$kind_counts["parent and offspring"],
    records[[seed]]$reactive_20$kind_counts["half siblings"],
    records[[seed]]$reactive_20$kind_counts["clone"],
    records[[seed]]$reactive_40$n_sampled,
    records[[seed]]$reactive_40$kind_counts["full siblings"]
  ))
}

elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(facilities = facilities, records = records, minutes = elapsed), out_rds)

fmt_cnt <- function(v) sprintf("%.1f (%d-%d)", mean(v), as.integer(min(v)), as.integer(max(v)))
fmt_pct <- function(v) sprintf("%.1f%% (%.1f%%-%.1f%%)", 100 * mean(v), 100 * min(v), 100 * max(v))

cat(sprintf("\nCompleted %d fields (2,000 hosts, 6x6 lattice, 16 villages, 20 steps) in %.2f min\n", n_fields, elapsed))
cat(sprintf("Infected hosts: %s; mean COI among infected: %.2f (%.2f-%.2f)\n\n",
            fmt_cnt(vapply(records, `[[`, integer(1), "n_infected")),
            mean(vapply(records, `[[`, numeric(1), "mean_coi_inf")),
            min(vapply(records, `[[`, numeric(1), "mean_coi_inf")),
            max(vapply(records, `[[`, numeric(1), "mean_coi_inf"))))

print_scheme <- function(key, label) {
  cat(sprintf("=== %s (n_fields = %d) ===\n", label, length(records)))
  xs <- lapply(records, `[[`, key)
  cat(sprintf("Sampled hosts: %s | Sites occupied: %s | Site size min/max: %.1f / %.1f\n",
              fmt_cnt(vapply(xs, `[[`, integer(1), "n_sampled")),
              fmt_cnt(vapply(xs, `[[`, integer(1), "n_sites_occupied")),
              mean(vapply(xs, `[[`, integer(1), "min_site_n")),
              mean(vapply(xs, `[[`, integer(1), "max_site_n"))))
  cat(sprintf("Total pairs: %s | Within-site: %s (%s) | Between-site: %s\n",
              fmt_cnt(vapply(xs, `[[`, integer(1), "n_pairs")),
              fmt_cnt(vapply(xs, `[[`, integer(1), "n_within_pairs")),
              fmt_pct(vapply(xs, function(x) x$n_within_pairs / x$n_pairs, numeric(1))),
              fmt_cnt(vapply(xs, `[[`, integer(1), "n_between_pairs"))))

  cat("\nBy kind of closest pair one step back (total, within-site, between-site share):\n")
  ktab <- data.frame(
    pairs = vapply(canonical_kinds, function(k) fmt_cnt(vapply(xs, function(x) x$kind_counts[[k]], integer(1))), character(1)),
    within_site = vapply(canonical_kinds, function(k) fmt_cnt(vapply(xs, function(x) x$kind_within[[k]], integer(1))), character(1)),
    between_share = vapply(canonical_kinds, function(k) {
      tot <- sum(vapply(xs, function(x) x$kind_counts[[k]], integer(1)))
      wth <- sum(vapply(xs, function(x) x$kind_within[[k]], integer(1)))
      if (tot > 0) sprintf("%.1f%% (%d/%d)", 100 * (tot - wth) / tot, tot - wth, tot) else "NA"
    }, character(1)),
    row.names = canonical_kinds,
    stringsAsFactors = FALSE
  )
  print(ktab, right = TRUE)

  cat("\nDepth-20 shared-descent bands (all pairs vs pairs unrelated one step back):\n")
  btab <- data.frame(
    all_pairs = vapply(band_labels, function(b) fmt_cnt(vapply(xs, function(x) x$band_all_counts[[b]], integer(1))), character(1)),
    unrelated_1step = vapply(band_labels, function(b) fmt_cnt(vapply(xs, function(x) x$band_far_counts[[b]], integer(1))), character(1)),
    row.names = band_labels,
    stringsAsFactors = FALSE
  )
  print(btab, right = TRUE)

  kin1_bet <- vapply(xs, function(x) if (x$kin1_total > 0) x$kin1_between / x$kin1_total else NA_real_, numeric(1))
  kin20_30_bet <- vapply(xs, function(x) if (x$kin20_30_total > 0) x$kin20_30_between / x$kin20_30_total else NA_real_, numeric(1))
  kin20_pos_bet <- vapply(xs, function(x) if (x$kin20_pos_total > 0) x$kin20_pos_between / x$kin20_pos_total else NA_real_, numeric(1))
  cat(sprintf("\nBetween-site kin share:\n  1-step kin (kind != unrelated): total %s, between-site %s\n  descent_20 >= 0.3:              total %s, between-site %s\n  descent_20 > 0:                 total %s, between-site %s\n",
              fmt_cnt(vapply(xs, `[[`, integer(1), "kin1_total")), fmt_pct(kin1_bet[!is.na(kin1_bet)]),
              fmt_cnt(vapply(xs, `[[`, integer(1), "kin20_30_total")), fmt_pct(kin20_30_bet[!is.na(kin20_30_bet)]),
              fmt_cnt(vapply(xs, `[[`, integer(1), "kin20_pos_total")), fmt_pct(kin20_pos_bet[!is.na(kin20_pos_bet)])))

  fs_mean <- mean(vapply(xs, function(x) x$kind_counts[["full siblings"]], integer(1)))
  cat(sprintf("Full-sibling pairs per field: mean %.2f -> fields needed for ~100 FS pairs: %s\n\n",
              fs_mean, if (fs_mean > 0) as.character(ceiling(100 / fs_mean)) else "Inf (0 observed)"))
}

print_scheme("facility", "facility (3x3 = 9 grid, attend = 0.5, target n = 300)")
print_scheme("reactive_20", "reactive (index = 20, radius = 2, target n = 300)")
print_scheme("reactive_40", "reactive (index = 40, radius = 2, target n = 300)")
