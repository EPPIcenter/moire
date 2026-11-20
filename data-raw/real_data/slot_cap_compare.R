# Namibia fits that differ only in max_shared_clones (a sample's clone
# slots, min(COI, max_shared_clones)), from known_sites_fit.R with
# MAX_SHARED_CLONES: whether the cap binds and what moves with it. Real
# data are read, not gated (ADR-0017). Run from the package root:
#
#   Rscript data-raw/real_data/slot_cap_compare.R <lib> <out.rds> <fit.rds> [<fit.rds> ...]
#
# the first fit the baseline (cap 3), each saved as known_sites_fit.R saves
# it. High-COI hosts are those with posterior mean COI of 4 or more in the
# baseline, one set for every fit. Reports, for each fit:
#
#   1. Saturation: per high-COI host, the share of steps at which its slots,
#      min(COI, cap) at that step, are all filled, and its mean filled
#      slots; and the shares of high-COI hosts saturated at most steps.
#   2. Pairs: mean post_related over all pairs and over pairs of two
#      high-COI hosts; the number related (post_related over 0.5 at
#      min_shared_descent 0.3) and the expected number (sum of
#      post_related); and against the baseline, the correlation and the
#      largest change.
#   3. Groups: posterior groups' count, carriers and group share; related
#      groups of two or more clones a step; mean shared descent over pairs
#      that are in one group at most steps (post_co_family over 0.5).
#   4. Within host, for the high-COI hosts: posterior mean eCOI and r, and
#      their mean change from the baseline.
#   5. Kin rates by distance (summarize_kin_rates; facility coordinates,
#      bins 0, 5, 15, 30, 60 km and beyond) and same site against
#      different.
#   6. check_fit, minutes, recorded steps and whether max_runtime cut a
#      chain short.
#
# The tables are printed and saved to <out.rds>.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
out_path <- a[2]
paths <- a[-(1:2)]
suppressMessages(library(moire, lib.loc = lib))

facilities <- utils::read.csv("data-raw/spatial_namibia/facilities.csv",
                              stringsAsFactors = FALSE)
long <- as.data.frame(moire::namibia_data)
mean_col <- function(df) df[[grep("_mean$", names(df))[1]]]
say <- function(title, x) {
  cat("\n", title, "\n", sep = "")
  print(x, row.names = FALSE, digits = 3)
}

# One fit in memory at a time: Namibia fits are large.
first <- readRDS(paths[1])
ids <- first$fit$args$data$sample_ids
caps <- integer(0)
coi_base <- summarize_coi(first$fit)
high <- which(mean_col(coi_base)[match(ids, coi_base$sample_id)] >= 4)
cat(sprintf("%d samples, %d with posterior mean COI of 4 or more in the baseline (cap %d)\n",
            length(ids), length(high), first$fit$args$max_shared_clones))

facility <- long$HealthFacility[match(ids, long$sample_id)]
coordinates <- as.matrix(facilities[match(facility, facilities$HealthFacility),
                                    c("east_km", "north_km")])
rownames(coordinates) <- ids

result <- list(high = ids[high])
base <- NULL
base_minutes <- first$minutes
for (r in seq_along(paths)) {
  res <- if (r == 1) first else readRDS(paths[r])
  first <- NULL
  fit <- res$fit
  if (!identical(fit$args$data$sample_ids, ids)) stop("the fits hold different samples")
  cap <- fit$args$max_shared_clones
  caps <- c(caps, cap)
  cat(sprintf("\n===== max_shared_clones = %d (%s) =====\n", cap, basename(paths[r])))

  # 1. Saturation.
  per_host <- t(vapply(high, function(s) {
    full <- 0
    filled <- 0
    steps <- 0
    for (chain in fit$chains) {
      k <- lengths(chain$carried_clones[[s]])
      slots <- pmin(chain$coi[[s]], cap)
      full <- full + sum(k >= slots)
      filled <- filled + sum(k)
      steps <- steps + length(k)
    }
    c(saturated = full / steps, filled = filled / steps)
  }, numeric(2)))
  saturation <- data.frame(
    cap = cap, hosts = length(high),
    mean_saturated = mean(per_host[, "saturated"]),
    hosts_saturated_over_half = mean(per_host[, "saturated"] > 0.5),
    hosts_saturated_over_90 = mean(per_host[, "saturated"] > 0.9),
    mean_filled_slots = mean(per_host[, "filled"])
  )
  say("1. Saturation, high-COI hosts", saturation)

  # 2. Pairs.
  sc <- summarize_shared_clones(fit)
  pairs <- sc$pairs
  i <- match(pairs$sample_1, ids)
  j <- match(pairs$sample_2, ids)
  both_high <- i %in% high & j %in% high
  pair_table <- data.frame(
    cap = cap, pairs = nrow(pairs),
    mean_related = mean(pairs$post_related),
    mean_related_high = mean(pairs$post_related[both_high]),
    related = sum(pairs$post_related > 0.5),
    related_high = sum(pairs$post_related[both_high] > 0.5),
    expected_related = sum(pairs$post_related),
    mean_descent = mean(pairs$post_shared_descent)
  )
  key <- paste(pmin(i, j), pmax(i, j))
  if (!is.null(base)) {
    m <- match(base$key, key)
    d <- pairs$post_related[m] - base$related
    pair_table$cor_with_base <- stats::cor(pairs$post_related[m], base$related)
    pair_table$largest_rise <- max(d)
    pair_table$largest_fall <- min(d)
    pair_table$changed_over_0.2 <- sum(abs(d) > 0.2)
  }
  say("2. Pairs", pair_table)

  # 3. Groups.
  groups <- sc$groups
  in_group <- pairs$post_co_family > 0.5
  group_table <- data.frame(
    cap = cap, groups = nrow(groups),
    groups_present_half = sum(groups$post_present > 0.5),
    median_carriers = stats::median(groups$carriers),
    q90_carriers = stats::quantile(groups$carriers, 0.9, names = FALSE),
    largest = max(groups$carriers),
    mean_group_share = mean(groups$group_share, na.rm = TRUE),
    groups_a_step = mean(sc$steps$families),
    pairs_in_group = sum(in_group),
    descent_in_group = mean(pairs$post_shared_descent[in_group])
  )
  say("3. Groups", group_table)

  # 4. Within host.
  per_sample <- function(df) mean_col(df)[match(ids, df$sample_id)]
  ecoi <- per_sample(summarize_effective_coi(fit))
  rel <- per_sample(summarize_relatedness(fit))
  coi <- per_sample(summarize_coi(fit))
  host_table <- data.frame(cap = cap, mean_coi_high = mean(coi[high]),
                           mean_ecoi_high = mean(ecoi[high]),
                           mean_r_high = mean(rel[high], na.rm = TRUE))
  if (!is.null(base)) {
    host_table$ecoi_change = mean(ecoi[high] - base$ecoi[high])
    host_table$r_change = mean(rel[high] - base$rel[high], na.rm = TRUE)
  }
  say("4. Within host, high-COI hosts", host_table)

  # 5. Kin rates.
  by_distance <- summarize_kin_rates(fit, coordinates = coordinates,
                                     distance_breaks = c(0, 5, 15, 30, 60, Inf))
  by_site <- summarize_kin_rates(fit, sites = facility)
  say("5. Kin rates by distance", cbind(cap = cap, by_distance))
  say("5. Kin rates, same site or not", cbind(cap = cap, by_site))

  # 6. Mixing and cost.
  # check_fit prints its table of flags; here the flags are counted.
  checks <- NULL
  invisible(utils::capture.output(checks <- check_fit(fit)))
  run_table <- data.frame(
    cap = cap, minutes = res$minutes,
    steps = paste(vapply(fit$chains, function(ch) length(ch$llik_sample), integer(1)),
                  collapse = " "),
    cut_short = any(vapply(fit$chains, function(ch) isTRUE(ch$max_runtime_reached),
                           logical(1)))
  )
  if (r > 1) run_table$runtime_ratio <- res$minutes / base_minutes
  say("6. Run", run_table)
  cat(sprintf("\ncheck_fit: %d flags, %d samples flagged\n", nrow(checks),
              length(unique(checks$sample_id[!is.na(checks$sample_id)]))))
  if (nrow(checks)) {
    kind <- ifelse(grepl("effective sample size", checks$reason), "low ESS",
            ifelse(grepl("R-hat", checks$reason), "R-hat",
            ifelse(grepl("co-carriage", checks$reason), "pair chains disagree",
            ifelse(grepl("max_coi", checks$reason), "at max_coi",
            ifelse(grepl("prior", checks$reason), "on its prior", "other")))))
    flags <- as.data.frame(table(parameter = checks$parameter, kind = kind),
                           responseName = "flags")
    print(flags[flags$flags > 0, ], row.names = FALSE)
  }

  if (is.null(base)) {
    base <- list(key = key, related = pairs$post_related, ecoi = ecoi, rel = rel)
  }
  result[[sprintf("cap%d", cap)]] <- list(
    saturation = saturation, per_host = per_host, pairs = pair_table,
    groups = group_table, host = host_table, kin_distance = by_distance,
    kin_site = by_site, run = run_table, check = checks
  )
  rm(sc, pairs, fit, res)
  gc()
}
result$caps <- caps
saveRDS(result, out_path)
