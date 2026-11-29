# The data of one Paper 1 cell, and the truth the arm files do not keep.
#
# paper1_make_data() repeats the data section of paper1_run.R (field, sample,
# read-count observation, nested loci) as a function, so that a script other
# than the production runner can rebuild a cell's data. It must stay the
# same as paper1_run.R; paper1_check_data() compares its result with the
# truth file the production run wrote, and paper1_rich.R stops if they differ.
#
# paper1_truth_extras() reads from the field what the pair table leaves out:
# each sampled strain (its clone line, weight in the host, alleles, where and
# when its clone line arose), the lineage count at each locus of each sample
# at every depth, and each site's allele frequencies.
#
# Source from the package root, after library(moire).

paper1_source_simulator <- function() {
  suppressMessages(library(pfsim))
}

paper1_make_data <- function(scheme, seed, num_loci, with_truth = TRUE) {
  stopifnot(scheme %in% c("facility", "reactive"))
  panel <- pfsim::mad4hatter_d1
  r <- recombination_fractions(panel)
  field_loci <- nrow(panel)
  if (num_loci > field_loci) stop("num_loci exceeds panel size: ", field_loci)

  side <- 6L
  spacing <- 10
  extent <- (side - 1) * spacing
  grid_pts <- seq(extent / 6, extent - extent / 6, length.out = 3L)
  facilities <- as.matrix(expand.grid(x = grid_pts, y = grid_pts))
  rownames(facilities) <- paste0("F", seq_len(nrow(facilities)))

  set.seed(seed)
  landscape <- simulate_landscape(
    side = side, size = 100L, num_loci = field_loci,
    num_alleles = sample(4:12, field_loci, replace = TRUE), generations = 600L
  )
  hosts <- make_hosts(2000L, side, spacing, villages = 16L)
  field <- simulate_field(
    hosts, landscape, r,
    dispersal = 2, bite_rate = 0.6, cotransmission = 0.5, single_oocyst = TRUE
  )

  scheme_offset <- if (scheme == "facility") 10000L else 15000L
  set.seed(scheme_offset + seed)
  sampled <- if (scheme == "facility") {
    sample_field(field, "facility", n = 300L, facilities = facilities, attend = 0.5)
  } else {
    sample_field(field, "reactive", n = 300L, index = 20L, radius = 2)
  }

  set.seed(20000L + seed)
  locus_perm <- sample.int(field_loci)
  observed_loci <- sort(locus_perm[seq_len(num_loci)])

  set.seed(30000L + (if (scheme == "facility") 0L else 5000L) + seed)
  full_sim <- observe_reads(
    field, sampled, landscape, loci = seq_len(field_loci),
    strain_alpha = 1.0, amp_conc = 25,
    depth_median = 300, depth_log_sd = 0.8,
    locus_fail = 0.02, contam_prob = 0.01,
    min_reads = 10L, min_frac = 0.01
  )

  sim <- list(
    data = full_sim$data[observed_loci],
    read_counts = full_sim$read_counts[observed_loci],
    depth = full_sim$depth[observed_loci, , drop = FALSE],
    detection_floor = full_sim$detection_floor,
    is_missing = full_sim$is_missing[observed_loci, , drop = FALSE],
    sample_ids = full_sim$sample_ids,
    loci = full_sim$loci[observed_loci],
    allele_freqs = full_sim$allele_freqs[observed_loci],
    sample_cois = full_sim$sample_cois,
    hosts = full_sim$hosts,
    strain_ids = full_sim$strain_ids,
    loci_used = observed_loci,
    strain_weights = full_sim$strain_weights,
    obs_stats = full_sim$obs_stats
  )
  site_col <- if (scheme == "facility") "facility" else "village"
  list(
    scheme = scheme, seed = seed, num_loci = num_loci,
    panel = panel, landscape = landscape, facilities = facilities,
    field = field, sampled = sampled, sim = sim,
    observed_loci = observed_loci, site_col = site_col,
    truth = if (with_truth) pair_table(field, sampled) else NULL
  )
}

# The sites as the site-field arms pass them: labels 1..K in the order of
# the sorted site values, and the mean reported coordinates of each.
paper1_sites <- function(d) {
  raw_sites <- d$sampled[[d$site_col]]
  sites <- match(raw_sites, sort(unique(raw_sites)))
  names(sites) <- d$sim$sample_ids
  site_levels <- factor(sites, levels = seq_len(max(sites)))
  site_coordinates <- cbind(
    x = as.numeric(tapply(d$sampled$reported_x, site_levels, mean)),
    y = as.numeric(tapply(d$sampled$reported_y, site_levels, mean))
  )
  rownames(site_coordinates) <- as.character(seq_len(nrow(site_coordinates)))
  list(sites = sites, site_values = sort(unique(raw_sites)), site_coordinates = site_coordinates)
}

# What differs between the data rebuilt here and a production truth file
# (`truth_<scheme>_s<seed>_l<loci>.rds`): character(0) when nothing does.
paper1_check_data <- function(d, truth_file) {
  ref <- readRDS(truth_file)
  bad <- character(0)
  same <- function(name, a, b) if (!isTRUE(all.equal(a, b, check.attributes = FALSE))) bad <<- c(bad, name)
  same("sampled", d$sampled, ref$sampled)
  same("true_coi", d$sim$sample_cois, ref$true_coi)
  same("observed_loci", d$observed_loci, ref$meta$observed_loci)
  same("obs_stats", d$sim$obs_stats, ref$obs_stats)
  if (!is.null(d$truth)) same("truth", d$truth, ref$truth)
  bad
}

paper1_truth_extras <- function(d) {
  field <- d$field; g <- field$genomes; sampled <- d$sampled
  n <- nrow(sampled)
  strains <- lapply(sampled$id, function(h) field$infections[[h]])
  sample_of <- rep(seq_len(n), lengths(strains))
  strain <- unlist(strains)
  root <- field$root[strain]

  # Where each host is counted: its village, or its nearest facility.
  fac <- d$facilities
  host_site <- if (d$site_col == "village") {
    field$hosts$village
  } else {
    vapply(seq_len(nrow(field$hosts)), function(h) {
      which.min((fac[, 1] - field$hosts$x[h])^2 + (fac[, 2] - field$hosts$y[h])^2)
    }, integer(1))
  }
  # The host a genome arose in: the log has one row a genome made after the
  # start; a founder's host is not logged, so it stays NA.
  born_host <- rep(NA_integer_, nrow(g$alleles))
  if (!is.null(field$log) && nrow(field$log)) born_host[field$log$id] <- field$log$host

  # A strain's lineage: the hosts its clone line arose in, and the same for
  # the two parents of the clone line's first genome (NA for an import or a
  # founder).
  parent_root <- function(k) {
    p <- g$parents[root, k]
    ifelse(is.na(p), NA_integer_, field$root[p])
  }
  strain_table <- data.frame(
    sample = sample_of, sample_id = d$sim$sample_ids[sample_of],
    strain = strain, root = root,
    weight = unlist(d$sim$strain_weights),
    root_born = g$born[root], root_host = born_host[root],
    root_site = host_site[born_host[root]],
    parent_root_1 = parent_root(1L), parent_root_2 = parent_root(2L),
    oocyst = g$oocyst[root],
    stringsAsFactors = FALSE
  )
  strain_table$imported_or_founder <- is.na(g$parents[root, 1])

  # Lineage count at each locus of each sample, at every depth: the number
  # of distinct descent labels among its strains there. Its mean over loci is
  # the sample's true effective COI at that depth.
  depths <- field$depths
  lineages <- lapply(seq_along(depths), function(dd) {
    lab <- g$labels[[dd]]
    t(vapply(strains, function(s) {
      if (length(s) == 1L) return(rep(1L, ncol(lab)))
      apply(lab[s, , drop = FALSE], 2L, function(x) length(unique(x)))
    }, integer(ncol(g$alleles))))
  })
  names(lineages) <- paste0("depth_", depths)
  distinct_alleles <- t(vapply(strains, function(s) {
    if (length(s) == 1L) return(rep(1L, ncol(g$alleles)))
    apply(g$alleles[s, , drop = FALSE], 2L, function(x) length(unique(x)))
  }, integer(ncol(g$alleles))))

  # Each site's allele frequencies, two ways: the lattice's table at the
  # site's sampled hosts' demes (the deep background), and the strains in
  # every infected host counted at the site at sampling (the standing
  # parasites, kin and all).
  st <- paper1_sites(d)
  k_sites <- nrow(st$site_coordinates)
  all_strain <- unlist(field$infections)
  all_host <- rep(seq_along(field$infections), lengths(field$infections))
  all_site <- match(host_site[all_host], st$site_values)
  site_freq_background <- lapply(seq_len(k_sites), function(k) {
    demes <- sampled$deme[st$sites == k]
    lapply(d$landscape, function(p) colMeans(p[demes, , drop = FALSE]))
  })
  site_freq_standing <- lapply(seq_len(k_sites), function(k) {
    rows <- all_strain[which(all_site == k)]
    lapply(seq_along(d$landscape), function(l) {
      tabulate(g$alleles[rows, l], ncol(d$landscape[[l]])) / length(rows)
    })
  })
  pooled_freq <- lapply(d$landscape, function(p) { q <- colMeans(p); q / sum(q) })

  list(
    scheme = d$scheme, seed = d$seed,
    strain_table = strain_table,
    strain_alleles = g$alleles[strain, , drop = FALSE],
    lineages = lineages, distinct_alleles = distinct_alleles,
    depths = depths,
    sites = st$sites, site_values = st$site_values, site_coordinates = st$site_coordinates,
    site_freq_background = site_freq_background,
    site_freq_standing = site_freq_standing,
    site_strains = tabulate(all_site, k_sites),
    pooled_freq = pooled_freq,
    host_site = host_site
  )
}
