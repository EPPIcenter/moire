# Spatial allele-frequency fit on the packaged Namibia microsatellites.
# Tessema et al. (eLife 2019, 10.7554/eLife.43510) publish facility names
# and no coordinates. Each facility is matched to a GPS point in the
# public health-facility database of Maina et al. (Sci Data 2019,
# 10.1038/s41597-019-0142-2). Samples at a facility share that point.
# Coordinates passed to run_mcmc() are kilometres from the mean location.

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
})
pkgload::load_all(debug = FALSE)

ssa_path <- "data-raw/spatial_namibia/sub-saharan_health_facilities.xlsx"
if (!file.exists(ssa_path)) {
  ssa_path <- "/tmp/namibia-elife/ssa.xlsx"
}

crosswalk <- tibble::tribble(
  ~HealthFacility, ~Facility_n,
  "Andara DH", "Andara District Hospital",
  "Biro C", "Biro Clinic",
  "Divundu C", "Divundu Clinic",
  "Kangongo C", "Kangongo Clinic",
  "Mayara C", "Mayara Clinic",
  "Mutjiku C", "Mutjiku Clinic",
  "Old Bagani C", "Old Bagani Clinic",
  "Shadikongoro C", "Shadikongoro Clinic",
  "Karukuta C", "Karukuta Clinic",
  "Katere C", "Katere Clinic",
  "Mabushe", "Mabushe Clinic",
  "Mbambi East", "Mbambi Clinic (Nyangana)",
  "Ndonga Linenea", "Ndonga Linena Clinic",
  "Nyangana DH", "Nyangana District Hospital",
  "Shinyungwe C", "Shinyungwe Clinic",
  "Kaisosi C", "Kaisosi Clinic",
  "Kayengona C", "Kayengona Clinic",
  "Mashare C", "Mashare Clinic",
  "Ndama C", "Ndama Clinic",
  "Nkarapamwe C", "Nkarapamwe Clinic",
  "Rundu DH", "Rundu Intermediate Hospital",
  "Sambyu HC", "Sambyu Health Centre",
  "Sauyemwa C", "Sauyemwa Clinic",
  "Chinchimani C", "Chinchimani Clinic",
  "Choi C", "Choi Clinic",
  "Kanono C", "Kanono Clinic",
  "Kasheshe C", "Kasheshe Clinic",
  "Sesheke C", "Sesheke Clinic",
  "Sibbinda HC", "Sibbinda Health Centre"
)

facilities <- read_excel(ssa_path) |>
  filter(Country == "Namibia", Facility_n %in% crosswalk$Facility_n) |>
  select(Facility_n, Facility_t, Admin1, Lat, Long, LL_source) |>
  inner_join(crosswalk, by = "Facility_n")

if (nrow(facilities) != nrow(crosswalk)) {
  stop("facility match is not one-to-one")
}

lat0 <- mean(facilities$Lat)
lon0 <- mean(facilities$Long)
km_per_deg_lon <- 111.32 * cos(lat0 * pi / 180)
facilities <- facilities |>
  mutate(
    east_km = (Long - lon0) * km_per_deg_lon,
    north_km = (Lat - lat0) * 110.574
  )

dir.create("data-raw/spatial_namibia", showWarnings = FALSE)
utils::write.csv(facilities, "data-raw/spatial_namibia/facilities.csv", row.names = FALSE)

epi <- namibia_data |>
  distinct(sample_id, HealthFacility, HealthDistrict, Region)
samples <- load_long_form_data(
  namibia_data |> select(sample_id, locus, allele),
  warn_uninformative = FALSE
)
epi <- epi[match(samples$sample_ids, epi$sample_id), ]
stopifnot(identical(epi$sample_id, samples$sample_ids))
coordinates <- as.matrix(facilities[match(epi$HealthFacility, facilities$HealthFacility),
  c("east_km", "north_km")])
knots <- as.matrix(facilities[, c("east_km", "north_km")])
rownames(coordinates) <- NULL
cat(
  "samples", length(samples$sample_ids),
  "loci", length(samples$loci),
  "knots", nrow(knots),
  "span_km", round(max(dist(knots)), 1), "\n"
)

burnin <- as.integer(Sys.getenv("NAMIBIA_BURNIN", "20"))
samples_per_chain <- as.integer(Sys.getenv("NAMIBIA_SAMPLES", "0"))
thin <- as.integer(Sys.getenv("NAMIBIA_THIN", "1"))
relatedness <- identical(Sys.getenv("NAMIBIA_RELATEDNESS", "TRUE"), "TRUE")
replot <- identical(Sys.getenv("NAMIBIA_REPLOT"), "TRUE")

if (replot) {
  fit <- readRDS("data-raw/spatial_namibia/fit.rds")
  out <- utils::read.csv("data-raw/spatial_namibia/field.csv",
    stringsAsFactors = FALSE)
  samples_per_chain <- 1L
} else {
t0 <- Sys.time()
fit <- run_mcmc(
  samples, samples$is_missing,
  spatial = TRUE,
  coordinates = coordinates,
  knots = knots,
  allow_relatedness = relatedness,
  burnin = burnin,
  samples_per_chain = samples_per_chain,
  thin = thin,
  pt_chains = 1,
  adapt_temp = FALSE,
  max_coi = as.integer(Sys.getenv("NAMIBIA_MAX_COI", "40")),
  verbose = TRUE,
  seed = 7
)
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
sweeps <- burnin + samples_per_chain
cat(sprintf("elapsed %.1f s, %.3f s/sweep, relatedness %s\n",
  elapsed, elapsed / sweeps, relatedness))
}

if (samples_per_chain > 0) {
  if (!replot) {
  saveRDS(fit, "data-raw/spatial_namibia/fit.rds")
  field <- summarize_spatial_field(fit)
  coi <- summarize_spatial_coi(fit)
  n_at <- epi |>
    count(HealthFacility, name = "n_samples")
  out <- facilities |>
    left_join(n_at, by = "HealthFacility") |>
    mutate(
      field_mean = field$field_mean,
      field_lower = field$field_lower,
      field_upper = field$field_upper,
      lambda_mean = coi$lambda_mean,
      lambda_lower = coi$lambda_lower,
      lambda_upper = coi$lambda_upper
    )
  utils::write.csv(out, "data-raw/spatial_namibia/field.csv", row.names = FALSE)
  rates <- fit$chains[[1]]$acceptance_rates[[1]]
  accept <- rates$spatial_accept
  coi_accept <- rates$coi_spatial_accept
  cat(sprintf(
    "frequency length %.1f km (%.1f, %.1f); w accept %.2f; ell accept %.2f\n",
    field$length_mean, field$length_lower, field$length_upper,
    accept[1] / accept[2], accept[3] / accept[4]
  ))
  cat(sprintf(
    "coi length %.1f km (%.1f, %.1f); scale %.2f (%.2f, %.2f)\n",
    coi$length_mean, coi$length_lower, coi$length_upper,
    coi$scale_mean, coi$scale_lower, coi$scale_upper
  ))
  cat(sprintf(
    "coi accept w %.2f ell %.2f scale %.2f alpha %.2f; neutral cor %.2f\n",
    coi_accept[1] / coi_accept[2], coi_accept[3] / coi_accept[4],
    coi_accept[5] / coi_accept[6], coi_accept[7] / coi_accept[8],
    coi$neutral_correlation_mean
  ))
  print(out |>
    arrange(east_km) |>
    select(HealthFacility, Admin1, n_samples, east_km, north_km,
      field_mean, lambda_mean, lambda_lower, lambda_upper))
  }

  rel <- vapply(fit$chains[[1]]$relatedness, mean, numeric(1))
  h <- do.call(rbind, fit$chains[[1]]$coi_field)
  cat(sprintf(
    "relatedness %.3f; coi field %.2f to %.2f; baseline %.2f\n",
    mean(rel), min(h), max(h), mean(fit$chains[[1]]$coi_baseline)
  ))

  label_at <- c(
    "Rundu DH", "Nyangana DH", "Andara DH", "Divundu C",
    "Choi C", "Sibbinda HC"
  )
  # Andara and Divundu are 11 km apart, so their labels are shifted
  # along the river instead of stacked on the same point.
  label_dx <- c(
    "Rundu DH" = 0, "Nyangana DH" = 0, "Andara DH" = -28,
    "Divundu C" = 22, "Choi C" = 0, "Sibbinda HC" = 0
  )
  label_dy <- c(
    "Rundu DH" = -7, "Nyangana DH" = -7, "Andara DH" = -8,
    "Divundu C" = -8, "Choi C" = 6, "Sibbinda HC" = 6
  )
  point_cex <- 0.7 + 1.2 * sqrt(out$n_samples / max(out$n_samples))

  plot_facilities <- function(z, palette, title, digits) {
    z_col <- hcl.colors(100, palette)[
      cut(z, 100, labels = FALSE, include.lowest = TRUE)
    ]
    plot(out$east_km, out$north_km, col = z_col, pch = 19, asp = 1,
      cex = point_cex, xlab = "East (km)", ylab = "North (km)", main = title)
    lab <- out[match(label_at, out$HealthFacility), ]
    text(
      lab$east_km + label_dx[lab$HealthFacility],
      lab$north_km + label_dy[lab$HealthFacility],
      lab$HealthFacility, cex = 0.55
    )
    breaks <- pretty(range(z), n = 4)
    usr <- par("usr")
    legend(
      x = usr[1] + 0.38 * (usr[2] - usr[1]), y = usr[4],
      legend = format(breaks, digits = digits, trim = TRUE),
      fill = hcl.colors(length(breaks), palette), bty = "n", cex = 0.6,
      title = "low to high"
    )
  }

  grDevices::png(
    "data-raw/spatial_namibia/field.png",
    width = 1400, height = 720, res = 140
  )
  layout(matrix(c(1, 2), ncol = 1), heights = c(1.15, 1))
  par(mar = c(4, 4, 2, 1))
  plot_facilities(out$field_mean, "Blue-Red 3",
    "Neutral score at each facility", 2)
  plot(fit$chains[[1]]$spatial_length, type = "l", ylim = c(0, 500),
    xlab = "Draw", ylab = "Correlation length (km)",
    main = "Frequency length")
  grDevices::dev.off()

  grDevices::png(
    "data-raw/spatial_namibia/coi.png",
    width = 1400, height = 900, res = 140
  )
  layout(matrix(c(1, 1, 2, 3), ncol = 2, byrow = TRUE), heights = c(1.15, 1))
  par(mar = c(4, 4, 2, 1))
  plot_facilities(out$lambda_mean, "YlOrRd",
    "Mean effective complexity", 2)
  plot(fit$chains[[1]]$coi_length, type = "l", ylim = c(0, 500),
    xlab = "Draw", ylab = "Correlation length (km)",
    main = "Complexity length")
  abline(h = 10, lty = 2, col = "grey40")
  plot(fit$chains[[1]]$coi_scale, type = "l", ylim = c(0, 1),
    xlab = "Draw", ylab = "Scale",
    main = "Complexity scale")
  grDevices::dev.off()

  grDevices::png(
    "data-raw/spatial_namibia/score_vs_coi.png",
    width = 900, height = 800, res = 140
  )
  par(mar = c(4, 4, 2, 1))
  regions <- sort(unique(out$Admin1))
  region_col <- setNames(hcl.colors(length(regions), "Dark 3"), regions)
  plot(out$field_mean, out$lambda_mean, pch = 19,
    col = region_col[out$Admin1],
    cex = point_cex, xlab = "Neutral score",
    ylab = "Mean effective complexity",
    main = "Score and complexity at each facility")
  scatter_pos <- c(
    "Rundu DH" = 4, "Nyangana DH" = 1, "Andara DH" = 2,
    "Divundu C" = 4, "Choi C" = 3, "Sibbinda HC" = 2
  )
  lab <- out[match(label_at, out$HealthFacility), ]
  text(lab$field_mean, lab$lambda_mean, lab$HealthFacility,
    cex = 0.55, pos = scatter_pos[lab$HealthFacility])
  legend("topright", legend = regions, col = region_col, pch = 19,
    bty = "n", cex = 0.7)
  grDevices::dev.off()
}
