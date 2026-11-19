# Effective draws per CPU second in the paper's configuration on Zambezi
# (namibia_data, Region == "Zambezi"; as paper_config_moves.R: known sites
# with the site field, free origins, two parents, descent shares, sides),
# build against build and slot_group_limit against slot_group_limit: one
# chain per build, limit and seed, timed by the process's user time, with
# the effective sample size (coda) of label-free summaries of the clone
# state the slot move changes (shared clones, their carriers, related
# groups of two or more clones and the clones in them), the
# log-likelihood, the mean COI and the clone fill, partial member and
# member side rates. Run from the package root:
#
#   Rscript data-raw/profiling/paper_config_ess.R <lib>[@<limit>,...] ... \
#     [--burnin=1000] [--draws=2000] [--seeds=2] [--out=<rds>]
#
# A library given as <lib>@0,20 runs at slot_group_limit 0 and 20; given
# alone, at the build's default (a build before the option weighs every
# group). SIDES=false in the environment runs with parent_sides = FALSE.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(".*=", "", hit) else default
}
libs <- grep("^--", args, value = TRUE, invert = TRUE)
burnin <- as.integer(opt("burnin", 1000L))
draws <- as.integer(opt("draws", 2000L))
seeds <- as.integer(opt("seeds", 2L))

if (length(libs) >= 1 && libs[1] == "run") {
  suppressMessages(library(moire, lib.loc = libs[2]))
  seed <- as.integer(libs[3])
  limit <- suppressWarnings(as.integer(libs[4]))
  long <- as.data.frame(moire::namibia_data)
  long <- long[long$Region == "Zambezi", ]
  data <- load_long_form_data(long[, c("sample_id", "locus", "allele")],
                              warn_uninformative = FALSE)
  facility <- long$HealthFacility[match(data$sample_ids, long$sample_id)]
  facilities <- utils::read.csv("data-raw/spatial_namibia/facilities.csv",
                                stringsAsFactors = FALSE)
  sites <- sort(unique(facility))
  labels <- stats::setNames(match(facility, sites), data$sample_ids)
  coordinates <- as.matrix(facilities[match(sites, facilities$HealthFacility),
                                      c("east_km", "north_km")])
  rownames(coordinates) <- seq_along(sites)
  opts <- list(
    data, population_labels = labels, site_field = TRUE,
    site_coordinates = coordinates, free_origin = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, group_parents = 2L, descent_share = TRUE,
    verbose = FALSE, burnin = burnin, samples_per_chain = draws,
    pt_chains = 1, seed = seed
  )
  if (Sys.getenv("SIDES", "true") == "false") opts$parent_sides <- FALSE
  if (!is.na(limit)) opts$slot_group_limit <- limit
  t <- system.time(fit <- do.call(run_mcmc, opts))
  chain <- fit$chains[[1]]
  steps <- length(chain$llik_sample)
  per_step <- t(vapply(seq_len(steps), function(s) {
    held <- unlist(lapply(chain$carried_clones, `[[`, s))
    carriers <- tabulate(held, nbins = max(c(held, 1L)))
    family <- chain$clone_family[[s]]
    alive <- which(carriers > 0)
    sizes <- table(family[alive])
    c(shared_clones = sum(carriers >= 2),
      shared_carriers = sum(carriers[carriers >= 2]),
      groups = sum(sizes >= 2),
      grouped_clones = sum(sizes[sizes >= 2]))
  }, numeric(4)))
  series <- cbind(
    per_step,
    llik = chain$llik_sample,
    mean_coi = unlist(chain$mean_coi),
    clone_fill = unlist(chain$clone_fill_rate),
    partial_member = unlist(chain$partial_member_rate),
    member_side = if (length(chain$member_side_rate)) unlist(chain$member_side_rate) else NA
  )
  ess <- apply(series, 2, function(v) {
    if (all(is.finite(v)) && stats::var(v) > 0) coda::effectiveSize(v) else NA
  })
  saveRDS(list(seconds = t[["user.self"]], ess = ess, means = colMeans(series)), libs[5])
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
jobs <- do.call(rbind, lapply(libs, function(spec) {
  parts <- strsplit(spec, "@", fixed = TRUE)[[1]]
  limit <- if (length(parts) > 1) as.integer(strsplit(parts[2], ",")[[1]]) else NA_integer_
  expand.grid(lib = parts[1], limit = limit, seed = seq_len(seeds),
              stringsAsFactors = FALSE)
}))
jobs$file <- vapply(seq_len(nrow(jobs)), function(i) tempfile(fileext = ".rds"), "")
for (i in seq_len(nrow(jobs))) {
  system2("Rscript", c(script, "run", jobs$lib[i], jobs$seed[i],
                       ifelse(is.na(jobs$limit[i]), "NA", jobs$limit[i]), jobs$file[i],
                       paste0("--burnin=", burnin), paste0("--draws=", draws)),
          wait = FALSE)
}
while (!all(file.exists(jobs$file))) Sys.sleep(10)
Sys.sleep(2)
res <- lapply(jobs$file, readRDS)
jobs$seconds <- vapply(res, `[[`, numeric(1), "seconds")
rows <- lapply(split(seq_len(nrow(jobs)), paste(jobs$lib, jobs$limit)), function(idx) {
  ess <- do.call(rbind, lapply(res[idx], `[[`, "ess"))
  means <- do.call(rbind, lapply(res[idx], `[[`, "means"))
  secs <- mean(jobs$seconds[idx])
  data.frame(lib = basename(jobs$lib[idx[1]]), limit = jobs$limit[idx[1]],
             seconds = secs, quantity = colnames(ess),
             ess = apply(ess, 2, mean, na.rm = TRUE),
             ess_per_second = apply(ess, 2, mean, na.rm = TRUE) / secs,
             mean = colMeans(means), row.names = NULL)
})
out <- do.call(rbind, rows)
print(out, digits = 3, row.names = FALSE)
if (!is.null(opt("out", NULL))) saveRDS(list(jobs = jobs, results = res, table = out), opt("out", NULL))
