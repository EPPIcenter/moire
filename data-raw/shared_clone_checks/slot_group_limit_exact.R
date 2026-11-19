# The slot move with slot_group_limit against the exact posterior over the
# clone state (clone_slot_probe), in the settings of
# test-clone-slot-conditional-limit.R and one more: descent shares with
# two origins and sides (6,898,468 states, about three minutes to
# enumerate). Prints each setting's p-value, drift and draws outside the
# enumeration for the slot move and the whole sweep. With a library built
# by slot_group_limit_planted.sh it shows whether the probes catch that
# plant. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/slot_group_limit_exact.R [<lib>] \
#     [--limit=1] [--scale=1] [--settings=urn,sides,descent,descent_sides,outcross,origins]
#
# Without <lib> it loads the working tree (devtools::load_all). --scale
# multiplies every setting's draws (the urn's 80,000 at 1).

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(".*=", "", hit) else default
}
lib <- grep("^--", args, value = TRUE, invert = TRUE)
if (length(lib)) {
  suppressMessages(library(moire, lib.loc = lib[1]))
} else {
  suppressMessages(devtools::load_all(quiet = TRUE))
}
for (f in c("helper-probe.R", "helper-slot-probe.R")) {
  source(file.path("tests", "testthat", f))
}
limit <- as.integer(opt("limit", "1"))
scale <- as.numeric(opt("scale", "1"))
settings <- strsplit(opt("settings", "urn,sides,descent,descent_sides,outcross,origins"),
                     ",")[[1]]

three_samples <- function() {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 1, num_samples = 3, locus_freq_alphas = list(rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
}
sites_args <- function(...) {
  data <- three_samples()
  probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    population_labels = setNames(c(1L, 1L, 2L), data$sample_ids),
    group_parents = 2L, free_origin = TRUE,
    site_freqs = list(list(c(0.7, 0.2, 0.1)), list(c(0.1, 0.2, 0.7))),
    outsider_local_alpha = 1, outsider_local_beta = 4, slot_group_limit = limit, ...
  )
}
sites_probe <- function(args, moves, draws, ...) {
  moire:::clone_slot_probe(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 1L),
    latent = list(list(c(0L, 1L)), list(0L), list(1L)),
    rho = 0.9, gamma = 3, eta = 0.2, draws = as.integer(draws * scale),
    move = moves, xi = 0.6, ...
  )
}
one_site_probe <- function(args, moves, draws, ...) {
  moire:::clone_slot_probe(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
    latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
    rho = 0.9, gamma = 3, eta = 0.1, draws = as.integer(draws * scale),
    move = moves, xi = 0.6, ...
  )
}

runs <- list(
  urn = function() one_site_probe(probe_args(slot_probe_data(),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    slot_group_limit = limit), c("slots", "all"), 80000),
  sides = function() one_site_probe(probe_args(slot_probe_data(),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    group_parents = 2L, descent_share = FALSE, slot_group_limit = limit),
    c("slots", "all"), 30000, member_side = 0.5),
  descent = function() sites_probe(sites_args(descent_share = TRUE,
    descent_share_levels = 1L, descent_share_alpha = 1, descent_share_beta = 1,
    parent_sides = FALSE), c("slots", "all"), 30000),
  descent_sides = function() sites_probe(sites_args(descent_share = TRUE,
    descent_share_levels = 1L, descent_share_alpha = 1, descent_share_beta = 1,
    parent_sides = TRUE), c("slots", "all"), 30000, member_side = 0.5),
  outcross = function() sites_probe(sites_args(descent_share = TRUE,
    descent_share_levels = 1L, descent_share_alpha = 2, descent_share_beta = 1,
    outcross = TRUE, outcross_concentration = 0.25, parent_sides = FALSE),
    c("slots", "sweep"), 60000),
  origins = function() sites_probe(sites_args(descent_share = FALSE,
    parent_sides = FALSE), c("slots", "all"), 30000)
)

for (name in settings) {
  start <- Sys.time()
  res <- runs[[name]]()
  for (move in names(res$count)) {
    cat(sprintf("%-14s %-6s limit %d: p %.3g, drift %.2g, outside %d (%d states, %.0f s)\n",
                name, move, limit,
                slot_probe_p_value(list(prob = res$prob, count = res$count[[move]])),
                res$drift[[move]], res$outside[[move]], length(res$key),
                as.numeric(Sys.time() - start, units = "secs")))
  }
}
