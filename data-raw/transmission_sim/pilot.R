# A pilot of the transmission simulator against the model: one small
# field, one sample, one short fit, and the model's reading of every pair
# of sampled hosts beside the truth by kind of relative and by depth.
# Stage 5 (design/specs/simulator.md): to see what a fit of minutes gives
# before any cluster run, not a gate.
#
#   Rscript data-raw/transmission_sim/pilot.R <lib> <out.rds> [seed] [hosts sampled] [loci] [scheme] [chains] [burnin] [samples] [model]
#
# Defaults: seed 1, 100 hosts, 26 loci (drawn from the panel, in map
# order), the reactive scheme (20 index hosts, 2 km), 2 chains, 500
# burn-in, 300 samples, model `none`. The field: 1,500 hosts on a 6 x 6
# lattice, 20 steps, dispersal 2 km. `model` is `none` (clone_sharing,
# clone_families and group_parents = 2, one population) or `paper`
# (known sites by sampled village with the site field at mean reported
# coordinates, free_origin, founder_mismatch_beta = 1e5, kin_table_moves
# with kin_table_shift = 0, clone_formation_fraction = 0, descent_share).
a <- commandArgs(trailingOnly = TRUE)
arg <- function(k, d) if (length(a) >= k) a[k] else d
lib <- a[1]; out <- a[2]
seed <- as.integer(arg(3, 1)); n <- as.integer(arg(4, 100)); num_loci <- as.integer(arg(5, 26))
scheme <- arg(6, "reactive"); chains <- as.integer(arg(7, 2)); burnin <- as.integer(arg(8, 500)); samples <- as.integer(arg(9, 300))
model <- arg(10, "none")
if (!model %in% c("none", "paper")) stop("model must be none or paper")
suppressMessages(library(moire, lib.loc = lib))
source("data-raw/sampling_frame/stepping_stone.R")
for (f in c("meiosis.R", "transmission.R", "field.R", "sampling.R")) source(file.path("data-raw/transmission_sim", f))
set.seed(seed)
panel <- read_panel("data-raw/transmission_sim/panels/mad4hatter_d1.csv")
# The field is simulated at every locus of the panel, so that a seed's
# field is the same whatever `loci`; the loci observed are drawn apart.
r <- recombination_fractions(panel)
field_loci <- nrow(panel)
side <- 6L; spacing <- 10
landscape <- simulate_landscape(side = side, size = 100L, num_loci = field_loci,
                                num_alleles = sample(4:12, field_loci, replace = TRUE), generations = 600L)
hosts <- make_hosts(1500L, side, spacing, villages = 16L)
field <- simulate_field(hosts, landscape, r, dispersal = 2, bite_rate = 0.6, cotransmission = 0.5)
sampled <- if (scheme == "reactive") sample_field(field, "reactive", n = n, index = 20L, radius = 2) else sample_field(field, scheme, n = n)
observed_loci <- sort(sample.int(field_loci, num_loci))
sim <- observe_sample(field, sampled, landscape, loci = observed_loci, epsilon_pos = 0.01, epsilon_neg = 0.05)
truth <- pair_table(field, sampled)
started <- Sys.time()
if (model == "none") {
  fit <- moire::run_mcmc(sim, sim$is_missing, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
                         num_chains = chains, num_cores = chains, burnin = burnin, samples_per_chain = samples,
                         verbose = FALSE, seed = 1000L + seed)
} else {
  sites <- match(sampled$village, sort(unique(sampled$village)))
  names(sites) <- sim$sample_ids
  site_levels <- factor(sites, levels = seq_len(max(sites)))
  site_coordinates <- cbind(
    x = as.numeric(tapply(sampled$reported_x, site_levels, mean)),
    y = as.numeric(tapply(sampled$reported_y, site_levels, mean))
  )
  rownames(site_coordinates) <- as.character(seq_len(nrow(site_coordinates)))
  fit <- moire::run_mcmc(sim, sim$is_missing, clone_sharing = TRUE, clone_families = TRUE,
                         group_parents = 2L, founder_mismatch_beta = 1e5,
                         free_origin = TRUE, population_labels = sites,
                         site_field = TRUE, site_coordinates = site_coordinates,
                         kin_table_moves = TRUE, kin_table_shift = 0,
                         clone_formation_fraction = 0, descent_share = TRUE,
                         num_chains = chains, num_cores = chains, burnin = burnin, samples_per_chain = samples,
                         verbose = FALSE, seed = 1000L + seed)
}
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
pairs <- moire::summarize_shared_clones(fit)$pairs
key <- function(x, y) paste(pmin(x, y), pmax(x, y))
m <- match(key(truth$i, truth$j), key(match(pairs$sample_1, sim$sample_ids), match(pairs$sample_2, sim$sample_ids)))
truth$post_related <- pairs$post_related[m]
truth$post_descent <- pairs$post_shared_descent[m]
coi <- moire::summarize_coi(fit)
saveRDS(list(truth = truth, sampled = sampled, coi = coi, true_coi = sim$sample_cois, minutes = minutes,
             arguments = a), out)

cat(sprintf("%d hosts sampled (%s), %d loci, mean COI %.2f; %d chains x (%d + %d); %.1f minutes\n", nrow(sampled), scheme,
            num_loci, mean(sim$sample_cois), chains, burnin, samples, minutes))
cat(sprintf("COI: mean absolute error %.2f\n", mean(abs(coi$post_coi_mean[match(sim$sample_ids, coi$sample_id)] - sim$sample_cois))))
cat("By kind of the closest pair of strains one step back (shared descent: truth at depth 1 and the model's; related: called at post_related over 0.5):\n")
by_kind <- do.call(rbind, lapply(split(truth, truth$kind), function(x) data.frame(
  pairs = nrow(x), truth = mean(x$descent_1), model = mean(x$post_descent), called = sum(x$post_related > 0.5),
  mean_related = mean(x$post_related))))
print(by_kind, digits = 3)
# Pairs unrelated one step back, by the deepest truth: how far back the
# model sees.
far <- truth[truth$kind == "unrelated", ]
far$band <- cut(far$descent_20, c(-Inf, 0, 0.05, 0.125, 0.25, Inf), labels = c("0", "up to 0.05", "0.05 to 0.125", "0.125 to 0.25", "over 0.25"))
cat("Pairs unrelated one step back, by their shared descent 20 steps back:\n")
print(do.call(rbind, lapply(split(far, far$band), function(x) data.frame(
  pairs = nrow(x), truth_5 = mean(x$descent_5), truth_20 = mean(x$descent_20), model = mean(x$post_descent),
  called = sum(x$post_related > 0.5)))), digits = 3)
