# Geweke (2004) check of the site field's moves (ADR-0017, step 4): a
# successive-conditional chain (geweke_probe: a sweep given the data, then
# fresh presence/absence data given the latent genotypes) keeps the joint,
# so its field draws follow the field's prior. They are compared here with
# draws from that prior, simulated directly: variance and nugget uniform,
# length log-uniform, each locus's ancestral table flat Dirichlet, the
# field a Gaussian process with covariance s R, every table's entries at
# least 1e-12 (the support).
#
#   Rscript data-raw/site_field/geweke.R <lib> [steps] [plain|clones|kin|descent|outcross] [chains] [out.rds]
#
# `kin` is `clones` with the kin-table moves (`kin_table_moves`), and
# `descent` is `kin` with descent shares (`descent_share`, ADR-0017 step 6)
# and partial members made common (Beta(1, 1) on their rate): a partial
# member's other alleles are its outsider origin's table's (parent law,
# second version), so its group's founders read a second site's table,
# and the field's moves must keep the field's prior all the same. Its
# report adds the outsider local rate psi less its prior mean of a half,
# and the clones whose outsider origin is their group's origin less half
# the clones (each clone's is with chance psi), both exact. `outcross` is
# `descent` with outcrosses (`outcross`, ADR-0017 step 8) at
# OUTCROSS_CONCENTRATION in the environment (default 1, so that they are
# common): an outcross's outsider is drawn from its outsider origin's
# table. Its report adds the outcrosses and their clones less their exact
# means given the clone count (shared_clone_checks/outcross_means.R), and
# the partial members' rate and number less theirs, each mean 0 under the
# prior and free of the simulated prior's error. The field's 20,000 prior
# draws are few against 48 chains (SEED_OFF pools runs). With
# out.rds, the chains' field draws and state summaries are saved, so that
# the clone summaries of `clones` and `kin` runs can be compared: both keep
# the same joint, so they should agree.
#
# Every clone mode runs two parents, so each group has a parent likeness h
# (parent law, second version, (c)), here under a Beta(2, 3) prior, not
# flat, so that a move that leaves h's prior density out of its ratio
# shows. The report adds h summed, and squared, over the groups of two or
# more clones less their exact means given those groups' count (h is a
# draw of its prior whatever the groups), each mean 0.
#
# Every clone mode runs sides too (parent law, second version, (b)): each
# clone of a group at side * or one parent's, members under a Beta(2, 3)
# prior on their rate and partial members and outcrosses under Beta(3, 2),
# neither flat. The report adds both rates less their prior means, and,
# over the groups of two or more clones, the members at a side, the
# groups with a member at each side and the partial units at a side less
# their exact means given the groups' members and units and the rates,
# each mean 0.
#
# SEED_OFF in the environment shifts the chains' seeds (default 100), so
# that runs saved to out.rds can be pooled. SLOT_GROUP_LIMIT=<k> limits the
# slot move's new clone to k related groups (`slot_group_limit`) in the
# clone modes. SITE_FIELD_SAMPLER=rw|nuts selects `site_field_sampler`
# (default "rw").
#
# Several independent chains (4 by default, run in parallel): a summary's
# z uses the spread of the chains' means, which is honest about the slow
# mixing of a successive-conditional chain where a batch-means error
# within one chain is not.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
steps <- if (length(a) >= 2) as.integer(a[2]) else 20000L
mode <- if (length(a) >= 3) a[3] else "plain"
clone_sharing <- mode %in% c("clones", "kin", "descent", "outcross")
descent <- mode %in% c("descent", "outcross")
outcross_concentration <- as.numeric(Sys.getenv("OUTCROSS_CONCENTRATION", "1"))
site_field_sampler <- Sys.getenv("SITE_FIELD_SAMPLER", "rw")
num_chains <- if (length(a) >= 4) as.integer(a[4]) else 4L
likeness_prior <- c(2, 3)
member_side_prior <- c(2, 3)
partial_side_prior <- c(3, 2)
out_file <- if (length(a) >= 5) a[5] else NA
# SKIP, a comma-separated list of the move names sweep passes its hook (as
# in shared_clone_checks/geweke.R), leaves those moves out. A summary whose
# prior is independent of the moves' variables (h, the sides) keeps its
# prior whichever moves run, so leaving moves out finds the one that
# biases it.
skip <- strsplit(Sys.getenv("SKIP", ""), ",")[[1]]
suppressMessages(library(moire, lib.loc = lib))
source("tests/testthat/helper-probe.R")

set.seed(1)
# NUM_SITES (2 to 4, default 4), FREE_ORIGIN=false and PARENT_SIDES=false
# in the environment shrink the clone modes' setting, to find the
# smallest that shows a summary off its prior (model review, H6);
# NUM_LOCI (default 3) sets the loci. Leave out only moves on variables
# the summary's prior does not depend on and that sit above it in the
# model (tables, rates): with the latent genotypes or COI held the chain
# conditions on them and h is no longer at its prior.
num_sites <- as.integer(Sys.getenv("NUM_SITES", "4"))
alleles <- 3L
data <- moire::simulate_data(
  coi_rate = 1, num_samples = 12,
  locus_freq_alphas = replicate(as.integer(Sys.getenv("NUM_LOCI", "3")), rep(1, alleles), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.1
)
labels <- setNames(rep(seq_len(num_sites), length.out = 12), data$sample_ids)
coords <- cbind(c(0, 10, 0, 25), c(0, 0, 10, 25))[seq_len(num_sites), , drop = FALSE]
range <- c(5, 60)
extra <- if (clone_sharing) {
  list(clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
       free_origin = TRUE, max_coi = 4,
       kin_table_moves = mode %in% c("kin", "descent", "outcross"),
       descent_share = descent, descent_share_beta = 1,
       outcross = mode == "outcross", outcross_concentration = outcross_concentration,
       parent_likeness_alpha = likeness_prior[1], parent_likeness_beta = likeness_prior[2],
       member_side_alpha = member_side_prior[1], member_side_beta = member_side_prior[2],
       partial_side_alpha = partial_side_prior[1], partial_side_beta = partial_side_prior[2])
} else {
  list(max_coi = 4)
}
if (clone_sharing && Sys.getenv("FREE_ORIGIN") == "false") extra$free_origin <- FALSE
if (clone_sharing && Sys.getenv("PARENT_SIDES") == "false") extra$parent_sides <- FALSE
if (clone_sharing && nzchar(Sys.getenv("SLOT_GROUP_LIMIT"))) {
  extra$slot_group_limit <- as.integer(Sys.getenv("SLOT_GROUP_LIMIT"))
}
chains <- parallel::mclapply(seq_len(num_chains), function(i) {
  args <- do.call(probe_args, c(list(data,
    population_labels = labels, site_field = TRUE, site_coordinates = coords,
    site_field_length_range = range, site_field_sampler = site_field_sampler,
    burnin = 2000,
    seed = as.integer(Sys.getenv("SEED_OFF", "100")) + i), extra))
  res <- moire:::geweke_probe(args, burn = 2000L, sweeps = steps, thin = 5L, skip = skip)
  list(field = as.data.frame(res$site_field), summaries = as.data.frame(res$summaries))
}, mc.cores = num_chains)
if (!is.na(out_file)) saveRDS(chains, out_file)
summaries <- lapply(chains, `[[`, "summaries")
chains <- lapply(chains, `[[`, "field")

# The prior, simulated.
prior_draw <- function() {
  d <- as.matrix(dist(coords))
  repeat {
    variance <- runif(1)
    nugget <- runif(1)
    length <- exp(runif(1, log(range[1]), log(range[2])))
    r <- (1 - nugget) * exp(-d / length) + diag(nugget + 1e-8, num_sites)
    lower <- t(chol(r))
    ok <- TRUE
    out <- NULL
    for (l in 1:3) {
      anc <- rgamma(alleles, 1)
      anc <- anc / sum(anc)
      if (any(anc < 1e-12)) {
        ok <- FALSE
        break
      }
      s <- variance / pmax(anc, 0.01)
      g <- sapply(seq_len(alleles), function(a) sqrt(s[a]) * (lower %*% rnorm(num_sites)))
      x <- sweep(g, 2, log(anc), "+")
      p <- exp(x - apply(x, 1, max))
      p <- p / rowSums(p)
      if (any(p < 1e-12)) {
        ok <- FALSE
        break
      }
      if (l == 1) {
        out <- c(variance = variance, length = length, nugget = nugget,
                 anc = anc[1], first_site = p[1, 1], last_site = p[num_sites, 1])
      }
    }
    if (ok) return(out)
  }
}
set.seed(2)
prior <- as.data.frame(t(replicate(20000, prior_draw())))
# How far apart two sites' tables are, which the kernel and nugget set.
site_gap <- function(x) within(x, site_gap <- (first_site - last_site)^2)
prior <- site_gap(prior)
chains <- lapply(chains, site_gap)

# Per summary: means and quartiles of the chains against the prior's, the
# standard error of the mean from the spread of the chains' means.
report <- do.call(rbind, lapply(names(prior), function(nm) {
  means <- vapply(chains, function(ch) mean(ch[[nm]]), numeric(1))
  x <- unlist(lapply(chains, `[[`, nm))
  y <- prior[[nm]]
  se <- sqrt(var(means) / length(means) + var(y) / length(y))
  data.frame(summary = nm, chain_mean = mean(x), prior_mean = mean(y),
             z = (mean(x) - mean(y)) / se,
             chain_spread = sd(means),
             chain_q25 = unname(quantile(x, 0.25)), prior_q25 = unname(quantile(y, 0.25)),
             chain_q75 = unname(quantile(x, 0.75)), prior_q75 = unname(quantile(y, 0.75)))
}))
cat(sprintf("%d chains of %d recorded steps, mode %s, skipping %s\n",
            num_chains, nrow(chains[[1]]), mode,
            if (length(skip)) paste(skip, collapse = ", ") else "nothing"))
print(report, digits = 3, row.names = FALSE)

# Each chain's summaries less their exact prior means, mean 0, with a z
# from the spread of the chains' means.
exact_report <- function(given) {
  means <- t(vapply(given, colMeans, numeric(ncol(given[[1]]))))
  se <- apply(means, 2, sd) / sqrt(nrow(means))
  print(data.frame(mean = colMeans(means), se = se, z = colMeans(means) / se), digits = 3)
}
if (clone_sharing) {
  # Parent likeness: Beta(2, 3), mean 2 / 5 and second moment 1 / 5.
  ab <- sum(likeness_prior)
  cat("Parent likeness over the groups of two or more less its exact means:\n")
  exact_report(lapply(summaries, function(s) {
    cbind(likeness_given_groups = s$likeness_sum_2plus -
            likeness_prior[1] / ab * s$families_2plus,
          likeness_square_given_groups = s$likeness_square_sum_2plus -
            likeness_prior[1] * (likeness_prior[1] + 1) / (ab * (ab + 1)) * s$families_2plus)
  }))
  cat(sprintf("Groups of two or more: %.3g a step\n",
              mean(unlist(lapply(summaries, `[[`, "families_2plus")))))
  # Sides: the rates against their Beta means, the counts against their
  # exact means given the groups and the rates.
  cat("Sides less their exact means:\n")
  exact_report(lapply(summaries, function(s) {
    cbind(member_side_rate_less_mean = s$member_side_rate -
            member_side_prior[1] / sum(member_side_prior),
          partial_side_rate_less_mean = s$partial_side_rate -
            partial_side_prior[1] / sum(partial_side_prior),
          members_sided_given_groups = s$members_sided_2plus - s$members_sided_expected,
          members_both_sides_given_groups = s$members_both_sides_2plus -
            s$members_both_sides_expected,
          partial_sided_given_groups = s$partial_sided_2plus - s$partial_sided_expected)
  }))
  cat(sprintf("Members at a side in groups of two or more: %.3g a step; partial units: %.3g\n",
              mean(unlist(lapply(summaries, `[[`, "members_sided_2plus"))),
              mean(unlist(lapply(summaries, `[[`, "partial_sided_2plus")))))
}
if (descent) {
  # The outsider origins (two origins): psi ~ Beta(1, 1), and each clone's
  # outsider origin its group's origin with chance psi.
  cat("Outsider origins less their exact means:\n")
  exact_report(lapply(summaries, function(s) {
    cbind(outsider_local_rate_less_half = s$outsider_local_rate - 0.5,
          outsider_local_clones_less_half_clones = s$outsider_local_clones - s$clones / 2)
  }))
}

if (mode == "outcross") {
  # run_mcmc()'s priors on the groups (family_join_*) and the partial
  # members (descent_share_alpha), and the share's Beta(1, 1) above.
  source("data-raw/shared_clone_checks/outcross_means.R")
  # With them, the partial members' rate against its mean of a half and
  # their number against half the clones, exact too.
  given <- lapply(summaries, function(s) {
    cbind(outcross_given_clones(as.matrix(s), outcross_concentration, 1, 1, 1, 1),
          partial_member_rate_less_half = s$partial_member_rate - 0.5,
          partial_members_less_half_clones = s$partial_members - s$clones / 2)
  })
  means <- t(vapply(given, colMeans, numeric(4)))
  counts <- t(vapply(summaries, function(s) {
    colMeans(s[, c("clones", "partial_members", "outcrosses", "outcross_clones")])
  }, numeric(4)))
  cat("Clone counts (chain means):\n")
  print(colMeans(counts), digits = 3)
  cat("Counts less their exact means given the clone count:\n")
  print(data.frame(mean = colMeans(means), se = apply(means, 2, sd) / sqrt(nrow(means)),
                   z = colMeans(means) / (apply(means, 2, sd) / sqrt(nrow(means)))),
        digits = 3)
}
