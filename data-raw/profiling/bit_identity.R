# A speed-up that should leave the chains unchanged: runs the plain model
# (K = 1, K = 3, known sites, co-transmission, and a Namibia subset whose
# 6 to 35 allele loci reach both prob_any_missing paths), clone sharing and
# clone families (related groups, the urn) at K = 1 and K = 3 (parallel
# tempering on), the kin-table moves' paths with known sites (the parent
# law with free origins, under known tables, fitted tables and the site
# field with a table shift), targeted tempering at K = 3 (S chosen by
# the rule, and S given) with its default terms, and the parent law's second
# version (descent shares with two origins, parent likeness, sides on and
# off, outcrosses, the site field, three parents, and one site), against
# two builds, each in its own R process, and compares the chains with identical(). The
# kin-table moves are on wherever clone sharing is. At K = 3 the label
# schedule is fixed (label_gibbs_interval = 1) as well as automatic: the
# automatic schedule counts transmission evaluations as its cost, so a
# change that makes fewer of them can move it. A build with the
# population-group exchange runs with it off (group_exchange = FALSE).
# Run from the package root:
#
#   Rscript data-raw/profiling/bit_identity.R <lib_before> <lib_after>
#
# CONFIGS=<regex> in the environment runs only the configurations it matches.

args <- commandArgs(trailingOnly = TRUE)

run_configurations <- function(lib, out) {
  suppressMessages(library(moire, lib.loc = lib))
  sim <- function(families) {
    set.seed(4)
    simulate_data(
      coi_rate = 1.5, num_samples = 40,
      locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
      epsilon_pos = 0.01, epsilon_neg = 0.05,
      clone_sharing_fraction = 0.6, clone_concentration = 2,
      clone_families = families, group_drift = 0.36
    )
  }
  d <- sim(FALSE)
  df <- sim(TRUE)
  base <- list(
    verbose = FALSE, burnin = 60, samples_per_chain = 40, pt_chains = 3,
    thin = 2, seed = 7L, clone_sharing = TRUE, max_shared_clones = 2
  )
  # The population-group exchange off, in a build that has it: off, chains
  # match a build without it.
  if ("group_exchange" %in% names(formals(run_mcmc))) {
    base$group_exchange <- FALSE
  }
  # The kin moves' partner lists off (KIN_NEIGHBOURS, default 0), in a
  # build that has them: off, the moves draw uniformly, as before them.
  if ("kin_neighbours" %in% names(formals(run_mcmc))) {
    base$kin_neighbours <- as.integer(Sys.getenv("KIN_NEIGHBOURS", "0"))
  }
  # Descent shares off, in a build that has them (on by default with the
  # parent law from 2026-11-16): off, a group's clones are all members,
  # as before them.
  if ("descent_share" %in% names(formals(run_mcmc))) {
    base$descent_share <- FALSE
  }
  k3 <- list(num_populations = 3, population_concentration = 1)
  fixed <- list(label_gibbs_interval = 1L)
  # Targeted rungs near 1, so that swaps are accepted after S is frozen and
  # the tempered rungs reach the recorded chain.
  near_ladder <- list(pt_chains = c(1, 0.97, 0.94), adapt_temp = FALSE)
  plain <- list(clone_sharing = FALSE)
  long <- as.data.frame(moire::namibia_data)
  nam <- load_long_form_data(
    long[long$sample_id %in% unique(long$sample_id)[1:150],
         c("sample_id", "locus", "allele")])
  sites <- rep(c("a", "b", "c"), length.out = length(d$sample_ids))
  # Known sites with the parent law and free origins: the kin-table moves'
  # sums over a clone's origin. Run for longer, so that each kind of move
  # is accepted.
  kin_sites <- rep(c("a", "b", "c", "d"), length.out = length(df$sample_ids))
  set.seed(11)
  site_freqs <- replicate(4, replicate(8, {
    f <- stats::rgamma(5, 1)
    f / sum(f)
  }, simplify = FALSE), simplify = FALSE)
  kin <- list(df, clone_families = TRUE, population_labels = kin_sites,
              group_parents = 2L, free_origin = TRUE, max_shared_clones = 3,
              burnin = 300, samples_per_chain = 100)
  coordinates <- cbind(c(0, 10, 0, 25), c(0, 0, 15, 20))
  rownames(coordinates) <- c("a", "b", "c", "d")
  # The parent law's second version: descent shares with two origins (known
  # sites, free origins), parent likeness (two parents), sides on and off,
  # outcrosses, the site field, three parents, and one site (one origin).
  has_sides <- "parent_sides" %in% names(formals(run_mcmc))
  sides <- function(on) if (has_sides) list(parent_sides = on) else list()
  descent <- c(kin, list(descent_share = TRUE))
  one_site <- list(df, clone_families = TRUE, group_parents = 2L,
                   descent_share = TRUE, max_shared_clones = 3,
                   burnin = 300, samples_per_chain = 100)
  cfgs <- list(
    plain_k1 = c(list(d), plain),
    plain_k3_fixed = c(list(d), plain, k3, fixed),
    plain_k3_auto = c(list(d), plain, k3),
    plain_sites = c(list(d), plain, list(population_labels = sites)),
    plain_cotrans = c(list(d), plain, list(co_transmission = TRUE)),
    namibia_k1 = c(list(nam), plain),
    namibia_k3_auto = c(list(nam), plain, k3),
    sharing_k1 = list(d),
    sharing_k3_fixed = c(list(d), k3, fixed),
    sharing_k3_auto = c(list(d), k3),
    families_k1 = list(df, clone_families = TRUE),
    families_k3_fixed = c(list(df, clone_families = TRUE), k3, fixed),
    families_k3_auto = c(list(df, clone_families = TRUE), k3),
    kin_known_tables = c(kin, list(site_freqs = site_freqs)),
    kin_fitted_tables = kin,
    kin_table_shift = c(kin, list(site_field = TRUE, kin_table_shift = 2,
                                  site_coordinates = coordinates)),
    targeted_k3 = c(list(df, clone_families = TRUE, targeted_tempering = TRUE,
                         tempering_freeze_fraction = 0.5,
                         tempering_min_group = 2L), k3, fixed, near_ladder),
    targeted_given = c(list(df, clone_families = TRUE,
                            tempered_samples = df$sample_ids[1:10]), k3,
                       near_ladder),
    descent_sides = c(descent, sides(TRUE)),
    descent_no_sides = c(descent, sides(FALSE)),
    descent_outcross = c(descent, sides(TRUE), list(outcross = TRUE)),
    descent_outcross_no_sides = c(descent, sides(FALSE), list(outcross = TRUE)),
    descent_site_field = c(descent, sides(TRUE),
                           list(site_field = TRUE, site_coordinates = coordinates)),
    descent_site_field_no_sides = c(descent, sides(FALSE),
                                    list(site_field = TRUE, site_coordinates = coordinates)),
    descent_three_parents = utils::modifyList(descent, list(group_parents = 3L)),
    descent_one_site = c(one_site, sides(TRUE)),
    descent_one_site_outcross = c(one_site, sides(TRUE), list(outcross = TRUE)),
    descent_one_site_no_sides = c(one_site, sides(FALSE))
  )
  # CONFIGS, a regular expression, runs the configurations it matches.
  cfgs <- cfgs[grepl(Sys.getenv("CONFIGS", "."), names(cfgs))]
  res <- lapply(cfgs, function(cfg) {
    rest <- base[setdiff(names(base), names(cfg))]
    if (isFALSE(cfg$clone_sharing)) rest$max_shared_clones <- rest$kin_neighbours <- NULL
    if (!isTRUE(cfg$clone_families)) rest$descent_share <- NULL
    fit <- do.call(run_mcmc, c(cfg, rest))
    fit$chains
  })
  saveRDS(res, out)
}

if (length(args) == 3 && args[1] == "--run") {
  run_configurations(args[2], args[3])
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
outs <- c(tempfile(fileext = ".rds"), tempfile(fileext = ".rds"))
for (j in 1:2) {
  status <- system2("Rscript", c(script, "--run", args[j], outs[j]))
  if (status != 0) stop("run failed for ", args[j])
}
before <- readRDS(outs[1])
after <- readRDS(outs[2])
for (name in names(before)) {
  cat(sprintf("%-28s %s\n", name,
              if (identical(before[[name]], after[[name]])) "identical" else "DIFFERENT"))
}
