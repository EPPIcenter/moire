# site_field (ADR-0017, step 4): with known sites, a Gaussian-process
# prior across the sites on their log allele frequencies in place of the
# F-model. The Geweke check of its moves is data-raw/site_field/geweke.R.

site_field_data <- function() {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 2, num_samples = 30,
    locus_freq_alphas = replicate(4, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.4, clone_concentration = 2
  )
}

site_field_labels <- function(data) {
  setNames(rep(1:5, length.out = length(data$sample_ids)), data$sample_ids)
}

site_field_coords <- cbind(c(0, 10, 20, 0, 10), c(0, 0, 0, 10, 10))

# Each move leaves every cached term equal to its fresh rescore (the field's
# R^{-1} g and quadratic forms, the tables derived from it, the likelihood
# and founder terms that read the tables), alone, with clone sharing and
# free origins, and with the kin-table moves, with and without their shift.
test_that("the site field's moves keep the state consistent", {
  data <- site_field_data()
  # "descent": descent shares with partial members made likely, whose
  # other alleles read every site's table (ADR-0017, step 6); "outcross":
  # outcrosses too (step 8), whose G the table moves refill in the open sum.
  for (clones in c("none", "clones", "kin_tables", "kin_shift", "descent", "outcross")) {
    descent <- clones %in% c("descent", "outcross")
    extra <- if (clones != "none") {
      list(clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
           free_origin = TRUE, max_coi = 6,
           kin_table_moves = clones %in% c("kin_tables", "kin_shift", "descent", "outcross"),
           kin_table_shift = if (clones == "kin_shift") 2 else 0,
           descent_share = descent, descent_share_beta = 1,
           outcross = clones == "outcross", outcross_concentration = 0.3)
    } else {
      list()
    }
    args <- do.call(probe_args, c(list(data,
      population_labels = site_field_labels(data), site_field = TRUE,
      site_coordinates = site_field_coords, burnin = 20), extra))
    res <- moire:::sweep_state_probe(args, sweeps = 30)
    expect_true("p" %in% res$move)
    if (clones %in% c("kin_tables", "kin_shift", "descent", "outcross")) {
      expect_true("kin_tables" %in% res$move)
    }
    if (descent) expect_true("partial_member_rate" %in% res$move)
    if (clones == "outcross") {
      expect_gt(max(res$in_outcross), 0)
      expect_true("outcross_exchange" %in% res$move)
    }
    bad <- res[res$fresh > 1e-3 | res$saved > 0 | res$total > 1e-3, ]
    expect_identical(nrow(bad), 0L, label = paste(bad$move, collapse = ", "))
  }
})

test_that("site_field's options are checked", {
  data <- site_field_data()
  labels <- site_field_labels(data)
  resolve <- function(...) moire:::resolve_mcmc_args(data, seed = 1L, ...)
  r <- resolve(population_labels = labels, site_field = TRUE,
               site_coordinates = site_field_coords)
  expect_true(r$model$site_field)
  expect_equal(r$args$site_field_length_range, c(5, 2 * sqrt(500)))
  # Rows named by the sites' labels are matched to them.
  named <- site_field_coords[5:1, ]
  rownames(named) <- as.character(5:1)
  r2 <- resolve(population_labels = labels, site_field = TRUE, site_coordinates = named)
  expect_equal(r2$args$site_x, site_field_coords[, 1])
  expect_error(resolve(site_field = TRUE, site_coordinates = site_field_coords),
               "`site_field` needs `population_labels` with two or more sites")
  expect_error(resolve(population_labels = labels, site_field = TRUE),
               "`site_field = TRUE` needs `site_coordinates`")
  expect_error(resolve(population_labels = labels, site_field = TRUE,
                       site_coordinates = site_field_coords[1:4, ]),
               "`site_coordinates` must be a finite numeric matrix")
  expect_error(resolve(population_labels = labels, site_field = TRUE,
                       site_coordinates = site_field_coords,
                       site_field_length_range = c(10, 5)),
               "`site_field_length_range` must be two positive numbers")
  tables <- rep(list(lapply(1:4, function(l) rep(0.25, 4))), 5)
  expect_error(resolve(population_labels = labels, site_field = TRUE,
                       site_coordinates = site_field_coords, site_freqs = tables),
               "`site_field` and `site_freqs` both set the sites' tables")
  expect_true(resolve(population_labels = labels,
                      site_coordinates = site_field_coords)$model$site_field)
  expect_warning(resolve(site_field = FALSE, site_coordinates = site_field_coords),
                 "no effect without `site_field = TRUE`")
})

test_that("a site-field fit records the field and its tables", {
  data <- site_field_data()
  fit <- moire::run_mcmc(data, data$is_missing,
    verbose = FALSE, burnin = 30, samples_per_chain = 20, num_chains = 1,
    seed = 2L, population_labels = site_field_labels(data), site_field = TRUE,
    site_coordinates = site_field_coords
  )
  chain <- fit$chains[[1]]
  expect_length(chain$site_field_variance, 20L)
  expect_true(all(chain$site_field_variance > 0 & chain$site_field_variance < 1))
  expect_true(all(chain$site_field_nugget > 0 & chain$site_field_nugget < 1))
  range <- fit$sampler_args$site_field_length_range
  expect_true(all(chain$site_field_length >= range[1] &
                    chain$site_field_length <= range[2]))
  expect_length(chain$ancestral_freqs, 4L)
  for (site in 1:5) {
    for (step in chain$allele_freqs[[site]][[1]]) {
      expect_equal(sum(step), 1, tolerance = 1e-5)
    }
  }
  params <- summarize_fit(fit)$parameters
  expect_true(all(c("site_field_variance", "site_field_length",
                    "site_field_nugget") %in% params$parameter))
  expect_false("drift" %in% params$parameter)
})
