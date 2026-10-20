# Planted errors against the population-group exchange's probes (ADR-0016,
# ticket 16). Each plant edits a copy of the package's
# src/population_family_exchange.cpp, builds it into its own library, and
# runs the exact probe's scenarios (tests/testthat/helper-exchange.R) and the
# round-trip probe on it; "clean" runs the copy unedited. Run from the
# package root:
#
#   Rscript data-raw/exchange_move/planted.R [out_dir] [draws] [plant ...]
#
# out_dir defaults to /tmp/exchange-plants; each plant's build is under
# out_dir/<plant>. A probe is red at p < 1e-4 (the tests' threshold), or
# when states leave the enumerated set, the larger population's table
# moves, or a round trip does not come back.

args <- commandArgs(TRUE)
out_dir <- if (length(args) >= 1) args[1] else "/tmp/exchange-plants"
draws <- if (length(args) >= 2) as.integer(args[2]) else 40000L

plants <- list(
  clean = NULL,
  # A proposal term left out of one direction: the absorb's choice of pair,
  # the release's choice of empty population.
  pairs = c(
    "double log_q_forward = -std::log(static_cast<double>(pairs)) + log_clones +",
    "double log_q_forward = log_clones +"
  ),
  empties = c(
    paste0(
      "double log_q_forward = -std::log(static_cast<double>(families.size())) -\n",
      "                           std::log(static_cast<double>(empties.size())) +"
    ),
    "double log_q_forward = -std::log(static_cast<double>(families.size())) +"
  ),
  # The allocation drawn with the clone concentration and scored without it.
  allocation = c(
    "const double log_gamma = std::log(static_cast<double>(clone_concentration));",
    "const double log_gamma = draw ? std::log(static_cast<double>(clone_concentration)) : 0.0;"
  ),
  # A clone carried once has its founders drawn but not scored, in both
  # directions alike: the round trip cannot see it.
  singleton = c(
    "            log_q += terms[founders[j][l]] - log_sum_exp(terms);",
    "            if (size[j] > 1) { log_q += terms[founders[j][l]] - log_sum_exp(terms); }"
  ),
  # A clone carried once left out of the new group.
  singleton_group = c(
    "        join_family(ids[j], family);",
    "        if (carriers_of[j] > 1) { join_family(ids[j], family); }"
  ),
  # The larger population's table redrawn by the absorb and not scored.
  table_m = c(
    "    Tables p_m_new = p[m_pop];\n    const float drift_k_new",
    paste0(
      "    Tables p_m_new = sample_tables(table_proposal_shape(\n",
      "        effective_allele_counts(samples_by_population_[m_pop]),\n",
      "        drift_to_theta(drift[m_pop])));\n",
      "    const float drift_k_new"
    )
  ),
  # The released population's drift drawn past the cap, scored under it.
  drift_cap = c(
    paste0(
      "    const float drift_k2_new =\n",
      "        force != nullptr ? force->drift : sample_drift_prior();"
    ),
    paste0(
      "    const float drift_k2_new =\n",
      "        force != nullptr ? force->drift\n",
      "                         : sampler.sample_beta_truncated(drift_a, drift_b, 1e-6f, 0.99f);"
    )
  )
)
if (length(args) >= 3) {
  plants <- plants[args[-(1:2)]]
}

runner <- file.path(out_dir, "run_probes.R")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(c(
  "a <- commandArgs(TRUE)",
  "library(moire, lib.loc = a[1])",
  "source(file.path(a[2], 'tests/testthat/helper-probe.R'))",
  "source(file.path(a[2], 'tests/testthat/helper-exchange.R'))",
  "draws <- as.integer(a[3])",
  "for (nm in names(exchange_scenarios())) {",
  "  res <- run_exchange_scenario(exchange_scenarios()[[nm]], draws, probe_args)",
  "  cat(sprintf('%s exact %s p %.3g outside %d table %.3g moved %d absorb %d/%d release %d/%d\\n',",
  "    a[4], nm, exchange_probe_p_value(res), res$outside, res$table_change, res$moved,",
  "    res$absorb_accept, res$absorb_attempt, res$release_accept, res$release_attempt))",
  "}",
  "for (seed in 1:2) {",
  "  res <- exchange_round_trip(seed, probe_args)",
  "  cat(sprintf('%s round_trip seed %d ratio_sum %.3g state %.3g fresh %.3g pairs %d/%d\\n',",
  "    a[4], seed, res$ratio_sum, res$state, res$fresh, res$absorb_first, res$release_first))",
  "}"
), runner)

source_dir <- normalizePath(".")
for (name in names(plants)) {
  dir <- file.path(out_dir, name)
  pkg <- file.path(dir, "pkg")
  lib <- file.path(dir, "lib")
  unlink(dir, recursive = TRUE)
  dir.create(pkg, recursive = TRUE)
  dir.create(lib)
  files <- setdiff(list.files(source_dir, all.files = FALSE), c("docs"))
  file.copy(file.path(source_dir, files), pkg, recursive = TRUE)
  unlink(list.files(file.path(pkg, "src"), pattern = "\\.(o|so|dll)$", full.names = TRUE))
  plant <- plants[[name]]
  if (!is.null(plant)) {
    path <- file.path(pkg, "src", "population_family_exchange.cpp")
    code <- paste(readLines(path), collapse = "\n")
    if (!grepl(plant[1], code, fixed = TRUE)) {
      stop("plant ", name, " does not match the source")
    }
    writeLines(sub(plant[1], plant[2], code, fixed = TRUE), path)
  }
  status <- system2("R", c("CMD", "INSTALL", "--preclean", "--no-test-load",
                           "-l", lib, pkg),
                    stdout = file.path(dir, "install.log"), stderr = file.path(dir, "install.log"))
  if (status != 0) {
    stop("build of plant ", name, " failed; see ", file.path(dir, "install.log"))
  }
  system2("Rscript", c(runner, lib, pkg, draws, name))
}
