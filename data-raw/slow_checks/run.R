# The tests that `make test-slow` used to run, moved here on 2026-11-09:
# recovery on one simulated data set each, and two exactness checks sized
# to see their errors (the clone moves' posterior as clones enter the
# family process, at 120,000 draws; the population split-merge on against
# off over 16 fits), with the larger variants of three exactness tests in
# tests/testthat/test-clone-slot-conditional*.R, which MOIRE_SLOW_TESTS=true
# turns on. Run them when changing the code they cover, not as a
# gate on every change; a sampler move's gate is its state probe in
# `make test` and its Geweke check under data-raw/. From the package root:
#
#   Rscript data-raw/slow_checks/run.R              # every file
#   Rscript data-raw/slow_checks/run.R clone-sharing # files matching a pattern

pattern <- commandArgs(trailingOnly = TRUE)
pattern <- if (length(pattern)) pattern[1] else "."
Sys.setenv(MOIRE_SLOW_TESTS = "true")
suppressMessages(devtools::load_all(quiet = TRUE))
for (helper in list.files("tests/testthat", "^helper-.*\\.R$", full.names = TRUE)) {
  source(helper)
}
files <- c(list.files("data-raw/slow_checks", "^test-.*\\.R$", full.names = TRUE),
           "tests/testthat/test-clone-slot-conditional.R",
           "tests/testthat/test-clone-slot-conditional-groups.R")
for (f in files[grepl(pattern, basename(files))]) {
  cat("==", basename(f), "\n")
  testthat::test_file(f, reporter = "summary", package = "moire")
}
