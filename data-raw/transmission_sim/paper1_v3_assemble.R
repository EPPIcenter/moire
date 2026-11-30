#!/usr/bin/env Rscript
# Assemble a Paper 1 refit directory for paper1_aggregate.R and run it.
#
# paper1_rich.R writes each refitted MOIRE cell's arm file into
# <new_dir>/arms. The truth files and the Dcifer arms do not depend on the
# MOIRE build, so they are copied from the production directory (never
# over a file already there). Stops before aggregating if any MOIRE arm
# file of the production run has no refit.
#
# Usage, from the package root (where paper1_aggregate.R expects to run):
#   Rscript data-raw/transmission_sim/paper1_v3_assemble.R <lib> <production_dir> <new_dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: Rscript paper1_v3_assemble.R <lib> <production_dir> <new_dir>")
}
lib <- args[1L]
old_dir <- args[2L]
new_dir <- args[3L]
if (nzchar(lib) && lib != "-") .libPaths(c(lib, .libPaths()))

copy_new <- function(files, to) {
  dir.create(to, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(to, basename(files))
  todo <- !file.exists(dest)
  ok <- file.copy(files[todo], dest[todo], copy.date = TRUE)
  if (!all(ok)) stop("could not copy: ", paste(files[todo][!ok], collapse = ", "))
  sum(todo)
}

truth <- list.files(file.path(old_dir, "truth"), "^truth_.*\\.rds$", full.names = TRUE)
dcifer <- list.files(file.path(old_dir, "arms"), "_dcifer\\.rds$", full.names = TRUE)
cat(sprintf("copied %d truth files and %d Dcifer arms\n",
            copy_new(truth, file.path(new_dir, "truth")),
            copy_new(dcifer, file.path(new_dir, "arms"))))

old_moire <- setdiff(list.files(file.path(old_dir, "arms"), "\\.rds$"), basename(dcifer))
missing <- setdiff(old_moire, list.files(file.path(new_dir, "arms"), "\\.rds$"))
if (length(missing)) {
  stop(length(missing), " MOIRE arm files have no refit, e.g. ",
       paste(head(missing, 5L), collapse = ", "))
}
cat(sprintf("all %d MOIRE arm files refitted; aggregating\n", length(old_moire)))
status <- system2("Rscript", c("data-raw/transmission_sim/paper1_aggregate.R", new_dir))
if (status != 0L) stop("paper1_aggregate.R exited with status ", status)
