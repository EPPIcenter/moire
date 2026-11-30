# Helper for mid-run and unequal-chain store tests.
#
# Deletes closed sampling Window markers beyond the first `keep` for one Run in
# an Analysis directory and removes `<dir>/relabel/` so subsequent summaries
# observe the truncated state without stale persisted relabelling.
drop_sampling_windows <- function(dir, chain, keep = 0L) {
  keep <- as.integer(keep)
  if (length(keep) != 1L || is.na(keep) || keep < 0L) {
    stop("`keep` must be a single non-negative integer", call. = FALSE)
  }
  run_name <- if (is.character(chain)) {
    chain
  } else {
    analysis_path <- file.path(dir, "analysis.rds")
    if (file.exists(analysis_path)) {
      as.character(readRDS(analysis_path)$chains[[as.integer(chain)]])
    } else {
      sprintf("chain-%02d", as.integer(chain))
    }
  }
  run_dir <- file.path(dir, run_name)
  markers <- moire:::closed_windows(run_dir)
  samp_markers <- Filter(function(m) identical(m$phase, "sampling"), markers)
  if (length(samp_markers) > keep) {
    to_drop <- samp_markers[seq.int(keep + 1L, length(samp_markers))]
    for (m in to_drop) {
      unlink(file.path(run_dir, "_closed", moire:::store_window_stem(m$window)))
    }
  }
  unlink(file.path(dir, "relabel"), recursive = TRUE)
  invisible(dir)
}
