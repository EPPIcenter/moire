# Recompute kin_group.R's per-chain summary from its saved outputs (with
# kin_group_state.R as it is now).
#
#   Rscript data-raw/targeted_tempering/kin_group_resummarise.R <out.rds> ...
script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "kin_group_state.R"))
for (path in commandArgs(trailingOnly = TRUE)) {
  r <- readRDS(path)
  s <- kin_group_summary(r$fit, r$kin)
  cat(sprintf("\n%s: %d kin samples, %.1f minutes\n", path, length(r$kin), r$minutes))
  print(round(s$by_chain, 2))
  cat("Switches:", s$switches, "\n")
}
