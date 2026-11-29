# Run all 50 Paper 1 Dcifer cells (dcifer_pooled + dcifer_persite) in one job:
#   - facility: seeds 1..10 x loci 26, 50, 100, 150 (40 cells)
#   - reactive: seeds 1..10 x loci 100 (10 cells)
#
# Usage:
#   Rscript data-raw/transmission_sim/paper1_dcifer_all.R <lib> <out_dir> [cores]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: Rscript data-raw/transmission_sim/paper1_dcifer_all.R <lib> <out_dir> [cores]")
lib <- args[1L]
out_dir <- args[2L]
cores <- if (length(args) >= 3L && nzchar(args[3L])) as.integer(args[3L]) else 8L

grid <- rbind(
  expand.grid(scheme = "facility", seed = 1:10, loci = c(26L, 50L, 100L, 150L), stringsAsFactors = FALSE),
  expand.grid(scheme = "reactive", seed = 1:10, loci = 100L, stringsAsFactors = FALSE)
)

t_all <- Sys.time()
for (idx in seq_len(nrow(grid))) {
  row <- grid[idx, ]
  cat(sprintf("=== [%d/%d] %s seed=%d L=%d ===\n", idx, nrow(grid), row$scheme, row$seed, row$loci))
  flush.console()
  rc <- system2("Rscript", c(
    "data-raw/transmission_sim/paper1_run.R",
    lib, out_dir, row$scheme, as.character(row$seed), as.character(row$loci),
    "dcifer", "4", "2000", "1000", as.character(cores)
  ))
  if (rc != 0L) stop(sprintf("Failed on row %d (%s s%d l%d) with exit %d", idx, row$scheme, row$seed, row$loci, rc))
}
cat(sprintf("All %d Dcifer cells finished in %.2f min.\n", nrow(grid), as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
