# Everything a Paper 1 field and sample were, kept: the field does not
# rebuild on another platform (the lattice step's floating point), so the
# seed alone does not recover it.
#
# For one (scheme, seed), writes <out_dir>/data/data_<scheme>_s<seed>.rds:
#   landscape, facilities, panel   the lattice's tables and the layout
#   field                          hosts, infections, genomes (alleles,
#                                  parents, origin, labels at every depth),
#                                  clone lines and the transmission log
#   sampled, truth                 the sample and its pair table
#   sim                            the observation over all 166 loci: calls,
#                                  read counts, depth, missing loci, strain
#                                  weights
#   locus_perm                     the order loci enter a panel: a cell of L
#                                  loci observes sort(locus_perm[1:L])
# Stops if the rebuilt data differ from the production truth file.
#
# Usage: Rscript paper1_save_data.R <out_dir> <ref_dir> <scheme> <seed> [check_loci]
# Run from the package root.

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1L]; ref_dir <- args[2L]; scheme <- args[3L]; seed <- as.integer(args[4L])
check_loci <- as.integer(if (length(args) >= 5L) args[5L] else 100L)
suppressMessages(library(moire))
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script_file), "paper1_data.R"))
paper1_source_simulator()

dest <- file.path(out_dir, "data", sprintf("data_%s_s%02d.rds", scheme, seed))
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
if (file.exists(dest)) quit(status = 0L)

# With every locus of the panel observed, the cell's observation is the
# whole of it.
d <- paper1_make_data(scheme, seed, nrow(pfsim::mad4hatter_d1))
set.seed(20000L + seed)
locus_perm <- sample.int(length(d$landscape))
ref <- file.path(ref_dir, "truth", sprintf("truth_%s_s%02d_l%03d.rds", scheme, seed, check_loci))
r <- readRDS(ref)
same <- function(a, b) isTRUE(all.equal(a, b, check.attributes = FALSE))
bad <- c(
  if (!same(d$sampled, r$sampled)) "sampled",
  if (!same(d$truth, r$truth)) "truth",
  if (!same(d$sim$sample_cois, r$true_coi)) "true_coi",
  if (!same(sort(locus_perm[seq_len(check_loci)]), r$meta$observed_loci)) "observed_loci"
)
if (length(bad)) stop("rebuilt data differ from ", ref, " in: ", paste(bad, collapse = ", "))
out <- c(d[c("scheme", "seed", "panel", "landscape", "facilities", "field", "sampled", "truth", "sim", "site_col")],
         list(locus_perm = locus_perm, checked_against = ref))
tmp <- sprintf("%s.tmp.%d", dest, Sys.getpid())
saveRDS(out, tmp); file.rename(tmp, dest)
cat(sprintf("%s s%02d: matches %s; %d genomes, %.0f MB\n", scheme, seed, basename(ref),
            nrow(d$field$genomes$alleles), file.size(dest) / 1e6))
