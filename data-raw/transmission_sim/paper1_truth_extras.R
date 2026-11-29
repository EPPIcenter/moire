# The truth the Paper 1 arm files leave out, for one field and scheme:
# paper1_truth_extras() of paper1_data.R, written to
# <out_dir>/truth_extras/extras_<scheme>_s<seed>.rds. Stops if the data
# rebuilt here differ from the production truth file in <ref_dir>/truth, as
# they do on another platform than the production runs' (the lattice step's
# floating point).
#
# Usage: Rscript paper1_truth_extras.R <out_dir> <ref_dir> <scheme> <seed> [check_loci]
# Run from the package root.

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1L]; ref_dir <- args[2L]; scheme <- args[3L]; seed <- as.integer(args[4L])
check_loci <- as.integer(if (length(args) >= 5L) args[5L] else 100L)
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script_file), "paper1_data.R"))
paper1_source_simulator()

dest <- file.path(out_dir, "truth_extras", sprintf("extras_%s_s%02d.rds", scheme, seed))
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
if (file.exists(dest)) quit(status = 0L)
t0 <- Sys.time()
d <- paper1_make_data(scheme, seed, check_loci, with_truth = FALSE)
ref <- file.path(ref_dir, "truth", sprintf("truth_%s_s%02d_l%03d.rds", scheme, seed, check_loci))
bad <- paper1_check_data(d, ref)
if (length(bad)) stop("rebuilt data differ from ", ref, " in: ", paste(bad, collapse = ", "))
x <- paper1_truth_extras(d)
saveRDS(x, dest)
cat(sprintf("%s s%02d: matches %s; %d strains; %.1f min\n", scheme, seed, basename(ref),
            nrow(x$strain_table), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
