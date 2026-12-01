#!/usr/bin/env Rscript
# Assemble a unified v4 Paper 1 directory for paper1_aggregate.R and also
# aggregate NUTS divergence diagnostics and post-hoc phase_samples() metrics.
#
# Usage, from the package root:
#   Rscript data-raw/transmission_sim/paper1_v4_assemble.R <lib> <production_dir> <new_dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: Rscript data-raw/transmission_sim/paper1_v4_assemble.R <lib> <production_dir> <new_dir>")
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
cat(sprintf("all %d MOIRE arm files refitted; running paper1_aggregate.R\n", length(old_moire)))
status <- system2("Rscript", c("data-raw/transmission_sim/paper1_aggregate.R", new_dir))
if (status != 0L) stop("paper1_aggregate.R exited with status ", status)

# ---- Aggregate NUTS diagnostics across all 300 MOIRE arms ----
arm_files <- file.path(new_dir, "arms", old_moire)
nuts_rows <- lapply(arm_files, function(f) {
  x <- readRDS(f)
  nd <- x$diagnostics$nuts
  data.frame(
    scheme = x$meta$scheme,
    seed = x$meta$seed,
    loci = x$meta$loci,
    arm = x$arm,
    minutes = x$minutes,
    n_flags = x$diagnostics$n_flags,
    max_ecoi_rhat = x$diagnostics$max_ecoi_rhat,
    med_ecoi_ess = x$diagnostics$med_ecoi_ess,
    max_param_rhat = x$diagnostics$max_param_rhat,
    chain_des_cor_min = x$diagnostics$chain_des_cor_min,
    nuts_attempts = if (!is.null(nd)) nd$total_attempts else NA_real_,
    nuts_divergences = if (!is.null(nd)) nd$total_divergences else NA_real_,
    nuts_div_pct = if (!is.null(nd)) nd$div_pct else NA_real_,
    nuts_infeasible = if (!is.null(nd)) nd$total_infeasible else NA_real_,
    nuts_max_depth = if (!is.null(nd)) nd$total_max_depth else NA_real_,
    stringsAsFactors = FALSE
  )
})
nuts_df <- do.call(rbind, nuts_rows)
nuts_summary <- aggregate(
  cbind(minutes, n_flags, max_ecoi_rhat, med_ecoi_ess, max_param_rhat,
        chain_des_cor_min, nuts_div_pct, nuts_infeasible) ~ scheme + loci + arm,
  data = nuts_df, FUN = function(v) mean(v, na.rm = TRUE)
)
saveRDS(list(cells = nuts_df, summary = nuts_summary),
        file.path(new_dir, "paper1_v4_nuts_diagnostics.rds"))
capture.output({
  cat("=== Paper 1 v4 NUTS & Mixing Summary (cell means) ===\n")
  print(nuts_summary, digits = 3, row.names = FALSE)
  cat(sprintf("\nOverall: max div_pct=%.3f%%, total infeasible=%g, mean minutes=%.2f\n",
              max(nuts_df$nuts_div_pct, na.rm = TRUE),
              sum(nuts_df$nuts_infeasible, na.rm = TRUE),
              mean(nuts_df$minutes, na.rm = TRUE)))
}, file = file.path(new_dir, "paper1_v4_nuts_diagnostics.txt"))
cat("wrote paper1_v4_nuts_diagnostics.{rds,txt}\n")

# ---- Aggregate post-hoc phase_samples() results ----
phase_files <- list.files(file.path(new_dir, "phasing"), "^phase_.*\\.rds$", full.names = TRUE)
if (length(phase_files)) {
  ph_rows <- lapply(phase_files, function(f) {
    p <- readRDS(f)
    m <- p$metrics
    data.frame(
      scheme = p$meta$scheme,
      seed = p$meta$seed,
      loci = p$meta$loci,
      arm = p$meta$arm,
      phase_minutes = m$phase_minutes,
      coi_map_acc = m$coi_map_acc,
      coi_mae = m$coi_mae,
      minor_mae_poly = m$minor_mae_poly,
      minor_rmse_poly = m$minor_rmse_poly,
      minor_cor_poly = m$minor_cor_poly,
      major_mae_poly = m$major_mae_poly,
      psis_k_gt_07 = m$psis_k_gt_07,
      median_psis_k = m$median_psis_k,
      stringsAsFactors = FALSE
    )
  })
  ph_df <- do.call(rbind, ph_rows)
  ph_summary <- aggregate(
    cbind(phase_minutes, coi_map_acc, coi_mae, minor_mae_poly,
          minor_rmse_poly, minor_cor_poly, major_mae_poly, psis_k_gt_07) ~ scheme + loci + arm,
    data = ph_df, FUN = function(v) mean(v, na.rm = TRUE)
  )
  saveRDS(list(cells = ph_df, summary = ph_summary),
          file.path(new_dir, "paper1_v4_phasing_summary.rds"))
  capture.output({
    cat(sprintf("=== Paper 1 v4 Post-Hoc Phasing Summary (%d cells) ===\n", nrow(ph_df)))
    print(ph_summary, digits = 3, row.names = FALSE)
  }, file = file.path(new_dir, "paper1_v4_phasing_summary.txt"))
  cat(sprintf("wrote paper1_v4_phasing_summary.{rds,txt} (%d cells)\n", nrow(ph_df)))
}
