# Runs data-raw/shared_clone_checks/geweke.R twice on the same seeds -- once
# with RELOAD=0 and once reloading state into a freshly built run every
# `reload_every` steps -- and prints both arms' z-scores against the prior side
# by side. Run from the package root:
#
#   Rscript data-raw/checkpoint_checks/geweke_reload.R <lib> [chains] [sweeps] [reload_every] [families] [prior_draws]
#
# Defaults: 6 chains of 20000 sweeps, reloading every 5 steps, families TRUE,
# 20000 prior draws, START=exact (override START, SEED_OFF, CORES, or any
# geweke.R environment variable as usual).

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 1L) {
  stop("usage: Rscript data-raw/checkpoint_checks/geweke_reload.R <lib> [chains] [sweeps] [reload_every] [families] [prior_draws]")
}
lib <- a[1]
chains <- if (length(a) >= 2L) as.integer(a[2]) else 6L
sweeps <- if (length(a) >= 3L) as.integer(a[3]) else 20000L
reload_every <- if (length(a) >= 4L) as.integer(a[4]) else 5L
families <- if (length(a) >= 5L) as.logical(a[5]) else TRUE
prior_draws <- if (length(a) >= 6L) as.integer(a[6]) else 20000L

if (is.na(reload_every) || reload_every < 1L) {
  stop("`reload_every` must be a positive integer")
}

start_mode <- Sys.getenv("START", "exact")
seed_off <- Sys.getenv("SEED_OFF", "100")

noreload_rds <- tempfile("geweke_noreload_", fileext = ".rds")
reload_rds <- tempfile("geweke_reload_", fileext = ".rds")
on.exit(unlink(c(noreload_rds, reload_rds)), add = TRUE)

run_arm <- function(reload_val, out_path) {
  env <- c(
    paste0("RELOAD=", reload_val),
    paste0("START=", start_mode),
    paste0("SEED_OFF=", seed_off)
  )
  args <- c(
    "data-raw/shared_clone_checks/geweke.R",
    lib,
    as.character(chains),
    as.character(sweeps),
    as.character(families),
    as.character(prior_draws),
    out_path
  )
  status <- system2("Rscript", args, env = env)
  if (!identical(status, 0L)) {
    stop(sprintf("geweke.R failed for RELOAD=%d (exit %d)", reload_val, status))
  }
  readRDS(out_path)
}

cat(sprintf("=== Arm 1: no reload (RELOAD=0, START=%s, SEED_OFF=%s) ===\n",
            start_mode, seed_off))
arm_noreload <- run_arm(0L, noreload_rds)

cat(sprintf("\n=== Arm 2: reload every %d steps (RELOAD=%d, START=%s, SEED_OFF=%s) ===\n",
            reload_every, reload_every, start_mode, seed_off))
arm_reload <- run_arm(reload_every, reload_rds)

r0 <- arm_noreload$report
r1 <- arm_reload$report
common <- intersect(rownames(r0), rownames(r1))
r0 <- r0[common, , drop = FALSE]
r1 <- r1[common, , drop = FALSE]

arms_se <- sqrt(r0$geweke_se^2 + r1$geweke_se^2)
z_arms <- (r1$geweke - r0$geweke) / arms_se

comparison <- data.frame(
  prior = r0$prior,
  noreload = r0$geweke,
  reload = r1$geweke,
  z_noreload = r0$z,
  z_reload = r1$z,
  z_arms = z_arms,
  row.names = common
)
active <- is.finite(comparison$z_noreload) | is.finite(comparison$z_reload)
comparison <- comparison[active, , drop = FALSE]

options(width = 160)
cat("\n=== Side-by-side Geweke comparison (active summaries) ===\n")
print(comparison, digits = 4)

max_entry <- function(z, names) {
  ok <- is.finite(z)
  if (!any(ok)) return(list(val = NA_real_, name = "<none>"))
  idx <- which.max(abs(z[ok]))
  list(val = abs(z[ok][idx]), signed = z[ok][idx], name = names[ok][idx])
}
m0 <- max_entry(comparison$z_noreload, rownames(comparison))
m1 <- max_entry(comparison$z_reload, rownames(comparison))
md <- max_entry(comparison$z_arms, rownames(comparison))

cat(sprintf(
  "\nSummary (%d chains x %d sweeps, families=%s, START=%s, RELOAD=%d):\n",
  chains, sweeps, families, start_mode, reload_every
))
cat(sprintf("  no-reload largest |z| vs prior : %.3f (%s, z = %+.3f)\n",
            m0$val, m0$name, m0$signed))
cat(sprintf("  reload    largest |z| vs prior : %.3f (%s, z = %+.3f)\n",
            m1$val, m1$name, m1$signed))
cat(sprintf("  reload vs no-reload largest |z|: %.3f (%s, z = %+.3f)\n",
            md$val, md$name, md$signed))
