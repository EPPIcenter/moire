# CPU seconds per sweep of one chain on Namibia (namibia_data), for one or
# more builds, interleaved and repeated so that a loaded machine biases no
# build: the process's user time over a fixed run, burn-in included, best
# of `reps`. Wall-clock per-move timings (sweep_moves.R, scaling.R) say
# where time goes; this says how much a change saved. Run from the package
# root:
#
#   Rscript data-raw/profiling/cpu_per_sweep.R <lib> [<lib> ...] \
#     [--n=2585] [--sweeps=150] [--reps=3] [--k=1]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) as.integer(sub(".*=", "", hit)) else default
}
libs <- grep("^--", args, value = TRUE, invert = TRUE)
n <- opt("n", 2585L); sweeps <- opt("sweeps", 150L); reps <- opt("reps", 3L)
k <- opt("k", 1L)

if (length(libs) == 2 && libs[1] == "run") {
  # Child: one fit with the build in libs[2].
  suppressMessages(library(moire, lib.loc = libs[2]))
  long <- as.data.frame(moire::namibia_data)
  ids <- unique(long$sample_id)
  set.seed(1)
  ids <- sample(ids, min(n, length(ids)))
  data <- load_long_form_data(long[long$sample_id %in% ids,
                                   c("sample_id", "locus", "allele")])
  t <- system.time(run_mcmc(data, burnin = sweeps %/% 2,
                            samples_per_chain = sweeps - sweeps %/% 2,
                            num_populations = k, pt_chains = 1,
                            verbose = FALSE, seed = 2026L))
  cat(t[["user.self"]] / sweeps, "\n")
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
best <- setNames(rep(Inf, length(libs)), libs)
for (rep in seq_len(reps)) {
  for (lib in libs) {
    out <- system2("Rscript", c(script, "run", lib, paste0("--n=", n),
                                paste0("--sweeps=", sweeps), paste0("--k=", k)),
                   stdout = TRUE)
    best[lib] <- min(best[lib], as.numeric(out[length(out)]))
  }
}
for (lib in libs) cat(sprintf("%-60s %7.1f ms/sweep\n", lib, 1000 * best[lib]))
