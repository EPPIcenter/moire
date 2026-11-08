# Posterior change from computing the spanning probability in double by
# positive-term series (src/spanning_series.h) in place of float
# inclusion-exclusion: Namibia (namibia_data), a subset of samples, K = 1,
# several seeds on each of two builds, one R process per fit. Compares each
# sample's posterior mean effective COI and COI between builds against the
# seed-to-seed spread within a build, split by the sample's largest number
# of alleles at a locus (where inclusion-exclusion lost precision, five or
# more). Run from the package root:
#
#   Rscript data-raw/spanning_precision/compare.R <lib_before> <lib_after> \
#     [samples] [burnin] [draws] [seeds] [out.rds]

args <- commandArgs(trailingOnly = TRUE)

fit_one <- function(lib, n, burnin, draws, seed, out) {
  suppressMessages(library(moire, lib.loc = lib))
  long <- as.data.frame(moire::namibia_data)
  ids <- unique(long$sample_id)
  set.seed(1)
  ids <- sample(ids, n)
  data <- load_long_form_data(long[long$sample_id %in% ids,
                                   c("sample_id", "locus", "allele")])
  fit <- run_mcmc(data, burnin = burnin, samples_per_chain = draws,
                  pt_chains = 1, verbose = FALSE, seed = seed)
  ecoi <- summarize_effective_coi(fit)
  coi <- summarize_coi(fit)
  saveRDS(list(
    ecoi = setNames(ecoi$post_effective_coi_mean, ecoi$sample_id),
    coi = setNames(coi$post_coi_mean, coi$sample_id),
    naive = setNames(coi$naive_coi, coi$sample_id),
    mean_coi = mean(unlist(fit$chains[[1]]$mean_coi)),
    llik = mean(fit$chains[[1]]$llik_sample)
  ), out)
}

if (length(args) >= 1 && args[1] == "--fit") {
  fit_one(args[2], as.integer(args[3]), as.integer(args[4]),
          as.integer(args[5]), as.integer(args[6]), args[7])
  quit(save = "no")
}

libs <- c(before = args[1], after = args[2])
n <- if (length(args) >= 3) as.integer(args[3]) else 600L
burnin <- if (length(args) >= 4) as.integer(args[4]) else 2000L
draws <- if (length(args) >= 5) as.integer(args[5]) else 2000L
seeds <- seq_len(if (length(args) >= 6) as.integer(args[6]) else 3L)
out <- if (length(args) >= 7) args[7] else NULL

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
jobs <- expand.grid(build = names(libs), seed = seeds, stringsAsFactors = FALSE)
jobs$file <- vapply(seq_len(nrow(jobs)), function(i) tempfile(fileext = ".rds"), "")
procs <- lapply(seq_len(nrow(jobs)), function(i) {
  system2("Rscript", c(script, "--fit", libs[[jobs$build[i]]], n, burnin, draws,
                       jobs$seed[i], jobs$file[i]), wait = FALSE)
})
while (!all(file.exists(jobs$file))) Sys.sleep(5)
Sys.sleep(2)
res <- lapply(jobs$file, readRDS)

# Largest number of alleles any locus of a sample reports.
long <- as.data.frame(moire::namibia_data)
per_locus <- table(long$sample_id, long$locus)
max_alleles <- apply(per_locus, 1, max)

summarise <- function(field) {
  m <- sapply(res, `[[`, field)
  before <- m[, jobs$build == "before"]
  after <- m[, jobs$build == "after"]
  ids <- rownames(m)
  group <- cut(max_alleles[ids], c(0, 2, 4, Inf), labels = c("1-2", "3-4", "5+"))
  shift <- rowMeans(after) - rowMeans(before)
  # Seed spread of a build's mean over its seeds.
  se <- sqrt((apply(before, 1, var) + apply(after, 1, var)) / length(seeds))
  data.frame(
    quantity = field, max_alleles = levels(group),
    samples = as.vector(table(group)),
    mean_shift = tapply(shift, group, mean),
    mean_abs_shift = tapply(abs(shift), group, mean),
    max_abs_shift = tapply(abs(shift), group, max),
    mean_seed_se = tapply(se, group, mean),
    mean_z = tapply(shift / pmax(se, 1e-9), group, mean),
    row.names = NULL
  )
}
table_out <- rbind(summarise("ecoi"), summarise("coi"))
print(table_out, digits = 3)
cat("\nmean COI (lambda):", tapply(sapply(res, `[[`, "mean_coi"), jobs$build, mean), "\n")
cat("mean log-likelihood:", tapply(sapply(res, `[[`, "llik"), jobs$build, mean), "\n")
if (!is.null(out)) saveRDS(list(jobs = jobs, res = res, table = table_out), out)
