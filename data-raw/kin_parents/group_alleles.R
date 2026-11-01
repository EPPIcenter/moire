# How many parents would the related groups of a fit need? For each group
# of two or more clones at a step, the mean number of distinct founder
# alleles per locus (a group of M parents shows at most M), by group size.
# With `sim` (planted_kin.R's data), groups are also split by whether
# every carrier is planted kin of one set. Reads every 10th step of each
# chain's second half. Run from the package root:
#
#   Rscript data-raw/kin_parents/group_alleles.R <lib> <label>=<fit.rds>[,<sim.rds>] ...

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))

size_bin <- function(n) {
  cut(n, c(1, 2, 4, 8, 16, Inf), labels = c("2", "3-4", "5-8", "9-16", "17+"))
}

group_rows <- function(fit, sim) {
  n <- length(fit$args$data$sample_ids)
  out <- list()
  for (r in seq_along(fit$chains)) {
    ch <- fit$chains[[r]]
    steps <- length(ch$clone_family)
    for (t in seq(steps %/% 2 + 1L, steps, by = 10L)) {
      family <- ch$clone_family[[t]]
      founders <- ch$clone_founders[[t]]
      if (!length(family)) next
      carriers <- lapply(seq_along(family), function(c) {
        which(vapply(seq_len(n), function(s) c %in% ch$carried_clones[[s]][[t]], logical(1)))
      })
      for (g in unique(family)) {
        clones <- which(family == g)
        if (length(clones) < 2L) next
        f <- founders[, clones, drop = FALSE]
        hosts <- unique(unlist(carriers[clones]))
        kin <- NA
        if (!is.null(sim)) {
          sets <- sim$kin_set[hosts]
          kin <- if (all(!is.na(sets)) && length(unique(sets)) == 1L) "planted kin" else
            if (all(is.na(sets))) "no kin" else "mixed"
        }
        out[[length(out) + 1L]] <- data.frame(
          chain = r, step = t, clones = length(clones), hosts = length(hosts),
          alleles = mean(apply(f, 1, function(x) length(unique(x)))),
          max_alleles = max(apply(f, 1, function(x) length(unique(x)))),
          kin = kin
        )
      }
    }
  }
  do.call(rbind, out)
}

for (arg in a[-1]) {
  label <- sub("=.*$", "", arg)
  files <- strsplit(sub("^[^=]*=", "", arg), ",")[[1]]
  fit <- readRDS(files[1])
  if (!is.null(fit$fit)) fit <- fit$fit
  sim <- if (length(files) > 1) readRDS(files[2]) else NULL
  rows <- group_rows(fit, sim)
  rows$size <- size_bin(rows$clones)
  cat("\n==", label, "==\n")
  by <- if (is.null(sim)) list(size = rows$size) else list(size = rows$size, kin = rows$kin)
  tab <- stats::aggregate(rows[, c("alleles", "max_alleles", "hosts")], by, mean)
  tab$groups_per_step <- stats::aggregate(rows$alleles, by, length)$x /
    length(unique(paste(rows$chain, rows$step)))
  print(tab, digits = 2, row.names = FALSE)
}
