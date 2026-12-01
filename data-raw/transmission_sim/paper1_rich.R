# One Paper 1 cell refitted with the posterior kept.
#
# The production runner (paper1_run.R) writes a pair table, COI and
# effective COI for each arm and drops the chains. This script rebuilds the
# same data (paper1_data.R), runs the same fit with the same seed, and keeps
# what the arm file leaves out:
#
#   <out_dir>/fits/fit_<prefix>_<arm>.rds    the moire_fit
#   <out_dir>/stores/store_<prefix>_<arm>/   the same fit as a Parquet run
#                                            store (export_parquet()), the
#                                            archive other tools read
#   <out_dir>/rich/rich_<prefix>_<arm>.rds   summaries of it and the truth
#   <out_dir>/arms/<prefix>_<arm>.rds        the production arm file
#                                            (paper1_run.R's
#                                            extract_moire_arm()), for
#                                            paper1_aggregate.R
#
# Set PAPER1_NO_STORE=1 to skip the store (it needs nanoparquet and jsonlite
# in <lib>). A failed export is logged and does not stop the summaries.
#
# The rich file holds the whole of summarize_shared_clones() (clones,
# carriers, founders, groups), relatedness, error rates, evenness, each
# site's allele frequencies, the parameter draws, kin rates between sites
# and by distance, each sample's origins and parent likeness, the truth
# extras of paper1_truth_extras(), and `repro`: how far this fit's pair
# table and COI are from the production arm file's.
#
# It stops before fitting if the rebuilt data differ from the production
# truth file. The field does not rebuild on another platform (the lattice
# step's floating point), so run it where the production runs ran.
#
# Usage:
#   Rscript paper1_rich.R <lib> <out_dir> <ref_dir> <scheme> <seed> <loci> <arm> [chains] [burnin] [samples] [cores]
#
# <ref_dir> is the production run's directory (truth/ and arms/). Set
# PAPER1_RICH_UNCHECKED=1 to fit data that match no truth file (a local
# test). Run from the package root.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7L) {
  stop("Usage: Rscript paper1_rich.R <lib> <out_dir> <ref_dir> <scheme> <seed> <loci> <arm> [chains] [burnin] [samples] [cores]")
}
arg <- function(k, d) if (length(args) >= k && nzchar(args[k])) args[k] else d
lib <- args[1L]; out_dir <- args[2L]; ref_dir <- args[3L]
scheme <- args[4L]; seed <- as.integer(args[5L]); num_loci <- as.integer(args[6L]); arm <- args[7L]
chains <- as.integer(arg(8L, "4")); burnin <- as.integer(arg(9L, "2000"))
samples <- as.integer(arg(10L, "1000")); cores <- as.integer(arg(11L, as.character(chains)))
unchecked <- nzchar(Sys.getenv("PAPER1_RICH_UNCHECKED"))
moire_arms <- c("paper_cnt", "paper_bin", "fmodel_cnt", "fmodel_bin", "none_cnt", "none")
if (!arm %in% moire_arms) stop("arm must be one of: ", paste(moire_arms, collapse = ", "))

options(width = 160L)
if (nzchar(lib) && lib != "-") suppressMessages(library(moire, lib.loc = lib)) else suppressMessages(library(moire))
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script_file), "paper1_data.R"))
paper1_source_simulator()

prefix <- sprintf("paper1_%s_s%02d_l%03d", scheme, seed, num_loci)
fit_out <- file.path(out_dir, "fits", sprintf("fit_%s_%s.rds", prefix, arm))
rich_out <- file.path(out_dir, "rich", sprintf("rich_%s_%s.rds", prefix, arm))
dir.create(dirname(fit_out), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(rich_out), recursive = TRUE, showWarnings = FALSE)
if (file.exists(rich_out)) {
  cat("Already exists, skipping:", rich_out, "\n")
  quit(status = 0L)
}
stamp <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...)))
  flush.console()
}

# ---- Data, checked against the production truth file ----
d <- paper1_make_data(scheme, seed, num_loci)
sim <- d$sim; truth <- d$truth; sampled <- d$sampled
truth_ref <- file.path(ref_dir, "truth", sprintf("truth_%s_s%02d_l%03d.rds", scheme, seed, num_loci))
bad <- if (file.exists(truth_ref)) paper1_check_data(d, truth_ref) else "no truth file"
if (length(bad)) {
  msg <- sprintf("rebuilt data differ from %s in: %s", truth_ref, paste(bad, collapse = ", "))
  if (!unchecked) stop(msg)
  stamp("UNCHECKED: %s", msg)
} else {
  stamp("data match %s", basename(truth_ref))
}
st <- paper1_sites(d)
sites <- st$sites; site_coordinates <- st$site_coordinates

# ---- The fit, as paper1_run.R calls it ----
counts <- grepl("_cnt$", arm)
call <- list(
  sim, sim$is_missing,
  count_observation = counts,
  r_alpha = 1, r_beta = 3,
  clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
  num_chains = chains, num_cores = cores,
  burnin = burnin, samples_per_chain = samples,
  verbose = TRUE, seed = 1000L + seed
)
if (counts) call$detection_reads <- 10
if (!arm %in% c("none", "none_cnt")) {
  call <- c(call, list(
    founder_mismatch_beta = 1e5, free_origin = TRUE, population_labels = sites,
    kin_table_moves = TRUE, clone_formation_fraction = 0, descent_share = TRUE
  ))
  if (arm %in% c("paper_bin", "paper_cnt")) {
    call <- c(call, list(site_field = TRUE, site_coordinates = site_coordinates, kin_table_shift = 0))
  } else {
    call$site_field <- FALSE
  }
}
stamp("fitting %s %s (n=%d, L=%d, %d chains x %d+%d)", prefix, arm, nrow(sampled), num_loci, chains, burnin, samples)
t0 <- Sys.time()
fit <- do.call(moire::run_mcmc, call)
minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
stamp("fit done in %.1f min", minutes)
tmp <- sprintf("%s.tmp.%d", fit_out, Sys.getpid())
saveRDS(fit, tmp); file.rename(tmp, fit_out)
stamp("fit saved")

# ---- The Parquet run store, written whole and then moved into place ----
store_out <- file.path(out_dir, "stores", sprintf("store_%s_%s", prefix, arm))
if (!nzchar(Sys.getenv("PAPER1_NO_STORE")) && !dir.exists(store_out)) {
  dir.create(dirname(store_out), recursive = TRUE, showWarnings = FALSE)
  store_tmp <- sprintf("%s.tmp.%d", store_out, Sys.getpid())
  ok <- tryCatch({
    moire::export_parquet(fit, store_tmp)
    file.rename(store_tmp, store_out)
  }, error = function(e) {
    stamp("store export failed: %s", conditionMessage(e))
    unlink(store_tmp, recursive = TRUE)
    FALSE
  })
  if (isTRUE(ok)) stamp("store written to %s", store_out)
}

# ---- Summaries ----
soft <- function(expr, what) {
  tryCatch(expr, error = function(e) {
    stamp("summary '%s' failed: %s", what, conditionMessage(e))
    structure(list(error = conditionMessage(e)), class = "paper1_rich_error")
  })
}

# ---- The arm file, as the production runner writes it ----
# extract_moire_arm() is taken from paper1_run.R itself; it reads scheme,
# seed, num_loci, chains, burnin and samples, which this script defines.
arm_out <- file.path(out_dir, "arms", sprintf("%s_%s.rds", prefix, arm))
if (!file.exists(arm_out)) {
  run_exprs <- parse(file.path(dirname(script_file), "paper1_run.R"), keep.source = FALSE)
  is_extract <- vapply(run_exprs, function(e) {
    is.call(e) && identical(e[[1L]], as.name("<-")) &&
      identical(e[[2L]], as.name("extract_moire_arm"))
  }, logical(1))
  stopifnot(sum(is_extract) == 1L)
  eval(run_exprs[[which(is_extract)]])
  arm_res <- soft(extract_moire_arm(arm, fit, sim, truth, minutes), "arm file")
  if (!inherits(arm_res, "paper1_rich_error")) {
    dir.create(dirname(arm_out), recursive = TRUE, showWarnings = FALSE)
    tmp <- sprintf("%s.tmp.%d", arm_out, Sys.getpid())
    saveRDS(arm_res, tmp); file.rename(tmp, arm_out)
    stamp("arm file written to %s", arm_out)
  }
}
model <- getFromNamespace("fit_model", "moire")(fit)
shared <- moire::summarize_shared_clones(fit)
stamp("shared clones summarized")

# How far this fit is from the production arm file.
arm_ref <- file.path(ref_dir, "arms", sprintf("%s_%s.rds", prefix, arm))
key <- function(x, y) paste(pmin(x, y), pmax(x, y))
pair_match <- match(
  key(truth$i, truth$j),
  key(match(shared$pairs$sample_1, sim$sample_ids), match(shared$pairs$sample_2, sim$sample_ids))
)
coi <- moire::summarize_coi(fit)
repro <- if (file.exists(arm_ref)) {
  ref <- readRDS(arm_ref)
  list(
    arm_file = arm_ref,
    max_abs_related = max(abs(ref$pairs$post_related - shared$pairs$post_related[pair_match])),
    max_abs_descent = max(abs(ref$pairs$post_descent - shared$pairs$post_shared_descent[pair_match])),
    cor_descent = stats::cor(ref$pairs$post_descent, shared$pairs$post_shared_descent[pair_match]),
    max_abs_coi_mean = max(abs(ref$coi$post_coi_mean - coi$post_coi_mean)),
    ref_minutes = ref$minutes
  )
} else {
  list(arm_file = NA_character_)
}
if (!is.na(repro$arm_file)) {
  stamp("against the production arm: max |post_related diff| %.3g, max |post_descent diff| %.3g, max |COI mean diff| %.3g",
        repro$max_abs_related, repro$max_abs_descent, repro$max_abs_coi_mean)
}

# Each sample's carried clones read with their group's origin, parent
# likeness and descent share. A clone is `linked` at a step when another
# sample carries it or its related group holds another clone. Clone and
# group ids differ between steps, so everything is tallied by sample.
sample_group_draws <- function(fit, k_sites) {
  n <- length(fit$args$data$sample_ids)
  zero <- function() matrix(0, n, max(k_sites, 1L))
  acc <- list(
    steps = 0L, slots = numeric(n), linked_slots = numeric(n), any_linked = numeric(n),
    shared_slots = numeric(n), origin_all = zero(), origin_linked = zero(),
    outsider_all = zero(),
    likeness_sum = numeric(n), likeness_n = numeric(n),
    partial_linked = numeric(n), descent_share_sum = numeric(n)
  )
  for (ch in fit$chains) {
    steps <- length(ch$clone_family)
    has_origin <- !is.null(ch$clone_origin) && length(ch$clone_origin) == steps
    has_outsider <- !is.null(ch$clone_outsider_origin) && length(ch$clone_outsider_origin) == steps
    has_likeness <- !is.null(ch$clone_parent_likeness) && length(ch$clone_parent_likeness) == steps
    has_share <- !is.null(ch$clone_partial) && length(ch$clone_partial) == steps
    for (s in seq_len(steps)) {
      fam <- ch$clone_family[[s]]
      if (!length(fam)) { acc$steps <- acc$steps + 1L; next }
      carried <- lapply(ch$carried_clones, function(x) x[[s]])
      who <- rep(seq_len(n), lengths(carried))
      clone <- unlist(carried)
      acc$steps <- acc$steps + 1L
      if (!length(clone)) next
      carriers <- tabulate(clone, length(fam))
      fam_size <- tabulate(fam, max(fam))
      shared_clone <- carriers[clone] >= 2L
      linked <- shared_clone | fam_size[fam[clone]] >= 2L
      add <- function(x, w = rep(1, length(who))) {
        out <- numeric(n); t <- tapply(w, who, sum); out[as.integer(names(t))] <- t; x + out
      }
      acc$slots <- add(acc$slots)
      acc$linked_slots <- add(acc$linked_slots, as.numeric(linked))
      acc$shared_slots <- add(acc$shared_slots, as.numeric(shared_clone))
      acc$any_linked[unique(who[linked])] <- acc$any_linked[unique(who[linked])] + 1
      if (has_origin) {
        o <- ch$clone_origin[[s]][clone]
        idx <- cbind(who, o)
        tab <- table(factor(who, seq_len(n)), factor(o, seq_len(k_sites)))
        acc$origin_all <- acc$origin_all + unclass(tab)
        if (any(linked)) {
          tab <- table(factor(who[linked], seq_len(n)), factor(o[linked], seq_len(k_sites)))
          acc$origin_linked <- acc$origin_linked + unclass(tab)
        }
      }
      if (has_outsider) {
        o <- ch$clone_outsider_origin[[s]][clone]
        tab <- table(factor(who, seq_len(n)), factor(o, seq_len(k_sites)))
        acc$outsider_all <- acc$outsider_all + unclass(tab)
      }
      in_group <- fam_size[fam[clone]] >= 2L
      if (has_likeness && any(in_group)) {
        h <- ch$clone_parent_likeness[[s]][clone]
        acc$likeness_sum <- add(acc$likeness_sum, ifelse(in_group & !is.na(h), h, 0))
        acc$likeness_n <- add(acc$likeness_n, as.numeric(in_group & !is.na(h)))
      }
      if (has_share && any(linked)) {
        acc$partial_linked <- add(acc$partial_linked, as.numeric(linked & ch$clone_partial[[s]][clone] == 1L))
        acc$descent_share_sum <- add(acc$descent_share_sum, ifelse(linked, ch$clone_descent_share[[s]][clone], 0))
      }
    }
  }
  with(acc, data.frame(
    sample_id = fit$args$data$sample_ids,
    post_clone_slots = slots / steps,
    post_linked_slots = linked_slots / steps,
    post_shared_slots = shared_slots / steps,
    post_any_linked = any_linked / steps,
    post_parent_likeness = ifelse(likeness_n > 0, likeness_sum / likeness_n, NA_real_),
    post_partial_linked = ifelse(linked_slots > 0, partial_linked / linked_slots, NA_real_),
    post_descent_share_linked = ifelse(linked_slots > 0, descent_share_sum / linked_slots, NA_real_),
    stringsAsFactors = FALSE
  )) -> per_sample
  norm <- function(m) m / pmax(rowSums(m), 1e-300)
  list(per_sample = per_sample,
       origin_all = norm(acc$origin_all), origin_linked = norm(acc$origin_linked),
       outsider_all = norm(acc$outsider_all),
       origin_linked_weight = rowSums(acc$origin_linked) / acc$steps)
}

evenness <- if (model$observation == "counts") {
  soft(data.frame(
    sample_id = sim$sample_ids,
    post_evenness_mean = vapply(seq_along(sim$sample_ids), function(i) {
      mean(unlist(lapply(fit$chains, function(ch) ch$within_host_evenness[[i]])))
    }, numeric(1)),
    stringsAsFactors = FALSE
  ), "evenness")
} else NULL

k_sites <- model$num_populations
sample_xy <- cbind(sampled$reported_x, sampled$reported_y)
rownames(sample_xy) <- sim$sample_ids
series <- soft(lapply(getFromNamespace("fit_series", "moire")(fit), function(ps) {
  list(parameter = ps$parameter, population = ps$population, chains = ps$chains)
}), "series")

res <- list(
  meta = list(
    scheme = scheme, seed = seed, loci = num_loci, arm = arm,
    chains = chains, burnin = burnin, samples = samples,
    minutes = minutes, moire_lib = lib, checked = !length(bad), fit_file = fit_out,
    model = model, max_shared_clones = fit$sampler_args$max_shared_clones
  ),
  repro = repro,
  sampled = sampled, sample_ids = sim$sample_ids, true_coi = sim$sample_cois,
  observed_loci = d$observed_loci, loci = sim$loci,
  truth = truth,
  extras = paper1_truth_extras(d),
  pair_match = pair_match,
  shared = shared,
  coi = coi,
  effective_coi = moire::summarize_effective_coi(fit),
  relatedness = soft(moire::summarize_relatedness(fit), "relatedness"),
  eps_pos = soft(moire::summarize_epsilon_pos(fit), "eps_pos"),
  eps_neg = soft(moire::summarize_epsilon_neg(fit), "eps_neg"),
  evenness = evenness,
  allele_freqs = soft(moire::summarize_allele_freqs(fit), "allele_freqs"),
  he = soft(moire::summarize_he(fit), "he"),
  series = series,
  groups_by_sample = soft(sample_group_draws(fit, k_sites), "groups_by_sample"),
  kin_rate_sites = soft(moire::summarize_kin_rates(fit, sites = sites, site_pairs = TRUE), "kin_rate_sites"),
  kin_rate_distance = soft(moire::summarize_kin_rates(
    fit, coordinates = sample_xy, distance_breaks = c(0, 2, 5, 10, 20, 40, Inf)
  ), "kin_rate_distance"),
  # What the data alone give a plug-in method: each site's and the pooled
  # sample's share of samples calling each allele, for the frequency figure.
  called = lapply(seq_along(sim$data), function(l) {
    m <- do.call(rbind, sim$data[[l]])
    m[sim$is_missing[l, ], ] <- NA
    m
  })
)
tmp <- sprintf("%s.tmp.%d", rich_out, Sys.getpid())
saveRDS(res, tmp); file.rename(tmp, rich_out)
stamp("DONE %s %s: rich summaries in %s", prefix, arm, rich_out)
