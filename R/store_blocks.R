# Block diagnostics over MOIRE Parquet run stores:
# summarize_acceptance(), summarize_swaps(), and store-backed plot_chain_swaps().

as_block_store <- function(x, fn_name) {
  if (inherits(x, "moire_fit")) {
    stop(
      sprintf("%s() reads a run store; write one with export_parquet(fit, dir)", fn_name),
      call. = FALSE
    )
  }
  require_store_packages()
  if (is.character(x)) {
    x <- open_moire_store(x)
  }
  if (!inherits(x, "moire_store")) {
    stop("`x` must be a `moire_store` or a path to one", call. = FALSE)
  }
  x
}

validate_block_flag <- function(val, name) {
  if (!is.logical(val) || length(val) != 1L || is.na(val)) {
    stop(sprintf("`%s` must be a single logical value", name), call. = FALSE)
  }
  val
}

# Per-Window swept iterations across ordered commit markers of one Run.
# Zero-sweep Windows (initialization failure with last_iteration == 0, or
# an early close before any sweep with first_iteration == prev_last &&
# last_iteration == prev_last) contribute 0 rather than 1.
marker_window_sweeps <- function(markers) {
  n <- length(markers)
  if (n == 0L) {
    return(numeric(0))
  }
  sweeps <- numeric(n)
  prev_last <- 0
  for (i in seq_len(n)) {
    first_iter <- as.numeric(markers[[i]]$first_iteration)
    last_iter <- as.numeric(markers[[i]]$last_iteration)
    if (is.na(last_iter) || last_iter == 0 ||
        (!is.na(first_iter) && first_iter == prev_last && last_iter == prev_last)) {
      sweeps[[i]] <- 0
    } else {
      sweeps[[i]] <- last_iter - first_iter + 1
    }
    if (!is.na(last_iter)) {
      prev_last <- last_iter
    }
  }
  sweeps
}

compute_block_rate <- function(accepted, denom) {
  out <- rep(NA_real_, length(accepted))
  ok <- !is.na(denom) & denom > 0
  out[ok] <- accepted[ok] / denom[ok]
  out
}

empty_acceptance_df <- function(by_chain, per_window) {
  cols <- list()
  if (by_chain) cols$chain <- integer(0)
  if (per_window) cols$window <- integer(0)
  cols$phase <- character(0)
  cols$tempered_chain <- integer(0)
  cols$sampler <- character(0)
  cols$type <- character(0)
  cols$target <- character(0)
  cols$accepted <- numeric(0)
  cols$proposed <- numeric(0)
  cols$rate <- numeric(0)
  cols$sweeps <- numeric(0)
  as.data.frame(cols, stringsAsFactors = FALSE)
}

#' Summarize sampler acceptance counts from a MOIRE run store
#'
#' Reads the `acceptance` Block tables and `structure/samplers` lookup over
#' closed Windows to report accepted and proposed counts, acceptance rates, and
#' covered sweeps per sampler and tempered chain.
#'
#' @export
#'
#' @param x A `moire_store` returned by [open_moire_store()], or a path to one.
#' @param phase Which Phase to summarize: `"sampling"` (default), `"burn_in"`,
#'   or `"all"` (keeps burn-in and sampling as separate rows).
#' @param by_chain Logical; if `TRUE` (default), return rows per Run with a
#'   `chain` column. If `FALSE`, pool counts and sweeps across Runs.
#' @param per_window Logical; if `TRUE`, return one row per Window with a
#'   `window` column. If `FALSE` (default), aggregate across Windows in each
#'   Phase.
#'
#' @return A data frame with key columns `chain` (when `by_chain = TRUE`),
#'   `window` (when `per_window = TRUE`), `phase`, `tempered_chain` (`0` is the
#'   cold chain), and `sampler`, followed by `type`, `target`, `accepted`,
#'   `proposed`, `rate`, and `sweeps`. `rate` is `NA` when `proposed` is `NA`
#'   or `0`. Returns a typed 0-row data frame when no Windows exist in `phase`.
#'
#' @examples
#' if (requireNamespace("nanoparquet", quietly = TRUE) &&
#'     requireNamespace("jsonlite", quietly = TRUE)) {
#'   sim <- simulate_data(
#'     coi_rate = 2,
#'     num_samples = 8,
#'     epsilon_pos = 0.01,
#'     epsilon_neg = 0.1,
#'     locus_freq_alphas = list(rep(1, 4), rep(1, 4), rep(1, 4))
#'   )
#'   out_dir <- tempfile("moire_acc_")
#'   store <- run_mcmc(
#'     sim,
#'     burnin = 20,
#'     samples_per_chain = 20,
#'     pt_chains = 1L,
#'     output_dir = out_dir,
#'     window = 10L,
#'     verbose = FALSE,
#'     seed = 1
#'   )
#'   head(summarize_acceptance(store))
#'   unlink(out_dir, recursive = TRUE)
#' }
summarize_acceptance <- function(x,
                                 phase = c("sampling", "burn_in", "all"),
                                 by_chain = TRUE,
                                 per_window = FALSE) {
  store <- as_block_store(x, "summarize_acceptance")
  phase <- match.arg(phase)
  by_chain <- validate_block_flag(by_chain, "by_chain")
  per_window <- validate_block_flag(per_window, "per_window")

  phases <- if (identical(phase, "all")) c("burn_in", "sampling") else phase

  sampler_lookup <- data.frame(
    sampler = character(0),
    type = character(0),
    target = character(0),
    stringsAsFactors = FALSE
  )

  per_run_rows <- list()

  for (c_idx in seq_along(store$run_dirs)) {
    run_dir <- store$run_dirs[[c_idx]]
    samp_tbl <- read_run_table(
      run_dir, "structure/samplers",
      columns = c("sampler", "type", "target")
    )
    if (nrow(samp_tbl) > 0L) {
      new_s <- !(samp_tbl$sampler %in% sampler_lookup$sampler)
      if (any(new_s)) {
        sampler_lookup <- rbind(
          sampler_lookup,
          samp_tbl[new_s, c("sampler", "type", "target"), drop = FALSE]
        )
      }
    }

    markers <- closed_windows(run_dir)
    if (!length(markers)) {
      next
    }
    win_sweeps <- marker_window_sweeps(markers)
    win_ids <- vapply(markers, function(m) as.integer(m$window), integer(1))
    win_phases <- vapply(markers, function(m) as.character(m$phase), character(1))

    acc <- read_run_table(
      run_dir, "acceptance", phase = phases,
      columns = c("window", "phase", "tempered_chain", "sampler", "accepted", "proposed")
    )
    if (!nrow(acc)) {
      next
    }

    acc$window <- as.integer(acc$window)
    acc$phase <- as.character(acc$phase)
    acc$tempered_chain <- as.integer(acc$tempered_chain)
    acc$sampler <- as.character(acc$sampler)
    acc$accepted <- as.numeric(acc$accepted)
    acc$proposed <- as.numeric(acc$proposed)

    if (per_window) {
      w_match <- match(acc$window, win_ids)
      sw_vec <- ifelse(is.na(w_match), 0, win_sweeps[w_match])
      run_df <- data.frame(
        chain = rep(as.integer(c_idx), nrow(acc)),
        window = acc$window,
        phase = acc$phase,
        tempered_chain = acc$tempered_chain,
        sampler = acc$sampler,
        accepted = acc$accepted,
        proposed = acc$proposed,
        sweeps = as.numeric(sw_vec),
        stringsAsFactors = FALSE
      )
    } else {
      # Sum over Windows within each (phase, tempered_chain, sampler) for this Run.
      phase_sweeps <- stats::setNames(
        vapply(phases, function(p) sum(win_sweeps[win_phases == p]), numeric(1)),
        phases
      )
      grp_key <- paste(acc$phase, acc$tempered_chain, acc$sampler, sep = "\r")
      groups <- split(seq_len(nrow(acc)), grp_key)
      n_g <- length(groups)
      g_phase <- character(n_g)
      g_tc <- integer(n_g)
      g_sampler <- character(n_g)
      g_acc <- numeric(n_g)
      g_prop <- numeric(n_g)
      g_sweeps <- numeric(n_g)

      for (g in seq_len(n_g)) {
        idx <- groups[[g]]
        first <- idx[[1L]]
        ph_val <- acc$phase[[first]]
        g_phase[[g]] <- ph_val
        g_tc[[g]] <- acc$tempered_chain[[first]]
        g_sampler[[g]] <- acc$sampler[[first]]
        g_acc[[g]] <- sum(acc$accepted[idx])
        g_prop[[g]] <- sum(acc$proposed[idx])
        g_sweeps[[g]] <- phase_sweeps[[ph_val]]
      }

      run_df <- data.frame(
        chain = rep(as.integer(c_idx), n_g),
        phase = g_phase,
        tempered_chain = g_tc,
        sampler = g_sampler,
        accepted = g_acc,
        proposed = g_prop,
        sweeps = g_sweeps,
        stringsAsFactors = FALSE
      )
    }

    per_run_rows[[length(per_run_rows) + 1L]] <- run_df
  }

  if (!length(per_run_rows)) {
    return(empty_acceptance_df(by_chain, per_window))
  }

  combined <- do.call(rbind, per_run_rows)
  rownames(combined) <- NULL

  if (!by_chain) {
    key_cols <- c(if (per_window) "window", "phase", "tempered_chain", "sampler")
    grp_key <- do.call(paste, c(combined[key_cols], list(sep = "\r")))
    groups <- split(seq_len(nrow(combined)), grp_key)
    n_g <- length(groups)

    out_cols <- list()
    if (per_window) out_cols$window <- integer(n_g)
    out_cols$phase <- character(n_g)
    out_cols$tempered_chain <- integer(n_g)
    out_cols$sampler <- character(n_g)
    out_cols$accepted <- numeric(n_g)
    out_cols$proposed <- numeric(n_g)
    out_cols$sweeps <- numeric(n_g)

    for (g in seq_len(n_g)) {
      idx <- groups[[g]]
      first <- idx[[1L]]
      if (per_window) out_cols$window[[g]] <- combined$window[[first]]
      out_cols$phase[[g]] <- combined$phase[[first]]
      out_cols$tempered_chain[[g]] <- combined$tempered_chain[[first]]
      out_cols$sampler[[g]] <- combined$sampler[[first]]
      out_cols$accepted[[g]] <- sum(combined$accepted[idx])
      out_cols$proposed[[g]] <- sum(combined$proposed[idx])
      out_cols$sweeps[[g]] <- sum(combined$sweeps[idx])
    }
    combined <- as.data.frame(out_cols, stringsAsFactors = FALSE)
  }

  s_match <- match(combined$sampler, sampler_lookup$sampler)
  combined$type <- ifelse(is.na(s_match), NA_character_, as.character(sampler_lookup$type[s_match]))
  combined$target <- ifelse(is.na(s_match), NA_character_, as.character(sampler_lookup$target[s_match]))
  combined$rate <- compute_block_rate(combined$accepted, combined$proposed)

  col_order <- c(
    if (by_chain) "chain",
    if (per_window) "window",
    "phase", "tempered_chain", "sampler",
    "type", "target", "accepted", "proposed", "rate", "sweeps"
  )
  combined <- combined[col_order]

  sampler_rank <- match(combined$sampler, sampler_lookup$sampler)
  sampler_rank[is.na(sampler_rank)] <- nrow(sampler_lookup) + 1L
  ord_args <- list()
  if (by_chain) ord_args[[length(ord_args) + 1L]] <- combined$chain
  if (per_window) ord_args[[length(ord_args) + 1L]] <- combined$window
  ord_args[[length(ord_args) + 1L]] <- match(combined$phase, c("burn_in", "sampling"))
  ord_args[[length(ord_args) + 1L]] <- combined$tempered_chain
  ord_args[[length(ord_args) + 1L]] <- sampler_rank
  ord_args[[length(ord_args) + 1L]] <- combined$sampler
  combined <- combined[do.call(order, ord_args), , drop = FALSE]
  rownames(combined) <- NULL
  combined
}

mean_non_missing <- function(x) {
  vals <- x[!is.na(x)]
  if (length(vals) > 0L) mean(vals) else NA_real_
}

empty_swaps_df <- function(by_chain, per_window) {
  cols <- list()
  if (by_chain) cols$chain <- integer(0)
  if (per_window) cols$window <- integer(0)
  cols$phase <- character(0)
  cols$temperature_pair <- integer(0)
  cols$temperature <- numeric(0)
  cols$next_temperature <- numeric(0)
  cols$accepted <- numeric(0)
  cols$attempted <- numeric(0)
  cols$rate <- numeric(0)
  cols$barrier <- numeric(0)
  as.data.frame(cols, stringsAsFactors = FALSE)
}

# Resolve inverse temperatures per closed Window for one Run. Reads the `chains`
# Trace at each Window's last recorded sweep, falling back when `chains` has 0
# rows (e.g. exported stores or 0-recorded_rows Windows) in order to:
#   1. previous Window's temperatures,
#   2. `store_burn_in_ended_payload(run_dir)$temperatures` (sampling Windows),
#   3. `store$sampler_args$pt_chains` (if available),
#   4. `NULL` (yielding NA_real_).
run_window_temperatures <- function(run_dir, markers, store) {
  n <- length(markers)
  if (n == 0L) {
    return(list())
  }

  ch_df <- read_run_table(
    run_dir, "chains",
    columns = c("window", "iteration", "temperature_slot", "temperature")
  )
  chains_by_win <- list()
  if (nrow(ch_df) > 0L) {
    win_keys <- as.character(as.integer(ch_df$window))
    split_ch <- split(seq_len(nrow(ch_df)), win_keys)
    for (wk in names(split_ch)) {
      sub <- ch_df[split_ch[[wk]], , drop = FALSE]
      max_iter <- max(as.numeric(sub$iteration))
      last_rows <- sub[as.numeric(sub$iteration) == max_iter, , drop = FALSE]
      slots <- as.integer(last_rows$temperature_slot)
      temps <- rep(NA_real_, max(slots) + 1L)
      temps[slots + 1L] <- as.numeric(last_rows$temperature)
      chains_by_win[[wk]] <- temps
    }
  }

  burn_in_temps <- NULL
  burn_in_checked <- FALSE
  get_burn_in_temps <- function() {
    if (!burn_in_checked) {
      burn_in_checked <<- TRUE
      payload <- store_burn_in_ended_payload(run_dir)
      if (!is.null(payload) && !is.null(payload$temperatures) &&
          length(payload$temperatures) > 0L) {
        burn_in_temps <<- as.numeric(unlist(payload$temperatures))
      }
    }
    burn_in_temps
  }

  init_temps <- if (!is.null(store$sampler_args) &&
                    !is.null(store$sampler_args$pt_chains) &&
                    length(store$sampler_args$pt_chains) > 0L) {
    as.numeric(store$sampler_args$pt_chains)
  } else {
    NULL
  }

  out <- vector("list", n)
  prev_temps <- NULL
  for (i in seq_len(n)) {
    m <- markers[[i]]
    wk <- as.character(as.integer(m$window))
    win_temps <- chains_by_win[[wk]]
    if (!is.null(win_temps)) {
      prev_temps <- win_temps
      out[[i]] <- win_temps
    } else if (!is.null(prev_temps)) {
      out[[i]] <- prev_temps
    } else if (identical(as.character(m$phase), "sampling") &&
               !is.null(get_burn_in_temps())) {
      out[[i]] <- get_burn_in_temps()
    } else if (!is.null(init_temps)) {
      out[[i]] <- init_temps
    }
  }
  names(out) <- vapply(
    markers,
    function(m) as.character(as.integer(m$window)),
    character(1)
  )
  out
}

#' Summarize parallel-tempering swap counts from a MOIRE run store
#'
#' Reads the `swaps` Block tables and `chains` Trace over closed Windows to
#' report accepted and attempted swap counts, swap acceptance rates, pair
#' temperatures, and adaptation barriers per temperature pair.
#'
#' @export
#'
#' @param x A `moire_store` returned by [open_moire_store()], or a path to one.
#' @param phase Which Phase to summarize: `"sampling"` (default), `"burn_in"`,
#'   or `"all"` (keeps burn-in and sampling as separate rows).
#' @param by_chain Logical; if `TRUE` (default), return rows per Run with a
#'   `chain` column. If `FALSE`, pool swap counts across Runs and average each
#'   Run's final temperatures and last non-missing barrier.
#' @param per_window Logical; if `TRUE`, return one row per Window with a
#'   `window` column. If `FALSE` (default), aggregate across Windows in each
#'   Phase.
#'
#' @return A data frame with key columns `chain` (when `by_chain = TRUE`),
#'   `window` (when `per_window = TRUE`), `phase`, and `temperature_pair`
#'   (`k` is slots `k` and `k + 1`), followed by `temperature`,
#'   `next_temperature`, `accepted`, `attempted`, `rate`, and `barrier`.
#'   Returns a typed 0-row data frame when `pt_chains = 1` or when no Windows
#'   exist in `phase`.
#'
#' @examples
#' if (requireNamespace("nanoparquet", quietly = TRUE) &&
#'     requireNamespace("jsonlite", quietly = TRUE)) {
#'   sim <- simulate_data(
#'     coi_rate = 2,
#'     num_samples = 8,
#'     epsilon_pos = 0.01,
#'     epsilon_neg = 0.1,
#'     locus_freq_alphas = list(rep(1, 4), rep(1, 4), rep(1, 4))
#'   )
#'   out_dir <- tempfile("moire_swaps_")
#'   store <- run_mcmc(
#'     sim,
#'     burnin = 20,
#'     samples_per_chain = 20,
#'     pt_chains = 3L,
#'     output_dir = out_dir,
#'     window = 10L,
#'     verbose = FALSE,
#'     seed = 1
#'   )
#'   summarize_swaps(store)
#'   unlink(out_dir, recursive = TRUE)
#' }
summarize_swaps <- function(x,
                            phase = c("sampling", "burn_in", "all"),
                            by_chain = TRUE,
                            per_window = FALSE) {
  store <- as_block_store(x, "summarize_swaps")
  phase <- match.arg(phase)
  by_chain <- validate_block_flag(by_chain, "by_chain")
  per_window <- validate_block_flag(per_window, "per_window")

  phases <- if (identical(phase, "all")) c("burn_in", "sampling") else phase
  per_run_rows <- list()

  for (c_idx in seq_along(store$run_dirs)) {
    run_dir <- store$run_dirs[[c_idx]]
    sw <- read_run_table(
      run_dir, "swaps", phase = phases,
      columns = c("window", "phase", "temperature_pair", "accepted", "attempted", "barrier")
    )
    if (!nrow(sw)) {
      next
    }

    markers <- closed_windows(run_dir)
    temps_by_win <- run_window_temperatures(run_dir, markers, store)

    sw$window <- as.integer(sw$window)
    sw$phase <- as.character(sw$phase)
    sw$temperature_pair <- as.integer(sw$temperature_pair)
    sw$accepted <- as.numeric(sw$accepted)
    sw$attempted <- as.numeric(sw$attempted)
    sw$barrier <- as.numeric(sw$barrier)
    sw$barrier[!is.finite(sw$barrier)] <- NA_real_

    n_sw <- nrow(sw)
    t_lo <- rep(NA_real_, n_sw)
    t_hi <- rep(NA_real_, n_sw)
    win_keys <- as.character(sw$window)
    for (i in seq_len(n_sw)) {
      wt <- temps_by_win[[win_keys[[i]]]]
      k <- sw$temperature_pair[[i]]
      if (!is.null(wt) && k >= 0L && (k + 2L) <= length(wt)) {
        t_lo[[i]] <- wt[[k + 1L]]
        t_hi[[i]] <- wt[[k + 2L]]
      }
    }
    sw$temperature <- t_lo
    sw$next_temperature <- t_hi

    if (per_window) {
      run_df <- data.frame(
        chain = rep(as.integer(c_idx), n_sw),
        window = sw$window,
        phase = sw$phase,
        temperature_pair = sw$temperature_pair,
        temperature = sw$temperature,
        next_temperature = sw$next_temperature,
        accepted = sw$accepted,
        attempted = sw$attempted,
        barrier = sw$barrier,
        stringsAsFactors = FALSE
      )
    } else {
      grp_key <- paste(sw$phase, sw$temperature_pair, sep = "\r")
      groups <- split(seq_len(n_sw), grp_key)
      n_g <- length(groups)
      g_phase <- character(n_g)
      g_pair <- integer(n_g)
      g_temp <- numeric(n_g)
      g_next <- numeric(n_g)
      g_acc <- numeric(n_g)
      g_att <- numeric(n_g)
      g_bar <- numeric(n_g)

      for (g in seq_len(n_g)) {
        idx <- groups[[g]]
        idx <- idx[order(sw$window[idx])]
        last_i <- idx[[length(idx)]]
        g_phase[[g]] <- sw$phase[[idx[[1L]]]]
        g_pair[[g]] <- sw$temperature_pair[[idx[[1L]]]]
        g_temp[[g]] <- sw$temperature[[last_i]]
        g_next[[g]] <- sw$next_temperature[[last_i]]
        g_acc[[g]] <- sum(sw$accepted[idx])
        g_att[[g]] <- sum(sw$attempted[idx])
        bars <- sw$barrier[idx]
        bars <- bars[!is.na(bars)]
        g_bar[[g]] <- if (length(bars) > 0L) bars[[length(bars)]] else NA_real_
      }

      run_df <- data.frame(
        chain = rep(as.integer(c_idx), n_g),
        phase = g_phase,
        temperature_pair = g_pair,
        temperature = g_temp,
        next_temperature = g_next,
        accepted = g_acc,
        attempted = g_att,
        barrier = g_bar,
        stringsAsFactors = FALSE
      )
    }

    per_run_rows[[length(per_run_rows) + 1L]] <- run_df
  }

  if (!length(per_run_rows)) {
    return(empty_swaps_df(by_chain, per_window))
  }

  combined <- do.call(rbind, per_run_rows)
  rownames(combined) <- NULL

  if (!by_chain) {
    key_cols <- c(if (per_window) "window", "phase", "temperature_pair")
    grp_key <- do.call(paste, c(combined[key_cols], list(sep = "\r")))
    groups <- split(seq_len(nrow(combined)), grp_key)
    n_g <- length(groups)

    out_cols <- list()
    if (per_window) out_cols$window <- integer(n_g)
    out_cols$phase <- character(n_g)
    out_cols$temperature_pair <- integer(n_g)
    out_cols$temperature <- numeric(n_g)
    out_cols$next_temperature <- numeric(n_g)
    out_cols$accepted <- numeric(n_g)
    out_cols$attempted <- numeric(n_g)
    out_cols$barrier <- numeric(n_g)

    for (g in seq_len(n_g)) {
      idx <- groups[[g]]
      first <- idx[[1L]]
      if (per_window) out_cols$window[[g]] <- combined$window[[first]]
      out_cols$phase[[g]] <- combined$phase[[first]]
      out_cols$temperature_pair[[g]] <- combined$temperature_pair[[first]]
      out_cols$temperature[[g]] <- mean_non_missing(combined$temperature[idx])
      out_cols$next_temperature[[g]] <- mean_non_missing(combined$next_temperature[idx])
      out_cols$accepted[[g]] <- sum(combined$accepted[idx])
      out_cols$attempted[[g]] <- sum(combined$attempted[idx])
      out_cols$barrier[[g]] <- mean_non_missing(combined$barrier[idx])
    }
    combined <- as.data.frame(out_cols, stringsAsFactors = FALSE)
  }

  combined$rate <- compute_block_rate(combined$accepted, combined$attempted)

  col_order <- c(
    if (by_chain) "chain",
    if (per_window) "window",
    "phase", "temperature_pair", "temperature", "next_temperature",
    "accepted", "attempted", "rate", "barrier"
  )
  combined <- combined[col_order]

  ord_args <- list()
  if (by_chain) ord_args[[length(ord_args) + 1L]] <- combined$chain
  if (per_window) ord_args[[length(ord_args) + 1L]] <- combined$window
  ord_args[[length(ord_args) + 1L]] <- match(combined$phase, c("burn_in", "sampling"))
  ord_args[[length(ord_args) + 1L]] <- combined$temperature_pair
  combined <- combined[do.call(order, ord_args), , drop = FALSE]
  rownames(combined) <- NULL
  combined
}

# Resolve one Run's temperature ladder for plot_chain_swaps(store): prefer
# burn_in_ended payload temperatures (matching fit_view()$temp_gradient), then
# the last closed Window's chains Trace, then sampler_args$pt_chains.
run_temp_gradient <- function(store, run_dir) {
  payload <- store_burn_in_ended_payload(run_dir)
  if (!is.null(payload) && !is.null(payload$temperatures) &&
      length(payload$temperatures) > 0L) {
    return(as.numeric(unlist(payload$temperatures)))
  }
  ch_df <- read_run_table(
    run_dir, "chains",
    columns = c("window", "iteration", "temperature_slot", "temperature")
  )
  if (nrow(ch_df) > 0L) {
    max_w <- max(as.integer(ch_df$window))
    sub <- ch_df[as.integer(ch_df$window) == max_w, , drop = FALSE]
    max_it <- max(as.numeric(sub$iteration))
    last_rows <- sub[as.numeric(sub$iteration) == max_it, , drop = FALSE]
    slots <- as.integer(last_rows$temperature_slot)
    temps <- rep(NA_real_, max(slots) + 1L)
    temps[slots + 1L] <- as.numeric(last_rows$temperature)
    return(temps)
  }
  if (!is.null(store$sampler_args) && !is.null(store$sampler_args$pt_chains) &&
      length(store$sampler_args$pt_chains) > 0L) {
    return(as.numeric(store$sampler_args$pt_chains))
  }
  numeric(0)
}

burn_in_window_spans <- function(run_dir) {
  markers <- closed_windows(run_dir)
  if (!length(markers)) {
    return(data.frame(xmin = numeric(0), xmax = numeric(0)))
  }
  bi_wins <- sort(unique(vapply(
    Filter(function(m) identical(as.character(m$phase), "burn_in"), markers),
    function(m) as.integer(m$window),
    integer(1)
  )))
  if (!length(bi_wins)) {
    return(data.frame(xmin = numeric(0), xmax = numeric(0)))
  }
  breaks <- c(0L, which(diff(bi_wins) > 1L), length(bi_wins))
  n_spans <- length(breaks) - 1L
  xmin <- numeric(n_spans)
  xmax <- numeric(n_spans)
  for (i in seq_len(n_spans)) {
    lo <- bi_wins[[breaks[[i]] + 1L]]
    hi <- bi_wins[[breaks[[i + 1L]]]]
    xmin[[i]] <- lo - 0.5
    xmax[[i]] <- hi + 0.5
  }
  data.frame(xmin = xmin, xmax = xmax)
}

plot_store_chain_swaps <- function(store, per_window = FALSE) {
  require_store_packages()

  if (!per_window) {
    swaps_df <- summarize_swaps(
      store, phase = "sampling", by_chain = TRUE, per_window = FALSE
    )
    plots <- lapply(seq_along(store$run_dirs), function(c_idx) {
      run_dir <- store$run_dirs[[c_idx]]
      temps <- run_temp_gradient(store, run_dir)
      sw_c <- swaps_df[swaps_df$chain == c_idx, , drop = FALSE]
      if (length(temps) <= 1L || nrow(sw_c) == 0L) {
        dat <- data.frame(swap_rate = numeric(0), temp = numeric(0))
      } else {
        sw_c <- sw_c[order(sw_c$temperature_pair), , drop = FALSE]
        n_pairs <- length(temps) - 1L
        pair_pos <- sw_c$temperature_pair + 1L
        valid <- pair_pos >= 1L & pair_pos <= n_pairs
        sw_c <- sw_c[valid, , drop = FALSE]
        pair_pos <- pair_pos[valid]
        mid_t <- (temps[pair_pos] + temps[pair_pos + 1L]) / 2
        dat <- data.frame(
          swap_rate = as.numeric(sw_c$rate),
          temp = as.numeric(mid_t)
        )
      }
      g <- ggplot2::ggplot(dat, ggplot2::aes(x = .data$temp, y = .data$swap_rate)) +
        ggplot2::geom_point()
      if (length(temps) > 0L) {
        g <- g + ggplot2::geom_vline(
          data = data.frame(x = temps),
          ggplot2::aes(xintercept = .data$x),
          linetype = "dashed",
          alpha = 0.25
        )
      }
      g + ggplot2::coord_cartesian(ylim = c(0, 1))
    })
    return(plots)
  }

  swaps_df <- summarize_swaps(
    store, phase = "all", by_chain = TRUE, per_window = TRUE
  )
  lapply(seq_along(store$run_dirs), function(c_idx) {
    run_dir <- store$run_dirs[[c_idx]]
    dat <- swaps_df[swaps_df$chain == c_idx, , drop = FALSE]
    rownames(dat) <- NULL
    if (nrow(dat) > 0L) {
      pair_vals <- sort(unique(dat$temperature_pair))
      pair_levels <- paste0(pair_vals, "-", pair_vals + 1L)
      dat$pair <- factor(
        paste0(dat$temperature_pair, "-", dat$temperature_pair + 1L),
        levels = pair_levels
      )
    } else {
      dat$pair <- factor(character(0))
    }

    spans <- burn_in_window_spans(run_dir)
    g <- ggplot2::ggplot(
      dat,
      ggplot2::aes(
        x = .data$window,
        y = .data$rate,
        colour = .data$pair,
        group = .data$pair
      )
    )
    if (nrow(spans) > 0L) {
      g <- g + ggplot2::geom_rect(
        data = spans,
        ggplot2::aes(
          xmin = .data$xmin,
          xmax = .data$xmax,
          ymin = -Inf,
          ymax = Inf
        ),
        inherit.aes = FALSE,
        fill = "grey85",
        alpha = 0.4
      )
    }
    g +
      ggplot2::geom_line() +
      ggplot2::geom_point() +
      ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::labs(
        x = "Window",
        y = "Swap acceptance rate",
        colour = "Temperature pair"
      )
  })
}
