#' Load long form data
#'
#' @details Long form data is a data frame with
#'  3 columns: `sample_id`, `locus`, `allele`. Returned data contains
#'  vectors `sample_ids` and `loci` that are ordered as the results
#'  will be ordered from running the MCMC algorithm.
#'
#'  Sequencing data that carries per-allele read counts can supply a fourth
#'  column, named through `reads_col` or called `reads` (matched ignoring
#'  case). The counts are returned as `read_counts`, shaped exactly like
#'  `data`, alongside a `depth` matrix of per sample and locus totals. The
#'  presence/absence `data` is built either way, and [run_mcmc()] uses the
#'  read-count observation model by default when `read_counts` is present.
#'
#'  Depth is what makes an observation informative, so with counts present
#'  `min_depth` marks a sample and locus missing when its total falls below
#'  the threshold, rather than letting a two-read call stand beside a
#'  two-thousand-read one. Reads at an allele already excluded from the
#'  locus's allele set do not contribute to depth. A row with zero reads is
#'  dropped (with a message): an allele without reads is not called, so
#'  that `read_counts > 0` is exactly `data`.
#'
#'  Read-count data have usually been through an upstream filter that
#'  dropped alleles below some read count or within-locus fraction, and a
#'  model that reads the counts has to condition on that floor or it will
#'  take the absence of minor alleles as evidence of low COI. What the
#'  filter left is reported as `detection_floor` for that purpose; it is a
#'  description of the input, not a threshold this function applies.
#'
#' @export
#'
#' @param df data frame with 3 columns: `sample_id`, `locus`, `allele`, and
#' optionally a column of read counts (see `reads_col`).
#' Each row is a single observation of an allele at a particular
#' locus for a given sample.
#' @param warn_uninformative boolean whether or not to print message when
#'  removing uninformative loci
#' @param reads_col name of the column holding per-allele read counts, or
#'  `NULL` to use a column named `reads` (ignoring case) if one is present.
#'  Use `NA` to ignore read counts entirely.
#' @param min_depth minimum total reads for a sample and locus to count as
#'  observed. Below it the observation is marked missing and its alleles
#'  cleared. Ignored without read counts.
#' @param density_col optional column name holding per-sample positive parasite
#'  density (e.g. qPCR parasites/uL; `NA` allowed for unmeasured samples). Must
#'  be constant within each `sample_id`. Returned as `parasite_density`, named
#'  by `sample_ids`.
#' @param batch_col optional column name holding per-sample sequencing run or
#'  batch labels (character, factor, or integer; no `NA` values). Must be
#'  constant within each `sample_id`. Returned as `batch`, named by `sample_ids`.
#'
#' @return List structured for [run_mcmc()] with elements `sample_ids`,
#'  `data` (list of per-locus lists of binary allele vectors), `loci`,
#'  `is_missing` (loci by samples logical matrix), and `uninformative_loci`
#'  (loci removed for having a single allele). With read counts it also
#'  carries `read_counts` (shaped like `data`), `depth` (loci by samples),
#'  and `detection_floor`. When `density_col` or `batch_col` is supplied, also
#'  carries `parasite_density` and/or `batch`.
#'
#' @importFrom rlang .data
#'
#' @examples
#' df <- data.frame(
#'   sample_id = c("S1", "S1", "S1", "S2", "S2"),
#'   locus = c("L1", "L1", "L2", "L1", "L2"),
#'   allele = c("A", "B", "A", "A", "B")
#' )
#' dat <- load_long_form_data(df)
#' dat$loci
#' dat$data[[match("L1", dat$loci)]]
#'
#' # With read counts
#' df$reads <- c(900, 100, 1000, 50, 800)
#' dat <- load_long_form_data(df, min_depth = 100)
#' dat$read_counts[[match("L1", dat$loci)]]
#' dat$depth
#'
#' # A subset of the bundled Namibia data
#' ids <- unique(namibia_data$sample_id)[1:20]
#' dat <- load_long_form_data(namibia_data[namibia_data$sample_id %in% ids, ])
#' str(dat, max.level = 1)
load_long_form_data <- function(df, warn_uninformative = TRUE,
                                reads_col = NULL, min_depth = 0,
                                density_col = NULL, batch_col = NULL) {
  reads_col <- resolve_reads_col(df, reads_col)
  all_sample_ids <- sort(unique(as.vector(df$sample_id)))
  parasite_density <- extract_sample_density_col(df, density_col, all_sample_ids)
  batch <- extract_sample_batch_col(df, batch_col, all_sample_ids)
  if (!is.null(reads_col)) {
    if (!is.numeric(df[[reads_col]])) {
      stop("Read counts in column '", reads_col, "' must be numeric.")
    }
    if (anyNA(df[[reads_col]]) || any(df[[reads_col]] < 0)) {
      stop("Read counts must be non-negative and non-missing.")
    }
    if (!is.numeric(min_depth) || length(min_depth) != 1 || min_depth < 0) {
      stop("min_depth must be a single non-negative number.")
    }
    df$.reads <- as.numeric(df[[reads_col]])
    # A row with no reads is an allele the assay did not see: it is not a
    # call, and it does not enter the locus's allele set. A sample whose
    # rows all lack reads stays, with every locus missing.
    empty <- df$.reads <= 0
    if (any(empty)) {
      message(sprintf(
        "Dropping %d row(s) with zero reads: an allele without reads is not called.",
        sum(empty)
      ))
      df <- df[!empty, , drop = FALSE]
    }
  } else if (!identical(min_depth, 0)) {
    stop("min_depth requires read counts; none were found in `df`.")
  }
  uninformative_loci <- df |>
    dplyr::ungroup() |>
    dplyr::group_by(.data$locus) |>
    dplyr::summarise(total_alleles = length(unique(.data$allele))) |>
    dplyr::filter(.data$total_alleles == 1) |>
    dplyr::pull(.data$locus)

  if (length(uninformative_loci) > 0) {
    if (warn_uninformative) {
      message("Uninformative loci with only 1 allele included. Removing...")
    }
    df <- df |>
      dplyr::filter(!(.data$locus %in% uninformative_loci))
  }

  unique_alleles <- df |>
    dplyr::group_by(.data$locus) |>
    dplyr::summarise(unique_alleles = list(sort(unique(.data$allele))))

  num_loci <- df |>
    dplyr::pull(.data$locus) |>
    dplyr::n_distinct()

  grouped <- df |>
    dplyr::group_by(.data$sample_id, .data$locus)
  grouped <- if (is.null(reads_col)) {
    grouped |>
      dplyr::summarize(alleles_grp = list(.data$allele), .groups = "drop") |>
      dplyr::mutate(missing = FALSE, reads_grp = list(NULL))
  } else {
    grouped |>
      dplyr::summarize(
        alleles_grp = list(.data$allele), reads_grp = list(.data$.reads),
        .groups = "drop"
      ) |>
      dplyr::mutate(missing = FALSE)
  }
  sample_locus_barcodes <- grouped |>
    tidyr::complete(sample_id = all_sample_ids, .data$locus,
      fill = list(
        alleles_grp = list(c(NULL)), reads_grp = list(c(NULL)), missing = TRUE
      )
    )

  # Depth, in the same sample-major order the missingness vector is read in.
  depth_vec <- if (is.null(reads_col)) {
    NULL
  } else {
    sample_locus_barcodes |>
      dplyr::arrange(.data$sample_id, .data$locus) |>
      dplyr::mutate(depth = vapply(.data$reads_grp, function(x) {
        if (length(x) == 0) 0 else sum(x)
      }, numeric(1))) |>
      dplyr::pull(.data$depth)
  }

  # A sample and locus under the depth threshold is an observation the assay
  # did not really make, so it joins the missing ones rather than standing as
  # a confident call on a handful of reads.
  if (!is.null(depth_vec) && min_depth > 0) {
    sample_locus_barcodes <- sample_locus_barcodes |>
      dplyr::arrange(.data$sample_id, .data$locus)
    drop <- depth_vec < min_depth
    sample_locus_barcodes$missing <- sample_locus_barcodes$missing | drop
    sample_locus_barcodes$alleles_grp[drop] <- list(NULL)
    sample_locus_barcodes$reads_grp[drop] <- list(NULL)
  }

  missing_vec <- sample_locus_barcodes |>
    dplyr::arrange(.data$sample_id, .data$locus) |>
    dplyr::pull(.data$missing)

  sample_locus_barcodes <- sample_locus_barcodes |>
    dplyr::left_join(unique_alleles, by = "locus") |>
    dplyr::rowwise("sample_id", "locus", "missing") |>
    dplyr::summarise(
      barcode = list(sapply(
        unique_alleles,
        function(x) {
          as.integer(x %in% .data$alleles_grp)
        }
      )),
      # Counts against the same allele set and in the same order as the
      # barcode, so that read_counts[[l]][[i]] > 0 is data[[l]][[i]]. Reads
      # at an allele the locus dropped are not carried.
      counts = list(if (is.null(reads_col)) {
        NULL
      } else {
        out <- numeric(length(unique_alleles))
        idx <- match(.data$alleles_grp, unique_alleles)
        keep <- !is.na(idx)
        out[idx[keep]] <- .data$reads_grp[keep]
        out
      }), .groups = "drop"
    ) |>
    dplyr::group_by(.data$locus) |>
    dplyr::arrange(.data$sample_id, by_group = TRUE) |>
    dplyr::summarise(
      locus_barcodes = list(.data$barcode), locus_counts = list(.data$counts)
    )


  sample_ids <- all_sample_ids

  is_missing <- matrix(missing_vec, nrow = num_loci)

  res <- list(
    sample_ids = sample_ids,
    data = sample_locus_barcodes$locus_barcodes,
    loci = sample_locus_barcodes$locus,
    is_missing = is_missing,
    uninformative_loci = uninformative_loci
  )
  if (!is.null(reads_col)) {
    res$read_counts <- sample_locus_barcodes$locus_counts
    res$depth <- matrix(depth_vec, nrow = num_loci)
    within_locus <- df$.reads / stats::ave(df$.reads, df$sample_id, df$locus,
      FUN = sum
    )
    res$detection_floor <- list(
      min_reads = min(df$.reads[df$.reads > 0]),
      min_fraction = min(within_locus[is.finite(within_locus) &
        within_locus > 0]),
      min_depth = min_depth
    )
  }
  if (!is.null(parasite_density)) {
    res$parasite_density <- parasite_density
  }
  if (!is.null(batch)) {
    res$batch <- batch
  }
  res
}

extract_sample_density_col <- function(df, density_col, sample_ids) {
  if (is.null(density_col)) {
    return(NULL)
  }
  if (!is.character(density_col) || length(density_col) != 1L || is.na(density_col)) {
    stop("`density_col` must be a single column name or NULL.", call. = FALSE)
  }
  if (!density_col %in% names(df)) {
    stop("Column '", density_col, "' not found in `df`.", call. = FALSE)
  }
  vals <- df[[density_col]]
  if (!is.numeric(vals)) {
    stop("Parasite density in column '", density_col, "' must be numeric.", call. = FALSE)
  }
  finite_non_na <- !is.na(vals)
  if (any(!is.finite(vals[finite_non_na])) || any(vals[finite_non_na] <= 0)) {
    stop(
      "Parasite density in column '", density_col,
      "' must be positive and finite (use NA for unmeasured samples).",
      call. = FALSE
    )
  }
  sids <- as.vector(df$sample_id)
  out <- stats::setNames(rep(NA_real_, length(sample_ids)), as.character(sample_ids))
  for (idx in seq_along(sample_ids)) {
    sid <- sample_ids[[idx]]
    sv <- vals[sids == sid]
    sv_obs <- unique(sv[!is.na(sv)])
    if (length(sv_obs) > 1L) {
      stop(
        "Sample '", sid, "' has conflicting values in density column '",
        density_col, "'.",
        call. = FALSE
      )
    }
    if (length(sv_obs) == 1L) {
      out[[idx]] <- as.numeric(sv_obs)
    }
  }
  out
}

extract_sample_batch_col <- function(df, batch_col, sample_ids) {
  if (is.null(batch_col)) {
    return(NULL)
  }
  if (!is.character(batch_col) || length(batch_col) != 1L || is.na(batch_col)) {
    stop("`batch_col` must be a single column name or NULL.", call. = FALSE)
  }
  if (!batch_col %in% names(df)) {
    stop("Column '", batch_col, "' not found in `df`.", call. = FALSE)
  }
  vals <- df[[batch_col]]
  if (!(is.character(vals) || is.factor(vals) || is.numeric(vals)) || anyNA(vals)) {
    stop(
      "Batch labels in column '", batch_col,
      "' must be character, factor, or integer with no NA values.",
      call. = FALSE
    )
  }
  vals_chr <- as.character(vals)
  sids <- as.vector(df$sample_id)
  out <- stats::setNames(character(length(sample_ids)), as.character(sample_ids))
  for (idx in seq_along(sample_ids)) {
    sid <- sample_ids[[idx]]
    sv <- unique(vals_chr[sids == sid])
    if (length(sv) != 1L) {
      stop(
        "Sample '", sid, "' has conflicting values in batch column '",
        batch_col, "'.",
        call. = FALSE
      )
    }
    out[[idx]] <- sv
  }
  out
}

#' Which column holds read counts
#'
#' @param df data frame to inspect
#' @param reads_col name given by the caller, `NULL` to look for `reads`, or
#'  `NA` to decline read counts
#'
#' @return column name, or `NULL` for none
#' @noRd
resolve_reads_col <- function(df, reads_col) {
  if (length(reads_col) == 1 && is.na(reads_col)) {
    return(NULL)
  }
  if (!is.null(reads_col)) {
    if (!is.character(reads_col) || length(reads_col) != 1) {
      stop("reads_col must be a single column name, NULL or NA.")
    }
    if (!reads_col %in% names(df)) {
      stop("Column '", reads_col, "' not found in `df`.")
    }
    return(reads_col)
  }
  hit <- names(df)[tolower(names(df)) == "reads"]
  if (length(hit) > 1) {
    stop(
      "Several columns could be read counts (", paste(hit, collapse = ", "),
      "); name one through reads_col."
    )
  }
  if (length(hit) == 1) hit else NULL
}

#' Load delimited data
#'
#' @details Load `data.frame` with a `sample_id` column and the remaining
#'  columns are `loci`. Each cell contains a separator delimited string
#'  representing the observed alleles at that locus for that sample.
#'  Returned data contains vectors `sample_ids` and `loci` that are ordered
#'  as the results will be ordered from running the MCMC algorithm.
#'
#' @export
#'
#' @param data data.frame containing the described data
#' @param sep string used to separate alleles
#' @param warn_uninformative boolean whether or not to print message when
#'  removing uninformative loci
#'
#' @return List structured for [run_mcmc()]; see [load_long_form_data()].
#'
#' @importFrom rlang .data
#'
#' @examples
#' df <- data.frame(
#'   sample_id = c("S1", "S2", "S3"),
#'   L1 = c("A;B", "A", "B"),
#'   L2 = c("A", "A;C", "C")
#' )
#' dat <- load_delimited_data(df, sep = ";")
#' dat$sample_ids
#' dat$data[[match("L2", dat$loci)]]
load_delimited_data <- function(data, sep = ";", warn_uninformative = TRUE) {
  df <- data |>
    tidyr::pivot_longer(-"sample_id",
      names_to = "locus",
      values_to = "allele"
    ) |>
    tidyr::separate_rows("allele", sep = sep) |>
    dplyr::filter(!is.na(.data$allele))
  load_long_form_data(df, warn_uninformative = warn_uninformative)
}


#' Convert genotyping data to long form
#'
#' @details The inverse of [load_long_form_data()]. One row per observed
#'  allele: `sample_id`, `locus`, `allele`, and `reads` when counts are
#'  present. Missing sample-locus pairs are omitted, which is the CSV
#'  shape a typical panel export uses. Write the result with
#'  `write.csv()` and read it back with `read.csv()` before loading.
#'
#' @export
#'
#' @param data A list from [simulate_data()], [load_long_form_data()], or
#'  [load_delimited_data()].
#'
#' @return A data frame with columns `sample_id`, `locus`, `allele`, and
#'  `reads` when `data` carries read counts.
#'
#' @examples
#' sim <- simulate_data(
#'   coi_rate = 2, num_samples = 3,
#'   epsilon_pos = 0.01, epsilon_neg = 0.1,
#'   locus_freq_alphas = list(rep(1, 4), rep(1, 4))
#' )
#' head(as_long_form_data(sim))
as_long_form_data <- function(data) {
  if (is.null(data$data) || is.null(data$sample_ids) || is.null(data$loci)) {
    stop("`data` must be a result of `simulate_data()` or a `load_*_data()` function")
  }
  has_counts <- !is.null(data$read_counts)
  n_loci <- length(data$loci)
  n_samp <- length(data$sample_ids)
  rows <- vector("list", n_loci * n_samp)
  n <- 0L
  for (l in seq_len(n_loci)) {
    for (i in seq_len(n_samp)) {
      if (!is.null(data$is_missing) && isTRUE(data$is_missing[l, i])) {
        next
      }
      vec <- data$data[[l]][[i]]
      alleles <- names(vec)
      if (is.null(alleles) || any(alleles == "")) {
        alleles <- as.character(seq_along(vec))
      }
      present <- which(as.integer(vec) == 1L)
      if (length(present) == 0L) {
        next
      }
      n <- n + 1L
      row <- data.frame(
        sample_id = data$sample_ids[i],
        locus = data$loci[l],
        allele = alleles[present],
        stringsAsFactors = FALSE
      )
      if (has_counts) {
        row$reads <- as.numeric(data$read_counts[[l]][[i]][present])
      }
      rows[[n]] <- row
    }
  }
  if (n == 0L) {
    out <- data.frame(
      sample_id = character(),
      locus = character(),
      allele = character(),
      stringsAsFactors = FALSE
    )
    if (has_counts) {
      out$reads <- numeric()
    }
    return(out)
  }
  out <- do.call(rbind, rows[seq_len(n)])
  rownames(out) <- NULL
  out
}


#' Convert genotyping data to delimited form
#'
#' @details The inverse of [load_delimited_data()]. One row per sample,
#'  one column per locus, alleles in a cell separated by `sep`. Presence
#'  and absence only; if `data` carries read counts, use
#'  [as_long_form_data()] instead.
#'
#' @export
#'
#' @param data A list from [simulate_data()] or [load_long_form_data()]
#'  without read counts.
#' @param sep String used to separate alleles in a cell.
#'
#' @return A data frame with a `sample_id` column and one column per locus.
#'
#' @examples
#' sim <- simulate_data(
#'   coi_rate = 2, num_samples = 3,
#'   epsilon_pos = 0.01, epsilon_neg = 0.1,
#'   locus_freq_alphas = list(rep(1, 3), rep(1, 3))
#' )
#' as_delimited_data(sim)
as_delimited_data <- function(data, sep = ";") {
  if (!is.null(data$read_counts)) {
    stop("delimited data is presence/absence; use `as_long_form_data()` for counts")
  }
  long <- as_long_form_data(data)
  if (nrow(long) == 0L) {
    wide <- data.frame(sample_id = data$sample_ids, stringsAsFactors = FALSE)
    for (loc in data$loci) {
      wide[[loc]] <- NA_character_
    }
    return(wide)
  }
  long$sample_id <- factor(long$sample_id, levels = data$sample_ids)
  long$locus <- factor(long$locus, levels = data$loci)
  grouped <- long |>
    dplyr::group_by(.data$sample_id, .data$locus, .drop = FALSE) |>
    dplyr::summarise(
      allele = paste(.data$allele, collapse = sep),
      .groups = "drop"
    )
  grouped$allele[grouped$allele == ""] <- NA_character_
  wide <- grouped |>
    tidyr::pivot_wider(names_from = "locus", values_from = "allele")
  wide$sample_id <- as.character(wide$sample_id)
  as.data.frame(wide, stringsAsFactors = FALSE)
}


#' Plot chain swap acceptance rates
#'
#' @details Plot the swap acceptance rates for each chain.
#' When `per_window = FALSE` (the default), the x-axis is the midpoint
#' temperature of each adjacent pair, the y-axis is the swap acceptance rate,
#' and dashed vertical lines indicate the temperatures used for parallel
#' tempering. On a `moire_store`, swap rates use exact attempted swap counts
#' from closed sampling Windows.
#'
#' When `per_window = TRUE` (store only), each plot shows swap acceptance rate
#' by Window with one line per temperature pair and burn-in Windows shaded.
#'
#' @export
#'
#' @param mcmc_results A `moire_fit` returned by [run_mcmc()] or a
#'   `moire_store` returned by [open_moire_store()].
#' @param per_window Logical; if `TRUE` (store only), plot swap acceptance rate
#'   by Window for each temperature pair with burn-in Windows shaded. Defaults
#'   to `FALSE`.
#'
#' @importFrom ggplot2 aes coord_cartesian geom_point geom_vline ggplot
#' @importFrom rlang .data
#'
#' @return A list of ggplot objects, one per chain.
#'
#' @examples
#' plots <- plot_chain_swaps(mcmc_results)
#' plots[[1]]
#'
#' if (requireNamespace("nanoparquet", quietly = TRUE) &&
#'     requireNamespace("jsonlite", quietly = TRUE)) {
#'   sim <- simulate_data(
#'     coi_rate = 2,
#'     num_samples = 8,
#'     epsilon_pos = 0.01,
#'     epsilon_neg = 0.1,
#'     locus_freq_alphas = list(rep(1, 4), rep(1, 4), rep(1, 4))
#'   )
#'   out_dir <- tempfile("moire_swaps_plot_")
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
#'   plot_chain_swaps(store, per_window = TRUE)[[1]]
#'   unlink(out_dir, recursive = TRUE)
#' }
plot_chain_swaps <- function(mcmc_results, per_window = FALSE) {
  per_window <- validate_block_flag(per_window, "per_window")
  if (inherits(mcmc_results, "moire_store")) {
    return(plot_store_chain_swaps(mcmc_results, per_window = per_window))
  }
  if (isTRUE(per_window)) {
    stop(
      "plot_chain_swaps(per_window = TRUE) reads a run store; write one with export_parquet(fit, dir)",
      call. = FALSE
    )
  }
  mcmc_results <- fit_view(mcmc_results, c("swap_acceptances", "temp_gradient"))
  plots <- lapply(mcmc_results$chains, function(chain) {
    # swaps for a chain happen every 2 samples
    swaps_per_chain <- mcmc_results$sampler_args$samples_per_chain / 2
    swap_dist <- chain$swap_acceptances / swaps_per_chain
    temps <- chain$temp_gradient
    swap_idx <- (temps[1:length(temps) - 1] + temps[2:length(temps)]) / 2 # nolint: seq_linter.
    dat <- data.frame(swap_rate = swap_dist, temp = swap_idx)
    g <- ggplot(dat, aes(x = .data$temp, y = .data$swap_rate)) +
      geom_point() +
      geom_vline(data = data.frame(x = temps), aes(xintercept = .data$x), linetype = "dashed", alpha = 0.25) +
      coord_cartesian(ylim = c(0, 1))
    g
  })
  return(plots)
}
