#' Summarize kin rates by pair covariates
#'
#' The kin rate of a set of pairs of samples is the share of them that are
#' related, whichever layer holds the relation (`post_related` in
#' [summarize_shared_clones()]). Binned by pair covariates (distance, time
#' apart, site, or a covariate you give) it estimates the probability that
#' two infections are kin given those covariates. Unlike a count of
#' clusters or the share of all pairs that are related, it does not depend
#' on how many pairs were sampled at each covariate value.
#'
#' @details At each recorded step a pair is related or not, and a bin's
#'  rate at that step is the share of its pairs that are related. The
#'  credible interval is the quantiles of that rate over the steps, pooling
#'  the chains, so it carries the posterior dependence between pairs that
#'  share a sample or a group. The posterior mean of the rate equals the
#'  mean of `post_related` over the bin's pairs.
#'
#'  Covariates cross: given `coordinates` and `dates`, every pair falls in one
#'  distance bin and one lag bin, and the table has a row for each
#'  combination that holds a pair.
#'
#'  A covariate given as a named vector, or a matrix with row names, is
#'  matched to the fit's samples by sample id; otherwise it must have one
#'  entry per sample, in the fit's order. A pair is dropped when a covariate
#'  is `NA` for it (a sample missing from a named covariate is `NA`), or
#'  falls outside `distance_breaks` or `lag_breaks`. Dropped pairs are
#'  counted in a message and listed in the `dropped_pairs` attribute.
#'
#'  Related groups take in background drift (ADR-0017): on isolation by
#'  distance with no kin, groups at a group drift of about 0.2 hold nearly
#'  every sample, and the kin rate then follows the sampling frame as
#'  `post_related` does. Read the rates as kinship only when the fit's
#'  group drift is at kin level. With `num_populations > 1`, sharing a
#'  population other than the main one counts as related.
#'
#' @export
#'
#' @param mcmc_results Result of calling [run_mcmc()] with
#'  `clone_sharing = TRUE`.
#' @param coordinates Numeric matrix with one row per sample and two
#'  columns, easting and northing in kilometres, as [run_mcmc()] takes them.
#'  Pairs are binned by the Euclidean distance between them. Project
#'  longitude and latitude first.
#' @param distance_breaks Increasing numeric vector of distance bin edges in
#'  kilometres, required with `coordinates`. Bins are closed on the left,
#'  so `c(0, 1, 5, Inf)` gives `[0,1)`, `[1,5)` and `[5,Inf)`.
#' @param dates `Date` or numeric vector, one per sample. Pairs are binned
#'  by the absolute difference: days for `Date`, the vector's units
#'  otherwise.
#' @param lag_breaks Increasing numeric vector of lag bin edges, required
#'  with `dates`, closed on the left as `distance_breaks` are.
#' @param sites Vector of site labels, one per sample. Pairs are binned by
#'  whether they are at the same site.
#' @param site_pairs Logical. With `sites`, bin by the pair of sites rather
#'  than by whether they are the same.
#' @param pair_covariates Your own pair covariates, used as given (bin a
#'  numeric covariate with [cut()] first). Either a data frame with columns
#'  `sample_1` and `sample_2` (sample ids, in either order, each pair at most
#'  once) and one column per covariate, where a pair not listed is dropped;
#'  or a function of two vectors of sample ids, the first and second sample
#'  of every pair, returning one covariate value per pair, or a data frame
#'  with one row per pair and one column per covariate.
#' @param lower_quantile,upper_quantile Quantiles of the per-step rate
#'  reported as the credible interval.
#' @param merge_chains Logical. Pool the chains (default) or summarise each
#'  one, with a `chain` column.
#' @param min_shared_descent Number in \eqn{(0, 1]}. The shared descent at
#'  or above which two samples count as related, as in
#'  [summarize_shared_clones()]: 0.3, the default, keeps two members of a
#'  related group and drops a member with a half relative.
#'
#' @return A data frame with one row per covariate bin that holds a pair:
#'  the covariate columns (`distance` and `lag`, factors of the bins;
#'  `same_site`, logical, or with `site_pairs`, `site_1` and `site_2`, the
#'  pair's sites in the order of their levels; then your covariates, or `covariate` when
#'  your function returns a vector), `pairs` (the number of pairs in the
#'  bin), and `post_kin_rate_lower`, `post_kin_rate_med`,
#'  `post_kin_rate_upper` and `post_kin_rate_mean`, the posterior quantiles
#'  and mean of the bin's kin rate. With no covariates, one row of all
#'  pairs. Attribute `dropped_pairs` is a data frame of the pairs dropped
#'  (`sample_1`, `sample_2`).
#'
#' @examples
#' \dontrun{
#' res <- run_mcmc(sim, clone_sharing = TRUE, clone_families = TRUE,
#'                 burnin = 2000, samples_per_chain = 1000)
#' # Kin rate by distance within and between sites.
#' summarize_kin_rates(res, coordinates = xy, distance_breaks = c(0, 1, 5, 25, Inf),
#'                     sites = village)
#' # By time apart, in weeks.
#' summarize_kin_rates(res, dates = collection_date,
#'                     lag_breaks = c(0, 7, 28, 91, Inf))
#' # Your own covariate: pairs in one household.
#' summarize_kin_rates(res, pair_covariates = function(a, b) {
#'   household[a] == household[b]
#' })
#' }
summarize_kin_rates <- function(mcmc_results, coordinates = NULL,
                                distance_breaks = NULL, dates = NULL,
                                lag_breaks = NULL, sites = NULL,
                                site_pairs = FALSE, pair_covariates = NULL,
                                lower_quantile = .025, upper_quantile = .975,
                                merge_chains = TRUE, min_shared_descent = 0.3) {
  model <- fit_model(mcmc_results)
  if (!model$clone_sharing) {
    stop("these results were not fit with `clone_sharing = TRUE`; ",
         "kin rates need shared clones", call. = FALSE)
  }
  groups <- draw_blocks(mcmc_results, shared_descent_fields(model), merge_chains)
  ids <- fit_sample_ids(mcmc_results)
  n <- length(ids)
  upper <- sample_pairs(n)
  covariates <- pair_covariate_table(ids, upper, coordinates, distance_breaks,
                                     dates, lag_breaks, sites, site_pairs,
                                     pair_covariates)
  keep <- stats::complete.cases(covariates)
  dropped <- data.frame(sample_1 = ids[upper[!keep, 1]],
                        sample_2 = ids[upper[!keep, 2]],
                        stringsAsFactors = FALSE)
  if (!any(keep)) {
    stop("every pair has a missing covariate or one outside its breaks",
         call. = FALSE)
  }
  if (nrow(dropped)) {
    message(nrow(dropped), " of ", nrow(upper), " pairs dropped: a covariate ",
            "is missing or outside its breaks (see attr(, \"dropped_pairs\"))")
  }
  covariates <- covariates[keep, , drop = FALSE]
  bins <- pair_bins(covariates)
  pair_index <- (upper[keep, 2] - 1L) * n + upper[keep, 1]
  pairs_in_bin <- tabulate(bins$bin, nrow(bins$rows))
  n_bins <- length(pairs_in_bin)

  by_family <- isTRUE(model$clone_families)
  populations <- population_route(mcmc_results)
  require_shared_descent(min_shared_descent)
  law <- kin_law(mcmc_results)

  group_parts <- lapply(groups, function(blocks) {
    if (!length(blocks)) {
      return(NULL)
    }
    rate_parts <- list()
    chain_id <- NA_integer_
    for (load_block in blocks) {
      blk <- NULL
      blk <- load_block()
      n_b <- block_n_steps(blk)
      if (is.na(chain_id)) {
        chain_id <- as.integer(attr(blk, "chain"))
      }
      if (n_b > 0L) {
        labels <- if (populations) label_matrix(blk) else NULL
        blk_rates <- vapply(seq_len(n_b), function(t) {
          hit <- step_related(
            blk, t, n, by_family,
            labels = labels, law = law, min_shared_descent = min_shared_descent
          )[pair_index]
          tabulate(bins$bin[hit], n_bins) / pairs_in_bin
        }, numeric(n_bins))
        rate_parts[[length(rate_parts) + 1L]] <- matrix(
          blk_rates, nrow = n_bins, ncol = n_b
        )
        labels <- NULL
      }
      is_win <- !is.na(attr(blk, "window"))
      blk <- NULL
      if (is_win && length(blocks) > 1L) gc(FALSE)
    }
    blk <- NULL
    if (!length(rate_parts)) {
      return(NULL)
    }
    rates <- do.call(cbind, rate_parts)
    df <- cbind(
      bins$rows,
      pairs = pairs_in_bin,
      summarize_draws(lapply(seq_len(n_bins), function(b) rates[b, ]),
                      "kin_rate", lower_quantile, upper_quantile)
    )
    if (!merge_chains) {
      df$chain <- rep(chain_id, nrow(df))
    }
    df
  })
  group_parts <- Filter(Negate(is.null), group_parts)
  out <- if (length(group_parts)) {
    do.call(rbind, group_parts)
  } else {
    empty <- cbind(
      bins$rows[0L, , drop = FALSE],
      pairs = integer(0),
      post_kin_rate_lower = numeric(0),
      post_kin_rate_med = numeric(0),
      post_kin_rate_upper = numeric(0),
      post_kin_rate_mean = numeric(0)
    )
    if (!merge_chains) {
      empty$chain <- integer(0)
    }
    empty
  }
  rownames(out) <- NULL
  attr(out, "dropped_pairs") <- dropped
  out
}

# One row per pair of `upper` (sample indices into `ids`), one column per
# covariate given; NA where a pair's covariate is missing or outside its
# breaks. Zero columns when none is given.
pair_covariate_table <- function(ids, upper, coordinates, distance_breaks,
                                 dates, lag_breaks, sites, site_pairs,
                                 pair_covariates) {
  i <- upper[, 1]
  j <- upper[, 2]
  out <- data.frame(row.names = seq_len(nrow(upper)))
  if (!is.null(coordinates)) {
    xy <- per_sample_matrix(coordinates, ids)
    distance <- sqrt((xy[i, 1] - xy[j, 1])^2 + (xy[i, 2] - xy[j, 2])^2)
    out$distance <- bin_values(distance, distance_breaks, "distance_breaks")
  } else if (!is.null(distance_breaks)) {
    stop("`distance_breaks` needs `coordinates`", call. = FALSE)
  }
  if (!is.null(dates)) {
    if (!inherits(dates, "Date") && !is.numeric(dates)) {
      stop("`dates` must be a Date or numeric vector", call. = FALSE)
    }
    when <- as.numeric(per_sample_vector(dates, ids, "dates"))
    out$lag <- bin_values(abs(when[i] - when[j]), lag_breaks, "lag_breaks")
  } else if (!is.null(lag_breaks)) {
    stop("`lag_breaks` needs `dates`", call. = FALSE)
  }
  if (!is.null(sites)) {
    site <- per_sample_vector(sites, ids, "sites")
    levels <- if (is.factor(sites)) levels(sites) else sort(unique(stats::na.omit(site)))
    site <- factor(as.character(site), levels = levels)
    if (site_pairs) {
      first <- pmin(as.integer(site[i]), as.integer(site[j]))
      second <- pmax(as.integer(site[i]), as.integer(site[j]))
      out$site_1 <- factor(levels[first], levels = levels)
      out$site_2 <- factor(levels[second], levels = levels)
    } else {
      out$same_site <- site[i] == site[j]
    }
  } else if (site_pairs) {
    stop("`site_pairs = TRUE` needs `sites`", call. = FALSE)
  }
  if (!is.null(pair_covariates)) {
    user <- user_pair_covariates(pair_covariates, ids, i, j)
    clash <- intersect(names(user), c(names(out), "pairs", "chain"))
    if (length(clash)) {
      stop("`pair_covariates` column names clash with the summary's: ",
           paste(clash, collapse = ", "), call. = FALSE)
    }
    out <- cbind(out, user)
  }
  out
}

# `x` (a vector) in the order of `ids`: by name when named, else as given.
per_sample_vector <- function(x, ids, arg) {
  if (!is.null(names(x))) {
    return(unname(x[match(ids, names(x))]))
  }
  if (length(x) != length(ids)) {
    stop("`", arg, "` must have one entry per sample (", length(ids),
         ") or be named by sample id", call. = FALSE)
  }
  x
}

# `coordinates` as a numeric [sample x 2] matrix in the order of `ids`: by
# row name when it has them, else as given.
per_sample_matrix <- function(coordinates, ids) {
  xy <- as.matrix(coordinates)
  if (!is.numeric(xy) || ncol(xy) != 2L) {
    stop("`coordinates` must be a numeric matrix with two columns, in kilometres",
         call. = FALSE)
  }
  if (!is.null(rownames(xy))) {
    return(xy[match(ids, rownames(xy)), , drop = FALSE])
  }
  if (nrow(xy) != length(ids)) {
    stop("`coordinates` must have one row per sample (", length(ids),
         ") or row names of sample ids", call. = FALSE)
  }
  xy
}

# `values` binned at `breaks`, closed on the left: a factor, NA outside.
bin_values <- function(values, breaks, arg) {
  if (is.null(breaks)) {
    stop("`", arg, "` is required: the bin edges to group pairs by", call. = FALSE)
  }
  if (!is.numeric(breaks) || length(breaks) < 2L || anyNA(breaks) ||
    any(diff(breaks) <= 0)) {
    stop("`", arg, "` must be an increasing numeric vector of two or more edges",
         call. = FALSE)
  }
  cut(values, breaks, right = FALSE)
}

# The user's covariates for the pairs (ids[i], ids[j]), as a data frame with
# one row per pair.
user_pair_covariates <- function(pair_covariates, ids, i, j) {
  if (is.function(pair_covariates)) {
    value <- pair_covariates(ids[i], ids[j])
    value <- if (is.data.frame(value)) value else data.frame(covariate = value)
    if (nrow(value) != length(i)) {
      stop("`pair_covariates` returned ", nrow(value), " values for ",
           length(i), " pairs", call. = FALSE)
    }
    rownames(value) <- NULL
    return(value)
  }
  if (!is.data.frame(pair_covariates) ||
    !all(c("sample_1", "sample_2") %in% names(pair_covariates))) {
    stop("`pair_covariates` must be a function of two sample-id vectors, or ",
         "a data frame with columns `sample_1` and `sample_2`", call. = FALSE)
  }
  columns <- setdiff(names(pair_covariates), c("sample_1", "sample_2"))
  if (!length(columns)) {
    stop("`pair_covariates` has no covariate column besides `sample_1` and `sample_2`",
         call. = FALSE)
  }
  a <- match(as.character(pair_covariates$sample_1), ids)
  b <- match(as.character(pair_covariates$sample_2), ids)
  if (anyNA(a) || anyNA(b)) {
    stop("`pair_covariates` names samples not in the fit", call. = FALSE)
  }
  key <- function(x, y) paste(pmin(x, y), pmax(x, y))
  given <- key(a, b)
  if (anyDuplicated(given)) {
    stop("`pair_covariates` lists a pair more than once", call. = FALSE)
  }
  out <- pair_covariates[match(key(i, j), given), columns, drop = FALSE]
  rownames(out) <- NULL
  out
}

# Each pair's bin (`bin`, an integer) and one row of covariate values per bin
# (`rows`), ordered by the covariates' levels in the order of the columns.
pair_bins <- function(covariates) {
  if (!ncol(covariates)) {
    return(list(bin = rep(1L, nrow(covariates)),
                rows = data.frame(row.names = 1L)))
  }
  key <- interaction(lapply(covariates, as.factor), drop = TRUE, lex.order = TRUE)
  bin <- as.integer(key)
  rows <- covariates[match(seq_len(nlevels(key)), bin), , drop = FALSE]
  rownames(rows) <- NULL
  list(bin = bin, rows = rows)
}
