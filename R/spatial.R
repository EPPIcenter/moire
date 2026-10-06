#' Place knots for a spatial frequency field
#'
#' @param coordinates Numeric matrix with one row per sample and two columns,
#'   easting and northing in kilometres.
#' @param max_knots Maximum number of knots. Distinct locations are kept when
#'   there are fewer than this; otherwise the knots are k-means centres.
#' @return Numeric matrix of knot coordinates, with at least two rows.
#' @keywords internal
place_spatial_knots <- function(coordinates, max_knots = 40L) {
  coordinates <- as.matrix(coordinates)
  rounded <- round(coordinates, digits = 3)
  keep <- !duplicated(rounded)
  uniq <- coordinates[keep, , drop = FALSE]
  if (nrow(uniq) < 2L) {
    stop(
      "spatial coordinates need at least two distinct locations; ",
      "a single site has no distance to put a length on"
    )
  }
  if (nrow(uniq) <= max_knots) {
    return(uniq)
  }
  centres <- stats::kmeans(coordinates, centers = max_knots, nstart = 5L)$centers
  unname(centres)
}

#' Interpolate a Gaussian process from its knot values
#'
#' @param coordinates Numeric matrix, one row per location to evaluate, two
#'   columns in kilometres.
#' @param knots Numeric matrix of knot locations, same units.
#' @param knot_values Numeric vector, the process at each knot.
#' @param ell Positive correlation length, in kilometres.
#' @return Numeric vector, the process at `coordinates`. At a knot this
#'   matches `knot_values` up to the jitter that keeps the covariance
#'   invertible.
#' @export
#' @examples
#' knots <- cbind(seq(0, 40, by = 10), 0)
#' spatial_interpolate(knots, knots, seq(-1, 1, length.out = 5), ell = 20)
spatial_interpolate <- function(coordinates, knots, knot_values, ell) {
  coordinates <- as.matrix(coordinates)
  knots <- as.matrix(knots)
  if (ncol(coordinates) != 2L || ncol(knots) != 2L) {
    stop("`coordinates` and `knots` must have two columns")
  }
  if (length(knot_values) != nrow(knots)) {
    stop("`knot_values` must have one entry per knot")
  }
  if (length(ell) != 1L || !is.finite(ell) || ell <= 0) {
    stop("`ell` must be a single positive number")
  }
  spatial_interpolate_rcpp(coordinates, knots, knot_values, ell)
}

#' Simulate genotypes from a spatial frequency field
#'
#' Neutral loci share one spatial score. A sample at `x` has logit allele
#' frequencies `baseline + loading * f(x)`, with `f` the interpolation of
#' `knot_field` at correlation length `ell`. An optional resistance locus
#' is biallelic and has its own field, appended after the neutral loci.
#'
#' @param coordinates Numeric matrix, one row per sample, two columns in
#'   kilometres.
#' @param knots Knot locations. `NULL` places one knot per distinct
#'   coordinate, or k-means centres when there are many.
#' @param ell Correlation length of the neutral field, in kilometres.
#' @param knot_field Numeric vector, the neutral field at `knots`.
#' @param baselines List of numeric vectors, one per neutral locus, summing
#'   to zero. The logit frequency where the field is zero.
#' @param loadings List of numeric vectors, the same shape as `baselines`.
#'   How strongly each allele follows the field.
#' @param resistance `NULL`, or a list with `alpha` (logit frequency where
#'   the resistance field is zero), `knot_field`, `ell`, and `allele` (1 or
#'   2, default 2). Added as the last locus.
#' @param ... Passed to [simulate_data()]. `num_samples` is set from
#'   `coordinates`.
#' @return The [simulate_data()] list, plus `coordinates`, `knots`,
#'   `knot_field`, `ell`, `sample_field`, and `resistance`.
#' @export
simulate_spatial_data <- function(coordinates,
                                  knots = NULL,
                                  ell,
                                  knot_field,
                                  baselines,
                                  loadings,
                                  resistance = NULL,
                                  ...) {
  coordinates <- as.matrix(coordinates)
  if (is.null(knots)) {
    knots <- place_spatial_knots(coordinates)
  }
  knots <- as.matrix(knots)
  if (length(baselines) != length(loadings) || length(baselines) < 1L) {
    stop("`baselines` and `loadings` must be lists of the same positive length")
  }
  field <- spatial_interpolate(coordinates, knots, knot_field, ell)
  softmax_rows <- function(eta) {
    shift <- apply(eta, 1, max)
    p <- exp(eta - shift)
    p / rowSums(p)
  }
  freqs <- lapply(seq_along(baselines), function(l) {
    if (length(baselines[[l]]) != length(loadings[[l]])) {
      stop("each locus needs a baseline and a loading of the same length")
    }
    eta <- sweep(outer(field, loadings[[l]]), 2, baselines[[l]], "+")
    softmax_rows(eta)
  })
  names(freqs) <- paste0("L", seq_along(freqs))
  if (!is.null(resistance)) {
    allele <- if (is.null(resistance$allele)) 2L else as.integer(resistance$allele)
    if (!allele %in% c(1L, 2L)) {
      stop("`resistance$allele` must be 1 or 2")
    }
    h <- spatial_interpolate(
      coordinates, knots, resistance$knot_field, resistance$ell
    )
    pr <- stats::plogis(resistance$alpha + h)
    mat <- if (allele == 1L) cbind(pr, 1 - pr) else cbind(1 - pr, pr)
    colnames(mat) <- paste0("R_", c(1L, 2L))
    freqs[[length(freqs) + 1L]] <- mat
    names(freqs)[length(freqs)] <- "R"
    resistance$locus <- length(freqs)
    resistance$allele <- allele
  }
  sim <- simulate_data(
    allele_freqs = freqs,
    num_samples = nrow(coordinates),
    ...
  )
  sim$coordinates <- coordinates
  sim$knots <- knots
  sim$knot_field <- as.numeric(knot_field)
  sim$ell <- ell
  sim$sample_field <- as.numeric(field)
  sim$resistance <- resistance
  sim
}

orient_field <- function(field, knots) {
  ref <- if (stats::sd(knots[, 1]) > 0) knots[, 1] else knots[, 2]
  sign <- ifelse(stats::cor(field, ref) < 0, -1, 1)
  sign[is.na(sign)] <- 1
  field * sign
}

locations_for_summary <- function(knots, grid) {
  if (is.null(grid)) {
    return(knots)
  }
  grid <- as.matrix(grid)
  if (ncol(grid) != 2L) {
    stop("`grid` must have two columns")
  }
  grid
}

field_sign <- function(field, knots) {
  ref <- if (stats::sd(knots[, 1]) > 0) knots[, 1] else knots[, 2]
  s <- stats::cor(field, ref)
  if (is.na(s) || s >= 0) 1 else -1
}

#' Summarize the neutral score
#'
#' The sign of the field is not identified. Each draw is oriented so the
#' field increases with easting, or with northing when easting does not
#' vary, and the loadings are flipped with it. Frequencies are invariant
#' to that flip.
#'
#' @param mcmc_results A [run_mcmc()] fit with `spatial = TRUE`.
#' @param grid Numeric matrix of locations to evaluate, or `NULL` to
#'   summarise at the knots.
#' @return A list with the posterior mean and 95% interval of the field and
#'   of the correlation length, the coordinates those field values sit on,
#'   and the mean allele-frequency table at those coordinates for each locus.
#' @export
summarize_spatial_field <- function(mcmc_results, grid = NULL) {
  if (!isTRUE(mcmc_results$args$spatial)) {
    stop("`summarize_spatial_field()` needs a fit with `spatial = TRUE`")
  }
  knots <- mcmc_results$chains[[1]]$spatial_knots
  where <- locations_for_summary(knots, grid)
  quant <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)
  blocks <- lapply(mcmc_results$chains, function(chain) {
    draws <- do.call(rbind, chain$spatial_field)
    sign <- apply(draws, 1, field_sign, knots = knots)
    oriented <- draws * sign
    values <- if (is.null(grid)) {
      oriented
    } else {
      t(vapply(seq_len(nrow(oriented)), function(step) {
        spatial_interpolate(
          where, knots, oriented[step, ], chain$spatial_length[step]
        )
      }, numeric(nrow(where))))
    }
    list(draws = draws, sign = sign, values = values, length = chain$spatial_length)
  })
  values <- do.call(rbind, lapply(blocks, `[[`, "values"))
  lengths <- unlist(lapply(blocks, `[[`, "length"))
  freq <- lapply(seq_along(mcmc_results$chains[[1]]$spatial_baseline), function(locus) {
    base <- do.call(rbind, lapply(mcmc_results$chains, function(chain) {
      do.call(rbind, chain$spatial_baseline[[locus]])
    }))
    load <- do.call(rbind, lapply(seq_along(mcmc_results$chains), function(i) {
      step <- do.call(rbind, mcmc_results$chains[[i]]$spatial_loading[[locus]])
      step * blocks[[i]]$sign
    }))
    acc <- matrix(0, nrow(where), ncol(base))
    for (step in seq_len(nrow(base))) {
      eta <- sweep(outer(values[step, ], load[step, ]), 2, base[step, ], "+")
      shift <- apply(eta, 1, max)
      p <- exp(eta - shift)
      acc <- acc + p / rowSums(p)
    }
    acc / nrow(base)
  })
  names(freq) <- mcmc_results$args$data$loci
  length_q <- quant(lengths)
  list(
    field_mean = colMeans(values),
    field_lower = apply(values, 2, quant)[1, ],
    field_upper = apply(values, 2, quant)[2, ],
    length_mean = mean(lengths),
    length_lower = length_q[1],
    length_upper = length_q[2],
    coordinates = where,
    frequency = freq
  )
}

#' Summarise a resistance allele's frequency map
#'
#' @param mcmc_results A [run_mcmc()] fit with `spatial = TRUE` and at least
#'   one resistance locus.
#' @param grid Numeric matrix of locations, or `NULL` for the knots.
#' @return A list per resistance locus: posterior mean and 95% interval of
#'   the resistant-allele frequency, the correlation length and field scale,
#'   and the correlation between the resistance field and the oriented
#'   neutral field at the knots.
#' @export
summarize_resistance_frequency <- function(mcmc_results, grid = NULL) {
  if (!isTRUE(mcmc_results$args$spatial)) {
    stop("`summarize_resistance_frequency()` needs a fit with `spatial = TRUE`")
  }
  if (length(mcmc_results$chains[[1]]$resistance_loci) == 0L) {
    stop("this fit has no resistance loci")
  }
  knots <- mcmc_results$chains[[1]]$spatial_knots
  where <- locations_for_summary(knots, grid)
  quant <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)
  lapply(seq_along(mcmc_results$chains[[1]]$resistance_loci), function(r) {
    pieces <- lapply(mcmc_results$chains, function(chain) {
      neutral <- do.call(rbind, chain$spatial_field)
      oriented <- t(apply(neutral, 1, orient_field, knots = knots))
      h_knots <- do.call(rbind, chain$resistance_field[[r]])
      h <- if (is.null(grid)) {
        h_knots
      } else {
        t(vapply(seq_len(nrow(h_knots)), function(step) {
          spatial_interpolate(
            where, knots, h_knots[step, ], chain$resistance_length[[r]][step]
          )
        }, numeric(nrow(where))))
      }
      cor_neutral <- vapply(seq_len(nrow(h_knots)), function(step) {
        stats::cor(h_knots[step, ], oriented[step, ])
      }, numeric(1))
      list(
        h = h,
        alpha = chain$resistance_baseline[[r]],
        length = chain$resistance_length[[r]],
        scale = chain$resistance_scale[[r]],
        cor = cor_neutral
      )
    })
    h <- do.call(rbind, lapply(pieces, `[[`, "h"))
    alpha <- unlist(lapply(pieces, `[[`, "alpha"))
    freq <- stats::plogis(alpha + h)
    lengths <- unlist(lapply(pieces, `[[`, "length"))
    scales <- unlist(lapply(pieces, `[[`, "scale"))
    cor_neutral <- unlist(lapply(pieces, `[[`, "cor"))
    length_q <- quant(lengths)
    scale_q <- quant(scales)
    cor_q <- quant(cor_neutral)
    list(
      locus = mcmc_results$chains[[1]]$resistance_loci[[r]],
      allele = mcmc_results$chains[[1]]$resistance_allele,
      frequency_mean = colMeans(freq),
      frequency_lower = apply(freq, 2, quant)[1, ],
      frequency_upper = apply(freq, 2, quant)[2, ],
      length_mean = mean(lengths),
      length_lower = length_q[1],
      length_upper = length_q[2],
      scale_mean = mean(scales),
      scale_lower = scale_q[1],
      scale_upper = scale_q[2],
      neutral_correlation_mean = mean(cor_neutral),
      neutral_correlation_lower = cor_q[1],
      neutral_correlation_upper = cor_q[2],
      coordinates = where
    )
  })
}

#' Summarize the COI surface
#'
#' The COI surface is \eqn{\log\mu = \alpha + h(x)}, a baseline plus a
#' Gaussian process on the same knots as the frequency surface, with its own
#' correlation length and scale. A scale at its floor is one value
#' everywhere. Without relatedness \eqn{\mu} is the Poisson mean of COI, and
#' under co-transmission that of inoculations; with relatedness it is the
#' median of a log-normal factor on each sample's effective COI.
#'
#' @param mcmc_results A [run_mcmc()] fit with `spatial = TRUE`.
#' @param grid Numeric matrix of locations, or `NULL` for the knots.
#' @return A list: posterior mean and 95% interval of the COI surface at
#'   `coordinates` (`lambda_mean`, `lambda_lower`, `lambda_upper`; the name is
#'   historical, these are not the COI rate), of its correlation length and
#'   scale, and of its correlation with the oriented neutral score at the knots.
#' @export
summarize_spatial_coi <- function(mcmc_results, grid = NULL) {
  if (!isTRUE(mcmc_results$args$spatial)) {
    stop("`summarize_spatial_coi()` needs a fit with `spatial = TRUE`")
  }
  knots <- mcmc_results$chains[[1]]$spatial_knots
  where <- locations_for_summary(knots, grid)
  quant <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)
  pieces <- lapply(mcmc_results$chains, function(chain) {
    neutral <- do.call(rbind, chain$spatial_field)
    oriented <- t(apply(neutral, 1, orient_field, knots = knots))
    h_knots <- do.call(rbind, chain$coi_field)
    h <- if (is.null(grid)) {
      h_knots
    } else {
      t(vapply(seq_len(nrow(h_knots)), function(step) {
        spatial_interpolate(
          where, knots, h_knots[step, ], chain$coi_length[step]
        )
      }, numeric(nrow(where))))
    }
    cor_neutral <- vapply(seq_len(nrow(h_knots)), function(step) {
      stats::cor(h_knots[step, ], oriented[step, ])
    }, numeric(1))
    list(
      lambda = exp(chain$coi_baseline + h),
      length = chain$coi_length,
      scale = chain$coi_scale,
      cor = cor_neutral
    )
  })
  lambda <- do.call(rbind, lapply(pieces, `[[`, "lambda"))
  lengths <- unlist(lapply(pieces, `[[`, "length"))
  scales <- unlist(lapply(pieces, `[[`, "scale"))
  cor_neutral <- unlist(lapply(pieces, `[[`, "cor"))
  length_q <- quant(lengths)
  scale_q <- quant(scales)
  cor_q <- quant(cor_neutral)
  list(
    lambda_mean = colMeans(lambda),
    lambda_lower = apply(lambda, 2, quant)[1, ],
    lambda_upper = apply(lambda, 2, quant)[2, ],
    length_mean = mean(lengths),
    length_lower = length_q[1],
    length_upper = length_q[2],
    scale_mean = mean(scales),
    scale_lower = scale_q[1],
    scale_upper = scale_q[2],
    neutral_correlation_mean = mean(cor_neutral, na.rm = TRUE),
    neutral_correlation_lower = cor_q[1],
    neutral_correlation_upper = cor_q[2],
    coordinates = where
  )
}
