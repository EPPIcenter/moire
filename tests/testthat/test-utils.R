test_that("loading long form data works", {
  data <- data.frame(
    sample_id = c("S1", "S1", "S1", "S2", "S2", "S3", "S3"),
    locus = c("A", "A", "B", "A", "B", "A", "A"),
    allele = c("1", "2", "1", "1", "2", "3", "1")
  ) |> dplyr::slice_sample(prop = 1)

  res <- moire::load_long_form_data(data)

  expect_equal(res$sample_ids, c("S1", "S2", "S3"))
  expect_equal(res$loci, c("A", "B"))
  expect_equal(res$data[[1]][[1]], c(1, 1, 0), ignore_attr = TRUE)
  expect_equal(res$data[[1]][[2]], c(1, 0, 0), ignore_attr = TRUE)
  expect_equal(res$data[[1]][[3]], c(1, 0, 1), ignore_attr = TRUE)
  expect_equal(sum(res$is_missing), 1)
})

test_that("read counts are carried alongside presence/absence", {
  data <- data.frame(
    sample_id = c("S1", "S1", "S1", "S2", "S3", "S3"),
    locus = c("A", "A", "B", "A", "A", "B"),
    allele = c("1", "2", "1", "1", "2", "2"),
    Reads = c(900, 100, 1000, 50, 5, 900)
  ) |> dplyr::slice_sample(prop = 1)

  res <- moire::load_long_form_data(data)

  # Column found by name, ignoring case
  expect_equal(res$read_counts[[1]][[1]], c(900, 100))
  expect_equal(res$read_counts[[1]][[2]], c(50, 0))
  expect_equal(res$read_counts[[1]][[3]], c(0, 5))
  # A genuinely missing sample-locus carries zeros of the full allele length
  expect_true(res$is_missing[2, 2])
  expect_equal(res$read_counts[[2]][[2]], c(0, 0))
  expect_equal(res$depth, matrix(c(1000, 1000, 50, 0, 5, 900), nrow = 2))
  # counts > 0 is exactly the barcode
  for (l in seq_along(res$data)) {
    for (i in seq_along(res$data[[l]])) {
      expect_equal(
        as.integer(res$read_counts[[l]][[i]] > 0),
        as.integer(res$data[[l]][[i]]), ignore_attr = TRUE
      )
    }
  }
  expect_equal(res$detection_floor$min_reads, 5)
  expect_equal(res$detection_floor$min_fraction, 100 / 1000)

  # Counts do not disturb the presence/absence result
  plain <- moire::load_long_form_data(data[, -4])
  expect_identical(res$data, plain$data)
  expect_identical(res$is_missing, plain$is_missing)
  expect_null(plain$read_counts)
  expect_null(moire::load_long_form_data(data, reads_col = NA)$read_counts)
})

test_that("rows with zero reads are not calls", {
  data <- data.frame(
    sample_id = c("S1", "S1", "S1", "S2", "S2", "S3", "S3", "S4"),
    locus = c("A", "A", "B", "A", "B", "B", "A", "A"),
    allele = c("1", "2", "1", "1", "3", "2", "2", "2"),
    reads = c(900, 0, 1000, 50, 0, 300, 100, 0)
  )
  expect_message(
    res <- moire::load_long_form_data(data, warn_uninformative = FALSE),
    "3 row"
  )
  # S1's allele 2 at A has no reads: not called. Allele 3 at B is seen only
  # with zero reads, so B's allele set does not hold it.
  expect_equal(res$data[[1]][[1]], c(1, 0), ignore_attr = TRUE)
  expect_length(res$data[[2]][[1]], 2)
  # S2's only row at B has no reads: missing there
  expect_true(res$is_missing[2, 2])
  # S4's only row has no reads: it stays, missing everywhere
  expect_equal(res$sample_ids, c("S1", "S2", "S3", "S4"))
  expect_true(all(res$is_missing[, 4]))
  for (l in seq_along(res$data)) {
    for (i in seq_along(res$data[[l]])) {
      expect_equal(
        as.integer(res$read_counts[[l]][[i]] > 0),
        as.integer(res$data[[l]][[i]]), ignore_attr = TRUE
      )
    }
  }
})

test_that("min_depth marks shallow observations missing", {
  data <- data.frame(
    sample_id = c("S1", "S1", "S1", "S2", "S3", "S3"),
    locus = c("A", "A", "B", "A", "A", "B"),
    allele = c("1", "2", "1", "1", "2", "2"),
    reads = c(900, 100, 1000, 50, 5, 900)
  )

  res <- moire::load_long_form_data(data, min_depth = 100)

  expect_equal(res$is_missing, matrix(
    c(FALSE, FALSE, TRUE, TRUE, TRUE, FALSE), nrow = 2
  ))
  # The shallow calls are cleared, not left standing
  expect_equal(res$data[[1]][[2]], c(0, 0), ignore_attr = TRUE)
  expect_equal(res$read_counts[[1]][[3]], c(0, 0))
  # Depth is reported before the threshold is applied
  expect_equal(res$depth[1, 2], 50)
  expect_equal(res$detection_floor$min_depth, 100)

  expect_error(
    moire::load_long_form_data(data[, -4], min_depth = 100),
    "requires read counts"
  )
  expect_error(
    moire::load_long_form_data(data, reads_col = "nope"), "not found"
  )
})

test_that("loading delimited data works", {
  data <- data.frame(
    sample_id = c("S1", "S2", "S3"),
    A = c("1;2", "1", "1;3"),
    B = c(NA, "1", "2;3")
  )

  res <- moire::load_delimited_data(data)

  expect_equal(res$sample_ids, c("S1", "S2", "S3"))
  expect_equal(res$loci, c("A", "B"))
  expect_equal(res$data[[1]][[1]], c(1, 1, 0), ignore_attr = TRUE)
  expect_equal(res$data[[1]][[2]], c(1, 0, 0), ignore_attr = TRUE)
  expect_equal(res$data[[1]][[3]], c(1, 0, 1), ignore_attr = TRUE)
  expect_equal(sum(res$is_missing), 1)
})

test_that("as_long_form_data round-trips presence/absence and counts", {
  set.seed(3)
  sim <- moire::simulate_data(
    coi_rate = 2, num_samples = 6,
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    locus_freq_alphas = replicate(4, rep(1, 5), simplify = FALSE),
    missingness = 0.05
  )
  long <- moire::as_long_form_data(sim)
  expect_equal(names(long), c("sample_id", "locus", "allele"))
  loaded <- moire::load_long_form_data(long, warn_uninformative = FALSE)
  back <- moire::as_long_form_data(loaded)
  key <- c("sample_id", "locus", "allele")
  expect_equal(
    unname(as.matrix(long[order(long$sample_id, long$locus, long$allele), key])),
    unname(as.matrix(back[order(back$sample_id, back$locus, back$allele), key]))
  )

  counted <- moire::simulate_data(
    coi_rate = 2, num_samples = 5,
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    locus_freq_alphas = replicate(3, rep(1, 4), simplify = FALSE),
    within_host_evenness = 0.8, read_depth = c(200, 400)
  )
  clong <- moire::as_long_form_data(counted)
  expect_equal(names(clong), c("sample_id", "locus", "allele", "reads"))
  expect_true(all(clong$reads > 0))
  cloaded <- moire::load_long_form_data(clong, warn_uninformative = FALSE)
  expect_equal(cloaded$sample_ids, counted$sample_ids)
})

test_that("as_delimited_data round-trips and rejects counts", {
  set.seed(4)
  sim <- moire::simulate_data(
    coi_rate = 2, num_samples = 5,
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    locus_freq_alphas = replicate(3, rep(1, 4), simplify = FALSE),
    missingness = 0.1
  )
  wide <- moire::as_delimited_data(sim)
  expect_equal(wide$sample_id, sim$sample_ids)
  expect_equal(names(wide)[-1], sim$loci)
  loaded <- moire::load_delimited_data(wide, warn_uninformative = FALSE)
  expect_equal(loaded$sample_ids, sim$sample_ids)

  counted <- moire::simulate_data(
    coi_rate = 2, num_samples = 3,
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    locus_freq_alphas = replicate(2, rep(1, 3), simplify = FALSE),
    within_host_evenness = 1
  )
  expect_error(moire::as_delimited_data(counted), "presence/absence")
})

test_that("load_delimited_data() passes warn_uninformative on", {
  df <- data.frame(
    sample_id = c("S1", "S2", "S3"),
    L1 = c("A;B", "A", "B"),
    L2 = c("A", "A", "A")
  )
  expect_message(moire::load_delimited_data(df), "Uninformative")
  expect_no_message(moire::load_delimited_data(df, warn_uninformative = FALSE))
})

test_that("plot_chain_swaps() places each chain's swaps on its own ladder", {
  chain <- function(ladder) {
    list(coi = list(1), temp_gradient = ladder, swap_acceptances = c(5, 5))
  }
  fit <- fake_fit(
    list(chain(c(1, 0.5, 0)), chain(c(1, 0.2, 0))),
    samples_per_chain = 20
  )
  plots <- moire::plot_chain_swaps(fit)
  expect_equal(plots[[1]]$data$temp, c(0.75, 0.25))
  expect_equal(plots[[2]]$data$temp, c(0.6, 0.1))
})

test_that("mean_coi still works in the simulators, with a deprecation warning", {
  set.seed(1)
  new <- moire::simulate_sample_coi(50, coi_rate = 2)
  set.seed(1)
  expect_warning(old <- moire::simulate_sample_coi(50, mean_coi = 2), "coi_rate")
  expect_equal(old, new)
  expect_warning(
    moire::simulate_data(
      mean_coi = 2, num_samples = 3, epsilon_pos = 0, epsilon_neg = 0,
      locus_freq_alphas = list(c(1, 1))
    ),
    "coi_rate"
  )
})
