# Shared helpers for testing the optional DuckDB SQL summary path against the
# fit_view() R path.

# Temporarily set `options(moire.duckdb = enabled)` and restore the previous
# value when `env` exits (uses base R only; no extra test dependencies).
local_store_sql <- function(enabled, env = parent.frame()) {
  old <- getOption("moire.duckdb")
  options(moire.duckdb = enabled)
  expr <- substitute(options(moire.duckdb = val), list(val = old))
  do.call(base::on.exit, list(expr, add = TRUE), envir = env)
  invisible(old)
}

# Call `f(store, ..., merge_chains = mc)` with DuckDB enabled and disabled and
# assert exact parity in column names, column classes, row count, keys, and
# numeric values (within relative `tol`).
expect_sql_parity <- function(store, f, ..., tol = 1e-12,
                              merge_chains = c(TRUE, FALSE)) {
  fn_label <- paste(deparse(substitute(f)), collapse = "")
  last_sql <- NULL

  for (mc in merge_chains) {
    info_prefix <- sprintf("%s (merge_chains = %s)", fn_label, mc)
    res_sql <- local({
      local_store_sql(TRUE)
      f(store, ..., merge_chains = mc)
    })
    res_r <- local({
      local_store_sql(FALSE)
      f(store, ..., merge_chains = mc)
    })

    expect_s3_class(res_sql, "data.frame")
    expect_s3_class(res_r, "data.frame")
    expect_identical(names(res_sql), names(res_r), info = info_prefix)
    expect_identical(lapply(res_sql, class), lapply(res_r, class),
                     info = info_prefix)
    expect_identical(nrow(res_sql), nrow(res_r), info = info_prefix)

    for (col in names(res_r)) {
      col_info <- sprintf("%s [%s]", info_prefix, col)
      a <- res_sql[[col]]
      b <- res_r[[col]]
      if (is.double(b)) {
        expect_identical(is.na(a), is.na(b), info = col_info)
        expect_identical(is.nan(a), is.nan(b), info = col_info)
        ok <- !is.na(a) & !is.na(b)
        if (any(ok)) {
          av <- a[ok]
          bv <- b[ok]
          scale <- ifelse(bv == 0, 1, abs(bv))
          max_err <- max(abs(av - bv) / scale)
          expect_true(
            max_err <= tol,
            info = sprintf("%s: max relative diff %.3e > %.3e",
                           col_info, max_err, tol)
          )
        }
      } else {
        expect_identical(a, b, info = col_info)
      }
    }
    last_sql <- res_sql
  }

  invisible(last_sql)
}
