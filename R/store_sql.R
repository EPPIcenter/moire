# Optional DuckDB SQL execution engine for Parquet run-store summaries.
# Reads only closed Window files via table_files() (enforcing the stale-file
# guard), promotes FLOAT columns to DOUBLE before aggregation, unpacks
# quantile_cont() to scalar DOUBLE columns, computes thread-deterministic
# two-pass means over finite values, and applies ECR relabelling by join.

# True when `x` is a `moire_store`, the `moire.duckdb` option is enabled, and
# both `duckdb` and `DBI` can be loaded.
use_store_sql <- function(x) {
  inherits(x, "moire_store") &&
    isTRUE(getOption("moire.duckdb", TRUE)) &&
    requireNamespace("duckdb", quietly = TRUE) &&
    requireNamespace("DBI", quietly = TRUE)
}

validate_sql_quantiles <- function(lower_quantile, upper_quantile) {
  if (!is.numeric(lower_quantile) || length(lower_quantile) != 1L ||
      !is.finite(lower_quantile) || lower_quantile < 0 || lower_quantile > 1) {
    stop("`lower_quantile` must be a single finite number in [0, 1]",
         call. = FALSE)
  }
  if (!is.numeric(upper_quantile) || length(upper_quantile) != 1L ||
      !is.finite(upper_quantile) || upper_quantile < 0 || upper_quantile > 1) {
    stop("`upper_quantile` must be a single finite number in [0, 1]",
         call. = FALSE)
  }
  list(lower = as.numeric(lower_quantile), upper = as.numeric(upper_quantile))
}

validate_sql_merge_chains <- function(merge_chains) {
  if (!is.logical(merge_chains) || length(merge_chains) != 1L ||
      is.na(merge_chains)) {
    stop("`merge_chains` must be a single logical value", call. = FALSE)
  }
  merge_chains
}

validate_sql_threads <- function(threads) {
  if (is.null(threads)) {
    return(NULL)
  }
  if (!is.numeric(threads) || length(threads) != 1L || !is.finite(threads) ||
      threads < 1 || threads != floor(threads) ||
      threads > .Machine$integer.max) {
    stop("`options(moire.duckdb_threads)` must be a single positive integer",
         call. = FALSE)
  }
  as.integer(threads)
}

# Run `fn(con, store)` against a fresh in-memory DuckDB connection and always
# disconnect on exit. Resolves draw chains on `store` once before connecting.
with_store_sql <- function(store, fn) {
  require_store_packages()
  threads <- validate_sql_threads(getOption("moire.duckdb_threads"))
  store <- resolve_store_draw_chains(store)

  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

  # DuckDB 1.5.6's common_subplan optimizer can return wrong rows when
  # left-joining two aggregations of the same joined subquery grouped by
  # different keys (e.g. population summaries paired with occupancy).
  DBI::dbExecute(con, "SET disabled_optimizers = 'common_subplan'")
  if (!is.null(threads)) {
    DBI::dbExecute(con, sprintf("SET threads = %d", threads))
  }

  fn(con, store)
}

sql_quote_ident <- function(con, name) {
  as.character(DBI::dbQuoteIdentifier(con, name))
}

sql_quote_files <- function(con, files) {
  quoted <- vapply(
    files,
    function(f) as.character(DBI::dbQuoteString(con, f)),
    character(1)
  )
  paste0("[", paste(quoted, collapse = ", "), "]")
}

# Build a SELECT with one INTEGER column `"chain"` for the selected Run numbers.
sql_chains_cte <- function(chains) {
  chains <- as.integer(chains)
  vals <- paste(sprintf("(%d)", chains), collapse = ", ")
  sprintf('SELECT CAST(c AS INTEGER) AS "chain" FROM (VALUES %s) AS _ch(c)', vals)
}

sql_structure_file <- function(store, name) {
  sub_name <- if (endsWith(name, ".parquet")) name else paste0(name, ".parquet")
  pq <- file.path(store$run_dirs[[1L]], "structure", sub_name)
  if (!file.exists(pq)) {
    stop("Structure table file is missing: ", pq, call. = FALSE)
  }
  pq
}

sql_structure_relation <- function(con, store, name, columns = NULL) {
  pq <- sql_structure_file(store, name)
  proj <- if (is.null(columns)) {
    "*"
  } else {
    paste(vapply(columns, sql_quote_ident, character(1), con = con),
          collapse = ", ")
  }
  sprintf("SELECT %s FROM read_parquet(%s)", proj,
          as.character(DBI::dbQuoteString(con, pq)))
}

# Register persisted or in-memory ECR relabelling permutations as a DuckDB
# view when `K > 1` and labels are not fixed. Returns the registered table name
# or NULL when no relabel join applies.
sql_register_relabel <- function(con, store, model,
                                 table_name = "relabel_perms") {
  k_pop <- as.integer(model$num_populations)
  if (k_pop < 2L || isTRUE(model$fixed_labels)) {
    return(NULL)
  }
  perms_df <- resolve_store_relabel_perms(store, model)
  if (is.null(perms_df) || !nrow(perms_df)) {
    return(NULL)
  }
  duckdb::duckdb_register(con, table_name, perms_df, overwrite = TRUE)
  table_name
}

# Identify FLOAT columns in `table` from the store schema so they are promoted
# to DOUBLE before any aggregate (DuckDB quantile_cont on FLOAT returns FLOAT).
sql_schema_float_columns <- function(store, table) {
  if (is.null(store$analysis) || is.null(store$analysis$model)) {
    return(character(0))
  }
  sch <- store_schema(store$analysis$model, store$analysis$sampler_args)
  tbl_def <- sch[[table]]
  if (is.null(tbl_def)) {
    return(character(0))
  }
  cols <- tbl_def$columns
  names(cols)[vapply(cols, identical, logical(1), PARQUET_FLOAT)]
}

# Build a SQL relation over closed Window files of `table` across the selected
# chains, adding Run number as `"chain"`, casting FLOAT columns to DOUBLE, and
# optionally joining registered relabelling permutations on `relabel_col`.
# Returns NULL if no selected chain has closed files for `table`.
sql_table_relation <- function(con, store, table, columns,
                               phase = "sampling",
                               chains = NULL,
                               cast_double = NULL,
                               relabel_table = NULL,
                               relabel_col = "population") {
  if (is.null(chains)) {
    chains <- store_selected_chains(store)
  }
  chains <- as.integer(chains)

  double_cols <- if (is.null(cast_double)) {
    intersect(columns, sql_schema_float_columns(store, table))
  } else {
    intersect(columns, as.character(cast_double))
  }

  need_relabel <- !is.null(relabel_table) && nzchar(relabel_table) &&
    (relabel_col %in% columns)
  read_cols <- unique(c(columns, if (need_relabel) "iteration"))

  col_exprs <- vapply(read_cols, function(col) {
    qcol <- sql_quote_ident(con, col)
    if (col %in% double_cols) {
      sprintf("CAST(%s AS DOUBLE) AS %s", qcol, qcol)
    } else {
      qcol
    }
  }, character(1))
  proj_sql <- paste(col_exprs, collapse = ", ")

  chain_sqls <- character(0)
  for (c_idx in chains) {
    run_dir <- store$run_dirs[[c_idx]]
    files <- table_files(run_dir, table, phase = phase)
    if (!length(files)) {
      next
    }
    chain_sqls <- c(
      chain_sqls,
      sprintf(
        'SELECT CAST(%d AS INTEGER) AS "chain", %s FROM read_parquet(%s)',
        c_idx, proj_sql, sql_quote_files(con, files)
      )
    )
  }
  if (!length(chain_sqls)) {
    return(NULL)
  }

  union_sql <- paste(chain_sqls, collapse = "\nUNION ALL\n")
  if (!need_relabel) {
    return(union_sql)
  }

  q_rel_tbl <- sql_quote_ident(con, relabel_table)
  q_rel_col <- sql_quote_ident(con, relabel_col)
  outer_cols <- vapply(columns, function(col) {
    qcol <- sql_quote_ident(con, col)
    if (identical(col, relabel_col)) {
      sprintf('CAST(_p."new_pop" AS INTEGER) AS %s', qcol)
    } else {
      sprintf("_raw.%s", qcol)
    }
  }, character(1))

  # R passes INT64 iteration into duckdb_register() as DOUBLE; cast back to
  # BIGINT on the join key so it matches Parquet INT64 exactly.
  sprintf(
    paste0(
      'SELECT _raw."chain", %s\n',
      'FROM (\n%s\n) AS _raw\n',
      'INNER JOIN %s AS _p\n',
      '  ON _p."chain" = _raw."chain"\n',
      ' AND CAST(_p."iteration" AS BIGINT) = _raw."iteration"\n',
      ' AND _p."old_pop" = _raw.%s'
    ),
    paste(outer_cols, collapse = ", "),
    union_sql,
    q_rel_tbl,
    q_rel_col
  )
}

# Build a per-draw sample-and-population relation with columns `"chain"`,
# `"iteration"`, `"sample_idx"`, `"population"`, plus any `extra_cols` from
# `samples`. Applies relabelling when unlabelled K > 1, joins static
# `structure/samples.site_idx` when `fixed_labels = TRUE`, and sets constant 1
# when K = 1.
sql_sample_populations_relation <- function(con, store, model,
                                            extra_cols = character(0),
                                            relabel_table = NULL,
                                            phase = "sampling") {
  k_pop <- as.integer(model$num_populations)
  fixed <- isTRUE(model$fixed_labels)
  base_cols <- unique(c("iteration", "sample_idx", extra_cols))

  if (k_pop > 1L && !fixed) {
    return(sql_table_relation(
      con, store, "samples",
      columns = unique(c(base_cols, "population")),
      phase = phase,
      relabel_table = relabel_table,
      relabel_col = "population"
    ))
  }

  samp_sql <- sql_table_relation(
    con, store, "samples",
    columns = base_cols,
    phase = phase
  )
  if (is.null(samp_sql)) {
    return(NULL)
  }

  q_base <- vapply(base_cols, function(col) {
    sprintf("_s.%s", sql_quote_ident(con, col))
  }, character(1))

  if (k_pop == 1L) {
    return(sprintf(
      'SELECT _s."chain", %s, CAST(1 AS INTEGER) AS "population"\nFROM (\n%s\n) AS _s',
      paste(q_base, collapse = ", "),
      samp_sql
    ))
  }

  struct_sql <- sql_structure_relation(
    con, store, "samples",
    columns = c("sample_idx", "site_idx")
  )
  sprintf(
    paste0(
      'SELECT _s."chain", %s, CAST(_st."site_idx" AS INTEGER) AS "population"\n',
      'FROM (\n%s\n) AS _s\n',
      'INNER JOIN (\n%s\n) AS _st\n',
      '  ON _st."sample_idx" = _s."sample_idx"'
    ),
    paste(q_base, collapse = ", "),
    samp_sql,
    struct_sql
  )
}

# Build a SQL query returning scalar quantiles (`q_lo`, `q_med`, `q_hi`),
# thread-deterministic two-pass mean (`mean_val`), and integer count of finite
# values (`n_finite`) per `group_cols`. Non-finite values (NULL, NaN, Inf) are
# dropped before aggregation. When `scaffold_sql` is supplied, every scaffold
# key is retained via LEFT JOIN with NA stats and `n_finite = 0L`.
sql_quantile_mean_query <- function(con, src_sql, group_cols, value_col,
                                    lower_quantile, upper_quantile,
                                    scaffold_sql = NULL,
                                    order_cols = group_cols) {
  qs <- validate_sql_quantiles(lower_quantile, upper_quantile)
  lo_lit <- sprintf("%.17g", qs$lower)
  hi_lit <- sprintf("%.17g", qs$upper)
  q_val <- sql_quote_ident(con, value_col)

  if (!length(group_cols)) {
    return(sprintf(
      paste0(
        "WITH _src AS (\n%s\n),\n",
        "_fin AS MATERIALIZED (\n",
        "  SELECT CAST(%s AS DOUBLE) AS _val\n",
        "  FROM _src\n",
        "  WHERE isfinite(CAST(%s AS DOUBLE))\n",
        "),\n",
        "_p1 AS (\n",
        "  SELECT\n",
        "    COUNT(_val) AS n_finite,\n",
        "    SUM(_val) / NULLIF(COUNT(_val), 0) AS _m0,\n",
        "    quantile_cont(_val, [%s, 0.5, %s]) AS _q\n",
        "  FROM _fin\n",
        ")\n",
        "SELECT\n",
        "  CAST(ANY_VALUE(_p1._q[1]) AS DOUBLE) AS q_lo,\n",
        "  CAST(ANY_VALUE(_p1._q[2]) AS DOUBLE) AS q_med,\n",
        "  CAST(ANY_VALUE(_p1._q[3]) AS DOUBLE) AS q_hi,\n",
        "  CAST(ANY_VALUE(_p1._m0) + SUM(_fin._val - _p1._m0) / ",
        "NULLIF(ANY_VALUE(_p1.n_finite), 0) AS DOUBLE) AS mean_val,\n",
        "  CAST(ANY_VALUE(_p1.n_finite) AS INTEGER) AS n_finite\n",
        "FROM _p1\n",
        "LEFT JOIN _fin ON TRUE"
      ),
      src_sql, q_val, q_val, lo_lit, hi_lit
    ))
  }

  q_groups <- vapply(group_cols, sql_quote_ident, character(1), con = con)
  grp_list <- paste(q_groups, collapse = ", ")
  fin_grp_list <- paste(sprintf("_fin.%s", q_groups), collapse = ", ")
  fin_p1_on <- paste(sprintf("_fin.%s = _p1.%s", q_groups, q_groups),
                     collapse = " AND ")

  order_clause <- if (length(order_cols)) {
    q_ord <- vapply(order_cols, sql_quote_ident, character(1), con = con)
    prefix <- if (is.null(scaffold_sql)) "" else "_scaf."
    paste0("\nORDER BY ", paste(sprintf("%s%s", prefix, q_ord), collapse = ", "))
  } else {
    ""
  }

  core <- sprintf(
    paste0(
      "WITH _src AS (\n%s\n),\n",
      "_fin AS MATERIALIZED (\n",
      "  SELECT %s, CAST(%s AS DOUBLE) AS _val\n",
      "  FROM _src\n",
      "  WHERE isfinite(CAST(%s AS DOUBLE))\n",
      "),\n",
      "_p1 AS (\n",
      "  SELECT\n",
      "    %s,\n",
      "    COUNT(_val) AS n_finite,\n",
      "    SUM(_val) / NULLIF(COUNT(_val), 0) AS _m0,\n",
      "    quantile_cont(_val, [%s, 0.5, %s]) AS _q\n",
      "  FROM _fin\n",
      "  GROUP BY %s\n",
      "),\n",
      "_p2 AS (\n",
      "  SELECT\n",
      "    %s,\n",
      "    CAST(ANY_VALUE(_p1._q[1]) AS DOUBLE) AS q_lo,\n",
      "    CAST(ANY_VALUE(_p1._q[2]) AS DOUBLE) AS q_med,\n",
      "    CAST(ANY_VALUE(_p1._q[3]) AS DOUBLE) AS q_hi,\n",
      "    CAST(ANY_VALUE(_p1._m0) + SUM(_fin._val - _p1._m0) / ",
      "NULLIF(ANY_VALUE(_p1.n_finite), 0) AS DOUBLE) AS mean_val,\n",
      "    CAST(ANY_VALUE(_p1.n_finite) AS INTEGER) AS n_finite\n",
      "  FROM _fin\n",
      "  INNER JOIN _p1\n",
      "    ON %s\n",
      "  GROUP BY %s\n",
      ")"
    ),
    src_sql, grp_list, q_val, q_val,
    grp_list, lo_lit, hi_lit, grp_list,
    fin_grp_list, fin_p1_on, fin_grp_list
  )

  if (is.null(scaffold_sql)) {
    return(paste0(
      core,
      sprintf(
        "\nSELECT %s, q_lo, q_med, q_hi, mean_val, n_finite\nFROM _p2%s",
        grp_list, order_clause
      )
    ))
  }

  scaf_grp_list <- paste(sprintf("_scaf.%s", q_groups), collapse = ", ")
  scaf_p2_on <- paste(sprintf("_scaf.%s = _p2.%s", q_groups, q_groups),
                      collapse = " AND ")
  paste0(
    core,
    sprintf(
      paste0(
        ",\n_scaf AS (\n%s\n)\n",
        "SELECT\n",
        "  %s,\n",
        "  _p2.q_lo,\n",
        "  _p2.q_med,\n",
        "  _p2.q_hi,\n",
        "  _p2.mean_val,\n",
        "  CAST(COALESCE(_p2.n_finite, 0) AS INTEGER) AS n_finite\n",
        "FROM _scaf\n",
        "LEFT JOIN _p2\n",
        "  ON %s%s"
      ),
      scaffold_sql, scaf_grp_list, scaf_p2_on, order_clause
    )
  )
}

# Build a SQL query returning a thread-deterministic two-pass mean (`mean_val`)
# and integer finite count (`n_finite`) per `group_cols` without quantiles.
sql_two_pass_mean_query <- function(con, src_sql, group_cols, value_col,
                                    scaffold_sql = NULL,
                                    order_cols = group_cols) {
  q_val <- sql_quote_ident(con, value_col)

  if (!length(group_cols)) {
    return(sprintf(
      paste0(
        "WITH _src AS (\n%s\n),\n",
        "_fin AS MATERIALIZED (\n",
        "  SELECT CAST(%s AS DOUBLE) AS _val\n",
        "  FROM _src\n",
        "  WHERE isfinite(CAST(%s AS DOUBLE))\n",
        "),\n",
        "_p1 AS (\n",
        "  SELECT\n",
        "    COUNT(_val) AS n_finite,\n",
        "    SUM(_val) / NULLIF(COUNT(_val), 0) AS _m0\n",
        "  FROM _fin\n",
        ")\n",
        "SELECT\n",
        "  CAST(ANY_VALUE(_p1._m0) + SUM(_fin._val - _p1._m0) / ",
        "NULLIF(ANY_VALUE(_p1.n_finite), 0) AS DOUBLE) AS mean_val,\n",
        "  CAST(ANY_VALUE(_p1.n_finite) AS INTEGER) AS n_finite\n",
        "FROM _p1\n",
        "LEFT JOIN _fin ON TRUE"
      ),
      src_sql, q_val, q_val
    ))
  }

  q_groups <- vapply(group_cols, sql_quote_ident, character(1), con = con)
  grp_list <- paste(q_groups, collapse = ", ")
  fin_grp_list <- paste(sprintf("_fin.%s", q_groups), collapse = ", ")
  fin_p1_on <- paste(sprintf("_fin.%s = _p1.%s", q_groups, q_groups),
                     collapse = " AND ")

  order_clause <- if (length(order_cols)) {
    q_ord <- vapply(order_cols, sql_quote_ident, character(1), con = con)
    prefix <- if (is.null(scaffold_sql)) "" else "_scaf."
    paste0("\nORDER BY ", paste(sprintf("%s%s", prefix, q_ord), collapse = ", "))
  } else {
    ""
  }

  core <- sprintf(
    paste0(
      "WITH _src AS (\n%s\n),\n",
      "_fin AS MATERIALIZED (\n",
      "  SELECT %s, CAST(%s AS DOUBLE) AS _val\n",
      "  FROM _src\n",
      "  WHERE isfinite(CAST(%s AS DOUBLE))\n",
      "),\n",
      "_p1 AS (\n",
      "  SELECT\n",
      "    %s,\n",
      "    COUNT(_val) AS n_finite,\n",
      "    SUM(_val) / NULLIF(COUNT(_val), 0) AS _m0\n",
      "  FROM _fin\n",
      "  GROUP BY %s\n",
      "),\n",
      "_p2 AS (\n",
      "  SELECT\n",
      "    %s,\n",
      "    CAST(ANY_VALUE(_p1._m0) + SUM(_fin._val - _p1._m0) / ",
      "NULLIF(ANY_VALUE(_p1.n_finite), 0) AS DOUBLE) AS mean_val,\n",
      "    CAST(ANY_VALUE(_p1.n_finite) AS INTEGER) AS n_finite\n",
      "  FROM _fin\n",
      "  INNER JOIN _p1\n",
      "    ON %s\n",
      "  GROUP BY %s\n",
      ")"
    ),
    src_sql, grp_list, q_val, q_val,
    grp_list, grp_list,
    fin_grp_list, fin_p1_on, fin_grp_list
  )

  if (is.null(scaffold_sql)) {
    return(paste0(
      core,
      sprintf("\nSELECT %s, mean_val, n_finite\nFROM _p2%s",
              grp_list, order_clause)
    ))
  }

  scaf_grp_list <- paste(sprintf("_scaf.%s", q_groups), collapse = ", ")
  scaf_p2_on <- paste(sprintf("_scaf.%s = _p2.%s", q_groups, q_groups),
                      collapse = " AND ")
  paste0(
    core,
    sprintf(
      paste0(
        ",\n_scaf AS (\n%s\n)\n",
        "SELECT\n",
        "  %s,\n",
        "  _p2.mean_val,\n",
        "  CAST(COALESCE(_p2.n_finite, 0) AS INTEGER) AS n_finite\n",
        "FROM _scaf\n",
        "LEFT JOIN _p2\n",
        "  ON %s%s"
      ),
      scaffold_sql, scaf_grp_list, scaf_p2_on, order_clause
    )
  )
}

# Convert a DuckDB aggregate result data frame (`q_lo`, `q_med`, `q_hi`,
# `mean_val`) to a 4-column double matrix for assemble_post_summary().
sql_post_matrix <- function(df) {
  n <- nrow(df)
  if (n == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = 4L))
  }
  cbind(
    as.numeric(df$q_lo),
    as.numeric(df$q_med),
    as.numeric(df$q_hi),
    as.numeric(df$mean_val)
  )
}
