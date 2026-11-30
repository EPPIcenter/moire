# DuckDB SQL implementations of summarize_allele_freqs(), summarize_he(), and
# summarize_ancestral_freqs() on a Parquet run store.

sql_freq_has_missing <- function(con, store, table) {
  freq_sql <- sql_table_relation(con, store, table, columns = "frequency")
  if (is.null(freq_sql)) {
    return(FALSE)
  }
  query <- sprintf(
    paste0(
      'SELECT COUNT(*) FILTER ',
      '(WHERE "frequency" IS NULL OR isnan("frequency")) > 0 AS has_missing\n',
      "FROM (\n%s\n) AS _f"
    ),
    freq_sql
  )
  isTRUE(DBI::dbGetQuery(con, query)$has_missing[[1L]])
}

sql_distinct_loci_relation <- function(con, store) {
  sprintf(
    paste0(
      'SELECT DISTINCT CAST("locus_idx" AS INTEGER) AS "locus_idx", "locus"\n',
      "FROM (\n%s\n) AS _loc"
    ),
    sql_structure_relation(con, store, "loci", columns = c("locus_idx", "locus"))
  )
}

sql_locus_scaffold <- function(con, store, chains, num_populations = NULL,
                               merge_chains = TRUE) {
  parts <- character(0)
  sel <- character(0)
  if (!is.null(num_populations)) {
    parts <- c(
      parts,
      sprintf("range(1, %d) AS _p", as.integer(num_populations) + 1L)
    )
    sel <- c(sel, 'CAST(_p.range AS INTEGER) AS "population"')
  }
  if (!merge_chains) {
    parts <- c(parts, sprintf("(%s) AS _ch", sql_chains_cte(chains)))
    sel <- c(sel, '_ch."chain"')
  }
  loci_idx_sql <- sprintf(
    paste0(
      'SELECT DISTINCT CAST("locus_idx" AS INTEGER) AS "locus_idx"\n',
      "FROM (\n%s\n) AS _loc"
    ),
    sql_structure_relation(con, store, "loci", columns = "locus_idx")
  )
  parts <- c(parts, sprintf("(%s) AS _l", loci_idx_sql))
  sel <- c(sel, '_l."locus_idx"')
  sprintf(
    "SELECT %s\nFROM %s",
    paste(sel, collapse = ", "),
    paste(parts, collapse = "\nCROSS JOIN ")
  )
}

sql_allele_scaffold <- function(con, store, chains, num_populations = NULL,
                                merge_chains = TRUE) {
  parts <- character(0)
  sel <- character(0)
  if (!is.null(num_populations)) {
    parts <- c(
      parts,
      sprintf("range(1, %d) AS _p", as.integer(num_populations) + 1L)
    )
    sel <- c(sel, 'CAST(_p.range AS INTEGER) AS "population"')
  }
  if (!merge_chains) {
    parts <- c(parts, sprintf("(%s) AS _ch", sql_chains_cte(chains)))
    sel <- c(sel, '_ch."chain"')
  }
  alleles_idx_sql <- sprintf(
    paste0(
      'SELECT CAST("locus_idx" AS INTEGER) AS "locus_idx", ',
      'CAST("allele_idx" AS INTEGER) AS "allele_idx"\n',
      "FROM (\n%s\n) AS _la"
    ),
    sql_structure_relation(
      con, store, "loci",
      columns = c("locus_idx", "allele_idx")
    )
  )
  parts <- c(parts, sprintf("(%s) AS _la", alleles_idx_sql))
  sel <- c(sel, '_la."locus_idx"', '_la."allele_idx"')
  sprintf(
    "SELECT %s\nFROM %s",
    paste(sel, collapse = ", "),
    paste(parts, collapse = "\nCROSS JOIN ")
  )
}

sql_empty_freq_relation <- function(con, has_pop = FALSE,
                                    include_allele = TRUE,
                                    value_col = "frequency") {
  cols <- c(
    'CAST(NULL AS INTEGER) AS "chain"',
    if (has_pop) 'CAST(NULL AS INTEGER) AS "population"',
    'CAST(NULL AS INTEGER) AS "locus_idx"',
    if (include_allele) 'CAST(NULL AS INTEGER) AS "allele_idx"',
    sprintf("CAST(NULL AS DOUBLE) AS %s", sql_quote_ident(con, value_col))
  )
  sprintf("SELECT %s WHERE FALSE", paste(cols, collapse = ", "))
}

sql_summarize_freq_table <- function(store, table, by_population,
                                     lower_quantile, upper_quantile,
                                     merge_chains) {
  validate_sql_quantiles(lower_quantile, upper_quantile)
  validate_sql_merge_chains(merge_chains)
  model <- fit_model(store)
  k_pop <- as.integer(model$num_populations)
  has_pop <- isTRUE(by_population) && k_pop > 1L
  if (has_pop) {
    store <- ensure_relabeled(store)
  }

  with_store_sql(store, function(con, store) {
    chains <- store_selected_chains(store)
    perm_tbl <- if (has_pop) sql_register_relabel(con, store, model) else NULL

    if (sql_freq_has_missing(con, store, table)) {
      warning(
        "NA values detected in allele frequency matrix. This may indicate a ",
        "problem with the MCMC chain or there are loci with no diversity. ",
        "NA values will be replaced with 0.",
        call. = FALSE
      )
    }

    req_cols <- c(
      if (has_pop) "population",
      "locus_idx",
      "allele_idx",
      "frequency"
    )
    raw_sql <- sql_table_relation(
      con, store, table,
      columns = req_cols,
      relabel_table = perm_tbl,
      relabel_col = "population"
    )
    if (is.null(raw_sql)) {
      src_sql <- sql_empty_freq_relation(
        con, has_pop = has_pop, include_allele = TRUE, value_col = "frequency"
      )
    } else {
      sel_keys <- c(
        '"chain"',
        if (has_pop) '"population"',
        '"locus_idx"',
        '"allele_idx"'
      )
      # DuckDB coalesce(NaN, 0.0) keeps NaN, so replace NULL and NaN explicitly.
      src_sql <- sprintf(
        paste0(
          "SELECT %s,\n",
          '  CASE WHEN "frequency" IS NULL OR isnan("frequency") ',
          'THEN 0.0 ELSE CAST("frequency" AS DOUBLE) END AS "frequency"\n',
          "FROM (\n%s\n) AS _af"
        ),
        paste(sel_keys, collapse = ", "),
        raw_sql
      )
    }

    # Population outer, chain middle, locus/allele inner matches by_population()
    # wrapping per_chain().
    group_cols <- c(
      if (has_pop) "population",
      if (!merge_chains) "chain",
      "locus_idx",
      "allele_idx"
    )
    scaffold_sql <- sql_allele_scaffold(
      con, store, chains,
      num_populations = if (has_pop) k_pop else NULL,
      merge_chains = merge_chains
    )
    agg_sql <- sql_quantile_mean_query(
      con, src_sql, group_cols, "frequency",
      lower_quantile, upper_quantile,
      scaffold_sql = scaffold_sql,
      order_cols = character(0)
    )
    loci_sql <- sql_structure_relation(
      con, store, "loci",
      columns = c("locus_idx", "locus", "allele_idx", "allele")
    )
    q_ord <- vapply(group_cols, sql_quote_ident, character(1), con = con)
    query <- sprintf(
      paste0(
        'SELECT _agg.*, _l."locus", _l."allele"\n',
        "FROM (\n%s\n) AS _agg\n",
        "INNER JOIN (\n%s\n) AS _l\n",
        '  ON _l."locus_idx" = _agg."locus_idx"\n',
        ' AND _l."allele_idx" = _agg."allele_idx"\n',
        "ORDER BY %s"
      ),
      agg_sql, loci_sql,
      paste(sprintf("_agg.%s", q_ord), collapse = ", ")
    )
    df <- DBI::dbGetQuery(con, query)

    out <- cbind(
      assemble_post_summary(sql_post_matrix(df), "allele_freqs"),
      data.frame(
        locus = as.character(df$locus),
        allele = as.character(df$allele),
        stringsAsFactors = FALSE
      )
    )
    if (!merge_chains) {
      out$chain <- as.integer(df$chain)
    }
    if (has_pop) {
      out$population <- as.integer(df$population)
    }
    rownames(out) <- NULL
    out
  })
}

sql_summarize_allele_freqs <- function(store, lower_quantile, upper_quantile,
                                       merge_chains) {
  sql_summarize_freq_table(
    store,
    table = "allele_frequencies",
    by_population = TRUE,
    lower_quantile = lower_quantile,
    upper_quantile = upper_quantile,
    merge_chains = merge_chains
  )
}

sql_summarize_ancestral_freqs <- function(store, lower_quantile, upper_quantile,
                                          merge_chains) {
  sql_summarize_freq_table(
    store,
    table = "ancestral_frequencies",
    by_population = FALSE,
    lower_quantile = lower_quantile,
    upper_quantile = upper_quantile,
    merge_chains = merge_chains
  )
}

sql_summarize_he <- function(store, lower_quantile, upper_quantile,
                             merge_chains) {
  validate_sql_quantiles(lower_quantile, upper_quantile)
  validate_sql_merge_chains(merge_chains)
  model <- fit_model(store)
  k_pop <- as.integer(model$num_populations)
  has_pop <- k_pop > 1L
  if (has_pop) {
    store <- ensure_relabeled(store)
  }

  with_store_sql(store, function(con, store) {
    chains <- store_selected_chains(store)
    perm_tbl <- if (has_pop) sql_register_relabel(con, store, model) else NULL

    if (sql_freq_has_missing(con, store, "allele_frequencies")) {
      # Exact warning string from calculate_he() (no space after "vector.").
      warning(
        "NA values detected in allele frequency vector.This may indicate a ",
        "problem with the MCMC chain or there are loci with no diversity. ",
        "NA values will be replaced with 0.",
        call. = FALSE
      )
    }

    req_cols <- c(
      "iteration",
      if (has_pop) "population",
      "locus_idx",
      "frequency"
    )
    raw_sql <- sql_table_relation(
      con, store, "allele_frequencies",
      columns = req_cols,
      relabel_table = perm_tbl,
      relabel_col = "population"
    )
    if (is.null(raw_sql)) {
      step_he_sql <- sql_empty_freq_relation(
        con, has_pop = has_pop, include_allele = FALSE, value_col = "he"
      )
    } else {
      step_keys <- c(
        '"chain"',
        '"iteration"',
        if (has_pop) '"population"',
        '"locus_idx"'
      )
      step_key_list <- paste(step_keys, collapse = ", ")
      step_he_sql <- sprintf(
        paste0(
          "SELECT\n",
          "  %s,\n",
          '  1.0 - FSUM(_f * _f ORDER BY _f) AS "he"\n',
          "FROM (\n",
          "  SELECT\n",
          "    %s,\n",
          '    CASE WHEN "frequency" IS NULL OR isnan("frequency") ',
          'THEN 0.0 ELSE CAST("frequency" AS DOUBLE) END AS _f\n',
          "  FROM (\n%s\n  ) AS _af\n",
          ") AS _clean\n",
          "GROUP BY %s"
        ),
        step_key_list, step_key_list, raw_sql, step_key_list
      )
    }

    group_cols <- c(
      if (has_pop) "population",
      if (!merge_chains) "chain",
      "locus_idx"
    )
    scaffold_sql <- sql_locus_scaffold(
      con, store, chains,
      num_populations = if (has_pop) k_pop else NULL,
      merge_chains = merge_chains
    )
    agg_sql <- sql_quantile_mean_query(
      con, step_he_sql, group_cols, "he",
      lower_quantile, upper_quantile,
      scaffold_sql = scaffold_sql,
      order_cols = character(0)
    )
    loci_sql <- sql_distinct_loci_relation(con, store)
    q_ord <- vapply(group_cols, sql_quote_ident, character(1), con = con)
    query <- sprintf(
      paste0(
        'SELECT _agg.*, _l."locus"\n',
        "FROM (\n%s\n) AS _agg\n",
        "INNER JOIN (\n%s\n) AS _l\n",
        '  ON _l."locus_idx" = _agg."locus_idx"\n',
        "ORDER BY %s"
      ),
      agg_sql, loci_sql,
      paste(sprintf("_agg.%s", q_ord), collapse = ", ")
    )
    df <- DBI::dbGetQuery(con, query)

    # Matches summarize_locus_draws(..., "stat", ...): locus first, then
    # post_stat_*, then optional chain, then optional population.
    out <- cbind(
      data.frame(locus = as.character(df$locus), stringsAsFactors = FALSE),
      assemble_post_summary(sql_post_matrix(df), "stat")
    )
    if (!merge_chains) {
      out$chain <- as.integer(df$chain)
    }
    if (has_pop) {
      out$population <- as.integer(df$population)
    }
    rownames(out) <- NULL
    out
  })
}
