# DuckDB SQL implementations of the per-sample posterior summaries and
# summarize_population_coi() on a Parquet run store.

sql_sample_scaffold <- function(chains, n_samples, merge_chains) {
  if (merge_chains) {
    return(sprintf(
      'SELECT CAST(range AS INTEGER) AS "sample_idx" FROM range(1, %d)',
      as.integer(n_samples) + 1L
    ))
  }
  sprintf(
    paste0(
      'SELECT _ch."chain", CAST(_s.range AS INTEGER) AS "sample_idx"\n',
      'FROM (%s) AS _ch\n',
      'CROSS JOIN range(1, %d) AS _s'
    ),
    sql_chains_cte(chains),
    as.integer(n_samples) + 1L
  )
}

sql_population_scaffold <- function(chains, num_populations, merge_chains) {
  if (merge_chains) {
    return(sprintf(
      'SELECT CAST(range AS INTEGER) AS "population" FROM range(1, %d)',
      as.integer(num_populations) + 1L
    ))
  }
  sprintf(
    paste0(
      'SELECT _ch."chain", CAST(_p.range AS INTEGER) AS "population"\n',
      'FROM (%s) AS _ch\n',
      'CROSS JOIN range(1, %d) AS _p'
    ),
    sql_chains_cte(chains),
    as.integer(num_populations) + 1L
  )
}

assemble_sample_sql_result <- function(df, sample_ids, prefix, merge_chains) {
  out <- cbind(
    data.frame(
      sample_id = sample_ids[as.integer(df$sample_idx)],
      stringsAsFactors = FALSE
    ),
    assemble_post_summary(sql_post_matrix(df), prefix)
  )
  if (!merge_chains) {
    out$chain <- as.integer(df$chain)
  }
  rownames(out) <- NULL
  out
}

sql_summarize_sample_column <- function(store, column, prefix,
                                        lower_quantile, upper_quantile,
                                        merge_chains) {
  validate_sql_quantiles(lower_quantile, upper_quantile)
  validate_sql_merge_chains(merge_chains)

  with_store_sql(store, function(con, store) {
    sample_ids <- fit_sample_ids(store)
    n_samples <- length(sample_ids)
    chains <- store_selected_chains(store)
    src_sql <- sql_table_relation(
      con, store, "samples",
      columns = c("sample_idx", column),
      require_files = TRUE
    )
    group_cols <- if (merge_chains) "sample_idx" else c("chain", "sample_idx")
    scaffold_sql <- sql_sample_scaffold(chains, n_samples, merge_chains)
    query <- sql_quantile_mean_query(
      con, src_sql, group_cols, column,
      lower_quantile, upper_quantile,
      scaffold_sql = scaffold_sql,
      order_cols = group_cols
    )
    df <- DBI::dbGetQuery(con, query)
    assemble_sample_sql_result(df, sample_ids, prefix, merge_chains)
  })
}

sql_naive_coi_frame <- function(con, store, naive_offset) {
  if (!is.numeric(naive_offset) || length(naive_offset) != 1L ||
      is.na(naive_offset) || !is.finite(naive_offset) || naive_offset < 1) {
    stop("`naive_offset` must be a single finite number >= 1", call. = FALSE)
  }
  offset_int <- if (naive_offset > .Machine$integer.max) {
    NA_integer_
  } else {
    as.integer(floor(naive_offset))
  }

  obs_path <- as.character(
    DBI::dbQuoteString(con, sql_structure_file(store, "observations"))
  )
  offset_expr <- if (is.na(offset_int)) {
    "CAST(NULL AS DOUBLE)"
  } else {
    sprintf(
      paste0(
        "CAST(MAX(CASE WHEN rn = %d THEN ",
        "CASE WHEN n_alleles > 1 THEN CAST(n_alleles AS DOUBLE) ELSE 1.0 END ",
        "END) AS DOUBLE)"
      ),
      offset_int
    )
  }

  # Sum `present` across all rows (without filtering on `missing`) and rank
  # with ROW_NUMBER() so ties and out-of-range offsets match
  # calculate_naive_coi() and calculate_naive_coi_offset().
  query <- sprintf(
    paste0(
      "WITH _loc_counts AS (\n",
      '  SELECT\n',
      '    CAST("sample_idx" AS INTEGER) AS "sample_idx",\n',
      '    CAST("locus_idx" AS INTEGER) AS "locus_idx",\n',
      '    CAST(SUM(CAST("present" AS INTEGER)) AS INTEGER) AS n_alleles\n',
      "  FROM read_parquet(%s)\n",
      '  GROUP BY "sample_idx", "locus_idx"\n',
      "),\n",
      "_ranked AS (\n",
      "  SELECT\n",
      '    "sample_idx",\n',
      "    n_alleles,\n",
      '    ROW_NUMBER() OVER (PARTITION BY "sample_idx" ORDER BY n_alleles DESC) AS rn\n',
      "  FROM _loc_counts\n",
      ")\n",
      "SELECT\n",
      '  "sample_idx",\n',
      "  CAST(MAX(n_alleles) AS INTEGER) AS naive_coi,\n",
      "  %s AS offset_naive_coi\n",
      "FROM _ranked\n",
      'GROUP BY "sample_idx"\n',
      'ORDER BY "sample_idx"'
    ),
    obs_path, offset_expr
  )
  DBI::dbGetQuery(con, query)
}

sql_summarize_coi <- function(store, lower_quantile, upper_quantile,
                              naive_offset, merge_chains) {
  validate_sql_quantiles(lower_quantile, upper_quantile)
  validate_sql_merge_chains(merge_chains)

  with_store_sql(store, function(con, store) {
    sample_ids <- fit_sample_ids(store)
    n_samples <- length(sample_ids)
    chains <- store_selected_chains(store)

    naive_df <- sql_naive_coi_frame(con, store, naive_offset)
    idx_map <- match(seq_len(n_samples), as.integer(naive_df$sample_idx))
    naive_coi <- as.integer(naive_df$naive_coi)[idx_map]
    offset_naive_coi <- as.numeric(naive_df$offset_naive_coi)[idx_map]

    src_sql <- sql_table_relation(
      con, store, "samples",
      columns = c("sample_idx", "coi"),
      require_files = TRUE
    )
    group_cols <- if (merge_chains) "sample_idx" else c("chain", "sample_idx")
    scaffold_sql <- sql_sample_scaffold(chains, n_samples, merge_chains)
    query <- sql_quantile_mean_query(
      con, src_sql, group_cols, "coi",
      lower_quantile, upper_quantile,
      scaffold_sql = scaffold_sql,
      order_cols = group_cols
    )
    df <- DBI::dbGetQuery(con, query)

    out <- assemble_sample_sql_result(df, sample_ids, "coi", merge_chains)
    out$naive_coi <- as.integer(rep(naive_coi, length.out = nrow(out)))
    out$offset_naive_coi <- as.numeric(
      rep(offset_naive_coi, length.out = nrow(out))
    )
    if (!merge_chains) {
      out <- out[c(setdiff(names(out), "chain"), "chain")]
    }
    rownames(out) <- NULL
    out
  })
}

sql_summarize_effective_coi <- function(store, lower_quantile, upper_quantile,
                                        merge_chains) {
  sql_summarize_sample_column(
    store, "effective_coi", "effective_coi",
    lower_quantile, upper_quantile, merge_chains
  )
}

sql_summarize_epsilon_pos <- function(store, lower_quantile, upper_quantile,
                                      merge_chains) {
  sql_summarize_sample_column(
    store, "eps_pos", "eps_pos",
    lower_quantile, upper_quantile, merge_chains
  )
}

sql_summarize_epsilon_neg <- function(store, lower_quantile, upper_quantile,
                                      merge_chains) {
  sql_summarize_sample_column(
    store, "eps_neg", "eps_neg",
    lower_quantile, upper_quantile, merge_chains
  )
}

# Polyclonal relatedness draws of a clone-sharing store, as
# multi_strain_relatedness() reports them: over all m strains,
# (m - b) r / (m - 1), with b = max(1, clones the sample carries in that
# sweep), since a clone's strain is a lineage of its own (ADR-0014, amended
# 2026-11-29). The `relatedness` column holds r alone. Windows without a
# filled clone slot write no `sample_clones` file, so a sweep with none
# there has b = 1.
sql_clone_strain_relatedness <- function(con, store) {
  samples_sql <- sql_table_relation(
    con, store, "samples",
    columns = c("iteration", "sample_idx", "coi", "relatedness"),
    require_files = TRUE
  )
  clones_sql <- sql_table_relation(
    con, store, "sample_clones",
    columns = c("iteration", "sample_idx", "clone_id")
  )
  if (is.null(clones_sql)) {
    clones_sql <- paste0(
      'SELECT CAST(NULL AS INTEGER) AS "chain", ',
      'CAST(NULL AS INTEGER) AS "iteration", ',
      'CAST(NULL AS INTEGER) AS "sample_idx", ',
      'CAST(NULL AS INTEGER) AS "clone_id" WHERE FALSE'
    )
  }
  sprintf(
    paste0(
      'WITH _c AS (\n',
      '  SELECT "chain", "iteration", "sample_idx", COUNT(*) AS n_clones\n',
      '  FROM (\n%s\n) AS _sc\n',
      '  GROUP BY "chain", "iteration", "sample_idx"\n',
      ')\n',
      'SELECT _r."chain", _r."sample_idx",\n',
      '  (_r."coi" - GREATEST(1, COALESCE(_c.n_clones, 0))) * _r."relatedness"',
      ' / (_r."coi" - 1) AS "relatedness"\n',
      'FROM (\n%s\n) AS _r\n',
      'LEFT JOIN _c ON _c."chain" = _r."chain"',
      ' AND _c."iteration" = _r."iteration"',
      ' AND _c."sample_idx" = _r."sample_idx"\n',
      'WHERE _r."coi" > 1'
    ),
    clones_sql, samples_sql
  )
}

sql_summarize_relatedness <- function(store, model, lower_quantile,
                                      upper_quantile, merge_chains) {
  validate_sql_quantiles(lower_quantile, upper_quantile)
  validate_sql_merge_chains(merge_chains)

  with_store_sql(store, function(con, store) {
    sample_ids <- fit_sample_ids(store)
    n_samples <- length(sample_ids)
    chains <- store_selected_chains(store)
    within_host <- model$within_host

    if (identical(within_host, "independent_strains")) {
      raw_sql <- sql_table_relation(
        con, store, "samples",
        columns = c("sample_idx", "coi"),
        require_files = TRUE
      )
      src_sql <- sprintf(
        paste0(
          'SELECT "chain", "sample_idx", CAST(0.0 AS DOUBLE) AS "relatedness"\n',
          'FROM (\n%s\n) AS _r\n',
          'WHERE "coi" > 1'
        ),
        raw_sql
      )
    } else if (identical(within_host, "co_transmission")) {
      raw_sql <- sql_table_relation(
        con, store, "samples",
        columns = c("sample_idx", "coi", "co_transmitting", "relatedness"),
        require_files = TRUE
      )
      src_sql <- sprintf(
        paste0(
          'SELECT "chain", "sample_idx", "relatedness"\n',
          'FROM (\n%s\n) AS _r\n',
          'WHERE ("coi" + "co_transmitting") > 1'
        ),
        raw_sql
      )
    } else if (isTRUE(model$clone_sharing)) {
      src_sql <- sql_clone_strain_relatedness(con, store)
    } else {
      raw_sql <- sql_table_relation(
        con, store, "samples",
        columns = c("sample_idx", "coi", "relatedness"),
        require_files = TRUE
      )
      src_sql <- sprintf(
        paste0(
          'SELECT "chain", "sample_idx", "relatedness"\n',
          'FROM (\n%s\n) AS _r\n',
          'WHERE "coi" > 1'
        ),
        raw_sql
      )
    }

    group_cols <- if (merge_chains) "sample_idx" else c("chain", "sample_idx")
    scaffold_sql <- sql_sample_scaffold(chains, n_samples, merge_chains)
    query <- sql_quantile_mean_query(
      con, src_sql, group_cols, "relatedness",
      lower_quantile, upper_quantile,
      scaffold_sql = scaffold_sql,
      order_cols = group_cols
    )
    df <- DBI::dbGetQuery(con, query)
    assemble_sample_sql_result(df, sample_ids, "relatedness", merge_chains)
  })
}

sql_summarize_population_coi <- function(store, lower_quantile, upper_quantile,
                                         merge_chains) {
  validate_sql_quantiles(lower_quantile, upper_quantile)
  validate_sql_merge_chains(merge_chains)
  model <- fit_model(store)
  k_pop <- as.integer(model$num_populations)

  with_store_sql(store, function(con, store) {
    chains <- store_selected_chains(store)
    perm_tbl <- sql_register_relabel(con, store, model)
    samp_pop_sql <- sql_sample_populations_relation(
      con, store, model,
      extra_cols = "coi",
      relabel_table = perm_tbl
    )

    # Exact integer SUM("coi") before casting to DOUBLE keeps per-step mean
    # COI bit-identical across DuckDB thread counts.
    step_means_sql <- sprintf(
      paste0(
        'SELECT\n',
        '  "chain",\n',
        '  "iteration",\n',
        '  CAST("population" AS INTEGER) AS "population",\n',
        '  CAST(SUM("coi") AS DOUBLE) / NULLIF(COUNT("coi"), 0) AS step_mean_coi\n',
        'FROM (\n%s\n) AS _sp\n',
        'GROUP BY "chain", "iteration", "population"'
      ),
      samp_pop_sql
    )

    group_cols <- if (merge_chains) "population" else c("chain", "population")
    scaffold_sql <- sql_population_scaffold(chains, k_pop, merge_chains)
    query <- sql_quantile_mean_query(
      con, step_means_sql, group_cols, "step_mean_coi",
      lower_quantile, upper_quantile,
      scaffold_sql = scaffold_sql,
      order_cols = group_cols
    )
    df <- DBI::dbGetQuery(con, query)

    out <- cbind(
      data.frame(
        population = as.integer(df$population),
        stringsAsFactors = FALSE
      ),
      assemble_post_summary(sql_post_matrix(df), "population_coi"),
      n_steps_occupied = as.integer(df$n_finite)
    )
    if (!merge_chains) {
      out$chain <- as.integer(df$chain)
    }
    rownames(out) <- NULL
    out
  })
}
