# DuckDB SQL implementations of population-level posterior summaries on a
# Parquet run store: summarize_population_weights(),
# summarize_population_drift(), summarize_population_membership() (and
# summarize_population_assignments() through it), and
# summarize_co_transmission().

sql_membership_scaffold <- function(chains, num_populations, n_samples) {
  sprintf(
    paste0(
      'SELECT\n',
      '  _ch."chain",\n',
      '  CAST(_p.range AS INTEGER) AS "population",\n',
      '  CAST(_s.range AS INTEGER) AS "sample_idx"\n',
      'FROM (%s) AS _ch\n',
      'CROSS JOIN range(1, %d) AS _p\n',
      'CROSS JOIN range(1, %d) AS _s'
    ),
    sql_chains_cte(chains),
    as.integer(num_populations) + 1L,
    as.integer(n_samples) + 1L
  )
}

assemble_membership_matrix <- function(probs, sample_ids) {
  n_samples <- nrow(probs)
  k_pop <- ncol(probs)
  modal_idx <- apply(probs, 1L, which.max)
  data.frame(
    sample_id = rep(sample_ids, times = k_pop),
    population = rep(seq_len(k_pop), each = n_samples),
    post_prob = as.vector(probs),
    modal = as.vector(probs == probs[cbind(seq_along(modal_idx), modal_idx)]),
    stringsAsFactors = FALSE
  )
}

# Build a `(chain, population, <value_col>)` SQL relation from `populations`
# restricted to occupied draws when `num_populations > 1`. For fixed labels,
# `samples.population` is absent on disk and occupancy comes from static
# `structure/samples.site_idx`.
sql_occupied_population_relation <- function(con, store, model, value_col,
                                             perm_tbl = NULL) {
  k_pop <- as.integer(model$num_populations)
  fixed <- isTRUE(model$fixed_labels)
  q_val <- sql_quote_ident(con, value_col)

  if (k_pop == 1L) {
    return(sql_table_relation(
      con, store, "populations",
      columns = c("population", value_col),
      require_files = TRUE
    ))
  }

  if (fixed) {
    pop_sql <- sql_table_relation(
      con, store, "populations",
      columns = c("population", value_col),
      require_files = TRUE
    )
    struct_sql <- sql_structure_relation(
      con, store, "samples",
      columns = "site_idx"
    )
    return(sprintf(
      paste0(
        'SELECT _pop."chain", CAST(_pop."population" AS INTEGER) AS "population", _pop.%s\n',
        'FROM (\n%s\n) AS _pop\n',
        'INNER JOIN (\n',
        '  SELECT DISTINCT CAST("site_idx" AS INTEGER) AS "population"\n',
        '  FROM (\n%s\n  ) AS _st\n',
        ') AS _occ\n',
        '  ON _occ."population" = _pop."population"'
      ),
      q_val, pop_sql, struct_sql
    ))
  }

  pop_sql <- sql_table_relation(
    con, store, "populations",
    columns = c("iteration", "population", value_col),
    relabel_table = perm_tbl,
    relabel_col = "population",
    require_files = TRUE
  )
  samp_pop_sql <- sql_sample_populations_relation(
    con, store, model,
    relabel_table = perm_tbl
  )
  sprintf(
    paste0(
      'SELECT _pop."chain", CAST(_pop."population" AS INTEGER) AS "population", _pop.%s\n',
      'FROM (\n%s\n) AS _pop\n',
      'INNER JOIN (\n',
      '  SELECT DISTINCT "chain", "iteration", CAST("population" AS INTEGER) AS "population"\n',
      '  FROM (\n%s\n  ) AS _sp\n',
      ') AS _occ\n',
      '  ON _occ."chain" = _pop."chain"\n',
      ' AND _occ."iteration" = _pop."iteration"\n',
      ' AND _occ."population" = _pop."population"'
    ),
    q_val, pop_sql, samp_pop_sql
  )
}

sql_run_scalar_summary <- function(con, store, column, prefix,
                                   lower_quantile, upper_quantile,
                                   chains, merge_chains) {
  rs_sql <- sql_table_relation(
    con, store, "run_scalars", columns = column, require_files = TRUE
  )
  if (merge_chains) {
    query <- sql_quantile_mean_query(
      con, rs_sql, character(0), column,
      lower_quantile, upper_quantile
    )
    df <- DBI::dbGetQuery(con, query)
    return(list(
      chains = NULL,
      summary = assemble_post_summary(sql_post_matrix(df), prefix)
    ))
  }
  query <- sql_quantile_mean_query(
    con, rs_sql, "chain", column,
    lower_quantile, upper_quantile,
    scaffold_sql = sql_chains_cte(chains),
    order_cols = "chain"
  )
  df <- DBI::dbGetQuery(con, query)
  list(
    chains = as.integer(df$chain),
    summary = assemble_post_summary(sql_post_matrix(df), prefix)
  )
}

sql_repeat_chain_summary <- function(scalar_res, target_df, merge_chains) {
  idx <- if (merge_chains) {
    rep(1L, nrow(target_df))
  } else {
    match(as.integer(target_df$chain), scalar_res$chains)
  }
  out <- scalar_res$summary[idx, , drop = FALSE]
  rownames(out) <- NULL
  out
}

sql_population_occupancy_query <- function(samp_pop_sql, scaffold_sql,
                                           merge_chains) {
  if (merge_chains) {
    return(sprintf(
      paste0(
        "WITH _sp AS (\n%s\n),\n",
        "_occ_steps AS MATERIALIZED (\n",
        '  SELECT DISTINCT "chain", "iteration", ',
        'CAST("population" AS INTEGER) AS "population"\n',
        "  FROM _sp\n",
        "),\n",
        "_occ AS (\n",
        '  SELECT "population", COUNT(*) AS n_occ\n',
        "  FROM _occ_steps\n",
        '  GROUP BY "population"\n',
        "),\n",
        "_tot AS (\n",
        "  SELECT COUNT(*) AS n_tot\n",
        '  FROM (SELECT DISTINCT "chain", "iteration" FROM _occ_steps) AS _d\n',
        "),\n",
        "_scaf AS (\n%s\n)\n",
        "SELECT\n",
        '  _scaf."population",\n',
        "  CAST(COALESCE(_occ.n_occ, 0) AS DOUBLE) / ",
        "NULLIF(CAST(_tot.n_tot AS DOUBLE), 0.0) AS post_occupied\n",
        "FROM _scaf\n",
        "LEFT JOIN _occ\n",
        '  ON _scaf."population" = _occ."population"\n',
        "CROSS JOIN _tot\n",
        'ORDER BY _scaf."population"'
      ),
      samp_pop_sql, scaffold_sql
    ))
  }

  sprintf(
    paste0(
      "WITH _sp AS (\n%s\n),\n",
      "_occ_steps AS MATERIALIZED (\n",
      '  SELECT DISTINCT "chain", "iteration", ',
      'CAST("population" AS INTEGER) AS "population"\n',
      "  FROM _sp\n",
      "),\n",
      "_occ AS (\n",
      '  SELECT "chain", "population", COUNT(*) AS n_occ\n',
      "  FROM _occ_steps\n",
      '  GROUP BY "chain", "population"\n',
      "),\n",
      "_tot AS (\n",
      '  SELECT "chain", COUNT(*) AS n_tot\n',
      '  FROM (SELECT DISTINCT "chain", "iteration" FROM _occ_steps) AS _d\n',
      '  GROUP BY "chain"\n',
      "),\n",
      "_scaf AS (\n%s\n)\n",
      "SELECT\n",
      '  _scaf."chain",\n',
      '  _scaf."population",\n',
      "  CAST(COALESCE(_occ.n_occ, 0) AS DOUBLE) / ",
      "NULLIF(CAST(_tot.n_tot AS DOUBLE), 0.0) AS post_occupied\n",
      "FROM _scaf\n",
      "LEFT JOIN _occ\n",
      '  ON _scaf."chain" = _occ."chain"\n',
      ' AND _scaf."population" = _occ."population"\n',
      "LEFT JOIN _tot\n",
      '  ON _scaf."chain" = _tot."chain"\n',
      'ORDER BY _scaf."chain", _scaf."population"'
    ),
    samp_pop_sql, scaffold_sql
  )
}

sql_summarize_population_membership <- function(store, merge_chains) {
  validate_sql_merge_chains(merge_chains)
  model <- fit_model(store)
  k_pop <- as.integer(model$num_populations)

  with_store_sql(store, function(con, store) {
    sample_ids <- fit_sample_ids(store)
    n_samples <- length(sample_ids)
    chains <- store_selected_chains(store)

    if (isTRUE(model$fixed_labels)) {
      struct_sql <- sql_structure_relation(
        con, store, "samples",
        columns = c("sample_idx", "site_idx")
      )
      samp_struct <- DBI::dbGetQuery(
        con, paste0(struct_sql, ' ORDER BY "sample_idx"')
      )
      site_idx <- as.integer(samp_struct$site_idx)
      probs <- matrix(0.0, nrow = n_samples, ncol = k_pop)
      probs[cbind(seq_len(n_samples), site_idx)] <- 1.0
      base_df <- assemble_membership_matrix(probs, sample_ids)
      if (merge_chains) {
        rownames(base_df) <- NULL
        return(base_df)
      }
      parts <- lapply(chains, function(c_idx) {
        part <- base_df
        part$chain <- as.integer(c_idx)
        part
      })
      out <- do.call(rbind, parts)
      rownames(out) <- NULL
      return(out)
    }

    perm_tbl <- sql_register_relabel(con, store, model)
    memb_sql <- sql_table_relation(
      con, store, "population_membership",
      columns = c("iteration", "sample_idx", "population", "prob"),
      relabel_table = perm_tbl,
      relabel_col = "population",
      require_files = TRUE
    )
    group_cols <- c("chain", "population", "sample_idx")
    scaf_sql <- sql_membership_scaffold(chains, k_pop, n_samples)
    # Ordered compensated mean per (chain, population, sample_idx) avoids
    # parallel sum-order drift before equal-weight chain averaging in R.
    query <- sql_ordered_mean_query(
      con, memb_sql, group_cols, "prob",
      scaffold_sql = scaf_sql,
      order_cols = group_cols
    )
    df <- DBI::dbGetQuery(con, query)

    stride <- n_samples * k_pop
    chain_mats <- lapply(seq_along(chains), function(i) {
      start <- (i - 1L) * stride + 1L
      vals <- as.numeric(df$mean_val[seq.int(start, start + stride - 1L)])
      matrix(vals, nrow = n_samples, ncol = k_pop)
    })

    if (merge_chains) {
      probs <- Reduce(`+`, chain_mats) / length(chain_mats)
      out <- assemble_membership_matrix(probs, sample_ids)
      rownames(out) <- NULL
      return(out)
    }

    parts <- lapply(seq_along(chains), function(i) {
      part <- assemble_membership_matrix(chain_mats[[i]], sample_ids)
      part$chain <- as.integer(chains[[i]])
      part
    })
    out <- do.call(rbind, parts)
    rownames(out) <- NULL
    out
  })
}

sql_summarize_population_weights <- function(store, lower_quantile,
                                             upper_quantile, merge_chains) {
  validate_sql_quantiles(lower_quantile, upper_quantile)
  validate_sql_merge_chains(merge_chains)
  model <- fit_model(store)
  k_pop <- as.integer(model$num_populations)

  with_store_sql(store, function(con, store) {
    chains <- store_selected_chains(store)

    if (isTRUE(model$fixed_labels)) {
      # Fixed-site stores omit `populations.weight` (and `populations/` itself
      # when site_field is on without population_coi or co_transmission).
      struct_sql <- sql_structure_relation(
        con, store, "samples",
        columns = c("sample_idx", "site_idx")
      )
      samp_struct <- DBI::dbGetQuery(
        con, paste0(struct_sql, ' ORDER BY "sample_idx"')
      )
      site_idx <- as.integer(samp_struct$site_idx)
      counts <- tabulate(site_idx, nbins = k_pop)
      w <- round_to_float32(counts / length(site_idx))
      base_out <- cbind(
        data.frame(population = seq_len(k_pop), stringsAsFactors = FALSE),
        assemble_post_summary(cbind(w, w, w, w), "weight"),
        post_occupied = as.numeric(counts > 0L)
      )
      if (merge_chains) {
        rownames(base_out) <- NULL
        return(base_out)
      }
      parts <- lapply(chains, function(c_idx) {
        part <- base_out
        part$chain <- as.integer(c_idx)
        part
      })
      out <- do.call(rbind, parts)
      rownames(out) <- NULL
      return(out)
    }

    perm_tbl <- sql_register_relabel(con, store, model)
    group_cols <- if (merge_chains) "population" else c("chain", "population")
    scaffold_sql <- sql_population_scaffold(chains, k_pop, merge_chains)

    pop_sql <- sql_table_relation(
      con, store, "populations",
      columns = c("iteration", "population", "weight"),
      relabel_table = perm_tbl,
      relabel_col = "population",
      require_files = TRUE
    )
    w_query <- sql_quantile_mean_query(
      con, pop_sql, group_cols, "weight",
      lower_quantile, upper_quantile,
      scaffold_sql = scaffold_sql,
      order_cols = group_cols
    )
    w_df <- DBI::dbGetQuery(con, w_query)

    samp_pop_sql <- sql_sample_populations_relation(
      con, store, model,
      relabel_table = perm_tbl
    )
    occ_query <- sql_population_occupancy_query(
      samp_pop_sql, scaffold_sql, merge_chains
    )
    occ_df <- DBI::dbGetQuery(con, occ_query)

    out <- cbind(
      data.frame(
        population = as.integer(w_df$population),
        stringsAsFactors = FALSE
      ),
      assemble_post_summary(sql_post_matrix(w_df), "weight"),
      post_occupied = as.numeric(occ_df$post_occupied)
    )
    if (!merge_chains) {
      out$chain <- as.integer(w_df$chain)
    }
    rownames(out) <- NULL
    out
  })
}

sql_summarize_population_drift <- function(store, model, lower_quantile,
                                           upper_quantile, merge_chains) {
  if (isTRUE(model$site_field)) {
    stop("fit does not hold field(s) for its model: population_drift",
         call. = FALSE)
  }
  validate_sql_quantiles(lower_quantile, upper_quantile)
  validate_sql_merge_chains(merge_chains)
  k_pop <- as.integer(model$num_populations)

  with_store_sql(store, function(con, store) {
    chains <- store_selected_chains(store)
    perm_tbl <- sql_register_relabel(con, store, model)
    src_sql <- sql_occupied_population_relation(
      con, store, model, "drift",
      perm_tbl = perm_tbl
    )

    group_cols <- if (merge_chains) "population" else c("chain", "population")
    scaffold_sql <- sql_population_scaffold(chains, k_pop, merge_chains)
    query <- sql_quantile_mean_query(
      con, src_sql, group_cols, "drift",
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
      assemble_post_summary(sql_post_matrix(df), "drift"),
      n_steps_occupied = as.integer(df$n_finite)
    )

    if (isTRUE(model$learned_drift_prior)) {
      mean_res <- sql_run_scalar_summary(
        con, store, "population_drift_mean", "drift_prior_mean",
        lower_quantile, upper_quantile, chains, merge_chains
      )
      conc_res <- sql_run_scalar_summary(
        con, store, "population_drift_concentration",
        "drift_prior_concentration",
        lower_quantile, upper_quantile, chains, merge_chains
      )
      out <- cbind(
        out,
        sql_repeat_chain_summary(mean_res, df, merge_chains),
        sql_repeat_chain_summary(conc_res, df, merge_chains)
      )
    }

    if (!merge_chains) {
      out$chain <- as.integer(df$chain)
    }
    rownames(out) <- NULL
    out
  })
}

sql_summarize_co_transmission <- function(store, model, lower_quantile,
                                          upper_quantile, merge_chains) {
  validate_sql_quantiles(lower_quantile, upper_quantile)
  validate_sql_merge_chains(merge_chains)
  k_pop <- as.integer(model$num_populations)

  with_store_sql(store, function(con, store) {
    chains <- store_selected_chains(store)
    perm_tbl <- sql_register_relabel(con, store, model)
    src_sql <- sql_occupied_population_relation(
      con, store, model, "co_transmission_fraction",
      perm_tbl = perm_tbl
    )

    group_cols <- if (merge_chains) "population" else c("chain", "population")
    scaffold_sql <- sql_population_scaffold(chains, k_pop, merge_chains)
    query <- sql_quantile_mean_query(
      con, src_sql, group_cols, "co_transmission_fraction",
      lower_quantile, upper_quantile,
      scaffold_sql = scaffold_sql,
      order_cols = group_cols
    )
    omega_df <- DBI::dbGetQuery(con, query)

    psi_res <- sql_run_scalar_summary(
      con, store, "co_transmission_duplication", "duplication",
      lower_quantile, upper_quantile, chains, merge_chains
    )

    out <- cbind(
      data.frame(
        population = as.integer(omega_df$population),
        stringsAsFactors = FALSE
      ),
      assemble_post_summary(sql_post_matrix(omega_df), "co_transmission_fraction"),
      sql_repeat_chain_summary(psi_res, omega_df, merge_chains),
      n_steps_occupied = as.integer(omega_df$n_finite)
    )
    if (!merge_chains) {
      out$chain <- as.integer(omega_df$chain)
    }
    rownames(out) <- NULL
    out
  })
}
