#!/usr/bin/env Rscript
# Publication figure generator for Paper 1 (MOIRE transmission-simulator study).
#
# Usage:
#   Rscript data-raw/transmission_sim/make_paper1_figures.R <out_dir> <fig_dir>
#
# Reads assembled bundles from <out_dir>/bundles/ (auto-detecting legacy 4-arm
# bundles [none, paper, dcifer_pooled, dcifer_persite] and Option B 5-arm
# bundles [none, paper_bin, paper_cnt, dcifer_pooled, dcifer_persite], across
# any available facility locus panels and optional reactive cell) and writes:
#   - fig2_distance_decay.{pdf,png}
#   - fig3_cutoff_horizon_pooling.{pdf,png}
#   - fig5_coi_ecoi.{pdf,png}
#
# Terminology follows GLOSSARY.md strictly:
#   - relatedness (r_i): within-sample only
#   - shared descent (phi_ij): between-sample
#   - Dcifer's estimate: Dcifer's pairwise output
#   - kin rate: probability two samples are related given pair covariates

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
has_gridExtra <- requireNamespace("gridExtra", quietly = TRUE)
has_ggrepel   <- requireNamespace("ggrepel", quietly = TRUE)
has_ragg      <- requireNamespace("ragg", quietly = TRUE)

if (has_patchwork) {
  suppressPackageStartupMessages(library(patchwork))
} else if (has_gridExtra) {
  suppressPackageStartupMessages(library(gridExtra))
}

# ---- CLI & sourcing ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript data-raw/transmission_sim/make_paper1_figures.R <out_dir> <fig_dir>")
}
out_dir <- args[1L]
fig_dir <- args[2L]
bundle_dir <- file.path(out_dir, "bundles")
if (!dir.exists(bundle_dir)) {
  stop("Bundle directory does not exist: ", bundle_dir)
}
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Locate harness_summary.R relative to this script or working directory
get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", cmd_args, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1L]))) else getwd()
}
script_dir <- get_script_dir()
harness_path <- file.path(script_dir, "harness_summary.R")
if (!file.exists(harness_path)) {
  harness_path <- "data-raw/transmission_sim/harness_summary.R"
}
if (!file.exists(harness_path)) {
  stop("Cannot find harness_summary.R")
}
source(harness_path)

# ---- Palette, labels & Genetics theme ----
ARM_CANONICAL_ORDER <- c(
  "paper_cnt", "paper_bin", "paper",
  "fmodel_cnt", "fmodel_bin",
  "none_cnt", "none",
  "dcifer_pooled", "dcifer_persite"
)

ARM_LABELS <- c(
  paper_cnt      = "MOIRE (site field, counts)",
  paper_bin      = "MOIRE (site field)",
  paper          = "MOIRE (site field)",
  fmodel_cnt     = "MOIRE (F-model, counts)",
  fmodel_bin     = "MOIRE (F-model)",
  none_cnt       = "MOIRE (K = 1, counts)",
  none           = "MOIRE (K = 1)",
  dcifer_pooled  = "Dcifer (pooled)",
  dcifer_persite = "Dcifer (per-site)",
  dcifer_coi     = "Dcifer (getCOI)",
  truth_d20      = "Truth (descent_20 >= 0.30)",
  truth_kin1     = "Truth (1-step kin)",
  truth_coi      = "True COI"
)

# Colorblind-safe Okabe-Ito-based palette:
#   - Site field: blue / sky-blue
#   - F-model:    teal / mint-teal
#   - K = 1:      amber / gold
#   - Dcifer:     vermilion (pooled) / purple (per-site)
ARM_COLORS <- c(
  paper_cnt      = "#0072B2", # deep blue
  paper          = "#0072B2", # deep blue (legacy single site-field arm)
  paper_bin      = "#56B4E9", # sky blue
  fmodel_cnt     = "#009E73", # bluish green / teal
  fmodel_bin     = "#66C2A5", # lighter teal
  none_cnt       = "#CC79A7", # reddish purple / rose
  none           = "#E69F00", # amber / orange
  dcifer_pooled  = "#D55E00", # vermilion
  dcifer_persite = "#6A3D9A", # dark purple
  dcifer_coi     = "#D55E00", # vermilion
  truth_d20      = "#1A1A1A", # near-black
  truth_kin1     = "#595959", # charcoal grey
  truth_coi      = "#1A1A1A"
)

# Fillable shapes (21-25) so every arm has a consistent filled marker (same site / overall)
# and an unambiguous white-filled marker of identical shape (diff site in Fig 3A)
ARM_SHAPES <- c(
  paper_cnt      = 21, # circle
  paper          = 21, # circle
  paper_bin      = 21, # circle
  fmodel_cnt     = 23, # diamond
  fmodel_bin     = 23, # diamond
  none_cnt       = 24, # triangle up
  none           = 24, # triangle up
  dcifer_pooled  = 22, # square
  dcifer_persite = 25, # triangle down
  dcifer_coi     = 22, # square
  truth_d20      = NA,
  truth_kin1     = NA,
  truth_coi      = NA
)

ARM_LINETYPES <- c(
  paper_cnt      = "solid",
  paper          = "solid",
  paper_bin      = "22",
  fmodel_cnt     = "solid",
  fmodel_bin     = "22",
  none_cnt       = "solid",
  none           = "22",
  dcifer_pooled  = "solid",
  dcifer_persite = "solid",
  dcifer_coi     = "solid",
  truth_d20      = "dashed",
  truth_kin1     = "dotted",
  truth_coi      = "dashed"
)

theme_genetics <- function(base_size = 9.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text               = element_text(color = "#1A1A1A"),
      axis.title         = element_text(size = base_size, face = "plain", color = "#1A1A1A"),
      axis.text          = element_text(size = base_size - 1, color = "#333333"),
      axis.line          = element_line(color = "#333333", linewidth = 0.4),
      axis.ticks         = element_line(color = "#333333", linewidth = 0.35),
      axis.ticks.length  = unit(2.5, "pt"),
      panel.grid.major.y = element_line(color = "#EBEBEB", linewidth = 0.3),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      strip.background   = element_rect(fill = "#F4F5F7", color = "#CCCCCC", linewidth = 0.35),
      strip.text         = element_text(size = base_size - 0.5, face = "bold", color = "#1A1A1A",
                                        margin = margin(3.5, 5, 3.5, 5)),
      legend.background  = element_blank(),
      legend.key         = element_blank(),
      legend.key.width   = unit(1.35, "lines"),
      legend.key.height  = unit(0.9, "lines"),
      legend.title       = element_text(size = base_size - 0.5, face = "bold"),
      legend.text        = element_text(size = base_size - 0.8),
      plot.title         = element_text(size = base_size + 0.8, face = "bold", hjust = 0,
                                        margin = margin(b = 2.5)),
      plot.subtitle      = element_text(size = base_size - 1.2, color = "#4A4A4A", hjust = 0,
                                        margin = margin(b = 5)),
      plot.tag           = element_text(size = base_size + 2.5, face = "bold"),
      plot.margin        = margin(5, 7, 5, 5)
    )
}

save_fig <- function(plot_obj, stem, width, height) {
  pdf_path <- file.path(fig_dir, paste0(stem, ".pdf"))
  png_path <- file.path(fig_dir, paste0(stem, ".png"))
  # Standard portable vector PDF (no X11/cairo dependency on headless or macOS)
  ggsave(pdf_path, plot = plot_obj, width = width, height = height, units = "in",
         device = "pdf", useDingbats = FALSE, bg = "white")
  # 300-dpi PNG
  if (has_ragg) {
    ggsave(png_path, plot = plot_obj, width = width, height = height, units = "in",
           dpi = 300, device = ragg::agg_png, bg = "white")
  } else {
    ggsave(png_path, plot = plot_obj, width = width, height = height, units = "in",
           dpi = 300, bg = "white")
  }
  message(sprintf("Saved %s and %s (%.1f x %.1f in)", basename(pdf_path), basename(png_path), width, height))
}

se_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) <= 1L) return(0)
  stats::sd(x) / sqrt(length(x))
}

wilson_ci <- function(k, n, z = 1.96) {
  if (n <= 0L) return(c(lo = NA_real_, hi = NA_real_))
  p <- k / n
  denom <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  half <- (z / denom) * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  c(lo = max(0, center - half), hi = min(1, center + half))
}

# Connected-component size of each pair's d3 >= 0.30 cluster
d3_component_sizes <- function(truth, n_hosts) {
  parent <- seq_len(n_hosts)
  find_root <- function(x) {
    while (parent[x] != x) {
      parent[x] <<- parent[parent[x]]
      x <- parent[x]
    }
    x
  }
  edges <- which(truth$descent_3 >= 0.30)
  for (k in edges) {
    ra <- find_root(truth$i[k])
    rb <- find_root(truth$j[k])
    if (ra != rb) parent[ra] <- rb
  }
  roots <- vapply(seq_len(n_hosts), find_root, integer(1))
  csz <- table(roots)
  as.integer(csz[as.character(roots[truth$i])])
}

rbind_fill <- function(dfs) {
  cols <- unique(unlist(lapply(dfs, names)))
  do.call(rbind, lapply(dfs, function(d) {
    miss <- setdiff(cols, names(d))
    for (m in miss) d[[m]] <- NA
    d[, cols, drop = FALSE]
  }))
}

# ---- Load all assembled bundles ----
bundle_files <- sort(list.files(
  bundle_dir,
  "^paper1_(facility|reactive)_s[0-9]+_l[0-9]+\\.rds$",
  full.names = TRUE
))
if (!length(bundle_files)) {
  stop("No paper1_<scheme>_s<seed>_l<loci>.rds bundles found in ", bundle_dir)
}

parse_bundle_key <- function(f) {
  m <- regmatches(
    basename(f),
    regexec("^paper1_(facility|reactive)_s([0-9]+)_l([0-9]+)\\.rds$", basename(f))
  )[[1L]]
  list(scheme = m[2L], seed = as.integer(m[3L]), loci = as.integer(m[4L]))
}

message(sprintf("Loading %d bundles from %s ...", length(bundle_files), bundle_dir))
bundles <- list()
meta_rows <- list()
for (bf in bundle_files) {
  k <- parse_bundle_key(bf)
  b <- readRDS(bf)
  cell_id <- sprintf("%s_l%03d", k$scheme, k$loci)
  bundles[[cell_id]][[length(bundles[[cell_id]]) + 1L]] <- b
  meta_rows[[length(meta_rows) + 1L]] <- data.frame(
    cell_id = cell_id, scheme = k$scheme, seed = k$seed, loci = k$loci,
    stringsAsFactors = FALSE
  )
}
meta_df <- do.call(rbind, meta_rows)

# Canonical cell ordering: facility ascending L, then reactive ascending L
cell_info <- unique(meta_df[, c("cell_id", "scheme", "loci")])
cell_info <- cell_info[order(
  ifelse(cell_info$scheme == "facility", 1L, 2L),
  cell_info$loci
), ]
cell_info$n_fields <- vapply(cell_info$cell_id, function(cid) length(bundles[[cid]]), integer(1))
cell_info$label <- ifelse(
  cell_info$scheme == "facility",
  sprintf("L = %d loci", cell_info$loci),
  sprintf("Reactive (L = %d)", cell_info$loci)
)
cell_order <- cell_info$cell_id
cell_label_map <- stats::setNames(cell_info$label, cell_info$cell_id)

# Detect available arms across bundles
present_arm_names <- unique(unlist(lapply(bundles, function(bl) names(bl[[1L]]$arms))))
active_arms <- intersect(ARM_CANONICAL_ORDER, present_arm_names)
moire_arms  <- intersect(c("paper_cnt", "paper_bin", "paper", "fmodel_cnt", "fmodel_bin", "none_cnt", "none"), active_arms)
ref_paper_arm <- intersect(c("paper_cnt", "paper_bin", "paper"), active_arms)[1L]
has_v2 <- any(c("paper_cnt", "paper_bin", "fmodel_cnt", "fmodel_bin", "none_cnt") %in% active_arms)

message(sprintf(
  "Detected %s mode | arms: %s | ref arm: %s | cells: %s",
  if (has_v2) "Option B (5-arm)" else "Legacy (4-arm)",
  paste(active_arms, collapse = ", "),
  ref_paper_arm,
  paste(cell_info$label, collapse = ", ")
))

# Pre-normalize arm pairs once per bundle
norm_cache <- lapply(bundles, function(bl) {
  lapply(bl, function(b) {
    tr <- b$truth
    ss <- harness_site_vec(b$sampled)$site[tr$i] == harness_site_vec(b$sampled)$site[tr$j]
    na <- stats::setNames(
      lapply(names(b$arms), function(anm) normalize_arm_pairs(b$arms[[anm]], tr)),
      names(b$arms)
    )
    list(truth = tr, same_site = ss, norm_arms = na, bundle = b)
  })
})

# ==============================================================================
# FIGURE 2: Spatial Kin-Rate Decay & Same-Site vs Different-Site Strip
# ==============================================================================
build_fig2 <- function() {
  dist_short <- c(
    "0 to 2 km"   = "0-2",
    "2 to 5 km"   = "2-5",
    "5 to 10 km"  = "5-10",
    "10 to 20 km" = "10-20",
    "20 to 40 km" = "20-40",
    "over 40 km"  = ">40"
  )
  dist_levels <- unname(dist_short)

  kd_rows <- list()
  for (cid in cell_order) {
    for (idx_f in seq_along(norm_cache[[cid]])) {
      nc <- norm_cache[[cid]][[idx_f]]
      kd <- eval_kin_by_distance(nc$norm_arms, nc$truth, nc$same_site)
      kd$cell_id <- cid
      kd$field_idx <- idx_f
      kd_rows[[length(kd_rows) + 1L]] <- kd
    }
  }
  kd_all <- rbind_fill(kd_rows)

  series_cols <- c(
    stats::setNames(paste0(active_arms, "_nom"), active_arms),
    truth_d20  = "truth_d20_ge30",
    truth_kin1 = "truth_kin1"
  )
  series_order <- names(series_cols)

  long_rows <- list()
  for (cid in cell_order) {
    sub_c <- kd_all[kd_all$cell_id == cid, , drop = FALSE]
    for (bname in unique(sub_c$bin)) {
      sub_b <- sub_c[sub_c$bin == bname, , drop = FALSE]
      for (sk in series_order) {
        col_nm <- series_cols[[sk]]
        if (!(col_nm %in% names(sub_b))) next
        vals <- 100 * as.numeric(sub_b[[col_nm]])
        if (!any(is.finite(vals))) next
        long_rows[[length(long_rows) + 1L]] <- data.frame(
          cell_id = cid,
          cell_label = cell_label_map[[cid]],
          bin = bname,
          series = sk,
          mean_pct = mean(vals, na.rm = TRUE),
          se_pct = se_mean(vals),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  df2 <- do.call(rbind, long_rows)
  df2$series <- factor(df2$series, levels = series_order)

  df_dist <- df2[df2$bin %in% names(dist_short), , drop = FALSE]
  df_dist$dist_bin <- factor(unname(dist_short[df_dist$bin]), levels = dist_levels)

  df_site <- df2[df2$bin %in% c("same site", "diff site"), , drop = FALSE]
  df_site_arms <- df_site[df_site$series %in% active_arms, , drop = FALSE]
  df_site_arms$series <- factor(df_site_arms$series, levels = active_arms)
  df_site_truth <- df_site[df_site$series %in% c("truth_d20", "truth_kin1"), , drop = FALSE]

  # Consistent y-limits across facility rows for direct visual scaling across L
  fac_cells <- cell_info$cell_id[cell_info$scheme == "facility"]
  ymax_dist_fac <- max(df_dist$mean_pct[df_dist$cell_id %in% fac_cells] +
                         df_dist$se_pct[df_dist$cell_id %in% fac_cells], na.rm = TRUE) * 1.08
  ymax_same_fac <- max(df_site$mean_pct[df_site$cell_id %in% fac_cells & df_site$bin == "same site"] +
                         df_site$se_pct[df_site$cell_id %in% fac_cells & df_site$bin == "same site"], na.rm = TRUE) * 1.12
  ymax_diff_fac <- max(df_site$mean_pct[df_site$cell_id %in% fac_cells & df_site$bin == "diff site"] +
                         df_site$se_pct[df_site$cell_id %in% fac_cells & df_site$bin == "diff site"], na.rm = TRUE) * 1.18

  arm_vals_col <- ARM_COLORS[series_order]
  arm_vals_lbl <- ARM_LABELS[series_order]
  arm_vals_shp <- ARM_SHAPES[series_order]
  arm_vals_lt  <- ARM_LINETYPES[series_order]

  row_plots <- list()
  n_cells <- length(cell_order)

  for (r_idx in seq_len(n_cells)) {
    cid <- cell_order[r_idx]
    clbl <- cell_label_map[[cid]]
    is_top <- (r_idx == 1L)
    is_bot <- (r_idx == n_cells)
    is_fac <- cell_info$scheme[cell_info$cell_id == cid] == "facility"

    sub_d <- df_dist[df_dist$cell_id == cid, , drop = FALSE]
    sub_d_arms  <- sub_d[sub_d$series %in% active_arms, , drop = FALSE]
    sub_d_truth <- sub_d[sub_d$series %in% c("truth_d20", "truth_kin1"), , drop = FALSE]

    yl_dist <- if (is_fac) c(0, ymax_dist_fac) else c(0, max(sub_d$mean_pct + sub_d$se_pct, na.rm = TRUE) * 1.08)

    p_dist <- ggplot(sub_d, aes(x = dist_bin, y = mean_pct, group = series,
                                color = series, linetype = series)) +
      geom_line(data = sub_d_truth, linewidth = 0.78, show.legend = is_top) +
      geom_errorbar(
        data = sub_d_arms,
        aes(ymin = pmax(0, mean_pct - se_pct), ymax = mean_pct + se_pct),
        width = 0.14, linewidth = 0.35, alpha = 0.75, show.legend = FALSE
      ) +
      geom_line(data = sub_d_arms, linewidth = 0.72, show.legend = is_top) +
      geom_point(
        data = sub_d_arms,
        aes(shape = series, fill = series),
        size = 2.0, stroke = 0.45, show.legend = is_top
      ) +
      scale_color_manual(values = arm_vals_col, labels = arm_vals_lbl, drop = FALSE, name = NULL,
                         guide = if (is_top) "legend" else "none") +
      scale_fill_manual(values = arm_vals_col, labels = arm_vals_lbl, drop = FALSE, name = NULL,
                        guide = "none") +
      scale_linetype_manual(values = arm_vals_lt, labels = arm_vals_lbl, drop = FALSE, name = NULL,
                            guide = "none") +
      scale_shape_manual(values = arm_vals_shp, labels = arm_vals_lbl, drop = FALSE, name = NULL,
                         na.translate = FALSE, guide = "none") +
      scale_y_continuous(limits = yl_dist, expand = expansion(mult = c(0.02, 0.04))) +
      labs(
        title = if (is_top) "Spatial kin-rate decay by distance" else NULL,
        x = if (is_bot) "Inter-sample distance (km)" else NULL,
        y = sprintf("%s\nKin rate (%%)", clbl)
      ) +
      theme_genetics(9.5) +
      theme(
        plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5),
        axis.title.y = element_text(size = 9, face = "bold", lineheight = 1.05),
        axis.text.x = if (is_bot) element_text(size = 8.5) else element_blank(),
        axis.ticks.x = if (is_bot) element_line() else element_blank()
      )

    if (is_top) {
      p_dist <- p_dist + guides(
        color = guide_legend(
          nrow = if (length(series_order) > 7L) 3L else 2L, byrow = TRUE,
          override.aes = list(
            shape = unname(arm_vals_shp),
            fill = unname(arm_vals_col),
            linetype = unname(arm_vals_lt),
            linewidth = 0.8,
            size = 2.1
          )
        )
      )
    }

    make_site_strip <- function(b_key, title_txt, yl_fac) {
      sa <- df_site_arms[df_site_arms$cell_id == cid & df_site_arms$bin == b_key, , drop = FALSE]
      st <- df_site_truth[df_site_truth$cell_id == cid & df_site_truth$bin == b_key, , drop = FALSE]
      yl <- if (is_fac) c(0, yl_fac) else c(0, max(c(sa$mean_pct + sa$se_pct, st$mean_pct), na.rm = TRUE) * 1.15)
      if (!is.finite(yl[2L]) || yl[2L] <= 0) yl[2L] <- 1

      p_s <- ggplot(sa, aes(x = series, y = mean_pct, color = series, fill = series, shape = series)) +
        geom_hline(
          data = st,
          aes(yintercept = mean_pct, linetype = series, color = series),
          linewidth = 0.65, show.legend = FALSE
        ) +
        geom_errorbar(
          aes(ymin = pmax(0, mean_pct - se_pct), ymax = mean_pct + se_pct),
          width = 0.22, linewidth = 0.4, show.legend = FALSE
        ) +
        geom_point(size = 2.25, stroke = 0.55, show.legend = FALSE) +
        scale_x_discrete(drop = FALSE) +
        scale_color_manual(values = arm_vals_col, drop = FALSE, guide = "none") +
        scale_fill_manual(values = arm_vals_col, drop = FALSE, guide = "none") +
        scale_linetype_manual(values = arm_vals_lt, drop = FALSE, guide = "none") +
        scale_shape_manual(values = arm_vals_shp, drop = FALSE, guide = "none") +
        scale_y_continuous(limits = yl, expand = expansion(mult = c(0.03, 0.05))) +
        labs(
          title = if (is_top) title_txt else NULL,
          x = NULL,
          y = NULL
        ) +
        theme_genetics(9.5) +
        theme(
          plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          plot.margin = margin(5, 5, 5, 3)
        )

      if (b_key == "diff site" && "dcifer_persite" %in% sa$series) {
        p_s <- p_s + annotate(
          "text",
          x = which(levels(sa$series) == "dcifer_persite") + 0.35,
          y = yl[2L] * 0.14,
          label = "uneval.",
          hjust = 1,
          size = 2.25, color = ARM_COLORS[["dcifer_persite"]], fontface = "italic"
        )
      }
      p_s
    }

    p_same <- make_site_strip("same site", "Same site", ymax_same_fac)
    p_diff <- make_site_strip("diff site", "Diff site", ymax_diff_fac)

    if (has_patchwork) {
      row_plots[[r_idx]] <- (p_dist | p_same | p_diff) + plot_layout(widths = c(3.2, 1.05, 1.05))
    } else {
      row_plots[[r_idx]] <- gridExtra::arrangeGrob(p_dist, p_same, p_diff, ncol = 3, widths = c(3.2, 1.05, 1.05))
    }
  }

  if (has_patchwork) {
    fig2 <- wrap_plots(row_plots, ncol = 1) +
      plot_layout(guides = "collect") &
      theme(
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.margin = margin(t = 2, b = 0)
      )
  } else {
    fig2 <- gridExtra::arrangeGrob(grobs = row_plots, ncol = 1)
  }

  fig_h <- max(4.8, 2.2 * n_cells + 0.85)
  save_fig(fig2, "fig2_distance_decay", width = 8.4, height = fig_h)
}

# ==============================================================================
# FIGURE 3: Cutoff Curve (A), Genealogical Horizon Decay (B), Pooling & COI (C)
# ==============================================================================
build_fig3 <- function() {
  fac_rows <- cell_info[cell_info$scheme == "facility", , drop = FALSE]
  if (!nrow(fac_rows)) {
    stop("Figure 3 requires at least one facility cell in ", bundle_dir)
  }
  # Pick highest facility L that has the primary reference arm (paper_cnt if present anywhere, else site-field arm)
  has_ref <- vapply(fac_rows$cell_id, function(c_id) {
    ref_paper_arm %in% names(norm_cache[[c_id]][[1L]]$norm_arms)
  }, logical(1))
  has_sf <- vapply(fac_rows$cell_id, function(c_id) {
    any(c("paper_cnt", "paper_bin", "paper") %in% names(norm_cache[[c_id]][[1L]]$norm_arms))
  }, logical(1))
  cand_rows <- if (any(has_ref)) fac_rows[has_ref, , drop = FALSE] else if (any(has_sf)) fac_rows[has_sf, , drop = FALSE] else fac_rows
  target_row <- cand_rows[which.max(cand_rows$loci), , drop = FALSE]
  cid <- target_row$cell_id
  target_L <- target_row$loci
  n_fields <- target_row$n_fields
  nc_list <- norm_cache[[cid]]
  cell_arms <- intersect(ARM_CANONICAL_ORDER, names(nc_list[[1L]]$norm_arms))
  cell_moire <- intersect(moire_arms, cell_arms)
  cell_ref <- intersect(c("paper_cnt", "paper_bin", "paper", cell_arms), cell_arms)[1L]

  message(sprintf("Building Figure 3 on highest available facility cell with site-field arm: %s (L = %d, %d fields, arms: %s)",
                  cid, target_L, n_fields, paste(cell_arms, collapse = ", ")))

  # ---- Panel A: Within-site vs Between-site Cutoff / Precision-Recall Curve ----
  sweep_cs <- c(0.00, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50,
                0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85)

  tally_scope_rule <- function(get_called_fn, ss_val) {
    tp <- 0L; pos_n <- 0L; fp <- 0L; neg_n <- 0L; n_call <- 0L
    for (nc in nc_list) {
      idx <- which(nc$same_site == ss_val)
      cal <- get_called_fn(nc)[idx]
      cal[is.na(cal)] <- FALSE
      pos <- nc$truth$descent_3[idx] >= 0.30
      neg <- nc$truth$descent_20[idx] == 0
      tp     <- tp + sum(cal & pos)
      pos_n  <- pos_n + sum(pos)
      fp     <- fp + sum(cal & neg)
      neg_n  <- neg_n + sum(neg)
      n_call <- n_call + sum(cal)
    }
    data.frame(
      sens = if (pos_n > 0L) 100 * tp / pos_n else NA_real_,
      fpr  = if (neg_n > 0L) 100 * fp / neg_n else NA_real_,
      fdr  = if (n_call > 0L) 100 * fp / n_call else NA_real_,
      n_call = n_call,
      stringsAsFactors = FALSE
    )
  }

  sweep_rows <- list()
  for (ss_val in c(TRUE, FALSE)) {
    for (cv in sweep_cs) {
      res <- tally_scope_rule(function(nc) {
        dp <- nc$norm_arms$dcifer_pooled
        dp$called_nom & dp$est_descent >= cv
      }, ss_val)
      res$c_val <- cv
      res$scope <- if (ss_val) "Same site" else "Diff site"
      sweep_rows[[length(sweep_rows) + 1L]] <- res
    }
  }
  df_sweep <- do.call(rbind, sweep_rows)
  df_sweep$scope <- factor(df_sweep$scope, levels = c("Same site", "Diff site"))

  pts_rows <- list()
  for (anm in cell_arms) {
    for (ss_val in c(TRUE, FALSE)) {
      if (anm == "dcifer_persite" && !ss_val) next
      res <- tally_scope_rule(function(nc) nc$norm_arms[[anm]]$called_nom, ss_val)
      res$arm <- anm
      res$rule_tag <- "nominal"
      res$scope <- if (ss_val) "Same site" else "Diff site"
      pts_rows[[length(pts_rows) + 1L]] <- res
    }
  }

  # Optional BH r_null = 0.25 and 0.30 points when present
  rnull_rows <- list()
  for (anm in intersect(c("dcifer_pooled", "dcifer_persite"), cell_arms)) {
    for (rn_col in c("called_bh_r25", "called_bh_r30")) {
      has_col <- all(vapply(nc_list, function(nc) {
        a <- nc$norm_arms[[anm]]
        (rn_col %in% names(a)) && !all(is.na(a[[rn_col]]))
      }, logical(1)))
      if (!has_col) next
      rn_lbl <- if (rn_col == "called_bh_r25") "r_null=0.25" else "r_null=0.30"
      for (ss_val in c(TRUE, FALSE)) {
        if (anm == "dcifer_persite" && !ss_val) next
        res <- tally_scope_rule(function(nc) nc$norm_arms[[anm]][[rn_col]], ss_val)
        res$arm <- anm
        res$rule_tag <- rn_lbl
        res$scope <- if (ss_val) "Same site" else "Diff site"
        rnull_rows[[length(rnull_rows) + 1L]] <- res
      }
    }
  }
  df_pts <- do.call(rbind, pts_rows)
  df_pts$arm <- factor(df_pts$arm, levels = cell_arms)
  df_pts$scope <- factor(df_pts$scope, levels = c("Same site", "Diff site"))

  df_conn_arms <- cell_moire
  df_conn <- do.call(rbind, lapply(df_conn_arms, function(anm) {
    s1 <- df_pts[df_pts$arm == anm & df_pts$scope == "Same site", ]
    s2 <- df_pts[df_pts$arm == anm & df_pts$scope == "Diff site", ]
    if (!nrow(s1) || !nrow(s2)) return(NULL)
    data.frame(
      arm = factor(anm, levels = cell_arms),
      x1 = s1$fdr, y1 = s1$sens, x2 = s2$fdr, y2 = s2$sens
    )
  }))

  df_sweep_lbl <- df_sweep[df_sweep$c_val %in% c(0.00, 0.50, 0.75), , drop = FALSE]
  df_pts_same <- df_pts[df_pts$scope == "Same site", , drop = FALSE]
  df_pts_diff <- df_pts[df_pts$scope == "Diff site", , drop = FALSE]

  max_fdr <- max(c(df_sweep$fdr, df_pts$fdr), na.rm = TRUE)
  fdr_breaks <- c(0, 0.5, 1, 2, 5, 10, 20, 30, 40)
  fdr_breaks <- fdr_breaks[fdr_breaks <= max(30, ceiling(max_fdr / 5) * 5)]
  min_sens <- floor(min(c(df_sweep$sens, df_pts$sens), na.rm = TRUE) / 10) * 10
  min_sens <- max(0, min(min_sens, 45))

  pA <- ggplot() +
    geom_path(
      data = df_sweep,
      aes(x = fdr, y = sens, linetype = scope),
      color = ARM_COLORS[["dcifer_pooled"]], linewidth = 0.85, show.legend = FALSE
    ) +
    geom_point(
      data = df_sweep_lbl[df_sweep_lbl$c_val > 0, , drop = FALSE],
      aes(x = fdr, y = sens),
      color = ARM_COLORS[["dcifer_pooled"]],
      fill = ifelse(df_sweep_lbl$scope[df_sweep_lbl$c_val > 0] == "Same site",
                    ARM_COLORS[["dcifer_pooled"]], "white"),
      shape = 22, size = 2.0, stroke = 0.65, show.legend = FALSE
    ) +
    geom_segment(
      data = df_conn,
      aes(x = x1, y = y1, xend = x2, yend = y2, color = arm),
      linetype = "dotted", linewidth = 0.6, alpha = 0.85, show.legend = FALSE
    ) +
    # Same-site points: filled with arm color
    geom_point(
      data = df_pts_same,
      aes(x = fdr, y = sens, color = arm, fill = arm, shape = arm),
      size = 2.9, stroke = 0.75, show.legend = FALSE
    ) +
    # Diff-site points: identical arm shape, white fill with colored outline
    geom_point(
      data = df_pts_diff,
      aes(x = fdr, y = sens, color = arm, shape = arm),
      size = 2.9, fill = "white", stroke = 0.9, show.legend = FALSE
    ) +
    scale_color_manual(values = ARM_COLORS[cell_arms], drop = FALSE, guide = "none") +
    scale_fill_manual(values = ARM_COLORS[cell_arms], drop = FALSE, guide = "none") +
    scale_shape_manual(values = ARM_SHAPES[cell_arms], drop = FALSE, guide = "none") +
    scale_linetype_manual(values = c("Same site" = "solid", "Diff site" = "dashed"), guide = "none") +
    scale_x_continuous(
      trans = "sqrt",
      breaks = fdr_breaks,
      labels = function(x) ifelse(x == 0.5, "0.5", as.character(x)),
      limits = c(0, max(33, max_fdr * 1.12)),
      expand = expansion(mult = c(0.03, 0.04))
    ) +
    scale_y_continuous(
      limits = c(min_sens, 101),
      breaks = seq(40, 100, by = 10),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    labs(
      title = sprintf("Cutoff trade-off (L = %d)", target_L),
      subtitle = "Solid / filled: same site | Dashed / open: diff site",
      x = expression("Empirical FDR (%) on " * descent[20] == 0),
      y = expression("Sensitivity (%) on " * descent[3] >= 0.30)
    ) +
    theme_genetics(9.5)

  # Clean, non-overlapping direct annotations on Dcifer pooled sweep
  lbl_same <- df_sweep_lbl[df_sweep_lbl$scope == "Same site", , drop = FALSE]
  lbl_diff <- df_sweep_lbl[df_sweep_lbl$scope == "Diff site", , drop = FALSE]
  pA <- pA +
    annotate("text", x = lbl_same$fdr[lbl_same$c_val == 0] * 0.96, y = lbl_same$sens[lbl_same$c_val == 0] - 4.8,
             label = "c=0", size = 2.45, color = ARM_COLORS[["dcifer_pooled"]], fontface = "bold") +
    annotate("text", x = lbl_same$fdr[lbl_same$c_val == 0.50] * 0.85, y = lbl_same$sens[lbl_same$c_val == 0.50] + 4.4,
             label = "c=0.50", size = 2.4, color = ARM_COLORS[["dcifer_pooled"]], hjust = 0.5) +
    annotate("text", x = lbl_diff$fdr[lbl_diff$c_val == 0], y = lbl_diff$sens[lbl_diff$c_val == 0] - 5.8,
             label = "c=0\n(diff)", size = 2.3, color = ARM_COLORS[["dcifer_pooled"]], lineheight = 0.9) +
    annotate("text", x = lbl_diff$fdr[lbl_diff$c_val == 0.75] * 1.35, y = lbl_diff$sens[lbl_diff$c_val == 0.75] - 3.2,
             label = "c=0.75", size = 2.3, color = ARM_COLORS[["dcifer_pooled"]], hjust = 0)

  if (length(rnull_rows)) {
    df_rnull <- do.call(rbind, rnull_rows)
    df_rnull$arm <- factor(df_rnull$arm, levels = cell_arms)
    pA <- pA +
      geom_point(
        data = df_rnull,
        aes(x = fdr, y = sens, color = arm),
        shape = 8, size = 2.4, stroke = 0.7, show.legend = FALSE
      )
    if (has_ggrepel) {
      rn_lab <- df_rnull[df_rnull$arm == "dcifer_pooled" & df_rnull$scope == "Same site", , drop = FALSE]
      pA <- pA + ggrepel::geom_text_repel(
        data = rn_lab,
        aes(x = fdr, y = sens, label = rule_tag),
        size = 2.15, color = "#444444", min.segment.length = 0.05,
        nudge_x = 0.12, nudge_y = -2.8, box.padding = 0.25, max.overlaps = 10, show.legend = FALSE
      )
    }
  }

  ref_same <- df_pts_same[df_pts_same$arm == cell_ref, ]
  if (nrow(ref_same)) {
    pA <- pA + annotate(
      "text",
      x = 0.02,
      y = min(97, ref_same$sens + 9.0),
      label = ARM_LABELS[[cell_ref]],
      hjust = 0, size = 2.45, fontface = "bold", color = ARM_COLORS[[cell_ref]]
    )
  }

  # ---- Panel B: Genealogical Horizon Decay ----
  g_levels <- c("1", "2", "3", "5", "10", "20", ">20")
  g_nums   <- c(1, 2, 3, 5, 10, 20, Inf)

  hor_list <- list()
  for (g_idx in seq_along(g_nums)) {
    g_val <- g_nums[g_idx]
    g_lbl <- g_levels[g_idx]
    for (ss_val in c(TRUE, FALSE)) {
      tot_n <- 0L
      sum_d20 <- 0
      arm_sum <- stats::setNames(numeric(length(cell_arms)), cell_arms)
      arm_n   <- stats::setNames(integer(length(cell_arms)), cell_arms)

      for (nc in nc_list) {
        tr <- nc$truth
        fg <- rep(Inf, nrow(tr))
        for (gg in rev(c(1L, 2L, 3L, 5L, 10L, 20L))) {
          cn <- paste0("descent_", gg)
          if (cn %in% names(tr)) fg[tr[[cn]] > 0] <- gg
        }
        idx <- which(fg == g_val & nc$same_site == ss_val)
        if (!length(idx)) next
        tot_n <- tot_n + length(idx)
        sum_d20 <- sum_d20 + sum(tr$descent_20[idx])
        for (anm in cell_arms) {
          a <- nc$norm_arms[[anm]]
          ev <- a$evaluated[idx]
          if (any(ev)) {
            arm_sum[[anm]] <- arm_sum[[anm]] + sum(a$est_descent[idx][ev])
            arm_n[[anm]]   <- arm_n[[anm]] + sum(ev)
          }
        }
      }
      if (tot_n == 0L) next
      scope_lbl <- if (ss_val) "Same site" else "Diff site"
      hor_list[[length(hor_list) + 1L]] <- data.frame(
        first_g = g_lbl, scope = scope_lbl, series = "truth_d20",
        val = sum_d20 / tot_n, stringsAsFactors = FALSE
      )
      for (anm in cell_arms) {
        if (arm_n[[anm]] > 0L) {
          hor_list[[length(hor_list) + 1L]] <- data.frame(
            first_g = g_lbl, scope = scope_lbl, series = anm,
            val = arm_sum[[anm]] / arm_n[[anm]], stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  df_hor <- do.call(rbind, hor_list)
  df_hor$first_g <- factor(df_hor$first_g, levels = g_levels)
  df_hor$scope   <- factor(df_hor$scope, levels = c("Same site", "Diff site"))
  df_hor$series  <- factor(df_hor$series, levels = c(cell_arms, "truth_d20"))

  df_hor_truth <- df_hor[df_hor$series == "truth_d20", , drop = FALSE]
  df_hor_arms  <- df_hor[df_hor$series != "truth_d20", , drop = FALSE]

  pB <- ggplot() +
    geom_line(
      data = df_hor_truth,
      aes(x = first_g, y = val, group = interaction(series, scope), linetype = scope),
      color = "#1A1A1A", linewidth = 0.85, show.legend = FALSE
    ) +
    geom_line(
      data = df_hor_arms,
      aes(x = first_g, y = val, group = interaction(series, scope),
          color = series, linetype = scope),
      linewidth = 0.72, show.legend = FALSE
    ) +
    geom_point(
      data = df_hor_arms[df_hor_arms$scope == "Same site", , drop = FALSE],
      aes(x = first_g, y = val, color = series, fill = series, shape = series),
      size = 1.9, stroke = 0.45, show.legend = FALSE
    ) +
    scale_color_manual(values = ARM_COLORS[cell_arms], drop = FALSE, guide = "none") +
    scale_fill_manual(values = ARM_COLORS[cell_arms], drop = FALSE, guide = "none") +
    scale_shape_manual(values = ARM_SHAPES[cell_arms], drop = FALSE, guide = "none") +
    scale_linetype_manual(values = c("Same site" = "solid", "Diff site" = "dashed"), guide = "none") +
    scale_y_continuous(limits = c(0, 1.0), breaks = seq(0, 1, by = 0.2),
                       expand = expansion(mult = c(0.02, 0.03))) +
    labs(
      title = "Genealogical horizon decay",
      subtitle = "Black: true descent_20 | Solid: same site | Dashed: diff site",
      x = "Latest shared ancestor depth (g, transmission steps)",
      y = "Mean shared descent / Dcifer estimate"
    ) +
    theme_genetics(9.5)

  # ---- Panel C: Matched-FPR Sensitivity by Component Size & Pair max(COI) ----
  strat_rows <- list()
  total_fp_budget <- 0L
  total_neg <- 0L

  for (f_idx in seq_along(nc_list)) {
    nc <- nc_list[[f_idx]]
    tr <- nc$truth
    u_all <- tr$descent_20 == 0
    d3_30 <- tr$descent_3 >= 0.30
    fp_budget <- sum(nc$norm_arms[[cell_ref]]$called_nom & u_all)
    total_fp_budget <- total_fp_budget + fp_budget
    total_neg <- total_neg + sum(u_all)

    csz  <- d3_component_sizes(tr, length(nc$bundle$sample_ids))
    cbin <- ifelse(csz <= 2L, "2", ifelse(csz <= 4L, "3-4", "5+"))
    mcoi <- pmax(tr$coi_1, tr$coi_2)
    mbin <- ifelse(mcoi == 1L, "1", ifelse(mcoi == 2L, "2", "3+"))

    for (anm in cell_arms) {
      a <- nc$norm_arms[[anm]]
      cal <- call_at_fp_budget(a$rank_primary, a$rank_tiebreak, a$evaluated, u_all, fp_budget)$called
      for (gtype in c("cluster", "maxCOI")) {
        vec  <- if (gtype == "cluster") cbin else mbin
        levs <- if (gtype == "cluster") c("2", "3-4", "5+") else c("1", "2", "3+")
        for (lv in levs) {
          idx <- which(d3_30 & vec == lv)
          strat_rows[[length(strat_rows) + 1L]] <- data.frame(
            field_idx = f_idx,
            arm = anm,
            group = gtype,
            stratum = lv,
            called = sum(cal[idx]),
            n = length(idx),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  df_st_raw <- do.call(rbind, strat_rows)

  df_st <- list()
  for (anm in cell_arms) {
    for (gtype in c("cluster", "maxCOI")) {
      levs <- if (gtype == "cluster") c("2", "3-4", "5+") else c("1", "2", "3+")
      for (lv in levs) {
        sub <- df_st_raw[df_st_raw$arm == anm & df_st_raw$group == gtype & df_st_raw$stratum == lv, ]
        k_tot <- sum(sub$called)
        n_tot <- sum(sub$n)
        ci <- wilson_ci(k_tot, n_tot)
        df_st[[length(df_st) + 1L]] <- data.frame(
          arm = anm,
          group = gtype,
          stratum = lv,
          k = k_tot,
          n = n_tot,
          sens = if (n_tot > 0L) 100 * k_tot / n_tot else NA_real_,
          lo = 100 * ci[["lo"]],
          hi = 100 * ci[["hi"]],
          stringsAsFactors = FALSE
        )
      }
    }
  }
  df_st <- do.call(rbind, df_st)
  df_st$arm <- factor(df_st$arm, levels = cell_arms)
  df_st$group_label <- factor(
    ifelse(df_st$group == "cluster",
           "True kin-component size (descent_3 >= 0.30)",
           "Pair max(COI)"),
    levels = c("True kin-component size (descent_3 >= 0.30)", "Pair max(COI)")
  )

  ref_counts <- df_st[df_st$arm == cell_ref, c("group", "stratum", "n")]
  ref_counts$x_lbl <- sprintf("%s\n(n=%s)", ref_counts$stratum, format(ref_counts$n, big.mark = ",", trim = TRUE))
  df_st <- merge(df_st, ref_counts[, c("group", "stratum", "x_lbl")], by = c("group", "stratum"), all.x = TRUE)

  x_order <- c(
    ref_counts$x_lbl[ref_counts$group == "cluster"][match(c("2", "3-4", "5+"), ref_counts$stratum[ref_counts$group == "cluster"])],
    ref_counts$x_lbl[ref_counts$group == "maxCOI"][match(c("1", "2", "3+"), ref_counts$stratum[ref_counts$group == "maxCOI"])]
  )
  df_st$x_lbl <- factor(df_st$x_lbl, levels = x_order)

  matched_fpr_pct <- 100 * total_fp_budget / total_neg
  pd_dodge <- position_dodge(width = 0.24)
  ymin_c <- max(0, floor(min(df_st$lo, na.rm = TRUE) / 10) * 10 - 5)

  pC <- ggplot(df_st, aes(x = x_lbl, y = sens, color = arm, fill = arm, shape = arm, group = arm)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.14, linewidth = 0.4,
                  position = pd_dodge, alpha = 0.75, show.legend = FALSE) +
    geom_line(linewidth = 0.8, position = pd_dodge) +
    geom_point(size = 2.4, stroke = 0.5, position = pd_dodge) +
    facet_wrap(~ group_label, scales = "free_x", nrow = 1) +
    scale_color_manual(values = ARM_COLORS[cell_arms], labels = ARM_LABELS[cell_arms],
                       name = NULL, drop = FALSE) +
    scale_fill_manual(values = ARM_COLORS[cell_arms], labels = ARM_LABELS[cell_arms],
                      name = NULL, drop = FALSE, guide = "none") +
    scale_shape_manual(values = ARM_SHAPES[cell_arms], labels = ARM_LABELS[cell_arms],
                       name = NULL, drop = FALSE, guide = "none") +
    scale_y_continuous(limits = c(ymin_c, 100), breaks = seq(0, 100, by = 10),
                       expand = expansion(mult = c(0.03, 0.04))) +
    labs(
      title = "Multi-sample group pooling and polyclonality at matched FPR",
      subtitle = sprintf("Matched to %s global FP count (%d FPs / %.3f%% FPR across %d fields); bars show 95%% Wilson CI",
                         ARM_LABELS[[cell_ref]], total_fp_budget, matched_fpr_pct, n_fields),
      x = NULL,
      y = expression("Matched-FPR sensitivity (%) on " * descent[3] >= 0.30)
    ) +
    theme_genetics(9.5) +
    guides(
      color = guide_legend(
        nrow = if (length(cell_arms) > 5L) 2L else 1L, byrow = TRUE,
        override.aes = list(
          shape = unname(ARM_SHAPES[cell_arms]),
          fill = unname(ARM_COLORS[cell_arms]),
          linewidth = 0.85,
          size = 2.4
        )
      )
    )

  if (has_patchwork) {
    fig3 <- ((pA | pB) / pC) +
      plot_layout(heights = c(1.08, 0.95), guides = "collect") +
      plot_annotation(tag_levels = "A") &
      theme(
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.margin = margin(t = 2, b = 0)
      )
  } else {
    fig3 <- gridExtra::arrangeGrob(
      gridExtra::arrangeGrob(pA, pB, ncol = 2),
      pC,
      nrow = 2, heights = c(1.08, 0.95)
    )
  }

  save_fig(fig3, "fig3_cutoff_horizon_pooling", width = 9.2, height = 7.4)
}

# ==============================================================================
# FIGURE 5: Within-Host Integer COI Bias (A) and Effective COI (B)
# ==============================================================================
build_fig5 <- function() {
  coi_strata <- c("1", "2", "3", "4+")

  coi_rows  <- list()
  ecoi_rows <- list()

  for (cid in cell_order) {
    for (f_idx in seq_along(bundles[[cid]])) {
      b <- bundles[[cid]][[f_idx]]
      ct <- eval_coi_table(b)
      ct <- ct[ct$true_coi_bin %in% coi_strata, , drop = FALSE]
      ct$cell_id <- cid
      ct$field_idx <- f_idx
      coi_rows[[length(coi_rows) + 1L]] <- ct

      true_coi <- as.numeric(b$true_coi)
      sids <- as.character(b$sample_ids)
      st_vec <- ifelse(true_coi >= 4, "4+", as.character(true_coi))
      for (anm in intersect(moire_arms, names(b$arms))) {
        arm <- b$arms[[anm]]
        if (is.null(arm$effective_coi)) next
        idx_id <- match(sids, as.character(arm$effective_coi$sample_id))
        est <- as.numeric(arm$effective_coi$post_effective_coi_mean[idx_id])
        for (st in coi_strata) {
          idx <- which(st_vec == st)
          if (!length(idx)) next
          ecoi_rows[[length(ecoi_rows) + 1L]] <- data.frame(
            cell_id = cid, field_idx = f_idx, arm = anm,
            true_coi_bin = st,
            truth_coi_mean = mean(true_coi[idx]),
            ecoi_mean = mean(est[idx]),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  df_coi_raw  <- do.call(rbind, coi_rows)
  df_ecoi_raw <- do.call(rbind, ecoi_rows)

  # Check whether dcifer_pooled and dcifer_persite getCOI are identical
  dc_p <- df_coi_raw[df_coi_raw$arm == "dcifer_pooled", ]
  dc_s <- df_coi_raw[df_coi_raw$arm == "dcifer_persite", ]
  dc_same <- (nrow(dc_p) == nrow(dc_s)) && nrow(dc_p) > 0L &&
    max(abs(dc_p$med_bias - dc_s$med_bias), na.rm = TRUE) < 1e-9

  if (dc_same) {
    df_coi_raw <- df_coi_raw[df_coi_raw$arm != "dcifer_persite", , drop = FALSE]
    df_coi_raw$arm[df_coi_raw$arm == "dcifer_pooled"] <- "dcifer_coi"
    coi_arm_levels <- c(moire_arms, "dcifer_coi")
  } else {
    coi_arm_levels <- active_arms
  }

  agg_a <- list()
  for (cid in cell_order) {
    for (anm in coi_arm_levels) {
      for (st in coi_strata) {
        sub <- df_coi_raw[df_coi_raw$cell_id == cid & df_coi_raw$arm == anm & df_coi_raw$true_coi_bin == st, ]
        if (!nrow(sub)) next
        agg_a[[length(agg_a) + 1L]] <- data.frame(
          cell_id = cid,
          cell_label = cell_label_map[[cid]],
          arm = anm,
          true_coi_bin = st,
          bias_mean = mean(sub$med_bias),
          bias_se   = se_mean(sub$med_bias),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  df_a <- do.call(rbind, agg_a)
  df_a$cell_label   <- factor(df_a$cell_label, levels = cell_info$label)
  df_a$true_coi_bin <- factor(df_a$true_coi_bin, levels = coi_strata)

  agg_b <- list()
  agg_b_truth <- list()
  for (cid in cell_order) {
    cell_t_arm <- unique(df_ecoi_raw$arm[df_ecoi_raw$cell_id == cid])[1L]
    for (st in coi_strata) {
      sub_t <- df_ecoi_raw[df_ecoi_raw$cell_id == cid & df_ecoi_raw$arm == cell_t_arm & df_ecoi_raw$true_coi_bin == st, ]
      if (nrow(sub_t)) {
        agg_b_truth[[length(agg_b_truth) + 1L]] <- data.frame(
          cell_id = cid, cell_label = cell_label_map[[cid]],
          arm = "truth_coi", true_coi_bin = st,
          val_mean = mean(sub_t$truth_coi_mean), val_se = 0,
          stringsAsFactors = FALSE
        )
      }
      for (anm in moire_arms) {
        sub <- df_ecoi_raw[df_ecoi_raw$cell_id == cid & df_ecoi_raw$arm == anm & df_ecoi_raw$true_coi_bin == st, ]
        if (!nrow(sub)) next
        agg_b[[length(agg_b) + 1L]] <- data.frame(
          cell_id = cid, cell_label = cell_label_map[[cid]],
          arm = anm, true_coi_bin = st,
          val_mean = mean(sub$ecoi_mean), val_se = se_mean(sub$ecoi_mean),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  df_b <- do.call(rbind, agg_b)
  df_b_truth <- do.call(rbind, agg_b_truth)

  df_a$arm       <- factor(df_a$arm, levels = coi_arm_levels)
  df_b$arm       <- factor(df_b$arm, levels = coi_arm_levels)
  df_b$cell_label       <- factor(df_b$cell_label, levels = cell_info$label)
  df_b_truth$cell_label <- factor(df_b_truth$cell_label, levels = cell_info$label)
  df_b$true_coi_bin       <- factor(df_b$true_coi_bin, levels = coi_strata)
  df_b_truth$true_coi_bin <- factor(df_b_truth$true_coi_bin, levels = coi_strata)

  pd_coi <- position_dodge(width = 0.22)
  n_cols <- length(cell_order)

  # Direct label for True COI dashed line on the first facet of Panel B
  df_b_truth_lbl <- df_b_truth[df_b_truth$cell_id == cell_order[1L] & df_b_truth$true_coi_bin == "3", , drop = FALSE]

  # Emit a single unified method legend from Panel A only (Panel B suppresses all guides)
  p5A <- ggplot(df_a, aes(x = true_coi_bin, y = bias_mean, color = arm, fill = arm, shape = arm, group = arm)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.5) +
    geom_errorbar(aes(ymin = bias_mean - bias_se, ymax = bias_mean + bias_se),
                  width = 0.15, linewidth = 0.4, position = pd_coi, show.legend = FALSE) +
    geom_line(linewidth = 0.75, position = pd_coi) +
    geom_point(size = 2.4, stroke = 0.5, position = pd_coi) +
    facet_wrap(~ cell_label, nrow = 1) +
    scale_color_manual(values = ARM_COLORS[coi_arm_levels], labels = ARM_LABELS[coi_arm_levels],
                       name = NULL, drop = FALSE) +
    scale_fill_manual(values = ARM_COLORS[coi_arm_levels], labels = ARM_LABELS[coi_arm_levels],
                      name = NULL, drop = FALSE, guide = "none") +
    scale_shape_manual(values = ARM_SHAPES[coi_arm_levels], labels = ARM_LABELS[coi_arm_levels],
                       name = NULL, drop = FALSE, na.translate = FALSE, guide = "none") +
    labs(
      title = "Integer COI signed bias (posterior median COI vs Dcifer getCOI)",
      subtitle = "Mean signed bias (+/- SE across replicate fields); 0 indicates unbiased integer COI",
      x = NULL,
      y = "Signed bias (est. - true COI)"
    ) +
    theme_genetics(9.5) +
    guides(
      color = guide_legend(
        nrow = if (length(coi_arm_levels) > 5L) 2L else 1L, byrow = TRUE,
        override.aes = list(
          shape = unname(ARM_SHAPES[coi_arm_levels]),
          fill = unname(ARM_COLORS[coi_arm_levels]),
          linetype = unname(ARM_LINETYPES[coi_arm_levels]),
          linewidth = 0.8,
          size = 2.3
        )
      )
    )

  p5B <- ggplot() +
    geom_line(
      data = df_b_truth,
      aes(x = true_coi_bin, y = val_mean, group = 1),
      color = "#1A1A1A", linetype = "dashed", linewidth = 0.78, show.legend = FALSE
    ) +
    geom_text(
      data = df_b_truth_lbl,
      aes(x = true_coi_bin, y = val_mean + 0.42),
      label = "True COI", color = "#1A1A1A", size = 2.55, fontface = "italic",
      hjust = 0.7, show.legend = FALSE
    ) +
    geom_errorbar(
      data = df_b,
      aes(x = true_coi_bin, ymin = val_mean - val_se, ymax = val_mean + val_se, color = arm, group = arm),
      width = 0.14, linewidth = 0.4, position = pd_coi, show.legend = FALSE
    ) +
    geom_line(
      data = df_b,
      aes(x = true_coi_bin, y = val_mean, color = arm, group = arm),
      linewidth = 0.75, position = pd_coi, show.legend = FALSE
    ) +
    geom_point(
      data = df_b,
      aes(x = true_coi_bin, y = val_mean, color = arm, fill = arm, shape = arm, group = arm),
      size = 2.4, stroke = 0.5, position = pd_coi, show.legend = FALSE
    ) +
    facet_wrap(~ cell_label, nrow = 1) +
    scale_color_manual(values = ARM_COLORS[coi_arm_levels], drop = FALSE, guide = "none") +
    scale_fill_manual(values = ARM_COLORS[coi_arm_levels], drop = FALSE, guide = "none") +
    scale_shape_manual(values = ARM_SHAPES[coi_arm_levels], drop = FALSE, guide = "none") +
    scale_y_continuous(breaks = 1:5, expand = expansion(mult = c(0.05, 0.08))) +
    labs(
      title = expression(bold(paste("Posterior mean effective COI (", bolditalic(e[i]), ") by true COI"))),
      subtitle = expression(paste("Dashed line: mean true COI (upper bound ", italic(e[i]) == italic(m[i]), " at within-sample relatedness ", italic(r[i]) == 0, ")")),
      x = "True COI stratum",
      y = expression("Effective COI (" * italic(e[i]) * ")")
    ) +
    theme_genetics(9.5)

  if (has_patchwork) {
    fig5 <- (p5A / p5B) +
      plot_layout(guides = "collect") +
      plot_annotation(tag_levels = "A") &
      theme(
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.margin = margin(t = 2, b = 0)
      )
  } else {
    fig5 <- gridExtra::arrangeGrob(p5A, p5B, nrow = 2)
  }

  fig_w <- max(7.0, min(11.5, 3.2 * n_cols + 0.8))
  save_fig(fig5, "fig5_coi_ecoi", width = fig_w, height = 6.2)
}

# ---- Run all figure builders ----
build_fig2()
build_fig3()
build_fig5()
message("All Paper 1 figures generated successfully in: ", fig_dir)
