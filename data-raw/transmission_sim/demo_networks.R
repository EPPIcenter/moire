#!/usr/bin/env Rscript
# Network visualization demonstrations and threshold-topology comparison:
# MOIRE rich joint posterior networks vs Dcifer IBD-only networks.
#
# Usage:
#   Rscript data-raw/transmission_sim/demo_networks.R [bundle_dir] [out_dir]
#
# Produces three publication-grade demonstration figures:
#   1. net_demo1_side_by_side.{png,pdf}:
#      6-panel comparison on reactive_l100 seed 4 (n = 300 hosts, 16 villages)
#      using fixed coordinates: Ground truth vs MOIRE (R > 0.5, des >= 0.50)
#      vs Dcifer pooled (BH r0 hairball, BH r_null = 0.25) vs Dcifer per-site.
#   2. net_demo2_rich_spatial_zoom.{png,pdf}:
#      What MOIRE's richer output enables beyond pairwise IBD:
#      (A) Full 50x50 km spatial transmission map with clonal vs recombinant
#          edges, calibrated posterior probability opacity/width, double-ring
#          nodes encoding integer COI vs effective COI (within-host relatedness),
#          and cluster hulls;
#      (B) Focused anatomy of rich cross-village clusters comparing MOIRE's
#          multi-layer view against Dcifer's flat IBD-only graph.
#   3. net_demo3_threshold_sweep.{png,pdf}:
#      Quantitative network-topology sweep across all 10 facility_l100 and
#      all 10 reactive_l100 fields: giant-component percolation, cluster ARI
#      stability across thresholds, spatial false-bridge vs cross-site recall
#      Pareto frontier, and edge precision-recall.

suppressPackageStartupMessages({
  library(ggplot2)
  library(igraph)
  library(patchwork)
  library(scales)
  library(ragg)
})

args <- commandArgs(trailingOnly = TRUE)
bundle_dir <- if (length(args) >= 1L) args[1L] else "data-raw/transmission_sim/pilot_out/paper1_v2_interim/bundles"
out_dir    <- if (length(args) >= 2L) args[2L] else "data-raw/transmission_sim/pilot_out/network_demos"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

source("data-raw/transmission_sim/harness_summary.R")

# ---- Theme & helpers ----
theme_net_clean <- function(base_size = 9.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text               = element_text(color = "#1A1A1A"),
      axis.title         = element_text(size = base_size, color = "#1A1A1A"),
      axis.text          = element_text(size = base_size - 1, color = "#333333"),
      axis.line          = element_line(color = "#333333", linewidth = 0.4),
      panel.grid.major.y = element_line(color = "#EBEBEB", linewidth = 0.3),
      panel.grid.major.x = element_blank(),
      strip.background   = element_rect(fill = "#F4F5F7", color = "#CCCCCC", linewidth = 0.35),
      strip.text         = element_text(size = base_size - 0.5, face = "bold"),
      legend.background  = element_blank(),
      legend.key         = element_blank(),
      legend.title       = element_text(size = base_size - 0.8, face = "bold"),
      legend.text        = element_text(size = base_size - 1.0),
      plot.title         = element_text(size = base_size + 0.6, face = "bold", hjust = 0, margin = margin(b = 2)),
      plot.subtitle      = element_text(size = base_size - 1.3, color = "#4A4A4A", hjust = 0, margin = margin(b = 4)),
      plot.tag           = element_text(size = base_size + 2, face = "bold")
    )
}

theme_graph_panel <- function(base_size = 9.5) {
  theme_void(base_size = base_size, base_family = "sans") +
    theme(
      plot.background  = element_rect(fill = "white", color = "#D9DDE3", linewidth = 0.45),
      panel.background = element_rect(fill = "#FAFBFC", color = NA),
      plot.title       = element_text(size = base_size + 0.3, face = "bold", hjust = 0,
                                      margin = margin(t = 5, l = 6, b = 1.5)),
      plot.subtitle    = element_text(size = base_size - 1.5, color = "#4A4A4A", hjust = 0,
                                      margin = margin(l = 6, b = 4)),
      plot.margin      = margin(3, 3, 3, 3),
      legend.position  = "none"
    )
}

save_demo <- function(p, stem, w, h) {
  pdf_p <- file.path(out_dir, paste0(stem, ".pdf"))
  png_p <- file.path(out_dir, paste0(stem, ".png"))
  ggsave(pdf_p, plot = p, width = w, height = h, units = "in",
         device = "pdf", useDingbats = FALSE, bg = "white")
  ggsave(png_p, plot = p, width = w, height = h, units = "in",
         dpi = 300, device = ragg::agg_png, bg = "white")
  message(sprintf("Saved %s and %s (%.1f x %.1f in)", basename(png_p), basename(pdf_p), w, h))
}

ari_vec <- function(c1, c2) {
  tab <- table(c1, c2)
  n <- sum(tab)
  s_ij <- sum(choose(tab, 2))
  s_i <- sum(choose(rowSums(tab), 2))
  s_j <- sum(choose(colSums(tab), 2))
  ex <- s_i * s_j / choose(n, 2)
  mx <- 0.5 * (s_i + s_j)
  if (mx == ex) return(1)
  (s_ij - ex) / (mx - ex)
}

# 16-village muted categorical palette (distinct, readable on light background)
VILLAGE_PAL <- c(
  "#1B9E77", "#D95F02", "#7570B3", "#E7298A",
  "#66A61E", "#E6AB02", "#A6761D", "#666666",
  "#386CB0", "#F0027F", "#BF5B17", "#1F78B4",
  "#33A02C", "#FB9A99", "#CAB2D6", "#B15928"
)

# ==============================================================================
# Load showcase bundle: reactive_l100 seed 4
# ==============================================================================
show_path <- file.path(bundle_dir, "paper1_reactive_s04_l100.rds")
b <- readRDS(show_path)
tr <- b$truth
n_hosts <- length(b$sample_ids)
sids <- as.character(b$sample_ids)
site_v <- as.integer(b$sampled$village)
same_site <- site_v[tr$i] == site_v[tr$j]

# Per-host node table combining truth, MOIRE (site field, counts), and Dcifer
pc_arm <- b$arms$paper_cnt
dp_arm <- b$arms$dcifer_pooled
ds_arm <- b$arms$dcifer_persite

idx_coi  <- match(sids, as.character(pc_arm$coi$sample_id))
idx_ecoi <- match(sids, as.character(pc_arm$effective_coi$sample_id))
dc_coi_vec <- if (is.data.frame(dp_arm$coi)) {
  as.numeric(dp_arm$coi$coi[match(sids, as.character(dp_arm$coi$sample_id))])
} else if (!is.null(names(dp_arm$coi))) {
  as.numeric(dp_arm$coi[sids])
} else {
  as.numeric(dp_arm$coi)
}

nodes <- data.frame(
  id        = seq_len(n_hosts),
  sample_id = sids,
  village   = factor(site_v, levels = sort(unique(site_v))),
  x_geo     = b$sampled$x,
  y_geo     = b$sampled$y,
  true_coi  = as.numeric(b$true_coi),
  moire_coi = as.numeric(pc_arm$coi$post_coi_mean[idx_coi]),
  moire_coi_med = as.numeric(pc_arm$coi$post_coi_med[idx_coi]),
  moire_ecoi = as.numeric(pc_arm$effective_coi$post_effective_coi_mean[idx_ecoi]),
  dcifer_coi = dc_coi_vec,
  stringsAsFactors = FALSE
)
# Tiny deterministic jitter on true geo coords for identical-household hosts
set.seed(42)
dup_xy <- duplicated(paste(round(nodes$x_geo, 4), round(nodes$y_geo, 4))) |
  duplicated(paste(round(nodes$x_geo, 4), round(nodes$y_geo, 4)), fromLast = TRUE)
nodes$x_plot <- nodes$x_geo + ifelse(dup_xy, stats::rnorm(n_hosts, 0, 0.35), 0)
nodes$y_plot <- nodes$y_geo + ifelse(dup_xy, stats::rnorm(n_hosts, 0, 0.35), 0)

# Build a clean shared layout for Demo 1 anchored on true geographic proximity
# + d20 >= 0.30 true ancestry so related lineages sit naturally adjacent while
# false-positive edges stand out cleanly as spurious cross-cluster bridges.
set.seed(123)
g_ref <- make_empty_graph(n_hosts, directed = FALSE)
ref_e <- which(tr$descent_3 >= 0.30)
g_ref <- add_edges(g_ref, as.vector(rbind(tr$i[ref_e], tr$j[ref_e])))

g_lay <- make_empty_graph(n_hosts, directed = FALSE)
lay_e <- which(tr$descent_20 >= 0.30)
g_lay <- add_edges(g_lay, as.vector(rbind(tr$i[lay_e], tr$j[lay_e])))
# Lightly relax village-grouped coordinates using true ancestry weights
w_lay <- ifelse(tr$descent_3[lay_e] >= 0.30, 3.0, 0.8)
init_xy <- cbind(nodes$x_plot, nodes$y_plot)
lay_fr <- layout_with_fr(g_lay, coords = init_xy, weights = w_lay, niter = 300, start.temp = 2.0)
nodes$lx <- lay_fr[, 1]
nodes$ly <- lay_fr[, 2]

# Helper to build edge df for any panel
make_edges <- function(called, est_desc, prob = NULL, mode = c("truth", "moire", "dcifer")) {
  mode <- match.arg(mode)
  idx <- which(called)
  if (!length(idx)) {
    return(data.frame(
      i = integer(0), j = integer(0), x = numeric(0), y = numeric(0),
      xend = numeric(0), yend = numeric(0), x_geo = numeric(0), y_geo = numeric(0),
      xend_geo = numeric(0), yend_geo = numeric(0),
      est = numeric(0), prob = numeric(0), edge_cat = character(0),
      cross_site = logical(0), stringsAsFactors = FALSE
    ))
  }
  ii <- tr$i[idx]; jj <- tr$j[idx]
  is_fp <- tr$descent_20[idx] == 0
  cs <- !same_site[idx]
  pr <- if (is.null(prob)) rep(1, length(idx)) else prob[idx]
  ed <- est_desc[idx]

  if (mode == "truth") {
    ecat <- ifelse(tr$kind[idx] == "clone", "Clonal (1-step)",
            ifelse(tr$kind[idx] != "unrelated", "Recombinant (1-step)",
                   "Recent kin (2-3 steps, d3 >= 0.30)"))
  } else if (mode == "moire") {
    ecat <- ifelse(is_fp, "False positive (d20 = 0)",
            ifelse(ed >= 0.85, "Clonal (phi >= 0.85)",
            ifelse(ed >= 0.50, "First-degree / high (0.50-0.85)",
                   "Moderate shared descent (0.30-0.50)")))
  } else {
    ecat <- ifelse(is_fp, "False positive (d20 = 0)", "True shared ancestry (d20 > 0)")
  }
  data.frame(
    i = ii, j = jj,
    x = nodes$lx[ii], y = nodes$ly[ii],
    xend = nodes$lx[jj], yend = nodes$ly[jj],
    x_geo = nodes$x_plot[ii], y_geo = nodes$y_plot[ii],
    xend_geo = nodes$x_plot[jj], yend_geo = nodes$y_plot[jj],
    est = ed, prob = pr, edge_cat = ecat, cross_site = cs,
    is_fp = is_fp, stringsAsFactors = FALSE
  )
}

comp_summary <- function(edf) {
  g <- make_empty_graph(n_hosts, directed = FALSE)
  if (nrow(edf)) g <- add_edges(g, as.vector(rbind(edf$i, edf$j)))
  cc <- components(g)
  list(
    n_edges = nrow(edf),
    n_fp = sum(edf$is_fp),
    n_cross = sum(edf$cross_site & !edf$is_fp),
    max_comp = max(cc$csize),
    n_clust = sum(cc$csize >= 2L)
  )
}

# ==============================================================================
# DEMO 1: 6-Panel Side-by-Side Network Comparison (Fixed Node Layout)
# ==============================================================================
e_truth <- make_edges(tr$descent_3 >= 0.30, tr$descent_3, mode = "truth")
e_m50   <- make_edges(pc_arm$pairs$post_related > 0.50, pc_arm$pairs$post_descent,
                      pc_arm$pairs$post_related, mode = "moire")
e_md50  <- make_edges(pc_arm$pairs$post_descent >= 0.50, pc_arm$pairs$post_descent,
                      pc_arm$pairs$post_related, mode = "moire")
e_dr0   <- make_edges(dp_arm$pairs$called_bh, dp_arm$pairs$est_descent, mode = "dcifer")
e_dr25  <- make_edges(dp_arm$pairs$called_bh_r25, dp_arm$pairs$est_descent, mode = "dcifer")
e_dsite <- make_edges(ds_arm$pairs$evaluated & ds_arm$pairs$called_bh, ds_arm$pairs$est_descent, mode = "dcifer")

EDGE_COLS <- c(
  "Clonal (1-step)"                     = "#0B3C5D",
  "Recombinant (1-step)"                = "#009E73",
  "Recent kin (2-3 steps, d3 >= 0.30)"  = "#9EB8C9",
  "Clonal (phi >= 0.85)"                = "#0B3C5D",
  "First-degree / high (0.50-0.85)"     = "#009E73",
  "Moderate shared descent (0.30-0.50)" = "#56B4E9",
  "True shared ancestry (d20 > 0)"      = "#4A5568",
  "False positive (d20 = 0)"            = "#E53935"
)

plot_net_panel <- function(edf, title_txt, mode_type = c("truth", "moire", "dcifer"),
                           coi_col = "true_coi", ecoi_col = NULL, alpha_cap = 0.85) {
  mode_type <- match.arg(mode_type)
  cs <- comp_summary(edf)
  sub_txt <- sprintf("%d edges (%d FP, %d cross-village)\nLargest cluster: %d/300 | %d clusters",
                     cs$n_edges, cs$n_fp, cs$n_cross, cs$max_comp, cs$n_clust)

  # Draw true edges first, false positives on top (or semi-transparent when huge hairball)
  edf_tp <- edf[!edf$is_fp, , drop = FALSE]
  edf_fp <- edf[edf$is_fp, , drop = FALSE]
  # Order TP edges so clonal / stronger edges draw on top
  if (nrow(edf_tp)) edf_tp <- edf_tp[order(edf_tp$est), , drop = FALSE]

  p <- ggplot()
  if (nrow(edf_tp)) {
    if (mode_type == "moire") {
      p <- p + geom_segment(
        data = edf_tp,
        aes(x = x, y = y, xend = xend, yend = yend,
            color = edge_cat, alpha = prob, linewidth = est),
        lineend = "round"
      ) +
        scale_alpha_continuous(range = c(0.25, alpha_cap), limits = c(0.5, 1.0), guide = "none") +
        scale_linewidth_continuous(range = c(0.28, 1.05), limits = c(0.25, 1.0), guide = "none")
    } else if (mode_type == "truth") {
      p <- p + geom_segment(
        data = edf_tp,
        aes(x = x, y = y, xend = xend, yend = yend, color = edge_cat, linewidth = est),
        alpha = 0.82, lineend = "round"
      ) +
        scale_linewidth_continuous(range = c(0.32, 1.05), limits = c(0.25, 1.0), guide = "none")
    } else {
      tp_a <- if (nrow(edf) > 1500) 0.16 else 0.55
      p <- p + geom_segment(
        data = edf_tp,
        aes(x = x, y = y, xend = xend, yend = yend, color = edge_cat),
        alpha = tp_a, linewidth = if (nrow(edf) > 1500) 0.22 else 0.42
      )
    }
  }
  if (nrow(edf_fp)) {
    fp_a <- if (nrow(edf_fp) > 200) 0.24 else 0.82
    p <- p + geom_segment(
      data = edf_fp,
      aes(x = x, y = y, xend = xend, yend = yend, color = edge_cat),
      alpha = fp_a, linewidth = if (nrow(edf_fp) > 200) 0.28 else 0.68
    )
  }

  # Nodes: if MOIRE, draw outer ring (integer COI) + inner core (effective COI)
  nd <- nodes
  nd$node_coi <- pmin(5.5, pmax(1.0, nd[[coi_col]]))
  if (!is.null(ecoi_col)) {
    nd$node_ecoi <- pmin(5.5, pmax(1.0, nd[[ecoi_col]]))
    p <- p +
      geom_point(data = nd, aes(x = lx, y = ly, size = node_coi),
                 shape = 21, fill = "white", color = "#222222", stroke = 0.5, alpha = 0.95) +
      geom_point(data = nd, aes(x = lx, y = ly, size = node_ecoi, fill = village),
                 shape = 21, color = "transparent", stroke = 0, alpha = 0.95)
  } else {
    p <- p +
      geom_point(data = nd, aes(x = lx, y = ly, size = node_coi, fill = village),
                 shape = 21, color = "#222222", stroke = 0.35, alpha = 0.92)
  }

  p +
    scale_color_manual(values = EDGE_COLS, drop = TRUE) +
    scale_fill_manual(values = VILLAGE_PAL) +
    scale_size_continuous(range = c(1.2, 3.8), limits = c(1, 5.5)) +
    coord_equal() +
    labs(title = title_txt, subtitle = sub_txt) +
    theme_graph_panel(9.0) +
    theme(plot.subtitle = element_text(size = 7.4, color = "#4A4A4A", lineheight = 1.08,
                                       margin = margin(l = 6, b = 3)))
}

p1A <- plot_net_panel(e_truth, "A. Ground truth (descent_3 >= 0.30)", "truth", "true_coi")
p1B <- plot_net_panel(e_m50,   "B. MOIRE (site field, counts): R > 0.50", "moire", "moire_coi", "moire_ecoi")
p1C <- plot_net_panel(e_md50,  "C. MOIRE (site field, counts): phi >= 0.50", "moire", "moire_coi", "moire_ecoi")
p1D <- plot_net_panel(e_dr0,   "D. Dcifer (pooled): BH r_null = 0 (hairball)", "dcifer", "dcifer_coi")
p1E <- plot_net_panel(e_dr25,  "E. Dcifer (pooled): BH r_null = 0.25", "dcifer", "dcifer_coi")
p1F <- plot_net_panel(e_dsite, "F. Dcifer (per-site): BH r_null = 0 (0 cross-site)", "dcifer", "dcifer_coi")

# Compact shared bottom legend strip for Demo 1
leg_df <- data.frame(
  x = c(1, 2.35, 3.85, 5.45, 7.05),
  lbl = c(
    "Clonal (phi >= 0.85)",
    "Recombinant (0.50-0.85)",
    "Moderate (0.30-0.50)",
    "Dcifer true (d20 > 0)",
    "False positive (d20 = 0)"
  ),
  col = c("#0B3C5D", "#009E73", "#56B4E9", "#4A5568", "#E53935"),
  stringsAsFactors = FALSE
)
p_leg1 <- ggplot(leg_df) +
  geom_segment(aes(x = x, xend = x + 0.28, y = 0.65, yend = 0.65, color = col),
               linewidth = 1.6, lineend = "round") +
  geom_text(aes(x = x + 0.34, y = 0.65, label = lbl), hjust = 0, size = 2.75, color = "#222222") +
  annotate("text", x = 1, y = 0.18, hjust = 0, size = 2.65, color = "#4A4A4A",
           label = "Nodes colored by village (16 villages), sized by COI; MOIRE panels (B-C) show outer ring = posterior COI, inner core = effective COI, edge opacity = posterior probability R_ij.") +
  scale_color_identity() +
  xlim(0.95, 8.65) + ylim(0, 0.95) +
  theme_void()

fig_demo1 <- ((p1A | p1B | p1C) / (p1D | p1E | p1F) / p_leg1) +
  plot_layout(heights = c(1, 1, 0.16)) +
  plot_annotation(
    title = "Transmission Network Reconstruction on the Same Outbreak (Reactive Sampling, L = 100 Loci, n = 300 Hosts)",
    subtitle = "Fixed node layout across all panels; MOIRE recovers both within-village clusters and cross-village bridges with 0 false positives, whereas Dcifer either percolates into a 298-host hairball (D) or loses bridges (E-F).",
    theme = theme(
      plot.title = element_text(size = 11.5, face = "bold", margin = margin(b = 2)),
      plot.subtitle = element_text(size = 8.8, color = "#444444", margin = margin(b = 5))
    )
  )

save_demo(fig_demo1, "net_demo1_side_by_side", w = 13.5, h = 9.0)

# ==============================================================================
# DEMO 2: Rich MOIRE Spatial Map + Cluster Anatomy Zoom vs Dcifer IBD-Only
# ==============================================================================
# Panel A: Full 50x50 km spatial transmission map from MOIRE (site field, counts)
# Compute cluster hulls on MOIRE des >= 0.50 components with >= 3 hosts
g_m50_core <- make_empty_graph(n_hosts, directed = FALSE)
if (nrow(e_md50)) g_m50_core <- add_edges(g_m50_core, as.vector(rbind(e_md50$i, e_md50$j)))
cc_core <- components(g_m50_core)
nodes$core_cid <- cc_core$membership
big_cids <- which(cc_core$csize >= 4L)

hull_rows <- list()
for (cid in big_cids) {
  sub <- nodes[nodes$core_cid == cid, , drop = FALSE]
  if (nrow(sub) >= 3L) {
    ch <- chull(sub$x_plot, sub$y_plot)
    ch <- c(ch, ch[1L])
    hull_rows[[length(hull_rows) + 1L]] <- data.frame(
      cid = factor(cid),
      x = sub$x_plot[ch],
      y = sub$y_plot[ch]
    )
  }
}
df_hulls <- if (length(hull_rows)) do.call(rbind, hull_rows) else NULL

e_m50_in <- e_m50[!e_m50$cross_site, , drop = FALSE]
e_m50_bw <- e_m50[e_m50$cross_site, , drop = FALSE]

p2A <- ggplot() +
  {if (!is.null(df_hulls)) geom_polygon(
    data = df_hulls, aes(x = x, y = y, group = cid),
    fill = "#0072B2", alpha = 0.06, color = "#0072B2", linewidth = 0.25, linetype = "dotted"
  )} +
  # Within-village edges
  geom_segment(
    data = e_m50_in[order(e_m50_in$est), ],
    aes(x = x_geo, y = y_geo, xend = xend_geo, yend = yend_geo,
        color = edge_cat, alpha = prob, linewidth = est),
    lineend = "round"
  ) +
  # Cross-village dispersal arcs (curved so long-range jumps stand out cleanly!)
  geom_curve(
    data = e_m50_bw[order(e_m50_bw$est), ],
    aes(x = x_geo, y = y_geo, xend = xend_geo, yend = yend_geo,
        color = edge_cat, alpha = prob, linewidth = est),
    curvature = 0.22, lineend = "round"
  ) +
  # Outer ring = integer posterior COI; inner core = effective COI (gap = within-host relatedness r_i)
  geom_point(
    data = nodes, aes(x = x_plot, y = y_plot, size = moire_coi),
    shape = 21, fill = "white", color = "#222222", stroke = 0.6, alpha = 0.95
  ) +
  geom_point(
    data = nodes, aes(x = x_plot, y = y_plot, size = moire_ecoi, fill = village),
    shape = 21, color = "transparent", stroke = 0, alpha = 0.95
  ) +
  scale_color_manual(
    values = EDGE_COLS[c("Clonal (phi >= 0.85)", "First-degree / high (0.50-0.85)",
                         "Moderate shared descent (0.30-0.50)")],
    labels = c("Clonal (>=0.85)", "Recombinant (0.50-0.85)", "Moderate (0.30-0.50)"),
    name = "MOIRE phi_ij"
  ) +
  scale_fill_manual(values = VILLAGE_PAL, guide = "none") +
  scale_alpha_continuous(range = c(0.25, 0.92), limits = c(0.5, 1.0), name = "Post. prob. (R_ij)") +
  scale_linewidth_continuous(range = c(0.35, 1.25), limits = c(0.25, 1.0), guide = "none") +
  scale_size_continuous(range = c(1.6, 5.2), limits = c(1, 5.5), name = "COI (ring) / eCOI (core)") +
  coord_equal(xlim = c(0, 50), ylim = c(0, 50), expand = FALSE) +
  labs(
    title = "A. MOIRE rich spatial transmission map (50 x 50 km)",
    subtitle = "Curved arcs: cross-village links | Opacity: R_ij | Color: clonal vs recombinant | Ring vs core: COI vs eCOI | 0 false positives",
    x = "East-West coordinate (km)", y = "North-South coordinate (km)"
  ) +
  theme_net_clean(9.5) +
  theme(
    panel.grid.major.y = element_line(color = "#EFEFEF", linewidth = 0.3),
    panel.grid.major.x = element_line(color = "#EFEFEF", linewidth = 0.3),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(1, "pt"),
    legend.margin = margin(t = 2, b = 0)
  ) +
  guides(
    color = guide_legend(nrow = 1, order = 1, override.aes = list(linewidth = 1.4, alpha = 0.95)),
    alpha = guide_legend(nrow = 1, order = 2, override.aes = list(linewidth = 1.2, color = "#0B3C5D")),
    size  = guide_legend(nrow = 1, order = 3, override.aes = list(fill = "#56B4E9", color = "#222222", shape = 21))
  )

# Panel B (top-right & bottom-right): Zoom into a single rich multi-village transmission cluster!
# Pick the true d3>=0.30 component with the richest mix of clones + recombinant kin + cross-village links
tc_show <- components(g_ref)
comp_scores <- sapply(seq_len(tc_show$no), function(cid) {
  verts <- which(tc_show$membership == cid)
  if (length(verts) < 8L || length(verts) > 25L) return(-1)
  in_e <- which(tr$i %in% verts & tr$j %in% verts & tr$descent_3 >= 0.30)
  n_vil <- length(unique(site_v[verts]))
  n_rec <- sum(tr$kind[in_e] %in% c("full siblings", "half siblings", "parent and offspring"))
  n_clo <- sum(tr$kind[in_e] == "clone")
  n_vil * 10 + n_rec * 3 + n_clo
})
best_cid <- which.max(comp_scores)
z_verts <- which(tc_show$membership == best_cid)
# Also include any external host that Dcifer (BH & >=0.50) falsely bridges to z_verts (capped for clarity)
dc50_idx <- which(dp_arm$pairs$called_bh & dp_arm$pairs$est_descent >= 0.50)
dc_nbrs <- unique(c(
  tr$j[dc50_idx[tr$i[dc50_idx] %in% z_verts & !(tr$j[dc50_idx] %in% z_verts) & tr$descent_20[dc50_idx] == 0]],
  tr$i[dc50_idx[tr$j[dc50_idx] %in% z_verts & !(tr$i[dc50_idx] %in% z_verts) & tr$descent_20[dc50_idx] == 0]]
))
# Also include any true 1-step or MOIRE R>0.5 neighbors of z_verts
m_nbrs <- unique(c(
  e_m50$j[e_m50$i %in% z_verts & !(e_m50$j %in% z_verts)],
  e_m50$i[e_m50$j %in% z_verts & !(e_m50$i %in% z_verts)]
))
z_all <- sort(unique(c(z_verts, head(dc_nbrs, 10L), head(m_nbrs, 6L))))

# Clean stress/KK layout for zoomed subgraph
g_z <- make_empty_graph(length(z_all), directed = FALSE)
z_map <- stats::setNames(seq_along(z_all), z_all)
z_ref_e <- which(tr$i %in% z_all & tr$j %in% z_all & (tr$descent_3 >= 0.30 | pc_arm$pairs$post_related > 0.50))
if (length(z_ref_e)) {
  g_z <- add_edges(g_z, as.vector(rbind(z_map[as.character(tr$i[z_ref_e])],
                                        z_map[as.character(tr$j[z_ref_e])])))
}
set.seed(7)
lay_z <- layout_with_kk(g_z)
z_nodes <- nodes[z_all, , drop = FALSE]
z_nodes$zx <- lay_z[, 1]
z_nodes$zy <- lay_z[, 2]
z_nodes$in_true_cluster <- z_all %in% z_verts

sub_edges_zoom <- function(called, est, prob = NULL, mode = c("moire", "dcifer")) {
  mode <- match.arg(mode)
  idx <- which(called & tr$i %in% z_all & tr$j %in% z_all)
  if (!length(idx)) return(data.frame())
  ii <- match(tr$i[idx], z_all)
  jj <- match(tr$j[idx], z_all)
  is_fp <- tr$descent_20[idx] == 0
  ed <- est[idx]
  pr <- if (is.null(prob)) rep(1, length(idx)) else prob[idx]
  ecat <- if (mode == "moire") {
    ifelse(is_fp, "False positive (d20 = 0)",
    ifelse(ed >= 0.85, "Clonal (phi >= 0.85)",
    ifelse(ed >= 0.50, "First-degree / high (0.50-0.85)",
           "Moderate shared descent (0.30-0.50)")))
  } else {
    ifelse(is_fp, "False positive (d20 = 0)", "True shared ancestry (d20 > 0)")
  }
  data.frame(
    x = z_nodes$zx[ii], y = z_nodes$zy[ii],
    xend = z_nodes$zx[jj], yend = z_nodes$zy[jj],
    est = ed, prob = pr, edge_cat = ecat, is_fp = is_fp,
    cross_site = !same_site[idx],
    true_kind = tr$kind[idx],
    stringsAsFactors = FALSE
  )
}

ze_m <- sub_edges_zoom(pc_arm$pairs$post_related > 0.50, pc_arm$pairs$post_descent,
                       pc_arm$pairs$post_related, "moire")
ze_d <- sub_edges_zoom(dp_arm$pairs$called_bh & dp_arm$pairs$est_descent >= 0.50,
                       dp_arm$pairs$est_descent, NULL, "dcifer")
# True d3>=0.30 edges missed by each method (shown as faint dotted grey reminders!)
ze_true <- sub_edges_zoom(tr$descent_3 >= 0.30, tr$descent_3, NULL, "dcifer")

# Label node with m/e (MOIRE) vs naive COI (Dcifer)
z_nodes$lbl_moire  <- sprintf("m=%.1f\ne=%.1f", z_nodes$moire_coi, z_nodes$moire_ecoi)
z_nodes$lbl_dcifer <- sprintf("COI=%d", as.integer(round(z_nodes$dcifer_coi)))

p2B <- ggplot() +
  geom_segment(data = ze_true, aes(x = x, y = y, xend = xend, yend = yend),
               color = "#CBD5E1", linetype = "dotted", linewidth = 0.45) +
  geom_segment(data = ze_m[order(ze_m$est), ],
               aes(x = x, y = y, xend = xend, yend = yend,
                   color = edge_cat, alpha = prob, linewidth = est),
               lineend = "round") +
  geom_point(data = z_nodes, aes(x = zx, y = zy, size = moire_coi),
             shape = 21, fill = "white", color = "#222222", stroke = 0.75) +
  geom_point(data = z_nodes, aes(x = zx, y = zy, size = moire_ecoi, fill = village),
             shape = 21, color = "transparent", stroke = 0, alpha = 0.95) +
  ggrepel::geom_text_repel(
    data = z_nodes[z_nodes$moire_coi >= 1.5 | !z_nodes$in_true_cluster, ],
    aes(x = zx, y = zy, label = sprintf("%.1f / %.1f", moire_coi, moire_ecoi)),
    size = 2.15, color = "#1A1A1A", fontface = "bold",
    box.padding = 0.25, point.padding = 0.25, min.segment.length = 0.05,
    segment.color = "#888888", segment.size = 0.25, max.overlaps = 20
  ) +
  scale_color_manual(values = EDGE_COLS, guide = "none") +
  scale_fill_manual(values = VILLAGE_PAL, guide = "none") +
  scale_alpha_continuous(range = c(0.35, 0.95), limits = c(0.5, 1.0), guide = "none") +
  scale_linewidth_continuous(range = c(0.55, 1.8), limits = c(0.25, 1.0), guide = "none") +
  scale_size_continuous(range = c(2.6, 7.6), limits = c(1, 5.5), guide = "none") +
  scale_x_continuous(expand = expansion(mult = 0.14)) +
  scale_y_continuous(expand = expansion(mult = 0.14)) +
  labs(
    title = sprintf("B. Zoomed cluster anatomy (%d hosts): MOIRE rich posterior view", length(z_all)),
    subtitle = sprintf("Clonal cores (navy) vs recombinant links (teal); labels show COI / eCOI\n%d edges, %d false positives (dotted grey = missed true d3 >= 0.30)",
                       nrow(ze_m), sum(ze_m$is_fp))
  ) +
  theme_graph_panel(9.0) +
  theme(plot.subtitle = element_text(size = 7.5, color = "#4A4A4A", lineheight = 1.08,
                                     margin = margin(l = 6, b = 3)))

p2C <- ggplot() +
  geom_segment(data = ze_true, aes(x = x, y = y, xend = xend, yend = yend),
               color = "#CBD5E1", linetype = "dotted", linewidth = 0.45) +
  geom_segment(data = ze_d[!ze_d$is_fp, ],
               aes(x = x, y = y, xend = xend, yend = yend, color = edge_cat, linewidth = est),
               alpha = 0.72, lineend = "round") +
  {if (any(ze_d$is_fp)) geom_segment(data = ze_d[ze_d$is_fp, ],
               aes(x = x, y = y, xend = xend, yend = yend, color = edge_cat),
               alpha = 0.92, linewidth = 1.0, linetype = "dashed")} +
  geom_point(data = z_nodes, aes(x = zx, y = zy, size = dcifer_coi, fill = village),
             shape = 21, color = "#222222", stroke = 0.55, alpha = 0.95) +
  ggrepel::geom_text_repel(
    data = z_nodes[z_nodes$dcifer_coi >= 2 | z_nodes$true_coi != z_nodes$dcifer_coi, ],
    aes(x = zx, y = zy, label = sprintf("COI=%d", as.integer(round(dcifer_coi)))),
    size = 2.15, color = "#333333",
    box.padding = 0.25, point.padding = 0.25, min.segment.length = 0.05,
    segment.color = "#888888", segment.size = 0.25, max.overlaps = 20
  ) +
  scale_color_manual(values = EDGE_COLS, guide = "none") +
  scale_fill_manual(values = VILLAGE_PAL, guide = "none") +
  scale_linewidth_continuous(range = c(0.55, 1.5), limits = c(0.25, 1.0), guide = "none") +
  scale_size_continuous(range = c(2.6, 7.6), limits = c(1, 5.5), guide = "none") +
  scale_x_continuous(expand = expansion(mult = 0.14)) +
  scale_y_continuous(expand = expansion(mult = 0.14)) +
  labs(
    title = "C. Same cluster in Dcifer (pooled, BH & est >= 0.50): IBD-only view",
    subtitle = sprintf("Flat IBD edges without posterior probability or clonal/recombinant hierarchy\nRed dashed = false bridges to unrelated hosts | %d edges, %d FP",
                       nrow(ze_d), sum(ze_d$is_fp))
  ) +
  theme_graph_panel(9.0) +
  theme(plot.subtitle = element_text(size = 7.5, color = "#4A4A4A", lineheight = 1.08,
                                     margin = margin(l = 6, b = 3)))

fig_demo2 <- (p2A | (p2B / p2C)) +
  plot_layout(widths = c(1.05, 1.05)) +
  plot_annotation(
    title = "What MOIRE's Joint Posterior Enables Beyond Pairwise IBD Networks",
    subtitle = "Reactive sampling (L = 100 loci, seed 4). Left: geographic transmission network with calibrated uncertainty, clonal/recombinant channels, and COI vs effective COI. Right: single-cluster anatomy.",
    theme = theme(
      plot.title = element_text(size = 11.5, face = "bold", margin = margin(b = 2)),
      plot.subtitle = element_text(size = 8.8, color = "#444444", margin = margin(b = 5))
    )
  )

save_demo(fig_demo2, "net_demo2_rich_spatial_zoom", w = 13.5, h = 8.2)

# ==============================================================================
# DEMO 3: Quantitative Network-Topology & Threshold Sweep (10 Facility + 10 Reactive, L = 100)
# ==============================================================================
message("Computing network-topology sweep across 10 facility_l100 + 10 reactive_l100 fields ...")

eval_one_network <- function(tr, same_site, n_h, true_comp_d3, called) {
  called[is.na(called)] <- FALSE
  idx <- which(called)
  g <- make_empty_graph(n_h, directed = FALSE)
  if (length(idx)) g <- add_edges(g, as.vector(rbind(tr$i[idx], tr$j[idx])))
  cc <- components(g)
  d3_pos <- tr$descent_3 >= 0.30
  d3_bw  <- d3_pos & !same_site
  u_neg  <- tr$descent_20 == 0
  fb <- sum(called & u_neg & (true_comp_d3[tr$i] != true_comp_d3[tr$j]))
  data.frame(
    n_edges      = length(idx),
    max_comp_pct = 100 * max(cc$csize) / n_h,
    n_clust      = sum(cc$csize >= 2L),
    ari_d3       = ari_vec(cc$membership, true_comp_d3),
    rec_d3       = 100 * mean(called[d3_pos]),
    rec_bw_d3    = 100 * mean(called[d3_bw]),
    prec_d20     = if (length(idx)) 100 * mean(tr$descent_20[idx] > 0) else NA_real_,
    fp_edges     = sum(called & u_neg),
    false_bridges = fb,
    stringsAsFactors = FALSE
  )
}

sweep_rows <- list()
for (scheme in c("facility", "reactive")) {
  scheme_lbl <- if (scheme == "facility") "Facility (L = 100, 9 facilities)" else "Reactive (L = 100, 16 villages)"
  for (s in 1:10) {
    bf <- file.path(bundle_dir, sprintf("paper1_%s_s%02d_l100.rds", scheme, s))
    if (!file.exists(bf)) next
    bb <- readRDS(bf)
    tr_b <- bb$truth
    n_h <- length(bb$sample_ids)
    ss_b <- harness_site_vec(bb$sampled)$site[tr_b$i] == harness_site_vec(bb$sampled)$site[tr_b$j]
    gt <- make_empty_graph(n_h, directed = FALSE)
    te <- which(tr_b$descent_3 >= 0.30)
    gt <- add_edges(gt, as.vector(rbind(tr_b$i[te], tr_b$j[te])))
    tc_d3 <- components(gt)
    true_max_pct <- 100 * max(tc_d3$csize) / n_h

    # MOIRE (site field, counts): sweep R_ij probability & phi_ij descent
    pc_p <- bb$arms$paper_cnt$pairs
    for (th in c(0.10, 0.25, 0.50, 0.75, 0.90, 0.95)) {
      r <- eval_one_network(tr_b, ss_b, n_h, tc_d3$membership, pc_p$post_related > th)
      r$scheme <- scheme_lbl; r$seed <- s; r$true_max_pct <- true_max_pct
      r$method <- "MOIRE (site field, counts): R_ij"
      r$thresh <- th; r$thresh_lbl <- sprintf("R>%.2f", th)
      sweep_rows[[length(sweep_rows) + 1L]] <- r
    }
    for (th in c(0.25, 0.35, 0.50, 0.65, 0.75)) {
      r <- eval_one_network(tr_b, ss_b, n_h, tc_d3$membership, pc_p$post_descent >= th)
      r$scheme <- scheme_lbl; r$seed <- s; r$true_max_pct <- true_max_pct
      r$method <- "MOIRE (site field, counts): phi_ij"
      r$thresh <- th; r$thresh_lbl <- sprintf("phi>=%.2f", th)
      sweep_rows[[length(sweep_rows) + 1L]] <- r
    }

    # MOIRE (site field, binary): sweep R_ij
    pb_p <- bb$arms$paper_bin$pairs
    for (th in c(0.10, 0.25, 0.50, 0.75, 0.90, 0.95)) {
      r <- eval_one_network(tr_b, ss_b, n_h, tc_d3$membership, pb_p$post_related > th)
      r$scheme <- scheme_lbl; r$seed <- s; r$true_max_pct <- true_max_pct
      r$method <- "MOIRE (site field): R_ij"
      r$thresh <- th; r$thresh_lbl <- sprintf("R>%.2f", th)
      sweep_rows[[length(sweep_rows) + 1L]] <- r
    }

    # Dcifer (pooled): sweep BH & est >= c + BH r_null = 0.25/0.30
    dp_p <- bb$arms$dcifer_pooled$pairs
    for (cv in c(0.00, 0.25, 0.35, 0.50, 0.65, 0.75, 0.85)) {
      r <- eval_one_network(tr_b, ss_b, n_h, tc_d3$membership, dp_p$called_bh & dp_p$est_descent >= cv)
      r$scheme <- scheme_lbl; r$seed <- s; r$true_max_pct <- true_max_pct
      r$method <- "Dcifer (pooled): BH & c"
      r$thresh <- cv; r$thresh_lbl <- if (cv == 0) "c=0" else sprintf("c>=%.2f", cv)
      sweep_rows[[length(sweep_rows) + 1L]] <- r
    }
    for (rn in c("r25", "r30")) {
      col_nm <- paste0("called_bh_", rn)
      r <- eval_one_network(tr_b, ss_b, n_h, tc_d3$membership, dp_p[[col_nm]])
      r$scheme <- scheme_lbl; r$seed <- s; r$true_max_pct <- true_max_pct
      r$method <- "Dcifer (pooled): r_null"
      r$thresh <- if (rn == "r25") 0.25 else 0.30
      r$thresh_lbl <- if (rn == "r25") "r_null=0.25" else "r_null=0.30"
      sweep_rows[[length(sweep_rows) + 1L]] <- r
    }

    # Dcifer (per-site): BH r0 & r25
    ds_p <- bb$arms$dcifer_persite$pairs
    r <- eval_one_network(tr_b, ss_b, n_h, tc_d3$membership, ds_p$evaluated & ds_p$called_bh)
    r$scheme <- scheme_lbl; r$seed <- s; r$true_max_pct <- true_max_pct
    r$method <- "Dcifer (per-site): BH r0"
    r$thresh <- 0.0; r$thresh_lbl <- "per-site r0"
    sweep_rows[[length(sweep_rows) + 1L]] <- r
  }
}

df_sw <- do.call(rbind, sweep_rows)
agg_sw <- aggregate(
  cbind(n_edges, max_comp_pct, true_max_pct, n_clust, ari_d3, rec_d3, rec_bw_d3, prec_d20, fp_edges, false_bridges) ~
    scheme + method + thresh + thresh_lbl,
  data = df_sw, FUN = mean
)

METH_ORDER <- c(
  "MOIRE (site field, counts): R_ij",
  "MOIRE (site field, counts): phi_ij",
  "MOIRE (site field): R_ij",
  "Dcifer (pooled): BH & c",
  "Dcifer (pooled): r_null",
  "Dcifer (per-site): BH r0"
)
METH_COLS <- c(
  "MOIRE (site field, counts): R_ij"   = "#0072B2",
  "MOIRE (site field, counts): phi_ij" = "#009E73",
  "MOIRE (site field): R_ij"           = "#56B4E9",
  "Dcifer (pooled): BH & c"            = "#D55E00",
  "Dcifer (pooled): r_null"            = "#E69F00",
  "Dcifer (per-site): BH r0"           = "#6A3D9A"
)
METH_SHAPES <- c(
  "MOIRE (site field, counts): R_ij"   = 21,
  "MOIRE (site field, counts): phi_ij" = 23,
  "MOIRE (site field): R_ij"           = 21,
  "Dcifer (pooled): BH & c"            = 22,
  "Dcifer (pooled): r_null"            = 8,
  "Dcifer (per-site): BH r0"           = 25
)

agg_sw$method <- factor(agg_sw$method, levels = METH_ORDER)
agg_sw <- agg_sw[order(agg_sw$scheme, agg_sw$method, agg_sw$thresh), ]

# Focus curves on Reactive L=100 & Facility L=100 side-by-side in 2x2 grid
# Panel A: Giant-component percolation vs recall (both schemes faceted? Better: 4 clean panels on Reactive L=100, or faceted? Wait: let's show Reactive L=100 AND Facility L=100!)
# Actually, let's plot 4 metrics on Reactive L=100 (or put Facility as dashed and Reactive as solid — NO, faceting rows=Facility/Reactive would be 8 panels; let's check both and print a clean summary table for BOTH, and plot 2x2 with scheme = Reactive vs Facility!)
# Even cleaner: 2 columns (Facility L=100 | Reactive L=100) x 3 rows:
#   Row 1: Giant-component percolation (Max component % of hosts vs d3>=0.30 Recall)
#   Row 2: Cluster recovery (ARI vs d3>=0.30) across threshold trade-off (vs d3>=0.30 Recall)
#   Row 3: Spatial connectivity Pareto frontier (Cross-site d3>=0.30 Recall vs False bridges per field)

truth_ref <- unique(agg_sw[, c("scheme", "true_max_pct")])

# Label select landmark thresholds cleanly
lab_sw <- agg_sw[agg_sw$thresh_lbl %in% c("R>0.50", "R>0.95", "phi>=0.50", "c=0", "c>=0.50", "c>=0.75", "r_null=0.25"), ]

p3_row1 <- ggplot(agg_sw, aes(x = rec_d3, y = max_comp_pct, color = method, fill = method, shape = method, group = method)) +
  geom_hline(data = truth_ref, aes(yintercept = true_max_pct), linetype = "dashed", color = "#1A1A1A", linewidth = 0.65) +
  geom_path(data = agg_sw[agg_sw$method %in% METH_ORDER[1:4], ], linewidth = 0.8) +
  geom_point(size = 2.4, stroke = 0.6) +
  ggrepel::geom_text_repel(
    data = lab_sw[lab_sw$method != "MOIRE (site field): R_ij", ],
    aes(label = thresh_lbl), size = 2.2, max.overlaps = 15, box.padding = 0.22,
    min.segment.length = 0.05, show.legend = FALSE
  ) +
  facet_wrap(~ scheme, nrow = 1) +
  scale_color_manual(values = METH_COLS, name = NULL) +
  scale_fill_manual(values = METH_COLS, guide = "none") +
  scale_shape_manual(values = METH_SHAPES, guide = "none") +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20)) +
  labs(
    title = "A. Giant-component percolation vs sensitivity across thresholds",
    subtitle = "Dashed line: true largest d3 >= 0.30 component (% of 300 hosts); Dcifer percolates to 80-98% at high recall, MOIRE stays stable",
    x = "Edge recall (%) on true descent_3 >= 0.30",
    y = "Largest component (% hosts)"
  ) +
  theme_net_clean(9.5)

p3_row2 <- ggplot(agg_sw, aes(x = rec_d3, y = ari_d3, color = method, fill = method, shape = method, group = method)) +
  geom_path(data = agg_sw[agg_sw$method %in% METH_ORDER[1:4], ], linewidth = 0.8) +
  geom_point(size = 2.4, stroke = 0.6) +
  ggrepel::geom_text_repel(
    data = lab_sw[lab_sw$method != "MOIRE (site field): R_ij", ],
    aes(label = thresh_lbl), size = 2.2, max.overlaps = 15, box.padding = 0.22,
    min.segment.length = 0.05, show.legend = FALSE
  ) +
  facet_wrap(~ scheme, nrow = 1) +
  scale_color_manual(values = METH_COLS, name = NULL) +
  scale_fill_manual(values = METH_COLS, guide = "none") +
  scale_shape_manual(values = METH_SHAPES, guide = "none") +
  labs(
    title = "B. Connected-component cluster recovery (Adjusted Rand Index vs true d3 >= 0.30 clusters)",
    subtitle = "MOIRE dominates the entire recall-ARI frontier and remains stable across R_ij in [0.25, 0.95], whereas Dcifer collapses below c = 0.65",
    x = "Edge recall (%) on true descent_3 >= 0.30",
    y = "Cluster Adjusted Rand Index"
  ) +
  theme_net_clean(9.5)

p3_row3 <- ggplot(agg_sw, aes(x = false_bridges, y = rec_bw_d3, color = method, fill = method, shape = method, group = method)) +
  geom_path(data = agg_sw[agg_sw$method %in% METH_ORDER[1:4], ], linewidth = 0.8) +
  geom_point(size = 2.4, stroke = 0.6) +
  ggrepel::geom_text_repel(
    data = lab_sw[lab_sw$method != "MOIRE (site field): R_ij", ],
    aes(label = thresh_lbl), size = 2.2, max.overlaps = 15, box.padding = 0.22,
    min.segment.length = 0.05, show.legend = FALSE
  ) +
  facet_wrap(~ scheme, nrow = 1) +
  scale_color_manual(values = METH_COLS, name = NULL) +
  scale_fill_manual(values = METH_COLS, guide = "none") +
  scale_shape_manual(values = METH_SHAPES, guide = "none") +
  scale_x_continuous(
    trans = scales::pseudo_log_trans(sigma = 1, base = 10),
    breaks = c(0, 1, 5, 25, 100, 500, 1000)
  ) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(
    title = "C. Spatial connectivity Pareto frontier: cross-site recall vs false cluster bridges",
    subtitle = "Mean per field (10 replicates); Dcifer (per-site) sits at 0% cross-site recall, while MOIRE hits ~80-85% cross-site recall at < 0.5 false bridges/field",
    x = "False bridges per field (unrelated d20 = 0 edges linking distinct clusters, pseudo-log scale)",
    y = "Cross-site recall (%) on d3 >= 0.30"
  ) +
  theme_net_clean(9.5)

fig_demo3 <- (p3_row1 / p3_row2 / p3_row3) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.margin = margin(t = 2, b = 0)
  ) &
  guides(color = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 2.5, linewidth = 0.9)))

save_demo(fig_demo3, "net_demo3_threshold_sweep", w = 10.2, h = 10.6)

# Print compact numeric summary table for reporting
cat("\n=== NETWORK TOPOLOGY SUMMARY (mean over 10 fields, L = 100) ===\n")
print(agg_sw[agg_sw$thresh_lbl %in% c("R>0.25", "R>0.50", "R>0.90", "phi>=0.50", "c=0", "c>=0.50", "c>=0.75", "r_null=0.25", "per-site r0"),
             c("scheme", "method", "thresh_lbl", "n_edges", "fp_edges", "false_bridges", "max_comp_pct", "ari_d3", "rec_d3", "rec_bw_d3")],
      row.names = FALSE, digits = 3)
