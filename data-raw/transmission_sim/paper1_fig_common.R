# Theme, palette and saving shared by the Paper 1 figure scripts that
# follow make_paper1_figures.R, whose arm colours and theme these are.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(patchwork)
})

ARM_LABELS <- c(
  paper_cnt = "MOIRE (site field, counts)", paper_bin = "MOIRE (site field)",
  fmodel_cnt = "MOIRE (F-model, counts)", fmodel_bin = "MOIRE (F-model)",
  none_cnt = "MOIRE (K = 1, counts)", none = "MOIRE (K = 1)",
  dcifer_pooled = "Dcifer (pooled)", dcifer_persite = "Dcifer (per-site)",
  truth = "Truth"
)
ARM_COLORS <- c(
  paper_cnt = "#0072B2", paper_bin = "#56B4E9", fmodel_cnt = "#009E73", fmodel_bin = "#66C2A5",
  none_cnt = "#CC79A7", none = "#E69F00", dcifer_pooled = "#D55E00", dcifer_persite = "#6A3D9A",
  truth = "#1A1A1A"
)
ARM_SHAPES <- c(
  paper_cnt = 21, paper_bin = 21, fmodel_cnt = 23, fmodel_bin = 23, none_cnt = 24, none = 24,
  dcifer_pooled = 22, dcifer_persite = 25, truth = 4
)
# One hue, light to dark, for the locus counts.
LOCI_COLORS <- c("26" = "#9ECAE1", "50" = "#4292C6", "100" = "#08519C", "150" = "#08306B")

theme_genetics <- function(base_size = 9.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      text               = element_text(color = "#1A1A1A"),
      axis.title         = element_text(size = base_size, color = "#1A1A1A"),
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
      legend.title       = element_text(size = base_size - 0.5, face = "bold"),
      legend.text        = element_text(size = base_size - 0.8),
      plot.title         = element_text(size = base_size + 0.8, face = "bold", hjust = 0, margin = margin(b = 2.5)),
      plot.subtitle      = element_text(size = base_size - 1.2, color = "#4A4A4A", hjust = 0, margin = margin(b = 5)),
      plot.tag           = element_text(size = base_size + 2.5, face = "bold"),
      plot.margin        = margin(5, 7, 5, 5)
    )
}

save_fig <- function(plot_obj, fig_dir, stem, width, height) {
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_path <- file.path(fig_dir, paste0(stem, ".pdf")); png_path <- file.path(fig_dir, paste0(stem, ".png"))
  ggsave(pdf_path, plot = plot_obj, width = width, height = height, units = "in",
         device = "pdf", useDingbats = FALSE, bg = "white")
  ggsave(png_path, plot = plot_obj, width = width, height = height, units = "in",
         dpi = 300, device = ragg::agg_png, bg = "white")
  message(sprintf("Saved %s (.pdf, .png), %.1f x %.1f in", file.path(fig_dir, stem), width, height))
}

wilson <- function(k, n, z = 1.96) {
  p <- k / n; den <- 1 + z^2 / n
  centre <- (p + z^2 / (2 * n)) / den
  half <- (z / den) * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  data.frame(lo = pmax(0, centre - half), hi = pmin(1, centre + half))
}
