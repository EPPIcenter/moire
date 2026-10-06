# Count vs presence/absence after a typical amplicon filter.
# Generates the paper figures in this directory.

suppressMessages({
  library(moire)
  library(ggplot2)
  library(dplyr)
})

out_dir <- "data-raw/count_vs_binary"
if (!dir.exists(out_dir)) {
  out_dir <- "."
}

N_PER <- 80L
N_LOCI <- 50L
N_ALLELES <- 8L
F_TRUE <- 0.10
REPS <- 8L
BURN <- 1000L
SAMP <- 500L

POP_LABS <- c("Even (κ = 1.0)", "Uneven (κ = 0.4)")
METHOD_LABS <- c("Count", "Presence/absence")
pop_cols <- c("#0072B2", "#E69F00")
names(pop_cols) <- POP_LABS
method_cols <- c("#0072B2", "#D55E00")
names(method_cols) <- METHOD_LABS

theme_paper <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = element_blank(),
      plot.margin = margin(6, 10, 6, 6),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background = element_rect(fill = "white", colour = NA)
    )
}

sim_one <- function(seed) {
  set.seed(seed)
  freqs <- simulate_f_model_freqs(
    num_loci = N_LOCI, num_alleles = N_ALLELES, drift = F_TRUE,
    num_populations = 2
  )
  sim_pop <- function(af, n, mean_coi, kappa, prefix) {
    simulate_data(
      coi_rate = mean_coi, num_samples = n,
      epsilon_pos = 0.005, epsilon_neg = 0.1,
      allele_freqs = af,
      internal_relatedness_alpha = 2, internal_relatedness_beta = 1.6,
      within_host_evenness = kappa,
      read_depth = c(150, 8000),
      detection_floor = 0.01,
      detection_reads = 20,
      sample_ids = paste0(prefix, seq_len(n))
    )
  }
  a <- sim_pop(freqs[[1]], N_PER, 1.8, 1.0, "A")
  b <- sim_pop(freqs[[2]], N_PER, 2.8, 0.4, "B")
  sim <- combine_simulated_data(a, b)
  sim$truth <- sim$group
  sim$pipeline$pop <- POP_LABS[sim$pipeline$group]
  sim$true_ecoi <- 1 + (sim$sample_cois - 1) * (1 - sim$sample_relatedness)
  sim
}

host_rows <- function(fit, sim, method) {
  ecoi <- summarize_effective_coi(fit)
  cs <- summarize_coi(fit)
  rel <- summarize_relatedness(fit)
  ch <- fit$chains[[1]]
  kappa <- if (!is.null(ch$within_host_evenness)) {
    sapply(ch$within_host_evenness, mean)
  } else {
    rep(NA_real_, length(sim$sample_ids))
  }
  data.frame(
    sample_id = sim$sample_ids,
    pop = POP_LABS[sim$truth],
    method = method,
    true_ecoi = sim$true_ecoi,
    true_coi = sim$sample_cois,
    true_rel = sim$sample_relatedness,
    true_kappa = sim$sample_evenness,
    ecoi_mean = ecoi$post_effective_coi_mean,
    ecoi_lo = ecoi$post_effective_coi_lower,
    ecoi_hi = ecoi$post_effective_coi_upper,
    coi_mean = cs$post_coi_mean,
    rel_mean = rel$post_relatedness_mean,
    kappa_mean = kappa,
    stringsAsFactors = FALSE
  )
}

one_rep <- function(r) {
  sim <- sim_one(1000L + r)
  common <- list(
    sim, is_missing = sim$is_missing, burnin = BURN, samples_per_chain = SAMP,
    verbose = FALSE, seed = 2000L + r, pt_chains = 1L, num_populations = 2L,
    detection_reads = 20
  )
  cnt <- do.call(run_mcmc, c(common, list(count_observation = TRUE)))
  bin <- do.call(run_mcmc, c(common, list(count_observation = FALSE)))
  hosts <- bind_rows(
    host_rows(cnt, sim, METHOD_LABS[1]),
    host_rows(bin, sim, METHOD_LABS[2])
  )
  hosts$rep <- r
  alleles <- sim$pipeline
  alleles$rep <- r
  alleles$true_allele <- alleles$copies > 0
  list(hosts = hosts, alleles = alleles)
}

save_fig <- function(plot, name, width, height) {
  pdf_path <- file.path(out_dir, paste0(name, ".pdf"))
  png_path <- file.path(out_dir, paste0(name, ".png"))
  if (isTRUE(capabilities("aqua"))) {
    quartz(file = pdf_path, type = "pdf", width = width, height = height, canvas = "white")
    print(plot)
    invisible(dev.off())
    quartz(
      file = png_path, type = "png", width = width, height = height,
      dpi = 300, canvas = "white", bg = "white"
    )
    print(plot)
    invisible(dev.off())
  } else {
    ggsave(pdf_path, plot, width = width, height = height, device = pdf)
    ggsave(png_path, plot, width = width, height = height, dpi = 300, bg = "white", device = png)
  }
}

data_path <- file.path(out_dir, "plot_data.rds")
refit <- !file.exists(data_path) || identical(Sys.getenv("REFIT_COUNT_VS_BINARY"), "1")
if (refit) {
  t0 <- Sys.time()
  cat(sprintf("fitting %d replicates at %s\n", REPS, format(t0)))
  rows <- parallel::mclapply(seq_len(REPS), one_rep, mc.cores = 8)
  if (any(vapply(rows, inherits, logical(1), "try-error"))) {
    print(rows)
    stop("a replicate failed")
  }
  hosts <- bind_rows(lapply(rows, `[[`, "hosts"))
  alleles <- bind_rows(lapply(rows, `[[`, "alleles"))
  hosts$method <- factor(hosts$method, levels = METHOD_LABS)
  hosts$pop <- factor(hosts$pop, levels = POP_LABS)
  alleles$pop <- factor(alleles$pop, levels = POP_LABS)
  saveRDS(list(hosts = hosts, alleles = alleles), data_path)
  cat(sprintf("fits done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
} else {
  cat("loading", data_path, "\n")
  plot_data <- readRDS(data_path)
  hosts <- plot_data$hosts
  alleles <- plot_data$alleles
}

# --- Figure 1: what the pipeline drops ---------------------------------------
true_alleles <- alleles %>%
  filter(.data$true_allele, .data$depth_pre > 0) %>%
  mutate(
    fate = ifelse(.data$kept, "Kept", "Dropped"),
    fate = factor(.data$fate, levels = c("Kept", "Dropped"))
  )
# downsample kept points so the dropped cloud is visible
set.seed(1)
kept <- true_alleles %>% filter(.data$fate == "Kept")
dropped <- true_alleles %>% filter(.data$fate == "Dropped")
kept_draw <- kept %>% slice_sample(n = min(nrow(kept), 8000L))
pipe_pts <- bind_rows(kept_draw, dropped)

depth_line <- data.frame(depth_pre = seq(150, 8000, length.out = 200))
depth_line$frac_t <- pmax(0.01, (20 - 0.5) / depth_line$depth_pre)
pipe_labs <- data.frame(
  depth_pre = c(210, 1800),
  pre_frac = c(0.148, 0.028),
  label = c("20-read assay cut", "1% pipeline cut"),
  pop = factor(POP_LABS[1], levels = POP_LABS)
)

p_pipeline <- ggplot(pipe_pts, aes(.data$depth_pre, .data$pre_frac, colour = .data$fate)) +
  geom_point(alpha = 0.25, size = 0.55, stroke = 0) +
  geom_hline(yintercept = 0.01, linetype = "dashed", linewidth = 0.4, colour = "grey20") +
  geom_line(
    data = depth_line,
    aes(x = .data$depth_pre, y = .data$frac_t),
    colour = "grey20", linewidth = 0.5, inherit.aes = FALSE
  ) +
  geom_text(
    data = pipe_labs,
    aes(x = .data$depth_pre, y = .data$pre_frac, label = .data$label),
    colour = "grey20", size = 3, hjust = 0, inherit.aes = FALSE
  ) +
  scale_colour_manual(values = c(Kept = "grey55", Dropped = "#D55E00")) +
  scale_x_log10(breaks = c(200, 500, 1000, 2000, 5000)) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
  coord_cartesian(ylim = c(0, 0.35)) +
  facet_wrap(~pop) +
  labs(
    x = "Read depth",
    y = "Allele fraction before the filter"
  ) +
  theme_paper() +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.5)))

save_fig(p_pipeline, "fig1_pipeline_filter", 7.2, 3.6)

# --- Figure 2: eCOI recovery -------------------------------------------------
p_ecoi <- ggplot(hosts, aes(.data$true_ecoi, .data$ecoi_mean, colour = .data$pop)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_point(alpha = 0.28, size = 1.1, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.7) +
  scale_colour_manual(values = pop_cols) +
  coord_equal(xlim = c(1, 4.2), ylim = c(1, 4.2)) +
  facet_wrap(~method) +
  labs(x = "True effective COI", y = "Posterior mean effective COI") +
  theme_paper() +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.5)))

save_fig(p_ecoi, "fig2_ecoi_recovery", 7.2, 3.8)

# --- Figure 3: residual by population ----------------------------------------
p_bias <- ggplot(
  hosts,
  aes(.data$method, .data$ecoi_mean - .data$true_ecoi, fill = .data$pop, colour = .data$pop)
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_boxplot(
    outlier.shape = NA, width = 0.72, alpha = 0.55,
    position = position_dodge(0.8), colour = "grey20", linewidth = 0.35
  ) +
  geom_point(
    position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8),
    alpha = 0.12, size = 0.45, stroke = 0
  ) +
  scale_fill_manual(values = pop_cols) +
  scale_colour_manual(values = pop_cols) +
  coord_cartesian(ylim = c(-0.85, 0.45)) +
  labs(x = NULL, y = "Estimated - true effective COI") +
  theme_paper() +
  guides(colour = "none")

save_fig(p_bias, "fig3_ecoi_bias", 5.6, 3.8)

# --- Figure 4: paired host comparison ----------------------------------------
paired <- hosts %>%
  select("rep", "sample_id", "pop", "method", "ecoi_mean", "true_ecoi") %>%
  tidyr::pivot_wider(names_from = "method", values_from = "ecoi_mean")

p_paired <- ggplot(paired, aes(.data$Count, .data$`Presence/absence`, colour = .data$pop)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_point(alpha = 0.28, size = 1.1, stroke = 0) +
  scale_colour_manual(values = pop_cols) +
  coord_equal(xlim = c(1, 4.2), ylim = c(1, 4.2)) +
  labs(
    x = "Count-model effective COI",
    y = "Presence/absence effective COI"
  ) +
  theme_paper() +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.5)))

save_fig(p_paired, "fig4_paired_ecoi", 4.6, 4.6)

# --- Figure 5: kappa (count model only) --------------------------------------
kap <- hosts %>%
  filter(.data$method == "Count")

truth_k <- kap %>%
  distinct(.data$pop, .data$true_kappa)

p_kappa <- ggplot(kap, aes(.data$pop, .data$kappa_mean, fill = .data$pop, colour = .data$pop)) +
  geom_errorbar(
    data = truth_k,
    aes(x = .data$pop, ymin = .data$true_kappa, ymax = .data$true_kappa, colour = .data$pop),
    width = 0.5, linewidth = 0.7, linetype = "dashed", inherit.aes = FALSE
  ) +
  geom_boxplot(
    width = 0.55, outlier.shape = NA, alpha = 0.5,
    colour = "grey20", linewidth = 0.35
  ) +
  geom_point(
    position = position_jitter(width = 0.12),
    alpha = 0.12, size = 0.45, stroke = 0
  ) +
  scale_fill_manual(values = pop_cols) +
  scale_colour_manual(values = pop_cols) +
  coord_cartesian(ylim = c(0, 1.45)) +
  labs(x = NULL, y = "Posterior mean κ (dashed = truth)") +
  theme_paper() +
  theme(legend.position = "none")

save_fig(p_kappa, "fig5_kappa", 4.8, 4.0)

# --- Figure 6: replicate RMSE ------------------------------------------------
rmse <- hosts %>%
  group_by(.data$rep, .data$method, .data$pop) %>%
  summarise(rmse = sqrt(mean((.data$ecoi_mean - .data$true_ecoi)^2)), .groups = "drop")

p_rmse <- ggplot(rmse, aes(.data$method, .data$rmse, colour = .data$pop, group = interaction(.data$rep, .data$pop))) +
  geom_line(alpha = 0.35, linewidth = 0.4) +
  geom_point(size = 2, alpha = 0.9) +
  scale_colour_manual(values = pop_cols) +
  labs(x = NULL, y = "Effective COI RMSE") +
  theme_paper()

save_fig(p_rmse, "fig6_rmse", 5.2, 3.6)

cat("wrote figures to", normalizePath(out_dir), "\n")
print(file.path(out_dir, list.files(out_dir, pattern = "\\.(png|pdf)$")))
