# =============================================================================
# Publication Figure: Difficulty Normalization
# =============================================================================
source("scripts/00_setup.R")
library(patchwork)

ms_timing <- readRDS(file.path(rdsdir, "ms_timing.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))

sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt

# =============================================================================
# Panel A: Raw vs Normalized throughput by composition (first trials only)
# =============================================================================
first_trials <- ms_first %>% filter(!is.na(sequence_category))

comp_data <- first_trials %>%
  select(sequence_category, Raw = n_complete_sequences, Normalized = normalized_sequences) %>%
  pivot_longer(cols = c(Raw, Normalized), names_to = "measure", values_to = "count") %>%
  mutate(measure = factor(measure, levels = c("Raw", "Normalized")),
         sequence_category = factor(sequence_category,
           levels = c("Dot+Line+Line", "Circle+Dot+Line", "Circle+Line+Line"),
           labels = c("DLL", "DLC", "CLL")))

comp_medians <- comp_data %>%
  group_by(measure, sequence_category) %>%
  summarize(med = median(count, na.rm = TRUE), .groups = "drop")

comp_n <- comp_data %>%
  filter(measure == "Raw") %>%
  group_by(sequence_category) %>%
  summarize(n = n(), .groups = "drop")
comp_n_all <- bind_rows(
  comp_n %>% mutate(measure = factor("Raw", levels = c("Raw", "Normalized"))),
  comp_n %>% mutate(measure = factor("Normalized", levels = c("Raw", "Normalized")))
)

comp_colors <- c("DLL" = "#E91E63", "DLC" = "#009688", "CLL" = "#673AB7")

p_norm <- ggplot(comp_data, aes(x = sequence_category, y = count, fill = sequence_category)) +
  geom_violin(alpha = 0.5, linewidth = 0.3, scale = "width") +
  geom_jitter(alpha = 0.2, size = 0.5, width = 0.15, color = "gray30") +
  geom_boxplot(width = 0.45, fill = "white", alpha = 0.8, outlier.shape = NA) +
  geom_text(data = comp_medians, aes(x = sequence_category, y = med + 1.2, label = sprintf("%.1f", med)),
            size = sz_8pt, color = "gray30") +
  geom_text(data = comp_n_all, aes(x = sequence_category, y = -2.5,
            label = paste0("N=", comp_n_all$n)), inherit.aes = FALSE,
            size = sz_7pt, color = "gray40") +
  facet_wrap(~measure, ncol = 2) +
  scale_fill_manual(values = comp_colors) +
  scale_y_continuous(limits = c(-4, NA)) +
  labs(x = NULL, y = "Complete sequences/30s") +
  theme_minimal(base_size = 8) +
  theme(legend.position = "none", strip.text = element_text(size = 8),
        panel.spacing.x = unit(0.3, "cm"))

# =============================================================================
# Panel B: DLC raw vs Full adjusted - sensitivity analysis (rank-biserial r)
# =============================================================================
dlc_trial_ids <- ms_trials %>% filter(sequence_category == "Circle+Dot+Line") %>% pull(trial_id)
dlc_first <- ms_first %>% filter(trial_id %in% dlc_trial_ids)

# Raw biomarkers for DLC (no slope adjustment, no difficulty normalization)
ms_timing_dlc <- ms_timing %>% filter(trial_id %in% dlc_first$trial_id)

dlc_raw_timing <- ms_timing_dlc %>%
  filter(in_complete_seq, !is.na(drawing_duration_ms),
         drawing_duration_ms >= 0, drawing_duration_ms <= 3000) %>%
  group_by(trial_id) %>%
  summarise(median_drawing_duration_raw = median(drawing_duration_ms), .groups = "drop") %>%
  select(trial_id, median_drawing_duration_raw)

dlc_raw_seq <- ms_timing_dlc %>%
  filter(in_complete_seq) %>%
  group_by(trial_id) %>%
  summarise(n_in_seq = n(), .groups = "drop") %>%
  mutate(norm_seq_impairment_raw = -abs(n_in_seq / 3))

dlc_simple <- dlc_first %>%
  left_join(dlc_raw_timing, by = "trial_id") %>%
  left_join(dlc_raw_seq %>% select(trial_id, norm_seq_impairment_raw), by = "trial_id")

# Rank-biserial r for HD vs SP-MS
compute_r <- function(data, var) {
  d <- data %>% filter(!is.na(.data[[var]]), !is.infinite(.data[[var]]),
                       analysis_group %in% c("HD", "SP-MS"))
  if (var %in% c("MSI", "SDI")) d <- d %>% filter(.data[[var]] > -3)
  hd <- d %>% filter(analysis_group == "HD") %>% pull(!!sym(var))
  spms <- d %>% filter(analysis_group == "SP-MS") %>% pull(!!sym(var))
  if (length(hd) < 5 || length(spms) < 5) return(NA_real_)
  wt <- wilcox.test(hd, spms)
  abs(1 - 2 * as.numeric(wt$statistic) / (length(hd) * length(spms)))
}

dlc_bio_vars <- c("norm_seq_impairment_raw", "median_reaction_time_ms", "min_reaction_time_ms",
                  "RTLa", "median_drawing_duration_raw",
                  "MSI", "SDI")

bio_labels_short <- c("MSD", "Median RT",
                      "iSMPT", "RTLa",
                      "MET",
                      "MSI", "SDI")
# Only norm_seq_impairment and median_drawing_duration are adjusted by pipeline
is_adjusted <- c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE)

n_dlc <- nrow(dlc_simple)
n_full <- nrow(ms_first)

sens_data <- tibble(
  biomarker = bio_labels_short,
  type = ifelse(is_adjusted, "ADJUSTED", "CONTROL"),
  r_dlc = sapply(dlc_bio_vars, function(v) compute_r(dlc_simple, v)),
  r_full = sapply(bio_vars, function(v) compute_r(ms_first, v))
) %>%
  pivot_longer(cols = c(r_dlc, r_full), names_to = "strategy", values_to = "effect_size") %>%
  mutate(
    strategy = ifelse(strategy == "r_dlc",
      sprintf("DLC raw (N=%d)", n_dlc),
      sprintf("Full adjusted (N=%d)", n_full)),
    strategy = factor(strategy, levels = c(sprintf("DLC raw (N=%d)", n_dlc),
                                            sprintf("Full adjusted (N=%d)", n_full))),
    biomarker = factor(biomarker, levels = rev(c(
      "MSD", "MET",
      "Median RT", "iSMPT", "RTLa",
      "MSI", "SDI"))),
    type = factor(type, levels = c("ADJUSTED", "CONTROL"))
  )

# Annotate ADJUSTED/CONTROL as text labels on the right side of plot
adj_label <- "ADJUSTED\n(normalization preserves\ndiscrimination)"
ctrl_label <- "CONTROL\n(no adjustment needed;\nvalidates sample\ncomparability)"

# Position annotations at midpoint of each group
adj_y <- mean(c(which(levels(sens_data$biomarker) == "MSD"),
                which(levels(sens_data$biomarker) == "MET")))
ctrl_y <- mean(c(which(levels(sens_data$biomarker) == "Median RT"),
                 which(levels(sens_data$biomarker) == "SDI")))

p_sens <- ggplot(sens_data, aes(x = effect_size, y = biomarker, fill = strategy)) +
  geom_col(position = position_dodge(0.7), width = 0.6, alpha = 0.85) +
  geom_hline(yintercept = 5.5, linetype = "dashed", color = "gray70", linewidth = 0.3) +
  annotate("text", x = 0.95, y = 6.5, label = adj_label, size = sz_7pt,
           hjust = 0.5, vjust = 0.5, color = "gray30", lineheight = 0.9) +
  annotate("text", x = 0.95, y = 3, label = ctrl_label, size = sz_7pt,
           hjust = 0.5, vjust = 0.5, color = "gray30", lineheight = 0.9) +
  scale_fill_manual(values = c("#E57373", "#64B5F6"), name = NULL) +
  scale_x_continuous(limits = c(0, 1.1), breaks = seq(0, 0.8, 0.2)) +
  labs(x = "Effect size (rank-biserial r, HD vs SP-MS)", y = NULL) +
  theme_minimal(base_size = 8) +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        legend.background = element_rect(fill = "white", color = NA),
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 7),
        panel.grid.major.y = element_blank())

# =============================================================================
# Combine
# =============================================================================
fig <- p_norm / p_sens +
  plot_layout(heights = c(1.2, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 10))

fig_w_mm <- 117
fig_h_mm <- 120

ggsave(file.path(msfigdir, "sfigS4_difficulty_normalization.png"), fig,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved sfigS4_difficulty_normalization (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
