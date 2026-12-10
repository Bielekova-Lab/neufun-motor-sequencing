# =============================================================================
# Publication Figure: Group Separation
# =============================================================================
source("scripts/00_setup.R")
library(patchwork)
library(ggsignif)

ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))
# Revision 1: reliability from the mixed model with participant and hand levels
# (scripts/revision/rev03_reliability_practice.R), primary QC rule, 90-day window.
icc_lmm <- readr::read_csv(file.path(outdir, "revision", "rev03_icc_lmm.csv"), show_col_types = FALSE) %>%
  filter(window_days == 90, rule == "primary", biomarker != "MSC-2")
# Revision 1: one value per participant (mean of the first-trial hands)
ms_participant <- ms_first %>%
  group_by(patientcode, analysis_group) %>%
  summarise(across(all_of(bio_vars), ~ mean(.x[is.finite(.x)], na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(all_of(bio_vars), ~ ifelse(is.nan(.x), NA_real_, .x)))

# v2: all 7 biomarkers shown
sig_idx <- c(1, 2, 3, 4, 5, 6, 7)
sig_vars <- bio_vars[sig_idx]
sig_ylabs <- c("MSD",
               "Median RT (ms)",
               "iSMPT (ms)",
               "RTLa (ms)",
               "MET (ms)",
               "MSI",
               "SDI")

make_panel <- function(i) {
  v <- sig_vars[i]

  d <- ms_participant %>%
    filter(!is.na(.data[[v]])) %>%
    mutate(
      analysis_group = factor(analysis_group, levels = group_levels),
      value = .data[[v]]
    )

  # Pairwise Wilcoxon, participant level (Benjamini-Hochberg)
  pw <- pairwise.wilcox.test(d$value, d$analysis_group, p.adjust.method = "BH", exact = FALSE)
  pairs <- expand.grid(g1 = group_levels, g2 = group_levels, stringsAsFactors = FALSE) %>%
    filter(match(g1, group_levels) < match(g2, group_levels))
  pairs$p <- sapply(1:nrow(pairs), function(j) pw$p.value[pairs$g2[j], pairs$g1[j]])
  pairs <- pairs %>% filter(p < 0.05) %>%
    mutate(span = match(g2, group_levels) - match(g1, group_levels)) %>%
    arrange(span)

  # Format p-values
  pairs$p_text <- sapply(pairs$p, function(pv) {
    if (pv < 1e-10) sprintf("%.0e", pv)
    else if (pv < 0.001) sprintf("%.1e", pv)
    else sprintf("%.3f", pv)
  })

  # Y positions for brackets: tight above data
  ymax <- max(d$value, na.rm = TRUE)
  ymin <- min(d$value, na.rm = TRUE)
  yrange <- ymax - ymin

  p <- ggplot(d, aes(x = analysis_group, y = value, fill = analysis_group, color = analysis_group)) +
    geom_violin(alpha = 0.3, linewidth = 0.3, scale = "width", width = 0.7) +
    geom_jitter(size = 0.5, alpha = 0.35, width = 0.12) +
    geom_boxplot(width = 0.2, alpha = 0.3, outlier.shape = NA, fill = "white", color = "black") +
    scale_fill_manual(values = group_colors) +
    scale_color_manual(values = group_colors) +
    scale_x_discrete(labels = function(g) sprintf("%s\nN=%d", g, as.integer(table(d$analysis_group)[g]))) +
    labs(x = NULL, y = sig_ylabs[i]) +
    theme_minimal(base_size = 8) +
    theme(
      legend.position = "none",
      axis.title.y = element_text(size = 8),
      axis.text.x = element_text(size = 7),
      panel.grid.major.x = element_blank()
    )

  # Add brackets
  if (nrow(pairs) > 0) {
    step <- yrange * 0.12
    base_y <- ymax + yrange * 0.06

    for (j in 1:nrow(pairs)) {
      p <- p + geom_signif(
        comparisons = list(c(pairs$g1[j], pairs$g2[j])),
        annotations = pairs$p_text[j],
        y_position = base_y + step * (j - 1),
        tip_length = 0.006,
        textsize = 2, vjust = -0.4, color = "gray30",
        size = 0.25
      )
    }

    top_y <- base_y + step * nrow(pairs)
    p <- p + coord_cartesian(ylim = c(ymin - yrange * 0.02, top_y + yrange * 0.02), clip = "off")
  }

  p
}

# Panels A-F: first 6 biomarkers (significant ones)
panels <- lapply(1:6, make_panel)

top_fig <- wrap_plots(panels, ncol = 3, nrow = 2) &
  theme(plot.margin = margin(t = 5, r = 8, b = 8, l = 5))

# Panel G: SDI (7th biomarker, non-significant)
panel_sdi <- make_panel(7)

# --- ICC panel (panel H): single-run ICC (95% CI) and mean of 3 runs ---
icc_lmm <- icc_lmm %>% arrange(desc(icc)) %>%
  mutate(label = factor(biomarker, levels = biomarker), x = as.numeric(label))
n_txt <- sprintf("N=%d participants (%d hands), first 3 runs within 90 days",
                 icc_lmm$n_participants[1], icc_lmm$n_hands[1])
dodge <- 0.15
icc_panel <- ggplot(icc_lmm) +
  geom_hline(yintercept = c(0.4, 0.6, 0.75), linetype = "dashed", color = "black", linewidth = 0.3) +
  geom_pointrange(aes(x = x - dodge, y = icc, ymin = icc_lo, ymax = icc_hi),
                  size = 0.4, linewidth = 0.5, shape = 16, color = "#d62728") +
  geom_point(aes(x = x + dodge, y = icc_mean3), size = 1.8, shape = 17, color = "#1f77b4") +
  scale_x_continuous(breaks = icc_lmm$x, labels = as.character(icc_lmm$label)) +
  # Cicchetti (1994) band names: poor < 0.40, fair 0.40-0.59, good 0.60-0.74,
  # excellent >= 0.75. Each label sits just above the line that opens its band.
  annotate("text", x = 0.3, y = 0.42, label = "fair", size = 2.5, color = "black", hjust = 0, vjust = 0) +
  annotate("text", x = 0.3, y = 0.62, label = "good", size = 2.5, color = "black", hjust = 0, vjust = 0) +
  annotate("text", x = 0.3, y = 0.77, label = "excellent", size = 2.5, color = "black", hjust = 0, vjust = 0) +
  annotate("point", x = 0.6, y = 0.08, shape = 16, size = 2, color = "#d62728") +
  annotate("text", x = 0.8, y = 0.08, label = "Single run (95% CI)", size = 2.5, hjust = 0) +
  annotate("point", x = 3.6, y = 0.08, shape = 17, size = 2, color = "#1f77b4") +
  annotate("text", x = 3.8, y = 0.08, label = "Mean of 3 runs", size = 2.5, hjust = 0) +
  coord_cartesian(xlim = c(0.3, 7.5), ylim = c(0, 1), clip = "off") +
  labs(x = NULL, y = "ICC (mixed model)", subtitle = paste0("Test-retest reliability; ", n_txt)) +
  theme_minimal(base_size = 8) +
  theme(
    axis.text.x = element_text(size = 7),
    axis.title.y = element_text(size = 8),
    plot.subtitle = element_text(size = 7, color = "gray30"),
    panel.grid.major.x = element_blank()
  )

# Combine: top 6 panels (A-F) + bottom row: SDI (G, 1/3 width) | ICC (H, 2/3 width)
bottom_row <- panel_sdi + icc_panel + plot_layout(widths = c(1, 2))

fig <- top_fig / bottom_row +
  plot_layout(heights = c(2, 0.8)) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.tag = element_text(size = 10)
    )
  )

fig_w_mm <- 180
fig_h_mm <- 175

ggsave(file.path(msfigdir, "fig3_group_separation.png"), fig,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved fig3_group_separation (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
