# =============================================================================
# Supplementary Figure: Disease Specificity (Sensitivity Analysis) (v2)
# 8 panels showing each biomarker + OLR composite across all diagnostic groups
# including non-MS diagnoses (NIND, OIND, CIS/RIS)
# v2: 7 biomarkers + OLR composite = 8 panels (CV biomarkers removed)
# Revision 1: one value per participant; inputs from the revised step 09.
#
# Input:  output/csv/sensitivity_other_diagnoses.csv
# Output: output/manuscript_figures/sfigS6_sensitivity.pdf/.png
# =============================================================================

source("scripts/00_setup.R")

library(ggsignif)
select <- dplyr::select

# --- Load data and split MS into subtypes ---
other <- read_csv(file.path(csvdir, "sensitivity_other_diagnoses.csv"), show_col_types = FALSE)

other <- other %>%
  mutate(
    plot_group = case_when(
      sensitivity_group == "HD" ~ "HD",
      sensitivity_group == "CIS/RIS" ~ "CIS/RIS",
      sensitivity_group == "NIND" ~ "NIND",
      sensitivity_group == "OIND" ~ "OIND",
      diagnosis_category == "RR-MS" ~ "RR-MS",
      diagnosis_category == "SP-MS" ~ "SP-MS",
      diagnosis_category == "PP-MS" ~ "PP-MS",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(plot_group)) %>%
  mutate(plot_group = factor(plot_group,
                             levels = c("HD", "RR-MS", "SP-MS", "PP-MS",
                                        "NIND", "OIND", "CIS/RIS")))

# Revision 1 (Reviewer 3, unit of analysis): one value per participant, the mean
# of the first-run hands, as in the primary analysis (Figure 3).
other <- other %>%
  group_by(patientcode, plot_group) %>%
  summarise(across(c(norm_seq_impairment, median_reaction_time_ms, min_reaction_time_ms, RTLa,
                     median_drawing_duration_adj, MSI, SDI),
                   ~ mean(.x[is.finite(.x)], na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ ifelse(is.nan(.x), NA_real_, .x)))

# Group colors (consistent with cohort overview)
diag_colors <- c(
  "HD"      = "#4CAF50",
  "RR-MS"   = "#FF9800",
  "SP-MS"   = "#2196F3",
  "PP-MS"   = "#9C27B0",
  "NIND"    = "#F44336",
  "OIND"    = "#795548",
  "CIS/RIS" = "#607D8B"
)

# Group sample sizes for legend labels
group_n <- other %>% count(plot_group)
legend_labels <- setNames(
  paste0(group_n$plot_group, " (N=", group_n$n, ")"),
  group_n$plot_group
)

# --- Biomarker definitions (v2: 7 biomarkers, no composite) ---
bio_info <- tibble::tribble(
  ~var,                          ~title,                                ~ylab,
  "norm_seq_impairment",         "Motor sequencing deficit (MSD)",      "Score",
  "median_reaction_time_ms",     "Median reaction time (Median RT)",   "ms",
  "min_reaction_time_ms",        "Individualized sensory-motor processing threshold (iSMPT)", "ms",
  "RTLa",                        "Reaction time latency adjusted (RTLa)", "ms",
  "median_drawing_duration_adj", "Motor execution time (MET)",          "ms",
  "MSI",                         "Motor sequencing index (MSI)",        "log10(error rate)",
  "SDI",                         "Shape drawing index (SDI)",           "log10(error rate)"
)

sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt

# --- Shared theme ---
theme_sens <- theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(size = 8, margin = margin(l = 10, b = 4)),
    plot.title.position = "plot",
    axis.text.x = element_text(size = 6, angle = 0, hjust = 0.5),
    axis.text.y = element_text(size = 7),
    axis.title = element_text(size = 8),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.margin = margin(4, 4, 4, 4),
    legend.position = "none"
  )

# --- Build individual panels ---
grp_levels <- levels(other$plot_group)

panels <- lapply(1:nrow(bio_info), function(i) {
  var <- bio_info$var[i]
  title <- bio_info$title[i]
  ylab <- bio_info$ylab[i]

  d <- other %>% filter(!is.na(.data[[var]]), !is.infinite(.data[[var]]))

  # Pairwise Wilcoxon (Holm correction)
  pw <- pairwise.wilcox.test(d[[var]], d$plot_group, p.adjust.method = "holm")
  pairs <- expand.grid(g1 = grp_levels, g2 = grp_levels, stringsAsFactors = FALSE) %>%
    filter(match(g1, grp_levels) < match(g2, grp_levels))
  pairs$p <- sapply(1:nrow(pairs), function(j) pw$p.value[pairs$g2[j], pairs$g1[j]])
  pairs <- pairs %>% filter(p < 0.001) %>%
    mutate(span = match(g2, grp_levels) - match(g1, grp_levels)) %>%
    arrange(span)

  pairs$p_text <- rep("", nrow(pairs))

  ymax <- max(d[[var]], na.rm = TRUE)
  ymin <- min(d[[var]], na.rm = TRUE)
  yrange <- ymax - ymin

  p <- ggplot(d, aes(x = plot_group, y = .data[[var]], fill = plot_group, color = plot_group)) +
    geom_violin(alpha = 0.3, linewidth = 0.3, scale = "width", width = 0.7) +
    geom_jitter(width = 0.12, alpha = 0.35, size = 0.5) +
    geom_boxplot(width = 0.2, alpha = 0.3, outlier.shape = NA, fill = "white", color = "black") +
    scale_fill_manual(values = diag_colors, labels = legend_labels) +
    scale_color_manual(values = diag_colors, labels = legend_labels) +
    labs(title = title, x = NULL, y = ylab) +
    theme_sens

  # Add significance brackets
  if (nrow(pairs) > 0) {
    step <- yrange * 0.08
    base_y <- ymax + yrange * 0.06

    for (j in 1:nrow(pairs)) {
      p <- p + geom_signif(
        comparisons = list(c(pairs$g1[j], pairs$g2[j])),
        annotations = pairs$p_text[j],
        y_position = base_y + step * (j - 1),
        tip_length = 0.006,
        textsize = 2, vjust = -0.3, color = "gray30",
        size = 0.25
      )
    }

    top_y <- base_y + step * nrow(pairs)
    p <- p + coord_cartesian(ylim = c(ymin - yrange * 0.02, top_y + yrange * 0.02), clip = "off")
  }

  p
})

# --- Legend panel to occupy the 8th cell ---
legend_cell <- ggplot() +
  annotate("point", x = rep(0.35, 7), y = seq(0.92, 0.44, length.out = 7),
           color = unname(diag_colors), size = 3) +
  annotate("text", x = rep(0.41, 7), y = seq(0.92, 0.44, length.out = 7),
           label = unname(legend_labels), hjust = 0, size = sz_8pt) +
  annotate("text", x = 0.5, y = 0.34,
           label = "N = participants (mean of first-run hands).\nHorizontal brackets indicate pairwise\ncomparisons with p < 0.001\n(Holm-corrected Wilcoxon)",
           size = sz_7pt, color = "gray40", hjust = 0.5, vjust = 1) +
  xlim(0, 1) + ylim(0, 1) +
  theme_void() +
  theme(plot.margin = margin(10, 10, 10, 10))

# --- Combine into 4 rows x 2 columns (7 panels + legend cell) ---
all_panels <- c(panels, list(legend_cell))

combined <- wrap_plots(all_panels, ncol = 2) +
  plot_annotation(
    tag_levels = list(c("a", "b", "c", "d", "e", "f", "g", "")),
    theme = theme(
      plot.tag = element_text(size = 10)
    )
  )

fig_w_mm <- 180
fig_h_mm <- 220

ggsave(file.path(msfigdir, "sfigS6_sensitivity.png"), combined,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved sfigS6_sensitivity (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
