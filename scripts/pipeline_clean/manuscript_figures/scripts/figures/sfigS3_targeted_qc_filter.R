# =============================================================================
# Supplementary Figure: Targeted QC Filter
#
# Panel layout:
#   A) Filter criteria table (text panel)
#   B) Barplot: Primary vs Targeted filter effect sizes
#   C) Example: within-subject outlier run (MSD, as the flag is defined)
#   D) Example: high CV trial
# =============================================================================

source("scripts/00_setup.R")
select <- dplyr::select
summarize <- dplyr::summarize

ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))

# --- Parse flags and define targeted filter ---
pool <- ms_trials %>% filter(qc_status != "fail")

other_flags <- c("qc_extreme_rt", "qc_mad_outlier", "qc_floor",
                 "qc_insufficient", "qc_learning_flag")

pool <- pool %>%
  mutate(
    n_other_flags = rowSums(across(all_of(other_flags))),
    exclude_targeted = qc_within_subj | qc_high_cv | (n_other_flags >= 3)
  )

sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt

# =============================================================================
# Panel A: Filter criteria (text-based table using ggplot)
# =============================================================================

criteria_df <- data.frame(
  Flag = c(
    "Within-subj outlier",
    "High CV",
    "Extreme RT",
    "MAD outlier",
    "Floor perform.",
    "Insufficient data"
  ),
  Definition = c(
    "MSD > 2 SD from the participant's\nown mean for that hand (>= 3 runs)",
    "Within-run CV of\nreaction time > 1.5",
    "Median RT > 3x group MAD\nfrom group median",
    "Outlier on >= 2 biomarkers\nsimultaneously (MAD-based)",
    "Zero complete sequences\nor zero correct strokes",
    "Fewer than 5 valid\nreaction times"
  ),
  Action = c(
    "Always exclude",
    "Always exclude",
    "Only if >= 3\nflags total",
    "Only if >= 3\nflags total",
    "Only if >= 3\nflags total",
    "Only if >= 3\nflags total"
  ),
  stringsAsFactors = FALSE
)

panel_a_tbl <- tableGrob(
  criteria_df,
  rows = NULL,
  cols = c("QC Flag", "Definition", "Action"),
  theme = ttheme_minimal(
    base_size = 7,
    padding = unit(c(4, 2.5), "mm"),
    core = list(
      fg_params = list(hjust = 0, x = 0.02),
      bg_params = list(fill = c(rep("#e8f5e9", 2), rep("#fff3e0", 4)))
    ),
    colhead = list(
      fg_params = list(hjust = 0, x = 0.02, fontface = "plain"),
      bg_params = list(fill = "#eeeeee")
    )
  )
)
panel_a_tbl$widths <- unit(c(0.28, 0.48, 0.24), "npc")

panel_a <- ggplot() + theme_void() +
  annotation_custom(panel_a_tbl, xmin = -0.2, xmax = 1.05, ymin = -0.05, ymax = 0.88) +
  labs(title = "Suspect flag criteria and targeted filter action") +
  theme(plot.title = element_text(size = 8, margin = margin(l = 10, b = 4)),
        plot.margin = margin(4, 6, 4, 6))

# =============================================================================
# Panel B: Effect size comparison barplot (Primary vs Targeted)
# =============================================================================

primary_first <- pool %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  slice(1) %>%
  ungroup()

targeted_first <- pool %>%
  filter(!exclude_targeted) %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  slice(1) %>%
  ungroup()

qc_comparison <- map_dfr(seq_along(bio_vars), function(i) {
  v <- bio_vars[i]
  label <- bio_labels[i]

  compute_r <- function(dat) {
    d <- dat %>% filter(!is.na(.data[[v]]), analysis_group %in% c("HD", "SP-MS"))
    if (nrow(d) < 10) return(NA_real_)
    wt <- wilcox.test(reformulate("analysis_group", v), data = d)
    abs(qnorm(wt$p.value / 2)) / sqrt(nrow(d))
  }

  tibble(biomarker = label, r_Primary = compute_r(primary_first),
         r_Targeted = compute_r(targeted_first))
})

short_labels <- c("MSD", "Median RT", "iSMPT", "RTLa", "MET", "MSI", "SDI")

plot_data_d <- qc_comparison %>%
  mutate(biomarker_short = short_labels) %>%
  tidyr::pivot_longer(cols = c(r_Primary, r_Targeted),
                      names_to = "approach", values_to = "r") %>%
  mutate(approach = factor(approach,
           levels = c("r_Primary", "r_Targeted"),
           labels = c(sprintf("Primary (N=%d)", nrow(primary_first)),
                      sprintf("Targeted (N=%d)", nrow(targeted_first)))),
         biomarker_short = factor(biomarker_short, levels = rev(short_labels)))

panel_b <- ggplot(plot_data_d, aes(x = biomarker_short, y = r, fill = approach)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
  coord_flip() +
  scale_fill_manual(values = c("#1f77b4", "#2ca02c")) +
  labs(title = "Group separation: Primary vs Targeted filter",
       x = "", y = "Wilcoxon r (HD vs SP-MS)", fill = "") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  theme_minimal(base_size = 8) +
  theme(legend.position = c(0.78, 0.1),
        legend.direction = "vertical",
        legend.background = element_rect(fill = "white", color = NA),
        legend.title = element_blank(),
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.25, "cm"),
        panel.grid.major.y = element_blank(),
        plot.title = element_text(size = 8, margin = margin(l = 10, b = 4)),
        axis.text = element_text(size = 7),
        axis.title = element_text(size = 8))

# =============================================================================
# Panel C: Example within-subject outlier
# =============================================================================

# Revision 1: the within-subject flag (step 05) is defined on MSD, with the
# mean and SD over all runs of that hand; the example now shows exactly that
# (the submitted panel plotted Median RT, which the flag does not use).
hand_stats <- ms_trials %>%
  group_by(patientcode, hand) %>%
  summarise(pat_mean_msd = mean(norm_seq_impairment, na.rm = TRUE),
            pat_sd_msd = sd(norm_seq_impairment, na.rm = TRUE), .groups = "drop")
candidate_patients <- pool %>%
  group_by(patientcode, hand) %>%
  filter(n() >= 5) %>%
  ungroup() %>%
  left_join(hand_stats, by = c("patientcode", "hand")) %>%
  mutate(msd_z = abs((norm_seq_impairment - pat_mean_msd) / pat_sd_msd))

rt_outlier_trials <- candidate_patients %>%
  filter(qc_within_subj) %>%
  arrange(desc(msd_z))

if (nrow(rt_outlier_trials) > 0) {
  ex_patient <- rt_outlier_trials$patientcode[1]
  ex_hand <- rt_outlier_trials$hand[1]

  ex_data <- candidate_patients %>%
    filter(patientcode == ex_patient, hand == ex_hand) %>%
    arrange(test_date) %>%
    mutate(trial_num = row_number(),
           outlier = ifelse(qc_within_subj, "Excluded (> 2 SD)", "Retained"))

  patient_mean <- ex_data$pat_mean_msd[1]
  patient_sd <- ex_data$pat_sd_msd[1]

  panel_c <- ggplot(ex_data, aes(x = trial_num, y = norm_seq_impairment)) +
    geom_hline(yintercept = patient_mean, linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_hline(yintercept = patient_mean + 2 * patient_sd, linetype = "dotted", color = "red", linewidth = 0.4) +
    geom_hline(yintercept = max(0, patient_mean - 2 * patient_sd), linetype = "dotted", color = "red", linewidth = 0.4) +
    geom_line(color = "grey60", linewidth = 0.3) +
    geom_point(aes(color = outlier, shape = outlier), size = 1.5) +
    scale_color_manual(values = c("Excluded (> 2 SD)" = "#d62728", "Retained" = "#1f77b4")) +
    scale_shape_manual(values = c("Excluded (> 2 SD)" = 17, "Retained" = 16)) +
    annotate("text", x = max(ex_data$trial_num) * 0.75, y = patient_mean + 2 * patient_sd,
             label = "+2 SD", vjust = -0.5, size = sz_7pt, color = "red") +
    annotate("text", x = max(ex_data$trial_num) * 0.75,
             y = max(0, patient_mean - 2 * patient_sd),
             label = "-2 SD", vjust = 1.5, size = sz_7pt, color = "red") +
    annotate("label", x = max(ex_data$trial_num), y = patient_mean,
             label = "Participant mean", hjust = 1, vjust = 0.5, size = sz_7pt, color = "grey40",
             fill = "white", label.size = 0, label.padding = unit(0.6, "mm")) +
    scale_y_continuous(expand = expansion(mult = c(0.15, 0.05))) +
    coord_cartesian(clip = "off") +
    labs(x = "Run number", y = "MSD",
         title = sprintf("Within-subject outlier (Participant A, %s hand)", ex_hand),
         color = "", shape = "") +
    theme_minimal(base_size = 8) +
    theme(legend.position = c(0.8, 0.85),
          legend.direction = "vertical",
          legend.background = element_rect(fill = "white", color = NA),
          legend.title = element_blank(),
          legend.text = element_text(size = 7),
          legend.key.size = unit(0.25, "cm"),
          plot.title = element_text(size = 8, margin = margin(l = 10, b = 4)),
          axis.text = element_text(size = 7),
          axis.title = element_text(size = 8))
} else {
  panel_c <- ggplot() + annotate("text", x=0.5, y=0.5, label="No example available") + theme_void()
}

# =============================================================================
# Panel D: Example high CV trial
# =============================================================================

high_cv_examples <- pool %>%
  filter(qc_high_cv) %>%
  arrange(desc(cv_reaction_time))

if (nrow(high_cv_examples) > 0) {
  cv_patients <- pool %>%
    filter(patientcode %in% high_cv_examples$patientcode) %>%
    group_by(patientcode, hand) %>%
    summarize(has_high = any(qc_high_cv), has_normal = any(!qc_high_cv & qc_status == "pass"),
              .groups = "drop") %>%
    filter(has_high & has_normal)

  if (nrow(cv_patients) > 0) {
    cv_pat <- cv_patients$patientcode[1]
    cv_hand <- cv_patients$hand[1]

    cv_data <- pool %>%
      filter(patientcode == cv_pat, hand == cv_hand) %>%
      arrange(test_date) %>%
      mutate(trial_num = row_number(),
             status = case_when(
               qc_high_cv ~ "High CV",
               qc_status == "pass" ~ "Normal CV",
               TRUE ~ "Other"
             ))

    panel_d <- ggplot(cv_data, aes(x = trial_num, y = cv_reaction_time)) +
      geom_hline(yintercept = 1.5, linetype = "dashed", color = "red", linewidth = 0.4) +
      geom_col(aes(fill = status), width = 0.7, alpha = 0.8) +
      scale_fill_manual(values = c("High CV" = "#d62728",
                                   "Normal CV" = "#1f77b4",
                                   "Other" = "#ff7f0e")) +
      annotate("text", x = max(cv_data$trial_num) * 0.45, y = 1.55,
               label = "CV threshold = 1.5", size = sz_7pt, color = "red", vjust = -0.3) +
      labs(x = "Run number", y = "CV of Reaction Time",
           title = sprintf("High coefficient of variation (Participant B, %s hand)", cv_hand),
           fill = "") +
      theme_minimal(base_size = 8) +
      theme(legend.position = c(0.72, 0.6),
            legend.direction = "vertical",
            legend.background = element_rect(fill = "white", color = NA),
            legend.title = element_blank(),
            legend.text = element_text(size = 7),
            legend.key.size = unit(0.25, "cm"),
            plot.title = element_text(size = 8, margin = margin(l = 10, b = 4)),
            axis.text = element_text(size = 7),
            axis.title = element_text(size = 8))
  } else {
    panel_d <- ggplot() + annotate("text", x=0.5, y=0.5, label="No paired example") + theme_void()
  }
} else {
  panel_d <- ggplot() + annotate("text", x=0.5, y=0.5, label="No high CV examples") + theme_void()
}

# =============================================================================
# Combine into multi-panel figure
# =============================================================================

top_row <- (panel_a | panel_b) + plot_layout(widths = c(1.2, 1))
bot_row <- (panel_c | panel_d) + plot_layout(widths = c(1, 1))

fig <- (top_row / bot_row) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.tag = element_text(size = 10)
    )
  ) &
  theme(plot.title.position = "plot")

fig_w_mm <- 180
fig_h_mm <- 128

ggsave(file.path(msfigdir, "sfigS3_targeted_qc_filter.png"), fig,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved sfigS3_targeted_qc_filter (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
