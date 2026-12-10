# =============================================================================
# Figure: MRI Clinical Validation
# Panel A: Heatmap (5 MRI outcomes x 10 biomarkers, no COMRISv2-CombiWISE)
# Panels B-D: Scatter plots of key correlations
#   B: MSD vs COMRIS-CTD (strongest regular biomarker)
#   C: MSI (no floor) vs COMRIS-CTD (0-eliminated)
#   D: OLR composite vs Atrophy Severity
# =============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(readr)

source("scripts/00_setup.R")

sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt

# --- Load data ---
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))
ms_full_bio <- read_csv(file.path(csvdir, "biomarkers_all_trials.csv"), show_col_types = FALSE)

# Compute MSC-2 and MSC-6 composite severity
# Revision 1: MSC-2 / MSC-6 scored with the step-06b full-data weights
ms_first <- add_msc_scores(ms_first)

mri_vars_vec <- c("comris_ctd", "atrophy_severity_score",
                  "t2_lesion_load_score",
                  "lesion_load_brainstem_score", "lesion_load_cerebellum_score",
                  "lesion_load_medulla_score",
                  "lesion_atrophy_brainstem_score", "lesion_atrophy_cerebellum_score",
                  "lesion_atrophy_medulla_score")

mri_raw <- read_csv(file.path(datadir, "mri_scores.csv"), show_col_types = FALSE)
mri_data <- mri_raw %>%
  dplyr::select(trial_id, any_of(c(mri_vars_vec, "comrisv2_combiwise"))) %>%
  distinct(trial_id, .keep_all = TRUE)

ms_mri <- ms_first %>%
  left_join(mri_data, by = "trial_id") %>%
  filter(analysis_group %in% c("RR-MS", "SP-MS", "PP-MS"))

# Compute regional composites (require all components present)
ms_mri <- ms_mri %>%
  mutate(
    supratentorial_composite = ifelse(
      !is.na(t2_lesion_load_score) & !is.na(atrophy_severity_score),
      t2_lesion_load_score + atrophy_severity_score, NA_real_))

if (all(c("lesion_load_brainstem_score", "lesion_load_cerebellum_score",
           "lesion_load_medulla_score") %in% names(ms_mri))) {
  ms_mri <- ms_mri %>% mutate(
    infratentorial_ll_composite = ifelse(
      !is.na(lesion_load_brainstem_score) & !is.na(lesion_load_cerebellum_score) &
        !is.na(lesion_load_medulla_score),
      lesion_load_brainstem_score + lesion_load_cerebellum_score +
        lesion_load_medulla_score, NA_real_))
} else {
  ms_mri$infratentorial_ll_composite <- NA_real_
}

if (all(c("lesion_atrophy_brainstem_score", "lesion_atrophy_cerebellum_score",
           "lesion_atrophy_medulla_score") %in% names(ms_mri))) {
  ms_mri <- ms_mri %>% mutate(
    infratentorial_atrophy_composite = ifelse(
      !is.na(lesion_atrophy_brainstem_score) & !is.na(lesion_atrophy_cerebellum_score) &
        !is.na(lesion_atrophy_medulla_score),
      lesion_atrophy_brainstem_score + lesion_atrophy_cerebellum_score +
        lesion_atrophy_medulla_score, NA_real_))
} else {
  ms_mri$infratentorial_atrophy_composite <- NA_real_
}

ms_mri <- ms_mri %>% mutate(
  infratentorial_la_composite = ifelse(
    !is.na(infratentorial_ll_composite) & !is.na(infratentorial_atrophy_composite),
    infratentorial_ll_composite + infratentorial_atrophy_composite, NA_real_)
)

# All MRI vars for heatmap (individual + composites)
mri_vars_vec <- c("comris_ctd", "atrophy_severity_score", "t2_lesion_load_score",
                  "lesion_load_brainstem_score", "lesion_load_cerebellum_score",
                  "lesion_load_medulla_score",
                  "lesion_atrophy_brainstem_score", "lesion_atrophy_cerebellum_score",
                  "lesion_atrophy_medulla_score",
                  "supratentorial_composite",
                  "infratentorial_ll_composite", "infratentorial_atrophy_composite",
                  "infratentorial_la_composite")

# --- Compute ALL heatmap correlations in-script ---
# Unified complete-case: all MRI outcomes + all 7 biomarkers + both MSCs
mri_vars_available <- intersect(mri_vars_vec, names(ms_mri))
mri_vars_available <- mri_vars_available[
  sapply(mri_vars_available, function(v) !all(is.na(ms_mri[[v]])))
]

all_bios <- c("norm_seq_impairment", "median_reaction_time_ms",
              "min_reaction_time_ms", "RTLa", "median_drawing_duration_adj",
              "MSI", "SDI")

ms_mri_cc <- ms_mri %>%
  filter(if_all(all_of(mri_vars_available), ~ !is.na(.x)),
         if_all(all_of(all_bios), ~ !is.na(.x) & !is.infinite(.x)),
         !is.na(olr_severity), !is.na(msc6_severity))

cat(sprintf("Complete-case N: %d\n", nrow(ms_mri_cc)))

# Correlations: all 9 biomarkers on unified set
bio_vars <- c("norm_seq_impairment", "median_reaction_time_ms", "min_reaction_time_ms",
              "RTLa", "median_drawing_duration_adj", "MSI", "SDI",
              "olr_severity", "msc6_severity")

main_cors <- purrr::map_dfr(bio_vars, function(bv) {
  purrr::map_dfr(mri_vars_available, function(ev) {
    ct <- suppressWarnings(cor.test(ms_mri_cc[[bv]], ms_mri_cc[[ev]], method = "spearman"))
    tibble(biomarker = bv, external = ev, n = nrow(ms_mri_cc),
           rho = as.numeric(ct$estimate), p = ct$p.value)
  })
})

# No-floor correlations (subset with non-floor values)
nofloor_cors <- purrr::map_dfr(c("MSI", "SDI"), function(bm) {
  d <- ms_mri_cc %>% filter(.data[[bm]] > -3)
  cat(sprintf("%s no-floor N: %d\n", bm, nrow(d)))
  purrr::map_dfr(mri_vars_available, function(ev) {
    ct <- suppressWarnings(cor.test(d[[bm]], d[[ev]], method = "spearman"))
    tibble(biomarker = paste0(bm, "_nofloor"), external = ev,
           n = nrow(d), rho = as.numeric(ct$estimate), p = ct$p.value)
  })
})

mri_cors_full <- bind_rows(main_cors, nofloor_cors)
# Revision 1: one row per participant, BH-adjusted within the heatmap
# (scripts/revision/rev02_clinical_correlations.R); cells show q, not raw p.
mri_cors_full <- rev02_cors("MRI")
n_participants_heat <- max(mri_cors_full$n)

# --- Panel A: MRI Heatmap ---
bio_var_order <- c("norm_seq_impairment", "median_reaction_time_ms",
                   "min_reaction_time_ms", "RTLa",
                   "median_drawing_duration_adj",
                   "MSI", "SDI", "MSI_nofloor", "SDI_nofloor",
                   "olr_severity", "msc6_severity")

bio_display_labels <- c(
  "norm_seq_impairment" = "MSD",
  "median_reaction_time_ms" = "Median RT",
  "min_reaction_time_ms" = "iSMPT",
  "RTLa" = "RTLa",
  "median_drawing_duration_adj" = "MET",
  "MSI" = "MSI",
  "SDI" = "SDI",
  "MSI_nofloor" = "MSI\n(no floor)",
  "SDI_nofloor" = "SDI\n(no floor)",
  "olr_severity" = "MSC-2",
  "msc6_severity" = "MSC-6"
)

mri_var_order <- c("comris_ctd",
                   "atrophy_severity_score", "t2_lesion_load_score",
                   "infratentorial_atrophy_composite",
                   "lesion_atrophy_brainstem_score",
                   "lesion_atrophy_cerebellum_score",
                   "lesion_atrophy_medulla_score")
mri_display <- c(
  "comris_ctd" = "COMRIS-CTD",
  "atrophy_severity_score" = "Supratentorial brain atrophy",
  "t2_lesion_load_score" = "Supratentorial T2 lesion load",
  "infratentorial_atrophy_composite" = "Infratentorial brain atrophy",
  "lesion_atrophy_brainstem_score" = "  Brainstem atrophy",
  "lesion_atrophy_cerebellum_score" = "  Cerebellum atrophy",
  "lesion_atrophy_medulla_score" = "  Medulla atrophy"
)

sz_6pt <- 6 / .pt

df_heat <- mri_cors_full %>%
  filter(biomarker %in% bio_var_order, external %in% mri_var_order) %>%
  mutate(
    biomarker = factor(biomarker, levels = bio_var_order),
    sig = p < 0.05,
    rho_text = sprintf("%.2f", rho),
    p_text = case_when(
      p < 1e-99 ~ "q<1e-99",
      p >= 0.01 ~ sprintf("q=%.2f", p),
      TRUE ~ sprintf("q=%.0e", p)
    ),
    rho_color = ifelse(sig, "black", "gray60"),
    p_color = ifelse(sig, ifelse(abs(rho) >= 0.8 * max(abs(rho)), "gray92", "gray30"), "gray60")
  )

# Numeric y positions with small gaps below COMRIS-CTD and below T2 lesion load
y_positions <- c(
  "lesion_atrophy_medulla_score" = 1,
  "lesion_atrophy_cerebellum_score" = 2,
  "lesion_atrophy_brainstem_score" = 3,
  "infratentorial_atrophy_composite" = 4,
  "t2_lesion_load_score" = 5.2,
  "atrophy_severity_score" = 6.2,
  "comris_ctd" = 7.4
)
df_heat$y_pos <- y_positions[df_heat$external]

panel_a <- ggplot(df_heat, aes(x = biomarker, y = y_pos)) +
  geom_tile(aes(fill = rho), color = "gray80", linewidth = 0.4, height = 1) +
  geom_text(aes(label = rho_text, color = rho_color),
            size = sz_7pt, vjust = -0.2, show.legend = FALSE) +
  geom_text(aes(label = p_text, color = p_color),
            size = sz_6pt, vjust = 1.2, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradientn(
    colors = c("#FFFFFF", "#FEE5D9", "#FCBBA1", "#FC9272", "#FB6A4A", "#CB181D"),
    values = scales::rescale(c(0, 0.05, 0.1, 0.2, 0.3, 0.45), from = c(0, 0.45)),
    limits = c(0, 0.45), oob = scales::squish,
    name = "rho"
  ) +
  scale_x_discrete(labels = bio_display_labels[bio_var_order], position = "top") +
  scale_y_continuous(
    breaks = y_positions[rev(mri_var_order)],
    labels = mri_display[rev(mri_var_order)],
    expand = expansion(mult = c(0.04, 0.04))
  ) +
  labs(title = sprintf("MRI semi-quantitative outcomes (N=%d participants)", n_participants_heat), x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(size = 8, margin = margin(l = 10, b = 4)),
    plot.title.position = "plot",
    axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 7, color = "black", margin = margin(b = -4)),
    axis.text.y = element_text(size = 7, color = "black"),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    legend.key.height = unit(0.6, "cm"),
    legend.key.width = unit(0.25, "cm"),
    plot.margin = margin(4, 4, 4, 4)
  )

# --- Panel B: Supratentorial vs Infratentorial Atrophy by speed-accuracy quadrant ---
# Revision 1: quadrants are assigned exactly as in Figure 5f - one value per
# participant (hands averaged), zero-error participants included, boundaries at
# the HD medians of Median RT and MSI (HD with at least one sequencing error).
hd_sa <- ms_first %>% filter(analysis_group == "HD", !is.na(MSI), MSI > -3) %>%
  group_by(patientcode) %>%
  summarise(rt = mean(median_reaction_time_ms), MSI = mean(MSI), .groups = "drop")
hd_rt_q <- median(hd_sa$rt); hd_msi_q <- median(hd_sa$MSI)
ms_mri_quad <- ms_mri %>%
  filter(!is.na(median_reaction_time_ms), !is.na(MSI),
         !is.na(atrophy_severity_score), !is.na(infratentorial_atrophy_composite)) %>%
  group_by(patientcode, analysis_group) %>%
  summarise(median_reaction_time_ms = mean(median_reaction_time_ms), MSI = mean(MSI),
            atrophy_severity_score = mean(atrophy_severity_score),
            infratentorial_atrophy_composite = mean(infratentorial_atrophy_composite), .groups = "drop") %>%
  mutate(quadrant = case_when(
    median_reaction_time_ms <= hd_rt_q & MSI <= hd_msi_q ~ "Fast+Accurate",
    median_reaction_time_ms >  hd_rt_q & MSI <= hd_msi_q ~ "Slow+Accurate (compensating)",
    median_reaction_time_ms <= hd_rt_q & MSI >  hd_msi_q ~ "Fast+Inaccurate (impulsive)",
    TRUE ~ "Slow+Inaccurate (global deficit)"))

quad_colors <- c(
 "Fast+Accurate" = "#27ae60",
 "Slow+Accurate (compensating)" = "#2980b9",
 "Fast+Inaccurate (impulsive)" = "#f39c12",
 "Slow+Inaccurate (global deficit)" = "#c0392b"
)

ms_mri_quad <- ms_mri_quad %>%
  filter(quadrant %in% names(quad_colors)) %>%
  mutate(quadrant = factor(quadrant, levels = names(quad_colors)))

cat(sprintf("Panel B quadrant participants: %d\n", nrow(ms_mri_quad)))

# Correlation stat for annotation
ct_b <- suppressWarnings(cor.test(ms_mri_quad$atrophy_severity_score,
                                  ms_mri_quad$infratentorial_atrophy_composite,
                                  method = "spearman"))
stat_label_b <- sprintf("N=%d, rho=%.2f, p=%.1e",
                        nrow(ms_mri_quad), ct_b$estimate, ct_b$p.value)

# B-left: Scatter + 68% CI ellipses
set.seed(42)
panel_b_left <- ggplot(ms_mri_quad, aes(x = atrophy_severity_score,
                                         y = infratentorial_atrophy_composite,
                                         color = quadrant, fill = quadrant)) +
  geom_jitter(size = 0.7, alpha = 0.3, width = 0.15, height = 0.15) +
  stat_ellipse(level = 0.68, geom = "polygon", alpha = 0.10,
               linewidth = 0.5, show.legend = FALSE) +
  stat_ellipse(level = 0.68, geom = "path", linewidth = 0.5, linetype = "solid") +
  scale_color_manual(values = quad_colors, name = NULL) +
  scale_fill_manual(values = quad_colors, name = NULL, guide = "none") +
  annotate("text", x = Inf, y = -Inf, label = sprintf("N=%d participants", nrow(ms_mri_quad)),
           hjust = 1.05, vjust = -0.5, size = sz_7pt, color = "gray30") +
  scale_x_continuous(limits = c(-0.5, NA), oob = scales::squish) +
  scale_y_continuous(limits = c(NA, 11), oob = scales::squish) +   # headroom for the 2x2 legend
  labs(x = "Supratentorial brain atrophy",
       y = "Infratentorial brain atrophy") +
  theme_minimal(base_size = 8) +
  theme(
    axis.text = element_text(size = 7),
    axis.title = element_text(size = 7),
    legend.position = "none",
    plot.margin = margin(4, 4, 0, 4)
  )

# Compute centroids for both groupings
centroids <- ms_mri_quad %>%
  group_by(quadrant) %>%
  summarise(
    n = n(),
    x_mean = mean(atrophy_severity_score),
    x_se = sd(atrophy_severity_score) / sqrt(n()),
    y_mean = mean(infratentorial_atrophy_composite),
    y_se = sd(infratentorial_atrophy_composite) / sqrt(n()),
    .groups = "drop"
  )

diag_colors <- c("RR-MS" = "#e67e22", "SP-MS" = "#1f77b4", "PP-MS" = "#9467bd")
centroids_dx <- ms_mri_quad %>%
  group_by(analysis_group) %>%
  summarise(
    n = n(),
    x_mean = mean(atrophy_severity_score),
    x_se = sd(atrophy_severity_score) / sqrt(n()),
    y_mean = mean(infratentorial_atrophy_composite),
    y_se = sd(infratentorial_atrophy_composite) / sqrt(n()),
    .groups = "drop"
  )

# Shared axes for middle + right centroid plots
centroid_x_all <- c(centroids$x_mean - centroids$x_se,
                    centroids$x_mean + centroids$x_se,
                    centroids_dx$x_mean - centroids_dx$x_se,
                    centroids_dx$x_mean + centroids_dx$x_se)
centroid_y_all <- c(centroids$y_mean - centroids$y_se,
                    centroids$y_mean + centroids$y_se,
                    centroids_dx$y_mean - centroids_dx$y_se,
                    centroids_dx$y_mean + centroids_dx$y_se)
centroid_xlim <- c(min(centroid_x_all) - 0.2, max(centroid_x_all) + 0.2)
# Headroom above the data for the in-panel (transparent) legends
centroid_ylim <- c(min(centroid_y_all) - 0.2, max(centroid_y_all) + 1.6)

panel_b_right <- ggplot(centroids, aes(x = x_mean, y = y_mean, color = quadrant)) +
  geom_errorbar(aes(ymin = y_mean - y_se, ymax = y_mean + y_se),
                width = 0.05, linewidth = 0.5) +
  geom_errorbarh(aes(xmin = x_mean - x_se, xmax = x_mean + x_se),
                 height = 0.05, linewidth = 0.5) +
  geom_point(aes(size = n), alpha = 0.8) +
  geom_label(aes(label = sprintf("N=%d", n)), size = sz_6pt,
             nudge_x = 0.15, hjust = 0, vjust = 0.5,
             fill = scales::alpha("white", 0.5), label.size = 0, alpha = 0.6,
             show.legend = FALSE) +
  scale_color_manual(values = quad_colors, name = NULL) +
  scale_size_continuous(range = c(2.5, 7), guide = "none") +
  coord_cartesian(xlim = centroid_xlim, ylim = centroid_ylim) +
  labs(x = "Supratentorial brain atrophy",
       y = "Infratentorial brain atrophy") +
  theme_minimal(base_size = 8) +
  theme(
    axis.text = element_text(size = 7),
    axis.title = element_text(size = 7),
    legend.position = "none",
    plot.margin = margin(4, 4, 0, 4)
  )

# B-far-right: Group centroids by diagnosis (RR-MS, SP-MS, PP-MS)
# Labels offset vertically by diagnosis so the near-coincident SP-MS / PP-MS centroids stay readable
centroids_dx <- centroids_dx %>%
  mutate(label_y = y_mean + dplyr::case_when(analysis_group == "SP-MS" ~ 0.35,
                                             analysis_group == "PP-MS" ~ -0.35, TRUE ~ 0))
panel_b_far_right <- ggplot(centroids_dx, aes(x = x_mean, y = y_mean, color = analysis_group)) +
  geom_errorbar(aes(ymin = y_mean - y_se, ymax = y_mean + y_se),
                width = 0.05, linewidth = 0.5) +
  geom_errorbarh(aes(xmin = x_mean - x_se, xmax = x_mean + x_se),
                 height = 0.05, linewidth = 0.5) +
  geom_point(aes(size = n), alpha = 0.8) +
  geom_label(aes(y = label_y, label = sprintf("N=%d", n)), size = sz_6pt,
             nudge_x = 0.15, hjust = 0, vjust = 0.5,
             fill = scales::alpha("white", 0.5), label.size = 0, alpha = 0.6,
             show.legend = FALSE) +
  scale_color_manual(values = diag_colors, name = "Diagnosis") +
  scale_size_continuous(range = c(2.5, 7), guide = "none") +
  coord_cartesian(xlim = centroid_xlim, ylim = centroid_ylim) +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(x = "Supratentorial brain atrophy",
       y = "Infratentorial brain atrophy") +
  theme_minimal(base_size = 8) +
  theme(
    axis.text = element_text(size = 7),
    axis.title = element_text(size = 7),
    legend.position = c(0.01, 1.05),
    legend.justification = c(0, 1),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(0.3, "cm"),
    legend.background = element_rect(fill = "white", color = NA, linewidth = 0),
    plot.margin = margin(4, 4, 0, 4)
  )

# --- Compose figure ---
panel_a <- panel_a + labs(tag = "a")

# Short legend labels for panel B
quad_labels_short <- c(
  "Fast+Accurate" = "Fast+Accurate",
  "Slow+Accurate (compensating)" = "Slow+Accurate",
  "Fast+Inaccurate (impulsive)" = "Fast+Inaccurate",
  "Slow+Inaccurate (global deficit)" = "Slow+Inaccurate"
)

# An ellipse needs at least 4 points; a quadrant with fewer is drawn as solid
# points and noted on the panel instead of silently missing its ellipse.
small_q <- ms_mri_quad %>% count(quadrant) %>% filter(n < 4)
if (nrow(small_q) > 0) {
  panel_b_left <- panel_b_left +
    geom_point(data = ms_mri_quad %>% filter(quadrant %in% small_q$quadrant),
               size = 1.4, alpha = 0.95, show.legend = FALSE) +
    NULL
}
quad_labels_left <- quad_labels_short   # the N<4 / no-ellipse note goes in the figure legend text
panel_b_left <- panel_b_left +
  scale_color_manual(values = quad_colors, labels = quad_labels_left, name = "Speed-accuracy") +
  scale_fill_manual(values = quad_colors, labels = quad_labels_short, name = NULL, guide = "none") +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 2.5, alpha = 1))) +   # 2x2, as in the middle panel
  theme(legend.position = c(0.01, 1.05),
        legend.justification = c(0, 1),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm"),
        legend.key = element_blank(),
        legend.background = element_rect(fill = "white", color = NA, linewidth = 0))

panel_b_right <- panel_b_right +
  scale_color_manual(values = quad_colors, labels = quad_labels_short, name = "Speed-accuracy") +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 2.5, alpha = 1))) +   # 2x2: clears the data
  theme(legend.position = c(0.01, 1.05),
        legend.justification = c(0, 1),
        legend.key = element_blank(),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm"),
        legend.background = element_rect(fill = "white", color = NA, linewidth = 0))

panel_b_combined <- (panel_b_left | panel_b_right | panel_b_far_right) +
  plot_layout(widths = c(1.2, 1, 1)) +
  plot_annotation(title = " ") &
  theme(plot.title = element_text(size = 4, margin = margin(0, 0, 0, 0)))

panel_b_wrapped <- wrap_elements(full = panel_b_combined) + labs(tag = "b")

fig <- (panel_a / panel_b_wrapped) +
  plot_layout(heights = c(1, 0.85)) &
  theme(plot.tag = element_text(size = 10))

fig_w_mm <- 180
fig_h_mm <- 132

ggsave(file.path(msfigdir, "fig6_clinical_mri.png"), fig,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved fig6_clinical_mri (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
