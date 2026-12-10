# =============================================================================
# Figure: NeurEx Clinical Validation
# Panel A: Heatmap (8 NeurEx panels x 10 biomarkers)
# =============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(readr)

source("scripts/00_setup.R")
select <- dplyr::select
summarize <- dplyr::summarize

sz_6pt <- 6 / .pt
sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt

# --- Load data ---
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))

# --- Build ms_clinic: matched NeuFUN-TS + NeurEx within 7 days, MS only ---
clinic_data <- read_csv(file.path(datadir, "clinical_neurex.csv"), show_col_types = FALSE) %>%
  mutate(clinic_date = as.Date(clinic_date))

neurex_panel_cols <- grep("^NeurEx_Panel_[0-9]+$", names(clinic_data), value = TRUE)

ms_clinic <- ms_first %>%
  mutate(test_date_d = as.Date(test_date)) %>%
  inner_join(clinic_data, by = "patientcode", relationship = "many-to-many") %>%
  mutate(date_diff = abs(as.numeric(test_date_d - clinic_date))) %>%
  filter(date_diff <= 7) %>%
  group_by(patientcode, hand) %>% slice_min(date_diff, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  filter(analysis_group %in% c("RR-MS", "SP-MS", "PP-MS"))

# --- Compute ALL correlations in-script from ms_clinic (matched sample) ---
# Approach: complete-case on all outcomes + 6 core biomarkers as baseline,
# then MET/composites computed on subset where available, no-floor further filtered.
clinician_vars <- c("edss", "snrs", "combiwise", "neurex_total")
flip_vars <- c("snrs")

core_6 <- c("norm_seq_impairment", "median_reaction_time_ms",
            "min_reaction_time_ms", "RTLa", "MSI", "SDI")

# --- Compute MSC-2 and MSC-6 composites ---
# Revision 1: MSC-2 / MSC-6 scored with the step-06b full-data weights
ms_clinic <- add_msc_scores(ms_clinic)

# --- Unified complete-case: all outcomes + all 7 biomarkers + both MSCs ---
all_outcomes <- c(clinician_vars, neurex_panel_cols)
all_outcomes <- all_outcomes[all_outcomes %in% names(ms_clinic)]

all_bios <- c("norm_seq_impairment", "median_reaction_time_ms",
              "min_reaction_time_ms", "RTLa", "median_drawing_duration_adj",
              "MSI", "SDI")

ms_clinic_cc <- ms_clinic %>%
  filter(if_all(all_of(all_outcomes), ~ !is.na(.x)),
         if_all(all_of(all_bios), ~ !is.na(.x) & !is.infinite(.x)),
         !is.na(olr_severity), !is.na(msc6_severity))

cat(sprintf("Complete-case N: %d\n", nrow(ms_clinic_cc)))

# --- Correlations: all 9 biomarkers on unified complete-case set ---
all_ext_vars <- c(clinician_vars, neurex_panel_cols)
all_ext_vars <- all_ext_vars[all_ext_vars %in% names(ms_clinic_cc)]

bio_vars <- c("norm_seq_impairment", "median_reaction_time_ms", "min_reaction_time_ms",
              "RTLa", "median_drawing_duration_adj", "MSI", "SDI",
              "olr_severity", "msc6_severity")

main_cors <- purrr::map_dfr(bio_vars, function(bv) {
  purrr::map_dfr(all_ext_vars, function(ev) {
    ct <- suppressWarnings(cor.test(ms_clinic_cc[[bv]], ms_clinic_cc[[ev]], method = "spearman"))
    rho_val <- as.numeric(ct$estimate)
    if (ev %in% flip_vars) rho_val <- -rho_val
    tibble(biomarker = bv, external = ev, n = nrow(ms_clinic_cc),
           rho = rho_val, p = ct$p.value)
  })
})

# --- Correlations: no-floor MSI/SDI (subset with non-floor values) ---
nofloor_cors <- purrr::map_dfr(c("MSI", "SDI"), function(bm) {
  d <- ms_clinic_cc %>% filter(.data[[bm]] > -3)
  cat(sprintf("%s no-floor N: %d\n", bm, nrow(d)))
  purrr::map_dfr(all_ext_vars, function(ev) {
    ct <- suppressWarnings(cor.test(d[[bm]], d[[ev]], method = "spearman"))
    rho_val <- as.numeric(ct$estimate)
    if (ev %in% flip_vars) rho_val <- -rho_val
    tibble(biomarker = paste0(bm, "_nofloor"), external = ev,
           n = nrow(d), rho = rho_val, p = ct$p.value)
  })
})

neurex_cors_full <- bind_rows(main_cors, nofloor_cors)
# Revision 1: one row per participant, BH-adjusted within the heatmap
# (scripts/revision/rev02_clinical_correlations.R); cells show q, not raw p.
neurex_cors_full <- rev02_cors("Clinical")
n_participants_heat <- max(neurex_cors_full$n)

# --- Panel A: Combined Heatmap (clinician-derived + NeurEx panels x 11 biomarkers) ---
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

# Selected NeurEx panels
neurex_selected <- c("NeurEx_Panel_01", "NeurEx_Panel_02", "NeurEx_Panel_07",
                     "NeurEx_Panel_08", "NeurEx_Panel_12")

neurex_display <- c(
  "NeurEx_Panel_01" = "Cognitive",
  "NeurEx_Panel_02" = "Pupils/Vision",
  "NeurEx_Panel_07" = "Pyramidal/Motor",
  "NeurEx_Panel_08" = "Upper extremity strength",
  "NeurEx_Panel_12" = "Cerebellar functions"
)

clinician_display <- c(
  "edss" = "EDSS",
  "snrs" = "(-) SNRS",
  "combiwise" = "CombiWISE",
  "neurex_total" = "NeurEx score"
)

# Helper to make a heatmap sub-panel (same approach as Figure 11)
make_heat_sub <- function(cors_df, ext_vars, ext_labels, show_x = TRUE, show_legend = TRUE) {
  df <- cors_df %>%
    filter(biomarker %in% bio_var_order, external %in% ext_vars) %>%
    mutate(
      biomarker = factor(biomarker, levels = bio_var_order),
      external = factor(external, levels = rev(ext_vars)),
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

  p <- ggplot(df, aes(x = biomarker, y = external)) +
    geom_tile(aes(fill = rho), color = "gray80", linewidth = 0.4) +
    geom_text(aes(label = rho_text, color = rho_color),
              size = sz_7pt, vjust = -0.2, show.legend = FALSE) +
    geom_text(aes(label = p_text, color = p_color),
              size = sz_6pt, vjust = 1.2, show.legend = FALSE) +
    scale_color_identity() +
    scale_fill_gradientn(
      colors = c("#FFFFFF", "#FEE5D9", "#FCBBA1", "#FC9272", "#FB6A4A", "#CB181D"),
      values = scales::rescale(c(0, 0.1, 0.2, 0.3, 0.45, 0.6), from = c(0, 0.6)),
      limits = c(0, 0.6), oob = scales::squish,
      name = "rho"
    ) +
    scale_x_discrete(labels = bio_display_labels[bio_var_order], position = "top") +
    scale_y_discrete(labels = ext_labels[ext_vars[length(ext_vars):1]]) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 8) +
    theme(
      axis.text.y = element_text(size = 7, color = "black"),
      panel.grid = element_blank(),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 8),
      legend.key.height = unit(0.6, "cm"),
      legend.key.width = unit(0.25, "cm"),
      plot.margin = margin(4, 4, 0, 4)
    )

  if (!show_x) {
    p <- p + theme(axis.text.x.top = element_blank(), axis.ticks.x = element_blank())
  } else {
    p <- p + theme(axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 7, color = "black", margin = margin(b = 2)))
  }
  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  } else {
    p <- p + theme(legend.position = "right")
  }
  p
}

heat_top <- make_heat_sub(neurex_cors_full, clinician_vars, clinician_display,
                          show_x = TRUE, show_legend = TRUE) +
  labs(y = "Clinical scores") +
  theme(axis.title.y = element_text(size = 7, color = "black", margin = margin(r = 4)))

heat_bot <- make_heat_sub(neurex_cors_full, neurex_selected, neurex_display,
                          show_x = FALSE, show_legend = FALSE) +
  labs(y = expression(NeurEx^TM ~ subscores)) +
  theme(axis.title.y = element_text(size = 7, color = "black", margin = margin(r = 4)))

panel_a <- (heat_top / heat_bot) +
  plot_layout(heights = c(4, 5), guides = "collect") +
  plot_annotation(title = sprintf("Clinical disability and neurological examination (N=%d participants)", n_participants_heat),
                  theme = theme(plot.title = element_text(size = 8, margin = margin(l = 10, t = 4, b = 4))))

# --- Panel B: MSI vs SDI scatter by NeurEx cognitive/coordination profile ---
# Quadrant split: Cognitive (Panel 01) > 2, Coordination (Panel 12) > 5
ms_clinic_quad <- ms_clinic %>%
  filter(!is.na(NeurEx_Panel_01), !is.na(NeurEx_Panel_12),
         MSI > -3, SDI > -3) %>%
  mutate(
    neurex_profile = case_when(
      NeurEx_Panel_01 <= 2 & NeurEx_Panel_12 <= 5 ~ "Both low",
      NeurEx_Panel_01 > 2  & NeurEx_Panel_12 <= 5 ~ "Cognitive high",
      NeurEx_Panel_01 <= 2 & NeurEx_Panel_12 > 5  ~ "Coordination high",
      TRUE ~ "Both high"
    ),
    neurex_profile = factor(neurex_profile,
                            levels = c("Both low", "Cognitive high",
                                       "Coordination high", "Both high"))
  )

# Revision 1: one point per participant (mean of the qualifying hands)
ms_clinic_quad <- ms_clinic_quad %>%
  group_by(patientcode) %>%
  summarise(MSI = mean(MSI), SDI = mean(SDI), neurex_profile = first(neurex_profile), .groups = "drop")
cat(sprintf("Panel B NeurEx profile scatter: N=%d participants\n", nrow(ms_clinic_quad)))

profile_colors <- c("Both low" = "#4CAF50", "Cognitive high" = "#FF7043",
                    "Coordination high" = "#42A5F5", "Both high" = "#AB47BC")

set.seed(42)
panel_b_main <- ggplot(ms_clinic_quad, aes(x = MSI, y = SDI,
                                            color = neurex_profile,
                                            fill = neurex_profile)) +
  geom_jitter(size = 1, alpha = 0.5, width = 0.02, height = 0.02) +
  stat_ellipse(level = 0.68, geom = "polygon", alpha = 0.08,
               linewidth = 0.5, show.legend = FALSE) +
  stat_ellipse(level = 0.68, geom = "path", linewidth = 0.5, linetype = "solid") +
  scale_color_manual(values = profile_colors, name = "NeurEx disability") +
  scale_fill_manual(values = profile_colors, name = "NeurEx disability", guide = "none") +
  scale_x_continuous(limits = c(-2.75, 0)) +
  scale_y_continuous(limits = c(-2, NA)) +
  annotate("text", x = Inf, y = -Inf, label = sprintf("N=%d participants", nrow(ms_clinic_quad)),
           hjust = 1.05, vjust = -0.5, size = sz_7pt, color = "gray30") +
  labs(x = "MSI (sequencing errors)", y = "SDI (drawing errors)") +
  theme_minimal(base_size = 8) +
  theme(
    axis.text = element_text(size = 7),
    axis.title.x = element_text(size = 7, margin = margin(t = 2)),
    axis.title.y = element_text(size = 7),
    legend.position = c(0.01, 0.01),
    legend.justification = c(0, 0),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(0.3, "cm"),
    legend.background = element_rect(fill = scales::alpha("white", 0.8), color = NA),
    plot.margin = margin(25, 4, 4, 4)
  )

# Inset: NeurEx Cognitive vs Coordination quadrant split (full cohort N=398)
ms_clinic_full_quad <- ms_clinic %>%
  filter(!is.na(NeurEx_Panel_01), !is.na(NeurEx_Panel_12)) %>%
  group_by(patientcode) %>%
  summarise(NeurEx_Panel_01 = mean(NeurEx_Panel_01), NeurEx_Panel_12 = mean(NeurEx_Panel_12), .groups = "drop") %>%
  mutate(
    neurex_profile = case_when(
      NeurEx_Panel_01 <= 2 & NeurEx_Panel_12 <= 5 ~ "Both low",
      NeurEx_Panel_01 > 2  & NeurEx_Panel_12 <= 5 ~ "Cognitive high",
      NeurEx_Panel_01 <= 2 & NeurEx_Panel_12 > 5  ~ "Coordination high",
      TRUE ~ "Both high"
    ),
    neurex_profile = factor(neurex_profile,
                            levels = c("Both low", "Cognitive high",
                                       "Coordination high", "Both high"))
  )

panel_b_inset <- ggplot(ms_clinic_full_quad, aes(x = NeurEx_Panel_01, y = NeurEx_Panel_12,
                                                  color = neurex_profile)) +
  geom_jitter(size = 0.4, alpha = 0.4, width = 0.2, height = 0.2) +
  geom_vline(xintercept = 2, linetype = "dashed", color = "gray40", linewidth = 0.3) +
  geom_hline(yintercept = 5, linetype = "dashed", color = "gray40", linewidth = 0.3) +
  scale_color_manual(values = profile_colors, guide = "none") +
  labs(x = "Cognitive", y = "Coordination") +
  theme_minimal(base_size = 6) +
  theme(
    axis.text = element_text(size = 5),
    axis.title = element_text(size = 6),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "gray70", linewidth = 0.3),
    plot.margin = margin(2, 2, 2, 2)
  )

# Combine main + inset
panel_b <- panel_b_main +
  inset_element(panel_b_inset, left = 0, bottom = 0.55, right = 0.35, top = 1)

# --- Panel C: Biomarker profiles by NeurEx severity tertiles ---
# Use pre-computed neurex_total (from all 17 NeurEx panels) from clinical data
# Revision 1: participant level (hands averaged) before the tertile split
ms_clinic <- ms_clinic %>%
  group_by(patientcode, analysis_group) %>%
  summarise(across(c(neurex_total, norm_seq_impairment, median_reaction_time_ms, min_reaction_time_ms,
                     RTLa, median_drawing_duration_adj, MSI, SDI, olr_severity, msc6_severity),
                   ~ mean(.x[is.finite(.x)], na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ ifelse(is.nan(.x), NA_real_, .x))) %>%
  mutate(severity_tertile = cut(neurex_total,
                                breaks = quantile(neurex_total, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
                                labels = c("Low", "Medium", "High"),
                                include.lowest = TRUE))

tertile_n <- ms_clinic %>% count(severity_tertile)
tertile_labels <- setNames(
  paste0(tertile_n$severity_tertile, " (N=", tertile_n$n, ")"),
  tertile_n$severity_tertile
)

# Select key biomarkers for profile
profile_bios <- c("norm_seq_impairment", "median_reaction_time_ms",
                  "min_reaction_time_ms", "RTLa",
                  "median_drawing_duration_adj", "MSI", "SDI",
                  "olr_severity", "msc6_severity")
profile_labels <- c("MSD", "Median RT", "iSMPT", "RTLa", "MET", "MSI", "SDI",
                    "MSC-2", "MSC-6")

profile_data <- ms_clinic %>%
  filter(!is.na(severity_tertile)) %>%
  select(severity_tertile, all_of(profile_bios)) %>%
  mutate(across(all_of(profile_bios), ~ scale(.x)[,1])) %>%
  pivot_longer(cols = all_of(profile_bios), names_to = "biomarker", values_to = "z_score") %>%
  filter(!is.na(z_score)) %>%
  group_by(severity_tertile, biomarker) %>%
  summarize(mean_z = mean(z_score), se_z = sd(z_score) / sqrt(n()), .groups = "drop") %>%
  mutate(biomarker = factor(biomarker, levels = profile_bios,
                            labels = profile_labels))

tertile_colors <- c("Low" = "#4CAF50", "Medium" = "#FF9800", "High" = "#D32F2F")

panel_c <- ggplot(profile_data, aes(x = biomarker, y = mean_z,
                                     color = severity_tertile, group = severity_tertile)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.3) +
  geom_line(linewidth = 0.5) +
  geom_pointrange(aes(ymin = mean_z - se_z, ymax = mean_z + se_z),
                  size = 0.3, linewidth = 0.4) +
  scale_color_manual(values = tertile_colors, labels = tertile_labels, name = NULL) +
  labs(title = "Biomarker profiles by NeurEx disability level",
       x = NULL, y = "Z-score", tag = "c") +
  theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(size = 8, margin = margin(l = 10, b = 4)),
    plot.title.position = "plot",
    axis.text.x = element_text(size = 7, color = "black", angle = 30, hjust = 1),
    axis.text.y = element_text(size = 7, color = "black"),
    axis.title = element_text(size = 8),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    legend.key.size = unit(0.3, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(4, 4, 4, 4),
    plot.tag = element_text(size = 10, margin = margin(b = -4))
  )

# --- Compose figure ---
panel_b_tagged <- wrap_elements(full = panel_b) +
  labs(tag = "b") +
  ggtitle("MSI/SDI dissociation by NeurEx profile") +
  theme(plot.tag = element_text(size = 10, margin = margin(b = -4)),
        plot.title = element_text(size = 8, margin = margin(l = 10, b = 2)),
        plot.title.position = "plot")

bottom_row <- (panel_b_tagged | panel_c) + plot_layout(widths = c(1.2, 1))
panel_a_wrapped <- wrap_elements(full = panel_a) +
  labs(tag = "a")
fig <- (panel_a_wrapped / bottom_row) +
  plot_layout(heights = c(0.60, 0.40)) &
  theme(plot.tag = element_text(size = 10))

fig_w_mm <- 180
fig_h_mm <- 155

ggsave(file.path(msfigdir, "fig7_clinical_neurex.png"), fig,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved fig7_clinical_neurex (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
cat(sprintf("N for NeurEx correlations: %d\n", nrow(ms_clinic)))
