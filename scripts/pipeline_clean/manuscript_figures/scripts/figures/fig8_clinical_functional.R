# =============================================================================
# Figure 11: Functional/Clinical Validation
# Panel A: Heatmap (7 functional outcomes x 11 biomarkers) with visual gap
# Panel B: Scatter plots of cognitive convergence
#   B1: MSC-2 vs (-) SDMT score
#   B2: MSC-2 vs Spatial memory score
#   B3: RTLa vs DynamicSRLa
# =============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(readr)

source("scripts/00_setup.R")

sz_6pt <- 6 / .pt
sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt

# --- Load data ---
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))

# --- Compute MSC-2 and MSC-6 composite severity ---
# Revision 1: MSC-2 / MSC-6 scored with the step-06b full-data weights
ms_first <- add_msc_scores(ms_first)

# --- Load clinical data and match ---
clinic_data <- read_csv(file.path(datadir, "clinical_neurex.csv"), show_col_types = FALSE) %>%
  mutate(clinic_date = as.Date(clinic_date))

ms_func <- ms_first %>%
  mutate(test_date_d = as.Date(test_date)) %>%
  inner_join(clinic_data, by = "patientcode", relationship = "many-to-many") %>%
  mutate(date_diff = abs(as.numeric(test_date_d - clinic_date))) %>%
  filter(date_diff <= 7) %>%
  group_by(patientcode, hand) %>% slice_min(date_diff, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  filter(analysis_group %in% c("RR-MS", "SP-MS", "PP-MS"))

# Spatial memory data (same-day match) — individual biomarkers + composites
spatial_raw <- read_csv(file.path(datadir, "spatial_composites.csv"), show_col_types = FALSE)
spatial_data <- spatial_raw %>%
  transmute(
    patientcode, spatial_date = as.Date(date),
    duration_adjusted_one, min_time_one,
    duration_adjusted_two, min_time_two,
    spatial_composite_wTIME, spatial_composite_withoutTIME, spatial_predicted_sdmt
  ) %>%
  filter(!is.na(spatial_composite_wTIME) | !is.na(spatial_composite_withoutTIME))

spatial_matched <- ms_first %>%
  mutate(test_date_d = as.Date(test_date)) %>%
  dplyr::select(patientcode, hand, test_date_d) %>%
  inner_join(spatial_data, by = "patientcode", relationship = "many-to-many") %>%
  filter(test_date_d == spatial_date) %>%
  dplyr::select(patientcode, hand,
                duration_adjusted_one, min_time_one,
                duration_adjusted_two, min_time_two,
                spatial_composite_wTIME, spatial_composite_withoutTIME,
                spatial_predicted_sdmt) %>%
  distinct()

ms_func <- ms_func %>%
  left_join(spatial_matched, by = c("patientcode", "hand"))

# --- Panel A: Functional/Clinical Heatmap ---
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

# Three groups of outcomes with visual gaps between them
sdmt_vars       <- c("sdmt_score")
spatial_ind_vars <- c("duration_adjusted_one", "min_time_one",
                      "duration_adjusted_two", "min_time_two")
composite_vars  <- c("spatial_composite_wTIME", "spatial_predicted_sdmt")
individual_vars <- c(sdmt_vars, spatial_ind_vars)
func_var_order <- c(individual_vars, composite_vars)

func_display <- c(
  "sdmt_score" = "(-) SDMT score",
  "duration_adjusted_one" = "StaticSRLa",
  "min_time_one" = "Static iSMPT-S",
  "duration_adjusted_two" = "DynamicSRLa",
  "min_time_two" = "Dynamic iSMPT-S",
  "spatial_composite_wTIME" = "Spatial memory\ncomposite score",
  "spatial_predicted_sdmt" = "(-) Spatial memory\npredicted SDMT"
)

# Flip sign for measures where higher = better
flip_vars <- c("sdmt_score", "spatial_predicted_sdmt")

# Unified complete-case: all outcomes + all 7 biomarkers + both MSCs
all_bios <- c("norm_seq_impairment", "median_reaction_time_ms",
              "min_reaction_time_ms", "RTLa", "median_drawing_duration_adj",
              "MSI", "SDI")

ms_func_cc <- ms_func %>%
  filter(if_all(all_of(func_var_order), ~ !is.na(.x) & is.finite(.x)),
         if_all(all_of(all_bios), ~ !is.na(.x) & !is.infinite(.x)),
         !is.na(olr_severity), !is.na(msc6_severity))

cat(sprintf("Complete-case N: %d\n", nrow(ms_func_cc)))

# Correlations: all 9 biomarkers on unified set
bio_vars <- c("norm_seq_impairment", "median_reaction_time_ms", "min_reaction_time_ms",
              "RTLa", "median_drawing_duration_adj", "MSI", "SDI",
              "olr_severity", "msc6_severity")

main_cors <- purrr::map_dfr(bio_vars, function(bv) {
  purrr::map_dfr(func_var_order, function(ev) {
    ct <- suppressWarnings(cor.test(ms_func_cc[[bv]], ms_func_cc[[ev]], method = "spearman"))
    rho_val <- as.numeric(ct$estimate)
    if (ev %in% flip_vars) rho_val <- -rho_val
    tibble(biomarker = bv, external = ev, n = nrow(ms_func_cc),
           rho = rho_val, p = ct$p.value)
  })
})

# No-floor correlations (subset with non-floor values)
nofloor_cors <- purrr::map_dfr(c("MSI", "SDI"), function(bm) {
  d <- ms_func_cc %>% filter(.data[[bm]] > -3)
  cat(sprintf("%s no-floor N: %d\n", bm, nrow(d)))
  purrr::map_dfr(func_var_order, function(ev) {
    ct <- suppressWarnings(cor.test(d[[bm]], d[[ev]], method = "spearman"))
    rho_val <- as.numeric(ct$estimate)
    if (ev %in% flip_vars) rho_val <- -rho_val
    tibble(biomarker = paste0(bm, "_nofloor"), external = ev,
           n = nrow(d), rho = rho_val, p = ct$p.value)
  })
})

func_cors <- bind_rows(main_cors, nofloor_cors)
# Revision 1: one row per participant, BH-adjusted within the heatmap
# (scripts/revision/rev02_clinical_correlations.R); cells show q, not raw p.
func_cors <- rev02_cors("Cognitive")
n_participants_heat <- max(func_cors$n)

# Two separate heatmap sub-panels joined with a small gap
# Top: SDMT + individual spatial biomarkers; Bottom: spatial composites

make_heat_sub <- function(cors_df, ext_vars, show_x = TRUE, show_legend = TRUE) {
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
      values = scales::rescale(c(0, 0.1, 0.2, 0.35, 0.5, 0.7), from = c(0, 0.7)),
      limits = c(0, 0.7), oob = scales::squish,
      name = "rho"
    ) +
    scale_x_discrete(labels = bio_display_labels[bio_var_order], position = "top") +
    scale_y_discrete(labels = func_display[ext_vars[length(ext_vars):1]]) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 8) +
    theme(
      axis.text.y = element_text(size = 7, color = "black"),
      panel.grid = element_blank(),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 8),
      legend.key.height = unit(0.6, "cm"),
      legend.key.width = unit(0.25, "cm"),
      plot.margin = margin(0, 4, 0, 4)
    )

  if (!show_x) {
    p <- p + theme(axis.text.x.top = element_blank(), axis.ticks.x = element_blank())
  } else {
    p <- p + theme(axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 7, color = "black"))
  }
  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  } else {
    p <- p + theme(legend.position = "right")
  }
  p
}

heat_sdmt <- make_heat_sub(func_cors, sdmt_vars, show_x = TRUE, show_legend = TRUE) +
  labs(y = "SDMT") +
  theme(axis.title.y = element_text(size = 7, color = "black", margin = margin(r = 4)))

heat_spatial <- make_heat_sub(func_cors, spatial_ind_vars, show_x = FALSE, show_legend = FALSE) +
  labs(y = "Spatial memory") +
  theme(axis.title.y = element_text(size = 7, color = "black", margin = margin(r = 4)))

heat_comp <- make_heat_sub(func_cors, composite_vars, show_x = FALSE, show_legend = FALSE) +
  labs(y = "Composites") +
  theme(axis.title.y = element_text(size = 7, color = "black", margin = margin(r = 4)))

panel_a <- (heat_sdmt / heat_spatial / heat_comp) +
  plot_layout(heights = c(1, 4, 2), guides = "collect") +
  plot_annotation(title = sprintf("Cognitive and spatial memory outcomes (N=%d participants)", n_participants_heat),
                  theme = theme(plot.title = element_text(size = 8, margin = margin(l = 10, b = 2))))

# --- Scatter plot helper ---
diag_colors <- c("RR-MS" = "#FF9800", "SP-MS" = "#2196F3", "PP-MS" = "#9C27B0")

make_scatter <- function(data, xvar, yvar, xlab, ylab) {
  d <- data %>% filter(!is.na(.data[[xvar]]), !is.na(.data[[yvar]]),
                       is.finite(.data[[xvar]]), is.finite(.data[[yvar]]))
  ct <- suppressWarnings(cor.test(d[[xvar]], d[[yvar]], method = "spearman", exact = FALSE))
  lm_fit <- lm(d[[yvar]] ~ d[[xvar]])
  r2 <- summary(lm_fit)$r.squared
  stat_label <- sprintf("N = %d participants\nrho = %.2f, R\u00b2 = %.2f, p = %.1e",
                        nrow(d), ct$estimate, r2, ct$p.value)

  ggplot(d, aes(x = .data[[xvar]], y = .data[[yvar]], color = analysis_group)) +
    geom_point(size = 0.8, alpha = 0.5) +
    geom_smooth(method = "lm", se = TRUE,
                color = "gray30", linewidth = 0.5,
                linetype = "solid", alpha = 0.2) +
    scale_color_manual(values = diag_colors, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
    annotate("text", x = -Inf, y = Inf, label = stat_label,
             hjust = -0.02, vjust = 1.3, size = sz_6pt, color = "gray30") +
    labs(x = xlab, y = ylab) +
    theme_minimal(base_size = 8) +
    theme(
      axis.text = element_text(size = 7),
      axis.title = element_text(size = 8),
      legend.position = "none",
      plot.margin = margin(4, 4, 0, 4)
    )
}

# --- Panel B: Scatter plots ---
set.seed(42)

ms_func_cc <- ms_func_cc %>%
  mutate(sdmt_neg = -sdmt_score,
         spatial_pred_neg = -spatial_predicted_sdmt,
         RTLa_log = log10(RTLa + 1))
# Revision 1: one point per participant (mean of the hands in the complete-case set)
ms_func_pt <- ms_func_cc %>%
  group_by(patientcode, analysis_group) %>%
  summarise(across(c(olr_severity, sdmt_neg, spatial_composite_wTIME, RTLa_log, duration_adjusted_two),
                   ~ mean(.x, na.rm = TRUE)), .groups = "drop")

# B1: MSC-2 vs (-) SDMT score
scatter_b1 <- make_scatter(ms_func_pt, "olr_severity", "sdmt_neg",
                           "MSC-2", "(-) SDMT score")

# B2: MSC-2 vs Spatial memory score
scatter_b2 <- make_scatter(ms_func_pt, "olr_severity", "spatial_composite_wTIME",
                           "MSC-2", "Spatial memory score")

# B3: DynamicSRLa vs RTLa (log10) (uses baseline N=294)
scatter_b3 <- make_scatter(ms_func_pt, "RTLa_log", "duration_adjusted_two",
                           "RTLa (log10)", "DynamicSRLa")


# --- Compose figure ---
heat_sdmt <- heat_sdmt +
  labs(title = sprintf("Cognitive and spatial memory outcomes (N=%d participants)", n_participants_heat), tag = "a") +
  theme(plot.title = element_text(size = 8, margin = margin(l = 10, b = 2)),
        plot.title.position = "plot",
        plot.tag = element_text(size = 10))

scatter_combined <- (scatter_b1 | scatter_b2 | scatter_b3) +
  plot_layout(widths = c(1, 1, 1), guides = "collect") &
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.25, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-4, 0, 0, 0))

scatter_row <- wrap_elements(full = scatter_combined) + labs(tag = "b") +
  theme(plot.tag = element_text(size = 10))

panel_a <- (heat_sdmt / heat_spatial / heat_comp) +
  plot_layout(heights = c(1, 4, 2), guides = "collect")

fig <- (wrap_elements(full = panel_a) / scatter_row) +
  plot_layout(heights = c(1.2, 0.88))   # taller scatter row (revision 1)

fig_w_mm <- 180
fig_h_mm <- 136

ggsave(file.path(msfigdir, "fig8_clinical_functional.png"), fig,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved fig8_clinical_functional (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
cat(sprintf("N for functional correlations (baseline complete-case): %d\n", nrow(ms_func_cc)))
