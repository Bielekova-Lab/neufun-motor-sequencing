# =============================================================================
# Step 09: Supratentorial vs Infratentorial MRI Regional Composites
# Generates composite scores for supratentorial and infratentorial regions,
# correlates with motor sequencing biomarkers.
# Output: PNG figures for evaluation
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")
library(MASS)

cat(strrep("=", 70), "\n")
cat("STEP 09: MRI REGIONAL COMPOSITES (SUPRATENTORIAL vs INFRATENTORIAL)\n")
cat(strrep("=", 70), "\n\n")

out_png <- "./output_clean/figures/mri_regional"
if (!dir.exists(out_png)) dir.create(out_png, recursive = TRUE)

# --- Load data ---
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))

olr_results   <- readRDS(file.path(rdsdir, "ordinal_model_results.rds"))
olr_model     <- olr_results$models$stepwise$model
olr_predictors <- olr_results$models$stepwise$predictors
olr_betas     <- coef(olr_model)

full_model      <- olr_results$models$individual$model
full_predictors <- olr_results$models$individual$predictors
full_betas      <- coef(full_model)

ms_first <- ms_first %>%
  mutate(
    olr_severity = {
      X <- as.matrix(across(all_of(olr_predictors)))
      complete <- complete.cases(X)
      lp <- rep(NA_real_, n())
      lp[complete] <- X[complete, , drop = FALSE] %*% olr_betas
      lp
    },
    msc6_severity = {
      X <- as.matrix(across(all_of(full_predictors)))
      complete <- complete.cases(X)
      lp <- rep(NA_real_, n())
      lp[complete] <- X[complete, , drop = FALSE] %*% full_betas
      lp
    }
  )

# --- Load MRI data ---
ms_full_bio <- read_csv(file.path(frozendir, "ms_biomarkers_all_trials.csv"),
                        show_col_types = FALSE)

mri_all_vars <- c(
  "comris_ctd", "atrophy_severity_score",
  "t2_lesion_load_score", "t1_black_hole_fraction_score",
  "lesion_cerebrum_score",
  "lesion_load_brainstem_score", "lesion_load_cerebellum_score",
  "lesion_load_medulla_score",
  "lesion_atrophy_brainstem_score", "lesion_atrophy_cerebellum_score",
  "lesion_atrophy_medulla_score"
)

mri_data <- ms_full_bio %>%
  dplyr::select(trial_id, any_of(mri_all_vars)) %>%
  distinct(trial_id, .keep_all = TRUE)

ms_mri <- ms_first %>%
  left_join(mri_data, by = "trial_id") %>%
  filter(analysis_group %in% c("RR-MS", "SP-MS", "PP-MS"))

cat(sprintf("  MS patients with MRI data: %d\n", nrow(ms_mri)))

# =============================================================================
# 1. Define Regional Composites
# =============================================================================

# SUPRATENTORIAL: T2 lesion load + brain atrophy
supratentorial_vars <- c("t2_lesion_load_score", "atrophy_severity_score")

# INFRATENTORIAL: brainstem + cerebellum + medulla (lesion load only)
infratentorial_ll_vars <- c("lesion_load_brainstem_score",
                            "lesion_load_cerebellum_score",
                            "lesion_load_medulla_score")

# INFRATENTORIAL: atrophy only (the lesion_atrophy_* columns measure atrophy)
infratentorial_atrophy_vars <- c("lesion_atrophy_brainstem_score",
                                 "lesion_atrophy_cerebellum_score",
                                 "lesion_atrophy_medulla_score")

# All individual MRI component variables (for complete-case filtering)
all_component_vars <- c(supratentorial_vars, infratentorial_ll_vars,
                        infratentorial_atrophy_vars)

# Filter to complete cases across ALL MRI components (uniform N)
ms_mri <- ms_mri %>%
  mutate(mri_complete = complete.cases(across(all_of(all_component_vars))))

cat(sprintf("  Complete MRI cases (all components graded): %d / %d\n",
            sum(ms_mri$mri_complete), nrow(ms_mri)))

ms_mri_cc <- ms_mri %>% filter(mri_complete)

# Compute composites on complete-case data
ms_mri_cc <- ms_mri_cc %>%
  mutate(
    supratentorial_composite = t2_lesion_load_score + atrophy_severity_score,
    infratentorial_ll_composite = lesion_load_brainstem_score +
      lesion_load_cerebellum_score + lesion_load_medulla_score,
    infratentorial_atrophy_composite = lesion_atrophy_brainstem_score +
      lesion_atrophy_cerebellum_score + lesion_atrophy_medulla_score,
    infratentorial_la_composite = infratentorial_ll_composite +
      infratentorial_atrophy_composite
  )

# Further filter to complete cases across ALL biomarkers + composites
# (matches Figure 9 logic: uniform N across entire heatmap)
ms_mri_cc <- ms_mri_cc %>%
  filter(if_all(all_of(bio_vars), ~ !is.na(.x) & !is.infinite(.x)),
         !is.na(olr_severity), !is.na(msc6_severity))

cat(sprintf("  Uniform N (MRI complete + all biomarkers): %d\n", nrow(ms_mri_cc)))

# =============================================================================
# 2. Descriptive statistics of composites
# =============================================================================
cat("\n--- Composite Score Distributions ---\n")
cat("\nSupratentorial (T2 LL + Brain Atrophy), range 0-6:\n")
print(summary(ms_mri_cc$supratentorial_composite))
cat("\nInfratentorial Lesion Load (Brainstem + Cerebellum + Medulla LL), range 0-9:\n")
print(summary(ms_mri_cc$infratentorial_ll_composite))
cat("\nInfratentorial Atrophy (Brainstem + Cerebellum + Medulla atrophy), range 0-9:\n")
print(summary(ms_mri_cc$infratentorial_atrophy_composite))
cat("\nInfratentorial L+A (LL + Atrophy combined), range 0-18:\n")
print(summary(ms_mri_cc$infratentorial_la_composite))

# =============================================================================
# 3. Spearman correlations: composites + individual vars vs biomarkers
# =============================================================================
composite_vars <- c("supratentorial_composite",
                    "infratentorial_ll_composite",
                    "infratentorial_atrophy_composite",
                    "infratentorial_la_composite")
composite_labels <- c("Supratentorial\n(T2 LL + Atrophy)",
                      "Infratentorial LL\n(BS + CB + Medulla)",
                      "Infratentorial Atrophy\n(BS + CB + Medulla)",
                      "Infratentorial L+A\n(LL + Atrophy)")

# All MRI variables to correlate (composites + individual components)
all_mri_for_cor <- c(composite_vars, supratentorial_vars,
                     infratentorial_ll_vars, infratentorial_atrophy_vars)
all_mri_labels <- c(
  "supratentorial_composite" = "Supratentorial composite",
  "infratentorial_ll_composite" = "Infratentorial LL composite",
  "infratentorial_atrophy_composite" = "Infratentorial Atrophy composite",
  "infratentorial_la_composite" = "Infratentorial L+A composite",
  "t2_lesion_load_score" = "T2 lesion load",
  "atrophy_severity_score" = "Brain atrophy",
  "lesion_load_brainstem_score" = "Brainstem LL",
  "lesion_load_cerebellum_score" = "Cerebellum LL",
  "lesion_load_medulla_score" = "Medulla LL",
  "lesion_atrophy_brainstem_score" = "Brainstem Atrophy",
  "lesion_atrophy_cerebellum_score" = "Cerebellum Atrophy",
  "lesion_atrophy_medulla_score" = "Medulla Atrophy"
)

# Biomarkers including composites
bio_plus <- c(bio_vars, "olr_severity", "msc6_severity")
bio_plus_labels <- c(bio_labels, "MSC-2", "MSC-6")
bio_plus_short <- c("MSD", "Median RT", "iSMPT", "RTLa", "MET", "MSI", "SDI",
                    "MSC-2", "MSC-6")

# Pairwise Spearman correlations (on uniform complete-case dataset)
cors_all <- expand_grid(biomarker = bio_plus, external = all_mri_for_cor) %>%
  purrr::pmap_dfr(function(biomarker, external) {
    d <- ms_mri_cc %>%
      filter(!is.na(.data[[biomarker]]), !is.infinite(.data[[biomarker]]),
             !is.na(.data[[external]]))
    if (nrow(d) < 10) return(NULL)
    ct <- suppressWarnings(cor.test(d[[biomarker]], d[[external]], method = "spearman"))
    tibble(biomarker = biomarker, external = external,
           n = nrow(d), rho = as.numeric(ct$estimate), p = ct$p.value)
  })

cat("\n--- Top 20 Correlations (all MRI vars including composites) ---\n")
cors_all %>%
  mutate(mri_label = all_mri_labels[external],
         bio_short = bio_plus_short[match(biomarker, bio_plus)]) %>%
  arrange(desc(abs(rho))) %>%
  head(20) %>%
  dplyr::select(bio_short, mri_label, n, rho, p) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  print(n = 20)

# =============================================================================
# 4. Heatmap: Composites vs Biomarkers
# =============================================================================
cat("\n--- Generating heatmap: composites vs biomarkers ---\n")

df_heat_comp <- cors_all %>%
  filter(external %in% composite_vars) %>%
  mutate(
    biomarker_f = factor(biomarker, levels = bio_plus),
    external_f = factor(external, levels = rev(composite_vars)),
    sig = p < 0.05,
    rho_text = sprintf("%.2f", rho),
    p_text = case_when(
      p >= 0.01 ~ sprintf("p=%.2f", p),
      p >= 0.001 ~ sprintf("p=%.3f", p),
      TRUE ~ sprintf("p=%.1e", p)
    )
  )

sz_7pt <- 7 / .pt
sz_6pt <- 6 / .pt

p_heatmap_comp <- ggplot(df_heat_comp, aes(x = biomarker_f, y = external_f)) +
  geom_tile(aes(fill = rho), color = "gray80", linewidth = 0.4) +
  geom_text(aes(label = rho_text, color = ifelse(sig, "black", "gray60")),
            size = sz_7pt, vjust = -0.2, show.legend = FALSE) +
  geom_text(aes(label = p_text, color = ifelse(sig, "gray30", "gray60")),
            size = sz_6pt, vjust = 1.2, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradientn(
    colors = c("#FFFFFF", "#FEE5D9", "#FCBBA1", "#FC9272", "#FB6A4A", "#CB181D"),
    values = scales::rescale(c(0, 0.1, 0.2, 0.35, 0.5, 0.7), from = c(0, 0.7)),
    limits = c(0, 0.7), oob = scales::squish,
    name = "rho"
  ) +
  scale_x_discrete(labels = bio_plus_short, position = "top") +
  scale_y_discrete(labels = rev(composite_labels)) +
  labs(title = "MRI Regional Composites vs Motor Sequencing Biomarkers",
       subtitle = sprintf("Spearman correlations, MS only"),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(size = 9),
    plot.subtitle = element_text(size = 7, color = "gray40"),
    axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 7),
    axis.text.y = element_text(size = 7),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    legend.key.height = unit(0.6, "cm"),
    legend.key.width = unit(0.25, "cm"),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(file.path(out_png, "01_heatmap_composites.png"), p_heatmap_comp,
       width = 180, height = 85, units = "mm", dpi = 300)
cat("  Saved: 01_heatmap_composites.png\n")

# =============================================================================
# 5. Full heatmap: All individual + composite MRI vars
# =============================================================================
mri_display_order <- c(
  "supratentorial_composite",
  "t2_lesion_load_score", "atrophy_severity_score",
  "infratentorial_ll_composite",
  "lesion_load_brainstem_score", "lesion_load_cerebellum_score", "lesion_load_medulla_score",
  "infratentorial_atrophy_composite",
  "lesion_atrophy_brainstem_score", "lesion_atrophy_cerebellum_score", "lesion_atrophy_medulla_score",
  "infratentorial_la_composite"
)

# Named vector: variable -> display label
mri_display_map <- setNames(
  c("SUPRATENTORIAL (T2 LL + Atrophy)",
    "  T2 lesion load", "  Brain atrophy",
    "INFRATENTORIAL LL",
    "  Brainstem LL", "  Cerebellum LL", "  Medulla LL",
    "INFRATENTORIAL ATROPHY",
    "  Brainstem Atrophy", "  Cerebellum Atrophy", "  Medulla Atrophy",
    "INFRATENTORIAL L+A (LL + Atrophy)"),
  mri_display_order
)

df_heat_full <- cors_all %>%
  filter(external %in% mri_display_order) %>%
  mutate(
    biomarker_f = factor(biomarker, levels = bio_plus),
    external_f = factor(external, levels = rev(mri_display_order)),
    sig = p < 0.05,
    rho_text = sprintf("%.2f", rho),
    p_text = case_when(
      p >= 0.01 ~ sprintf("p=%.2f", p),
      p >= 0.001 ~ sprintf("p=%.3f", p),
      TRUE ~ sprintf("p=%.1e", p)
    ),
    is_composite = external %in% composite_vars
  )

# Build y-axis label vector matching the factor levels (reversed order)
y_labels <- mri_display_map[rev(mri_display_order)]
y_faces <- ifelse(rev(mri_display_order) %in% composite_vars, "bold", "plain")

p_heatmap_full <- ggplot(df_heat_full, aes(x = biomarker_f, y = external_f)) +
  geom_tile(aes(fill = rho), color = "gray80", linewidth = 0.4) +
  geom_text(aes(label = rho_text, color = ifelse(sig, "black", "gray60")),
            size = sz_6pt, vjust = -0.2, show.legend = FALSE) +
  geom_text(aes(label = p_text, color = ifelse(sig, "gray30", "gray60")),
            size = 5 / .pt, vjust = 1.2, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradientn(
    colors = c("#FFFFFF", "#FEE5D9", "#FCBBA1", "#FC9272", "#FB6A4A", "#CB181D"),
    values = scales::rescale(c(0, 0.1, 0.2, 0.35, 0.5, 0.7), from = c(0, 0.7)),
    limits = c(0, 0.7), oob = scales::squish,
    name = "rho"
  ) +
  scale_x_discrete(labels = bio_plus_short, position = "top") +
  scale_y_discrete(labels = y_labels) +
  labs(title = "Supratentorial vs Infratentorial MRI: Correlation with Motor Sequencing",
       subtitle = "Spearman rho, MS patients only. Composites = sum of component scores.",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(size = 9),
    plot.subtitle = element_text(size = 7, color = "gray40"),
    axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 7),
    axis.text.y = element_text(size = 7, hjust = 1, face = y_faces),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    legend.key.height = unit(0.8, "cm"),
    legend.key.width = unit(0.25, "cm"),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(file.path(out_png, "02_heatmap_full_regional.png"), p_heatmap_full,
       width = 200, height = 170, units = "mm", dpi = 300)
cat("  Saved: 02_heatmap_full_regional.png\n")

# =============================================================================
# 6. Supratentorial vs Infratentorial comparison (paired bar/dot plot)
# =============================================================================
cat("\n--- Supra vs Infra comparison ---\n")

comp_cors <- cors_all %>%
  filter(external %in% composite_vars) %>%
  mutate(
    region = case_when(
      external == "supratentorial_composite" ~ "Supratentorial",
      external == "infratentorial_ll_composite" ~ "Infratentorial (LL)",
      external == "infratentorial_atrophy_composite" ~ "Infratentorial (Atrophy)",
      external == "infratentorial_la_composite" ~ "Infratentorial (L+A)"
    ),
    region = factor(region, levels = c("Supratentorial", "Infratentorial (LL)",
                                       "Infratentorial (Atrophy)", "Infratentorial (L+A)")),
    bio_short = bio_plus_short[match(biomarker, bio_plus)],
    bio_short = factor(bio_short, levels = rev(bio_plus_short))
  )

p_compare <- ggplot(comp_cors, aes(x = bio_short, y = rho, fill = region)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, alpha = 0.85) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("Supratentorial" = "#4393C3",
                               "Infratentorial (LL)" = "#FC8D59",
                               "Infratentorial (Atrophy)" = "#D6604D",
                               "Infratentorial (L+A)" = "#B2182B"),
                    name = "Region") +
  labs(title = "Supratentorial vs Infratentorial: Correlation with Motor Sequencing",
       subtitle = "Spearman rho, MS only. Higher = stronger association with impairment.",
       x = NULL, y = "Spearman rho") +
  coord_flip() +
  theme_minimal(base_size = 9) +
  theme(
    plot.title = element_text(size = 10),
    plot.subtitle = element_text(size = 8, color = "gray40"),
    legend.position = "top",
    legend.text = element_text(size = 8),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(out_png, "03_supra_vs_infra_barplot.png"), p_compare,
       width = 180, height = 130, units = "mm", dpi = 300)
cat("  Saved: 03_supra_vs_infra_barplot.png\n")

# =============================================================================
# 7. Scatter plots: Top composite correlations
# =============================================================================
cat("\n--- Scatter plots for top composite correlations ---\n")

diag_colors <- c("RR-MS" = "#FF9800", "SP-MS" = "#2196F3", "PP-MS" = "#9C27B0")

make_composite_scatter <- function(data, bio_var, mri_var, bio_lab, mri_lab) {
  d <- data %>%
    filter(!is.na(.data[[mri_var]]), !is.na(.data[[bio_var]]),
           !is.infinite(.data[[bio_var]]))
  if (nrow(d) < 10) return(ggplot() + theme_void())

  ct <- suppressWarnings(cor.test(d[[bio_var]], d[[mri_var]], method = "spearman"))
  lm_fit <- lm(reformulate(bio_var, mri_var), data = d)
  r2 <- summary(lm_fit)$r.squared
  stat_label <- sprintf("N=%d, rho=%.2f, R²=%.2f, p=%.1e",
                        nrow(d), ct$estimate, r2, ct$p.value)

  ggplot(d, aes(x = .data[[bio_var]], y = .data[[mri_var]], color = analysis_group)) +
    geom_jitter(size = 1.2, alpha = 0.5, width = 0, height = 0.15) +
    geom_smooth(method = "lm", se = TRUE, color = "gray30", fill = "gray80",
                linewidth = 0.6, alpha = 0.3) +
    scale_color_manual(values = diag_colors, name = NULL) +
    annotate("text", x = -Inf, y = Inf, label = stat_label,
             hjust = -0.02, vjust = 1.3, size = sz_6pt, color = "gray30") +
    labs(x = bio_lab, y = mri_lab) +
    theme_minimal(base_size = 8) +
    theme(
      axis.text = element_text(size = 7),
      axis.title = element_text(size = 8),
      legend.position = "bottom",
      legend.text = element_text(size = 7)
    )
}

# Top 6 composite correlations by absolute rho
top_composite <- cors_all %>%
  filter(external %in% composite_vars) %>%
  arrange(desc(abs(rho))) %>%
  head(6)

scatter_plots <- pmap(list(top_composite$biomarker, top_composite$external), function(bv, ev) {
  bio_lab <- bio_plus_short[match(bv, bio_plus)]
  mri_lab <- all_mri_labels[ev]
  make_composite_scatter(ms_mri_cc, bv, ev, bio_lab, mri_lab)
})

p_scatters <- wrap_plots(scatter_plots, ncol = 3, nrow = 2) +
  plot_annotation(
    title = "Top composite-biomarker correlations (scatter + regression)",
    theme = theme(plot.title = element_text(size = 10))
  )

ggsave(file.path(out_png, "04_scatter_top_composites.png"), p_scatters,
       width = 250, height = 160, units = "mm", dpi = 300)
cat("  Saved: 04_scatter_top_composites.png\n")

# =============================================================================
# 8. Infratentorial subregion breakdown: which region drives the composite?
# =============================================================================
cat("\n--- Infratentorial subregion breakdown ---\n")

infra_individual <- cors_all %>%
  filter(external %in% c(infratentorial_ll_vars, infratentorial_atrophy_vars)) %>%
  mutate(
    structure = case_when(
      grepl("brainstem", external) ~ "Brainstem",
      grepl("cerebellum", external) ~ "Cerebellum",
      grepl("medulla", external) ~ "Medulla"
    ),
    score_type = ifelse(grepl("_atrophy_", external), "Atrophy", "Lesion Load"),
    bio_short = bio_plus_short[match(biomarker, bio_plus)],
    bio_short = factor(bio_short, levels = rev(bio_plus_short))
  )

p_infra_breakdown <- ggplot(infra_individual,
                            aes(x = bio_short, y = rho, fill = structure)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  facet_wrap(~ score_type, ncol = 1) +
  scale_fill_manual(values = c("Brainstem" = "#E64B35",
                               "Cerebellum" = "#4DBBD5",
                               "Medulla" = "#00A087"),
                    name = "Structure") +
  labs(title = "Infratentorial Subregion Breakdown",
       subtitle = "Which infratentorial structure drives motor sequencing correlations?",
       x = NULL, y = "Spearman rho") +
  coord_flip() +
  theme_minimal(base_size = 9) +
  theme(
    plot.title = element_text(size = 10),
    plot.subtitle = element_text(size = 8, color = "gray40"),
    legend.position = "top",
    legend.text = element_text(size = 8),
    strip.text = element_text(size = 9),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(out_png, "05_infratentorial_breakdown.png"), p_infra_breakdown,
       width = 180, height = 160, units = "mm", dpi = 300)
cat("  Saved: 05_infratentorial_breakdown.png\n")

# =============================================================================
# 9. Direct comparison: existing Figure 9a MRI vars vs new composites (side by side)
# =============================================================================
cat("\n--- Combined heatmap: existing + new composites ---\n")

fig9a_vars <- c("comris_ctd", "atrophy_severity_score", "t2_lesion_load_score",
                "lesion_load_brainstem_score", "lesion_load_cerebellum_score")
fig9a_labels <- c("COMRIS-CTD", "Brain atrophy", "T2 lesion load",
                  "Brainstem LL", "Cerebellum LL")

# Compute correlations for fig9a vars not already in cors_all (comris_ctd)
fig9a_extra <- setdiff(fig9a_vars, all_mri_for_cor)
if (length(fig9a_extra) > 0) {
  cors_fig9a_extra <- expand_grid(biomarker = bio_plus, external = fig9a_extra) %>%
    purrr::pmap_dfr(function(biomarker, external) {
      d <- ms_mri_cc %>%
        filter(!is.na(.data[[biomarker]]), !is.infinite(.data[[biomarker]]),
               !is.na(.data[[external]]))
      if (nrow(d) < 10) return(NULL)
      ct <- suppressWarnings(cor.test(d[[biomarker]], d[[external]], method = "spearman"))
      tibble(biomarker = biomarker, external = external,
             n = nrow(d), rho = as.numeric(ct$estimate), p = ct$p.value)
    })
  cors_expanded <- bind_rows(cors_all, cors_fig9a_extra)
} else {
  cors_expanded <- cors_all
}

expanded_mri_order <- c(fig9a_vars, composite_vars)
expanded_mri_map <- setNames(
  c(fig9a_labels, "SUPRA composite", "INFRA LL composite",
    "INFRA Atrophy composite", "INFRA L+A composite"),
  expanded_mri_order
)

df_heat_expanded <- cors_expanded %>%
  filter(external %in% expanded_mri_order) %>%
  mutate(
    biomarker_f = factor(biomarker, levels = bio_plus),
    external_f = factor(external, levels = rev(expanded_mri_order)),
    sig = p < 0.05,
    rho_text = sprintf("%.2f", rho),
    p_text = case_when(
      p >= 0.01 ~ sprintf("p=%.2f", p),
      p >= 0.001 ~ sprintf("p=%.3f", p),
      TRUE ~ sprintf("p=%.1e", p)
    ),
    is_new = external %in% composite_vars
  )

expanded_y_labels <- expanded_mri_map[rev(expanded_mri_order)]

p_expanded <- ggplot(df_heat_expanded, aes(x = biomarker_f, y = external_f)) +
  geom_tile(aes(fill = rho), color = "gray80", linewidth = 0.4) +
  geom_text(aes(label = rho_text, color = ifelse(sig, "black", "gray60")),
            size = sz_6pt, vjust = -0.2, show.legend = FALSE) +
  geom_text(aes(label = p_text, color = ifelse(sig, "gray30", "gray60")),
            size = 5 / .pt, vjust = 1.2, show.legend = FALSE) +
  geom_hline(yintercept = 4.5, linewidth = 0.6, linetype = "dashed", color = "gray40") +
  scale_color_identity() +
  scale_fill_gradientn(
    colors = c("#FFFFFF", "#FEE5D9", "#FCBBA1", "#FC9272", "#FB6A4A", "#CB181D"),
    values = scales::rescale(c(0, 0.1, 0.2, 0.35, 0.5, 0.7), from = c(0, 0.7)),
    limits = c(0, 0.7), oob = scales::squish,
    name = "rho"
  ) +
  scale_x_discrete(labels = bio_plus_short, position = "top") +
  scale_y_discrete(labels = expanded_y_labels) +
  labs(title = "Expanded Figure 9a: Original MRI + Regional Composites",
       subtitle = "Above dashed line = new composites; below = existing Figure 9a variables",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(size = 9),
    plot.subtitle = element_text(size = 7, color = "gray40"),
    axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 7),
    axis.text.y = element_text(size = 7),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    legend.key.height = unit(0.8, "cm"),
    legend.key.width = unit(0.25, "cm"),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(file.path(out_png, "06_expanded_fig9a_with_composites.png"), p_expanded,
       width = 200, height = 130, units = "mm", dpi = 300)
cat("  Saved: 06_expanded_fig9a_with_composites.png\n")

# =============================================================================
# 10. MSI/SDI no-floor: exclude patients with zero errors (floor = -3)
# =============================================================================
cat("\n--- MSI/SDI no-floor correlations ---\n")

ms_mri_msi_nf <- ms_mri_cc %>% filter(MSI > -3)
ms_mri_sdi_nf <- ms_mri_cc %>% filter(SDI > -3)

cat(sprintf("  MSI no-floor: %d / %d (excluded %d with zero sequencing errors)\n",
            nrow(ms_mri_msi_nf), nrow(ms_mri_cc),
            nrow(ms_mri_cc) - nrow(ms_mri_msi_nf)))
cat(sprintf("  SDI no-floor: %d / %d (excluded %d with zero drawing errors)\n",
            nrow(ms_mri_sdi_nf), nrow(ms_mri_cc),
            nrow(ms_mri_cc) - nrow(ms_mri_sdi_nf)))

# Correlations for MSI no-floor
cors_msi_nf <- expand_grid(biomarker = "MSI", external = all_mri_for_cor) %>%
  purrr::pmap_dfr(function(biomarker, external) {
    d <- ms_mri_msi_nf %>%
      filter(!is.na(.data[[external]]))
    if (nrow(d) < 10) return(NULL)
    ct <- suppressWarnings(cor.test(d[[biomarker]], d[[external]], method = "spearman"))
    tibble(biomarker = "MSI_nofloor", external = external,
           n = nrow(d), rho = as.numeric(ct$estimate), p = ct$p.value)
  })

# Correlations for SDI no-floor
cors_sdi_nf <- expand_grid(biomarker = "SDI", external = all_mri_for_cor) %>%
  purrr::pmap_dfr(function(biomarker, external) {
    d <- ms_mri_sdi_nf %>%
      filter(!is.na(.data[[external]]))
    if (nrow(d) < 10) return(NULL)
    ct <- suppressWarnings(cor.test(d[[biomarker]], d[[external]], method = "spearman"))
    tibble(biomarker = "SDI_nofloor", external = external,
           n = nrow(d), rho = as.numeric(ct$estimate), p = ct$p.value)
  })

cors_nofloor <- bind_rows(cors_msi_nf, cors_sdi_nf)

cat("\n  MSI no-floor top correlations:\n")
cors_msi_nf %>%
  mutate(mri_label = all_mri_labels[external]) %>%
  arrange(desc(abs(rho))) %>% head(8) %>%
  dplyr::select(mri_label, n, rho, p) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  print(n = 8)

cat("\n  SDI no-floor top correlations:\n")
cors_sdi_nf %>%
  mutate(mri_label = all_mri_labels[external]) %>%
  arrange(desc(abs(rho))) %>% head(8) %>%
  dplyr::select(mri_label, n, rho, p) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  print(n = 8)

# Heatmap: MSI/SDI with and without floor vs composites
nofloor_plus <- bind_rows(
  cors_all %>% filter(biomarker %in% c("MSI", "SDI"), external %in% composite_vars),
  cors_nofloor %>% filter(external %in% composite_vars)
) %>%
  mutate(
    bio_label = case_when(
      biomarker == "MSI" ~ "MSI (all)",
      biomarker == "SDI" ~ "SDI (all)",
      biomarker == "MSI_nofloor" ~ sprintf("MSI (no floor, N=%d)", nrow(ms_mri_msi_nf)),
      biomarker == "SDI_nofloor" ~ sprintf("SDI (no floor, N=%d)", nrow(ms_mri_sdi_nf))
    ),
    bio_label = factor(bio_label, levels = c(
      "MSI (all)", sprintf("MSI (no floor, N=%d)", nrow(ms_mri_msi_nf)),
      "SDI (all)", sprintf("SDI (no floor, N=%d)", nrow(ms_mri_sdi_nf))
    )),
    composite_label = case_when(
      external == "supratentorial_composite" ~ "Supratentorial",
      external == "infratentorial_ll_composite" ~ "Infratentorial LL",
      external == "infratentorial_atrophy_composite" ~ "Infratentorial Atrophy",
      external == "infratentorial_la_composite" ~ "Infratentorial L+A"
    ),
    composite_label = factor(composite_label, levels = c(
      "Supratentorial", "Infratentorial LL",
      "Infratentorial Atrophy", "Infratentorial L+A"
    )),
    sig = p < 0.05,
    rho_text = sprintf("%.2f", rho),
    p_text = case_when(
      p >= 0.01 ~ sprintf("p=%.2f", p),
      p >= 0.001 ~ sprintf("p=%.3f", p),
      TRUE ~ sprintf("p=%.1e", p)
    )
  )

p_nofloor_heat <- ggplot(nofloor_plus, aes(x = bio_label, y = composite_label)) +
  geom_tile(aes(fill = rho), color = "gray80", linewidth = 0.4) +
  geom_text(aes(label = rho_text, color = ifelse(sig, "black", "gray60")),
            size = sz_7pt, vjust = -0.2, show.legend = FALSE) +
  geom_text(aes(label = p_text, color = ifelse(sig, "gray30", "gray60")),
            size = sz_6pt, vjust = 1.2, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradientn(
    colors = c("#FFFFFF", "#FEE5D9", "#FCBBA1", "#FC9272", "#FB6A4A", "#CB181D"),
    values = scales::rescale(c(0, 0.1, 0.2, 0.35, 0.5, 0.7), from = c(0, 0.7)),
    limits = c(0, 0.7), oob = scales::squish,
    name = "rho"
  ) +
  labs(title = "MSI/SDI: Floor vs No-Floor (only patients who made errors)",
       subtitle = sprintf("All: N=%d; MSI no-floor: N=%d; SDI no-floor: N=%d",
                          nrow(ms_mri_cc), nrow(ms_mri_msi_nf), nrow(ms_mri_sdi_nf)),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(size = 9),
    plot.subtitle = element_text(size = 7, color = "gray40"),
    axis.text.x = element_text(angle = 30, hjust = 1, size = 7),
    axis.text.y = element_text(size = 7),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(file.path(out_png, "07_msi_sdi_nofloor_heatmap.png"), p_nofloor_heat,
       width = 180, height = 90, units = "mm", dpi = 300)
cat("  Saved: 07_msi_sdi_nofloor_heatmap.png\n")

# Scatter plots: MSI/SDI no-floor vs infratentorial atrophy composite
p_msi_nf_scatter <- make_composite_scatter(
  ms_mri_msi_nf, "MSI", "infratentorial_atrophy_composite",
  "MSI (no floor)", "Infratentorial Atrophy composite"
)
p_sdi_nf_scatter <- make_composite_scatter(
  ms_mri_sdi_nf, "SDI", "infratentorial_atrophy_composite",
  "SDI (no floor)", "Infratentorial Atrophy composite"
)

p_nofloor_scatters <- (p_msi_nf_scatter | p_sdi_nf_scatter) +
  plot_annotation(
    title = "MSI/SDI (no floor) vs Infratentorial Atrophy Composite",
    theme = theme(plot.title = element_text(size = 10))
  )

ggsave(file.path(out_png, "08_msi_sdi_nofloor_scatter.png"), p_nofloor_scatters,
       width = 200, height = 100, units = "mm", dpi = 300)
cat("  Saved: 08_msi_sdi_nofloor_scatter.png\n")

# Append no-floor correlations to main results
cors_all <- bind_rows(cors_all, cors_nofloor)

# =============================================================================
# 11. Save correlation results
# =============================================================================
write_csv(cors_all, file.path(csvdir, "mri_regional_composite_correlations.csv"))
cat(sprintf("\n  Saved correlation table: %s\n",
            file.path(csvdir, "mri_regional_composite_correlations.csv")))

# =============================================================================
# 11. Summary statistics table
# =============================================================================
cat("\n\n========== SUMMARY ==========\n")
cat("\nComposite definitions:\n")
cat("  Supratentorial = T2 lesion load + Brain atrophy (range 0-6)\n")
cat("  Infratentorial LL = Brainstem LL + Cerebellum LL + Medulla LL (range 0-9)\n")
cat("  Infratentorial Atrophy = Brainstem Atrophy + Cerebellum Atrophy + Medulla Atrophy (range 0-9)\n")
cat("  Infratentorial L+A = Infratentorial LL + Infratentorial Atrophy (range 0-18)\n")
cat(sprintf("\n  Uniform N (all MRI components graded): %d\n", nrow(ms_mri_cc)))

cat("\nTop correlations by composite:\n")
cors_all %>%
  filter(external %in% composite_vars) %>%
  group_by(external) %>%
  slice_max(abs(rho), n = 3) %>%
  mutate(
    composite = all_mri_labels[external],
    bio_short = bio_plus_short[match(biomarker, bio_plus)]
  ) %>%
  dplyr::select(composite, bio_short, n, rho, p) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  print(n = 20)

cat("\n", strrep("=", 70), "\n")
cat("STEP 09 COMPLETE — PNG outputs in:", out_png, "\n")
cat(strrep("=", 70), "\n")
