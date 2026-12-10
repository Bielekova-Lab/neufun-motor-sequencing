# =============================================================================
# Step 07: Clinical Validation (MRI + NeurEx + Functional)
# Input:  rds/ms_first.rds, rds/ms_trials.rds, rds/ordinal_model_results.rds
#         output/ms_biomarkers_all_trials.csv
#         input/FM_neuro_06302026.xlsx
#         input/spatial_composites_allTrials_predictions_07082026.csv
# Output: figures/09-15*.pdf, csv/*_correlations.csv
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")
library(MASS)

cat(strrep("=", 70), "\n")
cat("STEP 07: CLINICAL VALIDATION\n")
cat(strrep("=", 70), "\n\n")

# --- Load data ---
ms_first  <- readRDS(file.path(rdsdir, "ms_first.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))

# =============================================================================
# 1. Compute OLR linear predictor (composite severity score)
# =============================================================================
olr_results   <- readRDS(file.path(rdsdir, "ordinal_model_results.rds"))
olr_model     <- olr_results$models$stepwise$model
olr_predictors <- olr_results$models$stepwise$predictors
olr_betas     <- coef(olr_model)

ms_first <- ms_first %>%
  mutate(olr_severity = {
    X <- as.matrix(across(all_of(olr_predictors)))
    complete <- complete.cases(X)
    lp <- rep(NA_real_, n())
    lp[complete] <- X[complete, , drop = FALSE] %*% olr_betas
    lp
  })

cat(sprintf("  OLR linear predictor computed: %d / %d with values\n",
            sum(!is.na(ms_first$olr_severity)), nrow(ms_first)))

# Extended plot variables: 7 biomarkers + OLR composite
plot_vars   <- c(bio_vars, "olr_severity")
plot_labels <- c(bio_labels, "OLR Composite Severity")

# =============================================================================
# Helper: Spearman correlation engine
# =============================================================================
compute_cors <- function(df, bio_v, ext_v, min_n = 10) {
  ext_v <- ext_v[ext_v %in% names(df)]
  if (length(ext_v) == 0) return(tibble())
  d_complete <- df %>%
    filter(if_all(all_of(ext_v), ~ !is.na(.x)),
           if_all(all_of(bio_v), ~ !is.na(.x) & !is.infinite(.x)))
  combos <- expand_grid(biomarker = bio_v, external = ext_v)
  map2_dfr(combos$biomarker, combos$external, function(bm, ev) {
    if (nrow(d_complete) < min_n) return(NULL)
    ct <- cor.test(d_complete[[bm]], d_complete[[ev]], method = "spearman")
    tibble(biomarker = bm, external = ev, n = nrow(d_complete),
           rho = as.numeric(ct$estimate), p = ct$p.value)
  })
}

# =============================================================================
# Helper: scatter plot (single pair)
# =============================================================================
discrete_mri <- c("atrophy_severity_score", "t2_lesion_load_score",
                  "lesion_load_brainstem_score", "lesion_load_cerebellum_score")

make_scatter <- function(df, xv, yv, xl, yl) {
  d <- df %>% filter(!is.na(.data[[xv]]), !is.na(.data[[yv]]),
                     !is.infinite(.data[[xv]]), !is.infinite(.data[[yv]]))
  if (yv %in% c("MSI", "SDI")) d <- d %>% filter(.data[[yv]] > -3)
  if (nrow(d) < 10) return(ggplot() + theme_void())

  d <- d %>%
    mutate(reg_group = ifelse(analysis_group %in% c("SP-MS", "PP-MS"), "P-MS",
                              as.character(analysis_group)),
           reg_group = factor(reg_group, levels = c("HD", "RR-MS", "P-MS")))

  reg_colors <- c("HD" = "#2ca02c", "RR-MS" = "#e67e22", "P-MS" = "#1f77b4")

  # Per-group stats (MS only)
  stats_df <- d %>%
    filter(reg_group %in% c("RR-MS", "P-MS")) %>%
    group_by(reg_group) %>% filter(n() >= 5) %>%
    summarise(
      n = n(),
      rho = cor(.data[[xv]], .data[[yv]], method = "spearman"),
      r2 = tryCatch(summary(lm(reformulate(xv, yv), data = pick(everything())))$r.squared,
                    error = function(e) NA_real_),
      p = tryCatch(cor.test(.data[[xv]], .data[[yv]], method = "spearman")$p.value,
                   error = function(e) NA_real_),
      .groups = "drop"
    ) %>%
    mutate(p_fmt = ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p)),
           label = sprintf("%s: rho=%.2f R2=%.2f p=%s N=%d", reg_group, rho, r2, p_fmt, n))

  # All MS combined
  d_all_ms <- d %>% filter(reg_group %in% c("RR-MS", "P-MS"))
  all_label <- NULL
  if (nrow(d_all_ms) >= 5) {
    all_rho <- cor(d_all_ms[[xv]], d_all_ms[[yv]], method = "spearman")
    all_r2 <- tryCatch(summary(lm(reformulate(xv, yv), data = d_all_ms))$r.squared,
                       error = function(e) NA_real_)
    all_p <- tryCatch(cor.test(d_all_ms[[xv]], d_all_ms[[yv]], method = "spearman")$p.value,
                      error = function(e) NA_real_)
    all_p_fmt <- ifelse(all_p < 0.001, sprintf("%.1e", all_p), sprintf("%.3f", all_p))
    all_label <- sprintf("All MS: rho=%.2f R2=%.2f p=%s N=%d",
                         all_rho, all_r2, all_p_fmt, nrow(d_all_ms))
  }
  subtitle_text <- paste(c(all_label, stats_df$label), collapse = "\n")

  p <- ggplot(d, aes(x = .data[[xv]], y = .data[[yv]], color = reg_group))
  if (xv %in% discrete_mri) {
    p <- p + geom_jitter(alpha = 0.6, size = 1.5, width = 0.15, height = 0)
  } else {
    p <- p + geom_point(alpha = 0.6, size = 1.5)
  }
  p + geom_smooth(data = d_all_ms, aes(x = .data[[xv]], y = .data[[yv]]),
                  inherit.aes = FALSE, method = "lm", se = FALSE,
                  color = "black", linewidth = 1.0) +
    geom_smooth(aes(group = reg_group), method = "lm", se = FALSE, linewidth = 0.8) +
    scale_color_manual(values = reg_colors) +
    labs(title = sprintf("%s vs %s", yl, xl), subtitle = subtitle_text,
         x = xl, y = yl) +
    theme_minimal() + theme(legend.position = "none",
                            plot.subtitle = element_text(size = 7))
}

# =============================================================================
# Helper: multi-page PDF of top N scatters from a correlation table
# =============================================================================
plot_top_scatters <- function(df, cors_df, bio_v, bio_l, ext_v, ext_l,
                              filename, title_prefix, n_top = 12) {
  if (is.null(cors_df) || nrow(cors_df) == 0) return(invisible(NULL))
  top <- cors_df %>% arrange(desc(abs(rho))) %>% head(n_top)

  plots <- pmap(list(top$external, top$biomarker), function(ev, bv) {
    xl <- if (!is.null(names(ext_l))) ext_l[match(ev, ext_v)] else ext_l[match(ev, ext_v)]
    yl <- bio_l[match(bv, bio_v)]
    if (is.na(xl)) xl <- ev
    if (is.na(yl)) yl <- bv
    make_scatter(df, ev, bv, xl, yl)
  })

  ncol_grid <- min(3, length(plots))
  nrow_grid <- ceiling(length(plots) / ncol_grid)

  ggsave(file.path(figdir, filename),
         arrangeGrob(grobs = plots, ncol = ncol_grid, nrow = nrow_grid,
                     top = grid::textGrob(title_prefix, gp = grid::gpar(fontsize = 14))),
         width = 7 * ncol_grid, height = 5 * nrow_grid)
  cat(sprintf("    %s (%d scatters)\n", filename, length(plots)))
}

# =============================================================================
# 2-4. MRI correlations
# =============================================================================
mri_vars <- c("comris_ctd", "comrisv2_combiwise", "atrophy_severity_score",
              "t2_lesion_load_score", "lesion_load_brainstem_score",
              "lesion_load_cerebellum_score")
mri_labels_vec <- c("COMRIS-CTD", "COMRISv2", "Atrophy", "T2 LL",
                    "Brainstem LL", "Cerebellum LL")

ms_full_bio <- read_csv(file.path(frozendir, "ms_biomarkers_all_trials.csv"),
                        show_col_types = FALSE)
mri_data <- ms_full_bio %>%
  dplyr::select(trial_id, any_of(mri_vars)) %>%
  distinct(trial_id, .keep_all = TRUE)

ms_first_val <- ms_first %>% left_join(mri_data, by = "trial_id")
ms_ms_only   <- ms_first_val %>% filter(analysis_group %in% c("RR-MS", "SP-MS", "PP-MS"))

available_mri <- intersect(mri_vars, names(ms_ms_only))

if (length(available_mri) > 0) {
  mri_cors <- compute_cors(ms_ms_only, plot_vars, available_mri)

  cat("  Top MRI correlations (MS only):\n")
  mri_cors %>% arrange(desc(abs(rho))) %>% head(15) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3))) %>% print(n = 15)

  # --- 3. MRI heatmap (09_mri_heatmap.pdf) ---
  mri_matrix <- mri_cors %>%
    mutate(mri_label = mri_labels_vec[match(external, mri_vars)]) %>%
    filter(!is.na(mri_label)) %>%
    dplyr::select(biomarker, mri_label, rho) %>%
    pivot_wider(names_from = mri_label, values_from = rho) %>%
    column_to_rownames("biomarker") %>% as.matrix()

  mri_p_matrix <- mri_cors %>%
    mutate(mri_label = mri_labels_vec[match(external, mri_vars)]) %>%
    filter(!is.na(mri_label)) %>%
    dplyr::select(biomarker, mri_label, p) %>%
    pivot_wider(names_from = mri_label, values_from = p) %>%
    column_to_rownames("biomarker") %>% as.matrix()

  pdf(file.path(figdir, "09_mri_heatmap.pdf"), width = 12, height = 8)
  corrplot(mri_matrix, method = "color", is.corr = TRUE,
           addCoef.col = "black", number.cex = 0.65,
           tl.cex = 0.75, tl.col = "black",
           p.mat = mri_p_matrix, sig.level = 0.05, insig = "pch", pch.cex = 1.5,
           title = "Motor Seq vs MRI (Spearman, MS only)\nX = p > 0.05",
           mar = c(0, 0, 3, 0))
  dev.off()
  cat("    09_mri_heatmap.pdf\n")

  # --- 4. MRI scatter plots: ONE multi-page PDF (top 6 correlations) ---
  cat("\n  Generating MRI scatter plots (top correlations)...\n")
  plot_top_scatters(ms_ms_only, mri_cors, plot_vars, plot_labels,
                    available_mri, setNames(mri_labels_vec, mri_vars)[available_mri],
                    "10_mri_scatters.pdf", "MRI vs Motor Sequencing (top correlations)",
                    n_top = 6)

  write_csv(mri_cors, file.path(csvdir, "mri_correlations.csv"))
}

# =============================================================================
# 5-6. Clinical data loading and visit matching
# =============================================================================
cat("\n  Loading clinical data...\n")
clinic_file <- "./input_raw/FM_neuro_06302026.xlsx"
clinic_raw  <- read_excel(clinic_file)
clinic <- clinic_raw %>%
  rename_with(~ gsub("patient_CLINICALNEURO::", "", .x)) %>%
  rename_with(~ gsub("patient_CLINICALAUX::", "aux_", .x))

neurex_panel_cols <- grep("^NeurEx_Panel_[0-9]+$", names(clinic), value = TRUE)
neurex_labels <- c(
  "NeurEx_Panel_01" = "Cognitive", "NeurEx_Panel_02" = "Pupils/Vision",
  "NeurEx_Panel_03" = "Eye Movements", "NeurEx_Panel_04" = "Visual Fields",
  "NeurEx_Panel_05" = "CN V/VII", "NeurEx_Panel_06" = "Brainstem CN",
  "NeurEx_Panel_07" = "Pyramidal/Motor", "NeurEx_Panel_08" = "Upper Ext Strength",
  "NeurEx_Panel_09" = "Lower Ext Strength", "NeurEx_Panel_10" = "DTR/Tone",
  "NeurEx_Panel_11" = "Motor Strength", "NeurEx_Panel_12" = "Coordination",
  "NeurEx_Panel_13" = "Sensory Dermatomes", "NeurEx_Panel_14" = "Pain/Paresthesia",
  "NeurEx_Panel_15" = "Positive Phenomena", "NeurEx_Panel_16" = "Gait/Balance",
  "NeurEx_Panel_17" = "Autonomic"
)

# Lateralized NeurEx sub-scores (for hand-matched analysis)
lateral_neurex_cols <- c(
  "NeurEx_Panel_07_UL", "NeurEx_Panel_07_UR",
  "NeurEx_Panel_08_L", "NeurEx_Panel_08_R",
  "NeurEx_Panel_10_UL", "NeurEx_Panel_10_UR",
  "NeurEx_Panel_11_UL", "NeurEx_Panel_11_UR",
  "NeurEx_Panel_12_UL", "NeurEx_Panel_12_UR"
)
lateral_neurex_available <- intersect(lateral_neurex_cols, names(clinic))

clinic_data <- clinic %>%
  transmute(
    patientcode = PatientCode, clinic_date = as.Date(Date),
    edss = EDSS_score_calculated,
    combiwise = CombiWISE_score_calculated,
    snrs = SNRS_score_calculated,
    neurex_total = NeurEx_Total,
    across(all_of(neurex_panel_cols)),
    across(any_of(lateral_neurex_cols)),
    sdmt_score = `aux_SDMT Score`,
    hpt_rh_avg = ifelse(`aux_MSFC 9HPT RH Avg` == 777, NA_real_, `aux_MSFC 9HPT RH Avg`),
    hpt_lh_avg = ifelse(`aux_MSFC 9HPT LH Avg` == 777, NA_real_, `aux_MSFC 9HPT LH Avg`),
    tapping_rh_avg = `aux_App taps RH Avg`,
    tapping_lh_avg = `aux_App taps LH Avg`
  )

# Match to ms_first: closest clinic visit within +/- 7 days
ms_clinic <- ms_first %>%
  mutate(test_date_d = as.Date(test_date)) %>%
  inner_join(clinic_data, by = "patientcode", relationship = "many-to-many") %>%
  mutate(date_diff = abs(as.numeric(test_date_d - clinic_date))) %>%
  filter(date_diff <= 7) %>%
  group_by(patientcode, hand) %>% slice_min(date_diff, n = 1, with_ties = FALSE) %>%
  ungroup()

cat(sprintf("  Matched to clinical data: %d rows (%d patients)\n",
            nrow(ms_clinic), n_distinct(ms_clinic$patientcode)))

ms_clinic_ms <- ms_clinic %>%
  filter(analysis_group %in% c("RR-MS", "SP-MS", "PP-MS"))
cat(sprintf("  MS only: %d rows (%d patients)\n",
            nrow(ms_clinic_ms), n_distinct(ms_clinic_ms$patientcode)))

# Add hand-matched functional measures
ms_clinic_ms <- ms_clinic_ms %>%
  mutate(
    hpt_matched = log10(ifelse(hand == "right", hpt_rh_avg, hpt_lh_avg)),
    tapping_matched = ifelse(hand == "right", tapping_rh_avg, tapping_lh_avg)
  )

# =============================================================================
# 9. Hand-matched lateralized NeurEx
# =============================================================================
if (length(lateral_neurex_available) > 0) {
  ms_clinic_ms <- ms_clinic_ms %>%
    mutate(
      neurex_pyramidal_matched = ifelse(hand == "right",
        NeurEx_Panel_07_UR, NeurEx_Panel_07_UL),
      neurex_upper_strength_matched = ifelse(hand == "right",
        NeurEx_Panel_08_R, NeurEx_Panel_08_L),
      neurex_dtr_tone_matched = ifelse(hand == "right",
        NeurEx_Panel_10_UR, NeurEx_Panel_10_UL),
      neurex_motor_strength_matched = ifelse(hand == "right",
        NeurEx_Panel_11_UR, NeurEx_Panel_11_UL),
      neurex_coordination_matched = ifelse(hand == "right",
        NeurEx_Panel_12_UR, NeurEx_Panel_12_UL)
    )
  cat(sprintf("  Lateralized NeurEx matched to hand: %d rows\n",
              sum(!is.na(ms_clinic_ms$neurex_pyramidal_matched))))
}

# =============================================================================
# 10. Spatial Memory Composite (matched by same day)
# =============================================================================
spatial_file <- "./input_raw/spatial_composites_allTrials_predictions_07082026.csv"
if (file.exists(spatial_file)) {
  spatial_raw <- read_csv(spatial_file, show_col_types = FALSE)
  spatial_data <- spatial_raw %>%
    transmute(
      patientcode, spatial_date = as.Date(date),
      spatial_composite_wTIME, spatial_composite_withoutTIME, spatial_predicted_sdmt
    ) %>%
    filter(!is.na(spatial_composite_wTIME) | !is.na(spatial_composite_withoutTIME))

  spatial_matched <- ms_first %>%
    mutate(test_date_d = as.Date(test_date)) %>%
    dplyr::select(patientcode, hand, test_date_d) %>%
    inner_join(spatial_data, by = "patientcode", relationship = "many-to-many") %>%
    filter(test_date_d == spatial_date) %>%
    dplyr::select(patientcode, hand, spatial_composite_wTIME,
                  spatial_composite_withoutTIME, spatial_predicted_sdmt) %>%
    distinct()

  ms_clinic_ms <- ms_clinic_ms %>%
    left_join(spatial_matched, by = c("patientcode", "hand"))

  cat(sprintf("  Spatial Memory matched (exact same day): %d / %d rows\n",
              sum(!is.na(ms_clinic_ms$spatial_composite_wTIME)), nrow(ms_clinic_ms)))
}

# =============================================================================
# 7. NeurEx panel correlations + heatmap
# =============================================================================
if (nrow(ms_clinic_ms) >= 20) {
  panel_cors <- compute_cors(ms_clinic_ms, plot_vars, neurex_panel_cols)

  cat("\n  Top NeurEx correlations:\n")
  panel_cors %>%
    mutate(panel = neurex_labels[external]) %>%
    arrange(desc(abs(rho))) %>% head(10) %>%
    dplyr::select(biomarker, panel, n, rho, p) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3))) %>% print(n = 10)

  # Heatmap
  neurex_matrix <- panel_cors %>%
    mutate(panel = neurex_labels[external]) %>% filter(!is.na(panel)) %>%
    dplyr::select(biomarker, panel, rho) %>%
    pivot_wider(names_from = panel, values_from = rho) %>%
    column_to_rownames("biomarker") %>% as.matrix()

  neurex_p_matrix <- panel_cors %>%
    mutate(panel = neurex_labels[external]) %>% filter(!is.na(panel)) %>%
    dplyr::select(biomarker, panel, p) %>%
    pivot_wider(names_from = panel, values_from = p) %>%
    column_to_rownames("biomarker") %>% as.matrix()

  pdf(file.path(figdir, "11_neurex_heatmap.pdf"), width = 14, height = 8)
  corrplot(neurex_matrix, method = "color", is.corr = TRUE,
           addCoef.col = "black", number.cex = 0.5,
           tl.cex = 0.65, tl.col = "black",
           p.mat = neurex_p_matrix, sig.level = 0.05, insig = "pch", pch.cex = 1.5,
           title = "Motor Seq vs NeurEx Panels (Spearman, MS only)\nX = p > 0.05",
           mar = c(0, 0, 3, 0))
  dev.off()
  cat("    11_neurex_heatmap.pdf\n")

  write_csv(panel_cors, file.path(csvdir, "neurex_correlations.csv"))

  # --- 8. NeurEx scatter plots: ONE multi-page PDF (top 12) ---
  cat("\n  Generating NeurEx scatter plots (top correlations)...\n")
  plot_top_scatters(ms_clinic_ms, panel_cors, plot_vars, plot_labels,
                    neurex_panel_cols, neurex_labels,
                    "12_neurex_scatters.pdf",
                    "NeurEx Panels vs Motor Sequencing (top correlations)",
                    n_top = 12)

  # ==========================================================================
  # 9 (cont). Lateralized NeurEx correlations + heatmap
  # ==========================================================================
  lateral_matched_vars <- c("neurex_pyramidal_matched", "neurex_upper_strength_matched",
                            "neurex_dtr_tone_matched", "neurex_motor_strength_matched",
                            "neurex_coordination_matched")
  lateral_matched_labels <- c("Pyramidal (ipsilateral UE)", "Upper Ext Strength (ipsilateral)",
                              "DTR/Tone (ipsilateral UE)", "Motor Strength (ipsilateral UE)",
                              "Coordination (ipsilateral UE)")
  lateral_matched_present <- lateral_matched_vars[lateral_matched_vars %in% names(ms_clinic_ms)]

  if (length(lateral_matched_present) > 0) {
    cat("\n  Lateralized NeurEx (hand-matched) correlations...\n")
    lat_cors <- compute_cors(ms_clinic_ms, plot_vars, lateral_matched_present)

    cat("  Top lateralized NeurEx correlations:\n")
    lat_cors %>% arrange(desc(abs(rho))) %>% head(10) %>%
      mutate(across(where(is.numeric), ~ round(.x, 3))) %>% print(n = 10)

    write_csv(lat_cors, file.path(csvdir, "neurex_lateralized_correlations.csv"))

    # Lateralized heatmap
    lat_matrix <- lat_cors %>%
      mutate(lat_label = lateral_matched_labels[match(external, lateral_matched_vars)]) %>%
      filter(!is.na(lat_label)) %>%
      dplyr::select(biomarker, lat_label, rho) %>%
      pivot_wider(names_from = lat_label, values_from = rho) %>%
      column_to_rownames("biomarker") %>% as.matrix()

    lat_p_matrix <- lat_cors %>%
      mutate(lat_label = lateral_matched_labels[match(external, lateral_matched_vars)]) %>%
      filter(!is.na(lat_label)) %>%
      dplyr::select(biomarker, lat_label, p) %>%
      pivot_wider(names_from = lat_label, values_from = p) %>%
      column_to_rownames("biomarker") %>% as.matrix()

    pdf(file.path(figdir, "12a_neurex_lateralized_heatmap.pdf"), width = 12, height = 8)
    corrplot(lat_matrix, method = "color", is.corr = TRUE,
             addCoef.col = "black", number.cex = 0.65,
             tl.cex = 0.7, tl.col = "black",
             p.mat = lat_p_matrix, sig.level = 0.05, insig = "pch", pch.cex = 1.5,
             title = "Motor Seq vs NeurEx Lateralized (ipsilateral hand-matched, MS only)\nX = p > 0.05",
             mar = c(0, 0, 3, 0))
    dev.off()
    cat("    12a_neurex_lateralized_heatmap.pdf\n")
  }

  # ==========================================================================
  # 10. Clinical & functional correlations + heatmap + scatters
  # Complete cases across all external variables — same patients in every cell.
  # MSI/SDI: shown with floor (N=all complete) AND without floor (separate rows).
  # ==========================================================================
  cat("\n  Clinical & functional correlations...\n")
  clinical_vars <- c("hpt_matched", "tapping_matched", "sdmt_score", "neurex_total",
                     "edss", "snrs", "combiwise",
                     "spatial_composite_wTIME", "spatial_composite_withoutTIME",
                     "spatial_predicted_sdmt")
  clinical_labels <- c("9HPT log10(s) (matched hand)", "Tapping (matched hand)", "SDMT Score",
                       "NeurEx Total", "EDSS", "SNRS", "CombiWISE",
                       "Spatial Composite (w/ time)", "Spatial Composite (w/o time)",
                       "Spatial Predicted SDMT")

  func_cors <- compute_cors(ms_clinic_ms, plot_vars, clinical_vars)

  # --- MSI/SDI excluding floor values (each filtered independently) ---
  ms_msi_nf <- ms_clinic_ms %>% filter(MSI > -3)
  ms_sdi_nf <- ms_clinic_ms %>% filter(SDI > -3)

  func_cors_msi_nf <- compute_cors(ms_msi_nf, "MSI", clinical_vars) %>%
    mutate(biomarker = "MSI_nofloor")
  func_cors_sdi_nf <- compute_cors(ms_sdi_nf, "SDI", clinical_vars) %>%
    mutate(biomarker = "SDI_nofloor")
  func_cors_nofloor <- bind_rows(func_cors_msi_nf, func_cors_sdi_nf)

  func_cors_all <- bind_rows(func_cors, func_cors_nofloor)

  cat("\n  Functional correlations:\n")
  func_cors_all %>% arrange(desc(abs(rho))) %>% head(15) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3))) %>% print(n = 15)

  write_csv(func_cors_all, file.path(csvdir, "functional_correlations.csv"))

  # Build complete-case subset for scatter plots (matches heatmap N)
  func_complete <- ms_clinic_ms %>%
    filter(if_all(all_of(clinical_vars[clinical_vars %in% names(ms_clinic_ms)]),
                  ~ !is.na(.x)),
           if_all(all_of(plot_vars), ~ !is.na(.x) & !is.infinite(.x)))

  # Functional heatmap (with dual MSI/SDI rows)
  plot_vars_heatmap <- c(plot_vars, "MSI_nofloor", "SDI_nofloor")
  plot_labels_heatmap <- c(plot_labels,
                           sprintf("MSI (excl. floor, N=%d)", func_cors_msi_nf$n[1]),
                           sprintf("SDI (excl. floor, N=%d)", func_cors_sdi_nf$n[1]))

  func_matrix <- func_cors_all %>%
    mutate(clin_label = clinical_labels[match(external, clinical_vars)]) %>%
    filter(!is.na(clin_label)) %>%
    dplyr::select(biomarker, clin_label, rho) %>%
    pivot_wider(names_from = clin_label, values_from = rho) %>%
    column_to_rownames("biomarker") %>% as.matrix()

  func_p_matrix <- func_cors_all %>%
    mutate(clin_label = clinical_labels[match(external, clinical_vars)]) %>%
    filter(!is.na(clin_label)) %>%
    dplyr::select(biomarker, clin_label, p) %>%
    pivot_wider(names_from = clin_label, values_from = p) %>%
    column_to_rownames("biomarker") %>% as.matrix()

  n_main <- func_cors$n[1]
  n_msi_nf <- func_cors_msi_nf$n[1]
  n_sdi_nf <- func_cors_sdi_nf$n[1]

  pdf(file.path(figdir, "13_clinical_functional_heatmap.pdf"), width = 12, height = 10)
  corrplot(func_matrix, method = "color", is.corr = TRUE,
           addCoef.col = "black", number.cex = 0.55,
           tl.cex = 0.65, tl.col = "black",
           p.mat = func_p_matrix, sig.level = 0.05, insig = "pch", pch.cex = 1.5,
           title = sprintf("Motor Seq vs Clinical/Functional (Spearman, MS)\nAll biomarkers N=%d; MSI excl. floor N=%d; SDI excl. floor N=%d\nX = p > 0.05",
                           n_main, n_msi_nf, n_sdi_nf),
           mar = c(0, 0, 4, 0))
  dev.off()
  cat("    13_clinical_functional_heatmap.pdf\n")

  # --- Functional scatter plots: use complete-case subset (matches heatmap) ---
  cat("\n  Generating functional scatter plots (top correlations, complete cases)...\n")
  plot_top_scatters(func_complete, func_cors, plot_vars, plot_labels,
                    clinical_vars, setNames(clinical_labels, clinical_vars),
                    "14_functional_scatters.pdf",
                    sprintf("Clinical/Functional vs Motor Sequencing (top correlations, N=%d)", n_main),
                    n_top = 12)

  # ==========================================================================
  # 11. Bilateral vs Ipsilateral comparison figure
  # ==========================================================================
  if (length(lateral_matched_present) > 0 && exists("lat_cors") && exists("panel_cors")) {
    cat("\n  Generating bilateral vs ipsilateral comparison...\n")

    lat_to_bil <- c(
      "neurex_pyramidal_matched" = "NeurEx_Panel_07",
      "neurex_upper_strength_matched" = "NeurEx_Panel_08",
      "neurex_dtr_tone_matched" = "NeurEx_Panel_10",
      "neurex_motor_strength_matched" = "NeurEx_Panel_11",
      "neurex_coordination_matched" = "NeurEx_Panel_12"
    )
    panel_short <- c(
      "NeurEx_Panel_07" = "Pyramidal",
      "NeurEx_Panel_08" = "UE Strength",
      "NeurEx_Panel_10" = "DTR/Tone",
      "NeurEx_Panel_11" = "Motor Strength",
      "NeurEx_Panel_12" = "Coordination"
    )

    comp_df <- lat_cors %>%
      mutate(panel_bilateral = lat_to_bil[external]) %>%
      dplyr::select(biomarker, panel_bilateral, rho_ipsi = rho) %>%
      inner_join(
        panel_cors %>%
          filter(external %in% lat_to_bil) %>%
          dplyr::select(biomarker, panel_bilateral = external, rho_bilateral = rho),
        by = c("biomarker", "panel_bilateral")
      ) %>%
      mutate(panel_label = panel_short[panel_bilateral])

    comp_long <- comp_df %>%
      pivot_longer(cols = c(rho_ipsi, rho_bilateral),
                   names_to = "type", values_to = "rho") %>%
      mutate(type = ifelse(type == "rho_ipsi", "Ipsilateral", "Bilateral"),
             type = factor(type, levels = c("Bilateral", "Ipsilateral")))

    # Panel A: scatter comparison
    p1 <- ggplot(comp_df, aes(x = rho_bilateral, y = rho_ipsi)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
      geom_point(aes(color = panel_label), alpha = 0.7, size = 2.5) +
      scale_color_brewer(palette = "Set1", name = "NeurEx Panel") +
      labs(title = "Bilateral vs Ipsilateral NeurEx Correlations",
           subtitle = "Points above diagonal = ipsilateral stronger",
           x = "Spearman rho (Bilateral total)",
           y = "Spearman rho (Ipsilateral hand-matched)") +
      coord_equal(xlim = c(-0.1, 0.55), ylim = c(-0.1, 0.55)) +
      theme_minimal() + theme(legend.position = "right")

    # Panel B: difference by biomarker
    comp_df <- comp_df %>%
      mutate(diff = rho_bilateral - rho_ipsi,
             bio_label = plot_labels[match(biomarker, plot_vars)])

    p2 <- ggplot(comp_df, aes(x = reorder(bio_label, diff), y = diff, fill = panel_label)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      geom_boxplot(alpha = 0.7, outlier.size = 1) +
      scale_fill_brewer(palette = "Set1", name = "NeurEx Panel") +
      labs(title = "Difference: Bilateral - Ipsilateral (rho)",
           subtitle = "Positive = bilateral is stronger predictor",
           x = NULL, y = "rho(bilateral) - rho(ipsilateral)") +
      coord_flip() +
      theme_minimal() + theme(legend.position = "right")

    # Panel C: faceted bar comparison
    p3 <- ggplot(comp_long, aes(x = reorder(biomarker, rho), y = rho, fill = type)) +
      geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
      facet_wrap(~ panel_label, scales = "free_x", ncol = 1) +
      scale_fill_manual(values = c("Bilateral" = "#1f77b4", "Ipsilateral" = "#e67e22"),
                        name = "Score Type") +
      labs(title = "Spearman rho by NeurEx Panel: Bilateral vs Ipsilateral",
           x = NULL, y = "Spearman rho") +
      coord_flip() +
      theme_minimal() + theme(strip.text = element_text(face = "bold"),
                              axis.text.y = element_text(size = 7))

    ggsave(file.path(figdir, "15_bilateral_vs_ipsilateral_summary.pdf"),
           arrangeGrob(
             arrangeGrob(p1, p2, ncol = 2),
             p3, nrow = 2, heights = c(1, 1.5)
           ),
           width = 16, height = 18)
    cat("    15_bilateral_vs_ipsilateral_summary.pdf\n")
  }
}

# =============================================================================
cat("\n", strrep("=", 70), "\n")
cat("STEP 07 COMPLETE\n")
cat(strrep("=", 70), "\n")
