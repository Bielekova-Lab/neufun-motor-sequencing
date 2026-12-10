# =============================================================================
# Generate Manuscript Tables
# Main: Table 1 (Demographics)
# Supplementary: Tables S1-S6
# Reads from pipeline output (rds/, csv/) and clinical data (data/)
# =============================================================================
source("scripts/00_setup.R")
library(MASS)
library(knitr)
select <- dplyr::select
summarize <- dplyr::summarize

cat(strrep("=", 70), "\n")
cat("GENERATING MANUSCRIPT TABLES\n")
cat(strrep("=", 70), "\n\n")

# --- Load data ---
ms_first  <- readRDS(file.path(rdsdir, "ms_first.rds"))
ms_3_90d  <- readRDS(file.path(rdsdir, "ms_3_90d.rds"))
ms_10_90d <- readRDS(file.path(rdsdir, "ms_10_90d.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
ms_trials_raw <- readRDS(file.path(rdsdir, "ms_trials_raw.rds"))
icc_res   <- read_csv(file.path(csvdir, "icc_results.csv"), show_col_types = FALSE)
icc_sec   <- read_csv(file.path(csvdir, "icc_results_secondary.csv"), show_col_types = FALSE)
olr       <- readRDS(file.path(rdsdir, "ordinal_model_results.rds"))
luria     <- readRDS(file.path(rdsdir, "luria_analyses.rds"))

# Clinical data
clinic_file <- file.path(datadir, "clinical_neurex.csv")
clinic_data <- if (file.exists(clinic_file)) read_csv(clinic_file, show_col_types = FALSE) else NULL

# Patient diagnosis
demog <- read_csv(file.path(datadir, "patient_diagnosis.csv"), show_col_types = FALSE)

cat("Data loaded.\n")

# --- Helpers ---
fmt_median_iqr <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3) return("—")
  sprintf("%.1f [%.1f, %.1f]", median(x), quantile(x, 0.25), quantile(x, 0.75))
}

fmt_p <- function(p) {
  if (is.na(p)) return("—")
  if (p < 0.001) return(sprintf("%.1e", p))
  sprintf("%.3f", p)
}

# Tables spell iSMPT out in full; the figures use the short form (their axis space
# is fixed, and the published PNGs were built with `bio_labels` as-is). Keep the two
# label sets separate rather than changing bio_labels, which would alter the figures.
tab_labels <- bio_labels
tab_labels[match("min_reaction_time_ms", bio_vars)] <-
  "Individualized Sensory-Motor Processing Threshold (iSMPT, ms)"

# =============================================================================
# TABLE 1: Demographics
# =============================================================================
cat("\n--- Table 1: Demographics ---\n")

# EDSS from clinical data
edss_data <- NULL
if (!is.null(clinic_data) && "edss" %in% names(clinic_data)) {
  edss_data <- clinic_data %>%
    filter(!is.na(edss)) %>%
    select(patientcode, clinic_date, edss) %>%
    mutate(clinic_date = as.Date(clinic_date))
}

# Cohort. Table 1 spans all seven diagnostic groups, which live in two places:
# the four analysis groups are in ms_trials, while the NIND / OIND / CIS-RIS
# comparators appear only in the sensitivity export. Take each patient's EARLIEST
# test (arrange before distinct) -- age, disease duration and EDSS are all
# anchored to that visit, and an arbitrary row shifts every one of them.
sens <- read_csv(file.path(csvdir, "sensitivity_other_diagnoses.csv"),
                 show_col_types = FALSE)
t1_levels <- c(group_levels, "NIND", "OIND", "CIS/RIS")

pts <- bind_rows(
  ms_trials %>%
    arrange(patientcode, test_date) %>% distinct(patientcode, .keep_all = TRUE) %>%
    transmute(patientcode, group = as.character(analysis_group), age_at_test, sex,
              test_date = substr(as.character(test_date), 1, 10)),
  sens %>%
    filter(!patientcode %in% ms_trials$patientcode,
           sensitivity_group %in% c("NIND", "OIND", "CIS/RIS")) %>%
    arrange(patientcode, test_date) %>% distinct(patientcode, .keep_all = TRUE) %>%
    transmute(patientcode, group = sensitivity_group, age_at_test, sex,
              test_date = substr(as.character(test_date), 1, 10))
) %>%
  mutate(group = factor(group, levels = t1_levels))

# Analyzable trials: every recorded trial except those ms_trials marks as a QC
# failure. ms_trials_raw is the trial source rather than ms_trials because only
# it covers the non-MS comparators.
fail_ids <- ms_trials$trial_id[ms_trials$qc_status == "fail"]
analyzable <- ms_trials_raw %>%
  filter(patientcode %in% pts$patientcode, !trial_id %in% fail_ids) %>%
  select(patientcode, hand)

# One HD participant has no analyzable trial at all (every trial failed QC), so
# they are counted in N but contribute no trials. The submitted Table 1 also
# excluded them from the sex tabulation, which is why the HD denominator reads 33
# against N = 34; `sex_pts` reproduces that. See the Table 1 footnote.
pts$analyzable <- pts$patientcode %in% analyzable$patientcode
sex_pts <- pts %>% filter(analyzable)

trial_counts <- analyzable %>%
  left_join(pts %>% select(patientcode, group), by = "patientcode") %>%
  count(group, hand) %>%
  pivot_wider(names_from = hand, values_from = n, values_fill = 0)

# Disease duration, exported by step 11 as an interval (never an onset date).
dd <- demog %>%
  select(patientcode, any_of("disease_duration_years"))
if (!"disease_duration_years" %in% names(dd)) {
  warning("patient_diagnosis.csv has no disease_duration_years; re-run motorseq_11_deidentify.R")
  dd$disease_duration_years <- NA_real_
}
pts <- pts %>% left_join(dd, by = "patientcode") %>% rename(dd = disease_duration_years)

# EDSS: nearest clinical visit within +/- 7 days of that earliest test
if (!is.null(edss_data)) {
  pts_edss <- pts %>%
    transmute(patientcode, test_date_d = as.Date(test_date)) %>%
    inner_join(edss_data, by = "patientcode", relationship = "many-to-many") %>%
    mutate(day_diff = abs(as.numeric(test_date_d - clinic_date))) %>%
    filter(day_diff <= 7) %>%
    group_by(patientcode) %>%
    slice_min(day_diff, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(patientcode, edss)
  pts <- pts %>% left_join(pts_edss, by = "patientcode")
  # Revision 1 (editor's request in the companion paper; Reviewer 1 here): EDSS
  # is not reported for healthy donors. Their NeurEx-derived values reflect
  # minor, age-related findings in the few who were examined.
  pts$edss[pts$group == "HD"] <- NA_real_
} else {
  pts$edss <- NA_real_
}

fmt_female <- function(s) sprintf("%d/%d (%.0f%%)", sum(s == "Female", na.rm = TRUE),
                                  sum(!is.na(s)), 100 * mean(s == "Female", na.rm = TRUE))

table1 <- pts %>%
  group_by(group) %>%
  summarize(
    N = n(),
    `Age, median [IQR]` = fmt_median_iqr(age_at_test),
    `Disease duration, median [IQR]` = fmt_median_iqr(dd),
    `EDSS, median [IQR]` = fmt_median_iqr(edss),
    `EDSS available, n` = sum(!is.na(edss)),
    .groups = "drop"
  ) %>%
  left_join(sex_pts %>% group_by(group) %>%
              summarize(`Female, n (%)` = fmt_female(sex), .groups = "drop"), by = "group") %>%
  left_join(trial_counts, by = "group") %>%
  transmute(Group = as.character(group), `N (participants)` = N,
            `Age, median [IQR]`, `Female, n (%)`,
            `Disease duration, median [IQR]`, `EDSS, median [IQR]`,
            `EDSS available, n`,
            `Runs, left hand` = left, `Runs, right hand` = right)

# Total row, then the omnibus tests across the seven groups
table1 <- bind_rows(
  table1,
  tibble(Group = "Total", `N (participants)` = nrow(pts),
         `Age, median [IQR]` = fmt_median_iqr(pts$age_at_test),
         `Female, n (%)` = fmt_female(sex_pts$sex),
         `Disease duration, median [IQR]` = fmt_median_iqr(pts$dd),
         `EDSS, median [IQR]` = fmt_median_iqr(pts$edss),
         `EDSS available, n` = sum(!is.na(pts$edss)),
         `Runs, left hand` = sum(trial_counts$left),
         `Runs, right hand` = sum(trial_counts$right)),
  tibble(Group = "p (omnibus)", `N (participants)` = NA_integer_,
         `Age, median [IQR]` = sprintf("KW p = %.1e",
           kruskal.test(age_at_test ~ group, data = pts)$p.value),
         `Female, n (%)` = sprintf("χ² p = %.3f", suppressWarnings(
           chisq.test(table(sex_pts$group, sex_pts$sex))$p.value)),
         `Disease duration, median [IQR]` = sprintf("KW p = %.1e",
           kruskal.test(dd ~ group, data = pts)$p.value),
         `EDSS, median [IQR]` = sprintf("KW p = %.1e",
           kruskal.test(edss ~ group, data = pts)$p.value),
         `EDSS available, n` = NA_integer_,
         `Runs, left hand` = NA_integer_, `Runs, right hand` = NA_integer_)
)

cat("\nTable 1: Study Population Demographics\n")
print(kable(table1, format = "pipe"))
write_csv(table1, file.path(tabdir, "table1_demographics.csv"))

# =============================================================================
# SUPPLEMENTARY TABLE S1: Group Separation (7 biomarkers)
# =============================================================================
cat("\n--- Supplementary Table S1: Group Separation ---\n")

pairs <- combn(group_levels, 2, simplify = FALSE)

tableS1_rows <- map_dfr(seq_along(bio_vars), function(i) {
  var <- bio_vars[i]
  grp_stats <- ms_first %>%
    group_by(analysis_group) %>%
    summarize(val = fmt_median_iqr(.data[[var]]), .groups = "drop") %>%
    pivot_wider(names_from = analysis_group, values_from = val)

  kw <- kruskal.test(as.formula(paste(var, "~ analysis_group")), data = ms_first)
  hd <- ms_first %>% filter(analysis_group == "HD") %>% pull(!!sym(var))
  sp <- ms_first %>% filter(analysis_group == "SP-MS") %>% pull(!!sym(var))
  wt <- wilcox.test(hd, sp)
  r_eff <- abs(1 - 2 * as.numeric(wt$statistic) / (length(hd) * length(sp)))

  tibble(
    Biomarker = tab_labels[i],
    HD = grp_stats$HD, `RR-MS` = grp_stats$`RR-MS`,
    `SP-MS` = grp_stats$`SP-MS`, `PP-MS` = grp_stats$`PP-MS`,
    `KW p` = formatC(kw$p.value, format = "e", digits = 1),
    `r (HD vs SP-MS)` = sprintf("%.2f", r_eff)
  )
})

print(kable(tableS1_rows, format = "pipe"))
write_csv(tableS1_rows, file.path(tabdir, "tableS1_group_separation.csv"))

# =============================================================================
# SUPPLEMENTARY TABLE S2: ICC Reliability
# =============================================================================
cat("\n--- Supplementary Table S2: ICC Reliability ---\n")

tableS2 <- icc_res %>%
  mutate(
    Biomarker = tab_labels[match(biomarker, bio_vars)],
    ICC = sprintf("%.2f", icc),
    `95% CI` = sprintf("[%.2f, %.2f]", icc_lower, icc_upper),
    N = n_subjects,
    p = ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)),
    # Cicchetti (1994), the scheme cited in the Methods: poor < 0.40,
    # fair 0.40-0.59, good 0.60-0.74, excellent >= 0.75.
    #
    # The submitted table used a 5-tier variant (Excellent/Good/Moderate/Fair/Poor
    # at 0.75/0.60/0.40/0.20). Its upper two bands happened to match Cicchetti, but
    # it renamed 0.40-0.59 to "Moderate" and invented a "Fair" tier at 0.20-0.39,
    # so ICCs of 0.31 and 0.26 were labelled "Fair" where Cicchetti says "Poor".
    Interpretation = case_when(
      icc >= 0.75 ~ "Excellent", icc >= 0.60 ~ "Good",
      icc >= 0.40 ~ "Fair", TRUE ~ "Poor"
    )
  ) %>%
  select(Biomarker, ICC, `95% CI`, N, p, Interpretation)

print(kable(tableS2, format = "pipe"))
write_csv(tableS2, file.path(tabdir, "tableS2_icc_reliability.csv"))

# =============================================================================
# SUPPLEMENTARY TABLE S3: Sensitivity — averaged trials vs single first trial
# =============================================================================
cat("\n--- Supplementary Table S3: Sensitivity (averaged trials) ---\n")

sens_avg_file <- file.path(csvdir, "sensitivity_avg3_vs_first1.csv")
if (file.exists(sens_avg_file)) {
  tableS3 <- read_csv(sens_avg_file, show_col_types = FALSE)
  print(kable(tableS3, format = "pipe"))
  write_csv(tableS3, file.path(tabdir, "tableS3_sensitivity_averaged.csv"))
} else {
  cat("  [skipped] sensitivity_avg3_vs_first1.csv not found\n")
}

# =============================================================================
# SUPPLEMENTARY TABLE S4: Ordinal Logistic Regression Performance
# =============================================================================
cat("\n--- Supplementary Table S4: Ordinal Regression ---\n")

step_mod <- olr$models$stepwise$model
step_test <- olr$eval_test$stepwise
step_train <- olr$eval_train$stepwise

coefs_df <- data.frame(
  Predictor = tab_labels[match(names(coef(step_mod)), bio_vars)],
  Coefficient = coef(step_mod),
  row.names = NULL
)

perf <- tibble(
  Metric = c("C-index (train)", "C-index (test)", "Accuracy (test)",
             "Adjacent accuracy (test)", "Spearman rho (test)",
             "N (train)", "N (test)"),
  Value = c(sprintf("%.3f", step_train$concordance),
            sprintf("%.3f", step_test$concordance),
            sprintf("%.1f%%", 100 * step_test$accuracy),
            sprintf("%.1f%%", 100 * step_test$adjacent_acc),
            sprintf("%.3f", step_test$rho),
            as.character(step_train$n), as.character(step_test$n))
)

cat("\nSupplementary Table S4: OLR Model Performance\n")
print(kable(perf, format = "pipe"))
write_csv(perf, file.path(tabdir, "tableS4_ordinal_regression.csv"))
write_csv(coefs_df, file.path(tabdir, "tableS4_coefficients.csv"))

# =============================================================================
# SUPPLEMENTARY TABLE S5: Luria-Derived Analyses Summary
# =============================================================================
cat("\n--- Supplementary Table S5: Luria Analyses ---\n")

slopes <- luria$complexity_slopes
luria_bio <- luria$luria_biomarkers
sa_data <- luria$speed_accuracy

kw_slope <- kruskal.test(trial_slope ~ analysis_group, data = slopes)
kw_pi <- kruskal.test(perseveration_index ~ analysis_group, data = luria_bio)
kw_switch <- kruskal.test(switch_cost ~ analysis_group, data = luria_bio)
kw_decel <- kruskal.test(deceleration_ms ~ analysis_group, data = luria_bio)
sa_tbl <- table(sa_data$analysis_group, sa_data$quadrant)
sa_chi <- chisq.test(sa_tbl)

tableS5 <- tibble(
  Analysis = c("Complexity × Group interaction", "Error taxonomy (Perseveration Index)",
               "Speed-accuracy dissociation", "Switch cost",
               "Within-trial deceleration", "Error clustering"),
  `Test statistic` = c(
    sprintf("KW H = %.1f", kw_slope$statistic),
    sprintf("KW H = %.1f", kw_pi$statistic),
    sprintf("χ² = %.1f", sa_chi$statistic),
    sprintf("KW H = %.2f", kw_switch$statistic),
    sprintf("KW H = %.2f", kw_decel$statistic),
    sprintf("KW H = %.2f", kruskal.test(mean_run_length ~ analysis_group, data = luria_bio)$statistic)
  ),
  p = c(formatC(kw_slope$p.value, format = "e", digits = 1),
        sprintf("%.4f", kw_pi$p.value),
        formatC(sa_chi$p.value, format = "e", digits = 1),
        sprintf("%.2f", kw_switch$p.value),
        sprintf("%.2f", kw_decel$p.value),
        sprintf("%.2f", kruskal.test(mean_run_length ~ analysis_group, data = luria_bio)$p.value)),
  Result = c("Significant", "Significant", "Significant", "Null", "Null", "Null"),
  # Fixed prose, as published. Kept here so the regenerated table matches the
  # submitted one column-for-column; the statistics above are all computed.
  Interpretation = c(
    "MS groups show steeper drawing duration increase with shape complexity; motor execution capacity limitation",
    "SP-MS elevated perseverative errors (3× HD rate); validates digital Luria construct",
    "HD: speed/accuracy independent; SP-MS: coupled deficit (slow + inaccurate); PP-MS: compensates (slow, preserves accuracy)",
    "MS slowing is generalized across all transitions, not switching-specific",
    "All groups accelerate within trial; 29s trial does not produce micro-fatigue",
    "Errors are isolated events (mean run ~1.2); no cascading failures")
)

print(kable(tableS5, format = "pipe"))
write_csv(tableS5, file.path(tabdir, "tableS5_luria_analyses.csv"))

# =============================================================================
# SUPPLEMENTARY TABLE S6: Sensitivity — DLC-only vs full pipeline
# =============================================================================
cat("\n--- Supplementary Table S6: Sensitivity (DLC vs full) ---\n")

sens_dlc_file <- file.path(csvdir, "sensitivity_dlc_vs_full_all_biomarkers.csv")
if (file.exists(sens_dlc_file)) {
  tableS6 <- read_csv(sens_dlc_file, show_col_types = FALSE)
  print(kable(tableS6, format = "pipe"))
  write_csv(tableS6, file.path(tabdir, "tableS6_sensitivity_dlc.csv"))
} else {
  cat("  [skipped] sensitivity_dlc_vs_full_all_biomarkers.csv not found\n")
}

cat("\n", strrep("=", 70), "\n")
cat("TABLE GENERATION COMPLETE\n")
cat(sprintf("  Output: %s\n", tabdir))
cat(strrep("=", 70), "\n")
