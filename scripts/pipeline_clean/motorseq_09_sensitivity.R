# =============================================================================
# Step 09: Sensitivity Analysis — Non-HD/Non-MS Diagnoses
# Reconstructs the full pipeline output without the diagnosis filter to include
# NIND, OIND, and CIS/RIS patients. Computes all digital biomarkers and the
# OLR composite severity score, then compares groups.
#
# Groups: HD, MS (combined RR+SP+PP), NIND, OIND, CIS/RIS
#
# Input:  rds/ms_trials_raw.rds, rds/corrected_events.rds, rds/ms_timing.rds,
#         rds/ordinal_model_results.rds
#         output/motor_sequencing_complete_sequences.csv
#         input/FM_export_06152026.xlsx
# Output: figures/sensitivity_other_diagnoses.pdf
#         csv/sensitivity_other_diagnoses.csv
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")
library(MASS)
library(readxl)

cat(strrep("=", 70), "\n")
cat("STEP 09: SENSITIVITY — NON-HD/NON-MS DIAGNOSES\n")
cat(strrep("=", 70), "\n\n")

# =============================================================================
# 1. FULL TRIAL DATASET (all diagnoses) WITH THE PRIMARY PIPELINE'S BIOMARKERS
# Revision 1: the submitted step rebuilt the biomarkers here, taking throughput
# from a frozen v1 file and selecting first runs without QC, so HD and MS values
# differed from the primary analysis. It now reads step 04's run-level table for
# every diagnosis and applies the step 05 fail rule (identical for all groups).
# =============================================================================

ms_trials_full <- readRDS(file.path(rdsdir, "ms_trials_alldx.rds")) %>%
  mutate(norm_seq_impairment = MSD_THEORETICAL_MAX - normalized_sequences)

# --- Step 05 fail rule: unscorable AND unsupervised AND contradicted ---
ms_timing <- readRDS(file.path(rdsdir, "ms_timing.rds"))
rt_counts <- ms_timing %>%
  filter(!is.na(reaction_time_ms), reaction_time_ms >= 50, reaction_time_ms <= 5000) %>%
  count(trial_id, name = "n_valid_rt")
exam_dates <- read_excel("./input_raw/FM_neuro_06302026.xlsx") %>%
  rename_with(~ gsub("patient_CLINICALNEURO::", "", .x)) %>%
  transmute(patientcode = PatientCode, exam_date = as.Date(Date)) %>%
  filter(!is.na(patientcode), !is.na(exam_date)) %>% distinct()
setting_tab <- ms_trials_full %>%
  transmute(trial_id, patientcode, run_date = as.Date(test_date)) %>%
  left_join(exam_dates, by = "patientcode", relationship = "many-to-many") %>%
  mutate(dd = abs(as.numeric(run_date - exam_date))) %>%
  group_by(trial_id) %>%
  summarise(setting = ifelse(any(!is.na(dd) & dd <= CLINIC_WINDOW_DAYS), "clinic", "remote"), .groups = "drop")
ms_trials_full <- ms_trials_full %>%
  left_join(rt_counts, by = "trial_id") %>%
  left_join(setting_tab, by = "trial_id") %>%
  mutate(n_valid_rt = tidyr::replace_na(n_valid_rt, 0L),
         qc_unscorable = (!is.na(normalized_sequences) & normalized_sequences == 0) |
                         (!is.na(n_correct) & n_correct == 0) | is.na(n_complete_sequences) |
                         n_valid_rt < 5) %>%
  group_by(patientcode, hand) %>%
  mutate(qc_fail = qc_unscorable & setting == "remote" & sum(!qc_unscorable) >= 1) %>%
  ungroup()

cat(sprintf("  Full dataset: %d runs, %d participants; failed QC: %d runs\n",
            nrow(ms_trials_full), n_distinct(ms_trials_full$patientcode), sum(ms_trials_full$qc_fail)))

# =============================================================================
# 2. ASSIGN EXPANDED DIAGNOSIS GROUPS
# =============================================================================

demog <- read_csv("./input_raw/patient_diagnosis_clean.csv", show_col_types = FALSE)

ms_trials_full <- ms_trials_full %>%
  dplyr::select(-any_of(c("diagnosis", "diagnosis_category", "sex"))) %>%
  left_join(demog, by = "patientcode")

# Expanded group classification
ms_trials_full <- ms_trials_full %>%
  mutate(sensitivity_group = case_when(
    grepl("^PATIENT", patientcode) ~ "HD",
    diagnosis == "Healthy Donor" ~ "HD",
    diagnosis == "MS" ~ "MS",
    diagnosis == "NIND" ~ "NIND",
    diagnosis == "OIND" ~ "OIND",
    diagnosis %in% c("CIS", "RIS") ~ "CIS/RIS",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(sensitivity_group))

sensitivity_levels <- c("HD", "CIS/RIS", "NIND", "OIND", "MS")
ms_trials_full <- ms_trials_full %>%
  mutate(sensitivity_group = factor(sensitivity_group, levels = sensitivity_levels))

cat("\n  Sensitivity groups (all trials):\n")
print(table(ms_trials_full$sensitivity_group))

# =============================================================================
# 3. BUILD FIRST-TRIAL ANALYSIS DATASET
# =============================================================================

ms_first_full <- ms_trials_full %>%
  filter(!qc_fail) %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  slice(1) %>%
  ungroup()

cat(sprintf("\n  First-trial dataset: %d obs, %d patients\n",
            nrow(ms_first_full), n_distinct(ms_first_full$patientcode)))
cat("  Groups:\n")
print(table(ms_first_full$sensitivity_group))

# =============================================================================
# 4. COMPUTE OLR COMPOSITE SEVERITY SCORE
# =============================================================================

# Revision 1: MSC-2 with the deployable full-data weights of step 06b
msc2_coef <- readRDS(file.path(rdsdir, "ordinal_repeated_splits.rds"))$coefficients %>%
  filter(model == "MSC2")
olr_predictors <- msc2_coef$term
cat(sprintf("\n  MSC-2 predictors: %s\n", paste(olr_predictors, collapse = ", ")))
ms_first_full <- ms_first_full %>%
  mutate(olr_severity = {
    X <- as.matrix(across(all_of(olr_predictors)))
    complete <- complete.cases(X)
    lp <- rep(NA_real_, n())
    lp[complete] <- X[complete, , drop = FALSE] %*% msc2_coef$beta_raw
    lp
  })

cat(sprintf("  OLR composite computed: %d / %d with values\n",
            sum(!is.na(ms_first_full$olr_severity)), nrow(ms_first_full)))

# =============================================================================
# 5. GROUP COMPARISONS
# =============================================================================

analysis_vars <- c(bio_vars, "olr_severity")
analysis_labels <- c(bio_labels, "OLR Composite Severity")

cat("\n", strrep("-", 70), "\n")
cat("GROUP COMPARISON: Kruskal-Wallis + pairwise Wilcoxon vs MS\n")
cat(strrep("-", 70), "\n\n")

comparison_results <- map_dfr(seq_along(analysis_vars), function(i) {
  var <- analysis_vars[i]
  label <- analysis_labels[i]
  d <- ms_first_full %>% filter(!is.na(.data[[var]]), !is.infinite(.data[[var]]))
  if (var %in% c("MSI", "SDI")) d <- d %>% filter(.data[[var]] > -3)

  if (n_distinct(d$sensitivity_group) < 2) return(NULL)

  kw <- kruskal.test(reformulate("sensitivity_group", var), data = d)

  # Pairwise vs MS
  pw <- map_dfr(setdiff(sensitivity_levels, "MS"), function(grp) {
    d2 <- d %>% filter(sensitivity_group %in% c("MS", grp))
    if (nrow(d2 %>% filter(sensitivity_group == grp)) < 3) return(NULL)
    wt <- wilcox.test(reformulate("sensitivity_group", var), data = d2)
    tibble(
      comparison = paste(grp, "vs MS"),
      n_grp = sum(d2$sensitivity_group == grp),
      median_grp = median(d2[[var]][d2$sensitivity_group == grp], na.rm = TRUE),
      median_ms = median(d2[[var]][d2$sensitivity_group == "MS"], na.rm = TRUE),
      W = wt$statistic,
      p_pairwise = wt$p.value
    )
  })

  bind_cols(
    tibble(biomarker = label, variable = var, kw_chi2 = kw$statistic, kw_p = kw$p.value),
    if (nrow(pw) > 0) {
      pw %>% summarise(
        comparisons = paste(sprintf("%s: p=%.4f", comparison, p_pairwise), collapse = "; ")
      )
    } else {
      tibble(comparisons = "")
    }
  )
})

cat("\nKruskal-Wallis results across all 5 groups:\n")
comparison_results %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  print(n = 20, width = 120)

# =============================================================================
# 6. FIGURES
# =============================================================================

sensitivity_colors <- c("HD" = "#2ca02c", "CIS/RIS" = "#ff7f0e", "NIND" = "#9467bd",
                        "OIND" = "#d62728", "MS" = "#1f77b4")

# Panel of boxplots for each biomarker
plot_list <- map(seq_along(analysis_vars), function(i) {
  var <- analysis_vars[i]
  label <- analysis_labels[i]
  d <- ms_first_full %>% filter(!is.na(.data[[var]]), !is.infinite(.data[[var]]))
  if (var %in% c("MSI", "SDI")) d <- d %>% filter(.data[[var]] > -3)

  ggplot(d, aes(x = sensitivity_group, y = .data[[var]], fill = sensitivity_group)) +
    geom_boxplot(alpha = 0.7, outlier.size = 0.8) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 0.5) +
    scale_fill_manual(values = sensitivity_colors) +
    labs(title = label, x = "", y = "") +
    theme_minimal(base_size = 9) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1))
})

fig_path <- file.path(figdir, "sensitivity_other_diagnoses.pdf")
pdf(fig_path, width = 14, height = 10)
grid.arrange(grobs = plot_list, ncol = 4,
             top = "Sensitivity: Digital Biomarkers by Diagnosis Group (first trial per hand)")
dev.off()
cat(sprintf("\n  Figure saved: %s\n", fig_path))

# =============================================================================
# 7. SAVE RESULTS
# =============================================================================

write_csv(ms_first_full %>%
            dplyr::select(patientcode, hand, test_date, age_at_test, sex,
                   diagnosis, diagnosis_category, sensitivity_group,
                   all_of(analysis_vars)),
          file.path(csvdir, "sensitivity_other_diagnoses.csv"))

cat(sprintf("  Data saved: %s\n", file.path(csvdir, "sensitivity_other_diagnoses.csv")))

cat("\n", strrep("=", 70), "\n")
cat("STEP 09 COMPLETE: Sensitivity analysis\n")
cat(strrep("=", 70), "\n")
