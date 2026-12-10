# =============================================================================
# Step 05: Biomarker Derivation, QC, ICC & Learning Curves
# Input:  rds/ms_trials.rds, output/ms_biomarkers_all_trials.csv
# Output: rds/ms_trials.rds, rds/ms_first.rds, rds/ms_10.rds,
#         rds/ms_3_90d.rds, rds/ms_10_90d.rds
#         rds/icc_results.rds, rds/icc_results_secondary.rds, rds/group_stats.rds
#         figures/01-08*.pdf
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")

cat(strrep("=", 70), "\n")
cat("STEP 05: BIOMARKER DERIVATION & QC\n")
cat(strrep("=", 70), "\n\n")

# =============================================================================
# 1. LOAD DATA & ASSIGN GROUPS
# =============================================================================

ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))

# Patient-level diagnosis from clean lookup (generated without fill bug)
demog <- read_csv("./input_raw/patient_diagnosis_clean.csv", show_col_types = FALSE)

ms_trials <- ms_trials %>%
  select(-any_of(c("diagnosis", "diagnosis_category", "sex", "analysis_group"))) %>%
  left_join(demog, by = "patientcode")

# Supplement missing sex from patient_age_lookup (includes PATIENT* HD cohort)
age_lookup <- read_csv("./input_raw/patient_age_lookup.csv", show_col_types = FALSE)
if ("sex" %in% names(age_lookup)) {
  sex_lookup <- age_lookup %>%
    filter(!is.na(sex)) %>%
    distinct(patientcode, sex) %>%
    rename(sex_lookup = sex)
  ms_trials <- ms_trials %>%
    left_join(sex_lookup, by = "patientcode") %>%
    mutate(sex = coalesce(sex, sex_lookup)) %>%
    select(-sex_lookup)
  cat("  Sex supplemented from patient_age_lookup.csv\n")
}

ms_trials <- ms_trials %>%
  mutate(analysis_group = case_when(
    grepl("^PATIENT", patientcode) ~ "HD",
    diagnosis == "Healthy Donor" ~ "HD",
    diagnosis == "MS" & diagnosis_category == "SP-MS" ~ "SP-MS",
    diagnosis == "MS" & diagnosis_category == "PP-MS" ~ "PP-MS",
    diagnosis == "MS" & (is.na(diagnosis_category) | diagnosis_category == "RR-MS") ~ "RR-MS",
    TRUE ~ "Other"
  )) %>%
  filter(analysis_group %in% group_levels) %>%
  mutate(analysis_group = factor(analysis_group, levels = group_levels))

# Derive norm_seq_impairment: deficit from theoretical maximum (higher = more impaired)
# Theoretical max = 35 sequences (DLC composition at 1st-percentile RT and drawing speeds:
#   RT=122ms, dot=37ms, line=116ms, circle=318ms → 837ms/seq → floor(30000/837)=35)
MSD_THEORETICAL_MAX <- 35
ms_trials <- ms_trials %>%
  mutate(norm_seq_impairment = MSD_THEORETICAL_MAX - normalized_sequences)

cat(sprintf("  Dataset: %d trials, %d patients\n", nrow(ms_trials), n_distinct(ms_trials$patientcode)))
cat(sprintf("  Groups: HD=%d, RR-MS=%d, SP-MS=%d, PP-MS=%d\n",
            sum(ms_trials$analysis_group == "HD"), sum(ms_trials$analysis_group == "RR-MS"),
            sum(ms_trials$analysis_group == "SP-MS"), sum(ms_trials$analysis_group == "PP-MS")))

# =============================================================================
# 2. TRIAL-LEVEL QC FLAGS
# Tiers:
#   qc_status = "fail"    — unsupervised unscorable run contradicted by own runs; excluded
#   qc_status = "suspect" — questionable, kept but flagged
#   qc_status = "pass"    — clean data
# =============================================================================
cat("\n  Applying trial-level QC flags...\n")

ms_timing <- readRDS(file.path(rdsdir, "ms_timing.rds"))

# Drop any pre-existing QC columns (allows idempotent re-runs)
ms_trials <- ms_trials %>%
  dplyr::select(-starts_with("qc_"), -any_of(c("n_valid_rt")))

# Flag 1: Floor performance (zero sequences or zero correct)
ms_trials <- ms_trials %>%
  mutate(qc_floor = (!is.na(normalized_sequences) & normalized_sequences == 0) |
                    (!is.na(n_correct) & n_correct == 0) |
                    is.na(n_complete_sequences))

# Flag 2: Fewer than 5 valid reaction times
rt_counts <- ms_timing %>%
  filter(!is.na(reaction_time_ms), reaction_time_ms >= 50, reaction_time_ms <= 5000) %>%
  group_by(trial_id) %>%
  summarise(n_valid_rt = n(), .groups = "drop")

ms_trials <- ms_trials %>%
  left_join(rt_counts, by = "trial_id") %>%
  mutate(n_valid_rt = replace_na(n_valid_rt, 0),
         qc_insufficient = n_valid_rt < 5)

# Flag 3: Extreme median RT (> group median + 3*MAD)
group_rt_stats <- ms_trials %>%
  filter(!is.na(median_reaction_time_ms)) %>%
  group_by(analysis_group) %>%
  summarise(grp_median_rt = median(median_reaction_time_ms, na.rm = TRUE),
            grp_mad_rt = mad(median_reaction_time_ms, na.rm = TRUE),
            .groups = "drop")

ms_trials <- ms_trials %>%
  left_join(group_rt_stats, by = "analysis_group") %>%
  mutate(qc_extreme_rt = !is.na(median_reaction_time_ms) &
           median_reaction_time_ms > grp_median_rt + 3 * grp_mad_rt) %>%
  select(-grp_median_rt, -grp_mad_rt)

# Flag 4: High within-trial CV (CV_RT > 1.5)
ms_trials <- ms_trials %>%
  mutate(qc_high_cv = !is.na(cv_reaction_time) & cv_reaction_time > 1.5)

# Flag 5: MAD-based univariate outliers (>=2 biomarkers beyond 3*MAD within group)
ms_trials <- ms_trials %>%
  group_by(analysis_group) %>%
  mutate(across(all_of(bio_vars),
                ~ abs(.x - median(.x, na.rm = TRUE)) > 3 * mad(.x, na.rm = TRUE),
                .names = "qc_mad_{.col}")) %>%
  ungroup() %>%
  mutate(qc_n_mad_flags = rowSums(across(starts_with("qc_mad_")), na.rm = TRUE),
         qc_mad_outlier = qc_n_mad_flags >= 2) %>%
  select(-starts_with("qc_mad_norm"), -starts_with("qc_mad_median"),
         -starts_with("qc_mad_min"), -starts_with("qc_mad_RTLa"),
         -starts_with("qc_mad_cv"), -starts_with("qc_mad_MSI"),
         -starts_with("qc_mad_SDI"), -qc_n_mad_flags)

# Flag 7: Within-subject outlier (norm_seq > 2 SD from own mean, requires 3+ trials)
ms_trials <- ms_trials %>%
  group_by(patientcode, hand) %>%
  mutate(
    n_subj_trials = n(),
    subj_mean_ns = ifelse(n_subj_trials >= 3, mean(norm_seq_impairment, na.rm = TRUE), NA_real_),
    subj_sd_ns = ifelse(n_subj_trials >= 3, sd(norm_seq_impairment, na.rm = TRUE), NA_real_),
    qc_within_subj = !is.na(subj_sd_ns) & subj_sd_ns > 0 &
      abs(norm_seq_impairment - subj_mean_ns) > 2 * subj_sd_ns
  ) %>%
  ungroup() %>%
  mutate(qc_within_subj = replace_na(qc_within_subj, FALSE)) %>%
  select(-n_subj_trials, -subj_mean_ns, -subj_sd_ns)

# Flag 8: Learning curve violation (all participants with 3+ runs on a hand):
# first-run throughput less than half the median throughput of runs 3 onward.
ms_trials <- ms_trials %>%
  mutate(qc_learning_flag = FALSE)

learning_viol <- ms_trials %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  mutate(trial_num = row_number()) %>%
  filter(n() >= 3) %>%
  summarise(
    first_trial_id = first(trial_id),
    first_seq = first(normalized_sequences),
    later_median_seq = median(normalized_sequences[trial_num >= 3], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(!is.na(first_seq), !is.na(later_median_seq), later_median_seq > 2 * first_seq)

if (nrow(learning_viol) > 0) {
  ms_trials <- ms_trials %>%
    mutate(qc_learning_flag = trial_id %in% learning_viol$first_trial_id)
}

# --- Testing setting: clinic (supervised) vs remote (unsupervised) ---
exam_dates <- read_excel("./input_raw/FM_neuro_06302026.xlsx") %>%
  rename_with(~ gsub("patient_CLINICALNEURO::", "", .x)) %>%
  transmute(patientcode = PatientCode, exam_date = as.Date(Date)) %>%
  filter(!is.na(patientcode), !is.na(exam_date)) %>%
  distinct()

trial_setting <- ms_trials %>%
  transmute(trial_id, patientcode, run_date = as.Date(test_date)) %>%
  left_join(exam_dates, by = "patientcode", relationship = "many-to-many") %>%
  mutate(dd = abs(as.numeric(run_date - exam_date))) %>%
  group_by(trial_id) %>%
  summarise(days_to_exam = if (all(is.na(dd))) NA_real_ else min(dd, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(setting = ifelse(!is.na(days_to_exam) & days_to_exam <= CLINIC_WINDOW_DAYS,
                          "clinic", "remote"))

ms_trials <- ms_trials %>%
  select(-any_of(c("days_to_exam", "setting"))) %>%
  left_join(trial_setting, by = "trial_id")

# Assign tiered QC status (identical rules for every diagnostic group).
# A run at floor or with < 5 valid RTs is "unscorable". It is a technical
# failure ("fail") only when it was unsupervised AND the same participant
# produced at least one scorable run with the same hand, i.e. the participant's
# own data contradict it. Otherwise it is kept as a valid worst-case score and
# flagged "suspect".
ms_trials <- ms_trials %>%
  mutate(qc_unscorable = qc_floor | qc_insufficient) %>%
  group_by(patientcode, hand) %>%
  mutate(n_scorable_hand = sum(!qc_unscorable)) %>%
  ungroup() %>%
  mutate(
    qc_remote_contradicted = qc_unscorable & setting == "remote" & n_scorable_hand >= 1,
    qc_status = case_when(
      qc_remote_contradicted ~ "fail",
      qc_unscorable ~ "suspect",
      qc_extreme_rt | qc_high_cv | qc_mad_outlier |
        qc_within_subj | qc_learning_flag ~ "suspect",
      TRUE ~ "pass"
    ),
    qc_status = factor(qc_status, levels = c("pass", "suspect", "fail")),
    # Alternative exclusion rules, kept for the sensitivity analyses:
    #   strict      - every unscorable run fails, in every group
    #   sufficiency - only runs with < 5 valid RTs fail, in every group
    #   submitted   - the submitted rule: unscorable HD runs fail (MS kept), plus
    #                 HD participants with zero pass runs (added below)
    qc_fail_strict = qc_unscorable,
    qc_fail_sufficiency = qc_insufficient,
    # submitted rule: HD runs unscorable or outside the 25-32 s window (the
    # submitted step 04 left those without throughput)
    qc_fail_submitted = analysis_group == "HD" & (qc_unscorable | outside_block %in% TRUE)
  ) %>%
  select(-n_scorable_hand)

# Submitted rule, second part: the HD subject-level exclusion (zero "pass"
# runs under the submitted tiering). Retained only as a sensitivity column.
submitted_tier <- with(ms_trials, case_when(
  qc_fail_submitted ~ "fail",
  qc_unscorable | qc_extreme_rt | qc_high_cv | qc_mad_outlier | qc_within_subj ~ "suspect",
  TRUE ~ "pass"))
hd_zero_pass <- ms_trials %>%
  mutate(tier = submitted_tier) %>%
  filter(analysis_group == "HD") %>%
  group_by(patientcode) %>%
  summarise(n_pass = sum(tier == "pass"), .groups = "drop") %>%
  filter(n_pass == 0) %>%
  pull(patientcode)
ms_trials <- ms_trials %>%
  mutate(qc_fail_submitted = qc_fail_submitted | patientcode %in% hd_zero_pass)

cat("  Testing setting (runs):\n")
print(table(ms_trials$analysis_group, ms_trials$setting))
cat("  Fail counts under each rule (runs): primary / strict / sufficiency / submitted\n")
print(ms_trials %>% group_by(analysis_group) %>%
        summarise(primary = sum(qc_status == "fail"), strict = sum(qc_fail_strict),
                  sufficiency = sum(qc_fail_sufficiency),
                  submitted = sum(qc_fail_submitted), .groups = "drop"))

# QC reasons string
qc_flag_cols <- c("qc_floor", "qc_insufficient", "qc_extreme_rt", "qc_high_cv",
                  "qc_mad_outlier", "qc_within_subj", "qc_learning_flag",
                  "qc_remote_contradicted")
qc_flag_labels <- c("floor_performance", "insufficient_data", "extreme_rt", "high_cv",
                    "mad_outlier", "within_subj_outlier", "learning_violation",
                    "remote_contradicted_by_own_runs")

ms_trials <- ms_trials %>%
  mutate(qc_reasons = apply(
    across(all_of(qc_flag_cols)), 1,
    function(row) paste(qc_flag_labels[which(row == TRUE)], collapse = ", ")
  ))

cat(sprintf("  QC: pass=%d (%.1f%%), suspect=%d (%.1f%%), fail=%d (%.1f%%)\n",
            sum(ms_trials$qc_status == "pass"), 100 * mean(ms_trials$qc_status == "pass"),
            sum(ms_trials$qc_status == "suspect"), 100 * mean(ms_trials$qc_status == "suspect"),
            sum(ms_trials$qc_status == "fail"), 100 * mean(ms_trials$qc_status == "fail")))

# (No subject-level exclusion: every participant's scorable runs are retained.
#  The submitted HD subject-level rule survives only in qc_fail_submitted.)

# =============================================================================
# 3. BUILD ANALYSIS DATASETS
# =============================================================================

ms_first <- ms_trials %>%
  filter(qc_status != "fail") %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  slice(1) %>%
  ungroup()

ms_10 <- ms_trials %>%
  filter(qc_status != "fail") %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  slice_head(n = 10) %>%
  ungroup()

# PRIMARY reliability: first 3 trials within 90-day span
ms_3_90d <- ms_trials %>%
  filter(qc_status != "fail") %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  slice_head(n = 3) %>%
  mutate(span_days = as.numeric(as.Date(max(test_date)) - as.Date(min(test_date)))) %>%
  filter(span_days <= 90) %>%
  ungroup()

# PRIMARY learning curve: first 10 trials within 90-day span
ms_10_90d <- ms_trials %>%
  filter(qc_status != "fail") %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  slice_head(n = 10) %>%
  mutate(span_days = as.numeric(as.Date(max(test_date)) - as.Date(min(test_date)))) %>%
  filter(span_days <= 90) %>%
  ungroup()

cat(sprintf("  First trial: %d | First 10: %d | 3 trials <=90d: %d | 10 trials <=90d: %d\n",
            nrow(ms_first), nrow(ms_10), nrow(ms_3_90d), nrow(ms_10_90d)))

# =============================================================================
# 4. FIGURES: SAMPLE OVERVIEW, BIOMARKER DISTRIBUTIONS, CORRELATION MATRIX
# =============================================================================
cat("\n  Generating figures...\n")

# --- 01: Sample Overview ---
p_groups <- ms_first %>%
  count(analysis_group) %>%
  ggplot(aes(x = analysis_group, y = n, fill = analysis_group)) +
  geom_col(alpha = 0.8) + geom_text(aes(label = n), vjust = -0.3) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Patient Counts (first trial)", x = "", y = "N") +
  theme_minimal() + theme(legend.position = "none")

p_trials <- ms_trials %>%
  count(patientcode, hand) %>%
  ggplot(aes(x = pmin(n, 30))) +
  geom_histogram(bins = 30, fill = "#3498db", alpha = 0.7) +
  labs(title = "Trials per Patient-Hand", x = "N trials", y = "Count") +
  theme_minimal()

p_age <- ms_first %>%
  filter(!is.na(age_at_test)) %>%
  ggplot(aes(x = age_at_test, fill = analysis_group)) +
  geom_density(alpha = 0.4) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Age Distribution", x = "Age (years)", y = "Density") +
  theme_minimal() + theme(legend.position = "bottom")

p_ver <- ms_trials %>%
  count(app_ver) %>%
  mutate(app_ver = reorder(app_ver, n)) %>%
  ggplot(aes(x = app_ver, y = n)) +
  geom_col(fill = "#2c3e50", alpha = 0.7) +
  coord_flip() +
  labs(title = "Trials by App Version", x = "", y = "N trials") +
  theme_minimal()

ggsave(file.path(figdir, "01_sample_overview.pdf"),
       arrangeGrob(p_groups, p_trials, p_age, p_ver, ncol = 2, nrow = 2),
       width = 14, height = 11)
cat("    01_sample_overview.pdf\n")

# --- 02: Biomarker Distributions ---
plot_qc_panel <- function(df_first, df_10, var, label) {
  d1 <- df_first %>% filter(!is.na(.data[[var]]), !is.infinite(.data[[var]]))
  d10 <- df_10 %>% filter(!is.na(.data[[var]]), !is.infinite(.data[[var]]))

  p_hist <- ggplot(d1, aes(x = .data[[var]], fill = analysis_group)) +
    geom_histogram(bins = 40, alpha = 0.6, position = "identity") +
    scale_fill_manual(values = group_colors) +
    labs(title = paste(label, "- First Trial"), x = label, y = "Count") +
    theme_minimal() + theme(legend.position = "none")

  p_dens <- ggplot(d1, aes(x = .data[[var]], fill = analysis_group, color = analysis_group)) +
    geom_density(alpha = 0.3) +
    scale_fill_manual(values = group_colors) + scale_color_manual(values = group_colors) +
    labs(title = "Density by Group", x = label, y = "Density") +
    theme_minimal() + theme(legend.position = "bottom", legend.title = element_blank())

  p_dens10 <- ggplot(d10, aes(x = .data[[var]], fill = analysis_group, color = analysis_group)) +
    geom_density(alpha = 0.3) +
    scale_fill_manual(values = group_colors) + scale_color_manual(values = group_colors) +
    labs(title = sprintf("First 10 Trials (N=%d)", nrow(d10)), x = label, y = "Density") +
    theme_minimal() + theme(legend.position = "none")

  p_box <- ggplot(d1, aes(x = analysis_group, y = .data[[var]], fill = analysis_group)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
    stat_compare_means(comparisons = combn(levels(d1$analysis_group), 2, simplify = FALSE),
                       method = "wilcox.test", label = "p.format", size = 2.5,
                       step.increase = 0.07) +
    scale_fill_manual(values = group_colors) +
    labs(title = "First Trial - Boxplot", x = "", y = label) +
    theme_minimal() + theme(legend.position = "none")

  p_box10 <- ggplot(d10, aes(x = analysis_group, y = .data[[var]], fill = analysis_group)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
    stat_compare_means(comparisons = combn(levels(d10$analysis_group), 2, simplify = FALSE),
                       method = "wilcox.test", label = "p.format", size = 2.5,
                       step.increase = 0.07) +
    scale_fill_manual(values = group_colors) +
    labs(title = "First 10 - Boxplot", x = "", y = label) +
    theme_minimal() + theme(legend.position = "none")

  d10_num <- d10 %>% group_by(patientcode, hand) %>% mutate(trial_num = row_number()) %>% ungroup()
  p_trial <- ggplot(d10_num, aes(x = trial_num, y = .data[[var]], color = analysis_group)) +
    geom_jitter(alpha = 0.2, size = 0.8, width = 0.2) +
    scale_color_manual(values = group_colors) +
    labs(title = "By Trial Number", x = "Trial #", y = label) +
    theme_minimal() + theme(legend.position = "none")

  arrangeGrob(p_hist, p_dens, p_dens10, p_box, p_box10, p_trial, ncol = 2, nrow = 3)
}

for (i in seq_along(bio_vars)) {
  fname <- sprintf("02_%s_%s.pdf", LETTERS[i], bio_vars[i])
  ggsave(file.path(figdir, fname),
         plot_qc_panel(ms_first, ms_10, bio_vars[i], bio_labels[i]),
         width = 12, height = 14)
  cat(sprintf("    %s\n", fname))
}

# --- 03: Correlation Matrix ---
cor_data <- ms_first %>%
  select(all_of(bio_vars)) %>%
  filter(complete.cases(.)) %>%
  filter_all(all_vars(!is.infinite(.)))

cor_mat <- cor(cor_data, method = "spearman", use = "complete.obs")
cor_test <- corr.test(cor_data, method = "spearman", adjust = "holm")
p_mat <- cor_test$p

pdf(file.path(figdir, "03_intercorrelation.pdf"), width = 10, height = 10)
corrplot(cor_mat, method = "color", addCoef.col = "black", number.cex = 0.6,
         tl.col = "black", tl.cex = 0.7,
         p.mat = p_mat, sig.level = 0.05, insig = "pch", pch.cex = 2,
         title = "Biomarker Inter-correlations (Spearman, Holm-adjusted, first trial)\nX = not significant (p > 0.05)",
         mar = c(0, 0, 3, 0))
dev.off()
cat("    03_intercorrelation.pdf\n")

# =============================================================================
# 5. ICC ANALYSIS (TEST-RETEST RELIABILITY)
# =============================================================================
cat("\n  Computing ICC...\n")

compute_icc <- function(df, var, max_trials = 10, min_reps = 2) {
  wide <- df %>%
    filter(!is.na(.data[[var]]), !is.infinite(.data[[var]])) %>%
    group_by(patientcode, hand) %>% arrange(test_date) %>%
    mutate(trial_num = row_number()) %>% filter(trial_num <= max_trials) %>% ungroup() %>%
    select(patientcode, hand, trial_num, value = all_of(var)) %>%
    pivot_wider(names_from = trial_num, values_from = value, names_prefix = "t")

  data_cols <- grep("^t[0-9]+$", names(wide), value = TRUE)
  wide$n_obs <- rowSums(!is.na(wide[data_cols]))
  wide <- wide %>% filter(n_obs >= min_reps)
  if (nrow(wide) < 10) return(NULL)
  mat <- as.matrix(wide[data_cols])
  result <- tryCatch(icc(mat, model = "twoway", type = "consistency", unit = "single"),
                     error = function(e) NULL)
  if (is.null(result)) return(NULL)
  tibble(biomarker = var, icc = result$value, icc_lower = result$lbound,
         icc_upper = result$ubound, n_subjects = nrow(wide), p_value = result$p.value)
}

# PRIMARY: first 3 trials, span <= 90 days
icc_results <- map_dfr(bio_vars, ~ compute_icc(ms_3_90d, .x, max_trials = 3))
cat("  PRIMARY ICC (3 trials, <=90d):\n")
print(icc_results %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

# SECONDARY: first 10 trials, unrestricted span
icc_results_secondary <- map_dfr(bio_vars, ~ compute_icc(ms_10, .x, max_trials = 10))
cat("  SECONDARY ICC (10 trials, unrestricted):\n")
print(icc_results_secondary %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

# ICC figure
icc_combined <- bind_rows(
  icc_results %>% mutate(analysis = "Primary (3 trials, <=90d)"),
  icc_results_secondary %>% mutate(analysis = "Secondary (10 trials, unrestricted)")
)

p_icc <- icc_combined %>%
  mutate(biomarker = factor(biomarker, levels = rev(bio_vars))) %>%
  ggplot(aes(x = icc, y = biomarker, color = analysis, shape = analysis)) +
  geom_point(size = 3, position = position_dodge(width = 0.4)) +
  geom_errorbarh(aes(xmin = icc_lower, xmax = icc_upper),
                 height = 0.3, position = position_dodge(width = 0.4)) +
  # Cicchetti (1994) reliability bands: poor <0.40, fair 0.40-0.59,
  # good 0.60-0.74, excellent >=0.75
  geom_vline(xintercept = c(0.4, 0.6, 0.75), linetype = "dashed", color = "grey60") +
  scale_y_discrete(labels = setNames(bio_acronyms, bio_vars)) +
  scale_color_manual(values = c("Primary (3 trials, <=90d)" = "#e74c3c",
                                "Secondary (10 trials, unrestricted)" = "#3498db")) +
  labs(title = "ICC(3,1) Test-Retest Reliability",
       subtitle = "Primary: first 3 trials within 90 days | Secondary: first 10 trials unrestricted",
       x = "ICC (95% CI)", y = "", color = "", shape = "") +
  theme_minimal() + theme(legend.position = "bottom")

ggsave(file.path(figdir, "05_icc.pdf"), p_icc, width = 11, height = 8)
cat("    05_icc.pdf\n")

# =============================================================================
# 6. GROUP SEPARATION STATISTICS
# =============================================================================
cat("\n  Group separation (KW + Wilcoxon HD vs SP-MS)...\n")

group_stats <- map_dfr(bio_vars, function(v) {
  d <- ms_first %>% filter(!is.na(.data[[v]]), !is.infinite(.data[[v]]))
  kw <- kruskal.test(as.formula(paste(v, "~ analysis_group")), data = d)
  hd <- d %>% filter(analysis_group == "HD") %>% pull(!!sym(v))
  spms <- d %>% filter(analysis_group == "SP-MS") %>% pull(!!sym(v))
  if (length(hd) < 5 || length(spms) < 5) return(NULL)
  wt <- wilcox.test(hd, spms)
  r_effect <- 1 - 2 * as.numeric(wt$statistic) / (length(hd) * length(spms))
  tibble(biomarker = v, kw_p = kw$p.value, r_HD_vs_SPMS = r_effect,
         median_HD = median(hd), median_SPMS = median(spms))
})

print(group_stats %>% arrange(desc(abs(r_HD_vs_SPMS))) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))))

# =============================================================================
# 7. LEARNING CURVE ANALYSIS (LME)
# =============================================================================
cat("\n  Learning curve analysis...\n")

# PRIMARY: 90-day restricted dataset
learning_data <- ms_10_90d %>%
  group_by(patientcode, hand) %>% arrange(test_date) %>%
  mutate(trial_num = row_number()) %>% ungroup() %>%
  mutate(group = case_when(
    analysis_group %in% c("SP-MS", "PP-MS") ~ "P-MS",
    TRUE ~ as.character(analysis_group)
  )) %>%
  mutate(group = factor(group, levels = c("HD", "RR-MS", "P-MS")))

cat(sprintf("  PRIMARY learning data (<=90d): %d trials, %d patient-hands\n",
            nrow(learning_data), n_distinct(paste(learning_data$patientcode, learning_data$hand))))

learning_summary <- learning_data %>%
  group_by(group, trial_num) %>%
  summarise(
    n = n(),
    mean_rt = mean(median_reaction_time_ms, na.rm = TRUE),
    sd_rt = sd(median_reaction_time_ms, na.rm = TRUE),
    se_rt = sd_rt / sqrt(n()),
    median_rt = median(median_reaction_time_ms, na.rm = TRUE),
    q25_rt = quantile(median_reaction_time_ms, 0.25, na.rm = TRUE),
    q75_rt = quantile(median_reaction_time_ms, 0.75, na.rm = TRUE),
    mean_ns = mean(norm_seq_impairment, na.rm = TRUE),
    sd_ns = sd(norm_seq_impairment, na.rm = TRUE),
    se_ns = sd_ns / sqrt(n()),
    median_ns = median(norm_seq_impairment, na.rm = TRUE),
    q25_ns = quantile(norm_seq_impairment, 0.25, na.rm = TRUE),
    q75_ns = quantile(norm_seq_impairment, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

learn_colors <- c("HD" = "#2ca02c", "RR-MS" = "#e67e22", "P-MS" = "#1f77b4")

# Mean +/- SE plots
p_learn_rt_mean <- ggplot(learning_summary, aes(x = trial_num, color = group, fill = group)) +
  geom_ribbon(aes(ymin = mean_rt - se_rt, ymax = mean_rt + se_rt), alpha = 0.2, color = NA) +
  geom_line(aes(y = mean_rt), linewidth = 1.2) +
  geom_point(aes(y = mean_rt), size = 2) +
  scale_color_manual(values = learn_colors) + scale_fill_manual(values = learn_colors) +
  scale_x_continuous(breaks = 1:10) +
  labs(title = "Reaction Time: Mean +/- SE (<=90d span)", x = "Trial #", y = "Median RT (ms)") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")

p_learn_ns_mean <- ggplot(learning_summary, aes(x = trial_num, color = group, fill = group)) +
  geom_ribbon(aes(ymin = mean_ns - se_ns, ymax = mean_ns + se_ns), alpha = 0.2, color = NA) +
  geom_line(aes(y = mean_ns), linewidth = 1.2) +
  geom_point(aes(y = mean_ns), size = 2) +
  scale_color_manual(values = learn_colors) + scale_fill_manual(values = learn_colors) +
  scale_x_continuous(breaks = 1:10) +
  labs(title = "MSD: Mean +/- SE (<=90d span)", x = "Trial #", y = "MSD") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")

# Median +/- IQR plots
p_learn_rt_median <- ggplot(learning_summary, aes(x = trial_num, color = group, fill = group)) +
  geom_ribbon(aes(ymin = q25_rt, ymax = q75_rt), alpha = 0.15, color = NA) +
  geom_line(aes(y = median_rt), linewidth = 1.2) +
  geom_point(aes(y = median_rt), size = 2) +
  scale_color_manual(values = learn_colors) + scale_fill_manual(values = learn_colors) +
  scale_x_continuous(breaks = 1:10) +
  labs(title = "Reaction Time: Median +/- IQR (<=90d span)", x = "Trial #", y = "Median RT (ms)") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")

p_learn_ns_median <- ggplot(learning_summary, aes(x = trial_num, color = group, fill = group)) +
  geom_ribbon(aes(ymin = q25_ns, ymax = q75_ns), alpha = 0.15, color = NA) +
  geom_line(aes(y = median_ns), linewidth = 1.2) +
  geom_point(aes(y = median_ns), size = 2) +
  scale_color_manual(values = learn_colors) + scale_fill_manual(values = learn_colors) +
  scale_x_continuous(breaks = 1:10) +
  labs(title = "MSD: Median +/- IQR (<=90d span)", x = "Trial #", y = "MSD") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")

# --- MODEL 1 [PRIMARY]: trial_num x group (<=90d span) ---
cat("  Model 1 [PRIMARY]: trial_num x group (<=90d)...\n")
lme_rt <- lmer(median_reaction_time_ms ~ trial_num * group + (1 | patientcode:hand),
               data = learning_data %>% filter(!is.na(median_reaction_time_ms)))
lme_ns <- lmer(norm_seq_impairment ~ trial_num * group + (1 | patientcode:hand),
               data = learning_data %>% filter(!is.na(norm_seq_impairment)))

anova_rt <- anova(lme_rt)
anova_ns <- anova(lme_ns)

rt_interaction_p <- anova_rt["trial_num:group", "Pr(>F)"]
ns_interaction_p <- anova_ns["trial_num:group", "Pr(>F)"]
rt_trial_p <- anova_rt["trial_num", "Pr(>F)"]
ns_trial_p <- anova_ns["trial_num", "Pr(>F)"]

rt_coefs <- fixef(lme_rt)
ns_coefs <- fixef(lme_ns)
rt_slopes <- c(
  HD = rt_coefs["trial_num"],
  `RR-MS` = rt_coefs["trial_num"] + rt_coefs["trial_num:groupRR-MS"],
  `P-MS` = rt_coefs["trial_num"] + rt_coefs["trial_num:groupP-MS"]
)
ns_slopes <- c(
  HD = ns_coefs["trial_num"],
  `RR-MS` = ns_coefs["trial_num"] + ns_coefs["trial_num:groupRR-MS"],
  `P-MS` = ns_coefs["trial_num"] + ns_coefs["trial_num:groupP-MS"]
)

cat(sprintf("    RT slopes (ms/trial): HD=%.2f, RR-MS=%.2f, P-MS=%.2f | interaction p=%.2e\n",
            rt_slopes[1], rt_slopes[2], rt_slopes[3], rt_interaction_p))
cat(sprintf("    NS slopes (seq/trial): HD=%.3f, RR-MS=%.3f, P-MS=%.3f | interaction p=%.2e\n",
            ns_slopes[1], ns_slopes[2], ns_slopes[3], ns_interaction_p))

# --- MODEL 2: days_since_first x group (<=90d, time-based) ---
cat("  Model 2: days_since_first x group (<=90d)...\n")
learning_data <- learning_data %>%
  group_by(patientcode, hand) %>%
  mutate(days_since_first = as.numeric(as.Date(test_date) - min(as.Date(test_date)))) %>%
  ungroup()

lme_rt_time <- lmer(median_reaction_time_ms ~ days_since_first * group + (1 | patientcode:hand),
                    data = learning_data %>% filter(!is.na(median_reaction_time_ms)))
lme_ns_time <- lmer(norm_seq_impairment ~ days_since_first * group + (1 | patientcode:hand),
                    data = learning_data %>% filter(!is.na(norm_seq_impairment)))

anova_rt_time <- anova(lme_rt_time)
anova_ns_time <- anova(lme_ns_time)

rt_time_interaction_p <- anova_rt_time["days_since_first:group", "Pr(>F)"]
ns_time_interaction_p <- anova_ns_time["days_since_first:group", "Pr(>F)"]

rt_time_coefs <- fixef(lme_rt_time)
ns_time_coefs <- fixef(lme_ns_time)
rt_time_slopes <- c(
  HD = rt_time_coefs["days_since_first"],
  `RR-MS` = rt_time_coefs["days_since_first"] + rt_time_coefs["days_since_first:groupRR-MS"],
  `P-MS` = rt_time_coefs["days_since_first"] + rt_time_coefs["days_since_first:groupP-MS"]
)
ns_time_slopes <- c(
  HD = ns_time_coefs["days_since_first"],
  `RR-MS` = ns_time_coefs["days_since_first"] + ns_time_coefs["days_since_first:groupRR-MS"],
  `P-MS` = ns_time_coefs["days_since_first"] + ns_time_coefs["days_since_first:groupP-MS"]
)

cat(sprintf("    RT slopes (ms/day): HD=%.3f, RR-MS=%.3f, P-MS=%.3f | interaction p=%.2e\n",
            rt_time_slopes[1], rt_time_slopes[2], rt_time_slopes[3], rt_time_interaction_p))
cat(sprintf("    NS slopes (seq/day): HD=%.4f, RR-MS=%.4f, P-MS=%.4f | interaction p=%.2e\n",
            ns_time_slopes[1], ns_time_slopes[2], ns_time_slopes[3], ns_time_interaction_p))

# --- MODEL 3 [SECONDARY]: trial_num x group (unrestricted span) ---
cat("  Model 3 [SECONDARY]: trial_num x group (unrestricted)...\n")
learning_data_unrestricted <- ms_10 %>%
  group_by(patientcode, hand) %>% arrange(test_date) %>%
  mutate(trial_num = row_number()) %>% ungroup() %>%
  mutate(group = case_when(
    analysis_group %in% c("SP-MS", "PP-MS") ~ "P-MS",
    TRUE ~ as.character(analysis_group)
  )) %>%
  mutate(group = factor(group, levels = c("HD", "RR-MS", "P-MS")))

lme_rt_unrestricted <- tryCatch(
  lmer(median_reaction_time_ms ~ trial_num * group + (1 | patientcode:hand),
       data = learning_data_unrestricted %>% filter(!is.na(median_reaction_time_ms))),
  error = function(e) NULL)
lme_ns_unrestricted <- tryCatch(
  lmer(norm_seq_impairment ~ trial_num * group + (1 | patientcode:hand),
       data = learning_data_unrestricted %>% filter(!is.na(norm_seq_impairment))),
  error = function(e) NULL)

if (!is.null(lme_rt_unrestricted) && !is.null(lme_ns_unrestricted)) {
  anova_rt_unrestricted <- anova(lme_rt_unrestricted)
  anova_ns_unrestricted <- anova(lme_ns_unrestricted)
  rt_unrestricted_interaction_p <- anova_rt_unrestricted["trial_num:group", "Pr(>F)"]
  ns_unrestricted_interaction_p <- anova_ns_unrestricted["trial_num:group", "Pr(>F)"]

  rt_unrestricted_coefs <- fixef(lme_rt_unrestricted)
  ns_unrestricted_coefs <- fixef(lme_ns_unrestricted)
  rt_unrestricted_slopes <- c(
    HD = rt_unrestricted_coefs["trial_num"],
    `RR-MS` = rt_unrestricted_coefs["trial_num"] + ifelse("trial_num:groupRR-MS" %in% names(rt_unrestricted_coefs),
              rt_unrestricted_coefs["trial_num:groupRR-MS"], 0),
    `P-MS` = rt_unrestricted_coefs["trial_num"] + ifelse("trial_num:groupP-MS" %in% names(rt_unrestricted_coefs),
              rt_unrestricted_coefs["trial_num:groupP-MS"], 0)
  )
  ns_unrestricted_slopes <- c(
    HD = ns_unrestricted_coefs["trial_num"],
    `RR-MS` = ns_unrestricted_coefs["trial_num"] + ifelse("trial_num:groupRR-MS" %in% names(ns_unrestricted_coefs),
              ns_unrestricted_coefs["trial_num:groupRR-MS"], 0),
    `P-MS` = ns_unrestricted_coefs["trial_num"] + ifelse("trial_num:groupP-MS" %in% names(ns_unrestricted_coefs),
              ns_unrestricted_coefs["trial_num:groupP-MS"], 0)
  )

  cat(sprintf("    RT slopes: HD=%.2f, RR-MS=%.2f, P-MS=%.2f | interaction p=%.2e\n",
              rt_unrestricted_slopes[1], rt_unrestricted_slopes[2], rt_unrestricted_slopes[3], rt_unrestricted_interaction_p))
  cat(sprintf("    NS slopes: HD=%.3f, RR-MS=%.3f, P-MS=%.3f | interaction p=%.2e\n",
              ns_unrestricted_slopes[1], ns_unrestricted_slopes[2], ns_unrestricted_slopes[3], ns_unrestricted_interaction_p))
} else {
  rt_unrestricted_interaction_p <- NA
  ns_unrestricted_interaction_p <- NA
  rt_unrestricted_slopes <- c(HD = NA, `RR-MS` = NA, `P-MS` = NA)
  ns_unrestricted_slopes <- c(HD = NA, `RR-MS` = NA, `P-MS` = NA)
  cat("    Insufficient data for unrestricted LME\n")
}

# Learning curve figure with statistics panel
format_p <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.4f", p))

learn_primary_summary <- learning_data %>%
  group_by(group) %>%
  summarise(n_series = n_distinct(paste(patientcode, hand)), .groups = "drop")

learn_unrestricted_summary <- learning_data_unrestricted %>%
  group_by(group) %>%
  summarise(n_series = n_distinct(paste(patientcode, hand)), .groups = "drop")

stats_text <- c(
  "LEARNING EFFECT: LINEAR MIXED-EFFECTS MODELS",
  strrep("=", 70),
  "",
  "MODEL 1 [PRIMARY]: trial_num x group + (1|patient:hand)  [<=90d SPAN]",
  strrep("-", 70),
  sprintf("  N series: HD=%d, RR-MS=%d, P-MS=%d",
          learn_primary_summary$n_series[learn_primary_summary$group == "HD"],
          ifelse("RR-MS" %in% learn_primary_summary$group, learn_primary_summary$n_series[learn_primary_summary$group == "RR-MS"], 0),
          ifelse("P-MS" %in% learn_primary_summary$group, learn_primary_summary$n_series[learn_primary_summary$group == "P-MS"], 0)),
  sprintf("  RT:  interaction F=%.1f, p=%s", anova_rt["trial_num:group", "F value"], format_p(rt_interaction_p)),
  sprintf("       slopes: HD=%.1f, RR-MS=%.1f, P-MS=%.1f ms/trial", rt_slopes[1], rt_slopes[2], rt_slopes[3]),
  sprintf("  NS:  interaction F=%.1f, p=%s", anova_ns["trial_num:group", "F value"], format_p(ns_interaction_p)),
  sprintf("       slopes: HD=%.2f, RR-MS=%.2f, P-MS=%.2f seq/trial", ns_slopes[1], ns_slopes[2], ns_slopes[3]),
  "",
  "MODEL 2: days_since_first x group + (1|patient:hand)  [<=90d, TIME-BASED]",
  strrep("-", 70),
  sprintf("  RT:  interaction p=%s", format_p(rt_time_interaction_p)),
  sprintf("       slopes: HD=%.2f, RR-MS=%.2f, P-MS=%.2f ms/day", rt_time_slopes[1], rt_time_slopes[2], rt_time_slopes[3]),
  sprintf("  NS:  interaction p=%s", format_p(ns_time_interaction_p)),
  sprintf("       slopes: HD=%.4f, RR-MS=%.4f, P-MS=%.4f seq/day", ns_time_slopes[1], ns_time_slopes[2], ns_time_slopes[3]),
  "",
  "MODEL 3 [SECONDARY]: trial_num x group  [UNRESTRICTED SPAN]",
  strrep("-", 70)
)
if (!is.na(rt_unrestricted_interaction_p)) {
  stats_text <- c(stats_text,
    sprintf("  N series: HD=%d, RR-MS=%d, P-MS=%d",
            learn_unrestricted_summary$n_series[learn_unrestricted_summary$group == "HD"],
            ifelse("RR-MS" %in% learn_unrestricted_summary$group, learn_unrestricted_summary$n_series[learn_unrestricted_summary$group == "RR-MS"], 0),
            ifelse("P-MS" %in% learn_unrestricted_summary$group, learn_unrestricted_summary$n_series[learn_unrestricted_summary$group == "P-MS"], 0)),
    sprintf("  RT:  interaction p=%s", format_p(rt_unrestricted_interaction_p)),
    sprintf("       slopes: HD=%.1f, RR-MS=%.1f, P-MS=%.1f ms/trial", rt_unrestricted_slopes[1], rt_unrestricted_slopes[2], rt_unrestricted_slopes[3]),
    sprintf("  NS:  interaction p=%s", format_p(ns_unrestricted_interaction_p)),
    sprintf("       slopes: HD=%.2f, RR-MS=%.2f, P-MS=%.2f seq/trial", ns_unrestricted_slopes[1], ns_unrestricted_slopes[2], ns_unrestricted_slopes[3]),
    sprintf("  NOTE: ITI confound - HD median ITI ~1 day vs MS ~months")
  )
} else {
  stats_text <- c(stats_text, "  Insufficient data for unrestricted LME")
}

p_stats <- ggplot() +
  annotate("text", x = 0, y = 0.5, label = paste(stats_text, collapse = "\n"),
           family = "mono", size = 2.8, hjust = 0, vjust = 0.5) +
  xlim(-0.05, 1) + ylim(0, 1) + theme_void()

ggsave(file.path(figdir, "06_learning.pdf"),
       arrangeGrob(p_learn_rt_mean, p_learn_ns_mean,
                   p_learn_rt_median, p_learn_ns_median,
                   p_stats,
                   ncol = 2, nrow = 3,
                   layout_matrix = rbind(c(1, 2), c(3, 4), c(5, 5))),
       width = 14, height = 16)
cat("    06_learning.pdf\n")

# =============================================================================
# 8. AGE & OUTLIER FIGURES
# =============================================================================

# --- 07: Outlier Inspection ---
ms_outlier_plots <- map2(bio_vars, bio_labels, function(v, l) {
  d <- ms_10 %>% filter(!is.na(.data[[v]]), !is.infinite(.data[[v]])) %>%
    group_by(analysis_group) %>%
    mutate(z = (.data[[v]] - mean(.data[[v]])) / sd(.data[[v]]),
           outlier = abs(z) > 3) %>% ungroup()
  n_out <- sum(d$outlier)
  ggplot(d, aes(x = analysis_group, y = .data[[v]], color = outlier)) +
    geom_jitter(alpha = 0.3, size = 0.8, width = 0.25) +
    scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
    labs(title = sprintf("%s (outliers: %d)", l, n_out), x = "", y = l) +
    theme_minimal() + theme(legend.position = "none")
})

ggsave(file.path(figdir, "07_outliers.pdf"),
       arrangeGrob(grobs = ms_outlier_plots, ncol = 3,
                   nrow = ceiling(length(ms_outlier_plots) / 3)),
       width = 16, height = ceiling(length(ms_outlier_plots) / 3) * 4.5)
cat("    07_outliers.pdf\n")

# --- 08: Age Plots ---
regression_colors <- c("HD" = "#2ca02c", "RR-MS" = "#e67e22", "P-MS" = "#1f77b4")

age_plots <- map2(bio_vars, bio_labels, function(v, l) {
  d <- ms_first %>%
    filter(!is.na(age_at_test), !is.na(.data[[v]]), !is.infinite(.data[[v]]))
  if (v %in% c("MSI", "SDI")) d <- d %>% filter(.data[[v]] > -3)
  d <- d %>%
    mutate(reg_group = ifelse(analysis_group %in% c("SP-MS", "PP-MS"), "P-MS",
                              as.character(analysis_group)),
           reg_group = factor(reg_group, levels = c("HD", "RR-MS", "P-MS")))

  stats_df <- d %>%
    group_by(reg_group) %>%
    summarise(
      rho = cor(.data[[v]], age_at_test, method = "spearman"),
      r2 = summary(lm(as.formula(paste0("`", v, "` ~ age_at_test")), data = pick(everything())))$r.squared,
      p = cor.test(.data[[v]], age_at_test, method = "spearman")$p.value,
      y_pos = max(.data[[v]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      p_fmt = ifelse(p < 0.001, sprintf("p=%.1e", p), sprintf("p=%.3f", p)),
      label = sprintf("rho=%.2f  R2=%.2f  %s", rho, r2, p_fmt),
      x_pos = Inf
    )

  y_range <- diff(range(d[[v]], na.rm = TRUE))
  stats_df$y_pos <- max(d[[v]], na.rm = TRUE) + y_range * c(0.02, 0.09, 0.16)

  ggplot(d, aes(x = age_at_test, y = .data[[v]])) +
    geom_point(aes(color = analysis_group), alpha = 0.5, size = 1.5) +
    geom_smooth(aes(color = reg_group, group = reg_group),
                method = "lm", se = FALSE, linewidth = 0.8) +
    geom_text(data = stats_df, aes(x = x_pos, y = y_pos, label = label, color = reg_group),
              hjust = 1.05, size = 2.5, show.legend = FALSE) +
    scale_color_manual(values = c(group_colors, "P-MS" = "#1f77b4"),
                       breaks = c("HD", "RR-MS", "SP-MS", "PP-MS", "P-MS")) +
    labs(title = l, x = "Age", y = l) +
    theme_minimal() + theme(legend.position = "none") +
    coord_cartesian(clip = "off")
})

ggsave(file.path(figdir, "08_age.pdf"),
       arrangeGrob(grobs = age_plots, ncol = 3,
                   nrow = ceiling(length(age_plots) / 3)),
       width = 16, height = ceiling(length(age_plots) / 3) * 4.5)
cat("    08_age.pdf\n")

# =============================================================================
# 9. SAVE ALL RDS FILES
# =============================================================================
cat("\n  Saving RDS outputs...\n")

saveRDS(ms_trials, file.path(rdsdir, "ms_trials.rds"))
saveRDS(ms_first, file.path(rdsdir, "ms_first.rds"))
saveRDS(ms_10, file.path(rdsdir, "ms_10.rds"))
saveRDS(ms_3_90d, file.path(rdsdir, "ms_3_90d.rds"))
saveRDS(ms_10_90d, file.path(rdsdir, "ms_10_90d.rds"))
saveRDS(icc_results, file.path(rdsdir, "icc_results.rds"))
saveRDS(icc_results_secondary, file.path(rdsdir, "icc_results_secondary.rds"))
saveRDS(group_stats, file.path(rdsdir, "group_stats.rds"))

cat("  Saved: ms_trials, ms_first, ms_10, ms_3_90d, ms_10_90d, icc_results, group_stats\n")
cat("\n  Step 05 complete.\n")
