# =============================================================================
# Step 09b: Methodological Sensitivity Analyses
#
# Three analyses validating that key analytical decisions do not bias results:
#   A. DLC-only: restrict to Dot+Line+Circle trials — no slope adjustment,
#      no difficulty normalization needed (balanced composition)
#   B. Averaged first-3 trials: group separation using mean of first 3 trials
#      (≤90d) instead of single first trial
#   C. Raw vs adjusted: compare group discrimination with raw drawing duration
#      and raw sequence counts vs slope-adjusted/normalized versions
#
# Input:  rds/ms_timing.rds, rds/ms_trials.rds, rds/ms_first.rds, rds/ms_10.rds
#         rds/corrected_events.rds, rds/icc_results.rds, rds/group_stats.rds
#         rds/ms_3_90d.rds, rds/ordinal_model_results.rds
# Output: csv/sensitivity_dlc.csv, csv/sensitivity_averaged.csv
#         csv/sensitivity_comparison.csv
#         figures/sensitivity_methods_*.pdf
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")
library(MASS)
select <- dplyr::select

cat(strrep("=", 70), "\n")
cat("STEP 09b: METHODOLOGICAL SENSITIVITY ANALYSES\n")
cat(strrep("=", 70), "\n\n")

# --- Load pipeline data ---
ms_timing <- readRDS(file.path(rdsdir, "ms_timing.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))
ms_10 <- readRDS(file.path(rdsdir, "ms_10.rds"))
ms_3_90d <- readRDS(file.path(rdsdir, "ms_3_90d.rds"))
corrected_events <- readRDS(file.path(rdsdir, "corrected_events.rds"))
icc_results <- readRDS(file.path(rdsdir, "icc_results.rds"))
group_stats <- readRDS(file.path(rdsdir, "group_stats.rds"))
olr_results <- readRDS(file.path(rdsdir, "ordinal_model_results.rds"))

# Sensitivity output subdirectory
sens_figdir <- file.path(figdir, "sensitivity_methods")
if (!dir.exists(sens_figdir)) dir.create(sens_figdir, recursive = TRUE)

# =============================================================================
# HELPER: concordance index
# =============================================================================
calc_cindex <- function(score, actual) {
  n_pairs <- 0; n_conc <- 0
  for (i in 1:(length(actual) - 1)) {
    for (j in (i + 1):length(actual)) {
      if (actual[i] != actual[j]) {
        n_pairs <- n_pairs + 1
        if ((actual[i] < actual[j] && score[i] <= score[j]) ||
            (actual[i] > actual[j] && score[i] >= score[j])) n_conc <- n_conc + 1
      }
    }
  }
  if (n_pairs > 0) n_conc / n_pairs else NA_real_
}

# HELPER: compute group separation stats for a dataset
compute_group_sep <- function(df, vars = bio_vars) {
  map_dfr(vars, function(v) {
    d <- df %>% filter(!is.na(.data[[v]]), !is.infinite(.data[[v]]))
    if (v %in% c("MSI", "SDI")) d <- d %>% filter(.data[[v]] > -3)
    kw <- tryCatch(kruskal.test(as.formula(paste(v, "~ analysis_group")), data = d),
                   error = function(e) NULL)
    hd <- d %>% filter(analysis_group == "HD") %>% pull(!!sym(v))
    spms <- d %>% filter(analysis_group == "SP-MS") %>% pull(!!sym(v))
    if (length(hd) < 5 || length(spms) < 5 || is.null(kw)) return(NULL)
    wt <- wilcox.test(hd, spms)
    r_effect <- 1 - 2 * as.numeric(wt$statistic) / (length(hd) * length(spms))
    tibble(biomarker = v, kw_p = kw$p.value, r_HD_vs_SPMS = r_effect,
           median_HD = median(hd), median_SPMS = median(spms),
           n_HD = length(hd), n_SPMS = length(spms))
  })
}

# HELPER: ICC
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
         icc_upper = result$ubound, n_subjects = nrow(wide))
}


# #############################################################################
# A. DLC-ONLY vs FULL PIPELINE: All 7 Biomarkers
#
# Question: "Could we just use DLC trials with no adjustment and get the
# same results?"
#
# Two strategies compared on all 7 biomarkers:
#   Strategy 1 (DLC raw): DLC-only first trials, no slope adjustment, no
#     difficulty normalization (balanced composition makes it unnecessary).
#   Strategy 2 (Full pipeline): All compositions, slope-adjusted drawing
#     duration, difficulty-normalized sequence count.
#
# Key logic: biomarkers that do NOT use any adjustment (RT, RTLa,
# MSI, SDI) serve as INTERNAL CONTROLS. If those perform similarly in both
# datasets, the patient composition between datasets is comparable. Then any
# difference in adjusted biomarkers (drawing duration, sequence throughput)
# is attributable to the analytical method, not sample differences.
# #############################################################################
cat("\n", strrep("─", 70), "\n")
cat("A. DLC-ONLY (raw) vs FULL PIPELINE (adjusted) — all 7 biomarkers\n")
cat(strrep("─", 70), "\n\n")

# --- STRATEGY 1: DLC-only, raw biomarkers ---
dlc_trial_ids <- ms_trials %>%
  filter(sequence_category == "Circle+Dot+Line") %>%
  pull(trial_id)

# First trial per patient-hand from DLC trials only
dlc_first <- ms_first %>%
  filter(trial_id %in% dlc_trial_ids)

# Compute raw (unadjusted) drawing duration from complete sequence events
ms_timing_dlc <- ms_timing %>% filter(trial_id %in% dlc_first$trial_id)

dlc_raw_timing <- ms_timing_dlc %>%
  filter(in_complete_seq,
         !is.na(drawing_duration_ms),
         drawing_duration_ms >= 0, drawing_duration_ms <= 3000) %>%
  group_by(trial_id) %>%
  summarise(
    median_drawing_duration_raw = median(drawing_duration_ms),
    .groups = "drop"
  ) %>%
  select(trial_id, median_drawing_duration_raw)

# Raw sequence count (no difficulty normalization — DLC balanced so factor ~= 1)
dlc_raw_seq <- ms_timing_dlc %>%
  filter(in_complete_seq) %>%
  group_by(trial_id) %>%
  summarise(n_in_seq = n(), .groups = "drop") %>%
  mutate(norm_seq_impairment_raw = -abs(n_in_seq / 3))

# Build DLC strategy dataset with raw adjusted biomarkers + unchanged biomarkers
dlc_simple <- dlc_first %>%
  left_join(dlc_raw_timing, by = "trial_id") %>%
  left_join(dlc_raw_seq %>% select(trial_id, norm_seq_impairment_raw), by = "trial_id")

cat(sprintf("  Strategy 1 (DLC raw):       N = %d first trials (%d patients)\n",
            nrow(dlc_simple), n_distinct(dlc_simple$patientcode)))
cat(sprintf("  Strategy 2 (Full adjusted): N = %d first trials (%d patients)\n",
            nrow(ms_first), n_distinct(ms_first$patientcode)))
cat(sprintf("  DLC proportion: %.1f%% of all trials\n\n",
            100 * length(dlc_trial_ids) / nrow(ms_trials)))

# Group composition check
cat("  Group composition:\n")
dlc_comp <- dlc_simple %>% count(analysis_group) %>% mutate(pct = n / sum(n))
full_comp <- ms_first %>% count(analysis_group) %>% mutate(pct = n / sum(n))
for (g in group_levels) {
  d_n <- dlc_comp$n[dlc_comp$analysis_group == g]
  d_p <- dlc_comp$pct[dlc_comp$analysis_group == g] * 100
  f_n <- full_comp$n[full_comp$analysis_group == g]
  f_p <- full_comp$pct[full_comp$analysis_group == g] * 100
  if (length(d_n) == 0) { d_n <- 0; d_p <- 0 }
  cat(sprintf("    %-6s  DLC: %3d (%.0f%%)  Full: %3d (%.0f%%)\n", g, d_n, d_p, f_n, f_p))
}

# --- Compare all 7 biomarkers ---
# For DLC: use raw versions of the 3 adjusted biomarkers, pipeline values for the rest
# For Full: use pipeline values (adjusted) for everything

# DLC biomarker names (raw for adjusted ones, same for non-adjusted ones)
dlc_bio_vars <- c("norm_seq_impairment_raw",
                  "median_reaction_time_ms", "min_reaction_time_ms", "RTLa",
                  "median_drawing_duration_raw",
                  "MSI", "SDI")
# Full pipeline biomarker names
full_bio_vars <- bio_vars  # standard 7

# Labels and which ones are adjusted (TRUE) vs internal controls (FALSE)
bio_labels_short <- c("MSD", "Median RT", "iSMPT", "RTLa",
                      "MET", "MSI", "SDI")
is_adjusted <- c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE)

dlc_stats <- compute_group_sep(dlc_simple, vars = dlc_bio_vars)
full_stats <- compute_group_sep(ms_first, vars = full_bio_vars)

comparison_strategy <- tibble(
  biomarker = bio_labels_short,
  requires_adjustment = is_adjusted,
  type = ifelse(is_adjusted, "ADJUSTED", "CONTROL"),
  r_dlc = dlc_stats$r_HD_vs_SPMS,
  r_full = full_stats$r_HD_vs_SPMS,
  abs_r_dlc = abs(dlc_stats$r_HD_vs_SPMS),
  abs_r_full = abs(full_stats$r_HD_vs_SPMS),
  n_dlc = dlc_stats$n_HD + dlc_stats$n_SPMS,
  n_full = full_stats$n_HD + full_stats$n_SPMS,
  dlc_better = abs(dlc_stats$r_HD_vs_SPMS) > abs(full_stats$r_HD_vs_SPMS)
)

cat("\n  Group separation (|r| HD vs SP-MS):\n")
cat(sprintf("  %-22s %-9s  %-16s  %-16s\n", "Biomarker", "Type", "DLC raw", "Full adjusted"))
cat(sprintf("  %s\n", strrep("-", 70)))
for (i in 1:nrow(comparison_strategy)) {
  cat(sprintf("  %-22s %-9s  |r|=%.3f (N=%d)  |r|=%.3f (N=%d)  %s\n",
              comparison_strategy$biomarker[i],
              comparison_strategy$type[i],
              comparison_strategy$abs_r_dlc[i], comparison_strategy$n_dlc[i],
              comparison_strategy$abs_r_full[i], comparison_strategy$n_full[i],
              ifelse(comparison_strategy$dlc_better[i], "<-DLC", "")))
}

# Summary by type
control_dlc <- mean(comparison_strategy$abs_r_dlc[!is_adjusted], na.rm = TRUE)
control_full <- mean(comparison_strategy$abs_r_full[!is_adjusted], na.rm = TRUE)
adj_dlc <- mean(comparison_strategy$abs_r_dlc[is_adjusted], na.rm = TRUE)
adj_full <- mean(comparison_strategy$abs_r_full[is_adjusted], na.rm = TRUE)

cat(sprintf("\n  Mean |r| — CONTROL biomarkers (no adjustment):  DLC=%.3f  Full=%.3f  (delta=%.3f)\n",
            control_dlc, control_full, control_dlc - control_full))
cat(sprintf("  Mean |r| — ADJUSTED biomarkers:                 DLC=%.3f  Full=%.3f  (delta=%.3f)\n",
            adj_dlc, adj_full, adj_dlc - adj_full))
cat("\n  If CONTROL delta ~ 0: samples are comparable, adjustment differences are real.\n")
cat("  If CONTROL delta != 0: sample composition differs, interpret with caution.\n")


# #############################################################################
# B. AVERAGED FIRST-3 TRIALS (≤90d) — GROUP SEPARATION
# #############################################################################
cat("\n", strrep("─", 70), "\n")
cat("B. AVERAGED FIRST-3 TRIALS (≤90d) GROUP SEPARATION\n")
cat(strrep("─", 70), "\n\n")

# Average biomarkers across first 3 trials per patient-hand (within 90d)
ms_avg_3 <- ms_3_90d %>%
  group_by(patientcode, hand, analysis_group) %>%
  summarise(across(all_of(bio_vars), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(analysis_group = factor(analysis_group, levels = group_levels))

cat(sprintf("  Averaged dataset: %d patient-hands (from %d trials in ms_3_90d)\n",
            nrow(ms_avg_3), nrow(ms_3_90d)))

avg3_group_stats <- compute_group_sep(ms_avg_3)

# Compare with single first trial
comparison_avg <- avg3_group_stats %>%
  select(biomarker, r_Avg3 = r_HD_vs_SPMS) %>%
  left_join(group_stats %>% select(biomarker, r_First1 = r_HD_vs_SPMS), by = "biomarker") %>%
  mutate(abs_r_Avg3 = abs(r_Avg3), abs_r_First1 = abs(r_First1),
         delta = abs_r_Avg3 - abs_r_First1, Avg_better = abs_r_Avg3 > abs_r_First1)

cat(sprintf("  Average-3 better in %d/%d biomarkers (mean |r|: Avg3=%.3f, First1=%.3f)\n",
            sum(comparison_avg$Avg_better, na.rm = TRUE), nrow(comparison_avg),
            mean(comparison_avg$abs_r_Avg3, na.rm = TRUE),
            mean(comparison_avg$abs_r_First1, na.rm = TRUE)))




# #############################################################################
# FIGURES
# #############################################################################
cat("\n", strrep("─", 70), "\n")
cat("GENERATING FIGURES\n")
cat(strrep("─", 70), "\n\n")

# --- Figure 1: DLC raw vs Full pipeline — all 7 biomarkers ---
strategy_long <- comparison_strategy %>%
  select(biomarker, type, abs_r_dlc, abs_r_full) %>%
  rename(`DLC raw` = abs_r_dlc, `Full adjusted` = abs_r_full) %>%
  pivot_longer(cols = c(`DLC raw`, `Full adjusted`),
               names_to = "strategy", values_to = "effect_size") %>%
  mutate(biomarker = factor(biomarker, levels = rev(bio_labels_short)))

p1 <- ggplot(strategy_long, aes(x = biomarker, y = effect_size, fill = strategy)) +
  geom_col(position = "dodge", alpha = 0.8) +
  geom_hline(yintercept = 0, color = "grey50") +
  coord_flip() +
  facet_grid(rows = vars(type), scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c("DLC raw" = "#e74c3c", "Full adjusted" = "#3498db")) +
  labs(title = "A. DLC-Only (raw) vs Full Pipeline (adjusted): All 7 Biomarkers",
       subtitle = paste0("CONTROL biomarkers (no adjustment) validate sample comparability;\n",
                         "ADJUSTED biomarkers test whether normalization preserves discrimination"),
       x = "", y = "|r| HD vs SP-MS", fill = "") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        strip.text = element_text(face = "bold", size = 10))

ggsave(file.path(sens_figdir, "01_strategy_comparison.pdf"), p1, width = 11, height = 9)
cat("  01_strategy_comparison.pdf\n")

# --- Figure 3: Averaged first-3 vs single first trial ---
avg_long <- comparison_avg %>%
  select(biomarker, `First trial` = abs_r_First1, `Mean of 3 (≤90d)` = abs_r_Avg3) %>%
  pivot_longer(-biomarker, names_to = "method", values_to = "effect_size") %>%
  mutate(biomarker = factor(biomarker, levels = comparison_avg$biomarker[order(comparison_avg$abs_r_Avg3)]))

p3 <- ggplot(avg_long, aes(x = biomarker, y = effect_size, fill = method)) +
  geom_col(position = "dodge", alpha = 0.8) +
  coord_flip() +
  scale_fill_manual(values = c("First trial" = "#2ecc71", "Mean of 3 (≤90d)" = "#9b59b6")) +
  labs(title = "B. Group Separation: Single First Trial vs Averaged First 3 (≤90d)",
       subtitle = sprintf("Averaging better in %d/%d biomarkers",
                          sum(comparison_avg$Avg_better, na.rm = TRUE), nrow(comparison_avg)),
       x = "", y = "|r| HD vs SP-MS", fill = "") +
  theme_minimal() + theme(legend.position = "bottom")

ggsave(file.path(sens_figdir, "02_averaged_comparison.pdf"), p3, width = 11, height = 8)
cat("  02_averaged_comparison.pdf\n")


# --- Combined sensitivity figure ---
all_sens_figs <- sort(list.files(sens_figdir, pattern = "\\.pdf$", full.names = TRUE))
if (length(all_sens_figs) > 1) {
  pdf_combine(all_sens_figs, output = file.path(figdir, "sensitivity_methods.pdf"))
  cat(sprintf("  Combined -> sensitivity_methods.pdf (%d pages)\n", length(all_sens_figs)))
}


# #############################################################################
# EXPORT
# #############################################################################
cat("\n", strrep("─", 70), "\n")
cat("EXPORTING\n")
cat(strrep("─", 70), "\n\n")

write_csv(comparison_strategy, file.path(csvdir, "sensitivity_dlc_vs_full_all_biomarkers.csv"))
write_csv(avg3_group_stats, file.path(csvdir, "sensitivity_averaged3_group_separation.csv"))
write_csv(comparison_avg, file.path(csvdir, "sensitivity_avg3_vs_first1.csv"))

cat("  CSVs saved to:", csvdir, "\n")

# =============================================================================
# D. QC SENSITIVITY: Primary vs Targeted Filter
#
# Rationale: Single-criterion suspect flags (MAD outlier, extreme RT) primarily
# capture real disease biology in progressive MS — genuinely slow or impaired
# patients. We compare the primary analysis (retaining all suspect trials) against
# a targeted filter that excludes only trials with clear measurement problems:
#   - Within-subject outlier (patient's own history says atypical)
#   - High CV (erratic within-trial timing: disengagement or technical issue)
#   - Convergent evidence (>=3 other flags simultaneously)
# =============================================================================
cat("\n", strrep("-", 70), "\n")
cat("D. QC SENSITIVITY: PRIMARY vs TARGETED FILTER\n")
cat(strrep("-", 70), "\n\n")

# Parse individual QC flags from qc_reasons string
flag_names <- c("floor_performance", "insufficient_data", "extreme_rt", "high_cv",
                "mad_outlier", "within_subj_outlier", "learning_violation", "subject_excluded")
for (flag in flag_names) {
  ms_trials[[paste0("has_", flag)]] <- grepl(flag, ms_trials$qc_reasons)
}

# Start from non-fail pool
pool <- ms_trials %>% filter(qc_status != "fail")

# --- Flag breakdown ---
cat("  QC flag breakdown (suspect trials only):\n")
suspects_only <- pool %>% filter(qc_status == "suspect")
cat(sprintf("  %-25s %6s %6s %6s %6s %6s\n", "Flag", "Total", "HD", "RR-MS", "SP-MS", "PP-MS"))
cat("  ", strrep("-", 70), "\n")
for (flag in flag_names[!flag_names %in% "subject_excluded"]) {
  col <- paste0("has_", flag)
  total <- sum(suspects_only[[col]])
  if (total == 0) next
  hd <- sum(suspects_only[[col]] & suspects_only$analysis_group == "HD")
  rrms <- sum(suspects_only[[col]] & suspects_only$analysis_group == "RR-MS")
  spms <- sum(suspects_only[[col]] & suspects_only$analysis_group == "SP-MS")
  ppms <- sum(suspects_only[[col]] & suspects_only$analysis_group == "PP-MS")
  cat(sprintf("  %-25s %6d %6d %6d %6d %6d\n", flag, total, hd, rrms, spms, ppms))
}

# --- Define targeted filter ---
other_flags <- c("has_extreme_rt", "has_mad_outlier", "has_floor_performance",
                 "has_insufficient_data", "has_learning_violation")

pool <- pool %>%
  mutate(
    n_other_flags = rowSums(across(all_of(other_flags))),
    exclude_targeted = has_within_subj_outlier | has_high_cv | (n_other_flags >= 3)
  )

cat(sprintf("\n  Targeted filter excludes: %d / %d trials (%.1f%%)\n",
            sum(pool$exclude_targeted), nrow(pool),
            100 * mean(pool$exclude_targeted)))
cat(sprintf("    Within-subj outlier OR high CV: %d\n",
            sum(pool$has_within_subj_outlier | pool$has_high_cv)))
cat(sprintf("    >=3 other flags (convergent):   %d (unique additional: %d)\n",
            sum(pool$n_other_flags >= 3),
            sum(pool$n_other_flags >= 3 & !pool$has_within_subj_outlier & !pool$has_high_cv)))

# --- Build two first-trial datasets ---
# 1. Primary (pass + suspect)
primary_first <- pool %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  slice(1) %>%
  ungroup()

# 2. Targeted filter
targeted_first <- pool %>%
  filter(!exclude_targeted) %>%
  group_by(patientcode, hand) %>%
  arrange(test_date) %>%
  slice(1) %>%
  ungroup()

cat(sprintf("\n  First-trial datasets:\n"))
cat(sprintf("    Primary (pass+suspect): N=%d obs, %d patients\n",
            nrow(primary_first), n_distinct(primary_first$patientcode)))
cat(sprintf("    Targeted filter:        N=%d obs, %d patients\n",
            nrow(targeted_first), n_distinct(targeted_first$patientcode)))

cat("\n  Group counts:\n")
cat(sprintf("    Primary:  %s\n", paste(sprintf("%s=%d", levels(primary_first$analysis_group),
    table(primary_first$analysis_group)), collapse=", ")))
cat(sprintf("    Targeted: %s\n", paste(sprintf("%s=%d", levels(targeted_first$analysis_group),
    table(targeted_first$analysis_group)), collapse=", ")))

# --- Compute effect sizes ---
qc_comparison <- map_dfr(seq_along(bio_vars), function(i) {
  v <- bio_vars[i]
  label <- bio_labels[i]

  compute_r <- function(dat) {
    d <- dat %>% filter(!is.na(.data[[v]]), analysis_group %in% c("HD", "SP-MS"))
    if (nrow(d) < 10) return(list(r = NA_real_, kw_p = NA_real_, n = nrow(d)))
    wt <- wilcox.test(reformulate("analysis_group", v), data = d)
    r <- abs(qnorm(wt$p.value / 2)) / sqrt(nrow(d))
    kw <- kruskal.test(reformulate("analysis_group", v),
                       data = dat %>% filter(!is.na(.data[[v]])))
    list(r = r, kw_p = kw$p.value, n = nrow(d))
  }

  res_p <- compute_r(primary_first)
  res_t <- compute_r(targeted_first)

  tibble(biomarker = label, variable = v,
         r_Primary = res_p$r, kw_p_Primary = res_p$kw_p,
         r_Targeted = res_t$r, kw_p_Targeted = res_t$kw_p,
         delta = res_t$r - res_p$r)
})

cat("\n  Effect size comparison (Wilcoxon r, HD vs SP-MS):\n")
cat(sprintf("  %-30s %9s %9s %9s\n", "Biomarker", "Primary", "Targeted", "Delta"))
cat("  ", strrep("-", 60), "\n")
for (i in 1:nrow(qc_comparison)) {
  cat(sprintf("  %-30s %9.3f %9.3f %+9.3f\n",
              qc_comparison$biomarker[i],
              qc_comparison$r_Primary[i],
              qc_comparison$r_Targeted[i],
              qc_comparison$delta[i]))
}
cat(sprintf("  %-30s %9.3f %9.3f %+9.3f\n", "Mean |r|",
            mean(abs(qc_comparison$r_Primary)),
            mean(abs(qc_comparison$r_Targeted)),
            mean(abs(qc_comparison$r_Targeted)) - mean(abs(qc_comparison$r_Primary))))

# Save CSV
write_csv(qc_comparison, file.path(csvdir, "sensitivity_qc_targeted_filter.csv"))

# --- Figure: two-way comparison barplot ---
fig_qc <- file.path(figdir, "sensitivity_qc_targeted_filter.pdf")
pdf(fig_qc, width = 10, height = 6)

plot_data <- qc_comparison %>%
  select(biomarker, r_Primary, r_Targeted) %>%
  tidyr::pivot_longer(cols = c(r_Primary, r_Targeted),
                      names_to = "approach", values_to = "r") %>%
  mutate(approach = factor(approach,
           levels = c("r_Primary", "r_Targeted"),
           labels = c(sprintf("Primary analysis (N=%d)", nrow(primary_first)),
                      sprintf("Targeted filter (N=%d)", nrow(targeted_first)))),
         biomarker = factor(biomarker, levels = rev(qc_comparison$biomarker)))

p <- ggplot(plot_data, aes(x = biomarker, y = r, fill = approach)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
  coord_flip() +
  scale_fill_manual(values = c("#1f77b4", "#2ca02c")) +
  labs(title = "Sensitivity: Targeted QC Filter vs Primary Analysis",
       subtitle = "Effect size (Wilcoxon r, HD vs SP-MS) — targeted filter excludes within-subject outliers, high CV, and convergent flags",
       x = "", y = "Wilcoxon r (HD vs SP-MS)", fill = "") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top",
        panel.grid.major.y = element_blank())

print(p)
dev.off()
cat(sprintf("\n  Figure saved: %s\n", fig_qc))

cat("\n", strrep("=", 70), "\n")
cat("STEP 09b COMPLETE: Methodological Sensitivity Analyses\n")
cat(strrep("=", 70), "\n")
