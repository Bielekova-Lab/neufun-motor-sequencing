# =============================================================================
# Revision 1 — rev07: supplementary tables for the resubmission
#
# Builds every supplementary table from the pipeline and revision outputs.
# Writes one CSV per table plus a single formatted Markdown file to paste into
# the supplement:
#   manuscript_clean/Plos Digital Health revision 1/tables/
#     S01_...csv ... S16_...csv
#     supplementary_tables_revision1.md
#
# Tables are built in working order (S1-S6 as submitted, S7-S16 added in
# revision) and renumbered by first citation at the end. Built originally for
# the analyses added in revision. Run after the pipeline and rev01-rev10.
# =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(readr); library(purrr); library(knitr)})
set.seed(20261119)
rdsdir <- "output_clean/rds"; csvdir <- "output_clean/csv"; revdir <- "output_clean/revision"
outdir <- "manuscript_clean/Plos Digital Health revision 1/tables"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(outdir, pattern = "^(S\\d{2}[A-Z]?|TMP\\d{2}[A-Z]?)_.*\\.csv$", full.names = TRUE))   # rebuilt below

groups <- c("HD", "RR-MS", "SP-MS", "PP-MS")
bio_vars <- c(MSD = "norm_seq_impairment", `Median RT` = "median_reaction_time_ms", iSMPT = "min_reaction_time_ms",
              RTLa = "RTLa", MET = "median_drawing_duration_adj", MSI = "MSI", SDI = "SDI")
fp <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p)))
f2 <- function(x) sprintf("%.2f", x)
miqr <- function(x) sprintf("%.1f [%.1f, %.1f]", median(x, na.rm = TRUE), quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
rank_biserial <- function(a, b) { a <- a[is.finite(a)]; b <- b[is.finite(b)]
  u <- suppressWarnings(wilcox.test(b, a, exact = FALSE))$statistic; unname(2 * u / (length(a) * length(b)) - 1) }

md <- character(0)
add <- function(title, tab, note = NULL, file) {
  write_csv(tab, file.path(outdir, file))
  md <<- c(md, paste0("### ", title), "", kable(tab, format = "pipe"), "", if (!is.null(note)) c(note, ""), "")
}

ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))
pt <- ms_first %>% group_by(patientcode, analysis_group) %>%
  summarise(across(all_of(unname(bio_vars)), ~ mean(.x[is.finite(.x)], na.rm = TRUE)), .groups = "drop") %>%
  mutate(analysis_group = factor(analysis_group, levels = groups))

# ---------------------------------------------------------------- S1 --------
s1a <- read_csv(file.path(revdir, "rev01_A_participant_level.csv"), show_col_types = FALSE)
s1b <- read_csv(file.path(revdir, "rev01_B_age_adjusted.csv"), show_col_types = FALSE)
dist <- map_dfr(names(bio_vars), function(b) {
  v <- bio_vars[[b]]
  as_tibble(c(list(Biomarker = b), setNames(lapply(groups, function(g) miqr(pt[[v]][pt$analysis_group == g])), groups)))
})
S1A <- dist %>% left_join(s1a %>% transmute(Biomarker = biomarker, `KW p` = fp(kw_p), `q (BH)` = fp(kw_q_BH),
                                            `r HD vs SP-MS (95% CI)` = sprintf("%.2f (%.2f, %.2f)", r_HD_SPMS, r_lo, r_hi),
                                            `r, hand level` = f2(r_hands)), by = "Biomarker") %>%
  left_join(s1b %>% transmute(Biomarker = biomarker, `Age + sex adjusted p` = fp(group_p_age_sex_adj)), by = "Biomarker")
pw <- read_csv(file.path(revdir, "rev01_A_pairwise_BH.csv"), show_col_types = FALSE)
pairs <- combn(groups, 2, simplify = FALSE)
S1B <- map_dfr(names(bio_vars), function(b) {
  v <- bio_vars[[b]]
  vals <- map_chr(pairs, function(pr) {
    p <- pw %>% filter(biomarker == b, (group_1 == pr[1] & group_2 == pr[2]) | (group_1 == pr[2] & group_2 == pr[1])) %>% pull(p_BH)
    r <- rank_biserial(pt[[v]][pt$analysis_group == pr[1]], pt[[v]][pt$analysis_group == pr[2]])
    if (length(p) && p < 0.05) sprintf("r = %.2f (q = %s)", r, fp(p)) else "NS"
  })
  as_tibble(c(list(Biomarker = b), setNames(as.list(vals), map_chr(pairs, ~ paste(.x, collapse = " vs ")))))
})
n_s1 <- table(pt$analysis_group)
add(sprintf("Supplementary Table S1. Group separation of seven digital biomarkers, participant level (N = %d participants: HD %d, RR-MS %d, SP-MS %d, PP-MS %d).",
            nrow(pt), n_s1["HD"], n_s1["RR-MS"], n_s1["SP-MS"], n_s1["PP-MS"]),
    S1A, paste("Panel A. Values are median [IQR] of participant means (first run per hand, both hands averaged).",
               "KW p = Kruskal-Wallis omnibus; q = Benjamini-Hochberg across the seven biomarkers.",
               "r = rank-biserial effect size, HD vs SP-MS, with participant bootstrap 95% CI (2,000 resamples).",
               "Hand-level r (one observation per hand) is shown for comparison.",
               "Age + sex adjusted p: rank ANCOVA, rank(biomarker) ~ age + sex + group, F test for group."),
    "S01A_group_separation.csv")
md <- c(md, "**Panel B: Pairwise comparisons (participant level, Wilcoxon rank-sum, BH-corrected within biomarker)**", "",
        kable(S1B, format = "pipe"), "", "NS = q >= 0.05.", "")
write_csv(S1B, file.path(outdir, "S01B_group_separation_pairwise.csv"))

# ---------------------------------------------------------------- S2 --------
icc <- read_csv(file.path(revdir, "rev03_icc_lmm.csv"), show_col_types = FALSE)
comp <- read_csv(file.path(revdir, "rev03_icc_composition.csv"), show_col_types = FALSE)
band <- function(x) cut(x, c(-Inf, .4, .6, .75, Inf), right = FALSE, labels = c("Poor", "Fair", "Good", "Excellent"))
S2A <- icc %>% filter(window_days == 90, rule == "primary") %>%
  transmute(Biomarker = biomarker, `ICC, single run (95% CI)` = sprintf("%.2f (%.2f, %.2f)", icc, icc_lo, icc_hi),
            Rating = as.character(band(icc)), `ICC, mean of 3 runs` = f2(icc_mean3), SEM = signif(sem, 3), MDC95 = signif(mdc95, 3),
            `N participants (hands)` = sprintf("%d (%d)", n_participants, n_hands))
rule_lab <- c(primary = "Primary", strict = "Strict", sufficiency = "Sufficiency-only", submitted = "HD-only")
S2B <- icc %>% mutate(cond = ifelse(window_days == 30, "Primary QC, 30 days", paste0(rule_lab[rule], " QC, 90 days"))) %>%
  transmute(Biomarker = biomarker, cond, val = f2(icc)) %>%
  pivot_wider(names_from = cond, values_from = val)
S2C <- comp %>% filter(window_days == 90, rule == "primary") %>%
  transmute(Group = analysis_group, Participants = participants, Hands = hands, `Hands with 3 runs` = hands_3runs,
            `Median interval between runs (days)` = sprintf("%.1f", median_interval_days))
add("Supplementary Table S2. Test-retest reliability of the seven digital biomarkers and MSC-2.",
    S2A, paste("Panel A. Linear mixed model, value ~ run + (1 | participant) + (1 | participant:hand), on the first three runs within 90 days of each hand's first run (primary QC rule).",
               "Single-run ICC = (participant + hand variance) / total variance; 95% CI by participant bootstrap (500 resamples).",
               "Mean of 3 runs: Spearman-Brown. SEM = sqrt(residual variance); MDC95 = 1.96 x sqrt(2) x SEM, in biomarker units.",
               "Rating bands (Cicchetti 1994): poor < 0.40, fair 0.40-0.59, good 0.60-0.74, excellent >= 0.75."),
    "S02A_reliability.csv")
md <- c(md, "**Panel B: Single-run ICC under each QC rule and with a 30-day window**", "", kable(S2B, format = "pipe"), "",
        "**Panel C: Composition of the reliability sample (90 days, primary QC rule)**", "", kable(S2C, format = "pipe"), "",
        "The reliability sample is predominantly healthy donors; few RR-MS participants had repeat runs within 90 days.", "")
write_csv(S2B, file.path(outdir, "S02B_reliability_qc_rules.csv")); write_csv(S2C, file.path(outdir, "S02C_reliability_composition.csv"))

# ---------------------------------------------------------------- S3 --------
s3 <- read_csv(file.path(csvdir, "sensitivity_avg3_vs_first1.csv"), show_col_types = FALSE)
lab <- setNames(names(bio_vars), bio_vars)
S3 <- s3 %>% transmute(Biomarker = lab[biomarker], `r, first run` = f2(abs_r_First1), `r, mean of first 3 runs (90 days)` = f2(abs_r_Avg3),
                       Difference = sprintf("%+.2f", delta), `Averaging better` = ifelse(Avg_better, "yes", "no"))
add("Supplementary Table S3. Sensitivity analysis: mean of the first three runs versus the single first run.",
    S3, paste("r = rank-biserial effect size, HD vs SP-MS, computed on hands (one value per hand).",
              sprintf("Averaging improved separation for %d of 7 biomarkers.", sum(s3$Avg_better))),
    "S03_averaged_vs_single.csv")

# ---------------------------------------------------------------- S4 --------
ors <- readRDS(file.path(rdsdir, "ordinal_repeated_splits.rds"))
mlab <- c(AgeSex_MSC2 = "Age + sex + MSC-2", AgeSex = "Age + sex", MSC2 = "MSC-2", MSC6 = "MSC-6", Stepwise = "Stepwise (re-selected per split)",
          `single:norm_seq_impairment` = "MSD", `single:median_reaction_time_ms` = "Median RT", `single:min_reaction_time_ms` = "iSMPT",
          `single:RTLa` = "RTLa", `single:median_drawing_duration_adj` = "MET", `single:MSI` = "MSI", `single:SDI` = "SDI")
S4A <- ors$summary %>% filter(model %in% names(mlab)) %>% arrange(desc(c_hand)) %>%
  transmute(Model = mlab[model], `C, held out (95% range)` = sprintf("%.3f (%.3f-%.3f)", c_hand, c_hand_lo, c_hand_hi),
            `C, participant level` = sprintf("%.3f", c_participant),
            `Exact accuracy` = ifelse(is.na(acc), "", sprintf("%.1f%%", 100 * acc)),
            `Adjacent accuracy` = ifelse(is.na(adj_acc), "", sprintf("%.1f%%", 100 * adj_acc)),
            `Sensitivity HD / RR / P-MS` = ifelse(is.na(sens_HD), "", sprintf("%.0f / %.0f / %.0f%%", 100 * sens_HD, 100 * sens_RR, 100 * sens_PMS)))
S4B <- ors$paired %>% transmute(Contrast = recode(contrast, d_MSC2_vs_MSD = "MSC-2 vs MSD alone", d_MSC6_vs_MSC2 = "MSC-6 vs MSC-2",
                                                  d_MSC2_vs_AgeSex = "MSC-2 vs age + sex", d_AgeSexMSC2_vs_AgeSex = "Age + sex + MSC-2 vs age + sex"),
                                `Median difference in C (95% range)` = sprintf("%+.3f (%+.3f, %+.3f)", median, lo, hi),
                                `Splits favoring first model` = sprintf("%.1f%%", pct_pos))
S4C <- ors$coefficients %>% filter(model %in% c("MSC2", "MSC6")) %>%
  left_join(ors$selection %>% select(term = predictor, pct_selected), by = "term") %>%
  transmute(Model = recode(model, MSC2 = "MSC-2", MSC6 = "MSC-6"), Predictor = lab[term],
            `OR per SD (95% CI)` = sprintf("%.2f (%.2f, %.2f)", or_per_sd, or_lo, or_hi), p = fp(p),
            `Raw weight (per unit)` = signif(beta_raw, 3), `Selected in splits` = sprintf("%.1f%%", coalesce(pct_selected, 0)))
S4D <- ors$po_test %>% transmute(Model = recode(model, MSC2 = "MSC-2", MSC6 = "MSC-6"), Predictor = lab[term],
                                  `LR χ²` = f2(LRT), df, p = fp(p))
S4E <- ors$calibration %>% filter(model == "MSC2") %>%
  transmute(Threshold = recode(cut, ge1 = "RR-MS or P-MS vs HD", ge2 = "P-MS vs HD or RR-MS"),
            `Calibration intercept` = f2(calib_intercept), `Calibration slope` = f2(calib_slope),
            `Mean predicted` = f2(mean_pred), `Observed` = f2(obs_rate))
S4F <- ors$confusion %>% filter(model == "MSC2") %>%
  mutate(actual = recode(as.character(actual), `0` = "HD", `1` = "RR-MS", `2` = "P-MS"),
         predicted = recode(as.character(predicted), `0` = "HD", `1` = "RR-MS", `2` = "P-MS")) %>%
  transmute(Actual = actual, predicted, v = sprintf("%.1f%%", row_pct)) %>% pivot_wider(names_from = predicted, values_from = v)
add(sprintf("Supplementary Table S4. Motor Sequencing Composite: held-out performance over %d repeated participant-level 70/30 splits.", ors$n_splits),
    S4A, paste("Panel A. Participants were split 70/30 (stratified by diagnosis, sex, age tertile and NeurEx median); no participant appears in both sets.",
               "Stepwise AIC selection was repeated inside every training set. C = Harrell's concordance of the linear predictor (ties 1/2) for the ordering HD < RR-MS < P-MS,",
               "computed over held-out hands; participant-level C uses each held-out participant's mean score. Single biomarkers need no fitting (direction fixed a priori)."),
    "S04A_composite_performance.csv")
md <- c(md, "**Panel B: Paired comparisons within the same split**", "", kable(S4B, format = "pipe"), "",
        "**Panel C: Deployable composites, fitted on all data**", "", kable(S4C, format = "pipe"), "",
        "OR per SD from proportional-odds models on standardized predictors. Raw weight: coefficient per unit of the biomarker, for scoring new data (MSC-2 = 0.132 x MSD + 0.00116 x Median RT, up to a constant).", "",
        "**Panel D: Proportional-odds assumption (likelihood-ratio test of a nominal effect)**", "", kable(S4D, format = "pipe"), "",
        "**Panel E: Calibration of held-out probabilities, MSC-2 (pooled over splits)**", "", kable(S4E, format = "pipe"), "",
        "**Panel F: Held-out confusion matrix, MSC-2 (row %, pooled over splits)**", "", kable(S4F, format = "pipe"), "")
for (x in list(list(S4B, "S04B"), list(S4C, "S04C"), list(S4D, "S04D"), list(S4E, "S04E"), list(S4F, "S04F")))
  write_csv(x[[1]], file.path(outdir, paste0(x[[2]], "_composite.csv")))

# ---------------------------------------------------------------- S5 --------
luria <- readRDS(file.path(rdsdir, "luria_analyses.rds"))
fid <- ms_first %>% select(trial_id, patientcode, analysis_group)
pt_kw <- function(d, v) {
  p <- d %>% inner_join(fid %>% select(trial_id, patientcode), by = "trial_id") %>%
    group_by(patientcode, analysis_group) %>% summarise(y = mean(.data[[v]], na.rm = TRUE), .groups = "drop") %>% filter(is.finite(y))
  list(p = kruskal.test(p$y ~ p$analysis_group)$p.value, n = nrow(p),
       med = p %>% group_by(analysis_group) %>% summarise(m = median(y), .groups = "drop"))
}
fmt_meds <- function(m) paste(sprintf("%s %.3g", m$analysis_group, m$m), collapse = "; ")
slope <- pt_kw(luria$complexity_slopes, "trial_slope")
pi_all <- pt_kw(ms_first %>% select(trial_id, analysis_group) %>% left_join(luria$error_taxonomy_trial %>% select(trial_id, perseveration_index), by = "trial_id") %>%
                  mutate(perseveration_index = coalesce(perseveration_index, 0)), "perseveration_index")
pi_err <- pt_kw(luria$error_taxonomy_trial %>% filter(n_errors > 0) %>% inner_join(fid %>% select(trial_id, analysis_group), by = "trial_id"), "perseveration_index")
sw <- pt_kw(luria$switch_cost_trial, "switch_cost")
dec <- pt_kw(luria$decel_trial, "deceleration_ms")
clu <- pt_kw(luria$mean_run_trial, "mean_run_length")
f5 <- read_csv(file.path(revdir, "fig5_stats.csv"), show_col_types = FALSE)
f5v <- setNames(f5$value, f5$stat)
clu_mean <- luria$mean_run_trial %>% inner_join(fid %>% select(trial_id, patientcode), by = "trial_id") %>%
  group_by(patientcode, analysis_group) %>% summarise(y = mean(mean_run_length, na.rm = TRUE), .groups = "drop") %>%
  group_by(analysis_group) %>% summarise(m = mean(y), .groups = "drop")
rho_txt <- paste(sprintf("%s %.2f", groups, f5v[paste0("rho_rt_msi_", groups)]), collapse = "; ")
S5 <- tibble(
  Analysis = c("Complexity slope (ms per complexity level)", "Perseveration index, all participants (PI = 0 without errors)",
               "Perseveration index, participants with >= 1 error", "Error type composition (Figure 5d)", "Switch cost (ms)",
               "Within-run deceleration (ms)", "Error clustering (mean error streak length)",
               "Speed-accuracy quadrants, 4 groups (Figure 5f)", "Speed-accuracy quadrants, SP-MS vs PP-MS", "Speed-accuracy coupling (RT vs MSI, Spearman; Figure 5e)",
               "Diagnosis x shape interaction on drawing duration (Figure 5b)"),
  `N participants` = c(slope$n, pi_all$n, pi_err$n, f5v[["error_composition_n_participants"]], sw$n, dec$n, clu$n, 241,
                       sum(ms_first$analysis_group %in% c("SP-MS", "PP-MS") & !duplicated(ms_first$patientcode)), 241, 241),
  Test = c("Kruskal-Wallis", "Kruskal-Wallis", "Kruskal-Wallis",
           sprintf("Participant-weighted chi-square = %.1f; permutation p (10,000)", f5v[["error_composition_chisq"]]),
           "Kruskal-Wallis", "Kruskal-Wallis", "Kruskal-Wallis",
           sprintf("Chi-square = %.1f, df 9; Monte Carlo p", f5v[["quadrant_chisq"]]), "Fisher exact, Monte Carlo p", "per group",
           sprintf("Mixed model (strokes in hands in participants), LR χ² = %.1f, df %d", f5v[["shape_interaction_chisq"]], as.integer(f5v[["shape_interaction_df"]]))),
  p = c(fp(slope$p), fp(pi_all$p), fp(pi_err$p), fp(f5v[["error_composition_perm_p"]]), fp(sw$p), fp(dec$p), fp(clu$p),
        fp(f5v[["quadrant_mc_p"]]), fp(f5v[["sp_vs_pp_fisher_p"]]), "", fp(f5v[["shape_interaction_p"]])),
  `Group values` = c(paste("medians:", fmt_meds(slope$med)), paste("medians:", fmt_meds(pi_all$med)), paste("medians:", fmt_meds(pi_err$med)),
                     "composition does not differ between groups", paste("medians:", fmt_meds(sw$med)), paste("medians:", fmt_meds(dec$med)),
                     paste("means:", paste(sprintf("%s %.2f", clu_mean$analysis_group, clu_mean$m), collapse = "; ")),
                     "slower and less accurate with progression",
                     sprintf("Slow+Accurate: SP-MS %.0f%% vs PP-MS %.0f%%", f5v[["slow_acc_pct_SP"]], f5v[["slow_acc_pct_PP"]]),
                     paste("rho:", rho_txt), "absolute shape cost larger in MS; proportional cost similar (Table S11)"))
add("Supplementary Table S5. Summary of the Luria-derived analyses (participant level).",
    S5, paste("All analyses use the first run per hand, averaged over the two hands, so each participant counts once.",
              "Zero-error participants are included in the perseveration (PI = 0) and speed-accuracy analyses; excluding them, as in the original analysis, produced an apparent speed-accuracy coupling."),
    "S05_luria_analyses.csv")

# ---------------------------------------------------------------- S6 --------
s6 <- read_csv(file.path(csvdir, "sensitivity_dlc_vs_full_all_biomarkers.csv"), show_col_types = FALSE)
S6 <- s6 %>% transmute(Biomarker = biomarker, `Needs adjustment` = ifelse(requires_adjustment, "yes", "no"),
                       `r, DLC only (hands)` = sprintf("%.2f (%d)", abs_r_dlc, n_dlc), `r, full pipeline (hands)` = sprintf("%.2f (%d)", abs_r_full, n_full))
add("Supplementary Table S6. Sensitivity analysis: DLC-only runs versus the full pipeline.",
    S6, "r = rank-biserial effect size, HD vs SP-MS, on hands. Biomarkers needing no adjustment serve as internal controls for sample composition.",
    "S06_dlc_vs_full.csv")

# ---------------------------------------------------------------- S7 --------
trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
S7A <- trials %>% group_by(Group = analysis_group) %>%
  summarise(Runs = n(), `Clinic (supervised)` = sum(setting == "clinic"), `Remote (unsupervised)` = sum(setting == "remote"),
            Pass = sum(qc_status == "pass"), Suspect = sum(qc_status == "suspect"), `Fail (primary rule)` = sum(qc_status == "fail"),
            `Fail, strict rule` = sum(qc_fail_strict), `Fail, sufficiency rule` = sum(qc_fail_sufficiency), `Fail, HD-only rule` = sum(qc_fail_submitted),
            .groups = "drop")
fr <- trials %>% filter(qc_status != "fail") %>% group_by(patientcode, hand) %>% arrange(test_date) %>% slice(1) %>% ungroup()
S7B <- fr %>% group_by(Group = analysis_group) %>%
  summarise(`First-run hands` = n(), `On a clinic-exam day (+/-1 d)` = sprintf("%d (%.0f%%)", sum(setting == "clinic"), 100 * mean(setting == "clinic")), .groups = "drop")
qd <- read_csv(file.path(revdir, "rev01_D_qc_rule_sensitivity.csv"), show_col_types = FALSE)
set_lab <- c(primary = "Primary", strict = "Strict", sufficiency = "Sufficiency-only", submitted = "HD-only", first_attempted = "First attempted run")
S7C <- qd %>% transmute(Biomarker = biomarker, set = set_lab[set], r = f2(r_HD_SPMS)) %>% pivot_wider(names_from = set, values_from = r)
add("Supplementary Table S7. Quality control: run status by group, testing setting, and robustness of group separation to the QC rule.",
    S7A, paste("Panel A, runs. Primary rule (identical for all groups): a run at floor or with < 5 valid RTs fails only if it was remote and the same participant produced at least one scorable run with that hand; otherwise it is kept as suspect.",
               "Strict: every floor / insufficient run fails. Sufficiency: only runs with < 5 valid RTs fail. HD-only: floor / insufficient runs fail for HD only, and HD participants with no pass run are excluded.",
               "Clinic = an NIH neurological examination within +/- 1 day. Failed attempts during a session are not stored by the app (only the last attempt per session), so repeat rates cannot be computed."),
    "S07A_qc_runs.csv")
md <- c(md, "**Panel B: Setting of the analyzed first run per hand**", "", kable(S7B, format = "pipe"), "",
        "**Panel C: Group separation (rank-biserial r, HD vs SP-MS, participant level) under each QC rule**", "", kable(S7C, format = "pipe"), "")
write_csv(S7B, file.path(outdir, "S07B_qc_setting.csv")); write_csv(S7C, file.path(outdir, "S07C_qc_rule_sensitivity.csv"))

# ---------------------------------------------------------------- S8 --------
s8 <- read_csv(file.path(revdir, "rev01_C_lmm_covariates.csv"), show_col_types = FALSE)
S8 <- s8 %>% transmute(Biomarker = biomarker, `N participants (hands)` = sprintf("%d (%d)", n_participants, n_hands),
                       `Group effect, LRT p (q)` = sprintf("%s (%s)", fp(group_LRT_p), fp(group_q_BH)),
                       `SP-MS vs HD (SD units)` = f2(SPMS_vs_HD_est), `Age per 10 y (t)` = sprintf("%.2f (%.1f)", age_per10y_est, age_t),
                       `Dominant hand (t)` = sprintf("%.2f (%.1f)", dominant_est, dominant_t),
                       `Remote setting (t)` = sprintf("%.2f (%.1f)", remote_est, remote_t), `Device, LRT p` = fp(device_LRT_p))
add("Supplementary Table S8. Covariate-adjusted mixed models of the first-run biomarkers (hand level, both hands of a participant modeled together).",
    S8, paste("Rank-normalized biomarker ~ group + age + sex + dominant hand + device model + setting + (1 | participant). Positive estimates = worse performance.",
              "Hand dominance from the clinical record (available for 239 of 241 participants). The remote-setting coefficient reflects who tested at home: within the 19 MS participants tested in both settings, performance did not differ (paired p = 0.51 for MSD, 0.12 for Median RT)."),
    "S08_covariate_models.csv")

# ---------------------------------------------------------------- S9 --------
s9 <- read_csv(file.path(revdir, "rev02_correlations_participant_level.csv"), show_col_types = FALSE)
S9 <- s9 %>% transmute(Family = family, Outcome = outcome, Biomarker = biomarker, `N participants (hands)` = sprintf("%d (%d)", n_participants, n_hands),
                       `rho (95% CI)` = sprintf("%.2f (%.2f, %.2f)", rho, rho_lo, rho_hi), `q (BH)` = fp(q_BH),
                       `Age-adjusted partial rho (q)` = sprintf("%.2f (%s)", partial_rho_age, fp(partial_q_BH)),
                       `rho, hand level` = f2(rho_hands), Strength = as.character(strength))
add("Supplementary Table S9. Correlations with MRI, clinical and cognitive outcomes in MS, participant level.",
    S9, paste("Spearman correlations, oriented so that positive = worse task performance with worse disease. Matching as in Figures 6-8 (MRI by run; clinical exam within 7 days; spatial memory on the same day).",
              "One row per participant (hands averaged). 95% CI by participant bootstrap (2,000 resamples). q: Benjamini-Hochberg within each family (heatmap).",
              "Partial rho: ranks residualized on age. Strength: |rho| < 0.10 negligible, 0.10-0.39 weak, 0.40-0.69 moderate, 0.70-0.89 strong, >= 0.90 very strong (Schober et al., 2018)."),
    "S09_clinical_correlations.csv")

# ---------------------------------------------------------------- S10 -------
s10 <- read_csv(file.path(revdir, "rev03_practice_effects.csv"), show_col_types = FALSE)
S10 <- s10 %>% transmute(Analysis = ifelse(grepl("90", analysis), "First 10 runs within 90 days", "First 10 runs, any span (+ years since first run)"),
                         Outcome = outcome, Group = group, `Hands with >= 3 runs` = hands_3plus,
                         `Change per run (95% CI)` = sprintf("%.3g (%.3g, %.3g)", slope_per_run, lo, hi), p = fp(p),
                         `% of first-run value per run` = sprintf("%.1f", pct_of_first_run_per_run))
add("Supplementary Table S10. Practice effects across repeated runs.",
    S10, paste("Linear mixed model, outcome ~ run x group (+ years since first run in the second analysis) + (1 | participant/hand); run = 0 for the first run.",
               "Groups with fewer than 5 hands having >= 3 runs are not estimated (RR-MS within 90 days). Negative MSD and RT changes = improvement."),
    "S10_practice_effects.csv")

# ---------------------------------------------------------------- S11 -------
a <- read_csv(file.path(revdir, "rev04_A_timing_dissociation.csv"), show_col_types = FALSE)
vc <- read_csv(file.path(revdir, "rev04_A_variance_components.csv"), show_col_types = FALSE)
sg <- read_csv(file.path(revdir, "rev04_A_shape_by_group.csv"), show_col_types = FALSE)
S11A <- a %>% transmute(Measure = measure, Strokes = n_strokes, `ε², strokes pooled (Kruskal–Wallis)` = sprintf("%.3f", epsilon2_pooled_strokes),
                        `Variance explained by shape, mixed model` = sprintf("%.3f", marginal_R2_shape),
                        `Line / Dot ratio` = f2(ratio_Line_vs_Dot), `Circle / Dot ratio` = f2(ratio_Circle_vs_Dot),
                        `Shape x group interaction, LRT p` = fp(shape_x_group_LRT_p))
S11B <- sg %>% transmute(Group = group, `Drawing duration, Circle / Dot` = f2(circle_vs_dot), `Drawing duration, Line / Dot` = f2(line_vs_dot),
                         `Reaction time, Circle / Dot` = f2(rt_circle_vs_dot))
add("Supplementary Table S11. Stroke-level timing dissociation with strokes nested in runs, hands and participants.",
    S11A, paste("Mixed models: log(RT) ~ upcoming shape + previous shape + group and log(drawing duration) ~ shape + group, with random intercepts for participant, hand and run;",
                "strokes inside complete sequences of all valid runs (RT 50-2,000 ms; drawing <= 3,000 ms). Variance explained = marginal R^2 of the shape terms.",
                "The RT shape x group interaction is statistically detectable but small and in the opposite direction to complexity (Panel B)."),
    "S11A_stroke_level_timing.csv")
md <- c(md, "**Panel B: Shape effect by group (ratios from the interaction models)**", "", kable(S11B, format = "pipe"), "",
        "Proportional (Circle / Dot) drawing cost is similar in every group, so the steeper absolute complexity slope in MS is consistent with proportional slowing.", "")
write_csv(S11B, file.path(outdir, "S11B_shape_by_group.csv"))

# ---------------------------------------------------------------- S12 -------
lw <- read_csv(file.path(revdir, "rev06_line_weight_derivation.csv"), show_col_types = FALSE)
ls_ <- read_csv(file.path(revdir, "rev06_line_weight_sensitivity.csv"), show_col_types = FALSE)
mx <- read_csv(file.path(revdir, "rev06_msd_max_invariance.csv"), show_col_types = FALSE)
fl <- read_csv(file.path(revdir, "rev06_accuracy_floor.csv"), show_col_types = FALSE)
S12A <- lw %>% transmute(Source = source, `Line weight` = sprintf("%.3f", line_weight),
                         `95% CI` = ifelse(is.na(lo), "", sprintf("%.3f-%.3f", lo, hi)))
S12B <- ls_ %>% transmute(`Line weight` = sprintf("%.3f", line_weight), Biomarker = biomarker, `Rank agreement with 0.38` = sprintf("%.3f", rho_vs_primary),
                          `KW p` = fp(kw_p), `r HD vs SP-MS` = f2(r_HD_SPMS), `ICC, single run` = f2(icc_single))
S12C <- mx %>% transmute(`MSD reference maximum` = msd_max, `KW p` = fp(kw_p), `r HD vs SP-MS` = sprintf("%.4f", r_HD_SPMS))
S12D <- fl %>% transmute(Biomarker = biomarker, `KW p` = fp(kw_p), `r HD vs SP-MS` = f2(r_HD_SPMS), `ICC, single run` = f2(icc_single))
add("Supplementary Table S12. Sensitivity of the data-derived constants.",
    S12A, "Panel A. Line weight (Dot = 0, Circle = 1): position of the median Line drawing duration between the Dot and Circle medians; HD CI by participant bootstrap (2,000 resamples).",
    "S12A_line_weight.csv")
md <- c(md, "**Panel B: Pipeline rerun (steps 02-05) with alternative Line weights**", "", kable(S12B, format = "pipe"), "",
        "**Panel C: MSD reference maximum (participant level)**", "", kable(S12C, format = "pipe"), "",
        "MSD = maximum - normalized sequences is an affine transform; every rank statistic is invariant to the constant.", "",
        "**Panel D: Zero-error floor for MSI and SDI**", "", kable(S12D, format = "pipe"), "",
        "The 0.5/n alternative gives error-free runs a value that depends on how many shapes were drawn (76 distinct values, rho = 0.76 with MSD), importing speed into the accuracy scores; the fixed floor is length-neutral and is retained.", "")
for (x in list(list(S12B, "S12B_line_weight_rerun"), list(S12C, "S12C_msd_maximum"), list(S12D, "S12D_accuracy_floor")))
  write_csv(x[[1]], file.path(outdir, paste0(x[[2]], ".csv")))

# ---------------------------------------------------------------- S13 -------
s13 <- read_csv(file.path(revdir, "rev05_devices.csv"), show_col_types = FALSE)
S13 <- s13 %>% transmute(Device = model, `Runs (participants)` = sprintf("%d (%d)", runs, participants),
                         `Runs HD / RR / SP / PP` = sprintf("%d / %d / %d / %d", HD, RR_MS, SP_MS, PP_MS),
                         `Resolution (px)` = resolution, `Density (dpi)` = sprintf("%.0f", xdpi),
                         `Touch sampling interval (ms)` = sprintf("%.0f", sampling_ms),
                         `Dot: 70 px / path 100 px (mm)` = sprintf("%.1f / %.1f", dot_70px_mm, dot_path_100px_mm),
                         `Line: >= 170 px, band 150 px (mm)` = sprintf("%.1f / %.1f", line_min_170px_mm, line_band_150px_mm))
add("Supplementary Table S13. Study devices, touch sampling and the physical size of the shape-recognition thresholds.",
    S13, paste("All study runs were recorded on study-owned Google Pixel phones; the 12 runs on other phones came from developer and quality-assurance test accounts and were removed. Screen geometry from each run's logged device metadata.",
               "The app stores one touch sample per display frame (median 17 ms, 60 Hz, on every model; 5th-95th percentile identical).",
               "Recognition thresholds were fixed in pixels by the developer before any study data were collected; their physical size is larger on the lower-density phones, which healthy donors used most."),
    "S13_devices.csv")

# ---------------------------------------------------------------- S14 -------
geo <- read_csv(file.path(csvdir, "all_shapes_geometry.csv"), show_col_types = FALSE) %>% filter(in_analysis_set)
S14 <- tibble(
  Quantity = c("Strokes analyzed", "Truncated point capture (quarantined)", "Recognized strokes with complete capture",
               "  of which geometry disagrees with the app label", "Unrecognized strokes", "  geometry: no clean shape",
               "  geometry: clean shape, below the 170 px size threshold", "  geometry: clean shape of adequate size", "  geometry: multi-loop scribble"),
  N = c(nrow(geo), sum(!geo$capture_ok), sum(geo$comparable), sum(geo$conflict & geo$comparable, na.rm = TRUE),
        sum(geo$app_label == "NOT_RECOGNIZED"), sum(geo$app_label == "NOT_RECOGNIZED" & geo$geom_label == "OTHER", na.rm = TRUE),
        sum(geo$flag == "unrecognized_undersized", na.rm = TRUE), sum(geo$flag == "unrecognized_but_clean", na.rm = TRUE),
        sum(geo$flag == "unrecognized_multiloop", na.rm = TRUE))) %>%
  mutate(`%` = c("", sprintf("%.2f", 100 * N[2] / N[1]), sprintf("%.1f", 100 * N[3] / N[1]), sprintf("%.3f", 100 * N[4] / N[3]),
                 sprintf("%.2f", 100 * N[5] / N[1]), sprintf("%.1f", 100 * N[6:9] / N[5])))
add("Supplementary Table S14. Agreement of the app's shape recognizer with an independent geometric classifier.",
    S14, paste("Every analyzed stroke was re-classified from its stored trajectory by a rule-based geometric classifier (span, path length / span, end-to-end distance / span, aspect ratio, and the sign of the enclosed area for direction),",
               "written independently of the app. Agreement among recognized strokes with complete capture = 100% minus the disagreement row. A manual stroke-by-stroke visual audit of 894 strokes (August 2026 sessions) gave the same picture."),
    "S14_recognizer_agreement.csv")

# ---------------------------------------------------------------- S15 -------
e4 <- read_csv(file.path(revdir, "rev08_A_edss4_auc.csv"), show_col_types = FALSE)
e4p <- read_csv(file.path(revdir, "rev08_A_edss4_paired.csv"), show_col_types = FALSE)
cr <- read_csv(file.path(revdir, "rev08_B_cisris_merged.csv"), show_col_types = FALSE)
S15A <- e4 %>% transmute(Model = model, Evaluation = analysis, `AUC (95% range or CI)` = sprintf("%.3f (%.3f-%.3f)", auc, auc_lo, auc_hi))
S15B <- cr %>% transmute(Analysis = analysis, Biomarker = biomarker, `RR-MS participants` = n_RR, `KW p` = fp(kw_p),
                         `r HD vs RR-MS` = f2(r_HD_vs_RR), `RR-MS vs P-MS p` = fp(p_RR_vs_P))
add("Supplementary Table S15. Disability-based discrimination (EDSS >= 4) and the CIS/RIS sensitivity analysis.",
    S15A, sprintf(paste("Panel A. MS participants with an EDSS within 7 days of their first run (N = 200; EDSS >= 4: 137), hands averaged. Held out: 500 participant-level 70/30 splits stratified by EDSS class,",
                        "logistic models fitted in training. Score only: the fixed MSC-2 score (fitted to diagnosis, not EDSS) and age, with participant bootstrap CI.",
                        "Age + sex + MSC-2 exceeded age + sex by a median AUC of %+.3f (95%% range %+.3f to %+.3f; better in %.0f%% of splits)."),
                  e4p$d_msc2_vs_age, e4p$d_lo, e4p$d_hi, e4p$pct_better),
    "S15A_edss4.csv")
md <- c(md, "**Panel B: CIS/RIS participants merged into RR-MS (McDonald 2024 criteria), participant level**", "", kable(S15B, format = "pipe"), "")
write_csv(S15B, file.path(outdir, "S15B_cisris.csv"))

# ---------------------------------------------------------------- S16 -------
# Combining the two hands (rev10): worse-hand sensitivity and side-specific outcomes
agg_lab <- c(mean = "Mean of hands (primary)", worse = "Worse hand", better = "Better hand", left = "Left hand", right = "Right hand")
b4 <- c("MSD", "Median RT", "RTLa", "MET")
s16_sep <- read_csv(file.path(revdir, "rev10_separation_by_aggregation.csv"), show_col_types = FALSE)
s16_ed <- read_csv(file.path(revdir, "rev10_edss_by_aggregation.csv"), show_col_types = FALSE)
s16_as <- read_csv(file.path(revdir, "rev10_asymmetry.csv"), show_col_types = FALSE)
s16_so <- read_csv(file.path(revdir, "rev10_lateral_same_vs_opposite.csv"), show_col_types = FALSE)
s16_lr <- read_csv(file.path(revdir, "rev10_lateral_difference.csv"), show_col_types = FALSE)
S16A <- s16_sep %>% filter(biomarker %in% b4) %>%
  left_join(s16_ed %>% select(biomarker, aggregation, n_edss = n, rho), by = c("biomarker", "aggregation")) %>%
  mutate(o = match(aggregation, names(agg_lab))) %>% arrange(match(biomarker, b4), o) %>%
  transmute(Biomarker = biomarker, Hands = agg_lab[aggregation], `N participants` = n,
            `r HD vs RR-MS` = f2(r_RR), `r HD vs SP-MS` = f2(r_SP), `r HD vs PP-MS` = f2(r_PP), `KW p` = fp(kw_p),
            `rho with EDSS (MS; N)` = sprintf("%.2f (%d)", rho, n_edss))
add("Supplementary Table S16. Combining the two hands: worse-hand sensitivity and side-specific outcomes.",
    S16A, paste("Panel A. First runs. Worse / better hand = the higher / lower value of the two hands (higher = more impaired for every biomarker);",
                "a participant with one hand only contributes that hand. r = rank-biserial correlation against HD. EDSS: NIH examination within 7 days of the first run."),
    "S16A_hand_aggregation.csv")
S16B <- s16_as %>% filter(biomarker %in% b4) %>% arrange(match(biomarker, b4), match(analysis_group, groups)) %>%
  transmute(Biomarker = biomarker, Group = analysis_group, `N participants (both hands)` = n,
            `Median |left - right|` = sprintf("%.1f", median_abs_diff), `MDC95, single hand` = sprintf("%.1f", mdc95),
            `% beyond MDC95` = sprintf("%.0f", pct_beyond_mdc95), `% left hand worse` = sprintf("%.0f", pct_left_worse))
md <- c(md, "**Panel B: left-right asymmetry against the between-run measurement error of one hand (MDC95, Table S2)**", "",
        kable(S16B, format = "pipe"), "", "The left hand is always tested first and is the non-dominant hand for most participants.", "")
write_csv(S16B, file.path(outdir, "S16B_asymmetry.csv"))
S16C <- s16_so %>% filter(biomarker %in% c(b4, "iSMPT")) %>% arrange(match(biomarker, c(b4, "iSMPT")), outcome) %>%
  transmute(Biomarker = biomarker, Outcome = outcome, `N participants (hands)` = sprintf("%d (%d)", participants, hands),
            `rho, same side` = f2(rho_same), `rho, opposite side` = f2(rho_opposite),
            `Difference (95% CI)` = sprintf("%.2f (%.2f to %.2f)", diff, diff_lo, diff_hi))
md <- c(md, "**Panel C: each hand against the same-side and the opposite-side outcome, MS participants**", "",
        kable(S16C, format = "pipe"), "",
        paste("9HPT = 9-hole peg test time (s); UE strength = NeurEx upper-extremity strength panel (higher = weaker). NIH examination within 7 days of the first run.",
              "Spearman rho at hand level; CI of the difference from 1,000 participant-cluster bootstrap resamples."), "")
write_csv(S16C, file.path(outdir, "S16C_same_vs_opposite_side.csv"))
S16D <- s16_lr %>% filter(biomarker %in% c(b4, "iSMPT")) %>% arrange(match(biomarker, c(b4, "iSMPT")), outcome) %>%
  transmute(Biomarker = biomarker, Outcome = outcome, `N participants` = participants,
            `rho, left-right differences` = f2(rho_diff), p = fp(p))
md <- c(md, "**Panel D: left-right difference in the biomarker against the left-right difference in the outcome, MS participants**", "",
        kable(S16D, format = "pipe"), "")
write_csv(S16D, file.path(outdir, "S16D_left_right_differences.csv"))

# ---------------------------------------------------------------- numbering --
# Tables are built above in their working order (S1-S6 as submitted, S7-S16
# added in revision). PLOS numbers supporting information by first citation in
# the main text, so the final numbers are assigned here: titles, cross-references
# and CSV file names are renumbered, and the Markdown sections are reordered.
first_cited <- c(13, 7, 11, 1, 8, 16, 15, 2, 10, 12, 3, 4, 5, 9, 6, 14)   # old numbers, in citation order
new_no <- setNames(seq_along(first_cited), first_cited)
renum <- function(x) {                                                   # token pass avoids chaining
  for (o in sort(first_cited, decreasing = TRUE))
    x <- gsub(sprintf("Table S%d\\b", o), sprintf("Table S#%02d", new_no[[as.character(o)]]), x, perl = TRUE)
  gsub("Table S#0?(\\d+)", "Table S\\1", x, perl = TRUE)
}
txt <- renum(paste(md, collapse = "\n"))
pos <- gregexpr("### Supplementary Table S\\d+\\.", txt)[[1]]
head_blk <- substr(txt, 1, pos[1] - 1)
tab_blk <- substring(txt, pos, c(pos[-1] - 1, nchar(txt)))
tab_no <- as.integer(sub("^### Supplementary Table S(\\d+)\\..*", "\\1", tab_blk))
md_final <- c(head_blk, tab_blk[order(tab_no)])
writeLines(c("# Supplementary tables, revision 1 (PDIG-D-26-01713)", "",
             "Generated by `scripts/revision/rev07_supplementary_tables.R`. Numbered in order of first citation in the main text.", "",
             paste(md_final, collapse = "")),
           file.path(outdir, "supplementary_tables_revision1.md"))
# CSV files: S01..S16 prefixes -> new numbers (two steps, so no file is overwritten)
old_csv <- list.files(outdir, pattern = "^S\\d{2}[A-Z]?_.*\\.csv$")
tmp_csv <- sub("^S(\\d{2})", "TMP\\1", old_csv)
file.rename(file.path(outdir, old_csv), file.path(outdir, tmp_csv))
for (f in tmp_csv) {
  o <- as.integer(substr(f, 4, 5))
  file.rename(file.path(outdir, f), file.path(outdir, sprintf("S%02d%s", new_no[[as.character(o)]], substring(f, 6))))
}
cat("Wrote", length(list.files(outdir, pattern = "\\.csv$")), "CSV tables and supplementary_tables_revision1.md to", outdir, "\n")
