# =============================================================================
# Step 05b: ICC via Linear Mixed-Effects Models (all patient-hands with >=2 trials)
#
# WHY THIS SCRIPT EXISTS
# ----------------------
# Step 05 computes test-retest reliability with irr::icc(model="twoway",
# type="consistency", unit="single") -- the classic Shrout & Fleiss ICC(C,1)
# two-way ANOVA on a patient-hand x trial-number matrix. That estimator opens
# with `ratings <- as.matrix(na.omit(ratings))`, so it silently drops every
# patient-hand that does not have a value in ALL trial columns. The reported
# n_subjects is the count BEFORE that drop, so it overstates the sample the
# estimate actually rests on:
#
#   ms_3_90d  (3 trials) : 65 reported ->  60 used   (minor)
#   ms_10     (10 trials): 328 reported -> 46 used   (86% discarded)
#   ms_10_90d (10 trials): 48 reported ->  24 used   (50% discarded)
#
# For the 10-trial analyses the survivors are also a selected subgroup (the most
# heavily tested participants), so this is a bias problem, not just a power loss.
#
# The mixed-model equivalent of ICC(C,1) handles unbalanced rows natively and
# therefore uses every patient-hand with >=2 trials:
#
#   lmer(value ~ 1 + (1 | patient_hand) + (1 | trial_num))
#
#   consistency = s2_ph / (s2_ph + s2_resid)                 ~ ICC(C,1)
#   agreement   = s2_ph / (s2_ph + s2_trial + s2_resid)      ~ ICC(A,1)
#
# Consistency excludes systematic trial-number variance (learning/fatigue) from
# the denominator; agreement includes it. They diverge only when s2_trial is
# non-negligible, so reporting both documents how much trial-order drift exists.
#
# 95% CIs are cluster bootstrap resampled at the PATIENT level, so both hands of
# a patient are drawn together. This also addresses the pseudo-replication in the
# step 05 CIs: a patient contributing left and right hands enters the ANOVA as two
# rows treated as independent subjects, even though the hands correlate strongly
# (left-vs-right ICC = 0.82 for MSD, 0.83 for MET), which narrows the intervals.
#
# Hand is part of the grouping key throughout (patient_hand), exactly as in step
# 05, so left- and right-hand trials are never pooled into the same row.
#
# Input:  output_clean/rds/ms_3_90d.rds, ms_10.rds, ms_10_90d.rds
# Output: output_clean/csv/icc_lmm_comparison.csv   (all datasets, long)
#         output_clean/csv/icc_lmm_primary.csv      (primary only, manuscript-ready)
#         output_clean/rds/icc_lmm_results.rds      (named list of tibbles)
#         output_clean/figures/05b_icc_lmm_vs_anova.pdf
#
# Standalone: does NOT source motorseq_00_setup.R; it resolves output_clean itself.
# Run directly with Rscript from either the repo root or the motor_sequencing_v2
# directory.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(readr); library(ggplot2); library(irr); library(lme4)
})

set.seed(42)

# --- Bootstrap resamples. 2000 for publication; drop to ~300 for a quick look.
N_BOOT <- as.integer(Sys.getenv("ICC_LMM_NBOOT", unset = "2000"))

# --- Resolve output_clean regardless of where the script is invoked from -------
find_output_clean <- function() {
  cands <- c("motor_sequencing_v2/output_clean", "output_clean",
             "../output_clean")
  for (p in cands) if (dir.exists(file.path(p, "rds"))) return(normalizePath(p))
  stop("Cannot locate output_clean/rds. Run from the repo root or motor_sequencing_v2/.")
}
outdir <- find_output_clean()
rdsdir <- file.path(outdir, "rds")
csvdir <- file.path(outdir, "csv")
figdir <- file.path(outdir, "figures")
for (d in c(csvdir, figdir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

cat(strrep("=", 70), "\n")
cat("STEP 05b: ICC VIA MIXED-EFFECTS MODELS\n")
cat(strrep("=", 70), "\n\n")
cat("  output_clean: ", outdir, "\n", sep = "")
cat("  bootstrap resamples: ", N_BOOT, "\n\n", sep = "")

bio_vars <- c("norm_seq_impairment", "median_reaction_time_ms",
              "min_reaction_time_ms", "RTLa",
              "median_drawing_duration_adj", "MSI", "SDI")
bio_acronyms <- c("MSD", "Median RT", "iSMPT", "RTLa", "MET", "MSI", "SDI")
names(bio_acronyms) <- bio_vars

# =============================================================================
# HELPERS
# =============================================================================

# Long-format reliability data: patient-hand rows, first max_trials by test_date,
# keeping only patient-hands with at least min_reps non-missing trials.
prep_long <- function(df, var, max_trials, min_reps = 2) {
  df %>%
    filter(!is.na(.data[[var]]), !is.infinite(.data[[var]])) %>%
    group_by(patientcode, hand) %>%
    arrange(test_date, .by_group = TRUE) %>%
    mutate(trial_num = row_number()) %>%
    filter(trial_num <= max_trials) %>%
    mutate(n_obs = n()) %>%
    ungroup() %>%
    filter(n_obs >= min_reps) %>%
    transmute(patientcode, hand,
              ph = paste(patientcode, hand, sep = "_"),
              trial_num = factor(trial_num),
              value = .data[[var]])
}

# ANOVA ICC(C,1) exactly as step 05 computes it, plus the effective N that
# irr::icc's internal na.omit() actually leaves behind.
icc_anova <- function(df, var, max_trials, min_reps = 2) {
  wide <- prep_long(df, var, max_trials, min_reps) %>%
    select(ph, trial_num, value) %>%
    pivot_wider(names_from = trial_num, values_from = value, names_prefix = "t")
  dcols <- grep("^t[0-9]+$", names(wide), value = TRUE)
  if (nrow(wide) < 10 || length(dcols) < 2) return(NULL)
  mat <- as.matrix(wide[dcols])
  r <- tryCatch(icc(mat, model = "twoway", type = "consistency", unit = "single"),
                error = function(e) NULL)
  if (is.null(r)) return(NULL)
  tibble(anova_icc = r$value, anova_lo = r$lbound, anova_hi = r$ubound,
         anova_n_reported = nrow(mat),
         anova_n_effective = nrow(stats::na.omit(mat)))
}

# Variance components from value ~ 1 + (1|ph) + (1|trial_num).
# Returns consistency, agreement, the raw components, SEM and MDC95.
icc_lmm_fit <- function(d) {
  m <- suppressMessages(suppressWarnings(
    lmer(value ~ 1 + (1 | ph) + (1 | trial_num), data = d, REML = TRUE,
         control = lmerControl(calc.derivs = FALSE,
                               check.conv.singular = .makeCC("ignore", tol = 1e-4)))))
  vc <- as.data.frame(VarCorr(m))
  gv <- function(g) { v <- vc$vcov[vc$grp == g]; if (length(v)) v[1] else 0 }
  s2_ph <- gv("ph"); s2_tr <- gv("trial_num"); s2_re <- gv("Residual")
  sem <- sqrt(s2_re)
  c(consistency = s2_ph / (s2_ph + s2_re),
    agreement   = s2_ph / (s2_ph + s2_tr + s2_re),
    var_ph = s2_ph, var_trial = s2_tr, var_resid = s2_re,
    sem = sem, mdc95 = 1.96 * sqrt(2) * sem)
}

# Cluster bootstrap at the patient level: both hands of a sampled patient travel
# together, and re-drawn patients get distinct ph labels so repeats act as new
# clusters rather than collapsing into one.
boot_ci_lmm <- function(d, R) {
  pts <- unique(d$patientcode)
  idx <- split(seq_len(nrow(d)), d$patientcode)
  out <- matrix(NA_real_, R, 2)
  for (b in seq_len(R)) {
    samp <- sample(pts, length(pts), replace = TRUE)
    rows <- unlist(idx[samp], use.names = FALSE)
    tag  <- rep(seq_along(samp), lengths(idx[samp]))
    dd <- d[rows, ]
    dd$ph <- paste0(dd$ph, "__b", tag)
    out[b, ] <- tryCatch(icc_lmm_fit(dd)[c("consistency", "agreement")],
                         error = function(e) c(NA_real_, NA_real_))
  }
  c(cons_lo = unname(quantile(out[, 1], .025, na.rm = TRUE)),
    cons_hi = unname(quantile(out[, 1], .975, na.rm = TRUE)),
    agree_lo = unname(quantile(out[, 2], .025, na.rm = TRUE)),
    agree_hi = unname(quantile(out[, 2], .975, na.rm = TRUE)),
    n_boot_ok = sum(!is.na(out[, 1])))
}

run_dataset <- function(df, dataset, max_trials, R = N_BOOT) {
  cat("  ", dataset, " (max ", max_trials, " trials)\n", sep = "")
  map_dfr(bio_vars, function(v) {
    d <- prep_long(df, v, max_trials, 2)
    if (n_distinct(d$ph) < 10) {
      cat("      ", bio_acronyms[[v]], ": too few patient-hands, skipped\n", sep = "")
      return(NULL)
    }
    a  <- icc_anova(df, v, max_trials, 2)
    l  <- icc_lmm_fit(d)
    ci <- boot_ci_lmm(d, R)
    cat(sprintf("      %-10s ANOVA %.3f (n=%d/%d) | LMM %.3f [%.3f, %.3f] (n=%d)\n",
                bio_acronyms[[v]], a$anova_icc, a$anova_n_effective,
                a$anova_n_reported, l[["consistency"]],
                ci[["cons_lo"]], ci[["cons_hi"]], n_distinct(d$ph)))
    tibble(
      dataset = dataset, max_trials = max_trials,
      biomarker = v, acronym = unname(bio_acronyms[[v]]),
      n_patient_hands = n_distinct(d$ph),
      n_patients = n_distinct(d$patientcode),
      n_observations = nrow(d),
      anova_icc = a$anova_icc, anova_lo = a$anova_lo, anova_hi = a$anova_hi,
      anova_n_reported = a$anova_n_reported,
      anova_n_effective = a$anova_n_effective,
      lmm_consistency = l[["consistency"]],
      lmm_cons_lo = ci[["cons_lo"]], lmm_cons_hi = ci[["cons_hi"]],
      lmm_agreement = l[["agreement"]],
      lmm_agree_lo = ci[["agree_lo"]], lmm_agree_hi = ci[["agree_hi"]],
      var_patient_hand = l[["var_ph"]], var_trial = l[["var_trial"]],
      var_residual = l[["var_resid"]],
      sem = l[["sem"]], mdc95 = l[["mdc95"]],
      n_boot = R, n_boot_converged = ci[["n_boot_ok"]]
    )
  })
}

# =============================================================================
# RUN
# =============================================================================

ms_3_90d  <- readRDS(file.path(rdsdir, "ms_3_90d.rds"))
ms_10     <- readRDS(file.path(rdsdir, "ms_10.rds"))
ms_10_90d <- readRDS(file.path(rdsdir, "ms_10_90d.rds"))

cat("\n  Computing ICCs...\n")
res_primary   <- run_dataset(ms_3_90d,  "primary_3trials_90d",      3)
res_sec_10    <- run_dataset(ms_10,     "secondary_10trials_all",  10)
res_sec_10_90 <- run_dataset(ms_10_90d, "secondary_10trials_90d",  10)

icc_lmm_all <- bind_rows(res_primary, res_sec_10, res_sec_10_90) %>%
  mutate(dataset = factor(dataset, levels = c("primary_3trials_90d",
                                              "secondary_10trials_all",
                                              "secondary_10trials_90d")),
         n_discarded_by_anova = anova_n_reported - anova_n_effective,
         pct_discarded_by_anova = 100 * n_discarded_by_anova / anova_n_reported,
         icc_shift_lmm_minus_anova = lmm_consistency - anova_icc)

# Trial-count composition, documents how much data the ANOVA path forfeits
composition <- imap_dfr(
  list(primary_3trials_90d = list(d = ms_3_90d, mt = 3),
       secondary_10trials_all = list(d = ms_10, mt = 10),
       secondary_10trials_90d = list(d = ms_10_90d, mt = 10)),
  function(x, nm) {
    cc <- x$d %>% filter(!is.na(norm_seq_impairment)) %>%
      count(patientcode, hand, name = "n_trials") %>%
      mutate(n_trials = pmin(n_trials, x$mt))
    tibble(dataset = nm, max_trials = x$mt,
           patient_hands_total = nrow(cc),
           patient_hands_ge2 = sum(cc$n_trials >= 2),
           patient_hands_complete = sum(cc$n_trials >= x$mt),
           patients = n_distinct(cc$patientcode),
           trial_count_table = paste(names(table(cc$n_trials)), table(cc$n_trials),
                                     sep = ":", collapse = " "))
  })

# =============================================================================
# SAVE
# =============================================================================
write_csv(icc_lmm_all, file.path(csvdir, "icc_lmm_comparison.csv"))
write_csv(res_primary %>%
            select(acronym, biomarker, n_patient_hands, n_patients,
                   lmm_consistency, lmm_cons_lo, lmm_cons_hi,
                   lmm_agreement, lmm_agree_lo, lmm_agree_hi,
                   sem, mdc95, anova_icc, anova_n_reported, anova_n_effective),
          file.path(csvdir, "icc_lmm_primary.csv"))
write_csv(composition, file.path(csvdir, "icc_lmm_trial_composition.csv"))
saveRDS(list(primary_3trials_90d = res_primary,
             secondary_10trials_all = res_sec_10,
             secondary_10trials_90d = res_sec_10_90,
             combined = icc_lmm_all,
             composition = composition,
             n_boot = N_BOOT),
        file.path(rdsdir, "icc_lmm_results.rds"))

cat("\n  Saved:\n")
cat("    csv/icc_lmm_comparison.csv\n")
cat("    csv/icc_lmm_primary.csv\n")
cat("    csv/icc_lmm_trial_composition.csv\n")
cat("    rds/icc_lmm_results.rds\n")

# =============================================================================
# FIGURE: LMM vs ANOVA across datasets
# =============================================================================
ds_labels <- c(primary_3trials_90d = "Primary: 3 trials, <=90d",
               secondary_10trials_all = "Secondary: 10 trials, unrestricted",
               secondary_10trials_90d = "Secondary: 10 trials, <=90d")

plot_df <- bind_rows(
  icc_lmm_all %>% transmute(dataset, acronym, method = "LMM (all patient-hands >=2 trials)",
                            est = lmm_consistency, lo = lmm_cons_lo, hi = lmm_cons_hi),
  icc_lmm_all %>% transmute(dataset, acronym, method = "ANOVA ICC(C,1) (complete rows only)",
                            est = anova_icc, lo = anova_lo, hi = anova_hi)
) %>%
  mutate(acronym = factor(acronym, levels = rev(unname(bio_acronyms))),
         dataset = factor(ds_labels[as.character(dataset)], levels = unname(ds_labels)),
         method = factor(method, levels = c("LMM (all patient-hands >=2 trials)",
                                            "ANOVA ICC(C,1) (complete rows only)")))

p <- ggplot(plot_df, aes(x = est, y = acronym, color = method, shape = method)) +
  # Cicchetti (1994) reliability bands: poor <0.40, fair 0.40-0.59,
  # good 0.60-0.74, excellent >=0.75
  geom_vline(xintercept = c(0.4, 0.6, 0.75), linetype = "dashed",
             color = "grey60", linewidth = 0.4) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.25,
                linewidth = 0.4, position = position_dodge(width = 0.55)) +
  geom_point(size = 2, position = position_dodge(width = 0.55)) +
  facet_wrap(~ dataset, nrow = 1) +
  scale_color_manual(values = c("#e74c3c", "#3498db")) +
  scale_x_continuous(limits = c(min(0, min(plot_df$lo, na.rm = TRUE)), 1)) +
  labs(x = "ICC (95% CI)", y = NULL, color = NULL, shape = NULL) +
  theme_minimal(base_size = 8) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

ggsave(file.path(figdir, "05b_icc_lmm_vs_anova.pdf"), p,
       width = 180, height = 90, units = "mm")
ggsave(file.path(figdir, "05b_icc_lmm_vs_anova.png"), p,
       width = 180, height = 90, units = "mm", dpi = 300)
cat("    figures/05b_icc_lmm_vs_anova.pdf (+ .png)\n")

# =============================================================================
# CONSOLE SUMMARY
# =============================================================================
cat("\n", strrep("=", 70), "\n", sep = "")
cat("SUMMARY: data discarded by the ANOVA estimator's internal na.omit()\n")
cat(strrep("=", 70), "\n")
icc_lmm_all %>%
  distinct(dataset, anova_n_reported, anova_n_effective, pct_discarded_by_anova) %>%
  arrange(dataset) %>%
  mutate(pct_discarded_by_anova = round(pct_discarded_by_anova, 1)) %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\nLargest LMM-vs-ANOVA shifts (|delta| >= 0.05):\n")
shifts <- icc_lmm_all %>%
  filter(abs(icc_shift_lmm_minus_anova) >= 0.05) %>%
  arrange(desc(abs(icc_shift_lmm_minus_anova))) %>%
  transmute(dataset, acronym, anova = round(anova_icc, 3),
            lmm = round(lmm_consistency, 3),
            delta = round(icc_shift_lmm_minus_anova, 3))
if (nrow(shifts)) print(as.data.frame(shifts), row.names = FALSE) else cat("  none\n")

cat("\nTrial-count composition:\n")
composition %>% select(-trial_count_table) %>% as.data.frame() %>% print(row.names = FALSE)

cat("\n=== STEP 05b COMPLETE ===\n")
