# =============================================================================
# Revision 1 — rev01: group separation with the participant as the unit
# (Reviewer 3 points 1, 3, 5; Editor priorities 1-2; Reviewer 1 hand dominance)
#
#  A. Participant level (primary): the two first-trial hands are averaged, so
#     N = participants. Kruskal-Wallis over the four groups, pairwise Wilcoxon
#     (BH within biomarker), rank-biserial r for HD vs SP-MS with a
#     participant bootstrap 95% CI. BH across the seven biomarkers.
#  B. Age adjustment: rank ANCOVA, rank(y) ~ age + sex + group, participant level.
#  C. Hand-level mixed model with covariates: rank-normalized y ~ group + age +
#     sex + dominant hand + device + setting + (1 | participant).
#  D. QC-rule sensitivity: A repeated under the strict, sufficiency-only and
#     submitted exclusion rules and on the first ATTEMPTED run (no exclusion).
#
# Run from motor_sequencing_v2/ after the pipeline and rev01a_handedness.R.
# Output: output_clean/revision/rev01_*.csv
# =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(readr); library(lme4)})
set.seed(20261119)
B <- 2000
rdsdir <- "output_clean/rds"; revdir <- "output_clean/revision"

bio_vars <- c("norm_seq_impairment", "median_reaction_time_ms", "min_reaction_time_ms",
              "RTLa", "median_drawing_duration_adj", "MSI", "SDI")
bio_acr <- setNames(c("MSD", "Median RT", "iSMPT", "RTLa", "MET", "MSI", "SDI"), bio_vars)
groups <- c("HD", "RR-MS", "SP-MS", "PP-MS")

trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
hand <- read_csv(file.path(revdir, "handedness.csv"), show_col_types = FALSE)

first_run <- function(keep) trials %>% filter(keep) %>%
  group_by(patientcode, hand) %>% arrange(test_date) %>% slice(1) %>% ungroup()
sets <- list(
  primary     = first_run(trials$qc_status != "fail"),
  strict      = first_run(!trials$qc_fail_strict),
  sufficiency = first_run(!trials$qc_fail_sufficiency),
  submitted   = first_run(!trials$qc_fail_submitted),
  first_attempted = first_run(rep(TRUE, nrow(trials))))

to_participant <- function(d) d %>%
  group_by(patientcode, analysis_group) %>%
  summarise(across(all_of(bio_vars), ~ mean(.x[is.finite(.x)], na.rm = TRUE)),
            age = mean(age_at_test, na.rm = TRUE), sex = first(sex),
            n_hands = n(), .groups = "drop") %>%
  mutate(across(all_of(bio_vars), ~ ifelse(is.nan(.x), NA_real_, .x)))

rank_biserial <- function(a, b) {
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  u <- suppressWarnings(wilcox.test(b, a, exact = FALSE))$statistic
  unname(2 * u / (length(a) * length(b)) - 1)   # > 0: b (patients) higher = worse
}

# ---------------------------------------------------------------- A + D -----
sep_one <- function(d, set_name, boot = FALSE) {
  p <- to_participant(d)
  bind_rows(lapply(bio_vars, function(v) {
    dd <- p %>% filter(!is.na(.data[[v]]))
    kw <- kruskal.test(dd[[v]] ~ dd$analysis_group)$p.value
    hd <- dd[[v]][dd$analysis_group == "HD"]; sp <- dd[[v]][dd$analysis_group == "SP-MS"]
    r <- rank_biserial(hd, sp)
    ci <- c(NA, NA)
    if (boot) {
      rb <- replicate(B, rank_biserial(sample(hd, replace = TRUE), sample(sp, replace = TRUE)))
      ci <- quantile(rb, c(.025, .975), na.rm = TRUE)
    }
    tibble(set = set_name, biomarker = bio_acr[[v]], n_participants = nrow(dd),
           n_HD = length(hd), n_SPMS = length(sp),
           median_HD = median(hd), median_SPMS = median(sp),
           kw_p = kw, r_HD_SPMS = r, r_lo = ci[1], r_hi = ci[2])
  }))
}

res_A <- sep_one(sets$primary, "primary", boot = TRUE) %>%
  mutate(kw_q_BH = p.adjust(kw_p, "BH"))
# Hand-level values as in the submitted manuscript, for the comparison column
hand_level <- bind_rows(lapply(bio_vars, function(v) {
  d <- sets$primary
  tibble(biomarker = bio_acr[[v]],
         kw_p_hands = kruskal.test(d[[v]] ~ d$analysis_group)$p.value,
         r_hands = rank_biserial(d[[v]][d$analysis_group == "HD"], d[[v]][d$analysis_group == "SP-MS"]),
         n_hands = sum(!is.na(d[[v]])))
}))
res_A <- res_A %>% left_join(hand_level, by = "biomarker")

pairwise <- bind_rows(lapply(bio_vars, function(v) {
  p <- to_participant(sets$primary) %>% filter(!is.na(.data[[v]]))
  pw <- pairwise.wilcox.test(p[[v]], p$analysis_group, p.adjust.method = "BH", exact = FALSE)$p.value
  as.data.frame(as.table(pw)) %>% filter(!is.na(Freq)) %>%
    transmute(biomarker = bio_acr[[v]], group_1 = Var2, group_2 = Var1, p_BH = Freq)
}))

res_D <- bind_rows(lapply(names(sets), function(s) sep_one(sets[[s]], s))) %>%
  group_by(set) %>% mutate(kw_q_BH = p.adjust(kw_p, "BH")) %>% ungroup()
n_by_set <- bind_rows(lapply(names(sets), function(s)
  sets[[s]] %>% count(analysis_group) %>% mutate(set = s))) %>%
  pivot_wider(names_from = analysis_group, values_from = n)

# ---------------------------------------------------------------- B ---------
pp <- to_participant(sets$primary) %>%
  mutate(group = factor(analysis_group, levels = groups), female = as.integer(sex == "Female"))
res_B <- bind_rows(lapply(bio_vars, function(v) {
  dd <- pp %>% filter(!is.na(.data[[v]]), !is.na(age), !is.na(female)) %>% mutate(ry = rank(.data[[v]]))
  full <- lm(ry ~ age + female + group, data = dd)
  red  <- lm(ry ~ age + female, data = dd)
  co <- summary(full)$coefficients
  tibble(biomarker = bio_acr[[v]], n_participants = nrow(dd),
         group_p_age_sex_adj = anova(red, full)$`Pr(>F)`[2],
         age_p = co["age", "Pr(>|t|)"],
         SPMS_vs_HD_t = co["groupSP-MS", "t value"], SPMS_vs_HD_p = co["groupSP-MS", "Pr(>|t|)"],
         RRMS_vs_HD_p = co["groupRR-MS", "Pr(>|t|)"], PPMS_vs_HD_p = co["groupPP-MS", "Pr(>|t|)"])
})) %>% mutate(group_q_BH = p.adjust(group_p_age_sex_adj, "BH"))

# ---------------------------------------------------------------- C ---------
rn <- function(x) { r <- rank(x, na.last = "keep"); qnorm((r - 0.5) / sum(!is.na(x))) }
hl <- sets$primary %>%
  left_join(hand, by = "patientcode") %>%
  mutate(group = factor(analysis_group, levels = groups),
         female = as.integer(sex == "Female"),
         dominant = case_when(is.na(handedness) ~ NA,
                              tolower(handedness) == hand ~ TRUE, TRUE ~ FALSE),
         device = factor(device_model), setting = factor(setting, levels = c("clinic", "remote")),
         age10 = age_at_test / 10)
res_C <- bind_rows(lapply(bio_vars, function(v) {
  dd <- hl %>% filter(is.finite(.data[[v]]), !is.na(dominant), !is.na(age10), !is.na(female)) %>%
    mutate(y = rn(.data[[v]]))
  full <- lmer(y ~ group + age10 + female + dominant + device + setting + (1 | patientcode),
               data = dd, REML = FALSE)
  nog  <- update(full, . ~ . - group)
  nodev <- update(full, . ~ . - device)
  co <- summary(full)$coefficients
  tibble(biomarker = bio_acr[[v]], n_hands = nrow(dd), n_participants = n_distinct(dd$patientcode),
         group_LRT_p = anova(nog, full)$`Pr(>Chisq)`[2],
         SPMS_vs_HD_est = co["groupSP-MS", "Estimate"],
         age_per10y_est = co["age10", "Estimate"], age_t = co["age10", "t value"],
         dominant_est = co["dominantTRUE", "Estimate"], dominant_t = co["dominantTRUE", "t value"],
         remote_est = co["settingremote", "Estimate"], remote_t = co["settingremote", "t value"],
         device_LRT_p = anova(nodev, full)$`Pr(>Chisq)`[2])
})) %>% mutate(group_q_BH = p.adjust(group_LRT_p, "BH"))

# ---------------------------------------------------------------- save ------
write_csv(res_A, file.path(revdir, "rev01_A_participant_level.csv"))
write_csv(pairwise, file.path(revdir, "rev01_A_pairwise_BH.csv"))
write_csv(res_B, file.path(revdir, "rev01_B_age_adjusted.csv"))
write_csv(res_C, file.path(revdir, "rev01_C_lmm_covariates.csv"))
write_csv(res_D, file.path(revdir, "rev01_D_qc_rule_sensitivity.csv"))
write_csv(n_by_set, file.path(revdir, "rev01_D_first_trial_counts.csv"))

f3 <- function(x) signif(x, 3)
cat("\n== A. Participant level (primary QC) vs hand level ==\n")
print(as.data.frame(res_A %>% transmute(biomarker, N = n_participants, kw_p = f3(kw_p), q = f3(kw_q_BH),
  r = round(r_HD_SPMS, 3), r_CI = sprintf("%.2f-%.2f", r_lo, r_hi),
  kw_p_hands = f3(kw_p_hands), r_hands = round(r_hands, 3))))
cat("\n== B. Age- and sex-adjusted rank ANCOVA (participants) ==\n")
print(as.data.frame(res_B %>% mutate(across(where(is.numeric), f3))))
cat("\n== C. Hand-level LMM (rank-normal y; participant random intercept) ==\n")
print(as.data.frame(res_C %>% mutate(across(where(is.numeric), f3))))
cat("\n== D. First-trial counts and r (HD vs SP-MS) under each QC rule ==\n")
print(as.data.frame(n_by_set))
print(as.data.frame(res_D %>% select(set, biomarker, r_HD_SPMS) %>% mutate(r_HD_SPMS = round(r_HD_SPMS, 3)) %>%
  pivot_wider(names_from = set, values_from = r_HD_SPMS)))
print(as.data.frame(res_D %>% select(set, biomarker, kw_p) %>% mutate(kw_p = f3(kw_p)) %>%
  pivot_wider(names_from = set, values_from = kw_p)))
