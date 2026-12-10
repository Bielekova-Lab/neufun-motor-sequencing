# =============================================================================
# Revision 1 — rev08: two remaining requested analyses
#  A. EDSS >= 4 vs < 4 within MS (Reviewer 1: "if MSC can discriminate between
#     EDSS < 4 and > 4 ... excellent demonstration of discriminant validity").
#     Participant level (hands averaged); EDSS from the NIH exam nearest the
#     first run (within 7 days). 500 repeated participant-level 70/30 splits,
#     stratified by EDSS class; logistic models fitted in the training set,
#     AUC in the held-out set. MSC-2 is the fixed step-06b score (fitted to
#     diagnosis, not to EDSS).
#  B. CIS/RIS (user decision G): kept as a separate group in the paper; here
#     they are merged into RR-MS as a sensitivity analysis (McDonald 2024).
#
# Run from motor_sequencing_v2/.  Output: output_clean/revision/rev08_*.csv
# =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(readr); library(readxl); library(purrr)})
set.seed(20261119)
rdsdir <- "output_clean/rds"; revdir <- "output_clean/revision"
f <- readRDS(file.path(rdsdir, "ms_first.rds"))
co <- readRDS(file.path(rdsdir, "ordinal_repeated_splits.rds"))$coefficients %>% filter(model == "MSC2")
f$msc2 <- as.numeric(as.matrix(f[, co$term]) %*% co$beta_raw)
auc <- function(s, y) { ok <- is.finite(s) & !is.na(y); s <- s[ok]; y <- y[ok]; r <- rank(s); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

# ------------------------------------------------------------- A ------------
nx <- read_excel("input_raw/FM_neuro_06302026.xlsx") %>%
  rename_with(~ gsub("patient_CLINICALNEURO::", "", .x)) %>%
  transmute(patientcode = PatientCode, d = as.Date(Date), edss = suppressWarnings(as.numeric(EDSS_score_calculated))) %>%
  filter(!is.na(edss), !is.na(d))
p <- f %>% filter(analysis_group != "HD") %>%
  group_by(patientcode, analysis_group) %>%
  summarise(across(c(msc2, norm_seq_impairment, median_reaction_time_ms, median_drawing_duration_adj), ~ mean(.x, na.rm = TRUE)),
            age = mean(age_at_test), female = as.integer(first(sex) == "Female"),
            first_date = min(as.Date(test_date)), .groups = "drop") %>%
  inner_join(nx, by = "patientcode", relationship = "many-to-many") %>%
  mutate(dd = abs(as.numeric(first_date - d))) %>% filter(dd <= 7) %>%
  group_by(patientcode) %>% slice_min(dd, n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(y = edss >= 4) %>% filter(is.finite(msc2), !is.na(female))
cat(sprintf("A. MS participants with EDSS within 7 days: %d (EDSS >= 4: %d)\n", nrow(p), sum(p$y)))

models <- list(`Age + sex` = y ~ age + female, `MSC-2` = y ~ msc2, `MSD` = y ~ norm_seq_impairment,
               `Median RT` = y ~ median_reaction_time_ms, `MET` = y ~ median_drawing_duration_adj,
               `Age + sex + MSC-2` = y ~ age + female + msc2)
splits <- map_dfr(seq_len(500), function(s) {
  set.seed(5000 + s)
  tr <- unlist(lapply(split(seq_len(nrow(p)), p$y), function(i) sample(i, round(0.7 * length(i)))))
  te <- setdiff(seq_len(nrow(p)), tr)
  imap_dfr(models, function(fm, nm) {
    m <- suppressWarnings(glm(fm, data = p[tr, ], family = binomial))
    tibble(split = s, model = nm, auc = auc(predict(m, p[te, ]), p$y[te]))
  })
})
cv_tab <- splits %>% group_by(model) %>%
  summarise(auc_lo = quantile(auc, .025), auc_hi = quantile(auc, .975), auc = median(auc), .groups = "drop") %>%
  arrange(desc(auc))
paired <- splits %>% pivot_wider(names_from = model, values_from = auc) %>%
  summarise(d_msc2_vs_age = median(`Age + sex + MSC-2` - `Age + sex`),
            d_lo = quantile(`Age + sex + MSC-2` - `Age + sex`, .025), d_hi = quantile(`Age + sex + MSC-2` - `Age + sex`, .975),
            pct_better = 100 * mean(`Age + sex + MSC-2` > `Age + sex`))
# Score-only AUC (no fitting): MSC-2 and age, participant bootstrap 95% CI
boot_auc <- function(v) { b <- replicate(2000, { i <- sample(nrow(p), replace = TRUE); auc(p[[v]][i], p$y[i]) })
  c(auc(p[[v]], p$y), quantile(b, c(.025, .975))) }
score_tab <- bind_rows(lapply(c(`MSC-2 (fixed score)` = "msc2", `Age` = "age"), function(v) {
  r <- boot_auc(v); tibble(auc = r[1], auc_lo = r[2], auc_hi = r[3]) }), .id = "score")
part_rho <- cor(resid(lm(rank(msc2) ~ rank(age), p)), resid(lm(rank(edss) ~ rank(age), p)))
cat("\n   Held-out AUC, EDSS >= 4 (500 participant splits):\n"); print(as.data.frame(cv_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
cat("\n   Paired gain of MSC-2 over age + sex:\n"); print(as.data.frame(round(paired, 3)))
cat("\n   Score-only AUC (bootstrap CI):\n"); print(as.data.frame(score_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
cat(sprintf("\n   Spearman rho MSC-2 vs EDSS: %.2f; age-adjusted partial: %.2f\n",
            cor(p$msc2, p$edss, method = "spearman"), part_rho))
write_csv(bind_rows(cv_tab %>% mutate(analysis = "held-out, 500 splits"),
                    score_tab %>% rename(model = score) %>% mutate(analysis = "score only, bootstrap CI")),
          file.path(revdir, "rev08_A_edss4_auc.csv"))
write_csv(paired, file.path(revdir, "rev08_A_edss4_paired.csv"))

# ------------------------------------------------------------- B ------------
od <- read_csv("output_clean/csv/sensitivity_other_diagnoses.csv", show_col_types = FALSE)
cis <- od %>% filter(sensitivity_group == "CIS/RIS") %>% mutate(analysis_group = "CIS/RIS")
base <- f %>% select(patientcode, analysis_group, norm_seq_impairment, median_reaction_time_ms, median_drawing_duration_adj, age_at_test) %>%
  mutate(analysis_group = as.character(analysis_group))
both <- bind_rows(base, cis %>% select(patientcode, analysis_group, norm_seq_impairment, median_reaction_time_ms,
                                         median_drawing_duration_adj, age_at_test))
rank_biserial <- function(a, b) { u <- suppressWarnings(wilcox.test(b, a, exact = FALSE))$statistic; unname(2 * u / (length(a) * length(b)) - 1) }
sep <- function(d, label) {
  pp <- d %>% group_by(patientcode, analysis_group) %>%
    summarise(across(c(norm_seq_impairment, median_reaction_time_ms, median_drawing_duration_adj), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  map_dfr(c(MSD = "norm_seq_impairment", `Median RT` = "median_reaction_time_ms", MET = "median_drawing_duration_adj"), function(v)
    tibble(analysis = label, n_RR = sum(pp$analysis_group == "RR-MS"),
           kw_p = kruskal.test(pp[[v]] ~ pp$analysis_group)$p.value,
           r_HD_vs_RR = rank_biserial(pp[[v]][pp$analysis_group == "HD"], pp[[v]][pp$analysis_group == "RR-MS"]),
           p_RR_vs_P = wilcox.test(pp[[v]][pp$analysis_group == "RR-MS"], pp[[v]][pp$analysis_group %in% c("SP-MS", "PP-MS")], exact = FALSE)$p.value),
    .id = "biomarker")
}
cis_tab <- bind_rows(sep(base, "primary (CIS/RIS separate)"),
                     sep(both %>% mutate(analysis_group = ifelse(analysis_group == "CIS/RIS", "RR-MS", analysis_group)),
                         "CIS/RIS merged into RR-MS"))
cat(sprintf("\nB. CIS/RIS participants: %d\n", n_distinct(cis$patientcode)))
print(as.data.frame(cis_tab %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
write_csv(cis_tab, file.path(revdir, "rev08_B_cisris_merged.csv"))
