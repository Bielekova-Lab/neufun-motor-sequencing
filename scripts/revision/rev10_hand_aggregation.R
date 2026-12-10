# =============================================================================
# Revision 1 — rev10: how to combine the two hands (author question on R3.1:
# does averaging the first-run hands hide one-sided impairment?).
#
# Primary-analysis first runs (ms_first). For participants with both hands:
#  A. Asymmetry: |left - right| per biomarker, against the between-run
#     measurement error of a single hand (MDC95 from rev03), by group; which
#     side is worse (the left hand is always tested first).
#  B. Group separation under five aggregations: mean of hands (primary),
#     worse hand, better hand, left hand, right hand. Rank-biserial r for HD
#     vs each MS group, Kruskal-Wallis p across the four groups.
#  C. Association with EDSS (MS only; NIH exam within 7 days of the first run):
#     Spearman rho under each aggregation.
# "Worse" = the higher value; for all seven biomarkers higher = more impaired.
#
# Run from motor_sequencing_v2/.  Output: output_clean/revision/rev10_*.csv
# =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(readr); library(readxl); library(purrr)})
revdir <- "output_clean/revision"
bio <- c(MSD = "norm_seq_impairment", `Median RT` = "median_reaction_time_ms", iSMPT = "min_reaction_time_ms",
         RTLa = "RTLa", MET = "median_drawing_duration_adj", MSI = "MSI", SDI = "SDI")
f <- readRDS("output_clean/rds/ms_first.rds")
mdc <- read_csv(file.path(revdir, "rev03_icc_lmm.csv"), show_col_types = FALSE) %>%
  filter(rule == "primary", window_days == 90) %>% select(biomarker, mdc95)

long <- f %>% select(patientcode, analysis_group, hand, test_date, all_of(unname(bio))) %>%
  pivot_longer(all_of(unname(bio)), names_to = "var", values_to = "value") %>%
  mutate(biomarker = names(bio)[match(var, bio)]) %>% filter(is.finite(value))
wide <- long %>% select(patientcode, analysis_group, biomarker, hand, value) %>%
  pivot_wider(names_from = hand, values_from = value)
both <- wide %>% filter(!is.na(left), !is.na(right))

# ---- A. asymmetry ---------------------------------------------------------
asym <- both %>% left_join(mdc, by = "biomarker") %>%
  group_by(biomarker, analysis_group) %>%
  summarise(n = n(), median_abs_diff = median(abs(left - right)),
            pct_beyond_mdc95 = 100 * mean(abs(left - right) > mdc95),
            pct_left_worse = 100 * mean(left > right), .groups = "drop") %>%
  left_join(mdc, by = "biomarker")
cat("A. Left-right asymmetry, participants with both hands:\n")
print(as.data.frame(asym %>% filter(biomarker %in% c("MSD", "Median RT", "MET")) %>%
                      mutate(across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)

# ---- B. group separation under each aggregation ----------------------------
agg <- wide %>% mutate(mean = rowMeans(cbind(left, right), na.rm = TRUE),
                       worse = pmax(left, right, na.rm = TRUE),
                       better = pmin(left, right, na.rm = TRUE)) %>%
  pivot_longer(c(mean, worse, better, left, right), names_to = "aggregation", values_to = "value") %>%
  filter(is.finite(value))
rb <- function(a, b) { u <- suppressWarnings(wilcox.test(b, a, exact = FALSE))$statistic; unname(2 * u / (length(a) * length(b)) - 1) }
sep <- agg %>% group_by(biomarker, aggregation) %>%
  summarise(n = n(),
            r_RR = rb(value[analysis_group == "HD"], value[analysis_group == "RR-MS"]),
            r_SP = rb(value[analysis_group == "HD"], value[analysis_group == "SP-MS"]),
            r_PP = rb(value[analysis_group == "HD"], value[analysis_group == "PP-MS"]),
            kw_p = kruskal.test(value ~ analysis_group)$p.value, .groups = "drop")
cat("\nB. Group separation (rank-biserial r vs HD; KW p):\n")
print(as.data.frame(sep %>% filter(biomarker %in% c("MSD", "Median RT", "RTLa", "MET")) %>%
                      mutate(across(c(r_RR, r_SP, r_PP), ~ round(.x, 2)), kw_p = signif(kw_p, 2)) %>%
                      arrange(biomarker, match(aggregation, c("mean", "worse", "better", "left", "right")))), row.names = FALSE)

# ---- C. EDSS association ------------------------------------------------------
nx <- read_excel("input_raw/FM_neuro_06302026.xlsx") %>%
  rename_with(~ gsub("patient_CLINICALNEURO::", "", .x)) %>%
  transmute(patientcode = PatientCode, d = as.Date(Date), edss = suppressWarnings(as.numeric(EDSS_score_calculated))) %>%
  filter(!is.na(edss), !is.na(d))
first_date <- f %>% group_by(patientcode) %>% summarise(fd = min(as.Date(test_date)), .groups = "drop")
ed <- first_date %>% inner_join(nx, by = "patientcode", relationship = "many-to-many") %>%
  mutate(dd = abs(as.numeric(fd - d))) %>% filter(dd <= 7) %>%
  group_by(patientcode) %>% slice_min(dd, n = 1, with_ties = FALSE) %>% ungroup() %>% select(patientcode, edss)
edss_tab <- agg %>% filter(analysis_group != "HD") %>% inner_join(ed, by = "patientcode") %>%
  group_by(biomarker, aggregation) %>%
  summarise(n = n(), rho = cor(value, edss, method = "spearman"), .groups = "drop")
# does asymmetry itself track EDSS?
asym_edss <- both %>% filter(analysis_group != "HD") %>% inner_join(ed, by = "patientcode") %>%
  group_by(biomarker) %>% summarise(n = n(), rho_absdiff_edss = cor(abs(left - right), edss, method = "spearman"), .groups = "drop")
cat("\nC. Spearman rho with EDSS (MS):\n")
print(as.data.frame(edss_tab %>% filter(biomarker %in% c("MSD", "Median RT", "RTLa", "MET")) %>%
                      mutate(rho = round(rho, 2)) %>% pivot_wider(names_from = aggregation, values_from = rho)), row.names = FALSE)
cat("\n   |left - right| vs EDSS:\n"); print(as.data.frame(asym_edss %>% mutate(rho_absdiff_edss = round(rho_absdiff_edss, 2))), row.names = FALSE)

write_csv(asym, file.path(revdir, "rev10_asymmetry.csv"))
write_csv(sep, file.path(revdir, "rev10_separation_by_aggregation.csv"))
write_csv(edss_tab %>% left_join(asym_edss %>% select(biomarker, rho_absdiff_edss), by = "biomarker"),
          file.path(revdir, "rev10_edss_by_aggregation.csv"))

# ---- D. lateralized outcomes: does each hand track its own side? -------------
# Side-specific outcomes from the NIH exam nearest the first run (within 7 days):
# 9-hole peg test (s, higher = worse), NeurEx upper-extremity strength panel
# (08, higher = worse). (Finger tapping was not recorded within 7 days of any
# first run, so it is not used.)
#  D1. Hand level: Spearman rho of each hand's biomarker with the same-side
#      and the opposite-side outcome; participant-cluster bootstrap CI of the
#      difference (same - opposite).
#  D2. Participant level: rho between the left-right difference of the
#      biomarker and the left-right difference of the outcome.
nx2 <- read_excel("input_raw/FM_neuro_06302026.xlsx") %>%
  rename_with(~ gsub("patient_CLINICALNEURO::", "", .x)) %>%
  transmute(patientcode = PatientCode, d = as.Date(Date),
            `9HPT_left` = suppressWarnings(as.numeric(`patient_CLINICALAUX::MSFC 9HPT LH Avg`)),
            `9HPT_right` = suppressWarnings(as.numeric(`patient_CLINICALAUX::MSFC 9HPT RH Avg`)),
            `UE strength_left` = suppressWarnings(as.numeric(NeurEx_Panel_08_L)),
            `UE strength_right` = suppressWarnings(as.numeric(NeurEx_Panel_08_R))) %>%
  filter(!is.na(d))
# 9HPT: a value of 0 or the 777 / 300-s "unable" codes would distort ranks; keep 1-300 s
nx2 <- nx2 %>% mutate(across(starts_with("9HPT"), ~ ifelse(.x > 0 & .x <= 300, .x, NA_real_)))
lat <- first_date %>% inner_join(nx2, by = "patientcode", relationship = "many-to-many") %>%
  mutate(dd = abs(as.numeric(fd - d))) %>% filter(dd <= 7) %>%
  group_by(patientcode) %>% slice_min(dd, n = 1, with_ties = FALSE) %>% ungroup() %>%
  select(-fd, -d, -dd) %>%
  pivot_longer(-patientcode, names_to = c("outcome", "side"), names_sep = "_", values_to = "y") %>%
  filter(is.finite(y))
hl <- long %>% filter(analysis_group != "HD") %>% select(patientcode, hand, biomarker, value) %>%
  inner_join(lat %>% rename(y_same = y), by = c("patientcode", "hand" = "side"), relationship = "many-to-many") %>%
  inner_join(lat %>% mutate(side = ifelse(side == "left", "right", "left")) %>% rename(y_opp = y),
             by = c("patientcode", "hand" = "side", "outcome"))
set.seed(20261203)
d1 <- hl %>% group_by(biomarker, outcome) %>% group_modify(function(d, k) {
  ids <- unique(d$patientcode); idx <- split(seq_len(nrow(d)), d$patientcode)
  same <- cor(d$value, d$y_same, method = "spearman"); opp <- cor(d$value, d$y_opp, method = "spearman")
  bs <- replicate(1000, { i <- unlist(idx[sample(ids, replace = TRUE)], use.names = FALSE)
    cor(d$value[i], d$y_same[i], method = "spearman") - cor(d$value[i], d$y_opp[i], method = "spearman") })
  tibble(participants = length(ids), hands = nrow(d), rho_same = same, rho_opposite = opp,
         diff = same - opp, diff_lo = quantile(bs, .025, na.rm = TRUE), diff_hi = quantile(bs, .975, na.rm = TRUE))
}) %>% ungroup()
d2 <- hl %>% select(patientcode, biomarker, outcome, hand, value, y_same) %>%
  pivot_wider(names_from = hand, values_from = c(value, y_same)) %>%
  filter(is.finite(value_left), is.finite(value_right), is.finite(y_same_left), is.finite(y_same_right)) %>%
  group_by(biomarker, outcome) %>%
  summarise(participants = n(),
            rho_diff = cor(value_left - value_right, y_same_left - y_same_right, method = "spearman"),
            p = suppressWarnings(cor.test(value_left - value_right, y_same_left - y_same_right,
                                          method = "spearman", exact = FALSE))$p.value, .groups = "drop")
cat("\nD1. Hand level, MS: rho with same-side vs opposite-side outcome (cluster-bootstrap CI of difference):\n")
print(as.data.frame(d1 %>% filter(biomarker %in% c("MSD", "Median RT", "RTLa", "MET", "iSMPT")) %>%
                      mutate(across(where(is.numeric) & !c(participants, hands), ~ round(.x, 2)))), row.names = FALSE)
cat("\nD2. Participant level, MS: left-right difference in biomarker vs in outcome:\n")
print(as.data.frame(d2 %>% filter(biomarker %in% c("MSD", "Median RT", "RTLa", "MET", "iSMPT")) %>%
                      mutate(rho_diff = round(rho_diff, 2), p = signif(p, 2))), row.names = FALSE)
write_csv(d1, file.path(revdir, "rev10_lateral_same_vs_opposite.csv"))
write_csv(d2, file.path(revdir, "rev10_lateral_difference.csv"))
