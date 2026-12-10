# =============================================================================
# Revision 1 — rev03: test-retest reliability and practice effects
# (Reviewer 1: low ICC vs literature, practice effects, perseveration practice;
#  Reviewer 3: reliability sample / unit, 90-day interval, 10-run ICC;
#  Editor 3: reliability, practice effects, interval between assessments)
#
# Reliability
#   * Window: for each hand, the runs within W days of its FIRST run, the first
#     three of them (W = 90 primary, 30 sensitivity). A hand enters with >= 2
#     runs. (The pipeline's ms_3_90d instead dropped a hand whose third run fell
#     beyond 90 days, losing its first two.)
#   * Estimator: linear mixed model  y ~ factor(run) + (1 | participant) +
#     (1 | participant:hand). Single-run ICC (consistency; run means removed)
#       = (var_participant + var_hand) / (var_participant + var_hand + var_resid)
#     Both hands of a participant are modeled, not treated as independent.
#   * 95% CI: participant bootstrap (B = REV03_B, default 500).
#   * Reliability of the mean of 3 runs (Spearman-Brown), SEM = sqrt(var_resid),
#     MDC95 = 1.96 * sqrt(2) * SEM.
#   * Repeated under the four QC rules (primary, strict, sufficiency, submitted).
#   * Composition: hands / participants by group, median retest interval.
# Practice
#   * First 10 runs within 90 days (primary QC):
#       y ~ run * group + (1 | participant/hand),  run = 0 for the first run.
#     Slope per run for each group with >= 5 hands having >= 3 runs.
#   * Secondary (all groups, first 10 runs, any span): adds years since first run.
#   * Outcomes: MSD, Median RT, MET, MSI, perseveration index, MSC-2.
#
# Run from motor_sequencing_v2/.  Output: output_clean/revision/rev03_*.csv
# =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(readr); library(lme4); library(purrr)})
set.seed(20261119)
B <- as.integer(Sys.getenv("REV03_B", "500"))
rdsdir <- "output_clean/rds"; revdir <- "output_clean/revision"

trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
ors <- readRDS(file.path(rdsdir, "ordinal_repeated_splits.rds"))
ct2 <- ors$coefficients %>% filter(model == "MSC2")
trials$msc2 <- as.numeric(as.matrix(trials[, ct2$term]) %*% ct2$beta_raw)
luria <- readRDS(file.path(rdsdir, "luria_analyses.rds"))$error_taxonomy_trial %>%
  dplyr::select(trial_id, perseveration_index)

vars <- c(MSD = "norm_seq_impairment", `Median RT` = "median_reaction_time_ms",
          iSMPT = "min_reaction_time_ms", RTLa = "RTLa", MET = "median_drawing_duration_adj",
          MSI = "MSI", SDI = "SDI", `MSC-2` = "msc2")
rules <- list(primary = trials$qc_status != "fail", strict = !trials$qc_fail_strict,
              sufficiency = !trials$qc_fail_sufficiency, submitted = !trials$qc_fail_submitted)

window_runs <- function(keep, W, k = 3) trials[keep, ] %>%
  mutate(run_time = as.POSIXct(test_date, format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC")) %>%
  group_by(patientcode, hand) %>% arrange(run_time, .by_group = TRUE) %>%
  filter(as.numeric(difftime(run_time, first(run_time), units = "days")) <= W) %>%
  slice_head(n = k) %>% mutate(run = row_number(), n_runs = n()) %>%
  filter(n_runs >= 2) %>% ungroup()

# ------------------------------------------------------------- ICC ----------
icc_fit <- function(d) {
  m <- tryCatch(suppressMessages(suppressWarnings(
    lmer(y ~ factor(run) + (1 | patientcode) + (1 | patientcode:hand), data = d, REML = TRUE))),
    error = function(e) NULL)
  if (is.null(m)) return(c(icc = NA, v_p = NA, v_h = NA, v_r = NA))
  vc <- as.data.frame(VarCorr(m))
  v_p <- vc$vcov[vc$grp == "patientcode"]; v_h <- vc$vcov[vc$grp == "patientcode:hand"]
  v_r <- vc$vcov[vc$grp == "Residual"]
  c(icc = (v_p + v_h) / (v_p + v_h + v_r), v_p = v_p, v_h = v_h, v_r = v_r)
}
icc_one <- function(d0, v) {
  d <- d0 %>% transmute(patientcode, hand, run, analysis_group, y = .data[[v]]) %>%
    filter(is.finite(y)) %>% group_by(patientcode, hand) %>% filter(n() >= 2) %>% ungroup()
  est <- icc_fit(d)
  ids <- unique(d$patientcode); by_id <- split(d, d$patientcode)
  bs <- replicate(B, {
    s <- sample(ids, length(ids), replace = TRUE)
    db <- bind_rows(lapply(seq_along(s), function(i) by_id[[s[i]]] %>% mutate(patientcode = paste0(s[i], "_", i))))
    icc_fit(db)[["icc"]]
  })
  tibble(n_hands = n_distinct(paste(d$patientcode, d$hand)), n_participants = n_distinct(d$patientcode),
         n_runs = nrow(d), icc = est[["icc"]],
         icc_lo = quantile(bs, .025, na.rm = TRUE), icc_hi = quantile(bs, .975, na.rm = TRUE),
         share_between_participant = est[["v_p"]] / (est[["v_p"]] + est[["v_h"]]),
         icc_mean3 = 3 * est[["icc"]] / (1 + 2 * est[["icc"]]),
         sem = sqrt(est[["v_r"]]), mdc95 = 1.96 * sqrt(2) * sqrt(est[["v_r"]]))
}

cat(sprintf("Reliability: B = %d participant bootstraps per estimate\n", B))
t0 <- Sys.time()
icc_res <- list(); comp_res <- list()
for (W in c(90, 30)) for (r in names(rules)) {
  if (W == 30 && r != "primary") next
  d0 <- window_runs(rules[[r]], W)
  comp_res[[paste(W, r)]] <- d0 %>% group_by(analysis_group) %>%
    summarise(hands = n_distinct(paste(patientcode, hand)), participants = n_distinct(patientcode),
              hands_3runs = n_distinct(paste(patientcode, hand)[n_runs == 3]),
              median_interval_days = median(tapply(as.numeric(run_time), paste(patientcode, hand),
                                                   function(x) diff(range(x)) / 86400 / (length(x) - 1))),
              .groups = "drop") %>% mutate(window_days = W, rule = r)
  for (nm in names(vars)) {
    icc_res[[paste(W, r, nm)]] <- icc_one(d0, vars[[nm]]) %>%
      mutate(window_days = W, rule = r, biomarker = nm, .before = 1)
  }
  cat(sprintf("  W = %d, rule = %-11s done (%.1f min)\n", W, r,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
icc_tab <- bind_rows(icc_res); comp_tab <- bind_rows(comp_res)
write_csv(icc_tab, file.path(revdir, "rev03_icc_lmm.csv"))
write_csv(comp_tab, file.path(revdir, "rev03_icc_composition.csv"))

cat("\nComposition of the reliability sample (90 days, primary rule):\n")
print(as.data.frame(comp_tab %>% filter(window_days == 90, rule == "primary")))
cat("\nSingle-run ICC (LMM; participant bootstrap 95% CI) and 3-run mean, 90 days:\n")
print(as.data.frame(icc_tab %>% filter(window_days == 90) %>%
  transmute(rule, biomarker, n = sprintf("%d/%d", n_hands, n_participants),
            icc = sprintf("%.2f (%.2f-%.2f)", icc, icc_lo, icc_hi), mean3 = round(icc_mean3, 2)) %>%
  pivot_wider(names_from = rule, values_from = c(icc, mean3, n))), row.names = FALSE)
cat("\n30-day window (primary rule):\n")
print(as.data.frame(icc_tab %>% filter(window_days == 30) %>%
  transmute(biomarker, n_hands, n_participants, icc = round(icc, 2),
            ci = sprintf("%.2f-%.2f", icc_lo, icc_hi), sem = signif(sem, 3), mdc95 = signif(mdc95, 3))), row.names = FALSE)

# ------------------------------------------------------------- practice -----
prac_vars <- c(MSD = "norm_seq_impairment", `Median RT` = "median_reaction_time_ms",
               MET = "median_drawing_duration_adj", MSI = "MSI",
               `Perseveration index` = "perseveration_index", `MSC-2` = "msc2")
prac_data <- function(W) trials[rules$primary, ] %>% left_join(luria, by = "trial_id") %>%
  mutate(run_time = as.POSIXct(test_date, format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC"),
         group = factor(ifelse(analysis_group %in% c("SP-MS", "PP-MS"), "P-MS", as.character(analysis_group)),
                        levels = c("HD", "RR-MS", "P-MS"))) %>%
  group_by(patientcode, hand) %>% arrange(run_time, .by_group = TRUE) %>%
  mutate(days = as.numeric(difftime(run_time, first(run_time), units = "days"))) %>%
  filter(days <= W) %>% slice_head(n = 10) %>%
  mutate(run = row_number() - 1, n_runs = n(), years = days / 365.25) %>% ungroup()

practice <- function(d, label, with_time = FALSE) {
  keep_groups <- d %>% filter(n_runs >= 3) %>% group_by(group) %>%
    summarise(h = n_distinct(paste(patientcode, hand)), .groups = "drop") %>% filter(h >= 5) %>% pull(group)
  d <- d %>% filter(group %in% keep_groups) %>% mutate(group = droplevels(group))
  map_dfr(names(prac_vars), function(nm) {
    dd <- d %>% mutate(y = .data[[prac_vars[[nm]]]]) %>% filter(is.finite(y))
    f <- if (with_time) y ~ run * group + years + (1 | patientcode/hand) else y ~ run * group + (1 | patientcode/hand)
    m <- suppressMessages(suppressWarnings(lmer(f, data = dd)))
    b <- fixef(m); V <- as.matrix(vcov(m))
    map_dfr(levels(dd$group), function(g) {
      w <- setNames(rep(0, length(b)), names(b)); w["run"] <- 1
      if (g != levels(dd$group)[1]) w[paste0("run:group", g)] <- 1
      est <- sum(w * b); se <- sqrt(as.numeric(t(w) %*% V %*% w))
      base <- mean(dd$y[dd$group == g & dd$run == 0], na.rm = TRUE)
      tibble(analysis = label, outcome = nm, group = g,
             hands = n_distinct(paste(dd$patientcode, dd$hand)[dd$group == g]),
             hands_3plus = n_distinct(paste(dd$patientcode, dd$hand)[dd$group == g & dd$n_runs >= 3]),
             slope_per_run = est, lo = est - 1.96 * se, hi = est + 1.96 * se,
             p = 2 * pnorm(-abs(est / se)), first_run_mean = base,
             pct_of_first_run_per_run = 100 * est / base)
    })
  })
}
prac <- bind_rows(practice(prac_data(90), "first 10 runs within 90 days"),
                  practice(prac_data(Inf), "first 10 runs, any span (+ years since first run)", with_time = TRUE))
write_csv(prac, file.path(revdir, "rev03_practice_effects.csv"))
cat("\nPractice effects (slope per additional run; 95% CI):\n")
print(as.data.frame(prac %>% transmute(analysis = substr(analysis, 1, 28), outcome, group, hands_3plus,
  slope = sprintf("%.3g (%.3g to %.3g)", slope_per_run, lo, hi), p = signif(p, 2),
  pct_per_run = round(pct_of_first_run_per_run, 1))), row.names = FALSE)
cat(sprintf("\nDone in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
