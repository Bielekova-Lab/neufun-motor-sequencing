# =============================================================================
# Motor Sequencing Pipeline (Clean) — Step 06b: Leakage-free composite evaluation
# Severity HD (0) < RR-MS (1) < P-MS (2), proportional-odds logistic regression
#
# Evaluation protocol (replaces the single split with HD replicated):
#   * 500 repeated 70/30 splits at the PARTICIPANT level: both hands of a
#     participant always fall in the same set, and no participant (healthy
#     donors included) is ever in both sets.
#   * Splits are stratified on group x sex x age tertile x NeurEx median.
#   * Model selection (bidirectional stepwise AIC from the six-predictor model)
#     is repeated inside every training set, so its optimism is part of the
#     held-out estimate.
#   * Held-out performance: Harrell's C on the linear predictor, exact and
#     adjacent accuracy, class-wise sensitivity / specificity, calibration.
#   * Comparators: each single biomarker, MSC-2 (MSD + Median RT, refit in each
#     training set), MSC-6, age + sex alone, and age + sex + MSC-2 predictors.
#
# The deployable composite (MSC-2 weights) is the model fitted on all data;
# its performance is the resampled held-out estimate, not a training-set fit.
#
# Input:  rds/ms_first.rds
# Output: rds/ordinal_repeated_splits.rds
#         csv/ordinal_repeated_splits_summary.csv
#         csv/ordinal_selection_frequency.csv
#         csv/ordinal_proportional_odds_test.csv
#         csv/ordinal_oof_scores.csv   (out-of-fold MSC-2 score per patient-hand)
# =============================================================================

source("scripts/pipeline_clean/motorseq_00_setup.R")
library(MASS)      # polr, stepAIC
# ordinal::clm / ordinal::nominal_test are called by namespace: attaching the
# package masks dplyr::slice() for every later step of motorseq_run_all.R.

N_SPLITS <- as.integer(Sys.getenv("MS_N_SPLITS", "500"))

cat("\n", strrep("=", 70), "\n")
cat(sprintf("STEP 06b: REPEATED PARTICIPANT-LEVEL SPLITS (n = %d)\n", N_SPLITS))
cat(strrep("=", 70), "\n\n")

# =============================================================================
# 1. DATA
# =============================================================================
msc6_vars <- c("norm_seq_impairment", "median_reaction_time_ms", "min_reaction_time_ms",
               "median_drawing_duration_adj", "MSI", "SDI")   # RTLa = RT - iSMPT, aliased
msc2_vars <- c("norm_seq_impairment", "median_reaction_time_ms")
single_vars <- bio_vars                                          # incl. RTLa

ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))

d_all <- ms_first %>%
  mutate(severity = case_when(analysis_group == "HD" ~ 0L,
                              analysis_group == "RR-MS" ~ 1L,
                              analysis_group %in% c("SP-MS", "PP-MS") ~ 2L),
         female = as.integer(sex == "Female"),
         age = age_at_test) %>%
  filter(!is.na(severity)) %>%
  filter(if_all(all_of(c(msc6_vars, "age")), ~ !is.na(.x) & is.finite(.x)),
         !is.na(female)) %>%
  mutate(obs_id = paste(patientcode, hand, sep = "|"),
         severity_f = factor(severity, levels = 0:2, ordered = TRUE))

cat(sprintf("  Complete cases: %d patient-hands from %d participants\n",
            nrow(d_all), n_distinct(d_all$patientcode)))
print(table(group = d_all$analysis_group))

# Standardize predictors on the full data so odds ratios are per 1 SD. (A
# fixed linear rescaling does not change any fitted probability, C or
# selection result, so this is not leakage.)
sd_tab <- sapply(c(msc6_vars, "RTLa", "age"), function(v) sd(d_all[[v]], na.rm = TRUE))
mu_tab <- sapply(c(msc6_vars, "RTLa", "age"), function(v) mean(d_all[[v]], na.rm = TRUE))
for (v in names(sd_tab)) d_all[[paste0("z_", v)]] <- (d_all[[v]] - mu_tab[[v]]) / sd_tab[[v]]
z <- function(v) paste0("z_", v)

# =============================================================================
# 2. PARTICIPANT-LEVEL STRATIFICATION
# =============================================================================
neurex_file <- "./input_raw/FM_neuro_06302026.xlsx"
neurex_pt <- read_excel(neurex_file) %>%
  rename_with(~ gsub("patient_CLINICALNEURO::", "", .x)) %>%
  transmute(patientcode = PatientCode, neuro_date = as.Date(Date), neurex_total = NeurEx_Total) %>%
  filter(!is.na(neurex_total))
first_date <- d_all %>% group_by(patientcode) %>%
  summarise(first_test = min(as.Date(test_date)), .groups = "drop")
# NeurEx closest to the participant's first motor sequencing run
neurex_pt <- neurex_pt %>% inner_join(first_date, by = "patientcode") %>%
  group_by(patientcode) %>%
  slice_min(abs(as.numeric(neuro_date - first_test)), n = 1, with_ties = FALSE) %>%
  ungroup() %>% dplyr::select(patientcode, neurex_total)

pt <- d_all %>% group_by(patientcode) %>%
  summarise(severity = first(severity), sex = first(sex), age = first(age), .groups = "drop") %>%
  left_join(neurex_pt, by = "patientcode") %>%
  mutate(age_cat = cut(age, quantile(age, c(0, 1/3, 2/3, 1), na.rm = TRUE),
                       include.lowest = TRUE, labels = c("y", "m", "o")),
         nx_cat = cut(neurex_total, quantile(neurex_total, c(0, .5, 1), na.rm = TRUE),
                      include.lowest = TRUE, labels = c("lo", "hi")),
         strat = factor(paste(severity, ifelse(is.na(sex), "U", sex),
                              ifelse(is.na(age_cat), "U", as.character(age_cat)),
                              ifelse(is.na(nx_cat), "U", as.character(nx_cat)), sep = "_")))

split_participants <- function(seed, prop = 0.7) {
  set.seed(seed)
  tr <- unlist(lapply(split(pt$patientcode, pt$strat), function(ids) {
    if (length(ids) == 0) return(character(0))
    n_tr <- max(1, round(length(ids) * prop))
    if (length(ids) == 1) return(if (runif(1) < prop) ids else character(0))
    sample(ids, n_tr)
  }), use.names = FALSE)
  list(train = tr, test = setdiff(pt$patientcode, tr))
}

# =============================================================================
# 3. HELPERS
# =============================================================================
harrell_c <- function(score, actual) {
  ok <- !is.na(score) & !is.na(actual)
  score <- score[ok]; actual <- actual[ok]
  num <- 0; den <- 0
  for (i in seq_along(actual)) {
    j <- which(actual > actual[i])
    if (!length(j)) next
    den <- den + length(j)
    num <- num + sum(score[j] > score[i]) + 0.5 * sum(score[j] == score[i])
  }
  if (den == 0) NA_real_ else num / den
}

# The data frame is embedded in the call (bquote) so that stepAIC, which
# re-evaluates the call to refit candidate models, can find it.
fit_polr <- function(vars, data) {
  f <- as.formula(paste("severity_f ~", paste(vars, collapse = " + ")))
  tryCatch(suppressWarnings(eval(bquote(polr(.(f), data = .(data), Hess = TRUE)))),
           error = function(e) NULL)
}

lin_pred <- function(fit, data) {
  b <- coef(fit)
  as.numeric(as.matrix(data[, names(b), drop = FALSE]) %*% b)
}

class_metrics <- function(fit, data) {
  pr <- predict(fit, newdata = data, type = "probs")
  pred <- max.col(pr, ties.method = "first") - 1L
  act <- data$severity
  per_class <- sapply(0:2, function(k) c(sens = mean(pred[act == k] == k),
                                         spec = mean(pred[act != k] != k)))
  list(acc = mean(pred == act), adj = mean(abs(pred - act) <= 1),
       sens = per_class["sens", ], spec = per_class["spec", ],
       conf = table(factor(act, 0:2), factor(pred, 0:2)), probs = pr)
}

# =============================================================================
# 4. REPEATED SPLITS
# =============================================================================
cat("\n  Running repeated splits...\n")
t0 <- Sys.time()
oof_rows <- list(); sel_rows <- list(); res_rows <- list(); conf_list <- list()
calib_rows <- list()

for (s in seq_len(N_SPLITS)) {
  sp <- split_participants(1000 + s)
  tr <- d_all %>% filter(patientcode %in% sp$train)
  te <- d_all %>% filter(patientcode %in% sp$test)
  stopifnot(length(intersect(unique(tr$patientcode), unique(te$patientcode))) == 0)
  if (length(unique(tr$severity)) < 3 || length(unique(te$severity)) < 3) next

  # --- MSC-6 and stepwise selection inside the training set ---
  f6 <- fit_polr(z(msc6_vars), tr)
  if (is.null(f6)) next
  fstep <- tryCatch(suppressWarnings(stepAIC(f6, direction = "both", trace = 0)),
                    error = function(e) NULL)
  if (is.null(fstep)) next
  sel <- sub("^z_", "", names(coef(fstep)))
  sel_rows[[s]] <- tibble(split = s, predictor = sel)

  f2   <- fit_polr(z(msc2_vars), tr)
  fas  <- fit_polr(c("z_age", "female"), tr)
  fas2 <- fit_polr(c("z_age", "female", z(msc2_vars)), tr)

  models <- list(MSC6 = f6, Stepwise = fstep, MSC2 = f2,
                 AgeSex = fas, AgeSex_MSC2 = fas2)
  for (nm in names(models)) {
    m <- models[[nm]]
    if (is.null(m)) next
    cm <- class_metrics(m, te)
    lp <- lin_pred(m, te)
    # participant-level C: mean linear predictor of the participant's hands
    lp_pt <- tapply(lp, te$patientcode, mean)
    sev_pt <- tapply(te$severity, te$patientcode, first)
    res_rows[[length(res_rows) + 1]] <- tibble(
      split = s, model = nm, n_pred = length(coef(m)),
      n_test_hands = nrow(te), n_test_participants = n_distinct(te$patientcode),
      c_hand = harrell_c(lp, te$severity),
      c_participant = harrell_c(as.numeric(lp_pt), as.numeric(sev_pt)),
      acc = cm$acc, adj_acc = cm$adj,
      sens_HD = cm$sens[1], sens_RR = cm$sens[2], sens_PMS = cm$sens[3],
      spec_HD = cm$spec[1], spec_RR = cm$spec[2], spec_PMS = cm$spec[3])
    conf_list[[length(conf_list) + 1]] <- as.data.frame(cm$conf) %>%
      setNames(c("actual", "predicted", "n")) %>% mutate(split = s, model = nm)
    if (nm %in% c("MSC2", "Stepwise", "MSC6")) {
      calib_rows[[length(calib_rows) + 1]] <- tibble(
        split = s, model = nm, severity = te$severity,
        p_ge1 = cm$probs[, 2] + cm$probs[, 3], p_ge2 = cm$probs[, 3])
    }
    if (nm == "MSC2") {
      oof_rows[[s]] <- tibble(split = s, obs_id = te$obs_id, lp = lp)
    }
  }

  # --- single biomarkers: no fitting needed, direction fixed (higher = worse) ---
  for (v in single_vars) {
    res_rows[[length(res_rows) + 1]] <- tibble(
      split = s, model = paste0("single:", v), n_pred = 1L,
      n_test_hands = nrow(te), n_test_participants = n_distinct(te$patientcode),
      c_hand = harrell_c(te[[v]], te$severity),
      c_participant = harrell_c(as.numeric(tapply(te[[v]], te$patientcode, mean)),
                                as.numeric(tapply(te$severity, te$patientcode, first))))
  }
  if (s %% 50 == 0) cat(sprintf("    %d / %d splits (%.1f min)\n", s, N_SPLITS,
                                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

res <- bind_rows(res_rows)
sel <- bind_rows(sel_rows)
conf_all <- bind_rows(conf_list)
calib <- bind_rows(calib_rows)
oof <- bind_rows(oof_rows)
n_ok <- n_distinct(res$split)
cat(sprintf("  Completed %d usable splits of %d\n", n_ok, N_SPLITS))
stopifnot(n_ok >= 0.95 * N_SPLITS)

# =============================================================================
# 5. SUMMARIES
# =============================================================================
q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
summary_tab <- res %>%
  group_by(model) %>%
  summarise(n_splits = n(),
            c_hand_lo = q(c_hand, .025), c_hand_hi = q(c_hand, .975),
            c_hand_p10 = q(c_hand, .10), c_hand_p90 = q(c_hand, .90),
            c_participant_lo = q(c_participant, .025), c_participant_hi = q(c_participant, .975),
            acc_lo = q(acc, .025), acc_hi = q(acc, .975),
            across(c(c_hand, c_participant, acc, adj_acc, starts_with("sens_"),
                     starts_with("spec_"), n_test_hands, n_test_participants),
                   ~ median(.x, na.rm = TRUE)),
            .groups = "drop") %>%
  arrange(desc(c_hand))
cat("\n  Held-out performance (median over splits; 95% range):\n")
print(as.data.frame(summary_tab %>%
  transmute(model, c_hand = round(c_hand, 3),
            c_hand_95 = sprintf("%.3f-%.3f", c_hand_lo, c_hand_hi),
            c_participant = round(c_participant, 3),
            acc = round(acc, 3), adj_acc = round(adj_acc, 3))), row.names = FALSE)

# Paired increments (same split): composite vs best single biomarker, and
# MSC-2 over age + sex
paired <- res %>% filter(model %in% c("MSC2", "MSC6", "Stepwise", "AgeSex", "AgeSex_MSC2",
                                      "single:norm_seq_impairment")) %>%
  dplyr::select(split, model, c_hand) %>%
  tidyr::pivot_wider(names_from = model, values_from = c_hand) %>%
  mutate(d_MSC2_vs_MSD = MSC2 - `single:norm_seq_impairment`,
         d_MSC6_vs_MSC2 = MSC6 - MSC2,
         d_MSC2_vs_AgeSex = MSC2 - AgeSex,
         d_AgeSexMSC2_vs_AgeSex = AgeSex_MSC2 - AgeSex)
paired_tab <- paired %>%
  summarise(across(starts_with("d_"),
                   list(median = ~ median(.x, na.rm = TRUE), lo = ~ q(.x, .025),
                        hi = ~ q(.x, .975), pct_pos = ~ 100 * mean(.x > 0, na.rm = TRUE)))) %>%
  tidyr::pivot_longer(everything(), names_to = c("contrast", ".value"),
                      names_pattern = "^(d_.*)_(median|lo|hi|pct_pos)$")
cat("\n  Paired increments in held-out C (hand level):\n")
print(as.data.frame(paired_tab), row.names = FALSE)

# Selection frequency of stepwise AIC inside the training sets
sel_freq <- sel %>% count(predictor, name = "n_selected") %>%
  mutate(pct_selected = round(100 * n_selected / n_ok, 1)) %>%
  arrange(desc(pct_selected))
sel_sets <- sel %>% group_by(split) %>%
  summarise(set = paste(sort(predictor), collapse = " + "), .groups = "drop") %>%
  count(set, sort = TRUE) %>% mutate(pct = round(100 * n / n_ok, 1))
cat("\n  Stepwise selection frequency (per predictor):\n"); print(as.data.frame(sel_freq))
cat("\n  Most frequent selected sets:\n"); print(as.data.frame(head(sel_sets, 6)))

# Pooled held-out confusion matrix (counts summed over splits, shown as row %)
conf_pooled <- conf_all %>% group_by(model, actual, predicted) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  group_by(model, actual) %>% mutate(row_pct = round(100 * n / sum(n), 1)) %>% ungroup()
cat("\n  Pooled held-out confusion (row %), MSC-2:\n")
print(conf_pooled %>% filter(model == "MSC2") %>%
        dplyr::select(actual, predicted, row_pct) %>%
        tidyr::pivot_wider(names_from = predicted, values_from = row_pct))

# Calibration: for each cumulative cut, regress the observed indicator on the
# logit of the held-out predicted probability (intercept 0, slope 1 = ideal)
logit <- function(p) qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
calib_tab <- calib %>%
  group_by(model) %>%
  group_modify(function(df, k) {
    bind_rows(lapply(list(c("ge1", "p_ge1", 1), c("ge2", "p_ge2", 2)), function(cc) {
      y <- as.integer(df$severity >= as.integer(cc[3])); p <- df[[cc[2]]]
      fit_slope <- glm(y ~ logit(p), family = binomial)
      fit_int <- glm(y ~ offset(logit(p)), family = binomial)
      tibble(cut = cc[1], calib_intercept = unname(coef(fit_int)[1]),
             calib_slope = unname(coef(fit_slope)[2]),
             mean_pred = mean(p), obs_rate = mean(y))
    }))
  }) %>% ungroup()
cat("\n  Calibration of held-out probabilities (pooled over splits):\n")
print(as.data.frame(calib_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))

# Calibration curve data (deciles of predicted risk), for the supplement figure
calib_curve <- calib %>%
  tidyr::pivot_longer(c(p_ge1, p_ge2), names_to = "cut", values_to = "p") %>%
  mutate(y = ifelse(cut == "p_ge1", severity >= 1, severity >= 2)) %>%
  group_by(model, cut) %>%
  mutate(bin = dplyr::ntile(p, 10)) %>%
  group_by(model, cut, bin) %>%
  summarise(mean_pred = mean(p), obs = mean(y), n = n(), .groups = "drop")

# =============================================================================
# 6. FINAL (DEPLOYABLE) MODELS ON ALL DATA + PROPORTIONAL-ODDS TEST
# =============================================================================
final_msc6 <- fit_polr(z(msc6_vars), d_all)
final_step <- stepAIC(final_msc6, direction = "both", trace = 0)
final_msc2 <- fit_polr(z(msc2_vars), d_all)
cat("\n  Full-data stepwise selection:", paste(sub("^z_", "", names(coef(final_step))), collapse = " + "), "\n")

coef_tab <- bind_rows(lapply(list(MSC2 = final_msc2, MSC6 = final_msc6, Stepwise = final_step),
                             function(m) {
  s <- coef(summary(m)); s <- s[names(coef(m)), , drop = FALSE]
  tibble(term = sub("^z_", "", rownames(s)), beta_per_sd = s[, "Value"], se = s[, "Std. Error"],
         or_per_sd = exp(s[, "Value"]), or_lo = exp(s[, "Value"] - 1.96 * s[, "Std. Error"]),
         or_hi = exp(s[, "Value"] + 1.96 * s[, "Std. Error"]),
         p = 2 * pnorm(-abs(s[, "t value"])))
}), .id = "model")
# Weights on the raw biomarker scale, for scoring new data:
#   score = sum(beta_per_sd / sd * value)   (constant terms do not affect ranking)
coef_tab <- coef_tab %>% mutate(sd = sd_tab[term], beta_raw = beta_per_sd / sd)
cat("\n  Full-data coefficients (per SD):\n"); print(as.data.frame(coef_tab %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))

# Proportional-odds assumption: likelihood-ratio test of each predictor's
# effect being allowed to differ between the two cumulative logits.
po_test <- bind_rows(lapply(list(MSC2 = msc2_vars, MSC6 = msc6_vars), function(vars) {
  f <- as.formula(paste("severity_f ~", paste(z(vars), collapse = " + ")))
  m <- eval(bquote(ordinal::clm(.(f), data = .(d_all))))   # embedded so nominal_test can refit
  nt <- ordinal::nominal_test(m)
  stopifnot(all(!is.na(nt$LRT[-1])))
  tibble(term = sub("^z_", "", rownames(nt)), df = nt$Df, LRT = nt$LRT,
         p = nt$`Pr(>Chi)`) %>% filter(term != "<none>")
}), .id = "model")
cat("\n  Proportional-odds (nominal) test:\n"); print(as.data.frame(po_test))

# =============================================================================
# 7. OUT-OF-FOLD MSC-2 SCORE PER PATIENT-HAND
# =============================================================================
# Each patient-hand is held out in ~30% of splits; its out-of-fold score is the
# mean linear predictor over those splits, so no correlation that uses it was
# fitted on the same participant.
oof_score <- oof %>% group_by(obs_id) %>%
  summarise(msc2_oof = mean(lp), n_heldout = n(), .groups = "drop") %>%
  left_join(d_all %>% dplyr::select(obs_id, trial_id, patientcode, hand, analysis_group),
            by = "obs_id")
cat(sprintf("\n  Out-of-fold MSC-2 score: %d patient-hands, median held out in %d splits\n",
            nrow(oof_score), median(oof_score$n_heldout)))
oof_score <- oof_score %>%
  left_join(d_all %>% transmute(obs_id, msc2_full = lin_pred(final_msc2, d_all)), by = "obs_id")
cat(sprintf("  Spearman rho, out-of-fold vs full-data MSC-2: %.3f\n",
            cor(oof_score$msc2_oof, oof_score$msc2_full, method = "spearman")))

# =============================================================================
# 8. SAVE
# =============================================================================
saveRDS(list(n_splits = n_ok, per_split = res, summary = summary_tab, paired = paired_tab,
             selection = sel_freq, selection_sets = sel_sets, confusion = conf_pooled,
             calibration = calib_tab, calibration_curve = calib_curve,
             final_models = list(MSC2 = final_msc2, MSC6 = final_msc6, Stepwise = final_step),
             coefficients = coef_tab, scaling = list(mean = mu_tab, sd = sd_tab),
             po_test = po_test, oof = oof_score),
        file.path(rdsdir, "ordinal_repeated_splits.rds"))
write_csv(summary_tab, file.path(csvdir, "ordinal_repeated_splits_summary.csv"))
write_csv(paired_tab, file.path(csvdir, "ordinal_repeated_splits_paired.csv"))
write_csv(bind_rows(sel_freq %>% mutate(level = "predictor"),
                    sel_sets %>% rename(predictor = set, n_selected = n, pct_selected = pct) %>%
                      mutate(level = "set")),
          file.path(csvdir, "ordinal_selection_frequency.csv"))
write_csv(po_test, file.path(csvdir, "ordinal_proportional_odds_test.csv"))
write_csv(calib_tab, file.path(csvdir, "ordinal_calibration.csv"))
write_csv(conf_pooled, file.path(csvdir, "ordinal_confusion_pooled.csv"))
write_csv(coef_tab, file.path(csvdir, "ordinal_final_coefficients.csv"))
write_csv(oof_score, file.path(csvdir, "ordinal_oof_scores.csv"))
cat("  Saved: rds/ordinal_repeated_splits.rds + csv/ordinal_*.csv\n")
cat("\nSTEP 06b COMPLETE\n")
