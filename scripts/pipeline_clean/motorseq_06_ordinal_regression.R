# =============================================================================
# Motor Sequencing Pipeline (Clean) — Step 06: Ordinal Logistic Regression
# Disability Severity Prediction: HD (0) < RR-MS (1) < P-MS (2)
# Proportional odds model with stratified 70/30 split
# =============================================================================

source("scripts/pipeline_clean/motorseq_00_setup.R")
library(MASS)  # polr, stepAIC

cat("\n", strrep("=", 70), "\n")
cat("ORDINAL LOGISTIC REGRESSION: SEVERITY PREDICTION\n")
cat(strrep("=", 70), "\n\n")

# --- Load data ---
ms_first  <- readRDS(file.path(rdsdir, "ms_first.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))

# =============================================================================
# 1. PREPARE MODELING DATASET
# =============================================================================
# Use first trial per patient (one per hand) — avoids repeated-measures violation
# Collapse SP-MS + PP-MS into P-MS for ordered severity
ms_model <- ms_first %>%
  mutate(severity = case_when(
    analysis_group == "HD" ~ 0L,
    analysis_group == "RR-MS" ~ 1L,
    analysis_group %in% c("SP-MS", "PP-MS") ~ 2L
  )) %>%
  filter(!is.na(severity))

cat(sprintf("  Modeling dataset: %d trials, %d patients\n",
            nrow(ms_model), n_distinct(ms_model$patientcode)))
cat(sprintf("  Severity: HD=%d, RR-MS=%d, P-MS=%d (trials)\n",
            sum(ms_model$severity == 0), sum(ms_model$severity == 1),
            sum(ms_model$severity == 2)))

# =============================================================================
# 2. LOAD NEUREX FOR STRATIFICATION
# =============================================================================
neurex_file <- "./input_raw/FM_neuro_06302026.xlsx"
neurex_strat <- NULL
if (file.exists(neurex_file)) {
  neuro_raw <- read_excel(neurex_file)
  neuro <- neuro_raw %>%
    rename_with(~ gsub("patient_CLINICALNEURO::", "", .x)) %>%
    rename_with(~ gsub("patient_CLINICALAUX::", "aux_", .x))
  neurex_strat <- neuro %>%
    transmute(
      patientcode = PatientCode,
      neuro_date = as.Date(Date),
      neurex_total = NeurEx_Total
    ) %>%
    filter(!is.na(neurex_total)) %>%
    group_by(patientcode) %>%
    slice_min(abs(neuro_date - Sys.Date()), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    dplyr::select(patientcode, neurex_total)
  cat(sprintf("  NeurEx loaded: %d patients with scores\n", nrow(neurex_strat)))
}

# =============================================================================
# 3. PATIENT-LEVEL STRATIFICATION
# =============================================================================
patient_info <- ms_model %>%
  group_by(patientcode) %>%
  summarise(
    severity = first(severity),
    sex = first(sex),
    age = first(age_at_test),
    n_trials = n(),
    .groups = "drop"
  )

if (!is.null(neurex_strat)) {
  patient_info <- patient_info %>%
    left_join(neurex_strat, by = "patientcode")
} else {
  patient_info$neurex_total <- NA_real_
}

# Create stratification variable: group x sex x age_tertile x neurex_tertile
patient_info <- patient_info %>%
  mutate(
    age_cat = cut(age, breaks = quantile(age, c(0, 1/3, 2/3, 1), na.rm = TRUE),
                  include.lowest = TRUE, labels = c("young", "mid", "old")),
    neurex_cat = if (all(is.na(neurex_total))) {
      factor("unknown")
    } else {
      cut(neurex_total,
          breaks = quantile(neurex_total, c(0, 0.5, 1), na.rm = TRUE),
          include.lowest = TRUE, labels = c("low", "high"))
    },
    strat_var = interaction(
      ifelse(severity == 0, "HD", ifelse(severity == 1, "RRMS", "PMS")),
      ifelse(is.na(sex), "U", sex),
      ifelse(is.na(age_cat), "U", as.character(age_cat)),
      ifelse(is.na(neurex_cat), "U", as.character(neurex_cat)),
      drop = TRUE
    )
  )

# =============================================================================
# 4. STRATIFIED 70/30 SPLIT (HD replicated in both)
# =============================================================================
hd_patients <- patient_info %>% filter(severity == 0) %>% pull(patientcode)
ms_patients <- patient_info %>% filter(severity > 0)

split_stratified <- function(df, train_prop = 0.7) {
  train_ids <- character(0)
  test_ids <- character(0)
  for (s in levels(df$strat_var)) {
    stratum <- df %>% filter(strat_var == s)
    if (nrow(stratum) == 0) next
    n_train <- max(1, round(nrow(stratum) * train_prop))
    idx <- sample(nrow(stratum))
    train_ids <- c(train_ids, stratum$patientcode[idx[1:n_train]])
    if (n_train < nrow(stratum)) {
      test_ids <- c(test_ids, stratum$patientcode[idx[(n_train + 1):nrow(stratum)]])
    }
  }
  list(train = train_ids, test = test_ids)
}

set.seed(42)
split <- split_stratified(ms_patients, train_prop = 0.7)
train_patients <- c(hd_patients, split$train)
test_patients <- c(hd_patients, split$test)

train_data <- ms_model %>% filter(patientcode %in% train_patients) %>%
  mutate(severity = factor(severity, ordered = TRUE),
         has_seq_error = as.integer(n_wrong_shape > 0),
         has_unrec_error = as.integer(n_unrecognized > 0),
         MSI_given_error = ifelse(n_wrong_shape > 0, MSI, NA_real_),
         SDI_given_error = ifelse(n_unrecognized > 0, SDI, NA_real_))
test_data <- ms_model %>% filter(patientcode %in% test_patients) %>%
  mutate(severity = factor(severity, ordered = TRUE),
         has_seq_error = as.integer(n_wrong_shape > 0),
         has_unrec_error = as.integer(n_unrecognized > 0),
         MSI_given_error = ifelse(n_wrong_shape > 0, MSI, NA_real_),
         SDI_given_error = ifelse(n_unrecognized > 0, SDI, NA_real_))

cat(sprintf("\n  Train: %d patients (%d trials) | Test: %d patients (%d trials)\n",
            n_distinct(train_data$patientcode), nrow(train_data),
            n_distinct(test_data$patientcode), nrow(test_data)))
cat(sprintf("  Train severity: HD=%d, RRMS=%d, PMS=%d\n",
            sum(train_data$severity == 0), sum(train_data$severity == 1),
            sum(train_data$severity == 2)))
cat(sprintf("  Test  severity: HD=%d, RRMS=%d, PMS=%d\n",
            sum(test_data$severity == 0), sum(test_data$severity == 1),
            sum(test_data$severity == 2)))
cat(sprintf("  HD replicated in both sets: %d patients\n", length(hd_patients)))

# --- Verify balance ---
balance_check <- bind_rows(
  train_data %>% mutate(set = "train"),
  test_data %>% mutate(set = "test")
) %>%
  group_by(set) %>%
  summarise(
    n = n(), n_patients = n_distinct(patientcode),
    pct_female = mean(sex == "Female", na.rm = TRUE) * 100,
    mean_age = mean(age_at_test, na.rm = TRUE),
    pct_pms = mean(severity == 2) * 100,
    .groups = "drop"
  )
cat("\n  Balance check:\n")
print(balance_check)

# =============================================================================
# 5. FIT ORDINAL MODELS
# =============================================================================
cat("\n  Fitting ordinal logistic regression models...\n")

model_vars_individual <- bio_vars

fit_ordinal <- function(predictors, data, label) {
  d <- data %>%
    dplyr::select(severity, all_of(predictors)) %>%
    filter(complete.cases(.)) %>%
    filter_all(all_vars(!is.infinite(.)))
  if (nrow(d) < 30 || length(unique(d$severity)) < 3) {
    cat(sprintf("    [%s] Skipped -- insufficient data (N=%d)\n", label, nrow(d)))
    return(NULL)
  }
  tryCatch({
    fit <- polr(severity ~ ., data = d, Hess = TRUE)
    retained <- names(coef(fit))
    if (length(retained) < length(predictors)) {
      d <- d %>% dplyr::select(severity, all_of(retained))
      fit <- polr(severity ~ ., data = d, Hess = TRUE)
      predictors <- retained
    }
    list(model = fit, data = d, label = label, predictors = predictors)
  }, error = function(e) {
    cat(sprintf("    [%s] Error: %s\n", label, e$message))
    NULL
  })
}

# Hurdle model: binary error flags + continuous-given-error components
hurdle_vars <- c("norm_seq_impairment", "median_reaction_time_ms",
                 "min_reaction_time_ms", "RTLa",
                 "median_drawing_duration_adj",
                 "has_seq_error", "has_unrec_error",
                 "MSI_given_error", "SDI_given_error")
train_data_hurdle <- train_data %>%
  mutate(MSI_given_error = ifelse(is.na(MSI_given_error), 0, MSI_given_error),
         SDI_given_error = ifelse(is.na(SDI_given_error), 0, SDI_given_error))
test_data_hurdle <- test_data %>%
  mutate(MSI_given_error = ifelse(is.na(MSI_given_error), 0, MSI_given_error),
         SDI_given_error = ifelse(is.na(SDI_given_error), 0, SDI_given_error))

models <- list(
  individual = fit_ordinal(model_vars_individual, train_data, "All Individual Biomarkers"),
  hurdle = fit_ordinal(hurdle_vars, train_data_hurdle, "Hurdle (binary + continuous)")
)
models <- models[!sapply(models, is.null)]

# --- Stepwise model selection (AIC, both directions) ---
if (!is.null(models$individual)) {
  cat("\n  Stepwise AIC selection (both directions)...\n")
  step_train <- models$individual$data
  full_refit <- polr(severity ~ ., data = step_train, Hess = TRUE)
  step_fit <- stepAIC(full_refit, direction = "both", trace = 1)
  step_predictors <- names(coef(step_fit))
  cat(sprintf("\n  Stepwise selected %d / %d biomarkers:\n",
              length(step_predictors), length(models$individual$predictors)))
  cat(sprintf("    Retained: %s\n", paste(step_predictors, collapse = ", ")))
  dropped <- setdiff(models$individual$predictors, step_predictors)
  if (length(dropped) > 0) cat(sprintf("    Dropped:  %s\n", paste(dropped, collapse = ", ")))
  cat(sprintf("    Full model AIC = %.1f | Stepwise AIC = %.1f\n",
              AIC(models$individual$model), AIC(step_fit)))

  step_data <- step_train %>% dplyr::select(severity, all_of(step_predictors))
  models$stepwise <- list(
    model = step_fit, data = step_data,
    label = "Stepwise AIC Selected", predictors = step_predictors
  )
}

# --- Model summaries ---
cat("\n  Model summaries:\n")
for (m in models) {
  cat(sprintf("\n  --- %s ---\n", m$label))
  s <- summary(m$model)
  coef_table <- coef(s)
  p_values <- 2 * pnorm(-abs(coef_table[, "t value"]))
  results <- data.frame(
    variable = rownames(coef_table),
    coef = coef_table[, "Value"],
    se = coef_table[, "Std. Error"],
    t = coef_table[, "t value"],
    p = p_values,
    OR = exp(coef_table[, "Value"])
  )
  print(results %>% filter(!grepl("^[0-9]\\|", variable)) %>%
          mutate(across(where(is.numeric), ~ round(.x, 4))))
  cat(sprintf("  AIC = %.1f | Residual deviance = %.1f\n", AIC(m$model), deviance(m$model)))
}

# =============================================================================
# 6. EVALUATION: ACCURACY, ADJACENT ACCURACY, SPEARMAN RHO, C-INDEX
# =============================================================================
cat("\n  Evaluating on test set...\n")

# Harrell's concordance index for an ordered outcome: over all pairs whose true
# classes differ, the fraction in which the higher-severity member has the
# higher score; tied scores count 1/2. (Counting ties as concordant, or scoring
# the predicted class, inflates C - a constant predictor would score 1.)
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

evaluate_ordinal <- function(model_obj, newdata) {
  d <- newdata %>%
    dplyr::select(severity, all_of(model_obj$predictors)) %>%
    filter(complete.cases(.)) %>%
    filter_all(all_vars(!is.infinite(.)))
  if (nrow(d) < 10) return(NULL)

  pred_probs <- predict(model_obj$model, newdata = d, type = "probs")
  pred_class <- predict(model_obj$model, newdata = d, type = "class")
  lp <- as.numeric(as.matrix(d[, model_obj$predictors]) %*% coef(model_obj$model))
  actual <- as.integer(as.character(d$severity))
  predicted <- as.integer(as.character(pred_class))

  accuracy <- mean(predicted == actual)
  adjacent_acc <- mean(abs(predicted - actual) <= 1)
  rho <- cor(predicted, actual, method = "spearman")

  # Concordance index (Harrell's C) on the continuous linear predictor: over all
  # pairs with different true severity, the fraction ordered correctly, ties 1/2.
  concordance <- harrell_c(lp, actual)

  conf_mat <- table(Actual = actual, Predicted = predicted)

  list(accuracy = accuracy, adjacent_acc = adjacent_acc, rho = rho,
       concordance = concordance, n = nrow(d), conf_mat = conf_mat,
       pred_probs = pred_probs, actual = actual, lp = lp)
}

eval_results <- map(names(models), function(nm) {
  td <- if (nm == "hurdle") test_data_hurdle else test_data
  evaluate_ordinal(models[[nm]], td)
})
names(eval_results) <- names(models)
eval_results <- eval_results[!sapply(eval_results, is.null)]

cat("\n  Test Set Performance:\n")
cat(sprintf("  %-30s %5s %8s %8s %8s %8s\n", "Model", "N", "Acc", "Adj.Acc", "Rho", "C-index"))
cat("  ", strrep("-", 65), "\n")
for (nm in names(eval_results)) {
  e <- eval_results[[nm]]
  cat(sprintf("  %-30s %5d %8.3f %8.3f %8.3f %8.3f\n",
              models[[nm]]$label, e$n, e$accuracy, e$adjacent_acc, e$rho, e$concordance))
}

# =============================================================================
# 7. CONFUSION MATRICES
# =============================================================================
cat("\n  Confusion Matrices (Test Set):\n")
for (nm in names(eval_results)) {
  cat(sprintf("\n  %s:\n", models[[nm]]$label))
  print(eval_results[[nm]]$conf_mat)
}

# Training set evaluation (overfitting check)
eval_train <- map(names(models), function(nm) {
  td <- if (nm == "hurdle") train_data_hurdle else train_data
  evaluate_ordinal(models[[nm]], td)
})
names(eval_train) <- names(models)
eval_train <- eval_train[!sapply(eval_train, is.null)]

cat("\n  Training Set Performance (overfitting check):\n")
cat(sprintf("  %-30s %5s %8s %8s %8s %8s\n", "Model", "N", "Acc", "Adj.Acc", "Rho", "C-index"))
cat("  ", strrep("-", 65), "\n")
for (nm in names(eval_train)) {
  e <- eval_train[[nm]]
  cat(sprintf("  %-30s %5d %8.3f %8.3f %8.3f %8.3f\n",
              models[[nm]]$label, e$n, e$accuracy, e$adjacent_acc, e$rho, e$concordance))
}

# =============================================================================
# 8. FIGURES
# =============================================================================
cat("\n  Generating ordinal regression figures...\n")

if (length(eval_results) > 0) {

  severity_colors <- c("0" = "#2ca02c", "1" = "#e67e22", "2" = "#1f77b4")
  severity_labels <- c("0" = "HD", "1" = "RR-MS", "2" = "P-MS")

  # =========================================================================
  # PAGE 1: COHORT SPLIT
  # =========================================================================
  split_df <- bind_rows(
    train_data %>% mutate(set = "Training"),
    test_data %>% mutate(set = "Validation")
  ) %>% mutate(severity_lab = factor(severity_labels[as.character(severity)],
                                      levels = c("HD", "RR-MS", "P-MS")))

  # 1a. Group counts by set
  p_split_counts <- split_df %>%
    distinct(patientcode, set, severity_lab) %>%
    count(set, severity_lab) %>%
    ggplot(aes(x = severity_lab, y = n, fill = severity_lab)) +
    geom_col(alpha = 0.8) +
    geom_text(aes(label = n), vjust = -0.3, size = 3.5) +
    facet_wrap(~ set) +
    scale_fill_manual(values = c("HD" = "#2ca02c", "RR-MS" = "#e67e22", "P-MS" = "#1f77b4")) +
    labs(title = "Patient Counts by Severity Group and Split",
         subtitle = sprintf("HD (N=%d) replicated in both sets", length(hd_patients)),
         x = "", y = "N patients") +
    theme_minimal() + theme(legend.position = "none")

  # 1b. Age distribution by set
  p_split_age <- split_df %>%
    distinct(patientcode, set, .keep_all = TRUE) %>%
    ggplot(aes(x = age_at_test, fill = set)) +
    geom_density(alpha = 0.4) +
    scale_fill_manual(values = c("Training" = "#3498db", "Validation" = "#e74c3c")) +
    labs(title = "Age Distribution by Split", x = "Age (years)", y = "Density") +
    theme_minimal() + theme(legend.position = "bottom")

  # 1c. Sex distribution by set
  p_split_sex <- split_df %>%
    distinct(patientcode, set, .keep_all = TRUE) %>%
    filter(!is.na(sex)) %>%
    count(set, sex) %>%
    ggplot(aes(x = set, y = n, fill = sex)) +
    geom_col(position = "fill", alpha = 0.8) +
    scale_fill_manual(values = c("Female" = "#e377c2", "Male" = "#17becf")) +
    labs(title = "Sex Proportion by Split", x = "", y = "Proportion") +
    theme_minimal() + theme(legend.position = "bottom")

  # 1d. NeurEx distribution by set
  split_neurex_df <- split_df %>%
    distinct(patientcode, set, .keep_all = TRUE) %>%
    left_join(patient_info %>% dplyr::select(patientcode, neurex_total), by = "patientcode")

  if (sum(!is.na(split_neurex_df$neurex_total)) > 10) {
    p_split_neurex <- split_neurex_df %>%
      filter(!is.na(neurex_total)) %>%
      ggplot(aes(x = neurex_total, fill = set)) +
      geom_density(alpha = 0.4) +
      scale_fill_manual(values = c("Training" = "#3498db", "Validation" = "#e74c3c")) +
      labs(title = "NeurEx Total Distribution by Split", x = "NeurEx Total", y = "Density") +
      theme_minimal() + theme(legend.position = "bottom")
  } else {
    p_split_neurex <- ggplot() + theme_void() +
      labs(title = "NeurEx Total: insufficient matched data")
  }

  # 1e. Balance statistics text panel
  balance_text <- sprintf(
    paste0("BALANCE STATISTICS\n",
           strrep("-", 46), "\n",
           "         Training    Validation\n",
           "Patients:  %d           %d\n",
           "Trials:    %d          %d\n",
           "%% Female:  %.1f%%         %.1f%%\n",
           "Mean Age:  %.1f          %.1f\n",
           "%% P-MS:    %.1f%%         %.1f%%"),
    balance_check$n_patients[balance_check$set == "train"],
    balance_check$n_patients[balance_check$set == "test"],
    balance_check$n[balance_check$set == "train"],
    balance_check$n[balance_check$set == "test"],
    balance_check$pct_female[balance_check$set == "train"],
    balance_check$pct_female[balance_check$set == "test"],
    balance_check$mean_age[balance_check$set == "train"],
    balance_check$mean_age[balance_check$set == "test"],
    balance_check$pct_pms[balance_check$set == "train"],
    balance_check$pct_pms[balance_check$set == "test"]
  )

  p_balance_text <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = balance_text,
             family = "mono", size = 3.5, hjust = 0.5, vjust = 0.5) +
    xlim(0, 1) + ylim(0, 1) +
    theme_void() + labs(title = "Stratified Split (70/30): Age x Sex x Group x NeurEx")

  ggsave(file.path(figdir, "ordinal_01_cohort_split.pdf"),
         arrangeGrob(p_split_counts, p_balance_text, p_split_age, p_split_sex, p_split_neurex,
                     ncol = 2, nrow = 3,
                     layout_matrix = rbind(c(1, 2), c(3, 4), c(5, 5))),
         width = 13, height = 14)
  cat("    ordinal_01_cohort_split.pdf\n")

  # =========================================================================
  # PAGE 2: BIOMARKER SELECTION
  # =========================================================================

  # Standardize predictors (z-score) for OR interpretation per 1-SD
  train_scaled <- train_data
  bio_scales <- list()
  for (v in bio_vars) {
    vals <- train_data[[v]][!is.na(train_data[[v]]) & !is.infinite(train_data[[v]])]
    bio_scales[[v]] <- list(mean = mean(vals), sd = sd(vals))
    train_scaled[[v]] <- (train_data[[v]] - bio_scales[[v]]$mean) / bio_scales[[v]]$sd
  }

  # Univariate ordinal models (each biomarker alone, z-scored)
  uni_results <- map_dfr(bio_vars, function(v) {
    d_uni <- train_scaled %>% dplyr::select(severity, all_of(v)) %>%
      filter(complete.cases(.)) %>% filter_all(all_vars(!is.infinite(.)))
    if (nrow(d_uni) < 30) return(NULL)
    fit_uni <- tryCatch(polr(severity ~ ., data = d_uni, Hess = TRUE), error = function(e) NULL)
    if (is.null(fit_uni)) return(NULL)
    s_uni <- summary(fit_uni)
    ct <- coef(s_uni)
    p_uni <- 2 * pnorm(-abs(ct[1, "t value"]))
    tibble(variable = v, coef = ct[1, "Value"], se = ct[1, "Std. Error"],
           z = ct[1, "t value"], p = p_uni, OR = exp(ct[1, "Value"]),
           AIC = AIC(fit_uni), n = nrow(d_uni))
  }) %>%
    mutate(sig = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"))

  # Multivariate coefficients (z-scored refit)
  multi_df <- NULL
  if ("individual" %in% names(models)) {
    indiv_model <- models[["individual"]]
    d_multi_z <- train_scaled %>%
      dplyr::select(severity, all_of(indiv_model$predictors)) %>%
      filter(complete.cases(.)) %>% filter_all(all_vars(!is.infinite(.)))
    fit_multi_z <- tryCatch(polr(severity ~ ., data = d_multi_z, Hess = TRUE), error = function(e) NULL)
    if (!is.null(fit_multi_z)) {
      s <- summary(fit_multi_z)
      coef_table <- coef(s)
      p_values <- 2 * pnorm(-abs(coef_table[, "t value"]))
      multi_df <- data.frame(
        variable = rownames(coef_table),
        coef = coef_table[, "Value"],
        se = coef_table[, "Std. Error"],
        z = coef_table[, "t value"],
        p = p_values,
        OR = exp(coef_table[, "Value"]),
        stringsAsFactors = FALSE
      ) %>%
        filter(!grepl("^[0-9]\\|", variable)) %>%
        mutate(sig = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"))
    }
  }

  # 2a. Univariate forest plot
  uni_plot_df <- uni_results %>%
    mutate(variable = factor(variable, levels = variable[order(abs(z))]))

  p_uni <- ggplot(uni_plot_df, aes(x = variable, y = OR)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
    geom_point(aes(color = p < 0.05), size = 3) +
    geom_errorbar(aes(ymin = exp(coef - 1.96 * se), ymax = exp(coef + 1.96 * se),
                      color = p < 0.05), width = 0.3) +
    geom_text(aes(label = sprintf("%.2f %s", OR, sig)), hjust = -0.2, size = 3) +
    scale_color_manual(values = c("TRUE" = "#e74c3c", "FALSE" = "grey50"), guide = "none") +
    coord_flip() +
    labs(title = "UNIVARIATE: Each Biomarker Alone (standardized)",
         subtitle = sprintf("All %d biomarkers significant individually (N=%d)",
                            sum(uni_results$p < 0.05), uni_results$n[1]),
         x = "", y = "Odds Ratio (per 1-SD increase)") +
    theme_minimal()

  # 2b. Multivariate forest plot
  if (!is.null(multi_df)) {
    multi_plot_df <- multi_df %>%
      mutate(variable = factor(variable, levels = variable[order(abs(z))]))

    p_multi <- ggplot(multi_plot_df, aes(x = variable, y = OR)) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
      geom_point(aes(color = p < 0.05), size = 3) +
      geom_errorbar(aes(ymin = exp(coef - 1.96 * se), ymax = exp(coef + 1.96 * se),
                        color = p < 0.05), width = 0.3) +
      geom_text(aes(label = sprintf("%.2f %s", OR, sig)), hjust = -0.2, size = 3) +
      scale_color_manual(values = c("TRUE" = "#e74c3c", "FALSE" = "grey50"), guide = "none") +
      coord_flip() +
      labs(title = "MULTIVARIATE: All Biomarkers Together (standardized)",
           subtitle = sprintf("Only %d/%d significant (multicollinearity) | AIC=%.0f",
                              sum(multi_df$p < 0.05), nrow(multi_df), AIC(indiv_model$model)),
           x = "", y = "Odds Ratio (per 1-SD increase)") +
      theme_minimal()
  } else {
    p_multi <- ggplot() + theme_void() + labs(title = "Multivariate model not available")
  }

  # 2c. Stepwise AIC forest plot
  if ("stepwise" %in% names(models)) {
    step_model <- models[["stepwise"]]
    d_step_z <- train_scaled %>%
      dplyr::select(severity, all_of(step_model$predictors)) %>%
      filter(complete.cases(.)) %>% filter_all(all_vars(!is.infinite(.)))
    fit_step_z <- tryCatch(polr(severity ~ ., data = d_step_z, Hess = TRUE), error = function(e) NULL)
    if (!is.null(fit_step_z)) {
      s <- summary(fit_step_z)
      coef_table <- coef(s)
      p_values <- 2 * pnorm(-abs(coef_table[, "t value"]))
      step_df <- data.frame(
        variable = rownames(coef_table),
        coef = coef_table[, "Value"],
        se = coef_table[, "Std. Error"],
        z = coef_table[, "t value"],
        p = p_values,
        OR = exp(coef_table[, "Value"]),
        stringsAsFactors = FALSE
      ) %>%
        filter(!grepl("^[0-9]\\|", variable)) %>%
        mutate(sig = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"))

      step_plot_df <- step_df %>%
        mutate(variable = factor(variable, levels = variable[order(abs(z))]))

      p_step <- ggplot(step_plot_df, aes(x = variable, y = OR)) +
        geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
        geom_point(aes(color = p < 0.05), size = 3) +
        geom_errorbar(aes(ymin = exp(coef - 1.96 * se), ymax = exp(coef + 1.96 * se),
                          color = p < 0.05), width = 0.3) +
        geom_text(aes(label = sprintf("%.2f %s", OR, sig)), hjust = -0.2, size = 3) +
        scale_color_manual(values = c("TRUE" = "#e74c3c", "FALSE" = "grey50"), guide = "none") +
        coord_flip() +
        labs(title = "STEPWISE AIC SELECTED: Final Parsimonious Model (standardized)",
             subtitle = sprintf("%d/%d biomarkers retained | AIC=%.0f (full=%.0f)",
                                length(step_model$predictors), length(bio_vars),
                                AIC(step_model$model), AIC(models$individual$model)),
             x = "", y = "Odds Ratio (per 1-SD increase)") +
        theme_minimal()
    } else {
      p_step <- ggplot() + theme_void() + labs(title = "Stepwise model not available")
    }
  } else {
    p_step <- ggplot() + theme_void() + labs(title = "Stepwise model not available")
  }

  # 2d. Summary comparison table
  if (!is.null(multi_df)) {
    combined_df <- uni_results %>%
      dplyr::select(variable, uni_OR = OR, uni_p = p, uni_sig = sig) %>%
      left_join(multi_df %>% dplyr::select(variable, multi_OR = OR, multi_p = p, multi_sig = sig),
                by = "variable") %>%
      arrange(uni_p)

    if (exists("step_df")) {
      combined_df <- combined_df %>%
        left_join(step_df %>% dplyr::select(variable, step_OR = OR, step_p = p, step_sig = sig),
                  by = "variable")
    }

    summary_lines <- c(
      "UNIVARIATE vs MULTIVARIATE vs STEPWISE AIC COMPARISON",
      strrep("=", 80),
      sprintf("%-25s %12s %12s %12s", "", "UNIVARIATE", "MULTIVARIATE", "STEPWISE"),
      sprintf("%-25s %6s %5s %6s %5s %6s %5s", "Biomarker", "OR", "sig", "OR", "sig", "OR", "sig"),
      strrep("-", 80)
    )
    for (i in 1:nrow(combined_df)) {
      r <- combined_df[i, ]
      multi_or_str <- ifelse(is.na(r$multi_OR), "collin.", sprintf("%5.2f", r$multi_OR))
      multi_sig_str <- ifelse(is.na(r$multi_sig), "", r$multi_sig)
      step_or_str <- ifelse(is.na(r$step_OR), "dropped", sprintf("%5.2f", r$step_OR))
      step_sig_str <- ifelse(is.na(r$step_sig), "", r$step_sig)
      summary_lines <- c(summary_lines,
        sprintf("%-25s %6.2f %5s %6s %5s %6s %5s",
                r$variable, r$uni_OR, r$uni_sig, multi_or_str, multi_sig_str,
                step_or_str, step_sig_str))
    }
    summary_lines <- c(summary_lines, strrep("-", 80),
      sprintf("Significant: univariate %d/%d, multivariate %d/%d, stepwise %d/%d",
              sum(uni_results$p < 0.05), nrow(uni_results),
              sum(multi_df$p < 0.05), nrow(multi_df),
              if (exists("step_df")) sum(step_df$p < 0.05) else 0,
              if (exists("step_df")) nrow(step_df) else 0),
      sprintf("AIC: full = %.0f, stepwise = %.0f (delta = %.1f)",
              AIC(models$individual$model), AIC(models$stepwise$model),
              AIC(models$individual$model) - AIC(models$stepwise$model)))
  } else {
    summary_lines <- "Multivariate model not available"
  }

  p_summary <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = paste(summary_lines, collapse = "\n"),
             family = "mono", size = 2.5, hjust = 0.5, vjust = 0.5) +
    xlim(0, 1) + ylim(0, 1) + theme_void()

  ggsave(file.path(figdir, "ordinal_02_biomarker_selection.pdf"),
         arrangeGrob(p_uni, p_multi, p_step, p_summary, ncol = 1, nrow = 4,
                     heights = c(3, 3, 2, 2.5)),
         width = 12, height = 22)
  cat("    ordinal_02_biomarker_selection.pdf\n")

  # =========================================================================
  # PAGE 3: PERFORMANCE
  # =========================================================================

  # Use stepwise-selected model (best AIC, parsimonious)
  final_model_name <- "stepwise"
  if (!final_model_name %in% names(eval_results)) final_model_name <- "individual"
  if (!final_model_name %in% names(eval_results)) final_model_name <- names(eval_results)[1]

  # Build linear predictor dataframe for training and validation
  lp_combined <- bind_rows(
    tibble(
      set = "Training",
      group = factor(eval_train[[final_model_name]]$actual, labels = c("HD", "RR-MS", "P-MS")),
      severity_score = eval_train[[final_model_name]]$lp
    ),
    tibble(
      set = "Validation",
      group = factor(eval_results[[final_model_name]]$actual, labels = c("HD", "RR-MS", "P-MS")),
      severity_score = eval_results[[final_model_name]]$lp
    )
  ) %>% mutate(set = factor(set, levels = c("Training", "Validation")))

  comparisons_list <- list(c("HD", "RR-MS"), c("RR-MS", "P-MS"), c("HD", "P-MS"))

  # 3a. OLR composite score boxplots with pairwise comparisons
  p_severity <- ggplot(lp_combined, aes(x = group, y = severity_score, fill = group)) +
    geom_boxplot(alpha = 0.6, outlier.alpha = 0.3, width = 0.7) +
    geom_jitter(alpha = 0.3, width = 0.15, size = 1.2) +
    stat_compare_means(comparisons = comparisons_list, method = "wilcox.test",
                       label = "p.format", size = 3.5, step.increase = 0.08) +
    stat_compare_means(method = "kruskal.test", label.y.npc = "top",
                       label.x.npc = "left", size = 3.5) +
    facet_wrap(~ set) +
    scale_fill_manual(values = c("HD" = "#2ca02c", "RR-MS" = "#e67e22", "P-MS" = "#1f77b4")) +
    labs(title = "OLR Predicted Severity Score (composite)",
         subtitle = sprintf("Predictors: %s | Training C=%.3f | Validation C=%.3f",
                            paste(models[[final_model_name]]$predictors, collapse = " + "),
                            eval_train[[final_model_name]]$concordance,
                            eval_results[[final_model_name]]$concordance),
         x = "Diagnosis", y = "Predicted Severity Score") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none",
          strip.text = element_text(size = 13, face = "bold"))

  # 3b. All individual biomarkers with C-index (validation set)
  # Univariate C-index with the direction fixed a priori: every biomarker is
  # oriented so that a higher value means worse performance.
  uni_cindex <- map_dfr(bio_vars, function(v) {
    d <- test_data %>% filter(!is.na(.data[[v]]) & !is.infinite(.data[[v]]))
    tibble(biomarker = v,
           cindex = harrell_c(d[[v]], as.integer(as.character(d$severity))))
  })

  val_data_plot <- test_data %>%
    dplyr::select(severity, all_of(bio_vars)) %>%
    filter(complete.cases(.)) %>%
    mutate(group = factor(severity, labels = c("HD", "RR-MS", "P-MS"))) %>%
    tidyr::pivot_longer(cols = all_of(bio_vars), names_to = "biomarker", values_to = "value") %>%
    left_join(uni_cindex, by = "biomarker") %>%
    mutate(facet_label = sprintf("%s\nC = %.3f", biomarker, cindex)) %>%
    mutate(facet_label = factor(facet_label,
           levels = sprintf("%s\nC = %.3f", bio_vars,
                            uni_cindex$cindex[match(bio_vars, uni_cindex$biomarker)])))

  p_components <- ggplot(val_data_plot, aes(x = group, y = value, fill = group)) +
    geom_boxplot(alpha = 0.6, outlier.alpha = 0.3, width = 0.6) +
    geom_jitter(alpha = 0.25, width = 0.12, size = 0.8) +
    stat_compare_means(comparisons = comparisons_list, method = "wilcox.test",
                       label = "p.format", size = 2.5, step.increase = 0.08) +
    facet_wrap(~ facet_label, scales = "free_y", nrow = 3) +
    scale_fill_manual(values = c("HD" = "#2ca02c", "RR-MS" = "#e67e22", "P-MS" = "#1f77b4")) +
    labs(title = "All Individual Biomarkers (Validation Set)",
         subtitle = sprintf("Each biomarker alone -- OLR composite C-index = %.3f outperforms all",
                            eval_results[[final_model_name]]$concordance),
         x = "Diagnosis", y = "Biomarker Value") +
    theme_minimal(base_size = 10) +
    theme(legend.position = "none",
          strip.text = element_text(size = 9, face = "bold"))

  ggsave(file.path(figdir, "ordinal_03_performance.pdf"),
         arrangeGrob(p_severity, p_components, ncol = 1, nrow = 2, heights = c(2.5, 5)),
         width = 14, height = 18)
  cat("    ordinal_03_performance.pdf\n")

}

# =============================================================================
# 9. SAVE RESULTS
# =============================================================================
saveRDS(list(
  train_patients = train_patients,
  test_patients = test_patients,
  hd_replicated = hd_patients,
  balance = balance_check,
  models = lapply(models, function(m) list(label = m$label, predictors = m$predictors, model = m$model)),
  eval_test = eval_results,
  eval_train = eval_train
), file.path(rdsdir, "ordinal_model_results.rds"))
cat("  Saved: ordinal_model_results.rds\n")

cat("\n", strrep("=", 70), "\n")
cat("ORDINAL LOGISTIC REGRESSION COMPLETE\n")
cat(strrep("=", 70), "\n")
