# =============================================================================
# Step 02: Accuracy Correction (v2.1.4+ logging bug)
# Input:  rds/ms_events_raw.rds, rds/ms_trials_raw.rds
# Output: rds/ms_trials.rds, rds/corrected_events.rds
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")

cat(strrep("=", 70), "\n")
cat("STEP 02: ACCURACY CORRECTION\n")
cat(strrep("=", 70), "\n\n")

ms_events_raw <- readRDS(file.path(rdsdir, "ms_events_raw.rds"))
ms_trials_raw <- readRDS(file.path(rdsdir, "ms_trials_raw.rds"))

# First element of the trial's target sequence, e.g. "[DOT, CIRCLE, ...]" -> "DOT"
first_sequence_element <- function(s) {
  if (is.na(s) || !nzchar(s)) return(NA_character_)
  parts <- trimws(strsplit(gsub("\\[|\\]", "", s), ",")[[1]])
  if (length(parts) == 0 || !nzchar(parts[1])) NA_character_ else parts[1]
}

# These app versions log shapeTypeExpected as the target *after* each attempt,
# so the true target of attempt i is the expectation logged at attempt i-1, and
# attempt i succeeded exactly when the logged expectation advanced. A trial
# starts on the first element of its target sequence, so attempt 1 succeeded
# exactly when its logged expectation has already moved past that element.
correct_broken_trial <- function(df) {
  df <- df %>% arrange(shapeTimestamp)
  n <- nrow(df)
  if (n == 0) return(df %>% mutate(true_target = character(0), outcome = character(0)))
  true_target <- character(n)
  outcome <- character(n)
  seq1 <- first_sequence_element(df$sumData.sequenceExpected[1])

  for (i in seq_len(n)) {
    exp_i <- df$shapeTypeExpected[i]
    recv_i <- df$shapeTypeReceived[i]
    if (is.na(exp_i)) {          # placeholder row of a run with no strokes
      true_target[i] <- NA_character_
      outcome[i] <- NA_character_
      next
    }
    if (i == 1) {
      advanced <- if (!is.na(seq1)) exp_i != seq1 else
        if (n > 1) df$shapeTypeExpected[2] != exp_i else TRUE
      true_target[i] <- if (!is.na(seq1)) seq1 else exp_i
      outcome[i] <- if (advanced) "CORRECT" else
        ifelse(recv_i == "NOT_RECOGNIZED", "UNRECOGNIZED", "WRONG_SHAPE")
    } else {
      exp_prev <- df$shapeTypeExpected[i - 1]
      if (exp_i == exp_prev) {
        true_target[i] <- exp_i
        outcome[i] <- ifelse(recv_i == "NOT_RECOGNIZED", "UNRECOGNIZED", "WRONG_SHAPE")
      } else {
        true_target[i] <- exp_prev
        outcome[i] <- "CORRECT"
      }
    }
  }
  df$true_target <- true_target
  df$outcome <- outcome
  df
}

correct_good_trial <- function(df) {
  df <- df %>% arrange(shapeTimestamp)
  df %>% mutate(
    true_target = shapeTypeExpected,
    outcome = case_when(
      isShapeRecognized & (shapeTypeReceived == shapeTypeExpected) ~ "CORRECT",
      !isShapeRecognized & (shapeTypeReceived == "NOT_RECOGNIZED") ~ "UNRECOGNIZED",
      TRUE ~ "WRONG_SHAPE"
    )
  )
}

ms_events_for_correction <- ms_events_raw %>%
  select(trial_id, shapeTypeExpected, shapeTypeReceived, isShapeRecognized, shapeTimestamp,
         patientcode, app_ver, sumData.sequenceExpected)

ms_corrected <- ms_events_for_correction %>%
  group_by(trial_id) %>%
  group_modify(function(df, key) {
    if (df$app_ver[1] %in% reliable_versions) correct_good_trial(df)
    else correct_broken_trial(df)
  }) %>%
  ungroup()

# Corrected trial-level biomarkers
ms_accuracy <- ms_corrected %>%
  group_by(trial_id) %>%
  summarise(
    n_correct = sum(outcome == "CORRECT", na.rm = TRUE),
    n_wrong_shape = sum(outcome == "WRONG_SHAPE", na.rm = TRUE),
    n_unrecognized = sum(outcome == "UNRECOGNIZED", na.rm = TRUE),
    n_recognized = n_correct + n_wrong_shape,
    n_total = sum(!is.na(outcome)),
    accuracy = n_correct / n_total,
    seq_error_rate = n_wrong_shape / n_recognized,
    unrecognized_rate = n_unrecognized / n_total,
    .groups = "drop"
  ) %>%
  mutate(
    seq_error_adj = ifelse(seq_error_rate == 0, 0.001, seq_error_rate),
    unrecognized_adj = ifelse(unrecognized_rate == 0, 0.001, unrecognized_rate),
    MSI = log10(seq_error_adj),
    SDI = log10(unrecognized_adj)
  ) %>%
  dplyr::select(-n_recognized, -n_total, -seq_error_rate, -seq_error_adj, -unrecognized_adj)

# Merge accuracy into trial summary
ms_trials <- ms_trials_raw %>%
  left_join(ms_accuracy %>% select(trial_id, n_correct, n_wrong_shape, n_unrecognized,
                                    accuracy, MSI, SDI),
            by = "trial_id") %>%
  mutate(MSLa = median_isi_ms - iSMPT_motor)

# Save corrected events
corrected_events <- ms_corrected %>%
  select(trial_id, shapeTypeExpected, shapeTypeReceived,
         isShapeRecognized, shapeTimestamp, app_ver, true_target, outcome)

saveRDS(ms_trials, file.path(rdsdir, "ms_trials.rds"))
saveRDS(corrected_events, file.path(rdsdir, "corrected_events.rds"))

cat(sprintf("  Corrected: mean accuracy=%.3f\n", mean(ms_trials$accuracy, na.rm = TRUE)))
cat("Step 02 complete.\n")
