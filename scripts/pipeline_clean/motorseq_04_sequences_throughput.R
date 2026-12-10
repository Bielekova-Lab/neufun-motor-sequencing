# =============================================================================
# Step 04: Complete Sequence Detection + Throughput (merged from 03b + 04)
# Input:  rds/corrected_events.rds, rds/ms_timing.rds, rds/ms_trials_raw.rds,
#         rds/ms_trials.rds
# Output: rds/ms_trials.rds (updated), rds/ms_timing.rds (updated)
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")

cat(strrep("=", 70), "\n")
cat("STEP 04: COMPLETE SEQUENCE DETECTION + THROUGHPUT\n")
cat(strrep("=", 70), "\n\n")

corrected_events <- readRDS(file.path(rdsdir, "corrected_events.rds"))
ms_timing <- readRDS(file.path(rdsdir, "ms_timing.rds"))
ms_trials_raw <- readRDS(file.path(rdsdir, "ms_trials_raw.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))

# =============================================================================
# DETECTION ALGORITHM
# A complete sequence is 3 consecutive CORRECT events where the true_target
# values are all distinct (A, B, C with A!=B!=C!=A).
# =============================================================================

detect_complete_sequences <- function(outcome, true_target) {
  correct_idx <- which(outcome == "CORRECT")
  n_correct <- length(correct_idx)
  if (n_correct < 3) return(rep(FALSE, length(outcome)))

  in_seq <- rep(FALSE, length(outcome))
  i <- 1L
  while (i <= n_correct - 2L) {
    if (correct_idx[i + 1L] == correct_idx[i] + 1L &&
        correct_idx[i + 2L] == correct_idx[i + 1L] + 1L) {
      t1 <- true_target[correct_idx[i]]
      t2 <- true_target[correct_idx[i + 1L]]
      t3 <- true_target[correct_idx[i + 2L]]
      if (t1 != t2 && t2 != t3 && t1 != t3) {
        in_seq[correct_idx[i]] <- TRUE
        in_seq[correct_idx[i + 1L]] <- TRUE
        in_seq[correct_idx[i + 2L]] <- TRUE
        i <- i + 3L
      } else {
        i <- i + 1L
      }
    } else {
      i <- i + 1L
    }
  }
  in_seq
}

cat("  Detecting complete sequences per trial...\n")
corrected_events <- corrected_events %>%
  arrange(trial_id, shapeTimestamp) %>%
  group_by(trial_id) %>%
  mutate(
    event_idx = row_number() - 1L,
    in_complete_seq = detect_complete_sequences(outcome, true_target)
  ) %>%
  ungroup()

# =============================================================================
# SEQUENCE PER TRIAL (from JSON metadata: sumData.sequenceExpected)
# =============================================================================

ms_events_raw <- readRDS(file.path(rdsdir, "ms_events_raw.rds"))
seq_per_trial <- ms_events_raw %>%
  distinct(trial_id, sumData.sequenceExpected) %>%
  mutate(sequence = gsub("\\[|\\]", "", sumData.sequenceExpected),
         sequence = trimws(sequence),
         sequence = gsub("\\s*,\\s*", " > ", sequence)) %>%
  select(trial_id, sequence)

# =============================================================================
# BUILD TRIAL-LEVEL SUMMARY (internal, not exported as CSV)
# =============================================================================

trial_summary <- corrected_events %>%
  group_by(trial_id) %>%
  summarise(
    n_events = n(),
    n_correct = sum(outcome == "CORRECT"),
    n_wrong_shape = sum(outcome == "WRONG_SHAPE"),
    n_unrecognized = sum(outcome == "UNRECOGNIZED"),
    n_complete_sequences = sum(in_complete_seq) / 3,
    trial_duration_ms = max(shapeTimestamp) - min(shapeTimestamp),
    .groups = "drop"
  )

trial_summary <- trial_summary %>%
  left_join(seq_per_trial, by = "trial_id")

# Add trial metadata
trial_meta <- ms_trials_raw %>%
  select(trial_id, patientcode, hand, app_ver)

# Add diagnosis from FM export
fm_file <- "./input_raw/FM_export_06152026.xlsx"
if (file.exists(fm_file)) {
  fm <- read_excel(fm_file) %>%
    select(patientcode = `Patient Code`,
           diagnosis = `patient_CLINICAL::Diagnosis_main`) %>%
    distinct(patientcode, .keep_all = TRUE)

  trial_meta <- trial_meta %>%
    left_join(fm, by = "patientcode") %>%
    mutate(
      diagnosis = ifelse(grepl("^PATIENT", patientcode), "Healthy Donor", diagnosis),
      diagnosis_category = case_when(
        diagnosis == "Healthy Donor" ~ "HD",
        grepl("relapsing", diagnosis, ignore.case = TRUE) ~ "RR-MS",
        grepl("secondary", diagnosis, ignore.case = TRUE) ~ "SP-MS",
        grepl("primary", diagnosis, ignore.case = TRUE) ~ "PP-MS",
        TRUE ~ NA_character_
      )
    )
}

trial_summary <- trial_summary %>%
  left_join(trial_meta, by = "trial_id")

# =============================================================================
# SEQUENCE CATEGORY & INDIVIDUALIZED DIFFICULTY FACTOR
# =============================================================================

categorize_shape <- function(shape) {
  case_when(
    grepl("DOT", shape) ~ "Dot",
    grepl("LINE", shape) ~ "Line",
    grepl("CIRCLE", shape) ~ "Circle",
    TRUE ~ NA_character_
  )
}

trial_summary <- trial_summary %>%
  mutate(
    sequence_category = sapply(sequence, function(s) {
      if (is.na(s) || s == "") return(NA_character_)
      shapes <- trimws(strsplit(s, " > ")[[1]])
      cats <- sort(sapply(shapes, categorize_shape))
      if (any(is.na(cats))) return(NA_character_)
      paste(cats, collapse = "+")
    })
  )

# Per-trial individualized difficulty factor
xd_dot    <- complexity_x["Dot"]    - complexity_xbar
xd_line   <- complexity_x["Line"]   - complexity_xbar
xd_circle <- complexity_x["Circle"] - complexity_xbar

trial_summary <- trial_summary %>%
  mutate(
    n_dot = stringr::str_count(sequence, "DOT"),
    n_line = stringr::str_count(sequence, "LINE"),
    n_circle = stringr::str_count(sequence, "CIRCLE"),
    complexity_offset_sum = n_circle * xd_circle + n_line * xd_line + n_dot * xd_dot
  )

# Get per-trial slope and intercept from ms_timing
trial_params <- ms_timing %>%
  filter(!is.na(trial_slope), !is.na(drawing_duration_adj), drawing_duration_adj > 0,
         shapeTypeReceived != "NOT_RECOGNIZED") %>%
  group_by(trial_id) %>%
  summarise(slope = first(trial_slope),
            intercept = median(drawing_duration_adj),
            .groups = "drop")

trial_summary <- trial_summary %>%
  left_join(trial_params, by = "trial_id")

# Compute individualized difficulty factor
pop_slope <- median(trial_params$slope)
pop_intercept <- median(trial_params$intercept)

trial_summary <- trial_summary %>%
  mutate(
    slope_used = ifelse(!is.na(slope), slope, pop_slope),
    intercept_used = ifelse(!is.na(intercept), intercept, pop_intercept),
    expected_time_per_seq_ms = 3 * intercept_used + slope_used * complexity_offset_sum,
    difficulty_factor = ifelse(
      intercept_used > 0,
      1 + slope_used * complexity_offset_sum / (3 * intercept_used),
      NA_real_
    ),
    normalized_sequences = ifelse(!is.na(difficulty_factor) & !is.na(sequence),
                                   n_complete_sequences * difficulty_factor, NA_real_)
  )

# Valid trial: duration 25-32s and >= 6 events
trial_summary <- trial_summary %>%
  mutate(valid_block = trial_duration_ms >= 25000 & trial_duration_ms <= 32000 & n_events >= 6)

cat(sprintf("  Detected %d complete sequences across %d trials\n",
            sum(trial_summary$n_complete_sequences),
            n_distinct(trial_summary$trial_id[trial_summary$n_complete_sequences > 0])))
cat(sprintf("  Valid trials: %d (duration 25-32s, >=6 events)\n",
            sum(trial_summary$valid_block)))

# =============================================================================
# THROUGHPUT: identical rule for every group, merge into ms_trials
# =============================================================================

# Set normalized_sequences = 0 where n_complete_sequences = 0 but value is NA
trial_summary <- trial_summary %>%
  mutate(normalized_sequences = ifelse(n_complete_sequences == 0 & is.na(normalized_sequences),
                                       0, normalized_sequences))

# Revision 1: the submitted pipeline dropped healthy-donor runs outside the
# 25-32 s / >= 6-stroke window (valid_block) from throughput, while keeping
# every MS run. The rule is now the same for every group: every run is scored.
# The window is kept as a flag, `outside_block`, used only by step 05 to
# reproduce the submitted QC rule as a sensitivity analysis.
# sequence_category comes from metadata (all trials).
ms_trials <- ms_trials %>%
  select(-any_of(c("n_complete_sequences", "normalized_sequences", "sequence_category",
                   "outside_block"))) %>%
  left_join(trial_summary %>% transmute(trial_id, n_complete_sequences, normalized_sequences,
                                        sequence_category, outside_block = !valid_block),
            by = "trial_id") %>%
  mutate(normalized_sequences = ifelse(is.na(normalized_sequences), 0, normalized_sequences))

cat(sprintf("  Throughput: %d trials (median = %.1f normalized sequences)\n",
            sum(!is.na(ms_trials$normalized_sequences)),
            median(ms_trials$normalized_sequences, na.rm = TRUE)))

# =============================================================================
# UPDATE ms_timing.rds with in_complete_seq flag
# =============================================================================

seq_flags <- corrected_events %>%
  select(trial_id, event_idx, in_complete_seq) %>%
  filter(in_complete_seq)

ms_timing$in_complete_seq <- FALSE
match_key <- paste(ms_timing$trial_id, ms_timing$event_idx)
flag_key <- paste(seq_flags$trial_id, seq_flags$event_idx)
ms_timing$in_complete_seq[match_key %in% flag_key] <- TRUE

# =============================================================================
# RECOMPUTE DRAWING DURATION BIOMARKERS (all recognized shapes with valid adj)
# MET reflects pure motor execution speed after OLS complexity adjustment.
# Requires >= 2 distinct shape categories per trial for a valid slope estimate.
# =============================================================================

draw_bio_seq <- ms_timing %>%
  filter(!is.na(drawing_duration_adj), drawing_duration_adj > 0,
         shape_category %in% c("Dot", "Line", "Circle")) %>%
  group_by(trial_id) %>%
  filter(n_distinct(shape_category) >= 2) %>%
  summarise(
    median_drawing_duration_adj = median(drawing_duration_adj),
    .groups = "drop"
  )

ms_trials <- ms_trials %>%
  select(-any_of(c("median_drawing_duration_adj"))) %>%
  left_join(draw_bio_seq, by = "trial_id")

n_with_draw <- sum(!is.na(ms_trials$median_drawing_duration_adj))
cat(sprintf("  Drawing duration (all recognized, >=2 shape types): %d trials with values\n", n_with_draw))

# Save
saveRDS(ms_trials, file.path(rdsdir, "ms_trials.rds"))
# Revision 1: the same run-level table for every diagnosis, saved before step 05
# keeps only the four analysis groups; step 09 (other diagnoses) reads it so that
# its biomarkers are identical to the primary pipeline.
saveRDS(ms_trials, file.path(rdsdir, "ms_trials_alldx.rds"))
saveRDS(ms_timing, file.path(rdsdir, "ms_timing.rds"))

cat("  Saved: rds/ms_trials.rds, rds/ms_timing.rds (updated)\n")
cat("Step 04 complete.\n")
