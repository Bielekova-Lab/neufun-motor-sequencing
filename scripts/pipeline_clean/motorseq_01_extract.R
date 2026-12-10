# =============================================================================
# Step 01: Raw Data Extraction from JSON -> event-level data
# Input:  input/*.json
# Output: rds/ms_events_raw.rds, rds/ms_trials_raw.rds, rds/ms_lh_raw.rds, rds/ms_rh_raw.rds
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")

cat(strrep("=", 70), "\n")
cat("STEP 01: RAW DATA EXTRACTION\n")
cat(strrep("=", 70), "\n\n")

read_ndjson <- function(filepath) {
  lines <- readLines(filepath, warn = FALSE)
  lapply(lines, fromJSON)
}

extract_motor_seq <- function(records, hand) {
  map_dfr(records, function(rec) {
    meta <- as.data.frame(t(unlist(rec$metaData)), stringsAsFactors = FALSE)
    colnames(meta) <- paste0("metaData.", names(rec$metaData))

    sum_data <- as.data.frame(t(unlist(rec$sumData)), stringsAsFactors = FALSE)
    colnames(sum_data) <- paste0("sumData.", names(rec$sumData))

    if (length(rec$pointData) > 0) {
      point_df <- rec$pointData %>%
        select(-any_of("pointsDrawn")) %>%
        mutate(across(everything(), as.character))
    } else {
      point_df <- tibble(
        shapeTypeReceived = NA_character_,
        isShapeRecognized = NA_character_,
        shapeTypeExpected = NA_character_,
        shapeTimestamp = NA_character_
      )
    }

    trial_base <- bind_cols(
      tibble(trial_id = rec$trial_id, hand = hand),
      meta, sum_data
    )
    bind_cols(
      trial_base[rep(1, nrow(point_df)), ],
      point_df
    )
  })
}

cat("Loading Motor Sequencing JSON files...\n")
ms_lh_raw <- read_ndjson("./input_raw/motor-sequening_lh_06152026.json")
ms_rh_raw <- read_ndjson("./input_raw/motor-sequening_rh_06152026.json")

# ---------------------------------------------------------------------------
# MULTI-BLOCK CLEANUP: Remove concatenated duplicate data from trials
# ---------------------------------------------------------------------------

categorize_shape_name <- function(s) {
  ifelse(grepl("DOT", s), "Dot",
  ifelse(grepl("LINE", s), "Line",
  ifelse(grepl("CIRCLE", s), "Circle", "Other")))
}

parse_sequence_expected <- function(s) {
  parts <- trimws(strsplit(gsub("\\[|\\]", "", s), ",")[[1]])
  categorize_shape_name(parts)
}

cycle_match_pct <- function(received_cats, cycle_cats) {
  if (length(cycle_cats) == 0 || length(received_cats) == 0) return(0)
  matches <- sum(received_cats == cycle_cats[(seq_along(received_cats) - 1) %% length(cycle_cats) + 1])
  matches / length(received_cats)
}

# --- LH cleanup: strip concatenated repeated administrations ---
n_lh_stripped <- 0L
for (i in seq_along(ms_lh_raw)) {
  rec <- ms_lh_raw[[i]]
  pd <- rec$pointData
  if (is.null(pd) || !is.data.frame(pd) || nrow(pd) == 0) next

  timestamps <- as.numeric(pd$shapeTimestamp)
  sort_idx <- order(timestamps)
  sorted_ts <- timestamps[sort_idx]

  gaps <- diff(sorted_ts) / 1000
  gap_positions <- which(gaps > 10)

  if (length(gap_positions) > 0) {
    last_gap_pos <- max(gap_positions)
    keep_rows <- sort_idx[(last_gap_pos + 1):length(sort_idx)]
    ms_lh_raw[[i]]$pointData <- pd[keep_rows, , drop = FALSE]
    n_lh_stripped <- n_lh_stripped + 1L
  }
}

# --- RH cleanup: strip LH duplicates + validate sequence ---
lh_seq_index <- list()
for (rec in ms_lh_raw) {
  patient <- rec$metaData$ID
  date_str <- substr(rec$metaData$TEST_DATE, 1, 10)
  key <- paste(patient, date_str, sep = "|")
  lh_seq_index[[key]] <- parse_sequence_expected(rec$sumData$sequenceExpected)
}

n_rh_total <- length(ms_rh_raw)
n_rh_stripped <- 0L
n_rh_excluded <- 0L
rh_exclude_ids <- character(0)

for (i in seq_along(ms_rh_raw)) {
  rec <- ms_rh_raw[[i]]
  pd <- rec$pointData
  if (is.null(pd) || !is.data.frame(pd) || nrow(pd) == 0) next

  timestamps <- as.numeric(pd$shapeTimestamp)
  sort_idx <- order(timestamps)
  sorted_ts <- timestamps[sort_idx]

  gaps <- diff(sorted_ts) / 1000
  gap_positions <- which(gaps > 10)

  if (length(gap_positions) > 0) {
    last_gap_pos <- max(gap_positions)
    keep_rows <- sort_idx[(last_gap_pos + 1):length(sort_idx)]
    ms_rh_raw[[i]]$pointData <- pd[keep_rows, , drop = FALSE]
    n_rh_stripped <- n_rh_stripped + 1L
  } else {
    rh_seq <- parse_sequence_expected(rec$sumData$sequenceExpected)
    received_cats <- categorize_shape_name(pd$shapeTypeReceived[sort_idx])

    patient <- rec$metaData$ID
    date_str <- substr(rec$metaData$TEST_DATE, 1, 10)
    key <- paste(patient, date_str, sep = "|")
    lh_seq <- lh_seq_index[[key]]

    rh_pct <- cycle_match_pct(received_cats, rh_seq)
    lh_pct <- cycle_match_pct(received_cats, if (!is.null(lh_seq)) lh_seq else character(0))

    if (lh_pct > rh_pct) {
      rh_exclude_ids <- c(rh_exclude_ids, rec$trial_id)
      n_rh_excluded <- n_rh_excluded + 1L
    }
  }
}

# Remove excluded RH trials
ms_rh_raw <- ms_rh_raw[!sapply(ms_rh_raw, function(r) r$trial_id) %in% rh_exclude_ids]

# --- Final duration filter: exclude trials >50s (app limit is ~29s) ---
check_duration <- function(records) {
  sapply(records, function(rec) {
    pd <- rec$pointData
    if (is.null(pd) || !is.data.frame(pd) || nrow(pd) < 2) return(0)
    ts <- as.numeric(pd$shapeTimestamp)
    ts <- ts[!is.na(ts)]
    if (length(ts) < 2) return(0)
    (max(ts) - min(ts)) / 1000
  })
}

lh_durations <- check_duration(ms_lh_raw)
rh_durations <- check_duration(ms_rh_raw)
ms_lh_raw <- ms_lh_raw[lh_durations <= 50]
ms_rh_raw <- ms_rh_raw[rh_durations <= 50]

# --- Device filter: keep runs recorded on study-owned Pixel phones only ---
# Every non-Pixel run in the export comes from a developer or quality-assurance
# test account; none is a study participant.
device_model_of <- function(rec) {
  m <- str_match(rec$metaData$DEVICE %||% "", "model=([^;]+)")[, 2]
  if (is.na(m)) NA_character_ else trimws(m)
}
is_study_device <- function(records) {
  vapply(records, function(rec) {
    m <- device_model_of(rec)
    !is.na(m) && grepl(STUDY_DEVICE_PATTERN, m)
  }, logical(1))
}
lh_dev_ok <- is_study_device(ms_lh_raw)
rh_dev_ok <- is_study_device(ms_rh_raw)
excluded_models <- c(vapply(ms_lh_raw[!lh_dev_ok], device_model_of, character(1)),
                     vapply(ms_rh_raw[!rh_dev_ok], device_model_of, character(1)))
cat(sprintf("  Device filter: excluded %d runs from non-study phones (%s)\n",
            sum(!lh_dev_ok) + sum(!rh_dev_ok),
            paste(sprintf("%s=%d", names(table(excluded_models)), table(excluded_models)),
                  collapse = ", ")))
ms_lh_raw <- ms_lh_raw[lh_dev_ok]
ms_rh_raw <- ms_rh_raw[rh_dev_ok]

cat("Extracting event-level data...\n")
ms_events_lh <- extract_motor_seq(ms_lh_raw, "left")
ms_events_rh <- extract_motor_seq(ms_rh_raw, "right")
ms_events_raw <- bind_rows(ms_events_lh, ms_events_rh)

ms_events_raw <- ms_events_raw %>%
  mutate(
    shapeTimestamp = as.numeric(shapeTimestamp),
    isShapeRecognized = as.logical(isShapeRecognized)
  ) %>%
  rename(
    patientcode = metaData.ID,
    app_ver = metaData.APP_VER,
    test_date = metaData.TEST_DATE,
    age_at_test = metaData.AGE
  ) %>%
  mutate(age_at_test = as.numeric(age_at_test))

# --- Clean & standardize patient IDs ---
# Participant-code corrections (typos in the app's ID field) are applied before
# release and are not published; the shipped step-01 outputs already carry them.
fix_map <- c()

ms_events_raw <- ms_events_raw %>%
  mutate(
    patientcode = toupper(trimws(patientcode)),
    patientcode = recode(patientcode, !!!fix_map)
  ) %>%
  filter(grepl("^(NIB|NDS|PATIENT)", patientcode),
         !patientcode %in% TEST_ACCOUNTS)   # developer test accounts (00_setup)

# --- Fix age_at_test: DOB for NIB/NDS, lookup for PATIENT* ---
fm_dob <- read_excel("./input_raw/FM_export_06152026.xlsx") %>%
  select(patientcode = `Patient Code`, dob = DOB) %>%
  distinct(patientcode, .keep_all = TRUE) %>%
  filter(!is.na(dob)) %>%
  mutate(dob = as.Date(dob))

age_lookup <- read_csv("./input_raw/patient_age_lookup.csv", show_col_types = FALSE) %>%
  filter(grepl("^PATIENT", patientcode)) %>%
  select(patientcode, age_ref = age, ref_date = earliest_test_date) %>%
  mutate(ref_date = as.Date(ref_date))

ms_events_raw <- ms_events_raw %>%
  left_join(fm_dob, by = "patientcode") %>%
  left_join(age_lookup, by = "patientcode") %>%
  mutate(
    test_date_d = as.Date(test_date),
    age_at_test = case_when(
      !is.na(dob) ~ round(as.numeric(difftime(test_date_d, dob, units = "days")) / 365.25, 1),
      !is.na(age_ref) ~ round(age_ref + as.numeric(difftime(test_date_d, ref_date, units = "days")) / 365.25, 1),
      TRUE ~ NA_real_
    )
  ) %>%
  select(-dob, -age_ref, -ref_date, -test_date_d)

# Trial-level summary (raw - before correction)
ms_trials_raw <- ms_events_raw %>%
  group_by(trial_id) %>%
  arrange(shapeTimestamp, .by_group = TRUE) %>%
  mutate(isi_ms = shapeTimestamp - lag(shapeTimestamp),
         isi_valid = ifelse(!is.na(isi_ms) & isi_ms >= 100 & isi_ms <= 5000, isi_ms, NA_real_)) %>%
  summarise(
    patientcode = first(patientcode),
    hand = first(hand),
    app_ver = first(app_ver),
    device_model = trimws(str_match(first(metaData.DEVICE), "model=([^;]+)")[, 2]),
    test_date = first(test_date),
    age_at_test = first(age_at_test),
    n_events = n(),
    n_intervals = sum(!is.na(isi_valid)),
    iSMPT_motor = ifelse(n_intervals > 0, min(isi_valid, na.rm = TRUE), NA_real_),
    median_isi_ms = ifelse(n_intervals > 0, median(isi_valid, na.rm = TRUE), NA_real_),
    sd_isi_ms = ifelse(n_intervals > 1, sd(isi_valid, na.rm = TRUE), NA_real_),
    cv_isi = ifelse(!is.na(sd_isi_ms) & median_isi_ms > 0, sd_isi_ms / mean(isi_valid, na.rm = TRUE), NA_real_),
    .groups = "drop"
  )

# Save RDS outputs
saveRDS(ms_events_raw, file.path(rdsdir, "ms_events_raw.rds"))
saveRDS(ms_trials_raw, file.path(rdsdir, "ms_trials_raw.rds"))
# Keep only the run records of the extracted study runs: the raw lists also hold
# records of non-study account codes, which would otherwise enter later
# population-level quantities (e.g. step 03's median complexity slope).
keep_runs <- unique(ms_events_raw$trial_id)
ms_lh_raw <- ms_lh_raw[vapply(ms_lh_raw, function(r) r$trial_id %in% keep_runs, TRUE)]
ms_rh_raw <- ms_rh_raw[vapply(ms_rh_raw, function(r) r$trial_id %in% keep_runs, TRUE)]
saveRDS(ms_lh_raw, file.path(rdsdir, "ms_lh_raw.rds"))
saveRDS(ms_rh_raw, file.path(rdsdir, "ms_rh_raw.rds"))

cat(sprintf("  Extracted: %d events, %d trials, %d patients\n",
            nrow(ms_events_raw), nrow(ms_trials_raw), n_distinct(ms_trials_raw$patientcode)))
cat("Step 01 complete.\n")
