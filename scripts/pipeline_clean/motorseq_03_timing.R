# =============================================================================
# Step 03: Timing Decomposition (RT + drawing duration from pointsDrawn)
# Input:  rds/ms_lh_raw.rds, rds/ms_rh_raw.rds, rds/ms_trials.rds
# Output: rds/ms_trials.rds (updated), rds/ms_timing.rds
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")

cat(strrep("=", 70), "\n")
cat("STEP 03: TIMING DECOMPOSITION\n")
cat(strrep("=", 70), "\n\n")

ms_lh_raw <- readRDS(file.path(rdsdir, "ms_lh_raw.rds"))
ms_rh_raw <- readRDS(file.path(rdsdir, "ms_rh_raw.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))

cat("Extracting timing components from raw JSON pointsDrawn...\n")
extract_timing <- function(records, hand) {
  results <- vector("list", length(records))
  for (r_idx in seq_along(records)) {
    rec <- records[[r_idx]]
    pd <- rec$pointData
    if (is.null(pd) || !is.data.frame(pd) || nrow(pd) == 0) next
    if (!"pointsDrawn" %in% names(pd)) next

    n_events <- nrow(pd)
    trial_rows <- vector("list", n_events)
    prev_last_ts <- NA_real_

    for (i in seq_len(n_events)) {
      pts <- pd$pointsDrawn[[i]]
      if (is.null(pts) || !is.data.frame(pts) || nrow(pts) == 0) {
        prev_last_ts <- NA_real_
        next
      }

      first_ts <- pts$ts[1]
      last_ts <- pts$ts[nrow(pts)]
      draw_dur <- last_ts - first_ts

      rt <- ifelse(!is.na(prev_last_ts), first_ts - prev_last_ts, NA_real_)
      prev_last_ts <- last_ts

      trial_rows[[i]] <- tibble(
        trial_id = rec$trial_id,
        patientcode = rec$metaData$ID,
        hand = hand,
        app_ver = rec$metaData$APP_VER,
        event_idx = i - 1L,
        shapeTypeExpected = pd$shapeTypeExpected[i],
        shapeTypeReceived = pd$shapeTypeReceived[i],
        isShapeRecognized = pd$isShapeRecognized[i],
        first_point_ts = first_ts,
        last_point_ts = last_ts,
        drawing_duration_ms = draw_dur,
        reaction_time_ms = rt,
        n_points = nrow(pts)
      )
    }
    results[[r_idx]] <- bind_rows(trial_rows)
  }
  bind_rows(results)
}

timing_lh <- extract_timing(ms_lh_raw, "left")
timing_rh <- extract_timing(ms_rh_raw, "right")
ms_timing <- bind_rows(timing_lh, timing_rh)
# Participant code from the cleaned run table (step 01 corrects typos in the app's
# ID field); the raw record's metaData$ID is uncorrected.
ms_timing$patientcode <- ms_trials$patientcode[match(ms_timing$trial_id, ms_trials$trial_id)]

cat(sprintf("  Timing components: %d events from %d trials\n",
            nrow(ms_timing), n_distinct(ms_timing$trial_id)))

# Shape category normalization
ms_timing <- ms_timing %>%
  mutate(shape_category = case_when(
    grepl("DOT", shapeTypeReceived) ~ "Dot",
    grepl("LINE", shapeTypeReceived) ~ "Line",
    grepl("CIRCLE", shapeTypeReceived) ~ "Circle",
    TRUE ~ "Other"
  ))

# Per-trial slope adjustment: remove shape complexity effect individually,
# but preserve the trial's overall speed level (intercept).
# Uses empirical non-equidistant spacing: Dot=0, Line=0.38, Circle=1
ms_timing <- ms_timing %>%
  mutate(complexity_x = case_when(
    shape_category == "Dot"    ~ complexity_x["Dot"],
    shape_category == "Line"   ~ complexity_x["Line"],
    shape_category == "Circle" ~ complexity_x["Circle"],
    TRUE ~ NA_real_
  ))

# Compute per-trial OLS slope from median drawing times per shape
xd <- complexity_x - complexity_xbar
ss_x <- sum(xd^2)

trial_medians <- ms_timing %>%
  filter(drawing_duration_ms >= 0, drawing_duration_ms <= 3000,
         shape_category %in% c("Dot", "Line", "Circle"),
         shapeTypeReceived != "NOT_RECOGNIZED") %>%
  group_by(trial_id, shape_category) %>%
  summarise(med_draw = median(drawing_duration_ms), .groups = "drop") %>%
  pivot_wider(id_cols = trial_id, names_from = shape_category, values_from = med_draw)

trial_slopes <- trial_medians %>%
  mutate(trial_slope = case_when(
    !is.na(Dot) & !is.na(Line) & !is.na(Circle) ~
      (xd["Dot"] * Dot + xd["Line"] * Line + xd["Circle"] * Circle) / ss_x,
    !is.na(Dot) & !is.na(Circle) ~ (Circle - Dot) / (complexity_x["Circle"] - complexity_x["Dot"]),
    !is.na(Dot) & !is.na(Line)   ~ (Line - Dot) / (complexity_x["Line"] - complexity_x["Dot"]),
    !is.na(Line) & !is.na(Circle) ~ (Circle - Line) / (complexity_x["Circle"] - complexity_x["Line"]),
    TRUE ~ NA_real_
  ))

# Population fallback for trials with only one shape category
pop_slope <- median(trial_slopes$trial_slope, na.rm = TRUE)

trial_slopes <- trial_slopes %>%
  mutate(trial_slope = ifelse(is.na(trial_slope), pop_slope, trial_slope)) %>%
  select(trial_id, trial_slope)

ms_timing <- ms_timing %>%
  left_join(trial_slopes, by = "trial_id") %>%
  mutate(drawing_duration_adj = ifelse(
    !is.na(trial_slope) & !is.na(complexity_x) &
      drawing_duration_ms >= 0 & drawing_duration_ms <= 3000 &
      shapeTypeReceived != "NOT_RECOGNIZED",
    drawing_duration_ms - trial_slope * (complexity_x - complexity_xbar),
    NA_real_))

# Trial-level timing biomarkers
ms_timing_bio <- ms_timing %>%
  group_by(trial_id) %>%
  summarise(
    rt_valid = list(reaction_time_ms[!is.na(reaction_time_ms) &
                                       reaction_time_ms >= 50 &
                                       reaction_time_ms <= 5000]),
    draw_adj_valid = list(drawing_duration_adj[!is.na(drawing_duration_adj) &
                                                 drawing_duration_adj > 0]),
    .groups = "drop"
  ) %>%
  mutate(
    median_reaction_time_ms = map_dbl(rt_valid, ~ ifelse(length(.x) > 0, median(.x), NA_real_)),
    min_reaction_time_ms = map_dbl(rt_valid, ~ ifelse(length(.x) > 0, min(.x), NA_real_)),
    median_drawing_duration_adj = map_dbl(draw_adj_valid, ~ ifelse(length(.x) > 0, median(.x), NA_real_)),
    RTLa = median_reaction_time_ms - min_reaction_time_ms,
    # CV retained as internal QC metric (not a biomarker)
    cv_reaction_time = map_dbl(rt_valid, ~ ifelse(length(.x) > 1, sd(.x) / mean(.x), NA_real_))
  ) %>%
  select(-rt_valid, -draw_adj_valid)

ms_trials <- ms_trials %>%
  select(-any_of(names(ms_timing_bio)[names(ms_timing_bio) != "trial_id"])) %>%
  left_join(ms_timing_bio, by = "trial_id")

# Save
saveRDS(ms_timing, file.path(rdsdir, "ms_timing.rds"))
saveRDS(ms_trials, file.path(rdsdir, "ms_trials.rds"))

cat("  Saved: rds/ms_timing.rds, rds/ms_trials.rds (updated)\n")
cat("Step 03 complete.\n")
