# =============================================================================
# Run the geometry classifier on EVERY stroke of the whole dataset and compare
# it with the app's own shape label.
#
# Two things have to be handled before a disagreement can be called an app
# error, both established from the data itself (see the report sections):
#   1. Point capture is sometimes cut short. For a normally recorded stroke the
#      last stored coordinate is within ~20 ms of the shape submission; for
#      1.2% of strokes the recording stops hundreds of ms to tens of seconds
#      early, so the stored trajectory is only the beginning of the stroke and
#      the geometry cannot be trusted. Those are quarantined, not counted.
#   2. The app's own dot/line boundary sits near 170 px (it never labels a
#      line or circle below that). A 60-170 px drag that the app calls a DOT is
#      inside its tolerance, not a mislabel, so it is reported separately.
#
# Input:  rds/ms_lh_raw.rds, rds/ms_rh_raw.rds, rds/corrected_events.rds,
#         rds/ms_trials.rds
# Output: csv/all_shapes_geometry.csv        (one row per stroke)
#         csv/all_shapes_disagreements.csv   (genuine app-vs-geometry conflicts)
# =============================================================================
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
})
source("scripts/pipeline_clean/figures_tables/shape_geometry.R")

rdsdir <- "./output_clean/rds"
csvdir <- "./output_clean/csv"
if (!dir.exists(csvdir)) dir.create(csvdir, recursive = TRUE)

CAPTURE_LAG_MAX <- 100   # ms; above this the stored trajectory is incomplete

# --- Sanity check: the fast vectorised path must match the scalar one -------
check_fast_path <- function(pts_list, n = 500) {
  idx <- head(which(vapply(pts_list, function(p) is.data.frame(p) && nrow(p) > 0, logical(1))), n)
  slow <- bind_rows(lapply(pts_list[idx], function(p) stroke_geometry(p$x, p$y)))
  fast <- stroke_geometry_many(pts_list[idx])
  ok <- isTRUE(all.equal(slow$geom_label, fast$geom_label)) &&
    isTRUE(all.equal(slow$span, fast$span)) &&
    isTRUE(all.equal(slow$plen_span, fast$plen_span))
  cat(sprintf("  fast path verified against the scalar classifier on %d strokes: %s\n",
              length(idx), if (ok) "identical" else "MISMATCH"))
  if (!ok) stop("stroke_geometry_many disagrees with stroke_geometry")
}

# --- Pull every stroke out of the raw records ------------------------------
extract_strokes <- function(records, hand_label) {
  map_dfr(records, function(r) {
    pd <- r$pointData
    if (!is.data.frame(pd) || nrow(pd) == 0) return(NULL)
    if (!all(c("pointsDrawn", "shapeTimestamp", "shapeTypeReceived") %in% names(pd))) return(NULL)
    pts <- pd$pointsDrawn
    if (!is.list(pts)) return(NULL)
    num <- function(f) vapply(pts, function(p)
      if (is.data.frame(p) && nrow(p) > 0) as.numeric(f(p)) else NA_real_, numeric(1))
    tibble(
      trial_id = r$trial_id,
      hand_file = hand_label,
      shapeTimestamp = as.numeric(pd$shapeTimestamp),
      n_pts = vapply(pts, function(p) if (is.data.frame(p)) nrow(p) else 0L, integer(1)),
      first_point_ts = num(function(p) min(p$ts)),
      last_point_ts  = num(function(p) max(p$ts))
    ) %>%
      mutate(draw_ms = last_point_ts - first_point_ts,
             capture_lag_ms = shapeTimestamp - last_point_ts) %>%
      bind_cols(stroke_geometry_many(pts))
  })
}

cat("Loading raw records...\n")
ms_lh <- readRDS(file.path(rdsdir, "ms_lh_raw.rds"))
ms_rh <- readRDS(file.path(rdsdir, "ms_rh_raw.rds"))
cat(sprintf("  %d left-hand records, %d right-hand records\n", length(ms_lh), length(ms_rh)))

cat("Verifying the classifier implementation...\n")
check_fast_path(unlist(lapply(ms_rh[1:40], function(r) r$pointData$pointsDrawn), recursive = FALSE))

cat("Classifying every stroke...\n")
strokes <- bind_rows(extract_strokes(ms_lh, "lh"), extract_strokes(ms_rh, "rh"))
cat(sprintf("  %d strokes from %d trials\n", nrow(strokes), n_distinct(strokes$trial_id)))

# --- Attach the pipeline's own scoring ------------------------------------
corrected_events <- readRDS(file.path(rdsdir, "corrected_events.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))

ev <- corrected_events %>%
  mutate(shapeTimestamp = as.numeric(shapeTimestamp)) %>%
  distinct(trial_id, shapeTimestamp, .keep_all = TRUE)

shapes <- strokes %>%
  distinct(trial_id, shapeTimestamp, .keep_all = TRUE) %>%
  inner_join(ev %>% select(trial_id, shapeTimestamp, app_label = shapeTypeReceived,
                           shapeTypeExpected, app_ver, true_target, outcome),
             by = c("trial_id", "shapeTimestamp")) %>%
  left_join(ms_trials %>% select(trial_id, patientcode, hand, test_date, age_at_test),
            by = "trial_id") %>%
  mutate(
    in_analysis_set  = trial_id %in% ms_trials$trial_id,
    capture_ok       = !is.na(capture_lag_ms) & capture_lag_ms <= CAPTURE_LAG_MAX,
    geom_conclusive  = !is.na(geom_label) & !geom_label %in% c("OTHER", "MULTILOOP"),
    flag             = geometry_flag(app_label, geom_label, span)
  ) %>%
  arrange(trial_id, shapeTimestamp) %>%
  group_by(trial_id) %>%
  mutate(event_idx = row_number(), gap_ms = c(NA, diff(shapeTimestamp)),
         prev_app = lag(app_label), prev_geom = lag(geom_label)) %>%
  ungroup() %>%
  # comparable = the app named a shape, the geometry is conclusive, capture intact
  mutate(
    comparable = app_label != "NOT_RECOGNIZED" & geom_conclusive & capture_ok,
    within_dot_tolerance = comparable & app_label == "DOT" & geom_label != "DOT" &
      span < MIN_RECOGNIZED_SPAN,
    conflict = comparable & app_label != geom_label & !within_dot_tolerance
  )

cat(sprintf("  matched to the pipeline's events: %d strokes\n", nrow(shapes)))
cat(sprintf("  in the analysis set (ms_trials): %d strokes across %d trials\n",
            sum(shapes$in_analysis_set), n_distinct(shapes$trial_id[shapes$in_analysis_set])))

write.csv(shapes %>% select(trial_id, patientcode, hand, test_date, app_ver, in_analysis_set,
                            event_idx, shapeTimestamp, true_target, app_label, geom_label, outcome, flag,
                            comparable, conflict, within_dot_tolerance, capture_ok,
                            capture_lag_ms, n_pts, draw_ms, gap_ms, span, plen_span,
                            dse_span, side_ratio),
          file.path(csvdir, "all_shapes_geometry.csv"), row.names = FALSE)

# =============================================================================
# Report
# =============================================================================
line <- function() cat(strrep("=", 78), "\n", sep = "")
sec  <- function(...) cat("\n--- ", ..., " ---\n", sep = "")

line(); cat("GEOMETRY CLASSIFIER vs THE APP'S OWN LABEL — WHOLE DATASET\n"); line()

A <- shapes %>% filter(in_analysis_set)
cat(sprintf("\n%d strokes, %d trials, %d patients; app versions %s\n",
            nrow(A), n_distinct(A$trial_id), n_distinct(A$patientcode),
            paste(range(A$app_ver), collapse = " - ")))

sec("1. Point capture quality")
cat("For an intact recording the last stored coordinate almost coincides with the\n")
cat("shape submission. A long gap means only the start of the stroke was stored.\n\n")
cat("gap between the last stored point and submission (ms), all strokes:\n")
print(round(quantile(A$capture_lag_ms, c(.5, .9, .99, .999, 1), na.rm = TRUE)))
cat(sprintf("\ntruncated (> %d ms): %d strokes (%.2f%%), in %d trials and %d patients\n",
            CAPTURE_LAG_MAX, sum(!A$capture_ok), 100 * mean(!A$capture_ok),
            n_distinct(A$trial_id[!A$capture_ok]), n_distinct(A$patientcode[!A$capture_ok])))
cat("\nHow badly truncation misleads the geometry — median span and duration:\n")
print(A %>% filter(app_label %in% c("CIRCLE", "CIRCLE_ANTI_CLOCKWISE")) %>%
        group_by(capture_ok) %>%
        summarise(n = n(), median_span = round(median(span, na.rm = TRUE)),
                  median_pts = median(n_pts), median_draw_ms = round(median(draw_ms, na.rm = TRUE)),
                  geometry_says_DOT = sum(geom_label == "DOT", na.rm = TRUE), .groups = "drop") %>%
        as.data.frame())

sec("2. Agreement, once truncated strokes are set aside")
cmp <- A %>% filter(comparable)
cat(sprintf("comparable strokes: %d of %d (%.1f%%)\n", nrow(cmp), nrow(A), 100 * nrow(cmp) / nrow(A)))
cat(sprintf("  excluded: %d not recognized by the app, %d geometry inconclusive, %d truncated capture\n",
            sum(A$app_label == "NOT_RECOGNIZED"), sum(!A$geom_conclusive),
            sum(!A$capture_ok & A$app_label != "NOT_RECOGNIZED" & A$geom_conclusive)))
cat(sprintf("\nidentical label:            %6d (%.2f%%)\n",
            sum(cmp$app_label == cmp$geom_label), 100 * mean(cmp$app_label == cmp$geom_label)))
cat(sprintf("inside the app's dot band:  %6d (%.2f%%)  - short drag the app calls a tap\n",
            sum(cmp$within_dot_tolerance), 100 * mean(cmp$within_dot_tolerance)))
cat(sprintf("genuine conflict:           %6d (%.2f%%)\n",
            sum(cmp$conflict), 100 * mean(cmp$conflict)))

cat("\nBy app version:\n")
print(cmp %>% group_by(app_ver) %>%
        summarise(n = n(), conflicts = sum(conflict),
                  pct = sprintf("%.2f%%", 100 * mean(conflict)), .groups = "drop") %>%
        arrange(desc(n)) %>% as.data.frame())

cat("\nConfusion matrix (rows = app, columns = geometry), comparable strokes:\n")
print(table(app = abbreviate(cmp$app_label, 12), geometry = abbreviate(cmp$geom_label, 12)))

sec("3. The genuine conflicts")
dis <- cmp %>% filter(conflict) %>%
  mutate(kind = case_when(
    app_label == "DOT" ~ "app says DOT, trajectory is a full-size line or circle",
    geom_label == "DOT" ~ "app names a shape, trajectory is a tap",
    grepl("CIRCLE", app_label) & grepl("CIRCLE", geom_label) ~ "rotation direction only",
    grepl("LINE", app_label) & grepl("LINE", geom_label) ~ "line orientation only",
    TRUE ~ "line vs circle"))
print(dis %>% group_by(kind) %>%
        summarise(n = n(), median_span = round(median(span)), median_ms = round(median(draw_ms)),
                  median_pts = median(n_pts), scored_CORRECT = sum(outcome == "CORRECT"),
                  scored_WRONG = sum(outcome == "WRONG_SHAPE"), .groups = "drop") %>%
        arrange(desc(n)) %>% as.data.frame())

cat(sprintf("\nconflicts affect %d of %d trials (%.1f%%) and %d of %d patients\n",
            n_distinct(dis$trial_id), n_distinct(A$trial_id),
            100 * n_distinct(dis$trial_id) / n_distinct(A$trial_id),
            n_distinct(dis$patientcode), n_distinct(A$patientcode)))
cat("\nmost affected patients:\n")
print(dis %>% count(patientcode, sort = TRUE) %>% head(8) %>% as.data.frame())

sec("4. Does an unrecognized stroke corrupt the next stroke's label?")
cat("(the app 3.0.0 stale-label pattern found in the August 2026 sessions)\n\n")
print(A %>% group_by(trial_id) %>%
        mutate(next_conflict = lead(conflict), has_next = !is.na(lead(app_label))) %>%
        ungroup() %>% filter(has_next, !is.na(next_conflict)) %>%
        mutate(after = ifelse(app_label == "NOT_RECOGNIZED", "after an unrecognized stroke",
                              "after a recognized stroke")) %>%
        group_by(after) %>%
        summarise(n = n(), next_conflicted = sum(next_conflict),
                  pct = sprintf("%.2f%%", 100 * mean(next_conflict)), .groups = "drop") %>%
        as.data.frame())
cat("\nconflicting strokes whose label equals the previous stroke's trajectory:\n")
print(dis %>% summarise(matches_previous_trajectory = sum(app_label == prev_geom, na.rm = TRUE),
                        of_total = n()) %>% as.data.frame())

sec("5. Unrecognized strokes: what did the patient actually draw?")
cat("(capture-intact strokes only)\n\n")
print(A %>% filter(app_label == "NOT_RECOGNIZED", capture_ok) %>%
        count(flag, geom_label, sort = TRUE) %>% as.data.frame())

write.csv(dis %>% select(trial_id, patientcode, hand, test_date, app_ver, event_idx, shapeTimestamp,
                         true_target, app_label, geom_label, outcome, kind, prev_app, prev_geom,
                         n_pts, draw_ms, capture_lag_ms, span, plen_span, dse_span, side_ratio),
          file.path(csvdir, "all_shapes_disagreements.csv"), row.names = FALSE)

cat("\nWritten:\n  ", file.path(csvdir, "all_shapes_geometry.csv"),
    "\n  ", file.path(csvdir, "all_shapes_disagreements.csv"), "\n", sep = "")
