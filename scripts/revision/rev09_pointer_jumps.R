# =============================================================================
# Revision 1 — rev09: data audit for pointer switches (Reviewer 2, point 3:
# multi-touch / palm rejection).
#
# The app records only Android's primary pointer (event.x / event.y). If the
# drawing finger lifts while a second contact (e.g., another finger) stays down,
# Android promotes that contact to primary and the stored trace would jump to it
# within one sampling interval (~17 ms at 60 Hz). A finger cannot cover several
# centimeters between two consecutive frames, so such a switch leaves an
# implausibly large single step inside one stroke.
#
# For every stroke of every extracted run: step length between consecutive
# stored points (px, converted to mm with the run's xdpi/ydpi), time step, and
# speed. A step is flagged as a candidate jump when it is >= JUMP_MM long AND
# >= JUMP_RATIO times the stroke's median step (a fast but smooth stroke has
# uniformly long steps; a pointer switch is an isolated outlier).
#
# Run from motor_sequencing_v2/.  Output: output_clean/revision/rev09_*.csv
# =============================================================================
suppressMessages({library(dplyr); library(readr); library(stringr); library(purrr)})
JUMP_MM <- 15; JUMP_RATIO <- 5
revdir <- "output_clean/revision"
recs <- c(readRDS("output_clean/rds/ms_lh_raw.rds"), readRDS("output_clean/rds/ms_rh_raw.rds"))
# Audit the runs step 01 extracted (study accounts, study phones); the raw lists
# also hold records of non-study account codes that step 01 drops.
extracted <- readRDS("output_clean/rds/ms_trials_raw.rds") %>% dplyr::distinct(trial_id, patientcode)
trials <- readRDS("output_clean/rds/ms_trials.rds") %>%
  dplyr::select(trial_id, analysis_group, qc_status)
recs <- recs[vapply(recs, function(r) r$trial_id %in% extracted$trial_id, TRUE)]
num <- function(s, key) as.numeric(str_match(s, paste0(key, "=([0-9.]+)"))[, 2])

steps <- map_dfr(recs, function(r) {
  pd <- r$pointData
  if (!is.data.frame(pd) || !"pointsDrawn" %in% names(pd)) return(NULL)
  s <- r$metaData$DEVICE %||% ""
  xdpi <- num(s, "xdpi"); ydpi <- num(s, "ydpi")
  map_dfr(seq_len(nrow(pd)), function(k) {
    p <- pd$pointsDrawn[[k]]
    if (!is.data.frame(p) || nrow(p) < 2) return(NULL)
    dx <- diff(as.numeric(p$x)); dy <- diff(as.numeric(p$y)); dt <- diff(as.numeric(p$ts))
    tibble(trial_id = r$trial_id, stroke = k, received = pd$shapeTypeReceived[k],
           n_pts = nrow(p), step = seq_along(dx),
           step_px = sqrt(dx^2 + dy^2), step_mm = sqrt((25.4 * dx / xdpi)^2 + (25.4 * dy / ydpi)^2),
           dt_ms = dt)
  })
}) %>% distinct()

steps <- steps %>% group_by(trial_id, stroke) %>%
  mutate(med_mm = median(step_mm), n_steps = n(),
         jump = step_mm >= JUMP_MM & step_mm >= JUMP_RATIO * pmax(med_mm, 0.05)) %>% ungroup()
strokes <- steps %>% group_by(trial_id, stroke, received, n_pts) %>%
  summarise(max_step_mm = max(step_mm), med_step_mm = first(med_mm),
            ratio = max(step_mm) / pmax(first(med_mm), 0.05),
            n_jump = sum(jump),
            # where the jump falls: the final step (at finger lift) or earlier
            jump_final_only = any(jump) && all(step[jump] == max(step)),
            jump_last5 = any(jump) && all(step[jump] > max(step) - 5),
            first_jump_dt_ms = if (any(jump)) dt_ms[jump][1] else NA_real_,
            first_jump_mm = if (any(jump)) step_mm[jump][1] else NA_real_,
            # what the trace does after the first jump: samples left before
            # lift, and how far they travel (a stationary second contact
            # stays put; a drawing finger keeps moving)
            n_after_jump = if (any(jump)) n_steps[1] - which(jump)[1] + 1L else NA_integer_,
            path_after_jump_mm = if (any(jump)) sum(step_mm[seq_along(step_mm) > which(jump)[1]]) else NA_real_,
            max_dt_ms = max(dt_ms), .groups = "drop") %>%
  left_join(extracted, by = "trial_id") %>% left_join(trials, by = "trial_id") %>%
  mutate(analyzed = !is.na(analysis_group) & qc_status != "fail")

audit <- function(x) x %>% summarise(
  runs = n_distinct(trial_id), participants = n_distinct(patientcode), strokes = n(),
  steps = sum(n_pts - 1),
  max_step_mm_p50 = median(max_step_mm), max_step_mm_p99 = quantile(max_step_mm, .99),
  max_step_mm_p999 = quantile(max_step_mm, .999), max_step_mm_max = max(max_step_mm),
  strokes_step_ge_10mm = sum(max_step_mm >= 10), strokes_step_ge_15mm = sum(max_step_mm >= 15),
  strokes_step_ge_25mm = sum(max_step_mm >= 25),
  strokes_flagged = sum(n_jump > 0), runs_flagged = n_distinct(trial_id[n_jump > 0]),
  participants_flagged = n_distinct(patientcode[n_jump > 0]),
  flagged_final_step_only = sum(jump_final_only[n_jump > 0]),
  flagged_within_last5_steps = sum(jump_last5[n_jump > 0]),
  flagged_jump_within_one_frame = sum(first_jump_dt_ms[n_jump > 0] <= 20),
  flagged_not_recognized = sum(received[n_jump > 0] == "NOT_RECOGNIZED"),
  jump_mm_median = median(first_jump_mm[n_jump > 0]), jump_mm_min = min(first_jump_mm[n_jump > 0]),
  jump_mm_max = max(first_jump_mm[n_jump > 0]),
  flagged_jump_le_50mm = sum(first_jump_mm[n_jump > 0] <= 50),
  flagged_stationary_after = sum(n_after_jump[n_jump > 0] <= 4 & path_after_jump_mm[n_jump > 0] < 2),
  max_flagged_strokes_per_run = if (any(strokes_flagged <- x$n_jump > 0)) max(table(x$trial_id[strokes_flagged])) else 0L)
summ <- bind_rows(audit(strokes) %>% mutate(set = "all extracted runs", .before = 1),
                  audit(filter(strokes, analyzed)) %>% mutate(set = "analysis set (4 groups, QC not failed)", .before = 1))
cat("Pointer-switch audit:\n"); print(as.data.frame(t(summ)))
cat("\nFlagged strokes:\n")
flag <- strokes %>% filter(n_jump > 0) %>% arrange(desc(max_step_mm))
print(as.data.frame(flag %>% dplyr::select(trial_id, stroke, received, n_pts, max_step_mm, first_jump_dt_ms, jump_last5, n_after_jump, path_after_jump_mm, analysis_group, qc_status) %>%
                      mutate(across(where(is.numeric), ~ round(.x, 1)))), row.names = FALSE)
write_csv(summ, file.path(revdir, "rev09_pointer_jumps_summary.csv"))
write_csv(flag, file.path(revdir, "rev09_pointer_jumps_flagged.csv"))

# Sensitivity: primary first-run hands without the runs that contain a flagged
# stroke (participant-level MSD, as in the primary group comparison).
fl_ids <- flag$trial_id[flag$analyzed]
f <- readRDS("output_clean/rds/ms_first.rds")
sep_msd <- function(d) {
  p <- d %>% group_by(patientcode, analysis_group) %>%
    summarise(m = mean(norm_seq_impairment, na.rm = TRUE), .groups = "drop")
  a <- p$m[p$analysis_group == "HD"]; b <- p$m[p$analysis_group != "HD"]
  u <- suppressWarnings(wilcox.test(b, a, exact = FALSE))$statistic
  tibble(participants = nrow(p), r_HD_vs_MS = unname(2 * u / (length(a) * length(b)) - 1),
         kw_p = kruskal.test(p$m ~ p$analysis_group)$p.value)
}
sens <- bind_rows(sep_msd(f) %>% mutate(set = "primary first-run hands", .before = 1),
                  sep_msd(filter(f, !trial_id %in% fl_ids)) %>% mutate(set = "without flagged runs", .before = 1)) %>%
  mutate(flagged_hands = c(sum(f$trial_id %in% fl_ids), 0L))
cat("\nFirst-run hands with a flagged stroke:", sum(f$trial_id %in% fl_ids), "of", nrow(f), "\n")
print(table(f$analysis_group[f$trial_id %in% fl_ids]))
print(as.data.frame(sens))
write_csv(sens, file.path(revdir, "rev09_pointer_jumps_sensitivity.csv"))
