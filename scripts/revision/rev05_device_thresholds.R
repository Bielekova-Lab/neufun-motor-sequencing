# =============================================================================
# Revision 1 — rev05: devices, touch sampling and the physical size of the
# shape recognizer's pixel thresholds (Reviewer 2 points 3-4; Editor 3).
# Screen geometry is read from each run's logged metaData.DEVICE string
# (xdpi, ydpi, densityDpi, widthPixels, heightPixels). Touch sampling interval
# is the median gap between consecutive logged touch points within a stroke.
# Run from motor_sequencing_v2/.  Output: output_clean/revision/rev05_devices.csv
# =============================================================================
suppressMessages({library(dplyr); library(readr); library(stringr); library(jsonlite)})
trials <- readRDS("output_clean/rds/ms_trials.rds") %>% filter(qc_status != "fail")
recs <- c(readRDS("output_clean/rds/ms_lh_raw.rds"), readRDS("output_clean/rds/ms_rh_raw.rds"))
num <- function(s, key) as.numeric(str_match(s, paste0(key, "=([0-9.]+)"))[, 2])
dev <- bind_rows(lapply(recs, function(r) {
  s <- r$metaData$DEVICE %||% ""
  pd <- r$pointData
  dt <- if (is.data.frame(pd) && "pointsDrawn" %in% names(pd)) unlist(lapply(pd$pointsDrawn, function(p)
    if (is.data.frame(p) && nrow(p) > 1) diff(as.numeric(p$ts)) else NULL)) else NULL
  dt <- dt[dt > 0]
  tibble(trial_id = r$trial_id, model = trimws(str_match(s, "model=([^;]+)")[, 2]),
         xdpi = num(s, "xdpi"), ydpi = num(s, "ydpi"), density_dpi = num(s, "densityDpi"),
         width_px = num(s, "widthPixels"), height_px = num(s, "heightPixels"),
         median_dt_ms = if (length(dt)) median(dt) else NA_real_)
})) %>% distinct(trial_id, .keep_all = TRUE)
d <- trials %>% dplyr::select(trial_id, patientcode, analysis_group) %>% inner_join(dev, by = "trial_id")
px_to_mm <- function(px, dpi) 25.4 * px / dpi
tab <- d %>% group_by(model) %>%
  summarise(runs = n(), participants = n_distinct(patientcode),
            HD = sum(analysis_group == "HD"), RR_MS = sum(analysis_group == "RR-MS"),
            SP_MS = sum(analysis_group == "SP-MS"), PP_MS = sum(analysis_group == "PP-MS"),
            resolution = paste0(median(width_px, na.rm = TRUE), " x ", median(height_px, na.rm = TRUE)),
            xdpi = median(xdpi, na.rm = TRUE), ydpi = median(ydpi, na.rm = TRUE),
            screen_w_mm = px_to_mm(median(width_px, na.rm = TRUE), median(xdpi, na.rm = TRUE)),
            screen_h_mm = px_to_mm(median(height_px, na.rm = TRUE), median(ydpi, na.rm = TRUE)),
            sampling_ms = median(median_dt_ms, na.rm = TRUE),
            sampling_ms_p05 = quantile(median_dt_ms, .05, na.rm = TRUE),
            sampling_ms_p95 = quantile(median_dt_ms, .95, na.rm = TRUE),
            dot_70px_mm = px_to_mm(70, xdpi), dot_path_100px_mm = px_to_mm(100, xdpi),
            line_min_170px_mm = px_to_mm(170, xdpi), line_band_150px_mm = px_to_mm(150, xdpi),
            .groups = "drop") %>% arrange(desc(runs))
write_csv(tab, "output_clean/revision/rev05_devices.csv")
print(as.data.frame(tab %>% mutate(across(where(is.numeric), ~ round(.x, 1)))))
