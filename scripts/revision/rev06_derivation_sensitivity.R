# =============================================================================
# Revision 1 — rev06: sensitivity of the data-derived constants (Reviewer 3 pt 4)
#
#  1. Shape-complexity weight of the Line (Dot = 0, Circle = 1). The pipeline
#     uses 0.38, the position of the median Line drawing duration between the
#     Dot and Circle medians in healthy donors. Re-derived here from HD, from MS
#     and from everyone, with a participant-bootstrap 95% CI for HD.
#  2. Steps 02-05 rerun with alternative Line weights (equal spacing 0.50, a
#     lower 0.30, and the MS-derived and all-participant values) into separate
#     output folders (MS_OUTDIR), then compared with the primary run:
#     rank agreement of MSD / MET with the primary values, participant-level
#     group separation (KW p, r HD vs SP-MS) and single-run ICC (LMM).
#  3. MSD reference maximum (35): MSD = max - normalized sequences is an affine
#     transform, so every rank statistic is invariant to the constant; shown
#     numerically for max = 30 and 40.
#  4. Zero-error floor of MSI / SDI: the 0.001 floor vs a 0.5/n correction,
#     log10((errors + 0.5) / (denominator + 1)).
#
# Run from motor_sequencing_v2/.  Output: output_clean/revision/rev06_*.csv
# =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(readr); library(lme4); library(purrr)})
set.seed(20261119)
revdir <- "output_clean/revision"; main_rds <- "output_clean/rds"

# ------------------------------------------------------------- 1 ------------
timing <- readRDS(file.path(main_rds, "ms_timing.rds"))
trials <- readRDS(file.path(main_rds, "ms_trials.rds"))
ev <- timing %>% dplyr::select(trial_id, shape_category, drawing_duration_ms, in_complete_seq) %>%
  filter(shape_category %in% c("Dot", "Line", "Circle"), in_complete_seq %in% TRUE,
         is.finite(drawing_duration_ms), drawing_duration_ms > 0, drawing_duration_ms <= 3000) %>%
  inner_join(trials %>% filter(qc_status != "fail") %>% dplyr::select(trial_id, patientcode, analysis_group), by = "trial_id")
line_weight <- function(d) { m <- tapply(d$drawing_duration_ms, d$shape_category, median); unname((m["Line"] - m["Dot"]) / (m["Circle"] - m["Dot"])) }
w_hd <- line_weight(ev %>% filter(analysis_group == "HD"))
w_ms <- line_weight(ev %>% filter(analysis_group != "HD"))
w_all <- line_weight(ev)
hd_ids <- unique(ev$patientcode[ev$analysis_group == "HD"]); by_pt <- split(ev %>% filter(analysis_group == "HD"), ev$patientcode[ev$analysis_group == "HD"])
bs <- replicate(2000, line_weight(bind_rows(by_pt[sample(names(by_pt), replace = TRUE)])))
deriv <- tibble(source = c("HD (pipeline definition)", "MS", "all participants"),
                line_weight = c(w_hd, w_ms, w_all),
                lo = c(quantile(bs, .025), NA, NA), hi = c(quantile(bs, .975), NA, NA))
cat("1. Line weight re-derived (pipeline uses 0.38):\n"); print(as.data.frame(deriv %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
write_csv(deriv, file.path(revdir, "rev06_line_weight_derivation.csv"))

# ------------------------------------------------------------- 2 ------------
alts <- c(w030 = 0.30, w050 = 0.50, w_ms = round(w_ms, 3), w_all = round(w_all, 3))
run_alt <- function(tag, w) {
  od <- file.path(revdir, paste0("sens_line_", tag))
  dir.create(file.path(od, "rds"), recursive = TRUE, showWarnings = FALSE)
  for (f in c("ms_events_raw.rds", "ms_trials_raw.rds", "ms_lh_raw.rds", "ms_rh_raw.rds"))
    file.copy(file.path(main_rds, f), file.path(od, "rds", f), overwrite = TRUE)
  code <- paste0(".pipeline_running <- TRUE; for (s in c('02_correction','03_timing','04_sequences_throughput','05_biomarkers_qc')) ",
                 "source(file.path('scripts/pipeline_clean', paste0('motorseq_', s, '.R')))")
  st <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)),
                env = c(paste0("MS_OUTDIR=", od), paste0("MS_COMPLEXITY_LINE=", w)),
                stdout = file.path(od, "run.log"), stderr = file.path(od, "run.log"))
  if (st != 0) stop("sensitivity rerun failed: ", tag)
  readRDS(file.path(od, "rds", "ms_trials.rds"))
}
cat("\n2. Rerunning steps 02-05 with alternative Line weights...\n")
alt_trials <- imap(alts, function(w, tag) { cat("   ", tag, "=", w, "\n"); run_alt(tag, w) })
all_runs <- c(list(primary_038 = trials), alt_trials)

to_pt_first <- function(t) t %>% filter(qc_status != "fail") %>% group_by(patientcode, hand) %>%
  arrange(test_date) %>% slice(1) %>% ungroup()
rank_biserial <- function(a, b) { u <- suppressWarnings(wilcox.test(b, a, exact = FALSE))$statistic; unname(2 * u / (length(a) * length(b)) - 1) }
icc_lmm <- function(t, v) {
  d <- t %>% filter(qc_status != "fail") %>% group_by(patientcode, hand) %>% arrange(test_date) %>%
    filter(as.numeric(difftime(as.POSIXct(test_date, format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC"),
                               first(as.POSIXct(test_date, format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC")), units = "days")) <= 90) %>%
    slice_head(n = 3) %>% mutate(run = row_number()) %>% filter(n() >= 2) %>% ungroup() %>%
    mutate(y = .data[[v]]) %>% filter(is.finite(y))
  m <- suppressMessages(suppressWarnings(lmer(y ~ factor(run) + (1 | patientcode) + (1 | patientcode:hand), data = d)))
  vc <- as.data.frame(VarCorr(m)); s <- sum(vc$vcov[vc$grp != "Residual"]); s / (s + vc$vcov[vc$grp == "Residual"])
}
prim_first <- to_pt_first(trials)
comp <- imap_dfr(all_runs, function(t, tag) {
  f <- to_pt_first(t)
  map_dfr(c(MSD = "norm_seq_impairment", MET = "median_drawing_duration_adj"), function(v) {
    j <- prim_first %>% dplyr::select(trial_id, y0 = all_of(v)) %>% inner_join(f %>% dplyr::select(trial_id, y1 = all_of(v)), by = "trial_id")
    p <- f %>% group_by(patientcode, analysis_group) %>% summarise(y = mean(.data[[v]][is.finite(.data[[v]])]), .groups = "drop") %>% filter(is.finite(y))
    tibble(run = tag, line_weight = if (tag == "primary_038") 0.38 else alts[[tag]], biomarker = names(which(c(MSD = "norm_seq_impairment", MET = "median_drawing_duration_adj") == v)),
           rho_vs_primary = cor(j$y0, j$y1, method = "spearman", use = "complete.obs"),
           kw_p = kruskal.test(p$y ~ p$analysis_group)$p.value,
           r_HD_SPMS = rank_biserial(p$y[p$analysis_group == "HD"], p$y[p$analysis_group == "SP-MS"]),
           icc_single = icc_lmm(t, v))
  })
})
cat("\n   Primary (0.38) vs alternative weights:\n"); print(as.data.frame(comp %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
write_csv(comp, file.path(revdir, "rev06_line_weight_sensitivity.csv"))

# ------------------------------------------------------------- 3 ------------
p <- prim_first %>% group_by(patientcode, analysis_group) %>% summarise(ns = mean(normalized_sequences, na.rm = TRUE), .groups = "drop")
inv <- map_dfr(c(30, 35, 40), function(mx) {
  y <- mx - p$ns
  tibble(msd_max = mx, kw_p = kruskal.test(y ~ p$analysis_group)$p.value,
         r_HD_SPMS = rank_biserial(y[p$analysis_group == "HD"], y[p$analysis_group == "SP-MS"]))
})
cat("\n3. MSD reference maximum (participant level):\n"); print(as.data.frame(inv %>% mutate(across(where(is.numeric), ~ signif(.x, 4)))))
write_csv(inv, file.path(revdir, "rev06_msd_max_invariance.csv"))

# ------------------------------------------------------------- 4 ------------
t4 <- trials %>% mutate(n_rec = n_correct + n_wrong_shape, n_tot = n_correct + n_wrong_shape + n_unrecognized,
                        MSI_half = log10((n_wrong_shape + 0.5) / (n_rec + 1)),
                        SDI_half = log10((n_unrecognized + 0.5) / (n_tot + 1)))
f4 <- to_pt_first(t4)
floor_tab <- map_dfr(c(MSI = "MSI", `MSI (0.5/n)` = "MSI_half", SDI = "SDI", `SDI (0.5/n)` = "SDI_half"), function(v) {
  pp <- f4 %>% group_by(patientcode, analysis_group) %>% summarise(y = mean(.data[[v]][is.finite(.data[[v]])]), .groups = "drop") %>% filter(is.finite(y))
  tibble(kw_p = kruskal.test(pp$y ~ pp$analysis_group)$p.value,
         r_HD_SPMS = rank_biserial(pp$y[pp$analysis_group == "HD"], pp$y[pp$analysis_group == "SP-MS"]),
         icc_single = icc_lmm(t4, v))
}, .id = "biomarker")
cat("\n4. Zero-error floor (participant level; single-run ICC):\n"); print(as.data.frame(floor_tab %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
write_csv(floor_tab, file.path(revdir, "rev06_accuracy_floor.csv"))
