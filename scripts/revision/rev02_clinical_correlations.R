# =============================================================================
# Revision 1 — rev02: clinical, MRI and cognitive correlations with the
# participant as the unit (Reviewer 3 point 1 and "additional": MRI rho not
# strong; Reviewer 1: interpretation scale; Reviewer 3 point 5: multiplicity;
# Reviewer 3 point 3 / Editor 2: age).
#
# The three published heatmaps (Figures 6A, 7A, 8A) used one row per
# patient-HAND, so each participant's MRI / EDSS / SDMT entered twice. Here the
# matching and complete-case rules of the figure scripts are reproduced
# exactly, then:
#   hand level         - as published (for the comparison column)
#   participant level  - biomarkers and composites averaged over the hands that
#                        entered the complete-case set; outcome averaged likewise
#   age-adjusted       - partial Spearman (ranks residualized on age)
#   95% CI             - participant bootstrap (B = 2000)
#   multiplicity       - Benjamini-Hochberg within each heatmap (family)
# Coefficients are oriented: positive = worse task performance with worse
# disease. MSC-2 / MSC-6 use the deployable full-data weights of step 06b.
#
# Run from motor_sequencing_v2/.  Output: output_clean/revision/rev02_*.csv
# =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(readr); library(purrr)})
set.seed(20261119)
B <- 2000
rdsdir <- "output_clean/rds"; datadir <- "output_clean/data_clinical"; revdir <- "output_clean/revision"

ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))
ors <- readRDS(file.path(rdsdir, "ordinal_repeated_splits.rds"))
score <- function(df, model) {
  ct <- ors$coefficients %>% filter(model == !!model)
  X <- as.matrix(df[, ct$term]); lp <- as.numeric(X %*% ct$beta_raw)
  lp[!stats::complete.cases(X)] <- NA; lp
}
ms_first <- ms_first %>% mutate(msc2 = score(cur_data(), "MSC2"), msc6 = score(cur_data(), "MSC6"))

all_bios <- c("norm_seq_impairment", "median_reaction_time_ms", "min_reaction_time_ms",
              "RTLa", "median_drawing_duration_adj", "MSI", "SDI")
bio_cols <- c(all_bios, "msc2", "msc6")
bio_lab <- c(norm_seq_impairment = "MSD", median_reaction_time_ms = "Median RT",
             min_reaction_time_ms = "iSMPT", RTLa = "RTLa", median_drawing_duration_adj = "MET",
             MSI = "MSI", SDI = "SDI", MSI_nofloor = "MSI (no floor)", SDI_nofloor = "SDI (no floor)",
             msc2 = "MSC-2", msc6 = "MSC-6")
ms_only <- c("RR-MS", "SP-MS", "PP-MS")

# ------------------------------------------------------------- families -----
mri <- read_csv(file.path(datadir, "mri_scores.csv"), show_col_types = FALSE) %>%
  distinct(trial_id, .keep_all = TRUE)
fam_mri <- ms_first %>% left_join(mri, by = "trial_id") %>%
  filter(analysis_group %in% ms_only) %>%
  mutate(infratentorial_atrophy_composite = lesion_atrophy_brainstem_score +
           lesion_atrophy_cerebellum_score + lesion_atrophy_medulla_score)
mri_out <- c(comris_ctd = "COMRIS-CTD", atrophy_severity_score = "Supratentorial atrophy",
             t2_lesion_load_score = "Supratentorial T2 lesion load",
             infratentorial_atrophy_composite = "Infratentorial atrophy",
             lesion_atrophy_brainstem_score = "Brainstem atrophy",
             lesion_atrophy_cerebellum_score = "Cerebellum atrophy",
             lesion_atrophy_medulla_score = "Medulla atrophy")
# The figure script's complete-case set requires every MRI variable it loads
mri_cc_vars <- c("comris_ctd", "atrophy_severity_score", "t2_lesion_load_score",
                 "lesion_load_brainstem_score", "lesion_load_cerebellum_score", "lesion_load_medulla_score",
                 "lesion_atrophy_brainstem_score", "lesion_atrophy_cerebellum_score",
                 "lesion_atrophy_medulla_score")

clinic <- read_csv(file.path(datadir, "clinical_neurex.csv"), show_col_types = FALSE) %>%
  mutate(clinic_date = as.Date(clinic_date))
neurex_panels <- grep("^NeurEx_Panel_[0-9]+$", names(clinic), value = TRUE)
matched <- ms_first %>% mutate(test_date_d = as.Date(test_date)) %>%
  inner_join(clinic, by = "patientcode", relationship = "many-to-many") %>%
  mutate(date_diff = abs(as.numeric(test_date_d - clinic_date))) %>%
  filter(date_diff <= 7) %>%
  group_by(patientcode, hand) %>% slice_min(date_diff, n = 1, with_ties = FALSE) %>% ungroup() %>%
  filter(analysis_group %in% ms_only)
clin_out <- c(edss = "EDSS", snrs = "(-) SNRS", combiwise = "CombiWISE", neurex_total = "NeurEx total",
              NeurEx_Panel_01 = "NeurEx Cognitive", NeurEx_Panel_02 = "NeurEx Pupils/Vision",
              NeurEx_Panel_07 = "NeurEx Pyramidal/Motor", NeurEx_Panel_08 = "NeurEx UE strength",
              NeurEx_Panel_12 = "NeurEx Cerebellar")
clin_cc_vars <- c("edss", "snrs", "combiwise", "neurex_total", neurex_panels)

spatial <- read_csv(file.path(datadir, "spatial_composites.csv"), show_col_types = FALSE) %>%
  transmute(patientcode, spatial_date = as.Date(date), duration_adjusted_one, min_time_one,
            duration_adjusted_two, min_time_two, spatial_composite_wTIME,
            spatial_composite_withoutTIME, spatial_predicted_sdmt) %>%
  filter(!is.na(spatial_composite_wTIME) | !is.na(spatial_composite_withoutTIME))
sp_match <- ms_first %>% mutate(test_date_d = as.Date(test_date)) %>%
  dplyr::select(patientcode, hand, test_date_d) %>%
  inner_join(spatial, by = "patientcode", relationship = "many-to-many") %>%
  filter(test_date_d == spatial_date) %>% dplyr::select(-test_date_d, -spatial_date) %>% distinct()
fam_func <- matched %>% left_join(sp_match, by = c("patientcode", "hand"))
func_out <- c(sdmt_score = "(-) SDMT", duration_adjusted_one = "StaticSRLa",
              min_time_one = "Static iSMPT-S", duration_adjusted_two = "DynamicSRLa",
              min_time_two = "Dynamic iSMPT-S", spatial_composite_wTIME = "Spatial memory composite",
              spatial_predicted_sdmt = "(-) Spatial predicted SDMT")
flip <- c("snrs", "sdmt_score", "spatial_predicted_sdmt")

families <- list(
  MRI = list(data = fam_mri, cc = mri_cc_vars, out = mri_out),
  Clinical = list(data = matched, cc = clin_cc_vars, out = clin_out),
  Cognitive = list(data = fam_func, cc = names(func_out), out = func_out))

# ------------------------------------------------------------- engine -------
oriented <- function(x, v) if (v %in% flip) -x else x
rank_resid <- function(x, age) resid(lm(rank(x) ~ rank(age)))

pair_stats <- function(bx, oy, age, boot = TRUE) {
  ok <- is.finite(bx) & is.finite(oy) & is.finite(age)
  bx <- bx[ok]; oy <- oy[ok]; age <- age[ok]; n <- length(bx)
  if (n < 10) return(NULL)
  ct <- suppressWarnings(cor.test(bx, oy, method = "spearman", exact = FALSE))   # exact algorithm underflows to p = 0
  pr <- cor(rank_resid(bx, age), rank_resid(oy, age))
  pr_p <- 2 * pt(-abs(pr * sqrt((n - 3) / (1 - pr^2))), df = n - 3)
  ci <- c(NA, NA)
  if (boot) {
    bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE); suppressWarnings(cor(bx[i], oy[i], method = "spearman")) })
    ci <- quantile(bs, c(.025, .975), na.rm = TRUE)
  }
  tibble(n = n, rho = unname(ct$estimate), p = ct$p.value, rho_lo = ci[1], rho_hi = ci[2],
         partial_rho_age = pr, partial_p_age = pr_p)
}

run_family <- function(fname, fam) {
  d <- fam$data %>%
    filter(if_all(all_of(intersect(fam$cc, names(fam$data))), ~ !is.na(.x) & is.finite(.x)),
           if_all(all_of(all_bios), ~ !is.na(.x) & is.finite(.x)),
           !is.na(msc2), !is.na(msc6))
  for (v in names(fam$out)) d[[v]] <- oriented(d[[v]], v)
  d <- d %>% mutate(MSI_nofloor = ifelse(MSI > -3, MSI, NA), SDI_nofloor = ifelse(SDI > -3, SDI, NA))
  bios <- c(bio_cols, "MSI_nofloor", "SDI_nofloor")
  # participant level: mean over the hands in the complete-case set
  p <- d %>% group_by(patientcode, analysis_group) %>%
    summarise(across(all_of(c(bios, names(fam$out))), ~ mean(.x, na.rm = TRUE)),
              age = mean(age_at_test), n_hands = n(), .groups = "drop") %>%
    mutate(across(all_of(bios), ~ ifelse(is.nan(.x), NA, .x)))
  cat(sprintf("  %-10s complete-case: %d hands from %d participants\n", fname, nrow(d), nrow(p)))
  grid <- expand_grid(biomarker = bios, outcome = names(fam$out))
  pmap_dfr(grid, function(biomarker, outcome) {
    h <- pair_stats(d[[biomarker]], d[[outcome]], d$age_at_test, boot = FALSE)
    q <- pair_stats(p[[biomarker]], p[[outcome]], p$age, boot = TRUE)
    if (is.null(h) || is.null(q)) return(NULL)
    tibble(family = fname, biomarker_var = biomarker, outcome_var = outcome,   # codes first:
           biomarker = bio_lab[[biomarker]], outcome = fam$out[[outcome]],    # tibble() is sequential
           n_hands = h$n, rho_hands = h$rho, p_hands = h$p,
           n_participants = q$n, rho = q$rho, rho_lo = q$rho_lo, rho_hi = q$rho_hi, p = q$p,
           partial_rho_age = q$partial_rho_age, partial_p_age = q$partial_p_age)
  }) %>% mutate(q_BH = p.adjust(p, "BH"), partial_q_BH = p.adjust(partial_p_age, "BH"))
}

res <- bind_rows(imap(families, ~ run_family(.y, .x)))
strength <- function(r) cut(abs(r), c(-Inf, .1, .4, .7, Inf), right = FALSE,
                            labels = c("negligible", "weak", "moderate", "strong"))
res <- res %>% mutate(strength = strength(rho))
write_csv(res, file.path(revdir, "rev02_correlations_participant_level.csv"))

# ------------------------------------------------------------- summaries ----
cat("\nKey pairs (participant level; 95% CI; age-adjusted partial rho):\n")
key <- res %>% filter(biomarker %in% c("MSD", "Median RT", "MSC-2"),
                      outcome %in% c("COMRIS-CTD", "Supratentorial atrophy", "Infratentorial atrophy",
                                     "EDSS", "CombiWISE", "NeurEx total", "NeurEx Cognitive",
                                     "(-) SDMT", "Spatial memory composite"))
print(as.data.frame(key %>% transmute(outcome, biomarker, N = n_participants, hands = n_hands,
  rho_hands = round(rho_hands, 2), rho = round(rho, 2), CI = sprintf("%.2f-%.2f", rho_lo, rho_hi),
  q = signif(q_BH, 2), partial = round(partial_rho_age, 2), partial_q = signif(partial_q_BH, 2))), row.names = FALSE)

fam_sum <- res %>% group_by(family) %>%
  summarise(n_pairs = n(), n_participants = paste(range(n_participants), collapse = "-"),
            n_hands = paste(range(n_hands), collapse = "-"),
            rho_range = sprintf("%.2f to %.2f", min(rho), max(rho)),
            sig_BH = sum(q_BH < 0.05), sig_BH_age_adj = sum(partial_q_BH < 0.05),
            n_moderate_or_more = sum(abs(rho) >= .4), .groups = "drop")
cat("\nPer-family summary:\n"); print(as.data.frame(fam_sum))
write_csv(fam_sum, file.path(revdir, "rev02_family_summary.csv"))
