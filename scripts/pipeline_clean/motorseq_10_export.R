# =============================================================================
# Step 10: Final Export — CSVs + Combined Manuscript PDF
# Exports all final datasets as CSVs and combines all figure PDFs into one
# master manuscript figure document.
#
# Input:  rds/*.rds (all final datasets)
#         figures/*.pdf (all generated figures)
# Output: csv/biomarkers_first_trial.csv
#         csv/biomarkers_first10.csv
#         csv/biomarkers_first3_90d.csv
#         csv/biomarkers_first10_90d.csv
#         csv/biomarkers_all_trials.csv
#         csv/icc_results.csv
#         csv/icc_results_secondary.csv
#         csv/group_separation.csv
#         figures/all_manuscript_figures.pdf
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")

cat(strrep("=", 70), "\n")
cat("STEP 10: FINAL EXPORT\n")
cat(strrep("=", 70), "\n\n")

# =============================================================================
# 1. LOAD ALL FINAL RDS FILES
# =============================================================================

ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))
ms_10 <- readRDS(file.path(rdsdir, "ms_10.rds"))
ms_3_90d <- readRDS(file.path(rdsdir, "ms_3_90d.rds"))
ms_10_90d <- readRDS(file.path(rdsdir, "ms_10_90d.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
icc_results <- readRDS(file.path(rdsdir, "icc_results.rds"))
icc_results_secondary <- readRDS(file.path(rdsdir, "icc_results_secondary.rds"))
group_stats <- readRDS(file.path(rdsdir, "group_stats.rds"))

cat("  Loaded all RDS files.\n")

# =============================================================================
# 2. EXPORT CSVs
# =============================================================================

write_csv(ms_first, file.path(csvdir, "biomarkers_first_trial.csv"))
write_csv(ms_10, file.path(csvdir, "biomarkers_first10.csv"))
write_csv(ms_3_90d, file.path(csvdir, "biomarkers_first3_90d.csv"))
write_csv(ms_10_90d, file.path(csvdir, "biomarkers_first10_90d.csv"))
write_csv(ms_trials, file.path(csvdir, "biomarkers_all_trials.csv"))
write_csv(icc_results, file.path(csvdir, "icc_results.csv"))
write_csv(icc_results_secondary, file.path(csvdir, "icc_results_secondary.csv"))
write_csv(group_stats, file.path(csvdir, "group_separation.csv"))

cat("  Exported CSVs:\n")
cat("    - biomarkers_first_trial.csv\n")
cat("    - biomarkers_first10.csv\n")
cat("    - biomarkers_first3_90d.csv\n")
cat("    - biomarkers_first10_90d.csv\n")
cat("    - biomarkers_all_trials.csv\n")
cat("    - icc_results.csv\n")
cat("    - icc_results_secondary.csv\n")
cat("    - group_separation.csv\n")

# =============================================================================
# 3. COMBINE ALL PDF FIGURES INTO MASTER MANUSCRIPT PDF
# =============================================================================
cat("\n  Combining figures into master PDF...\n")

# Ordered list of figures following the manuscript narrative:
# Sample overview -> QC -> biomarker distributions -> intercorrelation ->
# ICC -> learning -> outliers -> age -> ordinal (3 pages) ->
# clinical validation (heatmaps + scatters) -> Luria panel -> sensitivity
manuscript_pdf_order <- c(
  # --- Sample overview ---
  file.path(figdir, "01_sample_overview.pdf"),

  # --- Biomarker distributions ---
  file.path(figdir, "02_A_norm_seq_impairment.pdf"),
  file.path(figdir, "02_B_median_reaction_time_ms.pdf"),
  file.path(figdir, "02_C_min_reaction_time_ms.pdf"),
  file.path(figdir, "02_D_RTLa.pdf"),
  file.path(figdir, "02_E_median_drawing_duration_adj.pdf"),
  file.path(figdir, "02_F_MSI.pdf"),
  file.path(figdir, "02_G_SDI.pdf"),

  # --- Intercorrelation ---
  file.path(figdir, "03_intercorrelation.pdf"),

  # --- ICC (reliability) ---
  file.path(figdir, "05_icc.pdf"),

  # --- Learning effects ---
  file.path(figdir, "06_learning.pdf"),

  # --- Outliers ---
  file.path(figdir, "07_outliers.pdf"),

  # --- Age effects ---
  file.path(figdir, "08_age.pdf"),

  # --- Ordinal regression (3 pages) ---
  file.path(figdir, "ordinal_01_cohort_split.pdf"),
  file.path(figdir, "ordinal_02_biomarker_selection.pdf"),
  file.path(figdir, "ordinal_03_performance.pdf"),

  # --- Clinical validation (heatmaps + scatters) ---
  file.path(figdir, "09_mri_heatmap.pdf"),
  file.path(figdir, "10_mri_scatters.pdf"),
  file.path(figdir, "11_neurex_heatmap.pdf"),
  file.path(figdir, "12_neurex_scatters.pdf"),
  file.path(figdir, "12a_neurex_lateralized_heatmap.pdf"),
  file.path(figdir, "13_clinical_functional_heatmap.pdf"),
  file.path(figdir, "14_functional_scatters.pdf"),
  file.path(figdir, "15_bilateral_vs_ipsilateral_summary.pdf"),

  # --- Luria panel ---
  file.path(figdir, "fig_luria_panel.pdf"),

  # --- Sensitivity ---
  file.path(figdir, "sensitivity_other_diagnoses.pdf"),
  file.path(figdir, "sensitivity_methods.pdf")
)

# Flatten and filter to existing files
manuscript_pdf_order <- unlist(manuscript_pdf_order)
manuscript_pdf_order <- manuscript_pdf_order[file.exists(manuscript_pdf_order)]

if (length(manuscript_pdf_order) > 0) {
  master_pdf <- file.path(figdir, "all_manuscript_figures.pdf")
  qpdf::pdf_combine(manuscript_pdf_order, output = master_pdf)
  cat(sprintf("  Combined %d figures -> all_manuscript_figures.pdf\n", length(manuscript_pdf_order)))
} else {
  cat("  WARNING: No figure PDFs found to combine.\n")
}

cat("\n", strrep("=", 70), "\n")
cat("STEP 10 COMPLETE: Final export\n")
cat(sprintf("  CSVs:    %s\n", csvdir))
cat(sprintf("  Figures: %s\n", figdir))
cat(strrep("=", 70), "\n")
