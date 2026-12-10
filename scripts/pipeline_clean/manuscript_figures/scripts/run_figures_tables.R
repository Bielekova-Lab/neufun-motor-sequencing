# =============================================================================
# Motor Sequencing Publication Package — Generate All Manuscript Figures
# Assumes the pipeline has already been run and all RDS/CSV files exist.
# Sources each figure script in manuscript order.
# =============================================================================

.pipeline_running <- TRUE
source("scripts/00_setup.R")

.figs_t0 <- Sys.time()

cat("\n")
cat(strrep("=", 70), "\n")
cat("GENERATING MANUSCRIPT FIGURES\n")
cat(sprintf("Started: %s\n", format(.figs_t0, "%Y-%m-%d %H:%M:%S")))
cat(strrep("=", 70), "\n\n")

# --- Verify RDS files exist ---
required_rds <- c("ms_first.rds", "ms_trials.rds", "ms_timing.rds",
                  "ms_3_90d.rds", "icc_results.rds", "ordinal_model_results.rds",
                  "luria_analyses.rds", "corrected_events.rds")
missing_rds <- required_rds[!file.exists(file.path(rdsdir, required_rds))]
if (length(missing_rds) > 0) {
  stop(sprintf("Missing RDS files (run the full pipeline first):\n  %s",
               paste(missing_rds, collapse = "\n  ")))
}

cat("  RDS files verified. Proceeding with figure generation.\n\n")

# =============================================================================
# MAIN FIGURES (Figures 1-8; Figure 1 also includes app screenshots not
# generated here — only the biomarker definitions panel is code-generated)
# =============================================================================
cat(strrep("-", 70), "\n")
cat("MAIN FIGURES\n")
cat(strrep("-", 70), "\n\n")

source("scripts/figures/fig1_biomarker_definitions.R")
cat("  [done] Figure 1: Biomarker definitions\n")

source("scripts/figures/fig2_timing_decomposition.R")
cat("  [done] Figure 2: Timing decomposition\n")

source("scripts/figures/fig3_group_separation.R")
cat("  [done] Figure 3: Group separation + ICC\n")

source("scripts/figures/fig4_composite_repeated_splits.R")   # revision 1; replaces fig4_ordinal_regression.R
cat("  [done] Figure 4: Ordinal regression (MSC-2, MSC-6)\n")

source("scripts/figures/fig5_luria.R")
cat("  [done] Figure 5: Luria analyses\n")

source("scripts/figures/fig6_clinical_mri.R")
cat("  [done] Figure 6: Clinical MRI validation\n")

source("scripts/figures/fig7_clinical_neurex.R")
cat("  [done] Figure 7: Clinical NeurEx validation\n")

source("scripts/figures/fig8_clinical_functional.R")
cat("  [done] Figure 8: Clinical functional validation\n")

# =============================================================================
# SUPPLEMENTARY FIGURES (S1-S6)
# =============================================================================
cat("\n")
cat(strrep("-", 70), "\n")
cat("SUPPLEMENTARY FIGURES\n")
cat(strrep("-", 70), "\n\n")

source("scripts/figures/sfigS1_cohort_overview.R")
cat("  [done] S-Figure S1: Cohort overview\n")

source("scripts/figures/sfigS2_example_patients.R")
cat("  [done] S-Figure S2: Example patients\n")

source("scripts/figures/sfigS3_targeted_qc_filter.R")
cat("  [done] S-Figure S3: Targeted QC filter\n")

source("scripts/figures/sfigS4_difficulty_normalization.R")
cat("  [done] S-Figure S4: Difficulty normalization\n")

source("scripts/figures/sfigS5_correlation_matrix.R")
cat("  [done] S-Figure S5: Correlation matrix\n")

source("scripts/figures/sfigS6_sensitivity.R")
cat("  [done] S-Figure S6: Sensitivity analyses\n")

# =============================================================================
# TABLES
# DIVERGENCE from the GitHub deposit master (see ../PROVENANCE.md): upstream this
# runner was named run_figures_tables.R but never sourced the table generator, so
# output/tables/ went stale while the figures were regenerated. Sourced here.
# =============================================================================
cat("\n")
cat(strrep("-", 70), "\n")
cat("TABLES\n")
cat(strrep("-", 70), "\n\n")

source("scripts/tables/generate_tables.R")
cat("  [done] Manuscript tables\n")

# =============================================================================
# COMPLETION
# =============================================================================
elapsed <- round(as.numeric(difftime(Sys.time(), .figs_t0, units = "secs")), 1)

cat("\n")
cat(strrep("=", 70), "\n")
cat("FIGURE GENERATION COMPLETE\n")
cat(sprintf("  Elapsed time: %.1f seconds (%.1f minutes)\n", elapsed, elapsed / 60))
cat(sprintf("  Figures: %s\n", msfigdir))
cat(sprintf("  Tables:  %s\n", tabdir))
cat(strrep("=", 70), "\n")
