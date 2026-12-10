# Pipeline steps 02-10. Step 12 (figures and tables) runs later in run_package.sh,
# after the revision analyses, whose outputs several figures read.
.pipeline_running <- TRUE
P <- function(f) file.path("scripts/pipeline_clean", f)
for (s in c("02_correction", "03_timing", "04_sequences_throughput", "05_biomarkers_qc",
            "06_ordinal_regression", "06b_repeated_splits", "07_clinical_validation",
            "08_luria_analyses", "09_sensitivity", "09_mri_regional_composites",
            "09b_sensitivity_methods", "10_export"))
  source(P(paste0("motorseq_", s, ".R")))
cat("Pipeline steps 02-10 complete.\n")
