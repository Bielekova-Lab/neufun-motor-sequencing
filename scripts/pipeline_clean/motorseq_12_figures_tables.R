# =============================================================================
# Step 12: Manuscript Figures & Tables
#
# Bridges the two working-directory conventions in this project.
#
# The pipeline steps (01-11) run from motor_sequencing_v2/ (the project root).
# The figure layer came from the publication deposit, where every script does
# source("scripts/00_setup.R") and 00_setup.R derived all paths from getwd() --
# so those scripts only resolve when the working directory is a deposit-shaped
# root.
#
# Rather than edit the 15 figure scripts (they stay byte-identical to the GitHub
# master, so the deposit remains the single source of truth for figure code), this
# step changes into manuscript_figures/, which is deposit-shaped, and passes the
# canonical output location through MOTORSEQ_OUTPUT_CLEAN. The figure layer's
# 00_setup.R reads that and points rdsdir/csvdir/tabdir/msfigdir/datadir at
# output_clean/ instead of <wd>/output/.
#
# Input:  rds/*.rds, csv/*.csv        (steps 01-10)
#         data_deid/*.csv             (step 11)
# Output: manuscript_figures/*.png    (15 publication figures)
#         tables/*.csv                (manuscript tables)
# =============================================================================

# Same backwards-compatible step-in as motorseq_00_setup.R, needed here because
# this line runs before setup is sourced.
if (!dir.exists("./output_clean") && dir.exists("./motor_sequencing_v2/output_clean")) {
  setwd("./motor_sequencing_v2")
}
source("scripts/pipeline_clean/motorseq_00_setup.R")

cat("\n", strrep("=", 70), "\n", sep = "")
cat("STEP 12: MANUSCRIPT FIGURES & TABLES\n")
cat(strrep("=", 70), "\n\n")

figroot <- normalizePath("scripts/pipeline_clean/manuscript_figures",
                         mustWork = TRUE)
outclean <- normalizePath(outdir, mustWork = TRUE)

cat("  figure scripts: ", figroot, "\n", sep = "")
cat("  output_clean:   ", outclean, "\n\n", sep = "")

# The figure layer reads clinical CSVs from data_clinical/ -- the real-ID mirror
# written by step 11. It must be data_clinical/ and not data_deid/: the rds
# objects are keyed by NDS/NIB codes, so PT-coded CSVs join to nothing.
needed <- c("clinical_neurex.csv", "mri_scores.csv", "patient_diagnosis.csv",
            "spatial_composites.csv", "example_trajectories.rds")
missing <- needed[!file.exists(file.path(clindir, needed))]
if (length(missing)) {
  stop("Missing clinical inputs (run motorseq_11_deidentify.R first):\n  ",
       paste(missing, collapse = "\n  "))
}

# Guard the ID space explicitly -- this is the failure mode that is silent
# otherwise (empty joins surface much later as "not enough finite observations").
chk <- readr::read_csv(file.path(clindir, "clinical_neurex.csv"),
                       show_col_types = FALSE, n_max = 200)
if (!any(grepl("^(NIB|NDS|PT\\d)", chk$patientcode))) {   # PT: publication package
  stop("data_clinical/clinical_neurex.csv is not in the pipeline's ID space; ",
       "re-run motorseq_11_deidentify.R.")
}

old_wd <- getwd()
old_env <- Sys.getenv("MOTORSEQ_OUTPUT_CLEAN", unset = NA)
on.exit({
  setwd(old_wd)
  if (is.na(old_env)) Sys.unsetenv("MOTORSEQ_OUTPUT_CLEAN")
  else Sys.setenv(MOTORSEQ_OUTPUT_CLEAN = old_env)
}, add = TRUE)

Sys.setenv(MOTORSEQ_OUTPUT_CLEAN = outclean)
setwd(figroot)
source("scripts/run_figures_tables.R")

cat("\n=== STEP 12 COMPLETE ===\n")
