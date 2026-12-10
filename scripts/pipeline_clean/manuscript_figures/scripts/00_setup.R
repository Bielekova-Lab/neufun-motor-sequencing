# =============================================================================
# Motor Sequencing Pipeline — Shared Setup
# Loads libraries, creates directories, defines shared constants.
# Source this at the top of every step script.
# =============================================================================

if (!exists(".pipeline_running")) rm(list = ls())
pdf(NULL)

# --- Required packages ---
required_packages <- c("readr", "dplyr", "tidyr", "ggplot2", "purrr", "tibble",
                       "stringr", "gridExtra", "corrplot", "irr", "patchwork",
                       "ggpubr", "qpdf", "psych", "lme4", "lmerTest", "MASS",
                       "scales", "grid")

missing <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  stop(sprintf("Missing packages: %s\nInstall with: install.packages(c(%s))",
               paste(missing, collapse = ", "),
               paste(sprintf('"%s"', missing), collapse = ", ")))
}

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)
library(stringr)
library(gridExtra)
library(corrplot)
library(irr)
library(patchwork)
library(ggpubr)
library(qpdf)
library(psych)
library(lme4)
library(lmerTest)

set.seed(42)

# --- Directories -------------------------------------------------------------
# DIVERGENCE from the GitHub deposit master (see ../PROVENANCE.md). Upstream this
# was `basedir <- getwd()`, which required a deposit-shaped root and wrote to
# <wd>/output/. Here the figure layer reads and writes the clean pipeline's single
# canonical folder, motor_sequencing_v2/output_clean/, so figures and tables can
# never be built from a different cohort than the pipeline that produced the
# manuscript's numbers.
#
# `MOTORSEQ_OUTPUT_CLEAN` is set by motorseq_run_figures_tables.R. When absent
# (running a single figure script by hand), fall back to walking up from this
# file's location, then to the deposit-style default.
basedir <- Sys.getenv("MOTORSEQ_OUTPUT_CLEAN", unset = "")
if (!nzchar(basedir)) {
  # .../motor_sequencing_v2/scripts/pipeline_clean/manuscript_figures/scripts
  guess <- normalizePath(file.path(getwd(), "..", "..", "..", "..", "output_clean"),
                         mustWork = FALSE)
  basedir <- if (dir.exists(file.path(guess, "rds"))) guess else file.path(getwd(), "output")
}
if (!dir.exists(file.path(basedir, "rds"))) {
  stop("Cannot locate output_clean/rds. Run motorseq_run_figures_tables.R, or set ",
       "MOTORSEQ_OUTPUT_CLEAN to the output_clean path.\n  Tried: ", basedir)
}

outdir   <- basedir
rdsdir   <- file.path(outdir, "rds")
csvdir   <- file.path(outdir, "csv")
tabdir   <- file.path(outdir, "tables")
msfigdir <- file.path(outdir, "manuscript_figures")
# Clinical CSVs in the pipeline's own (real) ID space, so they join against
# rdsdir's objects. data_deid/ holds the identical tables in PT space for the
# deposit; joining THAT against output_clean/rds silently yields zero rows.
datadir  <- file.path(outdir, "data_clinical")

for (d in c(outdir, rdsdir, csvdir, tabdir, msfigdir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# --- Shared constants ---
group_colors <- c("HD" = "#2ca02c", "RR-MS" = "#e67e22",
                  "SP-MS" = "#1f77b4", "PP-MS" = "#9467bd")
group_levels <- c("HD", "RR-MS", "SP-MS", "PP-MS")
reliable_versions <- c("2.1.1", "2.1.2", "2.1.3")

# MSD theoretical maximum: 35 sequences
MSD_THEORETICAL_MAX <- 35

# 7 biomarkers
bio_vars <- c("norm_seq_impairment", "median_reaction_time_ms",
              "min_reaction_time_ms", "RTLa",
              "median_drawing_duration_adj", "MSI", "SDI")
bio_labels <- c("Motor Sequencing Deficit (MSD)",
                "Median Reaction Time (ms)",
                "iSMPT (ms)",
                "Reaction Time Latency adjusted (RTLa, ms)",
                "Motor Execution Time (MET)",
                "Motor Sequencing Index (MSI)",
                "Shape Drawing Index (SDI)")
bio_acronyms <- c("MSD", "Median RT", "iSMPT", "RTLa", "MET", "MSI", "SDI")

# Shape complexity spacing (empirically derived)
complexity_x <- c(Dot = 0, Line = 0.38, Circle = 1)
complexity_xbar <- mean(complexity_x)

shape_abbrev <- c("DOT" = "DOT", "CIRCLE" = "CIR", "CIRCLE_ANTI_CLOCKWISE" = "CIR-AC",
                  "HORIZONTAL_LINE_LEFT_RIGHT" = "H-LR", "HORIZONTAL_LINE_RIGHT_LEFT" = "H-RL",
                  "VERTICAL_LINE_UP_DOWN" = "V-UD", "VERTICAL_LINE_DOWN_UP" = "V-DU",
                  "NOT_RECOGNIZED" = "N/R")
abbrev <- function(x) ifelse(is.na(x), "N/R", ifelse(x %in% names(shape_abbrev), shape_abbrev[x], x))
outcome_colors <- c("CORRECT" = "#2ca02c", "WRONG_SHAPE" = "#d62728", "UNRECOGNIZED" = "#7f7f7f")

cat("Setup loaded (7 biomarkers).\n")

# --- Revision 1 helpers (DIVERGENCE from the deposit master; see ../PROVENANCE.md) ---
# MSC-2 / MSC-6 scored with the deployable full-data weights of step 06b
# (rds/ordinal_repeated_splits.rds); columns keep their historical names
# olr_severity (MSC-2) and msc6_severity (MSC-6).
add_msc_scores <- function(df) {
  co <- readRDS(file.path(rdsdir, "ordinal_repeated_splits.rds"))$coefficients
  sc <- function(m) {
    ct <- co[co$model == m, ]
    X <- as.matrix(df[, ct$term]); lp <- as.numeric(X %*% ct$beta_raw)
    lp[!stats::complete.cases(X)] <- NA_real_; lp
  }
  df$olr_severity <- sc("MSC2"); df$msc6_severity <- sc("MSC6"); df
}
# Participant-level Spearman correlations (BH within family) from
# scripts/revision/rev02_clinical_correlations.R, keyed by the figure scripts'
# variable names.
rev02_cors <- function(fam) {
  readr::read_csv(file.path(outdir, "revision", "rev02_correlations_participant_level.csv"),
                  show_col_types = FALSE) %>%
    dplyr::filter(family == fam) %>%
    dplyr::mutate(biomarker = dplyr::recode(biomarker_var, msc2 = "olr_severity", msc6 = "msc6_severity"),
                  external = outcome_var, p = q_BH, n = n_participants)
}
