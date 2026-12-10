# =============================================================================
# Motor Sequencing Pipeline v2 — Shared Setup
# Loads libraries, creates directories, defines shared constants & helpers.
# v2: Removes CV biomarkers (cv_reaction_time, cv_drawing_duration_adj)
# Source this at the top of every step script.
# =============================================================================

if (!exists(".pipeline_running")) rm(list = ls())
pdf(NULL)

library(jsonlite)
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
library(readxl)
library(lme4)
library(lmerTest)

set.seed(42)

# --- Project root ---
# Every path below is relative to motor_sequencing_v2/, which holds the whole
# pipeline: input_raw/ + input_frozen/ -> scripts/ -> output_clean/ ->
# manuscript_clean/. Run from there. For backwards compatibility with the old
# convention (running from the PARENT of motor_sequencing_v2) we step in.
if (!dir.exists("./output_clean") && dir.exists("./motor_sequencing_v2/output_clean")) {
  setwd("./motor_sequencing_v2")
  cat("Setup: stepped into motor_sequencing_v2/ (project root).\n")
}

# --- Input directories ---
# Raw study data (JSON exports, FileMaker xlsx, lookups). Copied in from
# ../input/; gitignored (large + real patient codes). See README.md "Raw inputs".
rawdir    <- "./input_raw"
# Immutable v1 CSVs the clinical-validation steps depend on. Copied in so the
# pipeline no longer reads ../output/ from the v1 tree. See input_frozen/README.md.
frozendir <- "./input_frozen"

# --- Output directories (v2) ---
# output_clean/ is the single canonical location for every published artifact.
# MS_OUTDIR redirects every output (used only by revision sensitivity reruns,
# e.g. scripts/revision/rev06_derivation_sensitivity.R); unset = output_clean.
outdir   <- Sys.getenv("MS_OUTDIR", "./output_clean")
figdir   <- file.path(outdir, "figures")             # diagnostic figures
rdsdir   <- file.path(outdir, "rds")                 # pipeline objects
csvdir   <- file.path(outdir, "csv")                 # analysis outputs
tabdir   <- file.path(outdir, "tables")              # manuscript tables
msfigdir <- file.path(outdir, "manuscript_figures")  # publication figures
deiddir  <- file.path(outdir, "data_deid")           # de-identified CSVs (for the deposit)
clindir  <- file.path(outdir, "data_clinical")       # same CSVs, real patient IDs (internal)
for (d in c(outdir, figdir, rdsdir, csvdir, tabdir, msfigdir, deiddir, clindir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# --- Shared constants ---
group_colors <- c("HD" = "#2ca02c", "RR-MS" = "#e67e22", "SP-MS" = "#1f77b4", "PP-MS" = "#9467bd")
group_levels <- c("HD", "RR-MS", "SP-MS", "PP-MS")
reliable_versions <- c("2.1.1", "2.1.2", "2.1.3")

# MSD theoretical maximum: 35 sequences (DLC at 1st-percentile speeds)
MSD_THEORETICAL_MAX <- 35

# Study devices: all testing used study-owned Google Pixel phones. Runs logged
# from any other phone model are excluded at extraction (step 01).
STUDY_DEVICE_PATTERN <- "^Pixel"

# Testing setting (step 05): a run is "clinic" (supervised, NIH Clinical Center)
# when an NIH neurological examination lies within +/- this many days of it
# (outpatient visits span up to two days); every other run is "remote"
# (unsupervised, at home).
CLINIC_WINDOW_DAYS <- 1

# Developer / QA test accounts that carry a participant-style code. Removed at
# extraction (step 01) by name, independently of the device filter. One account:
# its only records are left-hand runs on a Nokia 3.1 across successive app
# builds in July 2021 (verified 2026-11-30 across all NeuFun-TS exports).
TEST_ACCOUNTS <- character(0)   # developer test accounts (removed before release)

# v2: 7 biomarkers (CV of RT and CV of drawing duration removed)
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

# Short acronyms for compact displays (figures, tables)
bio_acronyms <- c("MSD", "Median RT", "iSMPT", "RTLa", "MET", "MSI", "SDI")

# Shape complexity spacing (empirically derived from HD data):
# Line sits at 38% of the Dot-to-Circle motor cost range, not 50%.
# x-values: Dot=0, Line=0.38, Circle=1
# MS_COMPLEXITY_LINE overrides the Line weight for the revision sensitivity reruns.
complexity_x <- c(Dot = 0, Line = as.numeric(Sys.getenv("MS_COMPLEXITY_LINE", "0.38")), Circle = 1)
complexity_xbar <- mean(complexity_x)  # 0.46

shape_abbrev <- c("DOT" = "DOT", "CIRCLE" = "CIR", "CIRCLE_ANTI_CLOCKWISE" = "CIR-AC",
                  "HORIZONTAL_LINE_LEFT_RIGHT" = "H-LR", "HORIZONTAL_LINE_RIGHT_LEFT" = "H-RL",
                  "VERTICAL_LINE_UP_DOWN" = "V-UD", "VERTICAL_LINE_DOWN_UP" = "V-DU",
                  "NOT_RECOGNIZED" = "N/R")
abbrev <- function(x) ifelse(is.na(x), "N/R", ifelse(x %in% names(shape_abbrev), shape_abbrev[x], x))
outcome_colors <- c("CORRECT" = "#2ca02c", "WRONG_SHAPE" = "#d62728", "UNRECOGNIZED" = "#7f7f7f")

cat("Setup loaded (v2: 7 biomarkers, no CV).\n")
