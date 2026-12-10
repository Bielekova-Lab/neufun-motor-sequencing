# Manuscript figure & table scripts — provenance

These are the scripts that generated the figures in
`manuscript_clean/figures/` (PLOS Digital Health submission).

## Source

Copied **verbatim** (byte-identical) on 2026-09-17 from:

    repo:    git@github.com:Bielekova-Lab/neufun-motor-sequencing.git
    commit:  80dd4e16f6b1c45538782030f68cd561ee2db367
    message: "Initial publication package: motor sequencing digital biomarkers"
    path:    scripts/figures/, scripts/tables/, scripts/00_setup.R,
             scripts/run_figures_tables.R

Do not edit these in place without noting the divergence here. If they need to
change, change them in the GitHub repo and re-copy, so the deposit stays the
single source of truth.

14 of the 15 files under `scripts/figures/` are byte-identical to the master. Four
files have been deliberately changed — see
[Deliberate divergences from the master](#deliberate-divergences-from-the-master).

## Why they were missing from `pipeline_clean/`

They were never stored here. The figure layer only ever existed alongside the
publication deposit's own copy of the pipeline. The local working copy at
`publication_package_clean/` had its `scripts/figures/` and `scripts/tables/`
emptied on disk while its git index still staged all 15 paths, and its
`.git/objects` was gutted (87 empty subdirectories, zero object files, zero
commits) — so the files looked tracked but were unrecoverable locally. GitHub
had them the whole time.

## How to run

Do not run these directly. They are step 12 of the pipeline:

    cd .../neufun_motorseq_gonogo        # the PARENT of motor_sequencing_v2
    Rscript motor_sequencing_v2/scripts/pipeline_clean/motorseq_run_all.R

or, for the figures and tables alone (steps 01–11 must have run first):

    Rscript motor_sequencing_v2/scripts/pipeline_clean/motorseq_12_figures_tables.R

Everything lands in `motor_sequencing_v2/output_clean/`.

### Why step 12 exists

Two working-directory conventions collide here. Pipeline steps 01–11 run from the
parent of `motor_sequencing_v2` and use `./motor_sequencing_v2/...` paths. The
figure layer came from the deposit, where every script starts with
`source("scripts/00_setup.R")` and upstream `00_setup.R` did `basedir <- getwd()` —
so those scripts only resolve when the working directory is a **deposit-shaped
root** (one containing `scripts/00_setup.R`, `data/`, and a populated
`output/rds/`).

`motorseq_12_figures_tables.R` bridges them without touching the 15 figure
scripts: it `setwd()`s into this folder, which *is* deposit-shaped, and passes the
canonical output location through the `MOTORSEQ_OUTPUT_CLEAN` environment
variable. It restores the previous working directory and environment on exit.

## Deliberate divergences from the master

Four files differ from the GitHub master: `00_setup.R`, `run_figures_tables.R`,
`tables/generate_tables.R`, and one of the 15 figure scripts
(`figures/fig3_group_separation.R`).

### 1. `scripts/00_setup.R` — path block

Upstream: `basedir <- getwd()`, writing to `<wd>/output/`. Now: `basedir` comes
from `MOTORSEQ_OUTPUT_CLEAN`, falling back to walking up to `output_clean/`, then
to the deposit-style default. This makes `output_clean/` the single canonical
folder, so figures and tables can never be built from a different cohort than the
pipeline that produced the manuscript's numbers.

`datadir` points at **`output_clean/data_clinical/`, not `data_deid/`.** This is
load-bearing. The pipeline's `rds/` objects are keyed by real `NDS`/`NIB` codes;
`data_deid/` holds the same tables in `PT001` space for the deposit. Joining
`data_deid/` against `output_clean/rds/` returns **zero rows silently**, and the
failure only surfaces much later — it first appeared as
`"not enough finite observations"` from `cor.test` inside `fig7_clinical_neurex.R`.
Step 12 guards the ID space explicitly before handing off.

### 2. `scripts/run_figures_tables.R` — now runs the tables

Upstream, the runner named `run_figures_tables.R` sourced only the figures;
`scripts/tables/generate_tables.R` was never invoked. That is why
`output_clean/tables/` held orphaned files no script regenerated. It now sources
the tables too and prints both `msfigdir` and `tabdir`.

Its timer variable was also renamed `t0` → `.figs_t0`. Both this script and
`motorseq_run_all.R` used `t0` in the global environment, so sourcing this one
reset the pipeline's start time and `run_all` under-reported total runtime as just
the figure layer's.

### 3. `scripts/tables/generate_tables.R` — Table 1 restored, ICC labels corrected

The submitted Table 1 has 8 columns and 9 rows; the master's `generate_tables.R`
emitted 4 data columns and 7 rows, and no script regenerated the submitted
version. It has been reconstructed and now reproduces the submitted
`table1_demographics.csv` **byte-for-byte** (md5 `8fc5ba67e122d3e72b6cd14f0fd6d283`).
The rules recovered:

- Cohort spans **seven** groups. The four analysis groups come from `ms_trials`;
  `NIND` / `OIND` / `CIS-RIS` exist only in `csv/sensitivity_other_diagnoses.csv`.
- Each patient's **earliest** test (`arrange(patientcode, test_date)` before
  `distinct`). Age, disease duration and EDSS are all anchored to that visit; an
  arbitrary row shifts every one of them.
- Trial counts come from `ms_trials_raw` (the only source covering the non-MS
  comparators) minus trials `ms_trials` marks `qc_status == "fail"`.
- `N` counts all patients, but the **Female** column and the trial counts exclude
  one HD participant (`[participant]`, female, age 70.5) whose every trial failed QC.
  That single exclusion is the whole of the "33 vs 34 HD" discrepancy: it explains
  `17/33`, `184/295`, HD trials `188/183`, total trials `1644/1603`, and the sex
  omnibus `p = 0.270` simultaneously. See the Table 1 footnote in the manuscript.

Also restored, having been dropped from the master: the `Interpretation` column of
Table S5, the `N (train)` / `N (test)` rows of Table S4, and the spelled-out iSMPT
label the tables use (`tab_labels`, kept separate from `bio_labels` so the figures
are unaffected).

**One intentional label change.** The submitted ICC table used a 5-tier scheme
(Excellent/Good/Moderate/Fair/Poor at 0.75/0.60/0.40/0.20). Its top two bands
match Cicchetti (1994), but it renamed 0.40–0.59 from *fair* to *moderate* and
invented a *fair* tier at 0.20–0.39, so ICCs of 0.31 and 0.26 read "Fair" where
Cicchetti says "Poor". `tableS2_icc_reliability.csv` now uses Cicchetti's four
bands, which is what the Methods cite and what the manuscript and supplement now
say; the ICCs, CIs, N and p are untouched. Three of seven rows change (Median RT,
RTLa, SDI). See `output_clean/tables/superseded_2026-07-23/README.md`.

### 4. `scripts/figures/fig3_group_separation.R` — ICC band labels in panel h

The only figure script that differs from the master. Panel h draws the Cicchetti
band names *inside* the PNG, next to the 0.40 / 0.60 / 0.75 threshold lines, so
they had to follow the same relabelling as Table S2:

    lines 147-149   "fair" / "moderate" / "good"  →  "fair" / "good" / "excellent"

The threshold lines themselves (line 135) are unchanged — only the text. The three
labels sit at y = 0.42 / 0.62 / 0.77, each just above the line that opens its band.
Verified by pixel diff against the pre-change render: 2606 of 4,390,250 pixels
(0.059%), all inside a 124×90 px box around the two renamed labels; no clipping and
no overlap with the data.

`fig4_ordinal_regression.R` needed no change. Its panel E has the same threshold
lines but no on-plot band names — those live only in the .docx caption.

## Verified reproduction

Running the deposit produces `output/manuscript_figures/*.png`. Against
`manuscript_clean/figures/` (the submitted set), 9 of 15 are **byte-identical**,
including one of the two ICC-bearing figures:

    fig4_ordinal_regression.png == fig7_ordinal_regression.png (paper Figure 4)

`fig3_group_separation.png` (paper Figure 3) was byte-identical to
`fig6_group_separation.png` until the Cicchetti relabelling; it now differs in
0.059% of pixels (2606 of 4,390,250), confined to a 124×90 px box at (925, 1492)
holding the two renamed band labels in panel h. See divergence 4 below.

The other 5 differ only typographically, because the deposited scripts were
ASCII-ified before release:

    fig5_luria                 "Diagnosis x Shape"  vs  "Diagnosis × Shape"
    fig8_clinical_functional   "R2 = 0.37"          vs  "R² = 0.37"
    sfigS2 panel A             "--" / "->"          vs  "—" / "→"
    sfigS2 panel B             trace stroke one shade lighter
    sfigS6_sensitivity         jitter dot placement only

All plotted values, statistics and geometry are unchanged (verified by pixel
diff: ≤2.8% of pixels, confined to glyphs and jitter).

## ICC threshold lines (Cicchetti 1994: poor <0.40, fair 0.40–0.59, good 0.60–0.74, excellent ≥0.75)

    figures/fig3_group_separation.R:135      geom_hline(yintercept = c(0.4, 0.6, 0.75))
    figures/fig3_group_separation.R:147-149  annotated "fair" / "good" / "excellent"
    figures/fig4_ordinal_regression.R:519    geom_hline(yintercept = c(0.6, 0.75))

0.40 is intentionally absent from fig4 panel E because that axis starts at 0.5.

## Known divergences from `pipeline_clean/`

The deposit is a restructured, **de-identified** copy of the clean pipeline
(`[participant]` → `PT001`), not a byte copy. Numbers agree where it matters:

- `icc_results.csv`, `icc_results_secondary.csv`, `group_separation.csv` —
  byte-identical between deposit and `output_clean/`.
- `biomarkers_*.csv` — differ only by patient ID; all 7 biomarker columns have
  `max|delta| = 0` across 479 rows.

Two divergences were open; **both are now resolved.**

1. **Clinical correlation CSVs — RESOLVED (v1 dependency frozen).**
   `output_clean/csv/{functional,neurex,mri}_correlations.csv` reported a fixed n
   per external variable (288 / 394 / 364) where the deposit's n varied by
   biomarker (116 / 155 / 151 …), with rho differing by up to 0.46. Cause:
   `motorseq_07_clinical_validation.R`, `motorseq_09_sensitivity.R` and
   `motorseq_09_mri_regional_composites.R` read **v1** paths under `./output/`,
   outside `motor_sequencing_v2` entirely.

   The two v1 CSVs the published Figures 6–8 depend on have been copied into
   `motor_sequencing_v2/input_frozen/` and all three reads repointed at
   `frozendir`. The published numbers are preserved bit-identically and the
   pipeline no longer reaches outside its own tree. See `input_frozen/README.md`.
   No `"./output/` reads remain in `pipeline_clean/*.R`.

2. **Table 1 — RESOLVED (generator reconstructed).** The submitted table now
   regenerates byte-for-byte, including all four columns the deposit's version
   omitted (disease duration, EDSS available, trials LH, trials RH). The HD
   N = 33-vs-34 split traced to a single QC-failed participant, not to data drift
   between deposit and pipeline — the data layer already agreed (`patient_diagnosis.csv`
   has HD = 34 in both). See
   [divergence 3](#3-scriptstablesgenerate_tablesr--table-1-restored-icc-labels-corrected).

   Disease duration reaches the figure layer as `disease_duration_years` in
   `patient_diagnosis.csv`, written by `motorseq_11_deidentify.R`. It is exported as
   an **interval, never an onset date** — a date would be identifying, the duration
   is not.

Four clean-pipeline scripts have no deposit counterpart: `motorseq_01_extract.R`,
`motorseq_05b_icc_lmm.R`, `motorseq_09_mri_regional_composites.R`,
`motorseq_09b_sensitivity_methods.R`.

## Revision 1 divergences (PLOS Digital Health PDIG-D-26-01713, 2026-11-19)

Made on branch `revision1-plos`; the GitHub deposit has not been updated yet, and must be re-synced at resubmission.

| File | Change |
|---|---|
| `scripts/00_setup.R` | Adds `add_msc_scores()` (MSC-2 / MSC-6 from the step-06b full-data weights) and `rev02_cors()` (participant-level correlations, BH within family, from `scripts/revision/rev02_clinical_correlations.R`). |
| `run_figures_tables.R` | Sources `fig4_composite_repeated_splits.R` instead of `fig4_ordinal_regression.R`. |
| `figures/fig4_composite_repeated_splits.R` | **New.** Figure 4 rebuilt on the 500 participant-level splits. |
| `figures/fig2_timing_decomposition.R` | The ε² and median labels were hard-coded. They are now computed: mixed-model R² (shape) from `rev04_A_timing_dissociation.csv`, and medians from the data. Strokes are labeled as the unit. |
| `figures/fig3_group_separation.R` | One point per participant; BH pairwise brackets; N per group. The ICC panel uses the mixed-model ICC (`rev03_icc_lmm.csv`) with the mean of 3 runs, and drops the unrestricted 10-run series. |
| `figures/fig5_luria.R` | Layout and titles as submitted, with these content changes: participant level and BH for a, c; c includes zero-error participants; e adds zero-error participants (x on the floor) with notes in the right corners; f is per participant (Monte Carlo chi-square p). The hard-coded b title statistic (F = 58.7) is now computed from a mixed model on the plotted strokes (strokes in hands in participants). b keeps the submitted linear axis, labeled "Drawing duration (ms)": raw per-shape drawing durations, before the complexity adjustment that defines MET. d is per participant: bars are mean per-participant error-type proportions, and the chi-square is on the participant-weighted table with a 10,000-permutation p (labels shuffled between participants). |
| `figures/fig6_clinical_mri.R`, `fig7_clinical_neurex.R`, `fig8_clinical_functional.R` | Heatmaps read the participant-level correlations; cells show BH q; titles give N participants. Figure 6b uses the Figure 5f participant-level quadrants (zero-error participants included); Figure 7b/c and 8b are participant level. MSC scores come from step 06b. |
| `tables/generate_tables.R` | Table 1: HD EDSS blanked; units in the column names (N participants; runs per hand). |
| all figures | Panel tags stay lowercase (a, b, c), as in the submitted figures. |

These figure scripts read `output_clean/revision/*.csv`, which `scripts/revision/rev02`, `rev03` and `rev04` produce. Run those before step 12. When the package is synced, they should become pipeline steps.
