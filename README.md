# NeuFun-TS motor sequencing: reproducibility package

Code and de-identified data for

> Kosa P, Moghadam Ahmadi A, Kanu M, Mejia Y, Mekasha E, Steltzner C, Bielekova B. *Digitizing Luria's fist-edge-palm test: smartphone motor sequencing captures deficits in movement timing and execution in multiple sclerosis.* PLOS Digital Health (revised manuscript, PDIG-D-26-01713).

**Archived version:** https://doi.org/10.5281/zenodo.25242992 (Zenodo, release v1.0.0).

The package reproduces every analysis, table and figure of the revised manuscript and its supplement from the data in `data/` and `input_raw/`.

**Processing steps and parameters.** `scripts/pipeline_clean/PSEUDOCODE.md` describes every processing step, from the on-phone shape recognizer to the analysis datasets, together with a table of all parameters.

## Requirements

- R ≥ 4.3
- CRAN packages: `dplyr`, `tidyr`, `readr`, `readxl`, `purrr`, `tibble`, `stringr`, `ggplot2`, `patchwork`, `gridExtra`, `ggpubr`, `ggsignif`, `corrplot`, `irr`, `psych`, `lme4`, `lmerTest`, `MASS`, `ordinal`, `knitr`, `scales`, `magick`, `ragg`, `qpdf`, `jsonlite`, `writexl`

## How to run

```bash
bash run_package.sh
```

Run from the package root. The script:
1. copies the shipped inputs to `output_clean/`;
2. runs pipeline steps 02–10;
3. runs the revision analyses;
4. builds all figures and tables.

It takes about 30–40 minutes, dominated by the 500 repeated train–test splits and the bootstrap intervals. Each stage writes a log to `output_clean/logs/`.

## Outputs

| Location | Contents |
|---|---|
| `output_clean/manuscript_figures/` | Figures 1–8 and Supplementary Figures S1–S6 (PNG) |
| `manuscript_clean/Plos Digital Health revision 1/figures/` | Figures 1–8 as TIFF, Supplementary Figure S7 |
| `manuscript_clean/Plos Digital Health revision 1/tables/` | Supplementary Tables S1–S16 (one CSV per table and panel, plus all tables in one Markdown file) |
| `output_clean/tables/` | Table 1 |
| `output_clean/revision/`, `output_clean/csv/`, `output_clean/rds/` | Intermediate results of every analysis |

## Contents

| Path | What it is |
|---|---|
| `data/step01/` | One record per run (295 participants, 3,275 runs) with its strokes and, for each stroke, the timestamps of its touch samples. These are the outputs of pipeline step 01, which reads the raw app exports. |
| `data/clinical/` | Diagnosis, clinical scales (EDSS, SNRS, CombiWISE, NeurEx), MRI scores and spatial-memory composites; two example runs with full trajectories (Supplementary Figure S2). |
| `data/derived/` | Per-stroke geometry for the recognizer audit (Supplementary Table S16), the pointer-switch audit and hand dominance. Their sources (x/y touch coordinates, records of other projects) are not shared. |
| `input_raw/`, `input_frozen/` | The clinical export tables the pipeline reads, cut to the columns it uses. |
| `scripts/pipeline_clean/` | Pipeline steps 01–12, the figure and table layer (`manuscript_figures/`), and `PSEUDOCODE.md`. |
| `scripts/revision/` | Analyses added in revision (group separation, correlations, reliability and practice, stroke-level timing, devices, constants, EDSS ≥ 4, hand aggregation, supplementary tables, Figure 1 and Figure S7). |
| `scripts/package/` | The two helper scripts used by `run_package.sh`. |

Step 01 (`motorseq_01_extract.R`) and the code that derives the per-stroke geometry and the pointer-switch audit (`figures_tables/classify_all_shapes.R`, `revision/rev09_pointer_jumps.R`) are included for reference. They need the raw app exports with touch coordinates, so `run_package.sh` uses their shipped outputs instead.

## Data

Participant codes are anonymous (PT###) and all dates are shifted by a constant number of days, so intervals between visits are preserved.

## License

Code: MIT (`LICENSE`). Data: Creative Commons Attribution 4.0 International (`LICENSE-DATA`).
