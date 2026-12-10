#!/bin/bash
# Reproduce every analysis, table and figure of the revised manuscript from the
# de-identified data in this package. Run from the package root:
#   bash run_package.sh
# Each stage logs to output_clean/logs/; the script stops at the first failure.
# Total run time is about 30-40 minutes (the 500 repeated splits and the
# bootstrap intervals dominate).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p output_clean/logs
run() {  # run <label> <R file or R code>
  echo "[$(date +%H:%M:%S)] $1"
  if [[ "$2" == *.R ]]; then Rscript "$2" > "output_clean/logs/$1.log" 2>&1
  else Rscript -e "$2" > "output_clean/logs/$1.log" 2>&1; fi
}
run restore      scripts/package/restore_inputs.R
run pipeline     scripts/package/run_pipeline.R
for s in rev01_group_separation rev02_clinical_correlations rev03_reliability_practice \
         rev04_events_luria rev05_device_thresholds rev06_derivation_sensitivity \
         rev08_edss_cisris rev10_hand_aggregation; do
  run "$s" "scripts/revision/$s.R"
done
run figures_tables ".pipeline_running <- TRUE; source('scripts/pipeline_clean/motorseq_12_figures_tables.R')"
run supplementary_tables scripts/revision/rev07_supplementary_tables.R
run figure1          scripts/revision/figure1_composite.R
run export_figures   scripts/revision/export_revision_figures.R
run figure_s7        scripts/revision/figure_s7_circle_templates.R
echo "[$(date +%H:%M:%S)] done"
