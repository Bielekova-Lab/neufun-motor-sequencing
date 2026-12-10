# =============================================================================
# Publication Figure: Cohort Overview (Clean, Post-HD-Outlier Removal)
# Revision 1: panel D omits HD; units in the axis labels (participants, runs).
# 4-panel figure showing:
#   A) Patient counts by diagnosis (7 groups)
#   B) Trial counts histogram grouped by diagnosis
#   C) Age distribution by diagnosis
#   D) EDSS distribution by diagnosis
# =============================================================================
source("scripts/00_setup.R")
library(patchwork)

set.seed(42)

# --- Shared constants (extended groups for this figure) ---
group_levels_ext <- c("HD", "RR-MS", "SP-MS", "PP-MS", "NIND", "OIND", "CIS/RIS")
group_colors_ext <- c(
  "HD"      = "#4CAF50",
  "RR-MS"   = "#FF9800",
  "SP-MS"   = "#2196F3",
  "PP-MS"   = "#9C27B0",
  "NIND"    = "#F44336",
  "OIND"    = "#795548",
  "CIS/RIS" = "#607D8B"
)

# =============================================================================
# 1. LOAD AND PREPARE DATA
# =============================================================================

# Clinical data for EDSS
clinical_neurex <- read_csv(file.path(datadir, "clinical_neurex.csv"), show_col_types = FALSE)

edss_data <- clinical_neurex %>%
  select(patientcode, clinic_date, edss) %>%
  filter(!is.na(edss)) %>%
  mutate(clinic_date = as.Date(clinic_date))

# Patient diagnosis data
patient_diagnosis <- read_csv(file.path(datadir, "patient_diagnosis.csv"), show_col_types = FALSE)

fm_clinical <- patient_diagnosis %>%
  select(patientcode, fm_sex = sex, diag_main = diagnosis) %>%
  distinct(patientcode, .keep_all = TRUE)

# Load trial data
ms_trials_main <- readRDS(file.path(rdsdir, "ms_trials.rds"))
ms_trials_raw_all <- readRDS(file.path(rdsdir, "ms_trials_raw.rds"))
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))

# Build extended group assignment
all_pts_trials <- ms_trials_raw_all %>%
  left_join(fm_clinical %>% select(patientcode, diag_main), by = "patientcode") %>%
  mutate(table1_group = case_when(
    patientcode %in% (ms_trials_main %>% filter(analysis_group == "HD") %>% pull(patientcode) %>% unique()) ~ "HD",
    patientcode %in% (ms_trials_main %>% filter(analysis_group == "RR-MS") %>% pull(patientcode) %>% unique()) ~ "RR-MS",
    patientcode %in% (ms_trials_main %>% filter(analysis_group == "SP-MS") %>% pull(patientcode) %>% unique()) ~ "SP-MS",
    patientcode %in% (ms_trials_main %>% filter(analysis_group == "PP-MS") %>% pull(patientcode) %>% unique()) ~ "PP-MS",
    diag_main == "NIND" ~ "NIND",
    diag_main == "OIND" ~ "OIND",
    diag_main %in% c("CIS", "RIS") ~ "CIS/RIS",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(table1_group)) %>%
  mutate(table1_group = factor(table1_group, levels = group_levels_ext))

# For main 4 groups, exclude 'fail' trials; keep suspect
main_trials_clean <- ms_trials_main %>%
  filter(qc_status != "fail") %>%
  mutate(table1_group = factor(as.character(analysis_group), levels = group_levels_ext))

# For NIND/OIND/CIS-RIS, use all raw trials
other_trials <- all_pts_trials %>%
  filter(table1_group %in% c("NIND", "OIND", "CIS/RIS"))

all_trials <- bind_rows(
  main_trials_clean %>% select(patientcode, hand, table1_group, age_at_test),
  other_trials %>% select(patientcode, hand, table1_group, age_at_test)
)

cat(sprintf("Total trials: %d, patients: %d\n", nrow(all_trials), n_distinct(all_trials$patientcode)))

# Patient-level data (first test per patient)
main_sex <- ms_first %>% distinct(patientcode, sex)

pts <- all_pts_trials %>%
  mutate(test_date_d = as.Date(test_date)) %>%
  arrange(patientcode, test_date_d) %>%
  distinct(patientcode, .keep_all = TRUE) %>%
  select(patientcode, table1_group, test_date_d, age_at_test) %>%
  left_join(main_sex, by = "patientcode") %>%
  left_join(fm_clinical %>% select(patientcode, fm_sex), by = "patientcode") %>%
  mutate(sex = coalesce(sex, fm_sex)) %>%
  select(-fm_sex)

# Match closest EDSS within 7 days of first test
pts_edss <- pts %>%
  left_join(edss_data, by = "patientcode", relationship = "many-to-many") %>%
  mutate(day_diff = abs(as.numeric(test_date_d - clinic_date))) %>%
  filter(day_diff <= 7) %>%
  group_by(patientcode) %>%
  slice_min(day_diff, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(patientcode, edss)

pts <- pts %>% left_join(pts_edss, by = "patientcode")

cat(sprintf("Patients with EDSS: %d / %d\n", sum(!is.na(pts$edss)), nrow(pts)))

# =============================================================================
# 2. PANEL A: Patient Counts by Diagnosis
# =============================================================================

patient_counts <- pts %>%
  count(table1_group) %>%
  mutate(table1_group = factor(table1_group, levels = group_levels_ext))

sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt
fig_w_mm <- 144
fig_h_mm <- 100

p_counts <- ggplot(patient_counts, aes(x = table1_group, y = n, fill = table1_group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n), vjust = -0.5, size = sz_8pt) +
  scale_fill_manual(values = group_colors_ext) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "N participants") +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8)
  )

# =============================================================================
# 3. PANEL B: Trial Counts Histogram Grouped by Diagnosis
# =============================================================================

trials_per_patient <- all_trials %>%
  count(patientcode, table1_group, name = "n_trials")

p_trials <- ggplot(trials_per_patient, aes(x = n_trials, fill = table1_group)) +
  geom_histogram(binwidth = 2, position = "stack", color = "white", linewidth = 0.2) +
  scale_fill_manual(values = group_colors_ext, name = "Diagnosis") +
  scale_x_continuous(breaks = seq(0, 30, 5), limits = c(0, 32)) +
  labs(x = "Runs per participant", y = "Count") +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = c(0.85, 0.75),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key.size = unit(0.25, "cm"),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    axis.title.x = element_text(margin = margin(t = -6 ))
  )

# =============================================================================
# 4. PANEL C: Age Distribution
# =============================================================================

p_age <- ggplot(pts, aes(x = age_at_test, fill = table1_group, color = table1_group)) +
  geom_density(alpha = 0.3, linewidth = 0.4) +
  scale_fill_manual(values = group_colors_ext) +
  scale_color_manual(values = group_colors_ext) +
  labs(x = "Age (years)", y = "Density") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "none",
        axis.title.x = element_text(margin = margin(t = -6)))

# =============================================================================
# 5. PANEL D: EDSS Distribution
# =============================================================================

# Revision 1 (Reviewer 1; editor's request in the companion paper): EDSS is not
# shown for HD. It is validated only in MS, and the NeurEx-derived values of the
# few HD examined reflect minor age-related findings (Table 1 footnote).
pts_edss_plot <- pts %>% filter(!is.na(edss), table1_group != "HD")

p_edss <- ggplot(pts_edss_plot, aes(x = table1_group, y = edss, fill = table1_group, color = table1_group)) +
  geom_violin(alpha = 0.3, linewidth = 0.3, scale = "width", width = 0.7) +
  geom_jitter(width = 0.12, alpha = 0.35, size = 0.5) +
  geom_boxplot(width = 0.2, alpha = 0.3, outlier.shape = NA, fill = "white", color = "black") +
  scale_fill_manual(values = group_colors_ext) +
  scale_color_manual(values = group_colors_ext) +
  labs(x = NULL, y = "EDSS") +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8)
  )

# =============================================================================
# 6. COMPOSE AND SAVE
# =============================================================================

fig <- (p_counts | p_trials) / (p_age | p_edss) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 10))

ggsave(file.path(msfigdir, "sfigS1_cohort_overview.png"), fig,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("\nSaved sfigS1_cohort_overview (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
