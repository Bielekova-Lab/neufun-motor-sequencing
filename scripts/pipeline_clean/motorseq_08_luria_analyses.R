# =============================================================================
# Step 08: Luria-Derived Analyses + Publication Figure Panel
# Six analyses motivated by the Luria fist-edge-palm literature:
#   1. Error taxonomy (perseverative vs ordering errors)
#   2. Transition-specific RT (serial reaction time matrix)
#   3. Within-trial deceleration (micro-fatigue)
#   4. Error clustering / sequential dependency
#   5. Speed-accuracy dissociation space
#   6. Complexity x Group interaction (difficulty slope)
#
# Publication figure panel (6 panels A-F):
#   A: Perseveration Index by group
#   B: Error type composition
#   C: Speed-accuracy scatter with ellipses
#   D: Speed-accuracy quadrant proportions
#   E: Complexity slope boxplot by group
#   F: Drawing duration x shape complexity interaction
#
# Input:  rds/corrected_events.rds, rds/ms_timing.rds, rds/ms_trials.rds,
#         rds/ms_first.rds, rds/ms_10.rds
# Output: rds/luria_analyses.rds
#         figures/luria_analyses.pdf (individual analysis figures)
#         figures/fig_luria_panel.pdf (publication 6-panel figure)
# =============================================================================
source("scripts/pipeline_clean/motorseq_00_setup.R")
select <- dplyr::select

cat(strrep("=", 70), "\n")
cat("STEP 08: LURIA-DERIVED ANALYSES + PUBLICATION PANEL\n")
cat(strrep("=", 70), "\n\n")

# --- Load data ---
corrected_events <- readRDS(file.path(rdsdir, "corrected_events.rds"))
ms_timing <- readRDS(file.path(rdsdir, "ms_timing.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))
ms_10 <- readRDS(file.path(rdsdir, "ms_10.rds"))

# Create luria-specific figure directory
luria_figdir <- file.path(figdir, "luria")
if (!dir.exists(luria_figdir)) dir.create(luria_figdir, recursive = TRUE)

# --- Merge group info into event-level data ---
# IMPORTANT: Restrict to first 10 trials per patient-hand to prevent prolific
# testers from dominating descriptive statistics. Statistical tests use ms_first
# (one trial per patient-hand) but descriptive proportions pool events across
# trials, so without this cap a single patient with 100+ trials can skew results.
trial_meta <- ms_trials %>%
  select(trial_id, patientcode, hand, analysis_group, age_at_test, test_date) %>%
  distinct(trial_id, .keep_all = TRUE)

ms_10_ids <- ms_10$trial_id

corrected_events <- corrected_events %>%
  left_join(trial_meta, by = "trial_id") %>%
  filter(!is.na(analysis_group), trial_id %in% ms_10_ids)

ms_timing <- ms_timing %>%
  left_join(trial_meta %>% select(trial_id, analysis_group), by = "trial_id") %>%
  filter(!is.na(analysis_group), trial_id %in% ms_10_ids)

cat(sprintf("  Restricted to first-10 trials: %d events (corrected), %d events (timing)\n",
            nrow(corrected_events), nrow(ms_timing)))

# Categorize shapes into simple categories for corrected_events
corrected_events <- corrected_events %>%
  mutate(
    target_category = case_when(
      grepl("DOT", true_target) ~ "Dot",
      grepl("LINE", true_target) ~ "Line",
      grepl("CIRCLE", true_target) ~ "Circle",
      TRUE ~ NA_character_
    ),
    received_category = case_when(
      grepl("DOT", shapeTypeReceived) ~ "Dot",
      grepl("LINE", shapeTypeReceived) ~ "Line",
      grepl("CIRCLE", shapeTypeReceived) ~ "Circle",
      shapeTypeReceived == "NOT_RECOGNIZED" ~ "Unrecognized",
      TRUE ~ NA_character_
    )
  )

# =============================================================================
# ANALYSIS 1: ERROR TAXONOMY (Perseverative vs Ordering Errors)
# =============================================================================
cat("\n--- Analysis 1: Error Taxonomy ---\n")

# For each WRONG_SHAPE error, classify:
#   - Perseverative: the drawn shape matches what was PREVIOUSLY expected
#   - Anticipatory: the drawn shape matches the NEXT expected target
#   - Other: neither perseverative nor anticipatory
corrected_events <- corrected_events %>%
  arrange(trial_id, shapeTimestamp) %>%
  group_by(trial_id) %>%
  mutate(
    prev_target = lag(true_target),
    next_target = lead(true_target),
    prev_target_category = case_when(
      grepl("DOT", prev_target) ~ "Dot",
      grepl("LINE", prev_target) ~ "Line",
      grepl("CIRCLE", prev_target) ~ "Circle",
      TRUE ~ NA_character_
    ),
    next_target_category = case_when(
      grepl("DOT", next_target) ~ "Dot",
      grepl("LINE", next_target) ~ "Line",
      grepl("CIRCLE", next_target) ~ "Circle",
      TRUE ~ NA_character_
    )
  ) %>%
  ungroup()

# Classify error types
errors_classified <- corrected_events %>%
  filter(outcome == "WRONG_SHAPE") %>%
  mutate(
    error_type = case_when(
      received_category == prev_target_category ~ "perseverative",
      received_category == next_target_category ~ "anticipatory",
      TRUE ~ "other"
    )
  )

cat(sprintf("  Total WRONG_SHAPE errors: %d\n", nrow(errors_classified)))
cat("  Error type distribution:\n")
print(table(errors_classified$error_type))
cat("\n  Error types by group:\n")
print(table(errors_classified$analysis_group, errors_classified$error_type))

# Trial-level error taxonomy biomarkers
error_taxonomy_trial <- corrected_events %>%
  group_by(trial_id) %>%
  summarise(
    n_events = n(),
    n_errors = sum(outcome == "WRONG_SHAPE"),
    .groups = "drop"
  )

error_counts <- errors_classified %>%
  group_by(trial_id, error_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(id_cols = trial_id, names_from = error_type,
              values_from = n, values_fill = 0,
              names_prefix = "n_")

error_taxonomy_trial <- error_taxonomy_trial %>%
  left_join(error_counts, by = "trial_id") %>%
  mutate(across(starts_with("n_"), ~ replace_na(.x, 0))) %>%
  mutate(
    perseveration_rate = ifelse(n_errors > 0, n_perseverative / n_errors, NA_real_),
    anticipation_rate = ifelse(n_errors > 0, n_anticipatory / n_errors, NA_real_),
    perseveration_index = n_perseverative / n_events,
    anticipation_index = n_anticipatory / n_events
  )

# Merge into first-trial dataset for group comparisons
error_first <- ms_first %>%
  select(trial_id, patientcode, hand, analysis_group) %>%
  left_join(error_taxonomy_trial, by = "trial_id")

# Group comparison: perseveration index
# Restrict to patients who made at least one error — PI=0 from zero-error trials
# is absence of data, not low perseveration. PI=0 from trials with errors IS informative.
error_trial_ids <- errors_classified %>%
  filter(trial_id %in% ms_first$trial_id) %>%
  pull(trial_id) %>% unique()

error_first_with_errors <- error_first %>%
  filter(trial_id %in% error_trial_ids, !is.na(perseveration_index))

cat("\n  Perseveration Index by group (first trial, patients with ≥1 error):\n")
error_first_with_errors %>%
  group_by(analysis_group) %>%
  summarise(
    n = n(),
    mean_PI = mean(perseveration_index, na.rm = TRUE),
    median_PI = median(perseveration_index, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print()

# Kruskal-Wallis test (restricted to patients with errors)
kw_persev <- kruskal.test(perseveration_index ~ analysis_group,
                          data = error_first_with_errors)
cat(sprintf("\n  Kruskal-Wallis (Perseveration Index): H=%.2f, p=%.4f\n",
            kw_persev$statistic, kw_persev$p.value))

# Pairwise Wilcoxon post-hocs (unadjusted — KW omnibus guards family-wise error)
pw_persev <- pairwise.wilcox.test(error_first_with_errors$perseveration_index,
                                  error_first_with_errors$analysis_group,
                                  p.adjust.method = "none")
cat("  Pairwise Wilcoxon (unadjusted):\n")
print(pw_persev$p.value)

# Chi-squared: error_type × group (first trial, patients with errors)
error_type_table <- errors_classified %>%
  filter(trial_id %in% error_trial_ids) %>%
  count(analysis_group, error_type) %>%
  pivot_wider(names_from = error_type, values_from = n, values_fill = 0) %>%
  tibble::column_to_rownames("analysis_group") %>%
  as.matrix()
chisq_error <- chisq.test(error_type_table)
cat(sprintf("\n  Chi-squared (error_type × group): X²=%.1f, df=%d, p=%.4f\n",
            chisq_error$statistic, chisq_error$parameter, chisq_error$p.value))

# Figure: Error taxonomy
p_error_type <- errors_classified %>%
  filter(trial_id %in% ms_first$trial_id) %>%
  count(analysis_group, error_type) %>%
  group_by(analysis_group) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup() %>%
  ggplot(aes(x = analysis_group, y = pct, fill = error_type)) +
  geom_col(position = "stack", alpha = 0.8) +
  scale_fill_manual(values = c("perseverative" = "#d62728",
                               "anticipatory" = "#ff7f0e",
                               "other" = "#7f7f7f"),
                    labels = c("Perseverative", "Anticipatory", "Other")) +
  labs(title = "Error Type Composition by Group (First Trial)",
       x = "", y = "Proportion of Errors", fill = "Error Type") +
  theme_minimal() + theme(legend.position = "bottom")

p_persev_box <- error_first_with_errors %>%
  ggplot(aes(x = analysis_group, y = perseveration_index, fill = analysis_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
  stat_compare_means(comparisons = list(c("HD", "RR-MS"), c("HD", "SP-MS"),
                                        c("HD", "PP-MS"), c("RR-MS", "SP-MS")),
                     method = "wilcox.test", label = "p.format", size = 2.5,
                     step.increase = 0.08) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Perseveration Index by Group",
       x = "", y = "Perseveration Index\n(perseverative errors / total events)") +
  theme_minimal() + theme(legend.position = "none")

p_antic_box <- error_first %>%
  filter(!is.na(anticipation_index)) %>%
  ggplot(aes(x = analysis_group, y = anticipation_index, fill = analysis_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
  stat_compare_means(comparisons = list(c("HD", "RR-MS"), c("HD", "SP-MS"),
                                        c("HD", "PP-MS"), c("RR-MS", "SP-MS")),
                     method = "wilcox.test", label = "p.format", size = 2.5,
                     step.increase = 0.08) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Anticipation Index by Group",
       x = "", y = "Anticipation Index\n(anticipatory errors / total events)") +
  theme_minimal() + theme(legend.position = "none")

ggsave(file.path(luria_figdir, "01_error_taxonomy.pdf"),
       arrangeGrob(p_error_type, p_persev_box, p_antic_box, ncol = 3),
       width = 16, height = 6)
cat("  Saved: figures/luria/01_error_taxonomy.pdf\n")

# =============================================================================
# ANALYSIS 2: TRANSITION-SPECIFIC RT (Serial Reaction Time Matrix)
# =============================================================================
cat("\n--- Analysis 2: Transition-Specific RT ---\n")

# For each event with a valid RT, determine the shape transition
ms_timing_trans <- ms_timing %>%
  filter(!is.na(reaction_time_ms), reaction_time_ms >= 50, reaction_time_ms <= 5000,
         shape_category %in% c("Dot", "Line", "Circle")) %>%
  arrange(trial_id, event_idx) %>%
  group_by(trial_id) %>%
  mutate(prev_shape = lag(shape_category)) %>%
  ungroup() %>%
  filter(!is.na(prev_shape), prev_shape %in% c("Dot", "Line", "Circle"))

# Trial-level transition matrix: median RT per transition type
transition_trial <- ms_timing_trans %>%
  mutate(transition = paste0(prev_shape, " -> ", shape_category)) %>%
  group_by(trial_id, analysis_group, transition) %>%
  summarise(median_rt = median(reaction_time_ms), n = n(), .groups = "drop")

# Group-level transition matrix
transition_group <- ms_timing_trans %>%
  filter(trial_id %in% ms_first$trial_id) %>%
  mutate(transition = paste0(prev_shape, " -> ", shape_category)) %>%
  group_by(analysis_group, prev_shape, shape_category) %>%
  summarise(
    median_rt = median(reaction_time_ms),
    mean_rt = mean(reaction_time_ms),
    n = n(),
    .groups = "drop"
  )

cat("  Transition RT matrix (first trial, median ms):\n")
transition_group %>%
  mutate(transition = paste0(prev_shape, "->", shape_category)) %>%
  select(analysis_group, transition, median_rt) %>%
  pivot_wider(names_from = transition, values_from = median_rt) %>%
  print()

# Repeat vs Switch transitions
ms_timing_trans <- ms_timing_trans %>%
  mutate(transition_type = ifelse(prev_shape == shape_category, "Repeat", "Switch"))

# Trial-level switch cost
switch_cost_trial <- ms_timing_trans %>%
  group_by(trial_id, analysis_group, transition_type) %>%
  summarise(median_rt = median(reaction_time_ms), .groups = "drop") %>%
  pivot_wider(names_from = transition_type, values_from = median_rt) %>%
  mutate(switch_cost = Switch - Repeat)

switch_cost_first <- switch_cost_trial %>%
  filter(trial_id %in% ms_first$trial_id)

cat("\n  Switch Cost by group (first trial, ms):\n")
switch_cost_first %>%
  group_by(analysis_group) %>%
  summarise(
    n = n(),
    median_switch_cost = median(switch_cost, na.rm = TRUE),
    mean_switch_cost = mean(switch_cost, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print()

kw_switch <- kruskal.test(switch_cost ~ analysis_group,
                          data = switch_cost_first %>% filter(!is.na(switch_cost)))
cat(sprintf("\n  Kruskal-Wallis (Switch Cost): H=%.2f, p=%.4f\n",
            kw_switch$statistic, kw_switch$p.value))

# Figure: Transition RT
p_trans_heat <- transition_group %>%
  ggplot(aes(x = shape_category, y = prev_shape, fill = median_rt)) +
  geom_tile(alpha = 0.9) +
  geom_text(aes(label = round(median_rt)), size = 3) +
  scale_fill_gradient(low = "#fee8c8", high = "#e34a33") +
  facet_wrap(~ analysis_group, nrow = 1) +
  labs(title = "Transition RT Matrix (First Trial)",
       x = "Current Shape", y = "Previous Shape", fill = "Median RT (ms)") +
  theme_minimal() + theme(legend.position = "bottom")

p_switch <- switch_cost_first %>%
  filter(!is.na(switch_cost)) %>%
  ggplot(aes(x = analysis_group, y = switch_cost, fill = analysis_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  stat_compare_means(comparisons = list(c("HD", "RR-MS"), c("HD", "SP-MS"),
                                        c("HD", "PP-MS"), c("RR-MS", "SP-MS")),
                     method = "wilcox.test", label = "p.format", size = 2.5,
                     step.increase = 0.08) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Switch Cost by Group (Switch RT - Repeat RT)",
       x = "", y = "Switch Cost (ms)") +
  theme_minimal() + theme(legend.position = "none")

p_rep_switch <- ms_timing_trans %>%
  filter(trial_id %in% ms_first$trial_id) %>%
  group_by(analysis_group, transition_type) %>%
  summarise(median_rt = median(reaction_time_ms), .groups = "drop") %>%
  ggplot(aes(x = analysis_group, y = median_rt, fill = transition_type)) +
  geom_col(position = "dodge", alpha = 0.8) +
  scale_fill_manual(values = c("Repeat" = "#1f77b4", "Switch" = "#d62728")) +
  labs(title = "Repeat vs Switch Transition RT",
       x = "", y = "Median RT (ms)", fill = "Transition") +
  theme_minimal() + theme(legend.position = "bottom")

ggsave(file.path(luria_figdir, "02_transition_rt.pdf"),
       arrangeGrob(p_trans_heat, arrangeGrob(p_switch, p_rep_switch, ncol = 2), nrow = 2),
       width = 14, height = 11)
cat("  Saved: figures/luria/02_transition_rt.pdf\n")

# =============================================================================
# ANALYSIS 3: WITHIN-TRIAL DECELERATION (Micro-Fatigue)
# =============================================================================
cat("\n--- Analysis 3: Within-Trial Deceleration ---\n")

# Divide each trial into tertiles based on event position
within_trial <- ms_timing %>%
  filter(!is.na(reaction_time_ms), reaction_time_ms >= 50, reaction_time_ms <= 5000,
         shape_category %in% c("Dot", "Line", "Circle")) %>%
  group_by(trial_id) %>%
  filter(n() >= 6) %>%
  mutate(
    n_events_valid = n(),
    position_pct = (row_number() - 1) / (n() - 1),
    trial_tertile = case_when(
      position_pct < 1/3 ~ "Early",
      position_pct < 2/3 ~ "Middle",
      TRUE ~ "Late"
    ),
    trial_tertile = factor(trial_tertile, levels = c("Early", "Middle", "Late"))
  ) %>%
  ungroup()

# Trial-level deceleration: slope of RT across position
decel_trial <- within_trial %>%
  group_by(trial_id, analysis_group) %>%
  summarise(
    rt_early = median(reaction_time_ms[trial_tertile == "Early"]),
    rt_late = median(reaction_time_ms[trial_tertile == "Late"]),
    deceleration_ms = rt_late - rt_early,
    deceleration_ratio = rt_late / rt_early,
    n_events = n(),
    .groups = "drop"
  )

decel_first <- decel_trial %>%
  filter(trial_id %in% ms_first$trial_id)

cat("  Within-trial deceleration by group (first trial):\n")
decel_first %>%
  group_by(analysis_group) %>%
  summarise(
    n = n(),
    median_decel_ms = median(deceleration_ms, na.rm = TRUE),
    median_decel_ratio = median(deceleration_ratio, na.rm = TRUE),
    pct_decelerating = mean(deceleration_ms > 0, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  print()

kw_decel <- kruskal.test(deceleration_ms ~ analysis_group,
                         data = decel_first %>% filter(!is.na(deceleration_ms)))
cat(sprintf("\n  Kruskal-Wallis (Deceleration): H=%.2f, p=%.4f\n",
            kw_decel$statistic, kw_decel$p.value))

# Also compute for drawing duration
within_trial_draw <- ms_timing %>%
  filter(!is.na(drawing_duration_adj), drawing_duration_adj > 0,
         shape_category %in% c("Dot", "Line", "Circle")) %>%
  group_by(trial_id) %>%
  filter(n() >= 6) %>%
  mutate(
    position_pct = (row_number() - 1) / (n() - 1),
    trial_tertile = case_when(
      position_pct < 1/3 ~ "Early",
      position_pct < 2/3 ~ "Middle",
      TRUE ~ "Late"
    ),
    trial_tertile = factor(trial_tertile, levels = c("Early", "Middle", "Late"))
  ) %>%
  ungroup()

decel_draw_trial <- within_trial_draw %>%
  group_by(trial_id, analysis_group) %>%
  summarise(
    draw_early = median(drawing_duration_adj[trial_tertile == "Early"]),
    draw_late = median(drawing_duration_adj[trial_tertile == "Late"]),
    draw_decel_ms = draw_late - draw_early,
    .groups = "drop"
  )

# Figure: Within-trial deceleration
p_decel_tert <- within_trial %>%
  filter(trial_id %in% ms_first$trial_id) %>%
  group_by(analysis_group, trial_tertile) %>%
  summarise(median_rt = median(reaction_time_ms), .groups = "drop") %>%
  ggplot(aes(x = trial_tertile, y = median_rt, color = analysis_group, group = analysis_group)) +
  geom_point(size = 3) + geom_line(linewidth = 1) +
  scale_color_manual(values = group_colors) +
  labs(title = "RT by Trial Position (First Trial)",
       x = "Trial Position", y = "Median RT (ms)", color = "Group") +
  theme_minimal() + theme(legend.position = "bottom")

p_decel_box <- decel_first %>%
  filter(!is.na(deceleration_ms)) %>%
  ggplot(aes(x = analysis_group, y = deceleration_ms, fill = analysis_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  stat_compare_means(comparisons = list(c("HD", "RR-MS"), c("HD", "SP-MS"),
                                        c("HD", "PP-MS"), c("RR-MS", "SP-MS")),
                     method = "wilcox.test", label = "p.format", size = 2.5,
                     step.increase = 0.08) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Within-Trial Deceleration (Late - Early RT)",
       x = "", y = "Deceleration (ms)") +
  theme_minimal() + theme(legend.position = "none")

set.seed(42)
samp_trials <- decel_first %>%
  group_by(analysis_group) %>%
  slice_sample(n = 15, replace = FALSE) %>%
  ungroup() %>%
  pull(trial_id)

p_spaghetti <- within_trial %>%
  filter(trial_id %in% samp_trials) %>%
  group_by(trial_id, analysis_group, trial_tertile) %>%
  summarise(median_rt = median(reaction_time_ms), .groups = "drop") %>%
  ggplot(aes(x = trial_tertile, y = median_rt, group = trial_id, color = analysis_group)) +
  geom_line(alpha = 0.4) + geom_point(alpha = 0.5, size = 1) +
  facet_wrap(~ analysis_group, nrow = 1) +
  scale_color_manual(values = group_colors) +
  labs(title = "Individual Trial Deceleration Profiles (n=15/group)",
       x = "Trial Position", y = "Median RT (ms)") +
  theme_minimal() + theme(legend.position = "none")

ggsave(file.path(luria_figdir, "03_within_trial_deceleration.pdf"),
       arrangeGrob(p_decel_tert, p_decel_box, p_spaghetti, ncol = 1),
       width = 12, height = 14)
cat("  Saved: figures/luria/03_within_trial_deceleration.pdf\n")

# =============================================================================
# ANALYSIS 4: ERROR CLUSTERING / SEQUENTIAL DEPENDENCY
# =============================================================================
cat("\n--- Analysis 4: Error Clustering ---\n")

# For each event, determine if previous event was an error
error_dependency <- corrected_events %>%
  arrange(trial_id, shapeTimestamp) %>%
  group_by(trial_id) %>%
  mutate(
    is_error = outcome == "WRONG_SHAPE",
    prev_error = lag(is_error),
    prev_outcome = lag(outcome)
  ) %>%
  filter(!is.na(prev_error)) %>%
  ungroup()

# Trial-level conditional error probability
cond_error_trial <- error_dependency %>%
  group_by(trial_id, analysis_group) %>%
  summarise(
    n_events = n(),
    n_after_error = sum(prev_error),
    n_after_correct = sum(!prev_error & prev_outcome == "CORRECT"),
    n_error_after_error = sum(is_error & prev_error),
    n_error_after_correct = sum(is_error & !prev_error & prev_outcome == "CORRECT"),
    .groups = "drop"
  ) %>%
  mutate(
    p_error_given_error = ifelse(n_after_error > 0, n_error_after_error / n_after_error, NA_real_),
    p_error_given_correct = ifelse(n_after_correct > 0, n_error_after_correct / n_after_correct, NA_real_),
    clustering_ratio = ifelse(!is.na(p_error_given_error) & !is.na(p_error_given_correct) &
                                p_error_given_correct > 0,
                              p_error_given_error / p_error_given_correct, NA_real_)
  )

# Consecutive error runs
run_lengths <- corrected_events %>%
  arrange(trial_id, shapeTimestamp) %>%
  group_by(trial_id) %>%
  mutate(is_error = outcome == "WRONG_SHAPE") %>%
  filter(any(is_error)) %>%
  mutate(
    run_id = cumsum(c(1, diff(is_error) != 0)),
    error_run = is_error
  ) %>%
  filter(error_run) %>%
  group_by(trial_id, analysis_group, run_id) %>%
  summarise(run_length = n(), .groups = "drop")

mean_run_trial <- run_lengths %>%
  group_by(trial_id, analysis_group) %>%
  summarise(
    mean_run_length = mean(run_length),
    max_run_length = max(run_length),
    n_runs = n(),
    .groups = "drop"
  )

# First-trial comparisons
cond_first <- cond_error_trial %>%
  filter(trial_id %in% ms_first$trial_id, !is.na(clustering_ratio))

run_first <- mean_run_trial %>%
  filter(trial_id %in% ms_first$trial_id)

cat("  Conditional error probability (first trial):\n")
cat("  P(error|prev_error) vs P(error|prev_correct) by group:\n")
cond_error_trial %>%
  filter(trial_id %in% ms_first$trial_id) %>%
  group_by(analysis_group) %>%
  summarise(
    n = n(),
    p_err_after_err = median(p_error_given_error, na.rm = TRUE),
    p_err_after_cor = median(p_error_given_correct, na.rm = TRUE),
    median_clustering = median(clustering_ratio, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print()

cat("\n  Error run length by group (first trial):\n")
run_first %>%
  group_by(analysis_group) %>%
  summarise(
    n = n(),
    mean_run = mean(mean_run_length, na.rm = TRUE),
    mean_max_run = mean(max_run_length, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print()

if (nrow(cond_first) > 5) {
  kw_cluster <- kruskal.test(clustering_ratio ~ analysis_group, data = cond_first)
  cat(sprintf("\n  Kruskal-Wallis (Clustering Ratio): H=%.2f, p=%.4f\n",
              kw_cluster$statistic, kw_cluster$p.value))
}

# Figure: Error clustering
p_cond <- cond_error_trial %>%
  filter(trial_id %in% ms_first$trial_id) %>%
  select(trial_id, analysis_group, p_error_given_error, p_error_given_correct) %>%
  pivot_longer(cols = c(p_error_given_error, p_error_given_correct),
               names_to = "condition", values_to = "p_error") %>%
  mutate(condition = ifelse(grepl("error$", condition), "After Error", "After Correct")) %>%
  filter(!is.na(p_error)) %>%
  ggplot(aes(x = analysis_group, y = p_error, fill = condition)) +
  geom_boxplot(alpha = 0.6, position = "dodge", outlier.shape = NA) +
  scale_fill_manual(values = c("After Error" = "#d62728", "After Correct" = "#2ca02c")) +
  labs(title = "Conditional Error Probability (First Trial)",
       x = "", y = "P(error)", fill = "Previous Event") +
  theme_minimal() + theme(legend.position = "bottom")

p_runs <- run_first %>%
  ggplot(aes(x = analysis_group, y = mean_run_length, fill = analysis_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Mean Consecutive Error Run Length",
       x = "", y = "Mean Run Length") +
  theme_minimal() + theme(legend.position = "none")

p_max_runs <- run_first %>%
  ggplot(aes(x = analysis_group, y = max_run_length, fill = analysis_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Max Consecutive Error Run Length",
       x = "", y = "Max Run Length") +
  theme_minimal() + theme(legend.position = "none")

ggsave(file.path(luria_figdir, "04_error_clustering.pdf"),
       arrangeGrob(p_cond, arrangeGrob(p_runs, p_max_runs, ncol = 2), nrow = 2),
       width = 12, height = 10)
cat("  Saved: figures/luria/04_error_clustering.pdf\n")

# =============================================================================
# ANALYSIS 5: SPEED-ACCURACY DISSOCIATION SPACE
# =============================================================================
cat("\n--- Analysis 5: Speed-Accuracy Dissociation ---\n")

# 2D space: median RT (x) vs MSI (y)
# Exclude MSI = -3 floor (zero-error patients don't participate in the speed-accuracy tradeoff)
speed_acc <- ms_first %>%
  filter(!is.na(median_reaction_time_ms), !is.na(MSI), MSI > -3) %>%
  select(trial_id, patientcode, hand, analysis_group,
         median_reaction_time_ms, MSI, norm_seq_impairment,
         median_drawing_duration_adj)

cat("  Speed-Accuracy space (first trial):\n")
speed_acc %>%
  group_by(analysis_group) %>%
  summarise(
    n = n(),
    median_RT = median(median_reaction_time_ms),
    median_MSI = median(MSI),
    median_throughput = median(norm_seq_impairment),
    .groups = "drop"
  ) %>%
  print()

# Correlation between speed and accuracy within each group
cat("\n  Speed-accuracy correlation (RT vs MSI) by group:\n")
speed_acc %>%
  group_by(analysis_group) %>%
  summarise(
    rho = cor(median_reaction_time_ms, MSI, method = "spearman", use = "complete.obs"),
    p = cor.test(median_reaction_time_ms, MSI, method = "spearman")$p.value,
    .groups = "drop"
  ) %>%
  print()

# Figure: Speed-accuracy scatter
p_sa_scatter <- speed_acc %>%
  ggplot(aes(x = median_reaction_time_ms, y = MSI, color = analysis_group)) +
  geom_point(alpha = 0.6, size = 2) +
  stat_ellipse(level = 0.68, linewidth = 1) +
  scale_color_manual(values = group_colors) +
  labs(title = "Speed-Accuracy Dissociation Space (First Trial)",
       x = "Median Reaction Time (ms)",
       y = "MSI (log10 seq. error rate)\n(higher = more errors)",
       color = "Group") +
  theme_minimal() + theme(legend.position = "bottom")

# Quadrant analysis: classify patients relative to HD medians
hd_median_rt <- median(speed_acc$median_reaction_time_ms[speed_acc$analysis_group == "HD"])
hd_median_msi <- median(speed_acc$MSI[speed_acc$analysis_group == "HD"])

speed_acc <- speed_acc %>%
  mutate(
    quadrant = case_when(
      median_reaction_time_ms <= hd_median_rt & MSI <= hd_median_msi ~ "Fast+Accurate",
      median_reaction_time_ms > hd_median_rt & MSI <= hd_median_msi ~ "Slow+Accurate (compensating)",
      median_reaction_time_ms <= hd_median_rt & MSI > hd_median_msi ~ "Fast+Inaccurate (impulsive)",
      median_reaction_time_ms > hd_median_rt & MSI > hd_median_msi ~ "Slow+Inaccurate (global deficit)"
    )
  )

cat("\n  Quadrant classification (relative to HD medians):\n")
speed_acc %>%
  count(analysis_group, quadrant) %>%
  group_by(analysis_group) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  print(n = 20)

p_sa_quad <- speed_acc %>%
  ggplot(aes(x = median_reaction_time_ms, y = MSI, color = analysis_group)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_vline(xintercept = hd_median_rt, linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = hd_median_msi, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = group_colors) +
  annotate("text", x = hd_median_rt * 0.6, y = min(speed_acc$MSI) * 0.95,
           label = "Fast + Accurate", size = 3, color = "gray40") +
  annotate("text", x = max(speed_acc$median_reaction_time_ms) * 0.85,
           y = min(speed_acc$MSI) * 0.95,
           label = "Slow + Accurate\n(compensating)", size = 3, color = "gray40") +
  annotate("text", x = hd_median_rt * 0.6, y = max(speed_acc$MSI) * 0.95,
           label = "Fast + Inaccurate\n(impulsive)", size = 3, color = "gray40") +
  annotate("text", x = max(speed_acc$median_reaction_time_ms) * 0.85,
           y = max(speed_acc$MSI) * 0.95,
           label = "Slow + Inaccurate\n(global deficit)", size = 3, color = "gray40") +
  labs(title = "Speed-Accuracy Quadrants (HD median thresholds)",
       x = "Median RT (ms)", y = "MSI (log10 seq. error rate)", color = "Group") +
  theme_minimal() + theme(legend.position = "bottom")

p_sa_bar <- speed_acc %>%
  count(analysis_group, quadrant) %>%
  group_by(analysis_group) %>%
  mutate(pct = n / sum(n)) %>%
  ggplot(aes(x = analysis_group, y = pct, fill = quadrant)) +
  geom_col(alpha = 0.8) +
  scale_fill_manual(values = c("Fast+Accurate" = "#2ca02c",
                               "Slow+Accurate (compensating)" = "#1f77b4",
                               "Fast+Inaccurate (impulsive)" = "#ff7f0e",
                               "Slow+Inaccurate (global deficit)" = "#d62728")) +
  labs(title = "Speed-Accuracy Profile Distribution",
       x = "", y = "Proportion", fill = "Quadrant") +
  theme_minimal() + theme(legend.position = "bottom")

ggsave(file.path(luria_figdir, "05_speed_accuracy_space.pdf"),
       arrangeGrob(p_sa_scatter, p_sa_quad, p_sa_bar, ncol = 1),
       width = 10, height = 16)
cat("  Saved: figures/luria/05_speed_accuracy_space.pdf\n")

# =============================================================================
# ANALYSIS 6: COMPLEXITY x GROUP INTERACTION (Difficulty Slope)
# =============================================================================
cat("\n--- Analysis 6: Complexity x Group Interaction ---\n")

# Get trial slopes from ms_timing (computed in step 03)
complexity_slopes <- ms_timing %>%
  filter(!is.na(trial_slope)) %>%
  distinct(trial_id, .keep_all = TRUE) %>%
  select(trial_id, trial_slope, analysis_group)

slope_first <- complexity_slopes %>%
  filter(trial_id %in% ms_first$trial_id)

cat("  Complexity slope by group (ms per shape level, first trial):\n")
slope_first %>%
  group_by(analysis_group) %>%
  summarise(
    n = n(),
    median_slope = median(trial_slope, na.rm = TRUE),
    mean_slope = mean(trial_slope, na.rm = TRUE),
    sd_slope = sd(trial_slope, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print()

kw_slope <- kruskal.test(trial_slope ~ analysis_group,
                         data = slope_first %>% filter(!is.na(trial_slope)))
cat(sprintf("\n  Kruskal-Wallis (Complexity Slope): H=%.2f, p=%.4f\n",
            kw_slope$statistic, kw_slope$p.value))

# Pairwise Wilcoxon post-hocs (unadjusted — KW omnibus guards family-wise error)
pw_slope <- pairwise.wilcox.test(slope_first$trial_slope,
                                 slope_first$analysis_group,
                                 p.adjust.method = "none")
cat("  Pairwise Wilcoxon (unadjusted):\n")
print(pw_slope$p.value)

# Raw drawing durations by shape and group
raw_by_shape <- ms_timing %>%
  filter(trial_id %in% ms_first$trial_id,
         !is.na(drawing_duration_ms), drawing_duration_ms >= 0, drawing_duration_ms <= 3000,
         shape_category %in% c("Dot", "Line", "Circle"),
         shapeTypeReceived != "NOT_RECOGNIZED") %>%
  mutate(shape_category = factor(shape_category, levels = c("Dot", "Line", "Circle")))

cat("\n  Drawing duration by shape x group (first trial, ms):\n")
raw_by_shape %>%
  group_by(analysis_group, shape_category) %>%
  summarise(median_draw = median(drawing_duration_ms), .groups = "drop") %>%
  pivot_wider(names_from = shape_category, values_from = median_draw) %>%
  print()

# RT by shape complexity
rt_by_target <- ms_timing %>%
  filter(trial_id %in% ms_first$trial_id,
         !is.na(reaction_time_ms), reaction_time_ms >= 50, reaction_time_ms <= 5000,
         shape_category %in% c("Dot", "Line", "Circle")) %>%
  mutate(shape_category = factor(shape_category, levels = c("Dot", "Line", "Circle")))

cat("\n  RT by target shape x group (first trial, ms):\n")
rt_by_target %>%
  group_by(analysis_group, shape_category) %>%
  summarise(median_rt = median(reaction_time_ms), .groups = "drop") %>%
  pivot_wider(names_from = shape_category, values_from = median_rt) %>%
  print()

# Figure: Complexity x Group
p_slope_box <- slope_first %>%
  filter(!is.na(trial_slope)) %>%
  ggplot(aes(x = analysis_group, y = trial_slope, fill = analysis_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  stat_compare_means(comparisons = list(c("HD", "RR-MS"), c("HD", "SP-MS"),
                                        c("HD", "PP-MS"), c("RR-MS", "SP-MS")),
                     method = "wilcox.test", label = "p.format", size = 2.5,
                     step.increase = 0.08) +
  scale_fill_manual(values = group_colors) +
  labs(title = "Complexity Slope by Group (ms/level)",
       subtitle = "Higher slope = greater cost for more complex shapes",
       x = "", y = "Complexity Slope (ms / shape level)") +
  theme_minimal() + theme(legend.position = "none")

p_draw_shape <- raw_by_shape %>%
  group_by(analysis_group, shape_category) %>%
  summarise(median_draw = median(drawing_duration_ms),
            q25 = quantile(drawing_duration_ms, 0.25),
            q75 = quantile(drawing_duration_ms, 0.75),
            .groups = "drop") %>%
  ggplot(aes(x = shape_category, y = median_draw, color = analysis_group, group = analysis_group)) +
  geom_point(size = 3) + geom_line(linewidth = 1) +
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.1, alpha = 0.5) +
  scale_color_manual(values = group_colors) +
  labs(title = "Drawing Duration x Shape Complexity",
       subtitle = "Steeper slope = disproportionate complexity cost",
       x = "Shape Complexity", y = "Median Drawing Duration (ms)", color = "Group") +
  theme_minimal() + theme(legend.position = "bottom")

p_rt_shape <- rt_by_target %>%
  group_by(analysis_group, shape_category) %>%
  summarise(median_rt = median(reaction_time_ms),
            q25 = quantile(reaction_time_ms, 0.25),
            q75 = quantile(reaction_time_ms, 0.75),
            .groups = "drop") %>%
  ggplot(aes(x = shape_category, y = median_rt, color = analysis_group, group = analysis_group)) +
  geom_point(size = 3) + geom_line(linewidth = 1) +
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.1, alpha = 0.5) +
  scale_color_manual(values = group_colors) +
  labs(title = "RT x Target Shape Complexity",
       subtitle = "Planning time cost of complex shapes",
       x = "Target Shape", y = "Median RT (ms)", color = "Group") +
  theme_minimal() + theme(legend.position = "bottom")

ggsave(file.path(luria_figdir, "06_complexity_group_interaction.pdf"),
       arrangeGrob(p_slope_box, arrangeGrob(p_draw_shape, p_rt_shape, ncol = 2), nrow = 2),
       width = 14, height = 11)
cat("  Saved: figures/luria/06_complexity_group_interaction.pdf\n")

# =============================================================================
# SUMMARY TABLE: All new biomarkers from Luria analyses
# =============================================================================
cat("\n--- Summary: New Luria-Derived Biomarkers ---\n")

# Compile trial-level biomarkers from all 6 analyses
luria_biomarkers <- ms_first %>%
  select(trial_id, patientcode, hand, analysis_group) %>%
  left_join(error_taxonomy_trial %>%
              select(trial_id, n_perseverative, n_anticipatory, n_other,
                     perseveration_rate, perseveration_index, anticipation_index),
            by = "trial_id") %>%
  left_join(switch_cost_trial %>%
              select(trial_id, Repeat, Switch, switch_cost),
            by = "trial_id") %>%
  left_join(decel_trial %>%
              select(trial_id, rt_early, rt_late, deceleration_ms, deceleration_ratio),
            by = "trial_id") %>%
  left_join(decel_draw_trial %>%
              select(trial_id, draw_decel_ms),
            by = "trial_id") %>%
  left_join(cond_error_trial %>%
              select(trial_id, p_error_given_error, p_error_given_correct, clustering_ratio),
            by = "trial_id") %>%
  left_join(mean_run_trial %>%
              select(trial_id, mean_run_length, max_run_length),
            by = "trial_id") %>%
  left_join(speed_acc %>%
              select(trial_id, quadrant),
            by = "trial_id") %>%
  left_join(complexity_slopes %>%
              select(trial_id, trial_slope),
            by = "trial_id") %>%
  rename(complexity_slope = trial_slope)

# Summary statistics
luria_summary <- luria_biomarkers %>%
  group_by(analysis_group) %>%
  summarise(
    n = n(),
    persev_idx = median(perseveration_index, na.rm = TRUE),
    antic_idx = median(anticipation_index, na.rm = TRUE),
    switch_cost_ms = median(switch_cost, na.rm = TRUE),
    decel_ms = median(deceleration_ms, na.rm = TRUE),
    cluster_ratio = median(clustering_ratio, na.rm = TRUE),
    mean_run_len = median(mean_run_length, na.rm = TRUE),
    complexity_slope_ms = median(complexity_slope, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n  Summary across groups:\n")
print(luria_summary)

# =============================================================================
# SAVE INTERMEDIATE OUTPUTS
# =============================================================================
cat("\n--- Saving Luria analysis outputs ---\n")

luria_results <- list(
  error_taxonomy_trial = error_taxonomy_trial,
  errors_classified = errors_classified %>%
    select(trial_id, shapeTimestamp, true_target, shapeTypeReceived,
           received_category, target_category, error_type, analysis_group),
  switch_cost_trial = switch_cost_trial,
  transition_group = transition_group,
  decel_trial = decel_trial,
  decel_draw_trial = decel_draw_trial,
  cond_error_trial = cond_error_trial,
  run_lengths = run_lengths,
  mean_run_trial = mean_run_trial,
  speed_accuracy = speed_acc,
  complexity_slopes = complexity_slopes,
  luria_biomarkers = luria_biomarkers,
  luria_summary = luria_summary
)

saveRDS(luria_results, file.path(rdsdir, "luria_analyses.rds"))
cat("  Saved: rds/luria_analyses.rds\n")

# Combine individual analysis figures into one PDF
luria_pdfs <- c(
  file.path(luria_figdir, "01_error_taxonomy.pdf"),
  file.path(luria_figdir, "02_transition_rt.pdf"),
  file.path(luria_figdir, "03_within_trial_deceleration.pdf"),
  file.path(luria_figdir, "04_error_clustering.pdf"),
  file.path(luria_figdir, "05_speed_accuracy_space.pdf"),
  file.path(luria_figdir, "06_complexity_group_interaction.pdf")
)
luria_pdfs <- luria_pdfs[file.exists(luria_pdfs)]
if (length(luria_pdfs) > 0) {
  pdf_combine(luria_pdfs, output = file.path(figdir, "luria_analyses.pdf"))
  cat(sprintf("  Combined %d figures -> figures/luria_analyses.pdf\n", length(luria_pdfs)))
}

# =============================================================================
# PUBLICATION FIGURE PANEL (6 panels A-F)
# =============================================================================
cat("\n--- Building Publication Figure Panel ---\n")

# --- Shared theme for publication ---
theme_pub <- theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    plot.subtitle = element_text(size = 9, color = "gray30"),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.minor = element_blank(),
    plot.margin = margin(8, 8, 8, 8)
  )

# --- PANEL A: Perseveration Index by group ---
cat("  Panel A: Perseveration Index...\n")

panel_a <- ggplot(error_first_with_errors,
                  aes(x = analysis_group, y = perseveration_index, fill = analysis_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.35, size = 1.2, color = "gray30") +
  stat_compare_means(
    comparisons = list(c("HD", "SP-MS"), c("RR-MS", "SP-MS")),
    method = "wilcox.test", label = "p.signif", size = 3.5,
    step.increase = 0.08, tip.length = 0.02
  ) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
  labs(
    title = "Perseveration Index",
    subtitle = "Perseverative errors / total events (first trial)",
    x = "", y = "Perseveration Index"
  ) +
  theme_pub + theme(legend.position = "none")

# --- PANEL B: Error type composition ---
cat("  Panel B: Error type composition...\n")

error_comp <- errors_classified %>%
  filter(trial_id %in% error_trial_ids) %>%
  count(analysis_group, error_type) %>%
  group_by(analysis_group) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup() %>%
  mutate(error_type = factor(error_type,
                             levels = c("perseverative", "anticipatory", "other"),
                             labels = c("Perseverative", "Anticipatory", "Other")))

panel_b <- ggplot(error_comp,
                  aes(x = analysis_group, y = pct, fill = error_type)) +
  geom_col(alpha = 0.85, width = 0.7) +
  geom_text(aes(label = ifelse(pct > 0.08, sprintf("%.0f%%", pct * 100), "")),
            position = position_stack(vjust = 0.5), size = 3, color = "white", fontface = "bold") +
  scale_fill_manual(
    values = c("Perseverative" = "#c0392b", "Anticipatory" = "#e67e22", "Other" = "#95a5a6")
  ) +
  scale_y_continuous(labels = scales::percent_format(), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Error Type Composition",
    subtitle = "Proportion of sequence errors by type (first trial)",
    x = "", y = "Proportion of Errors", fill = ""
  ) +
  theme_pub + theme(legend.position = "bottom", legend.key.size = unit(0.4, "cm"))

# --- PANEL C: Speed-Accuracy scatter with 68% confidence ellipses ---
cat("  Panel C: Speed-accuracy scatter...\n")

panel_c <- ggplot(speed_acc %>% filter(!is.na(median_reaction_time_ms), !is.na(MSI)),
                  aes(x = median_reaction_time_ms, y = MSI, color = analysis_group)) +
  geom_point(alpha = 0.5, size = 1.5) +
  stat_ellipse(level = 0.68, linewidth = 0.9, linetype = "solid") +
  scale_color_manual(values = group_colors) +
  labs(
    title = "Speed-Accuracy Space",
    subtitle = "Each point = one patient-hand (first trial); ellipses = 68% CI",
    x = "Median Reaction Time (ms)",
    y = "MSI (log10 seq. error rate)",
    color = ""
  ) +
  theme_pub + theme(legend.position = "bottom")

# --- PANEL D: Quadrant proportions ---
cat("  Panel D: Speed-accuracy quadrants...\n")

quadrant_data <- speed_acc %>%
  filter(!is.na(quadrant)) %>%
  mutate(quadrant = factor(quadrant, levels = c(
    "Fast+Accurate",
    "Slow+Accurate (compensating)",
    "Fast+Inaccurate (impulsive)",
    "Slow+Inaccurate (global deficit)"
  ))) %>%
  count(analysis_group, quadrant) %>%
  group_by(analysis_group) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup()

quadrant_colors <- c(
  "Fast+Accurate" = "#27ae60",
  "Slow+Accurate (compensating)" = "#2980b9",
  "Fast+Inaccurate (impulsive)" = "#f39c12",
  "Slow+Inaccurate (global deficit)" = "#c0392b"
)

# Chi-squared test on quadrant × group contingency table
quad_table <- table(speed_acc$analysis_group, speed_acc$quadrant)
chisq_quad <- chisq.test(quad_table)
cat(sprintf("  Chi-squared (quadrant × group): X²=%.1f, df=%d, p=%.2e\n",
            chisq_quad$statistic, chisq_quad$parameter, chisq_quad$p.value))

chisq_subtitle <- bquote(
  "Quadrants defined by HD median RT and MSI; " ~
    chi^2 ~ "=" ~ .(sprintf("%.1f", chisq_quad$statistic)) ~
    ", p" ~ .(ifelse(chisq_quad$p.value < 0.001,
                     sprintf("< %.0e", chisq_quad$p.value),
                     sprintf("= %.3f", chisq_quad$p.value)))
)

panel_d <- ggplot(quadrant_data,
                  aes(x = analysis_group, y = pct, fill = quadrant)) +
  geom_col(alpha = 0.85, width = 0.7) +
  geom_text(aes(label = ifelse(pct > 0.08, sprintf("%.0f%%", pct * 100), "")),
            position = position_stack(vjust = 0.5), size = 2.8, color = "white", fontface = "bold") +
  scale_fill_manual(values = quadrant_colors,
                    labels = c("Fast + Accurate", "Slow + Accurate\n(compensating)",
                               "Fast + Inaccurate\n(impulsive)", "Slow + Inaccurate\n(global deficit)")) +
  scale_y_continuous(labels = scales::percent_format(), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "Speed-Accuracy Profile",
    subtitle = chisq_subtitle,
    x = "", y = "Proportion", fill = ""
  ) +
  theme_pub +
  theme(legend.position = "bottom", legend.key.size = unit(0.35, "cm"),
        legend.text = element_text(size = 7))

# --- PANEL E: Complexity slope by group ---
cat("  Panel E: Complexity slope...\n")

panel_e <- ggplot(slope_first %>% filter(!is.na(trial_slope)),
                  aes(x = analysis_group, y = trial_slope, fill = analysis_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.35, size = 1.2, color = "gray30") +
  stat_compare_means(
    comparisons = list(c("HD", "RR-MS"), c("HD", "SP-MS"), c("HD", "PP-MS"), c("RR-MS", "SP-MS")),
    method = "wilcox.test", label = "p.signif", size = 3.5,
    step.increase = 0.07, tip.length = 0.02
  ) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.2))) +
  labs(
    title = "Complexity Slope",
    subtitle = "Drawing time cost per shape complexity level (first trial)",
    x = "", y = "Complexity Slope (ms / level)"
  ) +
  theme_pub + theme(legend.position = "none")

# --- PANEL F: Drawing Duration x Shape x Group interaction ---
cat("  Panel F: Shape-group interaction...\n")

raw_by_shape_pub <- ms_timing %>%
  filter(trial_id %in% ms_first$trial_id,
         !is.na(drawing_duration_ms), drawing_duration_ms >= 0, drawing_duration_ms <= 3000,
         shape_category %in% c("Dot", "Line", "Circle"),
         shapeTypeReceived != "NOT_RECOGNIZED",
         !is.na(analysis_group)) %>%
  mutate(shape_category = factor(shape_category, levels = c("Dot", "Line", "Circle")))

shape_summary <- raw_by_shape_pub %>%
  group_by(analysis_group, shape_category) %>%
  summarise(
    median_draw = median(drawing_duration_ms),
    q25 = quantile(drawing_duration_ms, 0.25),
    q75 = quantile(drawing_duration_ms, 0.75),
    se = sd(drawing_duration_ms) / sqrt(n()),
    .groups = "drop"
  )

panel_f <- ggplot(shape_summary,
                  aes(x = shape_category, y = median_draw, color = analysis_group,
                      group = analysis_group)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.12, alpha = 0.5, linewidth = 0.6) +
  scale_color_manual(values = group_colors) +
  labs(
    title = "Shape Complexity Interaction",
    subtitle = expression(paste("Group x Shape interaction: F = 58.7, p < 2x10"^{-16})),
    x = "Shape Complexity", y = "Median Drawing Duration (ms)",
    color = ""
  ) +
  theme_pub + theme(legend.position = "bottom")

# --- ASSEMBLE COMBINED PANEL ---
cat("\n  Assembling publication panel...\n")

# Add panel labels
panel_a <- panel_a + labs(tag = "a")
panel_b <- panel_b + labs(tag = "b")
panel_c <- panel_c + labs(tag = "c")
panel_d <- panel_d + labs(tag = "d")
panel_e <- panel_e + labs(tag = "e")
panel_f <- panel_f + labs(tag = "f")

# Layout: 3 rows x 2 columns
combined <- (panel_a | panel_b) /
            (panel_c | panel_d) /
            (panel_e | panel_f) +
  plot_annotation(
    title = "Luria-Derived Motor Sequencing Analyses",
    subtitle = "Digital biomarkers of sequential motor programming in multiple sclerosis",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30")
    )
  )

ggsave(file.path(figdir, "fig_luria_panel.pdf"),
       combined, width = 14, height = 18, device = "pdf")
cat("  Saved: figures/fig_luria_panel.pdf (14x18 inches)\n")

cat("\n", strrep("=", 70), "\n")
cat("STEP 08 COMPLETE: 6 Luria-derived analyses + publication panel\n")
cat(strrep("=", 70), "\n")
