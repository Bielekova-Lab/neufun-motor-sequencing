# =============================================================================
# Figure: Luria-Derived Motor Sequencing Analyses (3 Significant Findings)
# 6 panels (3 rows x 2 columns), ordered to match manuscript sections:
#   Row 1: a) Complexity slope boxplot     | b) Shape x group interaction  [S3.9]
#   Row 2: c) Perseveration index boxplot  | d) Error type composition     [S3.10]
#   Row 3: e) Speed-accuracy scatter       | f) Quadrant proportions       [S3.11]
#
# Input:  output/rds/luria_analyses.rds, ms_first.rds, ms_timing.rds
# Output: output/manuscript_figures/fig5_luria.pdf/.png
# =============================================================================

library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(ggsignif)
library(scales)
library(MASS)

source("scripts/00_setup.R")
select <- dplyr::select

ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))
luria    <- readRDS(file.path(rdsdir, "luria_analyses.rds"))
ms_timing <- readRDS(file.path(rdsdir, "ms_timing.rds"))

first_ids <- ms_first$trial_id

sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt

# --- Shared theme ---
theme_pub <- theme_minimal(base_size = 8) +
  theme(
    plot.title = element_text(size = 8, hjust = 0, margin = margin(l = 10, b = 4)),
    plot.subtitle = element_text(size = 7, color = "gray30"),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 7),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.margin = margin(4, 6, 4, 4)
  )

# Revision 1: one value per participant (mean of the first-trial hands);
# pairwise Wilcoxon with Benjamini-Hochberg correction.
to_participant <- function(d, v) d %>%
  left_join(ms_first %>% select(trial_id, patientcode), by = "trial_id") %>%
  group_by(patientcode, analysis_group) %>%
  summarise(!!v := mean(.data[[v]], na.rm = TRUE), .groups = "drop") %>%
  mutate(analysis_group = factor(analysis_group, levels = group_levels))

# =============================================================================
# PANEL a: Perseveration Index by group
# =============================================================================
# Restrict to patients who made at least one error (present in errors_classified)
# PI=0 is informative ("made errors, none perseverative"); PI=0 from zero-error trials is not
error_trial_ids <- luria$errors_classified %>%
  filter(trial_id %in% first_ids) %>%
  pull(trial_id) %>% unique()

# Revision 1: zero-error hands are included (PI = 0), so the comparison does not
# condition on having made an error (Reviewer 3).
error_first <- ms_first %>%
  select(trial_id, analysis_group) %>%
  left_join(luria$error_taxonomy_trial %>% select(trial_id, perseveration_index), by = "trial_id") %>%
  mutate(perseveration_index = coalesce(perseveration_index, 0)) %>%
  to_participant("perseveration_index")

kw_pi <- kruskal.test(perseveration_index ~ analysis_group, data = error_first)
kw_pi_text <- if (kw_pi$p.value < 0.001) sprintf("%.1e", kw_pi$p.value) else sprintf("%.3f", kw_pi$p.value)

pw_pi <- pairwise.wilcox.test(error_first$perseveration_index,
                               error_first$analysis_group, p.adjust.method = "BH", exact = FALSE)
pairs_pi <- expand.grid(g1 = group_levels, g2 = group_levels, stringsAsFactors = FALSE) %>%
  filter(match(g1, group_levels) < match(g2, group_levels))
pairs_pi$p <- sapply(1:nrow(pairs_pi), function(j)
  pw_pi$p.value[pairs_pi$g2[j], pairs_pi$g1[j]])
pairs_pi <- pairs_pi %>%
  filter(p < 0.05) %>%
  mutate(span = match(g2, group_levels) - match(g1, group_levels)) %>%
  arrange(span)
pairs_pi$p_text <- sapply(pairs_pi$p, function(pv) {
  if (pv < 1e-10) sprintf("%.0e", pv)
  else if (pv < 0.001) sprintf("%.1e", pv)
  else sprintf("%.3f", pv)
})

n_per_group_a <- error_first %>% count(analysis_group)
x_labels_a <- paste0(n_per_group_a$analysis_group, "\n(N=", n_per_group_a$n, ")")

ymax_a <- max(error_first$perseveration_index, na.rm = TRUE)
ymin_a <- min(error_first$perseveration_index, na.rm = TRUE)
yrange_a <- ymax_a - ymin_a

panel_a <- ggplot(error_first, aes(x = analysis_group, y = perseveration_index,
                                    fill = analysis_group, color = analysis_group)) +
  geom_violin(alpha = 0.3, linewidth = 0.3, scale = "width", width = 0.7) +
  geom_jitter(width = 0.12, alpha = 0.35, size = 0.5) +
  geom_boxplot(width = 0.2, alpha = 0.3, outlier.shape = NA, fill = "white", color = "black") +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  scale_x_discrete(labels = setNames(x_labels_a, n_per_group_a$analysis_group)) +
  labs(x = NULL, y = "Perseveration index",
       title = paste0("Perseveration Index (KW p = ", kw_pi_text, ")")) +
  theme_pub + theme(legend.position = "none")

if (nrow(pairs_pi) > 0) {
  step_a <- yrange_a * 0.12
  base_a <- ymax_a + yrange_a * 0.06
  for (j in 1:nrow(pairs_pi)) {
    panel_a <- panel_a + geom_signif(
      comparisons = list(c(pairs_pi$g1[j], pairs_pi$g2[j])),
      annotations = pairs_pi$p_text[j],
      y_position = base_a + step_a * (j - 1),
      tip_length = 0.008, textsize = 2, vjust = -0.3, color = "gray30",
      size = 0.25
    )
  }
  top_a <- base_a + step_a * nrow(pairs_pi)
  panel_a <- panel_a + coord_cartesian(
    ylim = c(ymin_a - yrange_a * 0.02, top_a + yrange_a * 0.04), clip = "off")
}

# =============================================================================
# PANEL b: Error type composition (stacked bars)
# =============================================================================
# Revision 1: one weight per participant, matching panel f. Each participant with at
# least one sequencing error contributes their own error-type proportions (summing to
# 1); bars are the group means of those proportions, and the chi-square is computed on
# the participant-weighted table, with its p-value from 10,000 permutations of the
# diagnosis labels between participants (errors of one person are not independent).
err_types <- c("perseverative", "anticipatory", "other")
pt_props <- luria$errors_classified %>%
  filter(trial_id %in% first_ids) %>%
  left_join(ms_first %>% select(trial_id, patientcode), by = "trial_id") %>%
  count(patientcode, analysis_group, error_type) %>%
  complete(nesting(patientcode, analysis_group), error_type = err_types, fill = list(n = 0)) %>%
  group_by(patientcode) %>% mutate(prop = n / sum(n)) %>% ungroup()
error_comp <- pt_props %>%
  group_by(analysis_group, error_type) %>% summarise(pct = mean(prop), .groups = "drop") %>%
  mutate(
    analysis_group = factor(analysis_group, levels = group_levels),
    error_type = factor(error_type, levels = err_types,
                        labels = c("Perseverative", "Anticipatory", "Other"))
  )
pt_wide <- pt_props %>% select(patientcode, analysis_group, error_type, prop) %>%
  pivot_wider(names_from = error_type, values_from = prop)
pt_mat <- as.matrix(pt_wide[, err_types]); pt_grp <- factor(pt_wide$analysis_group, levels = group_levels)
chi_stat_pt <- function(g) suppressWarnings(chisq.test(rowsum(pt_mat, g))$statistic)
chi_b_obs <- chi_stat_pt(pt_grp)
set.seed(20261119)
chi_b_perm <- replicate(10000, chi_stat_pt(sample(pt_grp)))
chi_b <- list(statistic = chi_b_obs, p.value = (1 + sum(chi_b_perm >= chi_b_obs)) / (1 + length(chi_b_perm)))
chi_b_p <- if (chi_b$p.value < 0.001) sprintf("%.1e", chi_b$p.value) else sprintf("%.2f", chi_b$p.value)

n_errors_b <- pt_wide %>% count(analysis_group) %>%
  mutate(analysis_group = factor(analysis_group, levels = group_levels)) %>% arrange(analysis_group)
x_labels_b <- paste0(n_errors_b$analysis_group, "\n(N=", n_errors_b$n, ")")

panel_b <- ggplot(error_comp, aes(x = analysis_group, y = pct, fill = error_type)) +
  geom_col(alpha = 0.85, width = 0.7) +
  geom_text(aes(label = ifelse(pct > 0.08, sprintf("%.0f%%", pct * 100), "")),
            position = position_stack(vjust = 0.5), size = sz_7pt, color = "white") +
  scale_fill_manual(
    values = c("Perseverative" = "#c0392b", "Anticipatory" = "#e67e22", "Other" = "#95a5a6")
  ) +
  scale_x_discrete(labels = setNames(x_labels_b, n_errors_b$analysis_group)) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Mean proportion of errors", fill = NULL,
       title = bquote("Error Type Composition (" * chi^2 ~ "=" ~ .(sprintf("%.1f", chi_b$statistic)) *
                         ", p =" ~ .(chi_b_p) * ")")) +
  theme_pub +
  theme(legend.position = "bottom", legend.key.size = unit(0.25, "cm"),
        legend.margin = margin(t = 2),
        legend.box.margin = margin(t = 0))

# =============================================================================
# PANEL c: Speed vs accuracy, participant level, zero-error participants included
# =============================================================================
# Revision 1: the submitted version excluded zero-error hands (MSI floor), which
# created the apparent speed-accuracy coupling (Reviewer 3). All participants are
# shown; those without any sequencing error sit on the floor (MSI = -3).
speed_acc <- ms_first %>%
  filter(!is.na(median_reaction_time_ms), !is.na(MSI)) %>%
  group_by(patientcode, analysis_group) %>%
  summarise(median_reaction_time_ms = mean(median_reaction_time_ms), MSI = mean(MSI), .groups = "drop") %>%
  mutate(analysis_group = factor(analysis_group, levels = group_levels),
         at_floor = MSI <= -3 + 1e-9)
rho_c <- speed_acc %>% group_by(analysis_group) %>%
  summarise(rho = suppressWarnings(cor(median_reaction_time_ms, MSI, method = "spearman")),
            p = suppressWarnings(cor.test(median_reaction_time_ms, MSI, method = "spearman")$p.value),
            n = n(), .groups = "drop")
legend_labels_c <- setNames(sprintf("%s (N=%d)", rho_c$analysis_group, rho_c$n),
                            as.character(rho_c$analysis_group))
hd_nf <- speed_acc %>% filter(analysis_group == "HD", !at_floor)
hd_rt <- median(hd_nf$median_reaction_time_ms); hd_msi <- median(hd_nf$MSI)

# Layout as submitted (linear axis, 68% ellipses, quadrant labels); revision 1
# adds the zero-error participants (x on the MSI = -3 floor) and per-group rho.
xrange_c <- range(speed_acc$median_reaction_time_ms, na.rm = TRUE)
yrange_c <- range(speed_acc$MSI, na.rm = TRUE)
x_pad <- diff(xrange_c) * 0.18
y_pad <- diff(yrange_c) * 0.14
fast_x <- (xrange_c[1] - x_pad + hd_rt) / 2 - diff(xrange_c) * 0.04
slow_x <- hd_rt + (hd_rt - fast_x)
lab_gap <- diff(xrange_c) * 0.015                     # one-line quadrant labels sit just off the HD-median line
x_left <- min(xrange_c[1] - x_pad, hd_rt - diff(xrange_c) * 0.30)   # room for "Fast+Inaccurate"

panel_c <- ggplot(speed_acc, aes(x = median_reaction_time_ms, y = MSI, color = analysis_group)) +
  geom_hline(yintercept = hd_msi, linetype = "dashed", color = "gray50", linewidth = 0.4) +
  geom_vline(xintercept = hd_rt, linetype = "dashed", color = "gray50", linewidth = 0.4) +
  geom_point(aes(shape = at_floor), alpha = 0.45, size = 0.8) +
  stat_ellipse(level = 0.68, linewidth = 0.4, linetype = "solid") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), guide = "none") +
  annotate("text", x = hd_rt - lab_gap, y = yrange_c[1] - y_pad * 0.75,
           label = "Fast+Accurate", size = sz_7pt, color = "#27ae60", hjust = 1, vjust = 0.5) +
  annotate("text", x = hd_rt + lab_gap, y = yrange_c[1] - y_pad * 0.75,
           label = "Slow+Accurate", size = sz_7pt, color = "#2980b9", hjust = 0, vjust = 0.5) +
  annotate("text", x = hd_rt - lab_gap, y = yrange_c[2] + y_pad * 0.75,
           label = "Fast+Inaccurate", size = sz_7pt, color = "#f39c12", hjust = 1, vjust = 0.5) +
  annotate("text", x = hd_rt + lab_gap, y = yrange_c[2] + y_pad * 0.75,
           label = "Slow+Inaccurate", size = sz_7pt, color = "#c0392b", hjust = 0, vjust = 0.5) +
  annotate("text", x = Inf, y = yrange_c[2] + y_pad * 0.75,      # top-right corner, right-justified
           label = "Ellipses = 68% CI (\u00b11 SD)", size = sz_7pt, hjust = 1.02, color = "gray40") +
  annotate("text", x = Inf, y = yrange_c[1] - y_pad * 0.75,      # bottom-right corner, right-justified
           label = "x = no sequencing error", size = sz_7pt, hjust = 1.02, color = "gray40") +
  annotate("text", x = Inf, y = hd_msi + 0.16,
           label = "HD median", size = sz_7pt, hjust = 1.02, color = "gray50") +
  scale_color_manual(values = group_colors, labels = legend_labels_c, name = NULL) +
  coord_cartesian(xlim = c(x_left, xrange_c[2] + x_pad * 0.3),
                  ylim = c(yrange_c[1] - y_pad * 1.0, yrange_c[2] + y_pad * 1.0)) +
  labs(x = "Median RT (ms)", y = "MSI (log10 seq. error rate)",
       title = "Speed-Accuracy Dissociation") +
  theme_pub +
  theme(legend.position = c(1, 0.30), legend.justification = c(1, 0.5),   # legend box flush with the right edge
        legend.background = element_rect(fill = scales::alpha("white", 0.85), color = NA),
        legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.25, "cm"))

# =============================================================================
# PANEL d: Speed-accuracy quadrants, participant level (zero-error = accurate)
# =============================================================================
quadrant_data <- speed_acc %>%
  mutate(quadrant = case_when(
    median_reaction_time_ms <= hd_rt & MSI <= hd_msi ~ "Fast+Accurate",
    median_reaction_time_ms >  hd_rt & MSI <= hd_msi ~ "Slow+Accurate",
    median_reaction_time_ms <= hd_rt & MSI >  hd_msi ~ "Fast+Inaccurate",
    TRUE ~ "Slow+Inaccurate"),
    quadrant = factor(quadrant, levels = c("Fast+Accurate", "Slow+Accurate", "Fast+Inaccurate", "Slow+Inaccurate"))) %>%
  count(analysis_group, quadrant) %>%
  group_by(analysis_group) %>% mutate(pct = n / sum(n)) %>% ungroup()
chi_mat_d <- quadrant_data %>% select(analysis_group, quadrant, n) %>%
  pivot_wider(names_from = quadrant, values_from = n, values_fill = 0) %>% select(-analysis_group) %>% as.matrix()
set.seed(20261119)
chi_d <- suppressWarnings(chisq.test(chi_mat_d, simulate.p.value = TRUE, B = 1e5))
chi_d_p <- if (chi_d$p.value < 0.001) sprintf("%.1e", chi_d$p.value) else sprintf("%.3f", chi_d$p.value)
sp_pp <- quadrant_data %>% filter(analysis_group %in% c("SP-MS", "PP-MS")) %>%
  select(analysis_group, quadrant, n) %>% pivot_wider(names_from = quadrant, values_from = n, values_fill = 0)
sp_pp_p <- fisher.test(as.matrix(sp_pp[, -1]), simulate.p.value = TRUE, B = 1e5)$p.value

n_per_group_d <- quadrant_data %>% group_by(analysis_group) %>% summarise(total = sum(n))
x_labels_d <- paste0(n_per_group_d$analysis_group, "\n(N=", n_per_group_d$total, ")")
quadrant_colors <- c("Fast+Accurate" = "#27ae60", "Slow+Accurate" = "#2980b9",
                     "Fast+Inaccurate" = "#f39c12", "Slow+Inaccurate" = "#c0392b")

panel_d <- ggplot(quadrant_data, aes(x = analysis_group, y = pct, fill = quadrant)) +
  geom_col(alpha = 0.85, width = 0.7) +
  geom_text(aes(label = ifelse(pct > 0.08, sprintf("%.0f%%", pct * 100), "")),
            position = position_stack(vjust = 0.5), size = sz_7pt, color = "white") +
  scale_fill_manual(values = quadrant_colors) +
  scale_x_discrete(labels = setNames(x_labels_d, n_per_group_d$analysis_group)) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Proportion of participants", fill = NULL,
       title = bquote("Speed-Accuracy Profile (" * chi^2 ~ "=" ~ .(sprintf("%.1f", chi_d$statistic)) *
                         ", p =" ~ .(chi_d_p) * ")")) +
  guides(fill = guide_legend(nrow = 2)) +
  theme_pub +
  theme(legend.position = "bottom", legend.key.size = unit(0.25, "cm"),
        legend.text = element_text(size = 6.5),
        legend.margin = margin(t = -3),
        legend.box.margin = margin(t = -3))

# =============================================================================
# PANEL e: Complexity slope by group
# =============================================================================
slope_first <- luria$complexity_slopes %>%
  filter(trial_id %in% first_ids, !is.na(trial_slope)) %>%
  to_participant("trial_slope")

kw_slope <- kruskal.test(trial_slope ~ analysis_group, data = slope_first)
kw_slope_text <- if (kw_slope$p.value < 0.001) sprintf("%.1e", kw_slope$p.value) else sprintf("%.3f", kw_slope$p.value)

pw_slope <- pairwise.wilcox.test(slope_first$trial_slope,
                                  slope_first$analysis_group, p.adjust.method = "BH", exact = FALSE)
pairs_slope <- expand.grid(g1 = group_levels, g2 = group_levels, stringsAsFactors = FALSE) %>%
  filter(match(g1, group_levels) < match(g2, group_levels))
pairs_slope$p <- sapply(1:nrow(pairs_slope), function(j)
  pw_slope$p.value[pairs_slope$g2[j], pairs_slope$g1[j]])
pairs_slope <- pairs_slope %>%
  filter(p < 0.05) %>%
  mutate(span = match(g2, group_levels) - match(g1, group_levels)) %>%
  arrange(span)
pairs_slope$p_text <- sapply(pairs_slope$p, function(pv) {
  if (pv < 1e-10) sprintf("%.0e", pv)
  else if (pv < 0.001) sprintf("%.1e", pv)
  else sprintf("%.3f", pv)
})

n_per_group_e <- slope_first %>% count(analysis_group)
x_labels_e <- paste0(n_per_group_e$analysis_group, "\n(N=", n_per_group_e$n, ")")

ymax_e <- max(slope_first$trial_slope, na.rm = TRUE)
ymin_e <- min(slope_first$trial_slope, na.rm = TRUE)
yrange_e <- ymax_e - ymin_e

panel_e <- ggplot(slope_first, aes(x = analysis_group, y = trial_slope,
                                    fill = analysis_group, color = analysis_group)) +
  geom_violin(alpha = 0.3, linewidth = 0.3, scale = "width", width = 0.7) +
  geom_jitter(width = 0.12, alpha = 0.35, size = 0.5) +
  geom_boxplot(width = 0.2, alpha = 0.3, outlier.shape = NA, fill = "white", color = "black") +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  scale_x_discrete(labels = setNames(x_labels_e, n_per_group_e$analysis_group)) +
  labs(x = NULL, y = "Complexity slope (ms/level)",
       title = paste0("Complexity Slope (KW p = ", kw_slope_text, ")")) +
  theme_pub + theme(legend.position = "none")

if (nrow(pairs_slope) > 0) {
  step_e <- yrange_e * 0.12
  base_e <- ymax_e + yrange_e * 0.06
  for (j in 1:nrow(pairs_slope)) {
    panel_e <- panel_e + geom_signif(
      comparisons = list(c(pairs_slope$g1[j], pairs_slope$g2[j])),
      annotations = pairs_slope$p_text[j],
      y_position = base_e + step_e * (j - 1),
      tip_length = 0.008, textsize = 2, vjust = -0.3, color = "gray30",
      size = 0.25
    )
  }
  top_e <- base_e + step_e * nrow(pairs_slope)
  panel_e <- panel_e + coord_cartesian(
    ylim = c(ymin_e - yrange_e * 0.02, top_e + yrange_e * 0.04), clip = "off")
}

# =============================================================================
# PANEL f: Drawing Duration x Shape Complexity interaction (line plot)
# =============================================================================
trial_meta <- ms_first %>% select(trial_id, analysis_group)

raw_by_shape <- ms_timing %>%
  filter(trial_id %in% first_ids,
         !is.na(drawing_duration_ms), drawing_duration_ms >= 0,
         drawing_duration_ms <= 3000,
         shape_category %in% c("Dot", "Line", "Circle"),
         shapeTypeReceived != "NOT_RECOGNIZED") %>%
  left_join(trial_meta, by = "trial_id") %>%
  filter(!is.na(analysis_group)) %>%
  mutate(shape_category = factor(shape_category, levels = c("Dot", "Line", "Circle")),
         analysis_group = factor(analysis_group, levels = group_levels))

shape_summary <- raw_by_shape %>%
  group_by(analysis_group, shape_category) %>%
  summarise(
    median_draw = median(drawing_duration_ms),
    q25 = quantile(drawing_duration_ms, 0.25),
    q75 = quantile(drawing_duration_ms, 0.75),
    .groups = "drop"
  )

n_per_group_f <- raw_by_shape %>% distinct(trial_id, analysis_group) %>% count(analysis_group)
legend_labels_f <- setNames(
  paste0(n_per_group_f$analysis_group, " (N=", n_per_group_f$n, ")"),
  n_per_group_f$analysis_group
)

# Revision 1: the submitted title's "F = 58.7" was hard-coded. The Diagnosis x Shape
# interaction is now computed on the plotted strokes with a mixed model that nests
# strokes in hands in participants (likelihood-ratio test).
stopifnot(all(c("patientcode", "hand") %in% names(raw_by_shape)))   # carried by ms_timing
m_f0 <- suppressMessages(lme4::lmer(drawing_duration_ms ~ analysis_group + shape_category +
                                      (1 | patientcode) + (1 | patientcode:hand), data = raw_by_shape, REML = FALSE))
m_f1 <- suppressMessages(update(m_f0, . ~ . + analysis_group:shape_category))
lrt_f <- anova(m_f0, m_f1)
f_p <- lrt_f$`Pr(>Chisq)`[2]
f_title <- bquote("Diagnosis x Shape interaction (" * chi^2 ~ "=" ~ .(sprintf("%.1f", lrt_f$Chisq[2])) *
                    ", p" ~ .(if (f_p < 2e-16) "< 2e-16" else sprintf("= %.1e", f_p)) * ")")
panel_f <- ggplot(shape_summary, aes(x = shape_category, y = median_draw,
                                      color = analysis_group, group = analysis_group)) +
  geom_line(linewidth = 0.4) +
  geom_point(size = 1.5) +
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.08, alpha = 0.5, linewidth = 0.3) +
  scale_color_manual(values = group_colors, labels = legend_labels_f, name = NULL) +
  labs(x = NULL, y = "Drawing duration (ms)", title = f_title) +
  theme_pub +
  theme(legend.position = c(0.2, 0.75),
        legend.background = element_rect(fill = scales::alpha("white", 0.85), color = NA),
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.25, "cm"))

# =============================================================================
# COMBINE 6 PANELS (order matches manuscript: complexity -> perseveration -> speed-accuracy)
# =============================================================================
row1 <- panel_e + panel_f + plot_layout(widths = c(1, 1))
row2 <- panel_a + panel_b + plot_layout(widths = c(1, 1))
row3 <- panel_c + panel_d + plot_layout(widths = c(1, 1))

combined <- row1 / row2 / row3 +
  plot_layout(heights = c(1.3, 1, 1.3)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 10),
        plot.title.position = "plot")

fig_w_mm <- 180
fig_h_mm <- 198

# Revision 1: the tests shown in the figure, saved so that the supplementary tables
# and the text quote exactly the same numbers (scripts/revision/rev07_supplementary_tables.R).
sa_q <- quadrant_data %>% group_by(analysis_group) %>%
  summarise(slow_acc = 100 * sum(n[quadrant == "Slow+Accurate"]) / sum(n), .groups = "drop")
readr::write_csv(tibble::tibble(
  stat = c("error_composition_chisq", "error_composition_perm_p", "error_composition_n_participants",
           "quadrant_chisq", "quadrant_mc_p", "sp_vs_pp_fisher_p", "slow_acc_pct_SP", "slow_acc_pct_PP",
           paste0("rho_rt_msi_", rho_c$analysis_group), "shape_interaction_chisq", "shape_interaction_df", "shape_interaction_p"),
  value = c(unname(chi_b$statistic), chi_b$p.value, nrow(pt_wide), unname(chi_d$statistic), chi_d$p.value, sp_pp_p,
            sa_q$slow_acc[sa_q$analysis_group == "SP-MS"], sa_q$slow_acc[sa_q$analysis_group == "PP-MS"],
            rho_c$rho, lrt_f$Chisq[2], lrt_f$Df[2], lrt_f$`Pr(>Chisq)`[2])),
  file.path(outdir, "revision", "fig5_stats.csv"))

ggsave(file.path(msfigdir, "fig5_luria.png"), combined,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved fig5_luria (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
