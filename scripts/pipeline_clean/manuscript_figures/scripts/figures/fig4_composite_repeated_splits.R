# =============================================================================
# Publication Figure 4 (Revision 1): Motor Sequencing Composite, evaluated over
# 500 repeated participant-level 70/30 splits (no participant in both sets,
# stepwise selection repeated inside every training set).
#   A  Held-out concordance (Harrell's C) of every model, 500 splits
#   B  Paired gains in held-out C within the same split
#   C  Odds ratios per SD (full-data MSC-2 and MSC-6) with selection frequency
#   D  Out-of-fold MSC-2 by diagnosis
#   E  Calibration of held-out predicted probabilities (MSC-2)
#   F  Test-retest reliability of MSC-2 (single run and mean of 3 runs)
# Inputs: rds/ordinal_repeated_splits.rds (step 06b),
#         revision/rev03_icc_lmm.csv (scripts/revision/rev03_reliability_practice.R)
# Replaces fig4_ordinal_regression.R (single split with healthy donors in both sets).
# 180 mm wide (205 mm high), fonts 7-8 pt, no bold, lowercase panel tags.
# =============================================================================
library(dplyr); library(ggplot2); library(tidyr); library(patchwork); library(readr)
select <- dplyr::select
source("scripts/00_setup.R")

ors <- readRDS(file.path(rdsdir, "ordinal_repeated_splits.rds"))
icc <- read_csv(file.path(outdir, "revision", "rev03_icc_lmm.csv"), show_col_types = FALSE)
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))

sz_7pt <- 7 / .pt
base_theme <- theme_minimal(base_size = 8) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 8, face = "plain"),
        axis.title = element_text(size = 8), axis.text = element_text(size = 7, color = "black"),
        legend.text = element_text(size = 7), legend.title = element_blank(),
        strip.text = element_text(size = 7, face = "plain"), plot.tag = element_text(size = 10, face = "plain"))
col_comp <- "#7b2fbf"; col_age <- "gray45"; col_single <- "#90a4ae"

model_lab <- c(AgeSex_MSC2 = "Age + sex + MSC-2", AgeSex = "Age + sex", MSC2 = "MSC-2",
               MSC6 = "MSC-6", Stepwise = "Stepwise (re-selected)",
               `single:norm_seq_impairment` = "MSD", `single:median_reaction_time_ms` = "Median RT",
               `single:min_reaction_time_ms` = "iSMPT", `single:RTLa` = "RTLa",
               `single:median_drawing_duration_adj` = "MET", `single:MSI` = "MSI", `single:SDI` = "SDI")
term_lab <- c(norm_seq_impairment = "MSD", median_reaction_time_ms = "Median RT",
              min_reaction_time_ms = "iSMPT", median_drawing_duration_adj = "MET", MSI = "MSI", SDI = "SDI")

# ---------------------------------------------------------------- A ---------
ps <- ors$per_split %>% filter(model %in% names(model_lab)) %>%
  mutate(label = model_lab[model],
         kind = case_when(grepl("^single", model) ~ "Single biomarker",
                          model == "AgeSex" ~ "Age + sex",
                          model == "AgeSex_MSC2" ~ "Age + sex + MSC-2", TRUE ~ "Composite"))
ord <- ps %>% group_by(label) %>% summarise(m = median(c_hand), .groups = "drop") %>% arrange(m) %>% pull(label)
ps$label <- factor(ps$label, levels = ord)
med_lab <- ps %>% group_by(label, kind) %>% summarise(m = median(c_hand), .groups = "drop")
panel_a <- ggplot(ps, aes(x = c_hand, y = label, fill = kind)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.3, color = "gray50") +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3, width = 0.65) +
  geom_text(data = med_lab, aes(x = 0.99, y = label, label = sprintf("%.3f", m)),
            size = sz_7pt, hjust = 1, inherit.aes = FALSE) +
  scale_fill_manual(values = c(Composite = col_comp, `Age + sex` = col_age,
                               `Age + sex + MSC-2` = "#c5a3e8", `Single biomarker` = col_single),
                    breaks = c("Composite", "Single biomarker", "Age + sex", "Age + sex + MSC-2")) +
  scale_x_continuous(limits = c(0.45, 1), breaks = seq(0.5, 1, 0.1)) +
  labs(x = "Held-out concordance (C), 500 splits", y = NULL,
       title = "HD < RR-MS < P-MS, held out") +
  guides(fill = guide_legend(nrow = 2)) +
  base_theme + theme(legend.position = "bottom", legend.location = "plot",
                     legend.justification = "left", legend.key.size = unit(3, "mm"))

# ---------------------------------------------------------------- B ---------
pr <- ors$per_split %>% filter(model %in% c("MSC2", "MSC6", "AgeSex", "AgeSex_MSC2", "single:norm_seq_impairment")) %>%
  select(split, model, c_hand) %>% pivot_wider(names_from = model, values_from = c_hand) %>%
  transmute(`Age + sex + MSC-2 vs age + sex` = AgeSex_MSC2 - AgeSex,
            `MSC-2 vs MSD alone` = MSC2 - `single:norm_seq_impairment`,
            `MSC-6 vs MSC-2` = MSC6 - MSC2) %>%
  pivot_longer(everything(), names_to = "contrast", values_to = "delta") %>%
  mutate(contrast = factor(contrast, levels = rev(c("Age + sex + MSC-2 vs age + sex", "MSC-2 vs MSD alone", "MSC-6 vs MSC-2"))))
pr_lab <- pr %>% group_by(contrast) %>%
  summarise(lab = sprintf("median %+.3f; better in %.0f%%", median(delta), 100 * mean(delta > 0)), .groups = "drop")
panel_b <- ggplot(pr, aes(x = delta, y = contrast)) +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "gray40") +
  geom_violin(fill = "#d1c4e9", color = NA, scale = "width", width = 0.55) +
  geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.3) +
  geom_text(data = pr_lab, aes(x = 0.118, y = contrast, label = lab), size = sz_7pt, hjust = 1,
            vjust = -2.2, inherit.aes = FALSE) +
  scale_x_continuous(limits = c(-0.12, 0.12)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.9))) +
  labs(x = "Difference in held-out C (same split)", y = NULL, title = "Paired comparisons") + base_theme

# ---------------------------------------------------------------- C ---------
sel <- ors$selection %>% mutate(term = predictor)
ors_c <- ors$coefficients %>% filter(model %in% c("MSC2", "MSC6")) %>%
  left_join(sel %>% select(term, pct_selected), by = "term") %>%
  mutate(pct_selected = coalesce(pct_selected, 0),
         label = sprintf("%s (%.0f%%)", term_lab[term], pct_selected),
         model = recode(model, MSC2 = "MSC-2", MSC6 = "MSC-6"))
lev_c <- ors_c %>% filter(model == "MSC-6") %>% arrange(pct_selected) %>% pull(label)
ors_c$label <- factor(ors_c$label, levels = lev_c)
panel_c <- ggplot(ors_c, aes(x = or_per_sd, y = label, color = model, shape = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, color = "gray50") +
  geom_pointrange(aes(xmin = or_lo, xmax = or_hi), position = position_dodge(width = 0.55),
                  size = 0.25, linewidth = 0.4) +
  scale_x_log10() + scale_color_manual(values = c(`MSC-2` = col_comp, `MSC-6` = "#E65100")) +
  labs(x = "Odds ratio per SD (95% CI), all data", y = NULL,
       title = "Weights (% of splits selected)") +
  base_theme + theme(legend.position = "bottom", legend.key.size = unit(3, "mm"))

# ---------------------------------------------------------------- D ---------
oof <- ors$oof %>% mutate(analysis_group = factor(analysis_group, levels = group_levels))
n_lab <- oof %>% group_by(analysis_group) %>%
  summarise(n_pt = n_distinct(patientcode), n_hd = n(), .groups = "drop") %>%
  mutate(n = sprintf("%s\nN=%d\n(%d hands)", analysis_group, n_pt, n_hd))
panel_d <- ggplot(oof, aes(x = analysis_group, y = msc2_oof, fill = analysis_group)) +
  geom_violin(alpha = 0.5, color = NA, scale = "width") +
  geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = 0.3, fill = "white") +
  scale_x_discrete(labels = setNames(n_lab$n, as.character(n_lab$analysis_group))) +
  scale_fill_manual(values = group_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  labs(x = NULL, y = "MSC-2, out-of-fold score", title = "Held-out composite score by diagnosis") + base_theme

# ---------------------------------------------------------------- E ---------
cut_lev <- c("P(RR-MS or P-MS)", "P(P-MS)")
cal <- ors$calibration_curve %>% filter(model == "MSC2") %>%
  mutate(cut = factor(recode(cut, p_ge1 = cut_lev[1], p_ge2 = cut_lev[2]), levels = cut_lev))
cal_txt <- ors$calibration %>% filter(model == "MSC2") %>%
  mutate(cut = factor(recode(cut, ge1 = cut_lev[1], ge2 = cut_lev[2]), levels = cut_lev),
         lab = sprintf("intercept %.2f\nslope %.2f", calib_intercept, calib_slope))
panel_e <- ggplot(cal, aes(x = mean_pred, y = obs)) +
  geom_abline(linetype = "dashed", linewidth = 0.3, color = "gray50") +
  geom_line(color = col_comp, linewidth = 0.4) + geom_point(color = col_comp, size = 0.9) +
  geom_text(data = cal_txt, aes(x = 0.98, y = 0.03, label = lab), size = sz_7pt, hjust = 1,
            vjust = 0, inherit.aes = FALSE) +
  facet_wrap(~cut) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted probability (held out)", y = "Observed proportion", title = "Calibration, MSC-2") + base_theme

# ---------------------------------------------------------------- F ---------
icc_f <- icc %>% filter(biomarker == "MSC-2") %>%
  mutate(cond = ifelse(window_days == 30, "Primary QC, 30 days",
                       paste0(tools::toTitleCase(rule), " QC, 90 days")),
         cond = sub("^Sufficiency", "Sufficiency-only", cond),
         cond = factor(cond, levels = rev(c("Primary QC, 90 days", "Strict QC, 90 days", "Sufficiency-only QC, 90 days",
                                            "Submitted QC, 90 days", "Primary QC, 30 days"))),
         lab = sprintf("N=%d (%d hands)", n_participants, n_hands))
panel_f <- ggplot(icc_f, aes(y = cond)) +
  annotate("rect", xmin = c(0.4, 0.6, 0.75), xmax = c(0.6, 0.75, 1), ymin = -Inf, ymax = Inf,
           fill = c("gray97", "gray93", "gray89")) +
  geom_pointrange(aes(x = icc, xmin = icc_lo, xmax = icc_hi, shape = "Single run"), color = col_comp,
                  size = 0.25, linewidth = 0.4) +
  geom_point(aes(x = icc_mean3, shape = "Mean of 3 runs"), color = col_comp, size = 1.6) +
  geom_text(aes(x = 1.0, label = lab), size = sz_7pt, hjust = 1) +
  scale_shape_manual(values = c(`Single run` = 16, `Mean of 3 runs` = 17)) +
  scale_x_continuous(limits = c(0.4, 1.0), breaks = c(0.4, 0.6, 0.75, 0.9)) +
  labs(x = "ICC (95% CI); bands fair / good / excellent", y = NULL, title = "Test-retest reliability, MSC-2") +
  base_theme + theme(legend.position = "bottom", legend.key.size = unit(3, "mm"))

# ---------------------------------------------------------------- layout ----
# Revision 1, author-approved layout (v3 of scripts/revision/fig4_layout_alternatives.R):
# panel a as median + 95% range, legends inside the panels, calibration without
# forced square coordinates, reliability with N in the row labels; every panel
# wrapped so its plot area is not aligned to panel a's long labels.
# ---- panel a, compact: median and 95% range over the 500 splits -------------
a_sum <- ps %>% group_by(label, kind) %>%
  summarise(m = median(c_hand), lo = quantile(c_hand, .025), hi = quantile(c_hand, .975), .groups = "drop")
fill_kind <- c(Composite = col_comp, `Age + sex` = col_age, `Age + sex + MSC-2` = "#b085e0",
               `Single biomarker` = col_single)
panel_a2 <- ggplot(a_sum, aes(y = label, color = kind)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.3, color = "gray50") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.6) +
  geom_point(aes(x = m), size = 1.4) +
  geom_text(aes(x = hi + 0.006, label = sprintf("%.3f", m)), size = sz_7pt, hjust = 0, color = "black") +
  scale_color_manual(values = fill_kind, breaks = c("Composite", "Single biomarker", "Age + sex", "Age + sex + MSC-2")) +
  scale_x_continuous(limits = c(0.45, 0.9), breaks = seq(0.5, 0.9, 0.1)) +
  labs(x = "Held-out C, median and 95% range", y = NULL,
       title = "Held-out concordance, HD < RR-MS < P-MS") +
  base_theme +
  theme(legend.position = "inside", legend.position.inside = c(0.01, 0.99),
        legend.justification = c(0, 1), legend.key.size = unit(2.5, "mm"),
        legend.background = element_rect(fill = "white", color = NA),
        panel.grid.major.y = element_blank())

panel_c2 <- panel_c + theme(legend.position = "inside", legend.position.inside = c(0.98, 0.03),
                            legend.justification = c(1, 0), legend.direction = "vertical",
                            legend.background = element_rect(fill = "white", color = NA))
panel_e2 <- suppressMessages(panel_e + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + theme(panel.spacing = unit(4, "mm")))
# panel f rebuilt for a half-width cell: N in the row labels, short conditions
icc_f2 <- icc_f %>%
  mutate(cond2 = recode(as.character(cond), "Primary QC, 90 days" = "Primary, 90 d", "Strict QC, 90 days" = "Strict, 90 d",
                        "Sufficiency-only QC, 90 days" = "Sufficiency, 90 d", "Submitted QC, 90 days" = "HD-only, 90 d",
                        "Primary QC, 30 days" = "Primary, 30 d"),
         row = sprintf("%s · N = %d (%d hands)", cond2, n_participants, n_hands))
icc_f2$row <- factor(icc_f2$row, levels = icc_f2$row[order(as.integer(icc_f2$cond))])
panel_f2 <- ggplot(icc_f2, aes(y = row)) +
  annotate("rect", xmin = c(0.4, 0.6, 0.75), xmax = c(0.6, 0.75, 1), ymin = -Inf, ymax = Inf,
           fill = c("gray97", "gray93", "gray89")) +
  geom_pointrange(aes(x = icc, xmin = icc_lo, xmax = icc_hi, shape = "Single run"), color = col_comp,
                  size = 0.25, linewidth = 0.4) +
  geom_point(aes(x = icc_mean3, shape = "Mean of 3 runs"), color = col_comp, size = 1.6) +
  scale_shape_manual(values = c(`Single run` = 16, `Mean of 3 runs` = 17), breaks = c("Single run", "Mean of 3 runs")) +
  scale_x_continuous(limits = c(0.4, 1.0), breaks = c(0.4, 0.6, 0.75, 0.9), expand = c(0, 0)) +
  labs(x = "ICC (95% CI)", y = NULL, title = "Test-retest reliability, MSC-2") +
  base_theme + theme(legend.position = "inside", legend.position.inside = c(0.01, 0.02),
                     legend.justification = c(0, 0), legend.key.size = unit(2.5, "mm"),
                     legend.background = element_rect(fill = "white", color = NA))
W <- function(p) wrap_elements(full = p)

# ---------------------------------------------------------------- compose ---
fig <- (W(panel_a2) | (W(panel_b) / W(panel_c2))) / (W(panel_d) | W(panel_e2)) / W(panel_f2) +
  plot_layout(heights = c(1.2, 0.85, 0.45)) +
  plot_annotation(tag_levels = "a", theme = theme(plot.tag = element_text(size = 10, face = "plain")))
ggsave(file.path(msfigdir, "fig4_ordinal_regression.png"), fig, width = 180, height = 205, units = "mm",
       dpi = 300, bg = "white")
cat("Saved fig4_ordinal_regression (revision 1: repeated participant-level splits, layout v3)\n")
