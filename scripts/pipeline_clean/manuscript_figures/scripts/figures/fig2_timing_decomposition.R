# =============================================================================
# Publication Figure: Timing Decomposition
# =============================================================================
source("scripts/00_setup.R")
library(patchwork)

timing <- readRDS(file.path(rdsdir, "ms_timing.rds"))
ms_trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
valid_trials <- ms_trials %>% filter(qc_status != "fail") %>% pull(trial_id)

events <- timing %>%
  filter(trial_id %in% valid_trials, shape_category != "Other", in_complete_seq == TRUE) %>%
  arrange(trial_id, event_idx) %>%
  group_by(trial_id) %>% mutate(prev_shape = lag(shape_category)) %>% ungroup() %>%
  left_join(ms_trials %>% select(trial_id, analysis_group), by = "trial_id")

shape_colors <- c("Dot" = "#E91E63", "Line" = "#673AB7", "Circle" = "#009688")
shape_levels <- c("Dot", "Line", "Circle")

sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt

# --- Panel A: RT density by previous/upcoming shape (pooled across groups) ---
events_rt <- events %>%
  filter(!is.na(reaction_time_ms), reaction_time_ms >= 50, reaction_time_ms <= 2000,
         !is.na(prev_shape), prev_shape != "Other")

rt_combined <- bind_rows(
  events_rt %>% select(reaction_time_ms, shape = prev_shape) %>% mutate(condition = "Previous shape"),
  events_rt %>% select(reaction_time_ms, shape = shape_category) %>% mutate(condition = "Upcoming shape")
) %>% mutate(shape = factor(shape, levels = shape_levels),
             condition = factor(condition, levels = c("Previous shape", "Upcoming shape")))

rt_medians <- rt_combined %>%
  group_by(condition, shape) %>%
  summarize(med = median(reaction_time_ms), .groups = "drop")

# Revision 1: the shape effect is the share of variance explained by shape in
# mixed models with strokes nested in runs, hands and participants
# (scripts/revision/rev04_events_luria.R); medians are computed here.
dissoc <- readr::read_csv(file.path(outdir, "revision", "rev04_A_timing_dissociation.csv"),
                          show_col_types = FALSE)
r2_of <- function(m) dissoc$marginal_R2_shape[dissoc$measure == m]
d_med <- rt_medians %>% group_by(condition) %>% summarise(d = max(med) - min(med), .groups = "drop")
stat_ann <- tibble(
  condition = factor(c("Previous shape", "Upcoming shape"),
                     levels = c("Previous shape", "Upcoming shape")),
  lab1 = sprintf("R^2~\"(shape) = %.3f\"", c(r2_of("RT by previous shape"), r2_of("RT by upcoming shape"))),
  lab2 = sprintf("Delta~\"median = %.0f ms\"", d_med$d[match(c("Previous shape", "Upcoming shape"), d_med$condition)])
)

p_rt <- ggplot(rt_combined, aes(x = reaction_time_ms, fill = shape)) +
  geom_density(alpha = 0.45, linewidth = 0.3) +
  geom_vline(data = rt_medians, aes(xintercept = med, color = shape),
             linetype = "dashed", linewidth = 0.5) +
  geom_text(data = stat_ann, aes(x = 780, y = 0.0025, label = lab1),
            parse = TRUE, size = sz_8pt, hjust = 0, inherit.aes = FALSE) +
  geom_text(data = stat_ann, aes(x = 780, y = 0.0021, label = lab2),
            parse = TRUE, size = sz_8pt, hjust = 0, inherit.aes = FALSE) +
  facet_wrap(~condition, ncol = 2) +
  scale_fill_manual(values = shape_colors, name = "Shape") +
  scale_color_manual(values = shape_colors, guide = "none") +
  scale_x_continuous(limits = c(50, 1200), breaks = seq(0, 1200, 200)) +
  labs(x = "Reaction time (ms)", y = "Density",
       title = "Reaction time is largely independent of shape context") +
  theme_minimal(base_size = 8) +
  theme(legend.position = c(0.88, 0.35),
        legend.direction = "vertical",
        legend.background = element_rect(fill = "white", color = NA),
        legend.key.size = unit(0.25, "cm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        strip.text = element_text(size = 8))

# --- Panel B: Drawing duration density by shape (pooled across groups) ---
events_draw <- events %>%
  filter(!is.na(drawing_duration_ms), drawing_duration_ms > 0, drawing_duration_ms <= 1500) %>%
  mutate(shape_category = factor(shape_category, levels = shape_levels))

draw_meds <- events_draw %>%
  group_by(shape_category) %>%
  summarize(med = median(drawing_duration_ms), .groups = "drop")

p_draw <- ggplot(events_draw, aes(x = drawing_duration_ms, fill = shape_category)) +
  geom_density(alpha = 0.45, linewidth = 0.3) +
  geom_vline(data = draw_meds, aes(xintercept = med, color = shape_category),
             linetype = "dashed", linewidth = 0.5) +
  scale_fill_manual(values = shape_colors, name = "Shape") +
  scale_color_manual(values = shape_colors, guide = "none") +
  scale_x_continuous(limits = c(0, 1500), breaks = seq(0, 1500, 250)) +
  annotate("text", x = 120, y = 0.0115, label = sprintf("Dot\n%.0f ms", draw_meds$med[draw_meds$shape_category == "Dot"]),
           size = sz_8pt, hjust = 0, color = "#E91E63") +
  annotate("text", x = 335, y = 0.0115, label = sprintf("Line\n%.0f ms", draw_meds$med[draw_meds$shape_category == "Line"]),
           size = sz_8pt, hjust = 0, color = "#673AB7") +
  annotate("text", x = 665, y = 0.0115, label = sprintf("Circle\n%.0f ms", draw_meds$med[draw_meds$shape_category == "Circle"]),
           size = sz_8pt, hjust = 0, color = "#009688") +
  annotate("text", x = 1050, y = 0.010, size = sz_8pt, hjust = 0,
           label = sprintf("R^2~\"(shape) = %.2f\"", r2_of("Drawing duration by shape")), parse = TRUE) +
  annotate("text", x = 1050, y = 0.0085, size = sz_8pt, hjust = 0,
           label = sprintf("Delta~\"median = %.0f ms\"", diff(range(draw_meds$med))), parse = TRUE) +
  labs(x = "Drawing duration (ms)", y = "Density",
       title = "Drawing duration depends strongly on shape complexity") +
  theme_minimal(base_size = 8) +
  theme(legend.position = c(0.88, 0.35),
        legend.direction = "vertical",
        legend.background = element_rect(fill = "white", color = NA),
        legend.key.size = unit(0.25, "cm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7))

# --- Panel C: Raw vs Adjusted drawing duration, HD vs MS dodged by shape ---
group_colors_c <- c("HD" = "#4CAF50", "MS" = "#FF9800")

events_adj <- events %>%
  filter(!is.na(drawing_duration_ms), drawing_duration_ms > 0,
         drawing_duration_ms <= 3000, !is.na(drawing_duration_adj)) %>%
  mutate(shape_category = factor(shape_category, levels = shape_levels),
         disease_group = ifelse(analysis_group == "HD", "HD", "MS"),
         disease_group = factor(disease_group, levels = c("HD", "MS")))

events_long <- events_adj %>%
  select(shape_category, disease_group, Raw = drawing_duration_ms, Adjusted = drawing_duration_adj) %>%
  pivot_longer(cols = c(Raw, Adjusted), names_to = "measure", values_to = "duration") %>%
  mutate(measure = factor(measure, levels = c("Raw", "Adjusted")))

n_labels <- events_adj %>%
  count(shape_category, disease_group) %>%
  mutate(measure = factor("Raw", levels = c("Raw", "Adjusted")))
n_labels_adj <- n_labels %>% mutate(measure = factor("Adjusted", levels = c("Raw", "Adjusted")))
n_labels_all <- bind_rows(n_labels, n_labels_adj)

p_adj <- ggplot(events_long, aes(x = shape_category, y = duration, fill = disease_group)) +
  geom_violin(alpha = 0.6, linewidth = 0.3, scale = "width", position = position_dodge(0.9)) +
  geom_boxplot(aes(group = interaction(shape_category, disease_group)),
               width = 0.2, fill = "white", alpha = 0.8, outlier.shape = NA,
               position = position_dodge(0.9)) +
  geom_text(data = n_labels_all %>% mutate(
              lbl = paste0("N=", trimws(format(n, big.mark = ",")))),
            aes(x = shape_category, y = -350, label = lbl, group = disease_group,
            color = disease_group),
            position = position_dodge(0.9), size = sz_7pt, show.legend = FALSE) +
  scale_color_manual(values = c("HD" = "#388E3C", "MS" = "#E65100")) +
  facet_wrap(~measure, ncol = 2) +
  scale_fill_manual(values = group_colors_c, name = "Group") +
  scale_y_continuous(limits = c(-450, 1500), breaks = seq(0, 1500, 500)) +
  labs(x = NULL, y = "Drawing duration (ms)",
       title = "Complexity adjustment removes shape effect, preserves disease signal (N = strokes)") +
  theme_minimal(base_size = 8) +
  theme(legend.position = c(0.06, 0.85),
        legend.direction = "vertical",
        legend.background = element_rect(fill = "white", color = NA),
        legend.key.size = unit(0.25, "cm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        strip.text = element_text(size = 8),
        plot.margin = margin(5, 5, 5, 5))

# --- Combine ---
fig <- p_rt / p_draw / p_adj +
  plot_layout(heights = c(1, 1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 10))

fig_w_mm <- 180
fig_h_mm <- 176

ggsave(file.path(msfigdir, "fig2_timing_decomposition.png"), fig,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved fig2_timing_decomposition (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
