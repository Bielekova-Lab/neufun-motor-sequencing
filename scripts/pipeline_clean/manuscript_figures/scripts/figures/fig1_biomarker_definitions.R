# =============================================================================
# Publication Figure: Biomarker Definitions (v2)
# Schematic showing how each of the 7 digital biomarkers is derived from
# the motor sequencing task. 4x2 grid + timeline. 8th panel = domain summary.
# Frontiers compliant: 180mm wide, all fonts >= 8pt at print size, 300 DPI
# =============================================================================
source("scripts/00_setup.R")
library(patchwork)

set.seed(42)

# --- Frontiers dimensions ---
fig_w_mm <- 180
fig_h_mm <- 120
fig_w_in <- fig_w_mm / 25.4  # 7.09 in
fig_h_in <- fig_h_mm / 25.4  # 4.72 in

# --- Color palette ---
col_rt       <- "#1565c0"
col_draw     <- "#2e7d32"
col_correct  <- "#c8e6c9"
col_wrong    <- "#ffcdd2"
col_unrec    <- "#e0e0e0"
col_seq      <- "#fff9c4"
col_accent   <- "#c62828"
col_gray     <- "gray50"

# Domain colors
col_dom_seq  <- "#4caf50"
col_dom_tim  <- "#2196f3"
col_dom_exec <- "#ff9800"
col_dom_acc  <- "#9c27b0"

# --- Font size constants (ggplot geom_text size is in mm) ---
sz_7pt  <- 7 / .pt
sz_8pt  <- 8 / .pt
sz_9pt  <- 9 / .pt

# =============================================================================
# TOP PANEL: Timeline showing timing decomposition
# =============================================================================

events <- tibble(
  idx = 1:9,
  shape = c("DOT", "CIR", "LINE", "DOT", "CIR", "LINE", "DOT", "CIR", "LINE"),
  outcome = c("CORRECT", "CORRECT", "CORRECT", "CORRECT", "CORRECT", "WRONG_SHAPE",
              "CORRECT", "UNRECOGNIZED", "CORRECT"),
  rt_ms = c(NA, 360, 340, 380, 350, 330, 370, 360, 345),
  draw_ms = c(95, 640, 310, 90, 650, 300, 100, 620, 320)
)

events <- events %>%
  mutate(rt_start = 0, rt_end = 0, draw_start = 0, draw_end = 0)

pos <- 0
for (i in 1:nrow(events)) {
  if (i == 1) {
    events$rt_start[i] <- pos
    events$rt_end[i] <- pos
    events$draw_start[i] <- pos
    events$draw_end[i] <- pos + events$draw_ms[i]
  } else {
    events$rt_start[i] <- pos
    events$rt_end[i] <- pos + events$rt_ms[i]
    events$draw_start[i] <- events$rt_end[i]
    events$draw_end[i] <- events$rt_end[i] + events$draw_ms[i]
  }
  pos <- events$draw_end[i]
}

total_time <- max(events$draw_end)

p_timeline <- ggplot() +
  geom_rect(data = events %>% filter(idx > 1),
            aes(xmin = rt_start, xmax = rt_end, ymin = -0.5, ymax = 0.5),
            fill = col_rt, alpha = 0.3, color = col_rt, linewidth = 0.3) +
  geom_rect(data = events,
            aes(xmin = draw_start, xmax = draw_end, ymin = -0.5, ymax = 0.5),
            fill = col_draw, alpha = 0.3, color = col_draw, linewidth = 0.3) +
  geom_text(data = events,
            aes(x = (draw_start + draw_end) / 2, y = 1.2, label = shape),
            size = sz_7pt, color = "gray20") +
  geom_point(data = events,
             aes(x = (draw_start + draw_end) / 2, y = -1.2, color = outcome),
             size = 2.5, shape = 15) +
  scale_color_manual(values = c("CORRECT" = "#2e7d32", "WRONG_SHAPE" = "#c62828",
                                "UNRECOGNIZED" = "#616161"), guide = "none") +
  annotate("segment", x = events$rt_start[3], xend = events$rt_end[3],
           y = -2.0, yend = -2.0, color = col_rt, linewidth = 0.4,
           arrow = arrow(ends = "both", length = unit(0.04, "inches"))) +
  annotate("text", x = (events$rt_start[3] + events$rt_end[3]) / 2, y = -2.9,
           label = "RT", color = col_rt, size = sz_8pt) +
  annotate("segment", x = events$draw_start[3], xend = events$draw_end[3],
           y = -2.0, yend = -2.0, color = col_draw, linewidth = 0.4,
           arrow = arrow(ends = "both", length = unit(0.04, "inches"))) +
  annotate("text", x = (events$draw_start[3] + events$draw_end[3]) / 2, y = -2.9,
           label = "Draw", color = col_draw, size = sz_8pt) +
  annotate("rect", xmin = events$draw_start[1] - 20, xmax = events$draw_end[3] + 20,
           ymin = 2.2, ymax = 3.6, fill = col_seq, color = NA) +
  annotate("text", x = (events$draw_start[1] + events$draw_end[3]) / 2, y = 2.9,
           label = "Complete Sequence", size = sz_7pt, fontface = "italic", color = "gray30") +
  coord_cartesian(xlim = c(-100, total_time + 100), ylim = c(-3.8, 4.0)) +
  labs(title = "Single trial timeline: timing decomposition") +
  theme_void() +
  theme(plot.title = element_text(size = 8, hjust = 0,
                                  margin = margin(b = 2)),
        plot.margin = margin(0, 5, -25, 5))

# =============================================================================
# BIOMARKER PANELS (7 + 1 domain summary)
# =============================================================================

# Panel theme — titles 8pt, subtitles 7pt, axis labels 6pt
# plot.margin creates the visible white gap between panels
panel_theme <- theme_void() +
  theme(
    plot.title = element_text(size = 8, hjust = 0.5,
                              margin = margin(t = 2, b = 1)),
    plot.subtitle = element_text(size = 7, hjust = 0.5, color = "gray40",
                                 margin = margin(b = 2)),
    plot.background = element_rect(fill = "white", color = "gray75", linewidth = 0.3),
    plot.margin = margin(5, 5, 5, 5)
  )

# 1. MSD — bars in right 2/3, labels on left (higher = more impaired)
msd_data <- tibble(
  x = c(5, 6.2, 7.4, 8.6),
  group = c("HD", "RR-MS", "SP-MS", "PP-MS"),
  val = c(7, 12, 22, 29)
)

p1 <- ggplot(msd_data, aes(x = x, y = val, fill = group)) +
  geom_col(width = 0.8, show.legend = FALSE) +
  scale_fill_manual(values = c("HD" = "#2ca02c", "RR-MS" = "#e67e22",
                               "SP-MS" = "#1f77b4", "PP-MS" = "#9467bd")) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "gray40") +
  annotate("text", x = 2, y = 26, label = "↑ impaired", size = sz_7pt,
           color = "gray50", hjust = 0.5) +
  annotate("text", x = 2, y = 3, label = "↓ healthy", size = sz_7pt,
           color = "gray50", hjust = 0.5) +
  scale_x_continuous(limits = c(0, 9.5)) +
  scale_y_continuous(limits = c(-1, 35)) +
  labs(title = "Motor Sequencing\nDeficit (MSD)",
       subtitle = "(Max − # norm. sequences)") +
  panel_theme +
  theme(axis.text = element_blank())

# 2. Median RT
rts <- c(620, 580, 710, 540, 490, 650, 820, 560)
med_rt <- median(rts)

p2 <- ggplot(tibble(x = seq_along(rts), rt = rts), aes(x = x, y = rt)) +
  geom_col(fill = col_rt, alpha = 0.3, width = 0.7) +
  geom_hline(yintercept = med_rt, color = col_rt, linewidth = 0.4, linetype = "dashed") +
  annotate("text", x = 4.5, y = med_rt + 50, label = paste0("Mdn = ", med_rt, " ms"),
           size = sz_7pt, color = col_rt, hjust = 0.5) +
  scale_y_continuous(limits = c(0, 900)) +
  labs(title = "Median Reaction\nTime (Median RT)",
       subtitle = "Median inter-shape interval (ms)") +
  panel_theme +
  theme(axis.text = element_blank())

# 3. iSMPT
min_rt <- min(rts)
min_idx <- which.min(rts)

p3 <- ggplot(tibble(x = seq_along(rts), rt = rts), aes(x = x, y = rt)) +
  geom_col(fill = "gray88", width = 0.7) +
  geom_col(data = tibble(x = min_idx, rt = min_rt), fill = col_accent, alpha = 0.4, width = 0.7) +
  geom_hline(yintercept = min_rt, color = col_accent, linewidth = 0.4, linetype = "dashed") +
  annotate("text", x = 4.5, y = min_rt + 50, label = paste0("Min = ", min_rt, " ms"),
           size = sz_7pt, color = col_accent, hjust = 0.5) +
  scale_y_continuous(limits = c(0, 900)) +
  labs(title = "Sensory-Motor Processing\nThreshold (iSMPT)",
       subtitle = "Fastest single reaction (ms)") +
  panel_theme +
  theme(axis.text = element_blank())

# 4. RTLa
rtla <- med_rt - min_rt

p4 <- ggplot() +
  annotate("rect", xmin = 0.3, xmax = 0.7, ymin = 0, ymax = med_rt,
           fill = col_rt, alpha = 0.3, color = col_rt, linewidth = 0.3) +
  annotate("rect", xmin = 1.3, xmax = 1.7, ymin = 0, ymax = min_rt,
           fill = col_accent, alpha = 0.3, color = col_accent, linewidth = 0.3) +
  annotate("segment", x = 0.7, xend = 2.2, y = med_rt, yend = med_rt,
           color = col_rt, linewidth = 0.4, linetype = "dashed") +
  annotate("segment", x = 1.7, xend = 2.2, y = min_rt, yend = min_rt,
           color = col_accent, linewidth = 0.4, linetype = "dashed") +
  annotate("segment", x = 2.2, xend = 2.2, y = min_rt, yend = med_rt,
           color = "gray30", linewidth = 0.4,
           arrow = arrow(ends = "both", length = unit(0.04, "inches"))) +
  annotate("text", x = 2.4, y = (med_rt + min_rt) / 2,
           label = paste0("RTLa\n= ", rtla), size = sz_7pt,
           color = "gray30", hjust = 0) +
  annotate("text", x = 0.5, y = -40, label = "Mdn", size = sz_7pt, color = col_rt) +
  annotate("text", x = 1.5, y = -40, label = "Min", size = sz_7pt, color = col_accent) +
  coord_cartesian(xlim = c(0, 3.5), ylim = c(-80, 700)) +
  labs(title = "RT Latency\nAdjusted (RTLa)",
       subtitle = "Median RT − Min RT (ms)") +
  panel_theme +
  theme(axis.text = element_blank())

# 5. MET
cx <- c(0, 0.38, 1)
xbar <- mean(cx)
raw_vals <- c(320, 396, 520)
slope <- (520 - 320) / (1 - 0)
adj_vals <- raw_vals - slope * (cx - xbar)

p5 <- ggplot(tibble(
  shape = factor(c("Dot", "Line", "Circle"), levels = c("Dot", "Line", "Circle")),
  x = cx, raw = raw_vals, adj = adj_vals
)) +
  geom_line(aes(x = x, y = raw), color = "gray60", linewidth = 0.35) +
  geom_point(aes(x = x, y = raw), color = "gray50", size = 1.8) +
  geom_segment(aes(x = x, xend = x, y = raw, yend = adj),
               color = "gray50", linewidth = 0.4, linetype = "dotted",
               arrow = arrow(length = unit(0.03, "inches"), type = "closed")) +
  geom_point(aes(x = x, y = adj), color = col_draw, size = 2, shape = 17) +
  geom_hline(yintercept = adj_vals[1], color = col_draw, linewidth = 0.4, linetype = "dashed") +
  annotate("text", x = 1.05, y = adj_vals[1] + 15, label = "adjusted", size = sz_7pt,
           color = col_draw, fontface = "italic", hjust = 0) +
  annotate("text", x = 0, y = 275, label = "Dot", size = sz_7pt, color = "gray40") +
  annotate("text", x = 0.38, y = 275, label = "Line", size = sz_7pt, color = "gray40") +
  annotate("text", x = 1, y = 275, label = "Circle", size = sz_7pt, color = "gray40") +
  coord_cartesian(xlim = c(-0.15, 1.4), ylim = c(260, 560)) +
  labs(title = "Motor Execution\nTime (MET)",
       subtitle = "Complexity slope-adjusted (ms)") +
  panel_theme +
  theme(axis.text = element_blank())

# 6. MSI
p6 <- ggplot(tibble(
  event = 1:9,
  outcome = c("C", "C", "U", "C", "W", "C", "C", "W", "C")
), aes(x = event, y = 1)) +
  geom_tile(aes(fill = outcome), width = 0.85, height = 0.5, color = "white") +
  scale_fill_manual(values = c("C" = col_correct, "W" = col_wrong, "U" = col_unrec),
                    guide = "none") +
  geom_text(aes(label = c("✓","✓","?","✓","✗","✓","✓","✗","✓")),
            size = sz_9pt,
            color = c("#2e7d32","#2e7d32","#616161","#2e7d32",col_accent,
                      "#2e7d32","#2e7d32",col_accent,"#2e7d32")) +
  annotate("segment", x = 2.6, xend = 3.4, y = 1.45, yend = 1.45,
           color = "#616161", linewidth = 0.4) +
  annotate("text", x = 3, y = 1.7, label = "excluded", size = sz_7pt, color = "#616161") +
  annotate("text", x = 5, y = 0.15, label = "MSI = log10(2/8) = −0.60",
           size = sz_7pt, color = col_accent) +
  coord_cartesian(xlim = c(0.2, 9.8), ylim = c(-0.3, 2.0)) +
  labs(title = "Motor Sequencing\nIndex (MSI)",
       subtitle = "log10(# wrong / # recognized)") +
  panel_theme +
  theme(axis.text = element_blank())

# 7. SDI
p7 <- ggplot(tibble(
  event = 1:9,
  outcome = c("C", "C", "U", "C", "W", "C", "U", "C", "C")
), aes(x = event, y = 1)) +
  geom_tile(aes(fill = outcome), width = 0.85, height = 0.5, color = "white") +
  scale_fill_manual(values = c("C" = col_correct, "W" = col_wrong, "U" = col_unrec),
                    guide = "none") +
  geom_text(aes(label = c("✓","✓","?","✓","✗","✓","?","✓","✓")),
            size = sz_9pt,
            color = c("#2e7d32","#2e7d32","#616161","#2e7d32",col_accent,
                      "#2e7d32","#616161","#2e7d32","#2e7d32")) +
  annotate("segment", x = 4.6, xend = 5.4, y = 1.45, yend = 1.45,
           color = col_accent, linewidth = 0.4) +
  annotate("text", x = 5, y = 1.7, label = "counted", size = sz_7pt, color = col_accent) +
  annotate("text", x = 5, y = 0.15, label = "SDI = log10(2/9) = −0.65",
           size = sz_7pt, color = "#616161") +
  coord_cartesian(xlim = c(0.2, 9.8), ylim = c(-0.3, 2.0)) +
  labs(title = "Shape Drawing\nIndex (SDI)",
       subtitle = "log10(# unrecognized / # total)") +
  panel_theme +
  theme(axis.text = element_blank())

# 8. Domain Summary — single combined label per row, colored domain names
dom_data <- tibble(
  domain = c("Sequencing", "Timing", "Execution", "Accuracy"),
  biomarkers = c("MSD", "Mdn RT, iSMPT, RTLa", "MET", "MSI, SDI"),
  col = c(col_dom_seq, col_dom_tim, col_dom_exec, col_dom_acc),
  y = c(6.3, 4.2, 2.1, 0.0)
)

p8 <- ggplot(dom_data) +
  geom_tile(aes(x = 0.5, y = y), width = 0.85, height = 1.8,
            fill = dom_data$col, alpha = 0.12, color = dom_data$col, linewidth = 0.3) +
  geom_text(aes(x = 0.5, y = y + 0.45, label = domain), size = sz_7pt,
            color = dom_data$col, lineheight = 0.9) +
  geom_text(aes(x = 0.5, y = y - 0.45, label = biomarkers), size = sz_7pt * 0.85,
            color = "gray30", lineheight = 0.9) +
  coord_cartesian(xlim = c(-0.05, 1.05), ylim = c(-1.2, 7.6)) +
  labs(title = "Subprocess Domains") +
  panel_theme +
  theme(axis.text = element_blank(), aspect.ratio = NULL,
        plot.title = element_text(size = 8, hjust = 0.5, margin = margin(t = 2, b = 0)))

# =============================================================================
# ASSEMBLE: Timeline on top, 4x2 grid below
# =============================================================================

sp <- function() plot_spacer() + theme(plot.background = element_blank())

grid_8 <- (p1 + p2 + p3 + p4 +
            p5 + p6 + p7 + p8) +
  plot_layout(ncol = 4, nrow = 2)

fig <- (p_timeline + theme(plot.margin = margin(0, 5, -25, 5))) / grid_8 +
  plot_layout(heights = c(0.3, 1)) +
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", color = NA)))

# Save at Frontiers dimensions
ggsave(file.path(msfigdir, "fig1_biomarker_definitions.png"),
       fig, width = fig_w_in, height = fig_h_in, dpi = 300, bg = "white")

cat("Saved fig1_biomarker_definitions (Frontiers: 180x120mm, 300 DPI)\n")
