# =============================================================================
# Revision 1 — Supplementary Figure S7: the 42 circle templates of the app's
# gesture recognizer (Reviewer 2, point 1).
#
# Input: manuscript_clean/Plos Digital Health revision 1/gestures_templates_readable.csv
#        (decoded by the app developer from res/raw/gestures.txt, Android
#         GestureStore v1; one row per point, 2,120 points, 42 templates)
# Output: manuscript_clean/Plos Digital Health revision 1/figures/supplementary/
#         S7_Fig.tif (300 dpi, LZW) and S7_Fig.png
#
#   a  clockwise templates ("Circle", n = 20) and their overlay
#   b  counter-clockwise templates ("CircleACW", n = 22) and their overlay
# Each template is centered and scaled to unit size for display; screen y points
# down, so the y axis is reversed to show the strokes as drawn. Start = filled
# circle, end = square, arrow = drawing direction (at 60% of the path).
# House style: lowercase panel tags, no bold, 180 mm wide, 7-8 pt text.
# =============================================================================
suppressMessages({library(dplyr); library(ggplot2); library(patchwork); library(readr)})
rev_dir <- "manuscript_clean/Plos Digital Health revision 1"
out_dir <- file.path(rev_dir, "figures", "supplementary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

g <- read_csv(file.path(rev_dir, "gestures_templates_readable.csv"), show_col_types = FALSE) %>%
  arrange(template_name, template_no, stroke_no, point_no) %>%
  group_by(template_name, template_no) %>%
  mutate(cx = (x_px - (max(x_px) + min(x_px)) / 2) / (max(diff(range(x_px)), diff(range(y_px))) / 2),
         cy = (y_px - (max(y_px) + min(y_px)) / 2) / (max(diff(range(x_px)), diff(range(y_px))) / 2),
         n_pts = n(), k = row_number()) %>% ungroup()
stopifnot(n_distinct(paste(g$template_name, g$template_no)) == 42)

sz7 <- 7 / .pt
theme_t <- theme_void(base_size = 7) +
  theme(strip.text = element_text(size = 7, face = "plain", margin = margin(b = 1)),
        panel.border = element_rect(fill = NA, color = "gray75", linewidth = 0.3),
        plot.title = element_text(size = 8, face = "plain", margin = margin(b = 3)),
        plot.tag = element_text(size = 10, face = "plain"), panel.spacing = unit(1.2, "mm"))

panel_set <- function(name, col, title) {
  d <- g %>% filter(template_name == name) %>%
    mutate(lab = factor(sprintf("%d (%d pts)", template_no, n_pts),
                        levels = unique(sprintf("%d (%d pts)", template_no, n_pts)[order(template_no)])))
  ends <- d %>% group_by(lab) %>% summarise(sx = first(cx), sy = first(cy), ex = last(cx), ey = last(cy), .groups = "drop")
  arr <- d %>% group_by(lab) %>% filter(k %in% c(floor(0.60 * max(k)), floor(0.60 * max(k)) + 1)) %>%
    summarise(x = first(cx), y = first(cy), xend = last(cx), yend = last(cy), .groups = "drop")
  grid <- ggplot(d, aes(cx, cy)) +
    geom_path(color = col, linewidth = 0.45) +
    geom_segment(data = arr, aes(x = x, y = y, xend = xend, yend = yend), color = col, linewidth = 0.45,
                 arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
    geom_point(data = ends, aes(sx, sy), color = "#2e7d32", size = 1.0) +
    geom_point(data = ends, aes(ex, ey), shape = 15, color = "black", size = 0.9) +
    facet_wrap(~ lab, ncol = 6) + scale_y_reverse() + coord_equal(xlim = c(-1.15, 1.15), ylim = c(1.15, -1.15)) +
    labs(title = title) + theme_t
  over <- ggplot(d, aes(cx, cy, group = lab)) +
    geom_path(color = col, linewidth = 0.3, alpha = 0.55) +
    geom_point(data = ends, aes(sx, sy, group = NULL), color = "#2e7d32", size = 0.8) +
    scale_y_reverse() + coord_equal(xlim = c(-1.1, 1.1), ylim = c(1.1, -1.1)) +
    labs(title = "All templates overlaid") + theme_t +
    theme(panel.border = element_rect(fill = NA, color = "gray75", linewidth = 0.3))
  (grid | over) + plot_layout(widths = c(3.2, 1))
}
pa <- panel_set("Circle", "#1f77b4", "Clockwise templates (\"Circle\"), n = 20")
pb <- panel_set("CircleACW", "#d35400", "Counter-clockwise templates (\"CircleACW\"), n = 22")
fig <- wrap_elements(pa) / wrap_elements(pb) +
  plot_annotation(tag_levels = "a", theme = theme(plot.tag = element_text(size = 10, face = "plain")))

ggsave(file.path(out_dir, "S7_Fig.png"), fig, width = 180, height = 205, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(out_dir, "S7_Fig.tif"), fig, width = 180, height = 205, units = "mm", dpi = 300, bg = "white",
       device = ragg::agg_tiff, compression = "lzw")
cat("Saved S7_Fig.png / S7_Fig.tif to", out_dir, "\n")
