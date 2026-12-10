# =============================================================================
# Supplementary Figure 2: Example Good vs Poor Performer
# Generates two separate figures:
#   Panel A: Timeline (tape diagram) showing expected vs drawn shapes
#   Panel B: Recreated finger trajectories from raw coordinate data
#
# Uses: data/example_trajectories.rds (minimal extract of 2 trials)
#       output/rds/corrected_events.rds
# =============================================================================

source("scripts/00_setup.R")

library(tidyverse)
select <- dplyr::select

set.seed(42)

# --- Load data ---
cat("Loading data...\n")
example_traj <- readRDS(file.path(datadir, "example_trajectories.rds"))
corrected_events <- readRDS(file.path(rdsdir, "corrected_events.rds"))

# --- Select trials ---
good_trial_id <- "r9xeyTQrvRid9bHP2oO2"
poor_trial_id <- "7r0yOY5SVyfAi477nvdi"

# --- Extract trajectory data aligned by timestamp ---
extract_aligned_trajectories <- function(rec, events_df) {
  if (is.null(rec)) stop("Trial record is NULL")

  pd <- rec$pointData
  raw_ts <- as.numeric(pd$shapeTimestamp)

  results <- list()
  for (i in seq_len(nrow(events_df))) {
    ev_ts <- events_df$shapeTimestamp[i]
    raw_idx <- which(raw_ts == ev_ts)
    if (length(raw_idx) != 1) next

    pts <- pd$pointsDrawn[[raw_idx]]
    if (is.null(pts) || !is.data.frame(pts) || nrow(pts) == 0) next
    results[[length(results) + 1]] <- tibble(
      event_idx = i, x = pts$x, y = pts$y, ts = pts$ts
    )
  }
  bind_rows(results)
}

# --- Get corrected events ---
good_events <- corrected_events %>%
  filter(trial_id == good_trial_id) %>%
  arrange(shapeTimestamp) %>%
  mutate(event_idx = row_number())

poor_events <- corrected_events %>%
  filter(trial_id == poor_trial_id) %>%
  arrange(shapeTimestamp) %>%
  mutate(event_idx = row_number())

cat("Extracting trajectories...\n")
good_traj <- extract_aligned_trajectories(example_traj$good, good_events)
poor_traj <- extract_aligned_trajectories(example_traj$poor, poor_events)

# Attach outcomes to trajectories
good_traj <- good_traj %>%
  left_join(good_events %>% select(event_idx, true_target, shapeTypeReceived, outcome),
            by = "event_idx")
poor_traj <- poor_traj %>%
  left_join(poor_events %>% select(event_idx, true_target, shapeTypeReceived, outcome),
            by = "event_idx")

# =============================================================================
# FIGURE A: Tape Diagrams
# =============================================================================
cat("Building tape diagrams...\n")

outcome_fills <- c("CORRECT" = "#c8e6c9", "WRONG_SHAPE" = "#ffcdd2", "UNRECOGNIZED" = "#e0e0e0")

make_tape_plot <- function(events_df, title_label, seq_label) {
  tape <- events_df %>%
    mutate(
      x = event_idx,
      target_abbrev = abbrev(true_target),
      received_abbrev = ifelse(outcome == "UNRECOGNIZED", "N/R", abbrev(shapeTypeReceived)),
      match_symbol = case_when(
        outcome == "CORRECT" ~ "✓",
        outcome == "WRONG_SHAPE" ~ "✗",
        TRUE ~ "?"
      )
    )

  ggplot(tape, aes(x = x)) +
    geom_tile(aes(y = 3), fill = "#fff9c4", color = "gray70", width = 0.88, height = 0.62) +
    geom_text(aes(y = 3, label = target_abbrev), size = 2.4, fontface = "bold", color = "gray20") +
    geom_tile(aes(y = 2, fill = outcome), color = "white", width = 0.88, height = 0.62) +
    geom_text(aes(y = 2, label = received_abbrev), size = 2.4, color = "gray10") +
    geom_text(aes(y = 1, label = match_symbol, color = outcome), size = 3.5, fontface = "bold") +
    scale_fill_manual(values = outcome_fills, guide = "none") +
    scale_color_manual(values = outcome_colors, guide = "none") +
    scale_x_continuous(breaks = seq(1, max(tape$x), by = 3)) +
    scale_y_continuous(breaks = c(1, 2, 3), labels = c("Match", "Drawn", "Expected"),
                       limits = c(0.4, 3.5)) +
    labs(title = title_label, subtitle = seq_label, x = "Drawing attempt") +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y = element_text(size = 8, face = "bold"),
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 8.5, color = "gray40"),
      plot.margin = margin(5, 10, 5, 10)
    )
}

p_tape_good <- make_tape_plot(
  good_events,
  sprintf("Patient A (good performer) -- %d/%d correct (100%%)", nrow(good_events), nrow(good_events)),
  "Expected sequence: DOT -> CIR -> H-RL"
)

n_poor_correct <- sum(poor_events$outcome == "CORRECT")
n_poor_wrong <- sum(poor_events$outcome == "WRONG_SHAPE")
n_poor_unrec <- sum(poor_events$outcome == "UNRECOGNIZED")
p_tape_poor <- make_tape_plot(
  poor_events,
  sprintf("Patient B (poor performer) -- %d/%d correct, %d incorrect, %d unrecognized",
          n_poor_correct, nrow(poor_events), n_poor_wrong, n_poor_unrec),
  "Expected sequence: H-RL -> CIR-AC -> DOT"
)

fig_a <- (p_tape_good / p_tape_poor)

ggsave(file.path(msfigdir, "sfigS2_example_patients_panel_A.png"),
       fig_a, width = 11, height = 5.5, dpi = 300)
cat("Saved Panel A\n")

# =============================================================================
# FIGURE B: Finger Trajectories (6 examples in a row)
# =============================================================================
cat("Building trajectory panel...\n")

make_single_shape_plot <- function(traj_df, ev_idx) {
  ev_data <- traj_df %>% filter(event_idx == ev_idx)
  if (nrow(ev_data) == 0) return(ggplot() + theme_void())

  ev_outcome <- ev_data$outcome[1]
  ev_target <- abbrev(ev_data$true_target[1])
  ev_recv <- ifelse(ev_outcome == "UNRECOGNIZED", "N/R", abbrev(ev_data$shapeTypeReceived[1]))
  if (is.na(ev_outcome)) ev_outcome <- "CORRECT"

  path_color <- outcome_colors[ev_outcome]
  bg_fill <- outcome_fills[ev_outcome]

  ev_data <- ev_data %>%
    mutate(xc = x - mean(x), yc = -(y - mean(y)))

  rng <- max(c(diff(range(ev_data$xc)), diff(range(ev_data$yc)), 40)) / 2 * 1.4
  ev_data <- ev_data %>%
    mutate(xn = xc / rng, yn = yc / rng)

  title_line <- sprintf("Target: %s | Drawn: %s", ev_target, ev_recv)

  ggplot(ev_data, aes(x = xn, y = yn)) +
    geom_path(color = path_color, linewidth = 1.2, lineend = "round", linejoin = "round") +
    geom_point(data = ev_data %>% slice(1),
               color = "#1565c0", size = 2.5, shape = 16) +
    geom_point(data = ev_data %>% slice(n()),
               color = "#c62828", size = 2.5, shape = 15) +
    coord_cartesian(xlim = c(-1.1, 1.1), ylim = c(-0.8, 0.8)) +
    labs(title = title_line) +
    theme_void() +
    theme(
      plot.title = element_text(size = 8, face = "bold", color = path_color,
                                hjust = 0.5, margin = margin(b = 3, t = 3)),
      plot.background = element_rect(fill = bg_fill, color = "gray60", linewidth = 0.4),
      plot.margin = margin(10, 10, 10, 10)
    )
}

examples <- list(
  list(traj = "good", ev = 1),   # correct DOT
  list(traj = "good", ev = 2),   # correct CIR
  list(traj = "good", ev = 3),   # correct H-RL
  list(traj = "poor", ev = 13),  # wrong: drew H-LR when CIR-AC expected
  list(traj = "poor", ev = 6),   # unrecognized: target CIR-AC
  list(traj = "poor", ev = 20)   # unrecognized: target CIR-AC
)

shape_plots <- map(examples, function(ex) {
  if (ex$traj == "good") {
    make_single_shape_plot(good_traj, ex$ev)
  } else {
    make_single_shape_plot(poor_traj, ex$ev)
  }
})

spacer_fn <- function() plot_spacer() + theme(plot.background = element_blank())
interleaved <- list()
for (i in seq_along(shape_plots)) {
  interleaved[[length(interleaved) + 1]] <- shape_plots[[i]]
  if (i < length(shape_plots)) {
    interleaved[[length(interleaved) + 1]] <- spacer_fn()
  }
}
widths <- rep(c(1, 0.08), length(shape_plots))
widths <- widths[1:(2 * length(shape_plots) - 1)]

p_legend <- ggplot() +
  annotate("rect", xmin = 0, xmax = 0.3, ymin = 0.55, ymax = 0.85,
           fill = "#c8e6c9", color = "gray60", linewidth = 0.3) +
  annotate("text", x = 0.4, y = 0.7, label = "Correct", hjust = 0, size = 3.2) +
  annotate("rect", xmin = 1.3, xmax = 1.6, ymin = 0.55, ymax = 0.85,
           fill = "#ffcdd2", color = "gray60", linewidth = 0.3) +
  annotate("text", x = 1.7, y = 0.7, label = "Incorrect", hjust = 0, size = 3.2) +
  annotate("rect", xmin = 2.8, xmax = 3.1, ymin = 0.55, ymax = 0.85,
           fill = "#e0e0e0", color = "gray60", linewidth = 0.3) +
  annotate("text", x = 3.2, y = 0.7, label = "Unrecognized", hjust = 0, size = 3.2) +
  annotate("point", x = 4.7, y = 0.7, color = "#1565c0", size = 3, shape = 16) +
  annotate("text", x = 4.9, y = 0.7, label = "Stroke start", hjust = 0, size = 3.2) +
  annotate("point", x = 6.2, y = 0.7, color = "#c62828", size = 3, shape = 15) +
  annotate("text", x = 6.4, y = 0.7, label = "Stroke end", hjust = 0, size = 3.2) +
  coord_cartesian(xlim = c(-0.2, 7.5), ylim = c(0.3, 1.1)) +
  theme_void()

fig_b_shapes <- wrap_plots(interleaved, nrow = 1, widths = widths)

fig_b <- (fig_b_shapes / plot_spacer() / p_legend) +
  plot_layout(heights = c(1, 0.1, 0.12))

ggsave(file.path(msfigdir, "sfigS2_example_patients_panel_B.png"),
       fig_b, width = 11, height = 2.2, dpi = 300)
cat("Saved Panel B\n")

cat("Done!\n")
