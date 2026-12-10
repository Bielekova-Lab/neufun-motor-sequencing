# =============================================================================
# Geometry-based shape classifier: what does a drawn trajectory itself describe?
# Independent of the app's own recognizer, so the two can be cross-checked.
# Sourced by inspect_patient_shapes.R and classify_all_shapes.R.
# =============================================================================
library(tibble)

# Thresholds calibrated on the August 2026 strokes (medians by app label):
#   dots span ~15 px; lines plen/span ~1.0, min/max side ~0.08, dSE/span ~1.0;
#   circles plen/span ~3.2, dSE/span ~0.3, min/max side ~0.87.
# Circle rotation: shoelace signed area > 0 is clockwise on a y-down screen
# (329/330 CIRCLE strokes positive, 282/282 CIRCLE_ANTI_CLOCKWISE negative).
#
# Two envelope constants, both read off the strokes the app DID recognize:
#   - it never recognized a line or circle spanning under 177 px, so a clean
#     but smaller stroke was plausibly rejected for size, not for shape;
#   - recognized circles never exceed plen/span 4.0, so a closed path above
#     that is a retraced / multi-loop scribble rather than a circle.
MIN_RECOGNIZED_SPAN  <- 170
MAX_CIRCLE_PLEN_SPAN <- 4.2
DOT_MAX_SPAN         <- 60

# --- Metrics + label for one stroke ----------------------------------------
stroke_geometry <- function(x, y) {
  n <- length(x)
  W <- diff(range(x)); H <- diff(range(y))
  span <- max(W, H)
  plen <- if (n > 1) sum(sqrt(diff(x)^2 + diff(y)^2)) else 0
  d_se <- sqrt((x[n] - x[1])^2 + (y[n] - y[1])^2)
  ratio <- if (span > 0) min(W, H) / span else 1
  area <- if (n > 2) {
    j <- c(seq_len(n)[-1], 1)
    0.5 * sum(x * y[j] - x[j] * y)
  } else 0

  label <- if (span < DOT_MAX_SPAN) {
    "DOT"
  } else if (ratio < 0.30 && plen < 1.5 * span && d_se > 0.7 * span) {
    if (W >= H) {
      if (x[n] > x[1]) "HORIZONTAL_LINE_LEFT_RIGHT" else "HORIZONTAL_LINE_RIGHT_LEFT"
    } else {
      # screen y grows downward: end below start means up-to-down
      if (y[n] > y[1]) "VERTICAL_LINE_UP_DOWN" else "VERTICAL_LINE_DOWN_UP"
    }
  } else if (d_se < 0.6 * span && plen > MAX_CIRCLE_PLEN_SPAN * span) {
    "MULTILOOP"
  } else if (plen > 2.0 * span && d_se < 0.6 * span) {
    if (area > 0) "CIRCLE" else "CIRCLE_ANTI_CLOCKWISE"
  } else {
    "OTHER"
  }

  tibble(span = span, plen_span = plen / max(span, 1), dse_span = d_se / max(span, 1),
         side_ratio = ratio, geom_label = label)
}

# --- Same metrics for many strokes at once (fast path, matrix out) ---------
# pts_list: list of data frames with x, y columns. Returns a data frame.
stroke_geometry_many <- function(pts_list) {
  out <- vapply(pts_list, function(p) {
    if (is.null(p) || !is.data.frame(p) || nrow(p) == 0)
      return(c(NA_real_, NA_real_, NA_real_, NA_real_, NA_real_, NA_real_))
    x <- p$x; y <- p$y; n <- length(x)
    W <- diff(range(x)); H <- diff(range(y))
    span <- max(W, H)
    plen <- if (n > 1) sum(sqrt(diff(x)^2 + diff(y)^2)) else 0
    d_se <- sqrt((x[n] - x[1])^2 + (y[n] - y[1])^2)
    ratio <- if (span > 0) min(W, H) / span else 1
    area <- if (n > 2) {
      j <- c(seq_len(n)[-1], 1); 0.5 * sum(x * y[j] - x[j] * y)
    } else 0
    # direction flags: 1 = x increases / y increases, W>=H as vertical test
    c(span, plen, d_se, ratio, area, as.numeric(W >= H) * 10 +
        as.numeric(if (W >= H) x[n] > x[1] else y[n] > y[1]))
  }, numeric(6))
  out <- t(out)
  span <- out[, 1]; plen <- out[, 2]; d_se <- out[, 3]
  ratio <- out[, 4]; area <- out[, 5]; dir <- out[, 6]

  horiz <- dir >= 10
  fwd   <- (dir %% 10) == 1
  line_label <- ifelse(horiz,
                       ifelse(fwd, "HORIZONTAL_LINE_LEFT_RIGHT", "HORIZONTAL_LINE_RIGHT_LEFT"),
                       ifelse(fwd, "VERTICAL_LINE_UP_DOWN", "VERTICAL_LINE_DOWN_UP"))

  label <- ifelse(is.na(span), NA_character_,
           ifelse(span < DOT_MAX_SPAN, "DOT",
           ifelse(ratio < 0.30 & plen < 1.5 * span & d_se > 0.7 * span, line_label,
           ifelse(d_se < 0.6 * span & plen > MAX_CIRCLE_PLEN_SPAN * span, "MULTILOOP",
           ifelse(plen > 2.0 * span & d_se < 0.6 * span,
                  ifelse(area > 0, "CIRCLE", "CIRCLE_ANTI_CLOCKWISE"),
                  "OTHER")))))

  data.frame(span = span, plen_span = plen / pmax(span, 1), dse_span = d_se / pmax(span, 1),
             side_ratio = ratio, signed_area = area, geom_label = label,
             stringsAsFactors = FALSE)
}

# --- Flag taxonomy: where does the app's label diverge from the geometry? ---
geometry_flag <- function(app_label, geom_label, span) {
  ifelse(is.na(geom_label), "",
  ifelse(app_label == "NOT_RECOGNIZED" & geom_label == "MULTILOOP", "unrecognized_multiloop",
  ifelse(geom_label %in% c("OTHER", "MULTILOOP"), "",
  ifelse(app_label == "NOT_RECOGNIZED" & span < MIN_RECOGNIZED_SPAN, "unrecognized_undersized",
  ifelse(app_label == "NOT_RECOGNIZED", "unrecognized_but_clean",
  ifelse(app_label != geom_label, "label_geometry_mismatch", ""))))))
}
