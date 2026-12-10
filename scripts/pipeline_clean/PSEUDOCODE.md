# NeuFun-TS motor sequencing test: processing pseudocode and parameters

This document describes every processing step from the raw touch samples to the
seven digital biomarkers, with all parameters. Step 1 runs on the phone, in the
NeuFun-TS app. Steps 2 to 8 are the analysis pipeline in this repository; each
step names the script that implements it.

**Terms.**
- *Run*: one 30-second administration with one hand.
- *Stroke*: one finger-down to finger-up movement; each stroke is one attempted shape.
- *Sample*: one recorded touch point (x and y in screen pixels, a timestamp in
  ms, and pressure; pressure is not used).
- *Target sequence*: the three-shape sequence the participant repeats in a run,
  for example DOT > CIRCLE > LINE.

## Constants

| Parameter | Value | Used in |
|---|---|---|
| Dot: start-to-end distance per axis | ≤ 70 px | 1 |
| Dot: total path length | ≤ 100 px | 1 |
| Line: start-to-end distance along the line's axis | ≥ 170 px | 1 |
| Line: deviation from the starting row or column | ≤ ±150 px | 1 |
| Circle: resampled points per stroke | 16 | 1 |
| Circle: templates | 42 (20 clockwise, 22 counter-clockwise) | 1 |
| Circle: minimum score | 2.0 (angular distance ≤ 0.5 rad) | 1 |
| Gap separating concatenated administrations | > 10 s | 2 |
| Maximum run length | 50 s | 2 |
| App versions that log the target correctly | 2.1.1, 2.1.2, 2.1.3 | 3 |
| Valid reaction time | 50–5,000 ms | 4, 8 |
| Valid drawing duration | 0–3,000 ms | 5 |
| Shape complexity weights (Dot, Line, Circle) | 0, 0.38, 1 (mean 0.46) | 5, 7 |
| Zero-rate floor for MSI and SDI | 0.001 | 3 |
| Theoretical maximum throughput | 35 sequences per run | 7 |
| Clinic (supervised) window around an NIH neurological examination | ± 1 day | 8 |
| Minimum valid reaction times per run | 5 | 8 |
| Robust outlier threshold | 3 × MAD (scaled, 1.4826) | 8 |
| Within-participant outlier threshold | 2 SD (≥ 3 runs) | 8 |
| Reliability and practice windows | first 3 / first 10 runs within 90 days | 9 |

All pixel thresholds are in raw screen pixels. They were set by the app
developer during development, before any study data were collected, and were
not tuned on study data. Every study run was recorded on a study-owned Google
Pixel phone.

---

## 1. Stroke classification (on the phone, NeuFun-TS app)

The drawing area is an Android `GestureOverlayView`. Only the primary pointer
(the first finger down) is recorded. Stored coordinates are not smoothed,
resampled or interpolated; when Android delivers several touch samples in one
display update, the app keeps the most recent one, so one sample is stored per
display frame (about 17 ms at 60 Hz).

```
on finger-up, for stroke P = (p_1 ... p_n), p_i = (x_i, y_i, t_i):

  # 1a. geometric rules for dots and lines, checked in this order
  if n == 1 or p_1 == p_n (a single tap):                     shape = DOT
  elif |x_n - x_1| <= 70 and |y_n - y_1| <= 70
       and pathlength(P) <= 100:                              shape = DOT
  elif |x_n - x_1| >= 170 and max_i |y_i - y_1| <= 150:
       shape = HORIZONTAL_LINE_LEFT_RIGHT if x_n > x_1 else HORIZONTAL_LINE_RIGHT_LEFT
  elif |y_n - y_1| >= 170 and max_i |x_i - x_1| <= 150:
       shape = VERTICAL_LINE_UP_DOWN if y_n > y_1 else VERTICAL_LINE_DOWN_UP
                                     # screen y increases downward
  else:                                                       shape = NOT_RECOGNIZED

  # 1b. circles: Android gesture library (android.gesture), default settings
  #     (sequence-sensitive, orientation-sensitive), 42 single-stroke templates
  if shape != DOT:
      v = resample P to 16 points equally spaced along its path length
      v = v - centroid(v)
      rotate v so that its first point lies at the nearest multiple of 45°
      v = v / ||v||                                 # unit length
      for each template class c in {Circle (clockwise), CircleACW}:
          d_c   = min over templates of class c of the angular distance between
                  v and the template, after the best rotation (radians)
          score_c = 1 / d_c
      if max_c score_c >= 2.0:                      # i.e. d_c <= 0.5 rad
          shape = CIRCLE or CIRCLE_ANTI_CLOCKWISE (the best class)
      # otherwise keep the result of 1a

  # 1c. the app compares the shape with the next expected shape of the target
  #     sequence; the sequence advances only when they match
```

Because the template vectors keep the order of the points, a clockwise and a
counter-clockwise circle give opposite vectors, which is how the two directions
are told apart. A circle match takes precedence over the line rules; a dot is
accepted immediately.

## 2. Run extraction (`motorseq_01_extract.R`)

```
keep runs from study participant codes (NIB*, NDS*, PATIENT*), excluding
  developer test accounts; keep runs recorded on study phones (model "Pixel*")
for each run:
  sort strokes by timestamp
  if any gap between consecutive strokes > 10 s:       # several administrations
      keep only the strokes after the last such gap    # stored in one record
  if right-hand run and no such gap:
      if the received shapes match the same day's left-hand target sequence
         better than the run's own target sequence: drop the run  # duplicate
drop runs whose strokes span more than 50 s
```

## 3. Stroke scoring (`motorseq_02_correction.R`)

App versions 2.1.1 to 2.1.3 log the expected shape of each stroke correctly.
Other versions log the expected shape *after* the attempt, so the target of
stroke *i* is the expectation logged at stroke *i* − 1, and a stroke was correct
exactly when the logged expectation advanced.

```
for each run, strokes ordered by time (i = 1 ... n):
  if app version in {2.1.1, 2.1.2, 2.1.3}:
      target_i = logged_expected_i
      outcome_i = CORRECT       if received_i == target_i
                  UNRECOGNIZED  if received_i == NOT_RECOGNIZED
                  WRONG_SHAPE   otherwise
  else:                                           # lagged logging
      if i == 1: target_1 = first shape of the run's target sequence
                 correct  = (logged_expected_1 != target_1)
      else:      target_i = logged_expected_(i-1)
                 correct  = (logged_expected_i != logged_expected_(i-1))
      outcome_i = CORRECT if correct
                  else UNRECOGNIZED if received_i == NOT_RECOGNIZED else WRONG_SHAPE

MSI = log10( n_WRONG_SHAPE / (n_CORRECT + n_WRONG_SHAPE) )   # rate 0 -> 0.001
SDI = log10( n_UNRECOGNIZED / n_strokes )                    # rate 0 -> 0.001
```

## 4. Timing decomposition (`motorseq_03_timing.R`)

```
for stroke k in a run:
  drawing_duration_k = t(last sample of k) - t(first sample of k)
  reaction_time_k    = t(first sample of k) - t(last sample of k-1)   # k >= 2
valid RTs = reaction times within 50-5,000 ms
Median RT = median(valid RTs)
iSMPT     = min(valid RTs)
RTLa      = Median RT - iSMPT
```

## 5. Complexity adjustment and motor execution time (`motorseq_03_timing.R`, `motorseq_04_sequences_throughput.R`)

Drawing a circle takes longer than drawing a line, and a line longer than a
dot. The adjustment removes this shape effect within each run while keeping the
run's own speed level.

```
complexity weight x: Dot = 0, Line = 0.38, Circle = 1;  x_bar = 0.46
  # Line weight = (median Line - median Dot) / (median Circle - median Dot)
  # drawing duration, healthy donors, strokes in complete sequences

for each run:
  eligible strokes: recognized, 0 <= drawing_duration <= 3,000 ms
  m_c = median drawing duration of eligible strokes in category c
  slope b = OLS slope of m_c on x_c        if all three categories present
          = difference quotient            if two categories present
          = median slope of all runs       otherwise
  adjusted_k = drawing_duration_k - b * (x_k - x_bar)    for eligible strokes
MET = median(adjusted_k > 0), for runs with >= 2 shape categories
```

## 6. Complete-sequence detection (`motorseq_04_sequences_throughput.R`)

```
c = indices of CORRECT strokes, in order;  i = 1;  n_complete = 0
while i <= length(c) - 2:
  if c[i+1] == c[i] + 1 and c[i+2] == c[i+1] + 1           # no stroke between
     and targets of c[i], c[i+1], c[i+2] are all different:
        n_complete += 1;  i += 3
  else: i += 1
```

## 7. Difficulty normalization and MSD (`motorseq_04_sequences_throughput.R`, `motorseq_05_biomarkers_qc.R`)

Target sequences differ in shape composition (for example, two circles take
longer than two dots), so raw sequence counts are not comparable across runs.

```
S = sum over the 3 shapes of the target sequence of (x_shape - x_bar)
a = median adjusted drawing duration of the run   (median of all runs if missing)
b = the run's slope from step 5                   (median of all runs if missing)
difficulty factor F = 1 + b * S / (3 * a)
throughput T = n_complete * F         (T = 0 when n_complete = 0)
MSD = 35 - T
  # 35 = floor(30,000 ms / 837 ms): one sequence at 1st-percentile speeds
  #      (RT 122 ms x 3 + dot 37 + line 116 + circle 318 ms)
```

The same rule applies to every run in every diagnostic group.

## 8. Quality control (`motorseq_05_biomarkers_qc.R`)

The rules are identical for every diagnostic group.

```
unscorable = (T == 0 or n_CORRECT == 0) or (number of valid RTs < 5)
setting    = clinic if an NIH neurological examination lies within ±1 day of the
             run, otherwise remote (unsupervised, at home)

fail    = unscorable and setting == remote and the same participant has at
          least one scorable run with the same hand
suspect = (unscorable and not fail)
          or Median RT > group median + 3 MAD
          or CV of valid RTs > 1.5
          or >= 2 of the 7 biomarkers lie beyond 3 MAD of the group median
          or |MSD - own mean| > 2 SD of the participant-hand's runs (>= 3 runs)
          or first run's T < 0.5 x median T of runs 3 onward (>= 3 runs)
pass    = otherwise

failed runs are excluded; suspect runs are kept
```

## 9. Analysis datasets (`motorseq_05_biomarkers_qc.R`)

```
first run:    earliest non-failed run per participant and hand   (primary)
reliability:  first 3 non-failed runs per participant and hand, if within 90 days
practice:     first 10 non-failed runs per participant and hand, if within 90 days
```

Manual review is not part of processing; scoring is fully automated. The manual
audit of strokes and the automated geometric audit of every stroke were used only
to validate the recognizer.
