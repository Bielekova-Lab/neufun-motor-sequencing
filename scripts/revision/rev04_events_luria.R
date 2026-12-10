# =============================================================================
# Revision 1 — rev04: stroke-level timing dissociation and Luria analyses with
# the hierarchy respected (Reviewer 3 points 1 and 4, "additional": SP vs PP,
# zero-error exclusion; Reviewer 1: RT vs MET interaction)
#
#  A. Timing dissociation, stroke level (the Figure 2 event set: valid runs,
#     strokes inside complete sequences, RT 50-2000 ms). Published epsilon^2
#     (Kruskal-Wallis on pooled strokes) is reproduced, then replaced by mixed
#     models with strokes nested in runs, hands and participants:
#        log RT       ~ upcoming shape + previous shape + (1|participant/hand/run)
#        log duration ~ shape                           + (1|participant/hand/run)
#     reporting the share of variance explained by shape (marginal R^2) and
#     the shape x group interaction (likelihood-ratio test).
#  B. Complexity slope: participant level (hands averaged), first run.
#  C. Perseveration index: published (hands with >= 1 error) vs participant
#     level, with and without the zero-error hands.
#  D. Speed-accuracy: direct SP-MS vs PP-MS test; zero-error hands included
#     (MSI floor = perfect accuracy -> "accurate"); RT-MSI correlation with all.
#
# Run from motor_sequencing_v2/.  Output: output_clean/revision/rev04_*.csv
# =============================================================================
suppressMessages({library(dplyr); library(tidyr); library(readr); library(lme4); library(purrr)})
rdsdir <- "output_clean/rds"; revdir <- "output_clean/revision"
groups4 <- c("HD", "RR-MS", "SP-MS", "PP-MS")

trials <- readRDS(file.path(rdsdir, "ms_trials.rds"))
timing <- readRDS(file.path(rdsdir, "ms_timing.rds"))
ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))
luria <- readRDS(file.path(rdsdir, "luria_analyses.rds"))
out <- list()

# ------------------------------------------------------------- A ------------
valid <- trials %>% filter(qc_status != "fail") %>% dplyr::select(trial_id, patientcode, hand, analysis_group)
ev <- timing %>% dplyr::select(-any_of(c("patientcode", "hand"))) %>%
  filter(trial_id %in% valid$trial_id, shape_category != "Other", in_complete_seq %in% TRUE) %>%
  arrange(trial_id, event_idx) %>% group_by(trial_id) %>%
  mutate(prev_shape = lag(shape_category)) %>% ungroup() %>%
  inner_join(valid, by = "trial_id") %>%
  mutate(shape = factor(shape_category, levels = c("Dot", "Line", "Circle")),
         prev = factor(prev_shape, levels = c("Dot", "Line", "Circle")),
         group = factor(analysis_group, levels = groups4))
ev_rt <- ev %>% filter(!is.na(reaction_time_ms), reaction_time_ms >= 50, reaction_time_ms <= 2000, !is.na(prev))
ev_dr <- ev %>% filter(!is.na(drawing_duration_ms), drawing_duration_ms > 0, drawing_duration_ms <= 3000)

eps2 <- function(y, g) { k <- kruskal.test(y ~ g); unname((k$statistic - length(unique(g)) + 1) / (length(y) - length(unique(g)))) }
cat(sprintf("A. Stroke set: RT %d strokes, drawing %d strokes; %d runs, %d participants\n",
            nrow(ev_rt), nrow(ev_dr), n_distinct(ev_dr$trial_id), n_distinct(ev_dr$patientcode)))
pub <- tibble(measure = c("RT by previous shape", "RT by upcoming shape", "Drawing duration by shape"),
              epsilon2_pooled_strokes = c(eps2(ev_rt$reaction_time_ms, ev_rt$prev),
                                          eps2(ev_rt$reaction_time_ms, ev_rt$shape),
                                          eps2(ev_dr$drawing_duration_ms, ev_dr$shape)),
              n_strokes = c(nrow(ev_rt), nrow(ev_rt), nrow(ev_dr)))

marg_r2 <- function(m, terms) {          # Nakagawa marginal R^2 of the named fixed terms
  X <- getME(m, "X"); b <- fixef(m)
  cols <- unlist(lapply(terms, function(t) grep(paste0("^", t), colnames(X))))
  v_f <- var(as.numeric(X[, cols, drop = FALSE] %*% b[cols]))
  v_r <- sum(as.data.frame(VarCorr(m))$vcov)
  v_f / (v_f + v_r)
}
fit <- function(f, d) suppressMessages(suppressWarnings(lmer(f, data = d, REML = FALSE)))
re <- "(1 | patientcode) + (1 | patientcode:hand) + (1 | trial_id)"
m_rt   <- fit(as.formula(paste("log(reaction_time_ms) ~ shape + prev + group +", re)), ev_rt)
m_rt_i <- fit(as.formula(paste("log(reaction_time_ms) ~ shape * group + prev +", re)), ev_rt)
m_dr   <- fit(as.formula(paste("log(drawing_duration_ms) ~ shape + group +", re)), ev_dr)
m_dr_i <- fit(as.formula(paste("log(drawing_duration_ms) ~ shape * group +", re)), ev_dr)
ratio <- function(m, lev) exp(fixef(m)[[paste0("shape", lev)]])
lmm_tab <- tibble(
  measure = c("RT by previous shape", "RT by upcoming shape", "Drawing duration by shape"),
  marginal_R2_shape = c(marg_r2(m_rt, "prev"), marg_r2(m_rt, "shape"), marg_r2(m_dr, "shape")),
  ratio_Line_vs_Dot = c(exp(fixef(m_rt)[["prevLine"]]), ratio(m_rt, "Line"), ratio(m_dr, "Line")),
  ratio_Circle_vs_Dot = c(exp(fixef(m_rt)[["prevCircle"]]), ratio(m_rt, "Circle"), ratio(m_dr, "Circle")),
  shape_x_group_LRT_p = c(NA, anova(m_rt, m_rt_i)$`Pr(>Chisq)`[2], anova(m_dr, m_dr_i)$`Pr(>Chisq)`[2]))
# Variance decomposition of the random part (where the stroke-level variance lives)
vc <- function(m, lab) as.data.frame(VarCorr(m)) %>% transmute(model = lab, level = grp, variance = vcov) %>%
  mutate(share = variance / sum(variance))
vc_tab <- bind_rows(vc(m_rt, "log RT"), vc(m_dr, "log drawing duration"))
# Group-specific shape effect on drawing: Circle/Dot ratio by group (interaction model)
gr <- levels(ev_dr$group)
circle_by_group <- tibble(group = gr, circle_vs_dot = sapply(gr, function(g) {
  b <- fixef(m_dr_i); exp(b[["shapeCircle"]] + if (g == "HD") 0 else b[[paste0("shapeCircle:group", g)]]) }),
  line_vs_dot = sapply(gr, function(g) {
  b <- fixef(m_dr_i); exp(b[["shapeLine"]] + if (g == "HD") 0 else b[[paste0("shapeLine:group", g)]]) }))
rt_circle_by_group <- tibble(group = gr, rt_circle_vs_dot = sapply(gr, function(g) {
  b <- fixef(m_rt_i); exp(b[["shapeCircle"]] + if (g == "HD") 0 else b[[paste0("shapeCircle:group", g)]]) }))
out$A <- pub %>% left_join(lmm_tab, by = "measure")
cat("\nA. Published epsilon^2 (pooled strokes) vs mixed-model marginal R^2:\n"); print(as.data.frame(out$A %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
cat("\n   Variance components:\n"); print(as.data.frame(vc_tab %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
cat("\n   Shape effect on drawing duration by group (ratio vs Dot), and on RT:\n")
print(as.data.frame(circle_by_group %>% left_join(rt_circle_by_group, by = "group") %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))

# ------------------------------------------------------------- B ------------
slopes <- timing %>% filter(!is.na(trial_slope)) %>% distinct(trial_id, trial_slope)
sl <- ms_first %>% dplyr::select(trial_id, patientcode, analysis_group) %>%
  inner_join(slopes, by = "trial_id") %>% group_by(patientcode, analysis_group) %>%
  summarise(slope = mean(trial_slope), n_hands = n(), .groups = "drop") %>%
  mutate(analysis_group = factor(analysis_group, levels = groups4))
kw_b <- kruskal.test(slope ~ analysis_group, data = sl)
pw_b <- pairwise.wilcox.test(sl$slope, sl$analysis_group, p.adjust.method = "BH", exact = FALSE)$p.value
out$B <- sl %>% group_by(analysis_group) %>% summarise(n_participants = n(), median_slope = median(slope), .groups = "drop") %>%
  mutate(kw_p_participants = kw_b$p.value)
cat(sprintf("\nB. Complexity slope, participant level: KW p = %.2g\n", kw_b$p.value)); print(as.data.frame(out$B)); print(signif(pw_b, 2))

# ------------------------------------------------------------- C ------------
pi_hand <- luria$luria_biomarkers %>% dplyr::select(trial_id, patientcode, hand, analysis_group, perseveration_index) %>%
  left_join(ms_first %>% dplyr::select(trial_id, n_wrong_shape), by = "trial_id") %>%
  mutate(analysis_group = factor(analysis_group, levels = groups4))
pi_tests <- function(d, label) {
  p <- d %>% group_by(patientcode, analysis_group) %>% summarise(pi = mean(perseveration_index, na.rm = TRUE), .groups = "drop")
  tibble(analysis = label, n_participants = nrow(p),
         kw_p = kruskal.test(pi ~ analysis_group, data = p)$p.value,
         p_HD_vs_SPMS = wilcox.test(p$pi[p$analysis_group == "SP-MS"], p$pi[p$analysis_group == "HD"], exact = FALSE)$p.value,
         p_RRMS_vs_SPMS = wilcox.test(p$pi[p$analysis_group == "SP-MS"], p$pi[p$analysis_group == "RR-MS"], exact = FALSE)$p.value,
         mean_HD = mean(p$pi[p$analysis_group == "HD"]), mean_SPMS = mean(p$pi[p$analysis_group == "SP-MS"]))
}
out$C <- bind_rows(
  pi_tests(pi_hand %>% filter(n_wrong_shape > 0), "participants with >= 1 error (published restriction)"),
  pi_tests(pi_hand, "all participants (zero-error hands included, PI = 0)"))
cat("\nC. Perseveration index, participant level:\n"); print(as.data.frame(out$C %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))

# ------------------------------------------------------------- D ------------
sa <- ms_first %>% filter(!is.na(median_reaction_time_ms), !is.na(MSI)) %>%
  mutate(analysis_group = factor(analysis_group, levels = groups4))
hd_nf <- sa %>% filter(analysis_group == "HD", MSI > -3)
thr_rt <- median(hd_nf$median_reaction_time_ms); thr_msi <- median(hd_nf$MSI)   # published thresholds
quad <- function(d) d %>% mutate(slow = median_reaction_time_ms > thr_rt, inacc = MSI > thr_msi,
  quadrant = paste(ifelse(slow, "Slow", "Fast"), ifelse(inacc, "Inaccurate", "Accurate"), sep = "+"))
sp_pp <- function(d, label) {
  d <- quad(d) %>% filter(analysis_group %in% c("SP-MS", "PP-MS")) %>% mutate(analysis_group = droplevels(analysis_group))
  tb <- table(d$analysis_group, d$quadrant)
  tibble(analysis = label, n_SP = sum(d$analysis_group == "SP-MS"), n_PP = sum(d$analysis_group == "PP-MS"),
         pct_slow_acc_SP = 100 * mean(d$quadrant[d$analysis_group == "SP-MS"] == "Slow+Accurate"),
         pct_slow_acc_PP = 100 * mean(d$quadrant[d$analysis_group == "PP-MS"] == "Slow+Accurate"),
         pct_slow_inacc_SP = 100 * mean(d$quadrant[d$analysis_group == "SP-MS"] == "Slow+Inaccurate"),
         pct_slow_inacc_PP = 100 * mean(d$quadrant[d$analysis_group == "PP-MS"] == "Slow+Inaccurate"),
         fisher_p = fisher.test(tb, simulate.p.value = TRUE, B = 1e5)$p.value)
}
to_pt <- function(d) d %>% group_by(patientcode, analysis_group) %>%
  summarise(median_reaction_time_ms = mean(median_reaction_time_ms), MSI = mean(MSI), .groups = "drop")
set.seed(20261119)
out$D <- bind_rows(sp_pp(sa %>% filter(MSI > -3), "hands, MSI above floor (published)"),
                   sp_pp(to_pt(sa %>% filter(MSI > -3)), "participants, MSI above floor"),
                   sp_pp(sa, "hands, zero-error hands included"),
                   sp_pp(to_pt(sa), "participants, zero-error hands included"))
rt_msi <- bind_rows(lapply(list(`above floor` = sa %>% filter(MSI > -3), all = sa), function(d)
  to_pt(d) %>% group_by(analysis_group) %>%
    summarise(n = n(), rho = cor(median_reaction_time_ms, MSI, method = "spearman"),
              p = suppressWarnings(cor.test(median_reaction_time_ms, MSI, method = "spearman"))$p.value, .groups = "drop")),
  .id = "set")
cat("\nD. SP-MS vs PP-MS speed-accuracy quadrants (direct test):\n"); print(as.data.frame(out$D %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
cat("\n   RT-MSI Spearman per group, participant level:\n"); print(as.data.frame(rt_msi %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))

write_csv(out$A, file.path(revdir, "rev04_A_timing_dissociation.csv"))
write_csv(vc_tab, file.path(revdir, "rev04_A_variance_components.csv"))
write_csv(circle_by_group %>% left_join(rt_circle_by_group, by = "group"), file.path(revdir, "rev04_A_shape_by_group.csv"))
write_csv(out$B, file.path(revdir, "rev04_B_complexity_slope.csv"))
write_csv(out$C, file.path(revdir, "rev04_C_perseveration.csv"))
write_csv(out$D, file.path(revdir, "rev04_D_sp_vs_pp.csv"))
write_csv(rt_msi, file.path(revdir, "rev04_D_rt_msi_correlation.csv"))
