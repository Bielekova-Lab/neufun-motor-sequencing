# =============================================================================
# Publication Figure: Correlation Matrix
# Revision 1: one value per participant; white text on dark cells.
# =============================================================================
source("scripts/00_setup.R")

ms_first <- readRDS(file.path(rdsdir, "ms_first.rds"))

# v2: 7 biomarkers (no CV)
bio_display <- c("MSD", "Median RT", "iSMPT", "RTLa", "MET", "MSI", "SDI")

sz_6pt <- 6 / .pt
sz_7pt <- 7 / .pt
sz_8pt <- 8 / .pt

# Revision 1 (Reviewer 3, unit of analysis): one value per participant, the
# mean of the first-run hands, as in the primary analyses.
mat <- ms_first %>%
  group_by(patientcode) %>%
  summarise(across(all_of(bio_vars), ~ mean(.x[is.finite(.x)], na.rm = TRUE)), .groups = "drop") %>%
  select(all_of(bio_vars)) %>%
  mutate(across(everything(), ~ ifelse(is.nan(.x), NA_real_, .x))) %>%
  filter(complete.cases(.))

n <- ncol(mat)
cor_mat <- cor(mat, method = "spearman")

# Compute p-values for all pairs
p_mat <- matrix(NA, n, n)
for (i in 1:n) {
  for (j in 1:n) {
    if (i == j) { p_mat[i, j] <- 0; next }
    test <- suppressWarnings(cor.test(mat[[i]], mat[[j]], method = "spearman"))
    p_mat[i, j] <- test$p.value
  }
}

# FDR correction on unique pairs (upper triangle)
upper_idx <- which(upper.tri(p_mat))
p_adj_vals <- p.adjust(p_mat[upper_idx], method = "fdr")
p_fdr <- matrix(NA, n, n)
p_fdr[upper_idx] <- p_adj_vals
p_fdr <- t(p_fdr)
p_fdr[upper_idx] <- p_adj_vals
diag(p_fdr) <- NA

# Build long-format data for ggplot
cor_df <- expand.grid(row = 1:n, col = 1:n) %>%
  mutate(
    rho = as.vector(cor_mat),
    p_fdr = as.vector(p_fdr),
    row_label = factor(bio_display[row], levels = rev(bio_display)),
    col_label = factor(bio_display[col], levels = bio_display),
    is_diag = row == col,
    fill_val = ifelse(is_diag, NA_real_, rho),
    rho_text = ifelse(is_diag, "", sprintf("%.2f", rho)),
    p_text = case_when(
      is_diag ~ "",
      is.na(p_fdr) ~ "",
      p_fdr < 1e-99 ~ "p<1e-99",
      p_fdr >= 0.01 ~ sprintf("p=%.2f", p_fdr),
      TRUE ~ sprintf("p=%.0e", p_fdr)
    ),
    sig = ifelse(is.na(p_fdr) | is_diag, TRUE, p_fdr < 0.05),
    rho_color = ifelse(sig, "black", "gray70")
  )

# Text color follows the cell fill: white on dark cells, as in the main-text
# heatmaps (fill luminance from the same diverging gradient as the scale).
fill_pal <- scales::div_gradient_pal(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", space = "Lab")
cell_fill <- ifelse(is.na(cor_df$fill_val), "#FFFFFF", fill_pal((cor_df$fill_val + 1) / 2))
rgb_m <- grDevices::col2rgb(cell_fill) / 255
cor_df$dark <- (0.299 * rgb_m[1, ] + 0.587 * rgb_m[2, ] + 0.114 * rgb_m[3, ]) < 0.5
cor_df <- cor_df %>%
  mutate(rho_color = case_when(dark ~ "white", sig ~ "black", TRUE ~ "gray70"),
         p_color = case_when(dark ~ "gray95", sig ~ "gray30", TRUE ~ "gray70"))

p <- ggplot(cor_df, aes(x = col_label, y = row_label)) +
  geom_tile(aes(fill = fill_val), color = "gray80", linewidth = 0.4) +
  geom_text(aes(label = rho_text, color = rho_color),
            size = sz_7pt, vjust = -0.2, show.legend = FALSE) +
  scale_color_identity() +
  geom_text(aes(label = p_text, color = p_color),
            size = sz_6pt, vjust = 1.2, show.legend = FALSE) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1),
                       name = "rho", na.value = "white") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(
    axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 8),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5),
    axis.text.y = element_text(size = 8),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    legend.key.height = unit(0.8, "cm"),
    legend.key.width = unit(0.3, "cm")
  )

fig_w_mm <- 140
fig_h_mm <- 90

ggsave(file.path(msfigdir, "sfigS5_correlation_matrix.png"), p,
       width = fig_w_mm, height = fig_h_mm, units = "mm", dpi = 300)

cat(sprintf("Saved sfigS5_correlation_matrix (Frontiers: %dx%dmm, 300 DPI)\n", fig_w_mm, fig_h_mm))
cat("N complete cases (participants):", nrow(mat), "\n")
cat("Non-significant pairs (FDR p > 0.05):", sum(p_fdr[upper.tri(p_fdr)] > 0.05, na.rm = TRUE), "of", sum(upper.tri(p_fdr)), "\n")
