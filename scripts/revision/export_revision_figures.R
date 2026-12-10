# =============================================================================
# Revision 1 — export the manuscript figures to the revision folder in PLOS form
#
# Source (written by the pipeline, step 12):  output_clean/manuscript_figures/*.png
# Figure 1 composite (written by figure1_composite.R): <revision folder>/figures/Fig1.tif
# Destination:  manuscript_clean/Plos Digital Health revision 1/figures/
#   Fig2.tif ... Fig8.tif   TIFF, LZW, sRGB, no alpha, 300 dpi, < 10 MB (PLOS)
#   preview/FigN.png        quick-look copies
#   supplementary/          supplementary figure PNGs as rendered by step 12
# Re-run after any pipeline rerun:  Rscript scripts/revision/export_revision_figures.R
# =============================================================================
suppressMessages(library(magick))
src <- "output_clean/manuscript_figures"
dst <- "manuscript_clean/Plos Digital Health revision 1/figures"
for (d in file.path(dst, c("", "preview", "supplementary"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

main <- c(Fig2 = "fig2_timing_decomposition.png", Fig3 = "fig3_group_separation.png",
          Fig4 = "fig4_ordinal_regression.png",   Fig5 = "fig5_luria.png",
          Fig6 = "fig6_clinical_mri.png",         Fig7 = "fig7_clinical_neurex.png",
          Fig8 = "fig8_clinical_functional.png")
for (nm in names(main)) {
  im <- image_read(file.path(src, main[[nm]])) %>% image_background("white") %>% image_flatten() %>%
    image_convert(colorspace = "sRGB", type = "TrueColor")
  image_write(im, file.path(dst, paste0(nm, ".tif")), format = "tiff", compression = "LZW", density = "300x300")
  file.copy(file.path(src, main[[nm]]), file.path(dst, "preview", paste0(nm, ".png")), overwrite = TRUE)
  info <- image_info(im)
  cat(sprintf("  %s.tif  %d x %d px = %.1f x %.1f mm at 300 dpi, %.1f MB\n", nm, info$width, info$height,
              info$width / 300 * 25.4, info$height / 300 * 25.4,
              file.size(file.path(dst, paste0(nm, ".tif"))) / 1e6))
}
if (file.exists(file.path(dst, "Fig1.tif"))) {
  cat(sprintf("  Fig1.tif  (composite from figure1_composite.R) %.1f MB\n", file.size(file.path(dst, "Fig1.tif")) / 1e6))
} else cat("  Fig1.tif missing: run scripts/revision/figure1_composite.R\n")
sup <- list.files(src, pattern = "^sfig.*\\.png$")
file.copy(file.path(src, sup), file.path(dst, "supplementary", sup), overwrite = TRUE)
cat(sprintf("  supplementary: %d PNGs copied (not yet revised for revision 1)\n", length(sup)))
