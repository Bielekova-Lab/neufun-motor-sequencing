# =============================================================================
# Revision 1 (PLOS Digital Health) — Figure 1 composite at print resolution
#
# The submitted docx embedded Figure 1 as an EMF preview ~510 px wide (~70 dpi),
# which is why Reviewer 1 found it blurry. This rebuilds the full figure:
#   A-D  app screenshots   manuscript_clean/figures/figure1.png (2410 px raster)
#   E    biomarker schematic, re-rendered from its ggplot source at the output dpi
# and writes a PLOS-ready TIFF (RGB, LZW, 450 dpi by default, 180 mm wide, < 10 MB).
#
# Run from motor_sequencing_v2/:  Rscript scripts/revision/figure1_composite.R
# Output: manuscript_clean/Plos Digital Health revision 1/figures/Fig1.tif (+ preview/Fig1.png)
# =============================================================================
suppressMessages({library(magick); library(ggplot2)})

DPI <- as.integer(Sys.getenv("FIG1_DPI", "450"))   # PLOS: 300-600 dpi, < 10 MB
W_IN <- 180 / 25.4                     # 180 mm, PLOS full width (max 7.5 in)
W_PX <- round(W_IN * DPI)

root <- normalizePath(".")
outdir <- file.path(root, "manuscript_clean/Plos Digital Health revision 1/figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# --- Panel E: source the schematic script in isolation, re-save at 600 dpi ---
# (The script also rewrites its own 300-dpi PNG in output_clean/manuscript_figures;
#  it is a fixed, seeded schematic, so that file is reproduced unchanged.)
figroot <- file.path(root, "scripts/pipeline_clean/manuscript_figures")
e_png <- file.path(tempdir(), "fig1e_600.png")
# The figure scripts clear the global environment, so render in a child process.
child <- sprintf(paste0(
  'setwd("%s"); Sys.setenv(MOTORSEQ_OUTPUT_CLEAN = "%s"); ',
  'source("scripts/figures/fig1_biomarker_definitions.R"); ',
  'ggplot2::ggsave("%s", fig, width = fig_w_in, height = fig_h_in, dpi = %d, ',
  'bg = "white", device = ragg::agg_png)'),
  figroot, file.path(root, "output_clean"), e_png, DPI)
status <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(child)),
                  stdout = FALSE, stderr = FALSE)
stopifnot(status == 0, file.exists(e_png))

# --- Panels A-D: screenshot raster, scaled to the same width ---
# figure1.png carries uppercase A-D; the submitted figure used lowercase a-e, so
# each letter is covered and redrawn in lowercase at the same position
# (glyph boxes measured on the 2410-px source: cap height 37 px, y 33-69).
ad <- image_read(file.path(root, "manuscript_clean/figures/figure1.png")) %>%
  image_background("white") %>% image_flatten()
letters_ad <- data.frame(lab = c("a", "b", "c", "d"), x = c(35, 553, 1241, 1745))
for (i in seq_len(nrow(letters_ad))) {
  ad <- image_composite(ad, image_blank(40, 44, "white"), offset = sprintf("+%d+%d", letters_ad$x[i] - 3, 30))
  ad <- image_annotate(ad, letters_ad$lab[i], size = 52, font = "Helvetica", weight = 400,
                       location = sprintf("+%d+%d", letters_ad$x[i], 20), color = "black")
}
# Panel a status bar: blank the Gmail notification logo (a trademark), measured
# on the source at x 150-164, y 113-127; the white background is uniform there.
ad <- image_composite(ad, image_blank(22, 22, "white"), offset = "+146+109")
ad <- ad %>% image_resize(paste0(W_PX, "x"), filter = "Lanczos")
e <- image_read(e_png) %>% image_resize(paste0(W_PX, "x"), filter = "Lanczos")

# Label "e" in the same style as a-d (regular weight, no bold): measure the A-D
# letter height from the source raster scale (~40 px at 2410 px width).
label_px <- round(40 * W_PX / 2410 * 1.15)
gap <- image_blank(W_PX, round(0.04 * DPI), color = "white")
e_lab <- image_blank(W_PX, round(label_px * 1.5), color = "white") %>%
  image_annotate("e", size = label_px, font = "Helvetica", weight = 400,
                 gravity = "northwest", location = paste0("+", round(0.02 * W_PX), "+0"),
                 color = "black")
fig <- image_append(c(ad, gap, e_lab, e), stack = TRUE) %>%
  image_convert(colorspace = "sRGB", type = "TrueColor") %>%
  image_flatten()

h_in <- image_info(fig)$height / DPI
cat(sprintf("Figure 1: %d x %d px = %.2f x %.2f in at %d dpi\n",
            image_info(fig)$width, image_info(fig)$height, W_IN, h_in, DPI))
stopifnot(h_in <= 8.75)                 # PLOS maximum height

image_write(fig, file.path(outdir, "Fig1.tif"), format = "tiff",
            compression = "LZW", density = paste0(DPI, "x", DPI))
dir.create(file.path(outdir, "preview"), showWarnings = FALSE)
image_write(image_resize(fig, "1600x"), file.path(outdir, "preview", "Fig1.png"), format = "png")
cat("Saved:", file.path(outdir, "Fig1.tif"), "\n")
