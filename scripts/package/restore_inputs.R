# Copy the shipped, de-identified inputs to where the pipeline expects them.
# Step 01 (raw app exports) and step 11 (de-identification) are not part of the
# package; their outputs are shipped in data/. Run from the package root.
dirs <- c("output_clean/rds", "output_clean/data_clinical", "output_clean/csv", "output_clean/revision")
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
cp <- function(from, to) stopifnot(all(file.copy(from, to, overwrite = TRUE)))
cp(list.files("data/step01", pattern = "\\.rds$", full.names = TRUE), "output_clean/rds")
cp(list.files("data/clinical", full.names = TRUE), "output_clean/data_clinical")
cp("data/derived/all_shapes_geometry.csv", "output_clean/csv")
cp(list.files("data/derived", pattern = "^(rev09_|handedness)", full.names = TRUE), "output_clean/revision")
cat("Inputs restored to output_clean/\n")
