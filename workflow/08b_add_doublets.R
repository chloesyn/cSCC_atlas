#!/usr/bin/env Rscript
# Add Scrublet results to the atlas and report doublet rate per cluster / cell type (informs the 'multiplets' cluster decision).
suppressPackageStartupMessages({library(Seurat); library(yaml)})
cfg <- read_yaml("config/atlas.yaml"); path <- file.path(cfg$output_dir, paste0(cfg$atlas_version, ".rds"))
atlas <- readRDS(path); d <- read.csv(file.path(cfg$export$dir, "doublets.csv"), row.names = 1)
atlas$doublet_score <- d[colnames(atlas), "doublet_score"]; atlas$predicted_doublet <- d[colnames(atlas), "predicted_doublet"]
by <- function(col) { x <- atlas@meta.data; t <- aggregate(predicted_doublet ~ x[[col]], x, function(v) c(n = length(v), rate = mean(v)))
  setNames(data.frame(t[[1]], t[[2]]), c(col, "n_cells", "doublet_rate")) }
dir.create(file.path(cfg$output_dir, "qc"), showWarnings = FALSE, recursive = TRUE)
for (col in intersect(c("integrated_snn_res.0.3", "celltype_0_ref", "patient_id2"), colnames(atlas@meta.data)))
  write.csv(by(col), file.path(cfg$output_dir, "qc", paste0("doublet_rate_by_", col, ".csv")), row.names = FALSE)
saveRDS(atlas, path)
