#!/usr/bin/env Rscript
# Apply the manual cluster -> cell-type maps (config/atlas_celltypes.yaml) to the integrated atlas.
# Replaces the pasted `clusters_annotation` loops in final_integration_lab.R.
suppressPackageStartupMessages({library(Seurat); library(yaml)})
cfg <- read_yaml("config/atlas.yaml"); ann <- read_yaml("config/atlas_celltypes.yaml")
path <- file.path(cfg$output_dir, paste0(cfg$atlas_version, ".rds"))
atlas <- readRDS(path)
cl <- as.character(atlas[[ann$assay_cluster_col]][, 1])
for (col in c("celltype_00_lab", "celltype_0_ref")) {
  map <- unlist(ann[[col]]); names(map) <- names(ann[[col]])
  missing <- setdiff(unique(cl), names(map))
  if (length(missing)) stop(col, ": no label for clusters ", paste(missing, collapse = ", "))
  atlas[[col]] <- unname(map[cl])
}
flag <- atlas$celltype_0_ref %in% c("remove?", "multiplets")
message(sum(flag), " cells in clusters flagged remove?/multiplets; resolve before release")
saveRDS(atlas, path)
