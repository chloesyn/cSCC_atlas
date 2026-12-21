#!/usr/bin/env Rscript
# Merge-free RPCA integration of all per-sample objects (replaces the middle of final_integration_lab.R).
# Samples, order and RPCA reference set come from config/samples.csv (names, not positional indices).
# Usage: Rscript workflow/03_integrate_rpca.R
suppressPackageStartupMessages({library(Seurat); library(yaml)})
cfg <- read_yaml("config/atlas.yaml"); ip <- cfg$integration; set.seed(ip$seed)
smp <- read.csv("config/samples.csv", stringsAsFactors = FALSE)
if (!isTRUE(cfg$include_unpublished)) smp <- smp[smp$unpublished == 0, ]
dir.create(cfg$output_dir, showWarnings = FALSE, recursive = TRUE)

objs <- list()
for (i in seq_len(nrow(smp))) {
  r <- smp[i, ]; x <- readRDS(file.path(cfg$input_dir, r$file))
  x <- RenameCells(x, add.cell.id = paste0(toupper(r$dataset), "_", r$sample_key))
  if (nzchar(r$sample_id)) x$sample <- r$sample_id
  x$dataset <- r$dataset; x$sample_key <- r$sample_key
  # metadata harmonisation (was done after merging, per dataset)
  if ("tum.norm" %in% colnames(x@meta.data)) { x$tum.normal <- x$tum.norm; x$tum.norm <- NULL }
  x$patient_id  <- paste0(x$patient, "_", if (r$dataset == "zou") x$orig.ident else x$project)
  x$patient_id2 <- paste0(x$patient_id, "_", x$tum.normal, "_", x$sample)
  objs[[r$sample_key]] <- x
}
stopifnot(!anyDuplicated(vapply(objs, function(o) unique(o$patient_id2)[1], "")))  # one batch per sample

objs <- lapply(objs, function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = ip$nfeatures_per_sample, verbose = FALSE)
  x <- ScaleData(x, vars.to.regress = unlist(ip$regress), verbose = FALSE)
  RunPCA(x, verbose = FALSE)
})
features <- SelectIntegrationFeatures(object.list = objs)
ref <- which(smp$is_reference == 1)
anchors <- FindIntegrationAnchors(object.list = objs, normalization.method = "LogNormalize",
             anchor.features = features, dims = 1:ip$dims, reduction = ip$reduction,
             k.anchor = ip$k_anchor, reference = ref)
atlas <- IntegrateData(anchorset = anchors)
DefaultAssay(atlas) <- "integrated"
atlas <- ScaleData(atlas, verbose = FALSE)
atlas <- RunPCA(atlas, npcs = ip$dims, verbose = FALSE)
atlas <- RunUMAP(atlas, reduction = "pca", dims = 1:ip$dims)
atlas <- FindNeighbors(atlas, reduction = "pca", dims = 1:ip$dims)
for (res in ip$cluster_resolutions) atlas <- FindClusters(atlas, resolution = res)

saveRDS(atlas, file.path(cfg$output_dir, paste0(cfg$atlas_version, ".rds")))
writeLines(capture.output(sessionInfo()), file.path(cfg$output_dir, "sessionInfo_integration.txt"))
