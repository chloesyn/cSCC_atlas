#!/usr/bin/env Rscript
# Per-dataset QC -> junk-cluster removal (2 rounds) -> celltype_0 -> one RDS per sample.
# Replaces the filtering/annotation blocks of ji_et_al_qc, schutz_et_al_qc, zou_et_al_qc.
# Usage: Rscript 02_qc_filter_annotate.R <ji|schutz|zou> <input_list.rds> <outdir>
#   input_list.rds: named list of per-sample Seurat objects (names = keys in the YAML configs)
suppressPackageStartupMessages({library(Seurat); library(yaml)})
args <- commandArgs(TRUE); ds <- args[1]; outdir <- args[3]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
cfg  <- read_yaml("config/datasets.yaml"); qc <- cfg$datasets[[ds]]$qc; cl <- cfg$clustering
ann  <- read_yaml(sprintf("config/preprocessing/%s_celltype0.yaml", ds))
harm <- read_yaml("config/preprocessing/label_harmonization.yaml")
objs <- readRDS(args[2]); set.seed(1)

recluster <- function(x, res) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, nfeatures = cl$hvg, verbose = FALSE)
  x <- ScaleData(x, vars.to.regress = unlist(cl$regress), verbose = FALSE)
  x <- RunPCA(x, verbose = FALSE)
  x <- RunUMAP(x, dims = 1:cl$pca_dims, verbose = FALSE)
  x <- FindNeighbors(x, dims = 1:cl$pca_dims, verbose = FALSE)
  FindClusters(x, resolution = res, verbose = FALSE)
}
drop_clusters <- function(x, res, ids) {
  if (!length(ids)) return(x)
  col <- paste0("RNA_snn_res.", res)
  x[, !(x[[col]][, 1] %in% ids)]
}
for (nm in names(objs)) {
  x <- objs[[nm]]
  x <- subset(x, subset = nFeature_RNA > qc$min_features & nFeature_RNA < qc$max_features &
                percent.mt < qc$max_percent_mt &
                (is.null(qc$min_counts) | nCount_RNA > ifelse(is.null(qc$min_counts), 0, qc$min_counts)))
  x <- recluster(x, cl$round1_resolution)
  x <- drop_clusters(x, cl$round1_resolution, unlist(ann$filter_out_clusters_round1[[nm]]))
  x <- recluster(x, cl$round2_resolution)
  x <- drop_clusters(x, cl$round2_resolution, unlist(ann$filter_out_clusters_round2[[nm]]))
  map <- ann$celltype_0[[nm]]; stopifnot(!is.null(map))
  cl_ids <- as.character(x[[paste0("RNA_snn_res.", cl$round2_resolution)]][, 1])
  lab <- unlist(map)[cl_ids]
  stopifnot(!any(is.na(lab)))                      # every cluster must have a label
  lab <- ifelse(lab %in% names(harm)[names(harm) != "drop"], unlist(harm[lab]), lab)
  x$celltype_0 <- lab
  x <- x[, !(x$celltype_0 %in% harm$drop)]
  saveRDS(x, file.path(outdir, sprintf("%s_SUB_seu_obj_%s.rds", toupper(ds), nm)))
}
writeLines(capture.output(sessionInfo()), file.path(outdir, paste0("sessionInfo_", ds, ".txt")))
