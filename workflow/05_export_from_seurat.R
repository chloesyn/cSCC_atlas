#!/usr/bin/env Rscript
# Single Seurat -> Python route (replaces SeuratDisk / zellkonverter / rpy2 converters):
# counts as MatrixMarket + genes/barcodes + metadata CSV + embeddings CSV (RPCA PCA, optional FastMNN).
# Usage: Rscript workflow/05_export_from_seurat.R [--fastmnn]
suppressPackageStartupMessages({library(Seurat); library(yaml); library(Matrix)})
cfg <- read_yaml("config/atlas.yaml"); out <- cfg$export$dir; dir.create(out, showWarnings = FALSE, recursive = TRUE)
atlas <- readRDS(file.path(cfg$output_dir, paste0(cfg$atlas_version, ".rds")))
DefaultAssay(atlas) <- "RNA"
atlas <- tryCatch(JoinLayers(atlas), error = function(e) atlas)
counts <- tryCatch(LayerData(atlas, assay = "RNA", layer = "counts"),
                   error = function(e) GetAssayData(atlas, assay = "RNA", slot = "counts"))
writeMM(counts, file.path(out, "counts.mtx"))
writeLines(rownames(counts), file.path(out, "genes.txt")); writeLines(colnames(counts), file.path(out, "barcodes.txt"))
cols <- intersect(unlist(cfg$export$meta_cols), colnames(atlas@meta.data))
write.csv(atlas@meta.data[, cols, drop = FALSE], file.path(out, "metadata.csv"))
dir.create(file.path(out, "embeddings"), showWarnings = FALSE)
write.csv(Embeddings(atlas, "pca"), file.path(out, "embeddings", "rpca.csv"))   # PCA of the integrated assay

if ("--fastmnn" %in% commandArgs(TRUE)) {   # real batchelor::fastMNN via SeuratWrappers
  suppressPackageStartupMessages(library(SeuratWrappers))
  ip <- cfg$integration
  rna <- CreateSeuratObject(counts, meta.data = atlas@meta.data)
  objs <- SplitObject(rna, split.by = cfg$batch_key)
  objs <- lapply(objs, function(x) FindVariableFeatures(NormalizeData(x, verbose = FALSE), nfeatures = cfg$benchmark$n_hvg, verbose = FALSE))
  m <- RunFastMNN(object.list = objs, features = SelectIntegrationFeatures(objs, nfeatures = cfg$benchmark$n_hvg), d = ip$dims)
  write.csv(Embeddings(m, "mnn"), file.path(out, "embeddings", "fastmnn.csv"))
}
