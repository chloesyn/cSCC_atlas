#!/usr/bin/env Rscript
# Cluster quality (replaces sil_jacc.R). Fixes: silhouette on the PCA embedding of a subsample (the original built an
# n x n distance matrix on the full expression matrix); Jaccard compares clusters across two RESOLUTIONS (the original compared
# clusters within one clustering, which are disjoint so every value was 0).
# Usage: Rscript workflow/09_cluster_quality.R integrated_snn_res.0.3 [integrated_snn_res.0.5]
cluster_jaccard <- function(a, b) {            # rows = clusters of a, cols = clusters of b
  a <- as.character(a); b <- as.character(b); ct <- table(a, b)
  ct / (outer(rowSums(ct), colSums(ct), "+") - ct)
}
silhouette_by_cluster <- function(emb, clusters, n = 5000, seed = 1) {
  set.seed(seed); idx <- if (nrow(emb) > n) sample(nrow(emb), n) else seq_len(nrow(emb))
  s <- cluster::silhouette(as.integer(factor(clusters[idx])), dist(emb[idx, , drop = FALSE]))
  aggregate(sil ~ cl, data.frame(cl = levels(factor(clusters[idx]))[s[, 1]], sil = s[, 3]), mean)
}
qc_by_cluster <- function(meta, cluster_col, cols = c("percent.mt", "percent.ribo", "nCount_RNA", "nFeature_RNA")) {
  cols <- intersect(cols, colnames(meta)); aggregate(meta[cols], list(cluster = meta[[cluster_col]]), median)
}
if (sys.nframe() == 0) {
  suppressPackageStartupMessages({library(Seurat); library(yaml)})
  cfg <- read_yaml("config/atlas.yaml"); a <- commandArgs(TRUE); stopifnot(length(a) >= 1)
  atlas <- readRDS(file.path(cfg$output_dir, paste0(cfg$atlas_version, ".rds"))); out <- file.path(cfg$output_dir, "qc"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
  emb <- Embeddings(atlas, "pca"); m <- atlas@meta.data
  write.csv(qc_by_cluster(m, a[1]), file.path(out, paste0("qc_by_", a[1], ".csv")), row.names = FALSE)
  write.csv(silhouette_by_cluster(emb, m[[a[1]]]), file.path(out, paste0("silhouette_", a[1], ".csv")), row.names = FALSE)
  if (length(a) >= 2) write.csv(as.data.frame.matrix(cluster_jaccard(m[[a[1]]], m[[a[2]]])), file.path(out, paste0("jaccard_", a[1], "_vs_", a[2], ".csv")))
}
