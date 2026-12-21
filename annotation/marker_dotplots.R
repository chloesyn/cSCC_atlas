#!/usr/bin/env Rscript
# Marker dotplots from named panels (annotation/marker_panels.yaml). Replaces markers_dot, resolutions_dotplots.R,
# clusters_celltypes_dot_vol1.R where the same gene lists were pasted many times.
# Usage: Rscript annotation/marker_dotplots.R --rds atlas.rds --group_by integrated_snn_res.0.3 --panel atlas_panel --outdir results/dotplots
suppressPackageStartupMessages({library(yaml)})
load_panel <- function(name, path = "annotation/marker_panels.yaml") yaml::read_yaml(path)[[name]]
present_panel <- function(panel, genes) { p <- lapply(panel, function(g) unique(g[g %in% genes])); p[lengths(p) > 0] }   # drop absent genes / empty groups
dotplot_panel <- function(obj, group_by, panel, assay = "RNA") {
  suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
  DefaultAssay(obj) <- assay
  DotPlot(obj, features = present_panel(panel, rownames(obj)), group.by = group_by, dot.scale = 6, col.min = 0) + RotatedAxis()
}
resolution_dotplots <- function(obj, resolutions, panel, outdir, cluster_assay = "integrated") {   # was resolutions_dotplots.R
  suppressPackageStartupMessages(library(ggplot2)); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  for (res in resolutions) {
    col <- paste0(cluster_assay, "_snn_res.", res)
    if (!col %in% colnames(obj@meta.data)) { DefaultAssay(obj) <- cluster_assay; obj <- Seurat::FindClusters(obj, resolution = res) }
    ggsave(file.path(outdir, paste0("dotplot_", col, ".pdf")), dotplot_panel(obj, col, panel), width = 25, height = 10)
  }
}
if (sys.nframe() == 0) {
  a <- commandArgs(TRUE); opt <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1] }
  suppressPackageStartupMessages(library(Seurat)); obj <- readRDS(opt("rds")); panel <- load_panel(opt("panel", "atlas_panel"))
  if (!is.null(opt("resolutions"))) resolution_dotplots(obj, as.numeric(strsplit(opt("resolutions"), ",")[[1]]), panel, opt("outdir", "results/dotplots"))
  else { dir.create(opt("outdir", "results/dotplots"), showWarnings = FALSE, recursive = TRUE)
         ggplot2::ggsave(file.path(opt("outdir", "results/dotplots"), "dotplot.pdf"), dotplot_panel(obj, opt("group_by"), panel), width = 25, height = 10) }
}
