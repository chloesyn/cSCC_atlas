#!/usr/bin/env Rscript
# Re-integrate a cell-type subset of the atlas (config/subsets.yaml). Usage: Rscript workflow/10_subset_integration.R epithelial
library(yaml)

# ---- helpers (unit-tested) ----
cap_k_weight <- function(requested, sizes) max(2L, min(as.integer(requested), as.integer(min(sizes)) - 1L))
split_small <- function(sizes, min_cells) list(keep = names(sizes)[sizes >= min_cells], drop = names(sizes)[sizes < min_cells])
reference_index <- function(sample_keys, smp) { r <- which(sample_keys %in% smp$sample_key[smp$is_reference == 1]); if (length(r)) r else NULL }

integrate_group <- function(obj, s, common, batch_key, smp, label) {
  objs <- SplitObject(obj, split.by = batch_key); sizes <- vapply(objs, ncol, 1L)
  sp <- split_small(sizes, common$min_cells_per_sample)
  if (length(sp$drop)) message(label, ": dropping small samples: ", paste0(sp$drop, " (", sizes[sp$drop], ")", collapse = ", "))
  objs <- objs[sp$keep]; sizes <- sizes[sp$keep]
  if (length(objs) < 2) { message(label, ": fewer than 2 usable samples, skipped"); return(NULL) }
  npcs <- min(50L, min(sizes) - 1L); dims <- 1:min(common$dims, npcs)
  objs <- lapply(objs, function(x) {
    x <- NormalizeData(x, verbose = FALSE)
    x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = common$nfeatures, verbose = FALSE)
    x <- ScaleData(x, vars.to.regress = unlist(common$regress), verbose = FALSE)
    RunPCA(x, npcs = npcs, verbose = FALSE) })
  features <- SelectIntegrationFeatures(object.list = objs, nfeatures = common$nfeatures)
  ref <- if (isTRUE(s$use_reference_samples)) reference_index(vapply(objs, function(o) unique(o$sample_key)[1], ""), smp) else NULL
  anchors <- FindIntegrationAnchors(object.list = objs, normalization.method = "LogNormalize", anchor.features = features,
                                    dims = dims, reduction = "rpca", k.anchor = s$k_anchor, reference = ref)
  x <- IntegrateData(anchorset = anchors, dims = dims, k.weight = cap_k_weight(s$k_weight, sizes))
  DefaultAssay(x) <- "integrated"
  x <- ScaleData(x, vars.to.regress = unlist(common$regress), verbose = FALSE)
  x <- RunPCA(x, npcs = max(dims), verbose = FALSE); x <- RunUMAP(x, reduction = "pca", dims = dims)
  x <- FindNeighbors(x, reduction = "pca", dims = dims)
  for (res in s$resolutions) x <- FindClusters(x, resolution = res)
  x
}

if (sys.nframe() == 0) {
  suppressPackageStartupMessages(library(Seurat))
  name <- commandArgs(TRUE)[1]; cfg <- read_yaml("config/atlas.yaml"); sc <- read_yaml("config/subsets.yaml")
  s <- sc$subsets[[name]]; stopifnot(!is.null(s)); set.seed(cfg$integration$seed)
  smp <- read.csv("config/samples.csv", stringsAsFactors = FALSE)
  atlas <- readRDS(file.path(cfg$output_dir, paste0(cfg$atlas_version, ".rds")))
  DefaultAssay(atlas) <- "RNA"; atlas <- tryCatch(JoinLayers(atlas), error = function(e) atlas)
  sub <- atlas[, atlas[[s$source_col]][, 1] %in% s$values]; message(name, ": ", ncol(sub), " cells")
  groups <- if (isTRUE(s$per_condition)) setNames(lapply(s$conditions, function(cn) sub[, sub[[s$condition_col]][, 1] == cn]), gsub("[^A-Za-z0-9]", "", s$conditions)) else list(all = sub)
  outdir <- file.path(cfg$output_dir, "subsets"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  for (g in names(groups)) {
    x <- integrate_group(groups[[g]], s, sc$common, cfg$batch_key, smp, paste(name, g)); if (is.null(x)) next
    saveRDS(x, file.path(outdir, sprintf("%s_%s.rds", name, g)))
    if (isTRUE(s$find_markers)) {
      DefaultAssay(x) <- "RNA"; x <- JoinLayers(x); Idents(x) <- x[[paste0("integrated_snn_res.", s$resolutions[[1]])]][, 1]
      write.csv(FindAllMarkers(x, only.pos = TRUE), file.path(outdir, sprintf("%s_%s_markers.csv", name, g)), row.names = FALSE) }
  }
  writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo_subsets.txt"))
}
