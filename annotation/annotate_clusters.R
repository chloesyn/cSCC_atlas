# Marker-based automatic cluster annotation (from markers_celltypes_list.R + clusters_celltypes_box_vol3.R)
# Method: per cluster, average expression of each marker gene -> scale markers within the cluster to
# proportions (sum = 1) -> sum per cell type -> top cell type labels the cluster; other cell types above
# mean + sd_mult*SD of that cluster's scores are flagged as outliers (possible mixed/doublet clusters).
# Caveat: cell types with more markers in markers.tsv get higher scores; keep marker counts balanced.

read_markers <- function(path = "annotation/markers.tsv", first_match_only = TRUE) {
  m <- read.delim(path, stringsAsFactors = FALSE)
  # original code used a named list, so a gene listed twice only ever mapped to its first cell type
  if (first_match_only) m <- m[!duplicated(m$gene), ]
  m
}

# avg: genes x clusters matrix of average expression (e.g. Seurat::AverageExpression(...)$RNA)
score_clusters <- function(avg, markers) {
  avg <- as.matrix(avg); m <- markers[markers$gene %in% rownames(avg), ]
  if (!nrow(m)) stop("no marker genes found in expression matrix")
  prop <- sweep(avg[m$gene, , drop = FALSE], 2, colSums(avg[m$gene, , drop = FALSE]), "/")
  prop[is.nan(prop)] <- 0
  rowsum(prop, group = m$celltype)            # celltypes x clusters
}

call_clusters <- function(scores, sd_mult = 2) {
  do.call(rbind, lapply(colnames(scores), function(cl) {
    s <- sort(scores[, cl], decreasing = TRUE)
    out <- names(s)[-1][s[-1] >= mean(s) + sd_mult * sd(s)]
    data.frame(cluster = cl, label = names(s)[1], score = s[[1]],
               runner_up = names(s)[2], runner_up_score = s[[2]],
               outlier_types = paste(out, collapse = ";"), stringsAsFactors = FALSE)
  }))
}

# Seurat wrapper: returns a cluster->label table; optionally writes `label_col` into the object
annotate_seurat <- function(obj, cluster_col, markers = read_markers(), assay = "RNA",
                            sd_mult = 2, label_col = NULL) {
  avg <- Seurat::AverageExpression(obj, assays = assay, features = unique(markers$gene),
                                   group.by = cluster_col)[[assay]]
  colnames(avg) <- sub("^g", "", colnames(avg))   # AverageExpression may prefix numeric ids with 'g'
  calls <- call_clusters(score_clusters(avg, markers), sd_mult)
  if (!is.null(label_col)) {
    obj[[label_col]] <- calls$label[match(as.character(obj[[cluster_col]][, 1]), calls$cluster)]
    return(list(object = obj, calls = calls))
  }
  calls
}
