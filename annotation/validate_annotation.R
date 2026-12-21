#!/usr/bin/env Rscript
# Validate marker-based cluster annotation against existing per-cell annotations (e.g. celltype_0).
# Usage: Rscript annotation/validate_annotation.R --rds results/INTEGRATED.rds \
#          --cluster_col integrated_snn_res.0.3 --truth_col celltype_0 [--group_col sample] [--outdir results/annotation_validation]
source("annotation/annotate_clusters.R")

load_label_map <- function(path = "annotation/label_map.yaml") {
  y <- yaml::read_yaml(path)
  setNames(rep(names(y), lengths(y)), unlist(y))     # fine label -> coarse label
}
to_coarse <- function(x, map) { out <- unname(map[as.character(x)]); out[is.na(out)] <- as.character(x)[is.na(out)]; out }

# truth, pred: character vectors of coarse labels for the same cells
evaluate_labels <- function(truth, pred) {
  lv <- sort(union(truth, pred)); truth <- factor(truth, lv); pred <- factor(pred, lv)
  cm <- table(truth = truth, pred = pred)
  tp <- diag(cm); prec <- tp / pmax(colSums(cm), 1); rec <- tp / pmax(rowSums(cm), 1)
  f1 <- ifelse(prec + rec == 0, 0, 2 * prec * rec / (prec + rec))
  per_class <- data.frame(label = lv, n_truth = as.integer(rowSums(cm)), n_pred = as.integer(colSums(cm)),
                          precision = prec, recall = rec, f1 = f1, row.names = NULL)
  list(accuracy = sum(tp) / sum(cm),
       macro_f1 = mean(per_class$f1[per_class$n_truth > 0]),
       confusion = cm, per_class = per_class)
}

# cluster-level view: call vs dominant truth label (+ purity) for each cluster
cluster_report <- function(calls, cluster, truth) {
  do.call(rbind, lapply(calls$cluster, function(cl) {
    t <- table(truth[cluster == cl]); top <- names(t)[which.max(t)]
    data.frame(cluster = cl, n_cells = sum(t), call = calls$coarse[calls$cluster == cl],
               dominant_truth = top, purity = max(t) / sum(t), agree = calls$coarse[calls$cluster == cl] == top,
               outlier_types = calls$outlier_types[calls$cluster == cl])
  }))
}

validate_seurat <- function(obj, cluster_col, truth_col, markers = read_markers(), map = load_label_map(),
                            sd_mult = 2, group_col = NULL) {
  cluster <- as.character(obj[[cluster_col]][, 1]); truth <- to_coarse(obj[[truth_col]][, 1], map)
  calls <- annotate_seurat(obj, cluster_col, markers, sd_mult = sd_mult)
  calls$coarse <- to_coarse(calls$label, map)
  pred <- calls$coarse[match(cluster, calls$cluster)]
  res <- c(evaluate_labels(truth, pred), list(clusters = cluster_report(calls, cluster, truth), calls = calls))
  if (!is.null(group_col)) {     # same evaluation inside each group (e.g. per sample), clusters shared
    g <- as.character(obj[[group_col]][, 1])
    res$by_group <- do.call(rbind, lapply(unique(g), function(k) {
      e <- evaluate_labels(truth[g == k], pred[g == k])
      data.frame(group = k, n_cells = sum(g == k), accuracy = e$accuracy, macro_f1 = e$macro_f1)
    }))
  }
  res
}

if (sys.nframe() == 0) {
  a <- commandArgs(TRUE); opt <- function(k, d = NULL) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1] }
  outdir <- opt("outdir", "results/annotation_validation"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  suppressPackageStartupMessages(library(Seurat))
  r <- validate_seurat(readRDS(opt("rds")), opt("cluster_col"), opt("truth_col"), group_col = opt("group_col"))
  write.csv(r$per_class, file.path(outdir, "per_class_metrics.csv"), row.names = FALSE)
  write.csv(as.data.frame.matrix(r$confusion), file.path(outdir, "confusion_matrix.csv"))
  write.csv(r$clusters, file.path(outdir, "cluster_report.csv"), row.names = FALSE)
  if (!is.null(r$by_group)) write.csv(r$by_group, file.path(outdir, "by_group.csv"), row.names = FALSE)
  cat(sprintf("accuracy %.3f | macro-F1 %.3f | clusters agreeing %d/%d\n", r$accuracy, r$macro_f1,
              sum(r$clusters$agree), nrow(r$clusters)))
}
