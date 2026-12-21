# cSCC_atlas

A single-cell RNA-seq atlas of normal skin, actinic keratosis (AK), SCCIS/Bowen's disease and cutaneous
squamous cell carcinoma (cSCC), integrated from three published datasets, plus a marker-based method for
automatic cell-type annotation.

> **Status: work in progress.** 

## Atlas overview
| | |
|---|---|
| Datasets | Ji et al. (15 samples), Schutz et al. (11), Zou et al. (12) (+ 2 unpublished in-house samples, excluded from public release) |
| Conditions | NORMAL, AK, SCCIS/BD, cSCC |
| Integration | Seurat RPCA, per-sample normalisation, 3000 HVGs/sample, 30 dims, `k.anchor = 20`, reference-based |
| Batch key | `patient_id2` (patient + condition + sample) |
| Coarse cell types | Keratinocytes, Fibroblasts, Endothelial, Myeloid, T, B, Mast cells, Pericytes, Melanocytes |

The final atlas object is not stored in git. Download link: *TODO (Zenodo/Figshare DOI)*.

## Repository layout
```
config/            all paths, thresholds and manual annotation decisions (no hard-coded paths in code)
  datasets.yaml        QC thresholds, clustering params, GEO sample mapping
  samples.csv          the 38 samples: order, file, sample id, RPCA reference flag, unpublished flag
  atlas.yaml           integration, export and benchmark parameters
  atlas_celltypes.yaml cluster -> cell type maps for the integrated atlas
  preprocessing/       per-sample junk-cluster removal and celltype_0 maps (Ji, Schutz, Zou)
workflow/          numbered scripts = run order
annotation/        marker-based automatic annotation + validation
src/cscc_atlas/    shared Python helpers
docs/              provenance and notes
legacy/            old exploratory scripts kept for reference (created by the push steps --  not maintained)
```

## Run order
| Step | Script | What it does |
|---|---|---|
| 01 | `workflow/01_zou_cellranger.sh` | Zou raw FASTQs -> cellranger counts (other datasets: download processed data, see `docs/`) |
| 02 | `workflow/02_qc_filter_annotate.R <ji\|schutz\|zou> in.rds outdir` | QC filter, two-round junk-cluster removal, per-sample `celltype_0` |
| 03 | `workflow/03_integrate_rpca.R` | RPCA integration, UMAP, clustering (0.3, 0.5) |
| 04 | `workflow/04_annotate_atlas.R` | apply cluster -> cell type maps from config |
| 05 | `workflow/05_export_from_seurat.R [--fastmnn]` | counts (MatrixMarket), metadata and embeddings for Python |
| 06 | `workflow/06_run_integrations.py` | Harmony, scVI and unintegrated baseline |
| 07 | `workflow/07_scib_benchmark.py` | scib-metrics benchmark of all embeddings |
| 08 | `workflow/08_doublets_scrublet.py`, `08b_add_doublets.R` | Scrublet per sample --  doublet rate per cluster/cell type (no cells removed) |
| 09 | `workflow/09_cluster_quality.R <res> [<res2>]` | per-cluster QC medians, silhouette, Jaccard stability between resolutions |
| 10 | `workflow/10_subset_integration.R <epithelial\|keratinocytes_per_condition>` | cell-type subset re-integration (`config/subsets.yaml`) |
| - | `annotation/validate_annotation.R` | check marker-based annotation against existing labels |
| - | `annotation/marker_dotplots.R` | dotplots from named marker panels (`annotation/marker_panels.yaml`) |

```bash
conda env create -f environment.yml && conda activate cscc-atlas
Rscript workflow/03_integrate_rpca.R
Rscript workflow/04_annotate_atlas.R
Rscript workflow/05_export_from_seurat.R --fastmnn
python workflow/06_run_integrations.py
python workflow/07_scib_benchmark.py
```

## Automatic cell-type annotation
`annotation/annotate_clusters.R` scores each cluster with a curated marker table (`annotation/markers.tsv`,
26 cell types): per cluster, marker expression is scaled to proportions and summed per cell type --  the top type labels
the cluster and other types above mean + 2 SD are flagged as possible mixed identity.

```r
source("annotation/annotate_clusters.R")
calls <- annotate_seurat(obj, cluster_col = "seurat_clusters")   # cluster -> label table
```
Validate against existing annotations:
```bash
Rscript annotation/validate_annotation.R --rds results/INTEGRATED_nov25_rpca.rds \
  --cluster_col integrated_snn_res.0.3 --truth_col celltype_0 --group_col sample
```
Writes accuracy, macro-F1, per-class precision/recall, a confusion matrix and a per-cluster agreement report.
Fine marker types are mapped to the coarse atlas labels in `annotation/label_map.yaml`.

**Known limitations:** Marker counts per type are unbalanced (1-9), which favours types with more markers. Not yet benchmarked on independent data.

## Integration benchmark
Embeddings from RPCA, FastMNN (batchelor), Harmony and scVI are compared with scib-metrics against the unintegrated
baseline. The default label is `celltype_0`, the per-sample annotation made **before** integration --  the RPCA-cluster
labels (`celltype_00_lab`, `celltype_0_ref`) would favour RPCA.

## Status
| Component | State |
|---|---|
| 01-02 raw + per-sample QC/annotation | drafted, untested on data |
| 03-04 integration + atlas labels | drafted, untested on data --  verify RPCA reference samples vs original object (see `docs/NOTES.md`) |
| 05-07 export + benchmark | drafted --  loader unit-tested --  scVI/Harmony/scib steps untested |
| annotation + validation | logic unit-tested on synthetic data --  not run on real data |
| 08 doublets | batch handling unit-tested on simulated counts --  not run on real data |
| 09-10 cluster quality, subset integration | helper functions unit-tested --  Seurat steps not run on real data |
| dotplots | panel loading/filtering unit-tested --  plotting not run |

## Data sources and citation
| Study | Accession | Citation |
|---|---|---|
| Ji et al. |  GSE144240 | Ji AL, Rubin AJ, Thrane K, Jiang S, Reynolds DL, Meyers RM, Guo MG, George BM, Mollbrink A, Bergenstråhle J, Larsson L, Bai Y, Zhu B, Bhaduri A, Meyers JM, Rovira-Clavé X, Hollmig ST, Aasi SZ, Nolan GP, Lundeberg J, Khavari PA. Multimodal Analysis of Composition and Spatial Architecture in Human Squamous Cell Carcinoma. Cell. 2020 Jul 23;182(2):497-514.e22. doi: 10.1016/j.cell.2020.05.039. Epub 2020 Jun 23. Erratum in: Cell. 2020 Sep 17;182(6):1661-1662. doi: 10.1016/j.cell.2020.08.043. PMID: 32579974; PMCID: PMC7391009. |
| Schutz et al. | GSE218170 | Schütz S, Solé-Boldo L, Lucena-Porcel C, Hoffmann J, Brobeil A, Lonsdorf AS, Rodríguez-Paredes M, Lyko F. Functionally distinct cancer-associated fibroblast subpopulations establish a tumor promoting environment in squamous cell carcinoma. Nat Commun. 2023 Sep 5;14(1):5413. doi: 10.1038/s41467-023-41141-9. PMID: 37669956; PMCID: PMC10480447. |
| Zou et al. | GSE193304 | Zou DD, Sun YZ, Li XJ, Wu WJ, Xu D, He YT, Qi J, Tu Y, Tang Y, Tu YH, Wang XL, Li X, Lu FY, Huang L, Long H, He L, Li X. Single-cell sequencing highlights heterogeneity and malignant progression in actinic keratosis and cutaneous squamous cell carcinoma. Elife. 2023 Dec 15;12:e85270. doi: 10.7554/eLife.85270. PMID: 38099574; PMCID: PMC10783873. |

#If you use this atlas or method, please cite: *TODO (this work)*.

## License
#MIT (see `LICENSE`)  Source datasets keep their original licences/terms.
