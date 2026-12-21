# Notes and open decisions
1. **RPCA reference samples.** Original code used positional indices `c(1,3,6,7,9,12,14,15,18,20,21,24,25,29,30,37,39)`.
   `config/samples.csv` translates them to names assuming list order Zou, Ji, Schutz, lab. Verify against the original object.
2. **Unpublished samples** (SYG_sc, CSCC_sc = s39/s40): excluded unless `include_unpublished: true`. Remove them from
   `samples.csv` before making the repo public if they must stay private.
3. **Clusters flagged in `config/atlas_celltypes.yaml`:** 9 = `remove?`, 16 = `multiplets`.
4. **Marker table:** resolve duplicate `TPSB2` / `CCR7` entries, balance markers per type.
5. **Scrublet** is now `workflow/08_doublets_scrublet.py`: exact batch matching (the original `str.contains` could mix samples),
   no hard-coded gene deletions, fixed seed. Results are only reported (`08b`), never used to filter. Decide a policy
   (e.g. remove predicted doublets in the `multiplets` cluster 16) after looking at `results/qc/doublet_rate_by_*.csv`.
6. **Seurat version.** Original mixed v4 and v5 syntax; pin versions and keep `sessionInfo()` outputs.
7. **Subset integrations** (`10_subset_integration.R`): the original epithelial run used a positional `reference = c(1,2,4,7,...)`
   that cannot be mapped to samples without the object; the new default uses the `is_reference` samples from `samples.csv`
   (set `use_reference_samples: false` in `config/subsets.yaml` to drop the reference). `k.weight` is capped by the smallest
   sample and samples under 50 cells are dropped (logged). Original per-condition code also ran CCA and `vars.to.regress` only
   sometimes; only the RPCA version is kept. Epithelial marker output uses `FindAllMarkers(only.pos = TRUE)`.
8. **Cluster quality** (`09`) replaces `sil_jacc.R`; its Jaccard loop compared disjoint clusters (always 0).
9. **Intentionally not ported:** `AK_cmd.R` (exploratory AK-only analysis, different QC), Zou ATAC/ArchR code (exploratory,
   syntax errors, not part of the RNA atlas), the fibroblast-atlas `read_h5ad` block in `epithelial_integration.R` (another project),
   `final_integration_mar24.R` (superseded), `clusters_markers_select.cmd`/`filtering.R` (older versions of the annotation scoring).
