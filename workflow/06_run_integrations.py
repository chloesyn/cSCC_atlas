#!/usr/bin/env python3
"""Run Harmony and scVI (plus the unintegrated PCA baseline) on the exported atlas.
FastMNN and RPCA embeddings come from R (05_export_from_seurat.R).
Usage: python workflow/06_run_integrations.py [--methods unintegrated harmony scvi]
Fixes vs integration_comparison.py: HVGs are selected with seurat_v3 on raw counts (the original ran it
after log-normalisation); the 'FastMNN' there was scanpy's old mnn_correct, not batchelor::fastMNN."""
import argparse, sys
from pathlib import Path
import numpy as np
import scanpy as sc
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cscc_atlas.io import load_config, load_export, save_embedding

p = argparse.ArgumentParser()
p.add_argument("--config", default="config/atlas.yaml")
p.add_argument("--methods", nargs="+", default=["unintegrated", "harmony", "scvi"])
a = p.parse_args()
cfg = load_config(a.config); bk = cfg["batch_key"]; bm = cfg["benchmark"]; seed = cfg["integration"]["seed"]
out = Path(cfg["export"]["dir"]) / "embeddings"; np.random.seed(seed)

adata = load_export(cfg["export"]["dir"])
sc.pp.highly_variable_genes(adata, flavor="seurat_v3", layer="counts", n_top_genes=bm["n_hvg"], batch_key=bk, subset=False)
hvg = adata[:, adata.var.highly_variable].copy()
print(f"{adata.n_obs} cells, {adata.n_vars} genes, {hvg.n_vars} HVGs, {adata.obs[bk].nunique()} batches")

pca_in = hvg.copy(); sc.pp.normalize_total(pca_in, target_sum=1e4); sc.pp.log1p(pca_in)
sc.pp.scale(pca_in, max_value=10); sc.pp.pca(pca_in, n_comps=bm["n_pcs"], random_state=seed)
X_pca = pca_in.obsm["X_pca"]
if "unintegrated" in a.methods:
    save_embedding(X_pca, adata.obs_names, out / "unintegrated.csv")

if "harmony" in a.methods:
    import harmonypy as hm
    Z = np.asarray(hm.run_harmony(X_pca, adata.obs[[bk]], bk, random_state=seed).Z_corr)
    if Z.shape == (X_pca.shape[1], adata.n_obs): Z = Z.T          # harmonypy versions differ in orientation
    assert Z.shape == X_pca.shape, Z.shape
    save_embedding(Z, adata.obs_names, out / "harmony.csv")

if "scvi" in a.methods:
    import scvi
    scvi.settings.seed = seed; s = bm["scvi"]
    scvi.model.SCVI.setup_anndata(hvg, layer="counts", batch_key=bk)
    model = scvi.model.SCVI(hvg, n_layers=s["n_layers"], n_latent=s["n_latent"], gene_likelihood="nb")
    model.train(max_epochs=s["max_epochs"], early_stopping=True)
    save_embedding(model.get_latent_representation(), adata.obs_names, out / "scvi.csv")
print("done:", sorted(x.name for x in out.glob("*.csv")))
