#!/usr/bin/env python3
"""scib-metrics benchmark of all embeddings found in <export>/embeddings/*.csv.
Usage: python workflow/07_scib_benchmark.py [--label_key celltype_0]
Default label is celltype_0 (per-sample annotation made before integration), NOT the RPCA-cluster labels,
which would favour RPCA."""
import argparse, sys
from pathlib import Path
import numpy as np
import anndata as ad
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cscc_atlas.io import load_config, load_meta, load_embedding
from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection

p = argparse.ArgumentParser()
p.add_argument("--config", default="config/atlas.yaml"); p.add_argument("--label_key"); p.add_argument("--n_jobs", type=int, default=-1)
a = p.parse_args(); cfg = load_config(a.config); bk = cfg["batch_key"]; bm = cfg["benchmark"]
label_key = a.label_key or bm["label_key"]; exp = Path(cfg["export"]["dir"]); out = Path(cfg["output_dir"]) / "benchmark"; out.mkdir(parents=True, exist_ok=True)

obs = load_meta(exp).dropna(subset=[bk, label_key])
if bm.get("subsample_cells") and len(obs) > bm["subsample_cells"]:       # stratified by batch
    frac = bm["subsample_cells"] / len(obs)
    obs = obs.groupby(bk, group_keys=False).sample(frac=frac, random_state=cfg["integration"]["seed"])
embs = {f.stem: f for f in sorted((exp / "embeddings").glob("*.csv"))}
assert "unintegrated" in embs, "run workflow/06_run_integrations.py first (needs the unintegrated baseline)"
adata = ad.AnnData(X=np.zeros((len(obs), 1), dtype=np.float32), obs=obs)   # scib-metrics only needs obs + obsm
for name, f in embs.items():
    adata.obsm[name] = load_embedding(f, adata.obs_names)
print(f"{adata.n_obs} cells | methods: {list(embs)} | label: {label_key} ({adata.obs[label_key].nunique()} types) | batches: {adata.obs[bk].nunique()}")

b = Benchmarker(adata, batch_key=bk, label_key=label_key, embedding_obsm_keys=list(embs),
                bio_conservation_metrics=BioConservation(), batch_correction_metrics=BatchCorrection(),
                pre_integrated_embedding_obsm_key="unintegrated", n_jobs=a.n_jobs)
b.prepare(); b.benchmark()
df = b.get_results(min_max_scale=True); print(df.to_string())
df.to_csv(out / f"scib_metrics_{label_key}.csv")
b.plot_results_table(min_max_scale=True, show=False, save_dir=str(out))
