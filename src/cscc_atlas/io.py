"""Shared loaders for the Seurat export written by workflow/05_export_from_seurat.R."""
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import yaml
from scipy.io import mmread


def load_config(path="config/atlas.yaml"):
    with open(path) as f:
        return yaml.safe_load(f)


def load_meta(export_dir):
    return pd.read_csv(Path(export_dir) / "metadata.csv", index_col=0)


def load_export(export_dir):
    """AnnData (cells x genes) with raw counts in X and layers['counts'] plus metadata in obs."""
    d = Path(export_dir)
    genes = [g for g in (d / "genes.txt").read_text().split("\n") if g]
    cells = [c for c in (d / "barcodes.txt").read_text().split("\n") if c]
    counts = mmread(d / "counts.mtx").tocsr().T.tocsr()          # R writes genes x cells
    if counts.shape != (len(cells), len(genes)):
        raise ValueError(f"matrix {counts.shape} does not match {len(cells)} cells x {len(genes)} genes")
    obs = load_meta(d).reindex(cells)
    adata = ad.AnnData(X=counts.astype(np.float32), obs=obs, var=pd.DataFrame(index=genes))
    adata.layers["counts"] = adata.X.copy()
    return adata


def load_embedding(path, obs_names):
    """Embedding CSV (cells x dims) reindexed to obs_names; fails loudly on missing cells."""
    emb = pd.read_csv(path, index_col=0)
    missing = set(obs_names) - set(emb.index)
    if missing:
        raise ValueError(f"{Path(path).name}: {len(missing)} cells missing, e.g. {sorted(missing)[:3]}")
    return emb.loc[list(obs_names)].to_numpy(dtype=np.float32)


def save_embedding(arr, obs_names, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(arr, index=list(obs_names)).to_csv(path)
