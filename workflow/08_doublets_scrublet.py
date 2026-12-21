#!/usr/bin/env python3
"""Scrublet doublet scores per batch (patient_id2) on the exported raw counts.
Replaces the Python block pasted into final_integration_lab.R. Fixes: batches are matched EXACTLY (the original used
str.contains, which can pull cells from other samples), duplicated gene names no longer deleted by hard-coded row index
(Scrublet does not need gene names), seed is fixed, tiny batches are skipped. Cells are NOT removed here.
Usage: python workflow/08_doublets_scrublet.py   -> <export>/doublets.csv"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def score_batches(counts, batches, p, seed=1):
    """counts: cells x genes sparse raw counts; batches: array of batch labels. Returns DataFrame (one row per cell)."""
    import scrublet as scr
    batches = np.asarray(batches); out = pd.DataFrame(index=range(len(batches)), columns=["doublet_score", "predicted_doublet", "threshold"], dtype=float)
    out["predicted_doublet"] = np.nan
    for b in pd.unique(batches):
        idx = np.where(batches == b)[0]                      # exact match, no substring/regex
        if len(idx) < p["min_cells_per_batch"]:
            print(f"skip {b}: {len(idx)} cells"); continue
        scrub = scr.Scrublet(counts[idx], random_state=seed)
        scores, pred = scrub.scrub_doublets(min_counts=p["min_counts"], min_cells=p["min_cells"],
                                            min_gene_variability_pctl=p["min_gene_variability_pctl"],
                                            n_prin_comps=p["n_prin_comps"], verbose=False)
        thr = getattr(scrub, "threshold_", None)
        if pred is None or thr is None or thr > p["threshold_cap"]:       # automatic threshold failed or too high
            thr = p["threshold_override"]; pred = scrub.call_doublets(threshold=thr, verbose=False)
        out.loc[idx, "doublet_score"] = scores; out.loc[idx, "predicted_doublet"] = np.asarray(pred, dtype=float)
        out.loc[idx, "threshold"] = thr
        print(f"{b}: {len(idx)} cells, threshold {thr:.2f}, {int(np.sum(pred))} doublets ({np.mean(pred):.1%})")
    return out


if __name__ == "__main__":
    from cscc_atlas.io import load_config, load_export
    cfg = load_config(); exp = Path(cfg["export"]["dir"]); bk = cfg["batch_key"]
    adata = load_export(exp)
    res = score_batches(adata.layers["counts"], adata.obs[bk].values, cfg["scrublet"], cfg["integration"]["seed"])
    res.index = adata.obs_names; res.insert(0, "batch", adata.obs[bk].values)
    res["predicted_doublet"] = res["predicted_doublet"].map({1.0: True, 0.0: False})
    res.to_csv(exp / "doublets.csv"); print("wrote", exp / "doublets.csv")
