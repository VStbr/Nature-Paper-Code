# %% [markdown]
# # 1. Lymphoid aggregate detection
#
# For every cell, the fraction of adaptive immune cells among the annotated cells within
# 50 um is computed. Cells whose neighbourhood exceeds 0.35 (with at least five annotated
# neighbours) are clustered with DBSCAN (eps 40 um, min_samples 10); clusters of at least
# 20 cells are lymphoid aggregates. Every cell of such a cluster, whatever its type,
# receives the aggregate identifier.
#
# Source: `lymphoid_aggregate_detection.ipynb`, cells 65-66.
#
# Expected result on the master object: 295 aggregates, 70,151 cells inside.

# %%
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.spatial import cKDTree
from sklearn.cluster import DBSCAN

import config as cfg

NEIGHBOR_RADIUS = 50.0     # um
ADAPTIVE_FRAC_MIN = 0.35   # strictly greater than
MIN_ANNOTATED_NB = 5       # annotated cells required within the radius (the cell itself counts)
DBSCAN_EPS = 40.0          # um
DBSCAN_MIN_SAMPLES = 10
MIN_CELLS_AGG = 20
ADAPTIVE = ["DC", "CD8_T", "CD4_T", "B_cell", "Plasma", "pDC"]

WRITE_TO_MASTER = False    # True overwrites in_aggregate / aggregate_id in the master h5ad
OUT = cfg.out_dir("aggregates")


# %%
def detect_aggregates(xy, cell_type):
    """Aggregate index per cell of one section (0 = not in an aggregate)."""
    is_adaptive = np.isin(cell_type, ADAPTIVE)
    is_annotated = ~np.isin(cell_type, cfg.NOT_ANNOTATED)

    neighbours = cKDTree(xy).query_ball_point(xy, NEIGHBOR_RADIUS)
    n_annot = np.array([is_annotated[i].sum() for i in neighbours])
    n_adapt = np.array([(is_adaptive[i] & is_annotated[i]).sum() for i in neighbours])
    frac = np.divide(n_adapt, n_annot, out=np.zeros(len(xy)), where=n_annot > 0)
    seed = (frac > ADAPTIVE_FRAC_MIN) & (n_annot >= MIN_ANNOTATED_NB)

    agg = np.zeros(len(xy), dtype=int)
    if seed.sum() >= MIN_CELLS_AGG:
        labels = DBSCAN(eps=DBSCAN_EPS, min_samples=DBSCAN_MIN_SAMPLES).fit_predict(xy[seed])
        keep = [c for c in np.unique(labels) if c != -1 and (labels == c).sum() >= MIN_CELLS_AGG]
        renumber = {c: i + 1 for i, c in enumerate(keep)}
        agg[seed] = [renumber.get(c, 0) for c in labels]
    return agg


# %%
obs, xy = cfg.read_obs()
aggregate_id = np.full(len(obs), "none", dtype=object)
summary = []
for sid in pd.unique(obs["section_id"]):
    m = (obs["section_id"] == sid).to_numpy()
    agg = detect_aggregates(xy[m], obs.loc[m, "cell_subtype"].to_numpy())
    aggregate_id[m] = np.where(agg > 0, [f"{sid}_agg{a}" for a in agg], "none")
    summary.append({"section_id": sid, "Condition": obs.loc[m, "Condition"].iloc[0],
                    "n_aggregates": int(agg.max()), "cells_in_aggregates": int((agg > 0).sum()),
                    "total_cells": int(m.sum())})

summary = pd.DataFrame(summary)
summary.to_csv(f"{OUT}/aggregates_per_section.csv", index=False)
print(summary.to_string(index=False))
print(f"\n{summary.n_aggregates.sum()} aggregates, {summary.cells_in_aggregates.sum():,} cells inside")

# %% Agreement with the labels already stored in the master
if "aggregate_id" in obs:
    same = (obs["aggregate_id"].astype(str).to_numpy() == aggregate_id).mean()
    print(f"identical to stored aggregate_id for {100 * same:.3f} % of cells")

# %% Per-aggregate table (size and composition), for the supplementary table
tab = pd.DataFrame({"aggregate_id": aggregate_id, "section_id": obs["section_id"].to_numpy(),
                    "Condition": obs["Condition"].to_numpy(),
                    "cell_subtype": obs["cell_subtype"].to_numpy()})
tab = tab[tab.aggregate_id != "none"]
per_agg = (tab.groupby(["aggregate_id", "section_id", "Condition"]).size().rename("n_cells").reset_index()
           .merge(pd.crosstab(tab.aggregate_id, tab.cell_subtype).reset_index(), on="aggregate_id"))
per_agg.to_csv(f"{OUT}/aggregate_composition.csv", index=False)

# %% Optional: store the labels in the master object
if WRITE_TO_MASTER:
    ad = sc.read_h5ad(cfg.MASTER)
    ad.obs["aggregate_id"] = pd.Categorical(aggregate_id)
    ad.obs["in_aggregate"] = pd.Categorical((aggregate_id != "none").astype(str))
    ad.write_h5ad(cfg.MASTER)
