"""Shared paths, constants and helpers for the mouse Xenium analysis scripts.

Every script in this folder starts from the annotated master AnnData
(`MouseXenium_harmony_integrated.h5ad`): 1,402,791 cells x 5,006 genes,
16 sections from 10 livers on 2 slides, ProSeg segmentation, with

    obs['section_id']    e.g. 'S38355_Liver7'  (slide + liver)
    obs['Condition']     Uninfected | Uninfected_PolyIC_x3 | Chronic_HBV | PolyIC_x3 | PolyIC_x10
    obs['cell_subtype']  final cell-type label (23 labels)
    obsm['spatial']      cell centroids in micrometres (per-section frame)
    layers['counts']     raw ProSeg counts

Loading, QC, integration and annotation that produce this object are not part
of this folder.
"""
import gc
import os
import re
import zlib

import numpy as np
import scanpy as sc

# --------------------------------------------------------------------------
# Paths (edit these three lines for another machine)
# --------------------------------------------------------------------------
BASE_DIR = r"D:\Maus Xenium Analysis twozero\Maus Xenium SecondRoundofProseg"
MASTER = os.path.join(BASE_DIR, "MouseXenium_harmony_integrated.h5ad")
# Seurat FindMarkers tables of the scRNA-seq CD8 clusters; sheets C2a / C2b / C2c,
# columns gene, logFC, p_val_adj.
SIGNATURE_XLSX = r"C:\Users\Mitarbeiter\Downloads\C2a_C2b_C2c_chronicHBVpolyIC_DEGs.xlsx"

CD8_SUBSET = os.path.join(BASE_DIR, "lymphoid_subclustering", "CD8_subclustered.h5ad")
CD8_SCORED = os.path.join(BASE_DIR, "cd8_signature_scoring", "CD8_scRNA_scored.h5ad")
HBCORE_DIR = os.path.join(BASE_DIR, "hbcore")           # HBcore_<section>.csv, IHC calls
OUT_DIR = os.path.join(BASE_DIR, "manuscript_code_output")

# --------------------------------------------------------------------------
# Design
# --------------------------------------------------------------------------
# Two livers per group: Liver1,2 Uninfected; Liver9,10 Uninfected_PolyIC_x3; Liver3,4 Chronic_HBV;
# Liver5,6 PolyIC_x3; Liver7,8 PolyIC_x10. 'PolyIC_x3' and 'PolyIC_x10' are chronic HBV carriers
# treated with 3 or 10 doses of poly(I:C). Livers 3-8 are on both slides (two sections each).
CONDITIONS = ["Uninfected", "Uninfected_PolyIC_x3", "Chronic_HBV", "PolyIC_x3", "PolyIC_x10"]
INFECTED = ["Chronic_HBV", "PolyIC_x3", "PolyIC_x10"]   # the conditions that form aggregates
TARGET_SUM = 1285          # depth normalisation target used throughout the project
NOT_ANNOTATED = ["Unresolved"]
HIDE_IN_DISPLAY = ["Unresolved", "Myeloid_lowcount", "Proliferating"]
STATE_NAMES = {"C2a": "C2a_Stem", "C2b": "C2b_Prolif", "C2c": "C2c_Effector"}
MATCH_TOL_UM = 3.0         # tolerance for joining objects by cell centroid


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------
def out_dir(name):
    """Create and return an output sub-folder."""
    p = os.path.join(OUT_DIR, name)
    os.makedirs(p, exist_ok=True)
    return p


def read_obs():
    """obs table and coordinates of all cells, without loading expression."""
    ad = sc.read_h5ad(MASTER, backed="r")
    obs = ad.obs.copy()
    xy = np.asarray(ad.obsm["spatial"], dtype=float)
    ad.file.close()
    for c in ["section_id", "Condition", "cell_subtype"]:
        obs[c] = obs[c].astype(str)
    return obs, xy


def load_cells(mask, lognorm=True):
    """Load the cells selected by a boolean mask over the master, with raw counts in X
    (and log-normalised to TARGET_SUM if `lognorm`)."""
    ad = sc.read_h5ad(MASTER, backed="r")
    sub = ad[np.asarray(mask)].to_memory()
    ad.file.close()
    gc.collect()
    sub.X = sub.layers["counts"].copy()
    sub.uns.pop("log1p", None)
    sub.obsm["spatial"] = np.asarray(sub.obsm["spatial"], dtype=float)
    if lognorm:
        sc.pp.normalize_total(sub, target_sum=TARGET_SUM)
        sc.pp.log1p(sub)
    return sub


def in_aggregate(obs):
    """Boolean aggregate membership. The column is stored as the strings 'True'/'False'."""
    col = obs["in_aggregate"]
    if col.dtype == bool:
        return col.to_numpy()
    return col.astype(str).str.lower().isin(["true", "1"]).to_numpy()


def liver_of(section_id):
    """'S38355_Liver7' -> 'Liver7'. Livers 3-8 were sectioned onto both slides."""
    return re.sub(r"^S\d+_", "", section_id)


def section_condition(obs):
    """dict section_id -> Condition."""
    return obs.groupby("section_id")["Condition"].first().to_dict()


def stable_seed(text):
    """Seed that is identical in every Python session (unlike the built-in hash())."""
    return zlib.crc32(text.encode("utf-8")) % (2**31)


def bh_fdr(p):
    """Benjamini-Hochberg adjusted p-values; NaN stays NaN and is not counted as a test."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if ok.sum():
        v = p[ok]
        order = np.argsort(v)
        ranked = v[order] * len(v) / np.arange(1, len(v) + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        adj = np.empty_like(v)
        adj[order] = np.minimum(ranked, 1.0)
        q[ok] = adj
    return q


def cd8_states_by_coordinate(obs, xy):
    """State of every master cell ('C2a_Stem' / 'C2b_Prolif' / 'C2c_Effector', else '').

    The scored CD8 object and the master do not share cell names, so cells are joined
    per section on their centroid (nearest neighbour within MATCH_TOL_UM)."""
    from scipy.spatial import cKDTree

    cd8 = sc.read_h5ad(CD8_SCORED, backed="r")
    c_obs = cd8.obs[["section_id", "scRNA_state2_named"]].astype(str)
    c_xy = np.asarray(cd8.obsm["spatial"], dtype=float)
    cd8.file.close()

    state = np.full(len(obs), "", dtype=object)
    sec = obs["section_id"].to_numpy()
    is_cd8 = (obs["cell_subtype"] == "CD8_T").to_numpy()
    for s in np.unique(c_obs["section_id"]):
        src = (c_obs["section_id"] == s).to_numpy()
        dst = np.where((sec == s) & is_cd8)[0]
        if not src.sum() or not len(dst):
            continue
        d, i = cKDTree(c_xy[src]).query(xy[dst], k=1)
        ok = d <= MATCH_TOL_UM
        state[dst[ok]] = c_obs["scRNA_state2_named"].to_numpy()[src][i[ok]]
    return state
