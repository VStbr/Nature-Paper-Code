# %% [markdown]
# # 7. CD8 T cell density in aggregates and structural cell types near aggregates
#
# * **CD8 T cell density inside vs outside aggregates.** Tissue area of a section is the area
#   of the 50 um tiles that contain at least one cell; aggregate area is the summed convex
#   hull of the cells of each aggregate. Densities (cells per mm2) are compared with a
#   paired t-test on log10 density across sections.
# * **Proximity of structural cell types to aggregates.** For every cell outside aggregates,
#   the distance to the nearest aggregate cell. For each structural cell type, AUC is the
#   probability that a cell of this type is closer than a cell drawn from all structural
#   cell types together (ties count one half); enrichment = 2 x AUC - 1 (-1 far, 0 no
#   preference, +1 close). One-sample t-test against 0 across sections, BH over cell types;
#   the same test with livers as replicates (two sections of one liver averaged) as a check.
#
# Source: `MousePrettierFigures.ipynb` (CD8 inside/outside aggregates, cell with
# `cd8_inside_outside_aggregates.csv`) and `Figure4_h_to_q.ipynb` cell 42.

# %%
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, cKDTree
from scipy.stats import kruskal, rankdata, ttest_1samp, ttest_rel, wilcoxon

import config as cfg

GRID_UM = 50                       # tile size for tissue area
MIN_CD8 = 20                       # CD8 T cells a section needs for the density comparison

STRUCTURAL = ["Fibroblast", "Lymphatic_Endo", "Hep_Periportal", "Hep_Mid", "Hep_Pericentral",
              "Arterial_Endo", "Cholangiocytes", "LSEC"]
MIN_TYPE_CELLS = 100               # cells of a type per section
MIN_AGG_CELLS = 50                 # aggregate cells per section
OUT = cfg.out_dir("aggregate_density_and_proximity")

obs, xy = cfg.read_obs()
sec = obs["section_id"].to_numpy()
cell_type = obs["cell_subtype"].to_numpy()
agg_id = obs["aggregate_id"].astype(str).to_numpy()
inagg = cfg.in_aggregate(obs)
cond_of = cfg.section_condition(obs)
sections = [s for s in sorted(pd.unique(sec)) if cond_of[s] in cfg.INFECTED]

# %% CD8 T cell density inside vs outside aggregates
rows = []
for s in sections:
    m = sec == s
    p, ids, ins, is_cd8 = xy[m], agg_id[m], inagg[m], cell_type[m] == "CD8_T"
    if is_cd8.sum() < MIN_CD8 or not ins.any():
        continue
    edges = [np.arange(p[:, k].min(), p[:, k].max() + GRID_UM, GRID_UM) for k in (0, 1)]
    occupied = np.histogram2d(p[:, 0], p[:, 1], bins=edges)[0] > 0
    tissue_mm2 = occupied.sum() * GRID_UM**2 / 1e6
    agg_mm2 = sum(ConvexHull(p[ids == a]).volume for a in np.unique(ids[ins])) / 1e6   # 2-D hull: volume = area
    n_in, n_out = int((is_cd8 & ins).sum()), int((is_cd8 & ~ins).sum())
    rows.append({"section": s, "condition": cond_of[s], "tissue_mm2": tissue_mm2, "aggregate_mm2": agg_mm2,
                 "aggregate_pct_of_tissue": 100 * agg_mm2 / tissue_mm2,
                 "cd8_inside": n_in, "cd8_outside": n_out, "pct_cd8_inside": 100 * n_in / is_cd8.sum(),
                 "density_inside": n_in / agg_mm2, "density_outside": n_out / (tissue_mm2 - agg_mm2)})
density = pd.DataFrame(rows)
density["fold_inside_vs_outside"] = density["density_inside"] / density["density_outside"]
density.to_csv(f"{OUT}/cd8_density_inside_vs_outside.csv", index=False)

ok = (density["density_inside"] > 0) & (density["density_outside"] > 0)
t = ttest_rel(np.log10(density.loc[ok, "density_inside"]), np.log10(density.loc[ok, "density_outside"]))
print(f"CD8 T cells per mm2, inside vs outside aggregates: median {density['fold_inside_vs_outside'].median():.1f}-fold "
      f"(range {density['fold_inside_vs_outside'].min():.1f}-{density['fold_inside_vs_outside'].max():.1f}), "
      f"higher inside in {(density['fold_inside_vs_outside'] > 1).sum()}/{len(density)} sections, "
      f"paired t on log10 density P = {t.pvalue:.2e} (n = {ok.sum()})")
print(f"aggregates cover {density['aggregate_pct_of_tissue'].median():.2f}% of the tissue and hold "
      f"{density['pct_cd8_inside'].median():.1f}% of the CD8 T cells (medians)")

# %% Proximity of structural cell types to aggregates
rows = []
for s in sections:
    m = sec == s
    p, ct, ins = xy[m], cell_type[m], inagg[m]
    if ins.sum() < MIN_AGG_CELLS:
        continue
    d = cKDTree(p[ins]).query(p, k=1)[0]
    structural = np.isin(ct, STRUCTURAL) & ~ins          # aggregate cells are not scored
    d_ref = d[structural]
    for t_ in STRUCTURAL:
        sel = structural & (ct == t_)
        if sel.sum() < MIN_TYPE_CELLS:
            continue
        d_t = d[sel]
        n1, n2 = len(d_t), len(d_ref)
        ranks = rankdata(np.concatenate([d_t, d_ref]))
        u = ranks[:n1].sum() - n1 * (n1 + 1) / 2          # pairs in which the type is farther
        auc = 1 - u / (n1 * n2)
        rows.append({"section": s, "liver": cfg.liver_of(s), "condition": cond_of[s], "cell_type": t_,
                     "n_cells": n1, "auc": auc, "enrichment": 2 * auc - 1,
                     "median_distance_um": np.median(d_t), "reference_median_um": np.median(d_ref)})
proximity = pd.DataFrame(rows)
proximity.to_csv(f"{OUT}/structural_proximity_per_section.csv", index=False)


def test_vs_zero(df, unit):
    out = []
    for t_, g in df.groupby("cell_type", sort=False):
        v = g["enrichment"].to_numpy(float)
        out.append({"replicate": unit, "cell_type": t_, "n": len(v), "mean_enrichment": v.mean(),
                    "sem": v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan,
                    "same_sign": int((np.sign(v) == np.sign(v.mean())).sum()),
                    "p_t": ttest_1samp(v, 0).pvalue if len(v) >= 3 else np.nan,
                    "p_wilcoxon": wilcoxon(v).pvalue if len(v) >= 6 else np.nan})
    out = pd.DataFrame(out)
    out["FDR_t"] = cfg.bh_fdr(out["p_t"])
    return out.sort_values("mean_enrichment", ascending=False)


by_liver = proximity.groupby(["liver", "cell_type"], as_index=False, sort=False)["enrichment"].mean()
stats_table = pd.concat([test_vs_zero(proximity, "section"), test_vs_zero(by_liver, "liver")], ignore_index=True)
stats_table.to_csv(f"{OUT}/structural_proximity_tests.csv", index=False)
print(stats_table.round(4).to_string(index=False))

# does the enrichment differ between conditions?
rows = []
for t_, g in proximity.groupby("cell_type", sort=False):
    groups = [x["enrichment"].to_numpy() for _, x in g.groupby("condition")]
    rows.append({"cell_type": t_, **g.groupby("condition")["enrichment"].mean().add_prefix("mean_").to_dict(),
                 "p_kruskal": kruskal(*groups).pvalue if len(groups) > 1 and all(len(x) > 1 for x in groups) else np.nan})
by_condition = pd.DataFrame(rows)
by_condition["FDR"] = cfg.bh_fdr(by_condition["p_kruskal"])
by_condition.to_csv(f"{OUT}/structural_proximity_by_condition.csv", index=False)
