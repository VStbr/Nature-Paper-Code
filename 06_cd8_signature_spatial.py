# %% [markdown]
# # 6. CD8 T cell signatures in space
#
# Uses the per-cell C2a / C2b / C2c scores of script 2, z-scored over all scored CD8 T cells
# of all conditions (one reference, so a value means the same in every section).
#
# * **Inside vs outside aggregates**: mean score of the CD8 T cells inside and outside
#   aggregates of each section, paired t-test across sections (infected conditions).
# * **Distance profile**: mean score per section in distance bins from the nearest aggregate
#   cell (bin 0 = inside an aggregate), with a per-section Spearman trend.
# * **Spatial map**: each CD8 T cell coloured by the mean score of its 20 nearest CD8 T cells
#   (itself included, neighbours within 150 um, at least 5), computed on the whole section and
#   shown for one region of S38355_Liver7.
#
# Source: `Figure4_h_to_q.ipynb` cell 38 (map), `CD8_Andreata_vs_C2_signatures.ipynb`
# cell 16 (distance profile). The inside/outside comparison is a paired t-test on the
# per-section means.

# %%
import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, ttest_1samp, ttest_rel

import config as cfg

mpl.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7})

SIGNATURES = {"C2a_Stem": "sig2_C2a", "C2b_Prolif": "sig2_C2b", "C2c_Effector": "sig2_C2c"}
MIN_CELLS = 15                                        # CD8 T cells per section and compartment / bin
BINS_UM = np.array([0, 25, 50, 100, 200, 400, 800])   # the last bin also holds cells beyond 800 um
MIN_AGG_CELLS = 10                                    # aggregate cells a section needs for a distance

MAP_SECTION = "S38355_Liver7"
MAP_ROI_WKT = os.path.join(cfg.BASE_DIR, "paper_figures", "ROI", f"{MAP_SECTION}_F4j.wkt")   # 1 mm square
POOL_K, POOL_MAX_UM, POOL_MIN = 20, 150.0, 5
MAP_PCT = (2, 99)                                     # colour limits, shared by the three signatures
PANEL_MM = 45
OUT = cfg.out_dir("cd8_signature_spatial")

# %% Scored CD8 T cells, joined to the master by centroid for aggregate membership and distance
obs, xy = cfg.read_obs()
sec = obs["section_id"].to_numpy()
inagg = cfg.in_aggregate(obs)

scored = sc.read_h5ad(cfg.CD8_SCORED, backed="r")
cd8 = scored.obs[["section_id", "Condition"] + list(SIGNATURES.values())].copy()
cd8_xy = np.asarray(scored.obsm["spatial"], dtype=float)
scored.file.close()
cd8["section_id"] = cd8["section_id"].astype(str)
cd8["Condition"] = cd8["Condition"].astype(str)

for name, col in SIGNATURES.items():                  # global z
    v = cd8[col].to_numpy(float)
    cd8[name] = (v - np.nanmean(v)) / np.nanstd(v)

inside = np.zeros(len(cd8), dtype=bool)
matched = np.zeros(len(cd8), dtype=bool)
dist = np.full(len(cd8), np.nan)
for s in np.unique(cd8["section_id"]):
    c = (cd8["section_id"] == s).to_numpy()
    m = np.where(sec == s)[0]
    d, i = cKDTree(xy[m]).query(cd8_xy[c], k=1)
    matched[c] = d <= cfg.MATCH_TOL_UM
    inside[c] = inagg[m[i]] & (d <= cfg.MATCH_TOL_UM)
    agg_xy = xy[m[inagg[m]]]
    if len(agg_xy) >= MIN_AGG_CELLS:
        dist[c] = cKDTree(agg_xy).query(cd8_xy[c], k=1)[0]
cd8["inside"], cd8["dist_agg_um"] = inside, dist
cd8 = cd8.assign(x=cd8_xy[:, 0], y=cd8_xy[:, 1])
print(f"{matched.sum():,} of {len(cd8):,} scored CD8 T cells found in the master; {inside.sum():,} inside aggregates")
cd8, cd8_xy = cd8[matched].copy(), cd8_xy[matched]
infected = cd8["Condition"].isin(cfg.INFECTED)

# %% Inside vs outside aggregates: paired t-test on per-section means
grp = cd8[infected].groupby(["section_id", "inside"])
means, n = grp[list(SIGNATURES)].mean(), grp.size()
keep = [s for s in means.index.get_level_values(0).unique()
        if n.get((s, True), 0) >= MIN_CELLS and n.get((s, False), 0) >= MIN_CELLS]
m_in = means.xs(True, level="inside").loc[keep]
m_out = means.xs(False, level="inside").loc[keep]

rows = []
for name in SIGNATURES:
    diff = m_in[name] - m_out[name]
    rows.append({"signature": name, "n_sections": len(diff), "mean_inside": m_in[name].mean(),
                 "mean_outside": m_out[name].mean(), "mean_difference": diff.mean(),
                 "sections_higher_inside": int((diff > 0).sum()),
                 "p_paired_t": ttest_rel(m_in[name], m_out[name]).pvalue})
inside_outside = pd.DataFrame(rows)
inside_outside["FDR"] = cfg.bh_fdr(inside_outside["p_paired_t"])
inside_outside.to_csv(f"{OUT}/inside_vs_outside_paired_t.csv", index=False)
(m_in.add_suffix("_inside").join(m_out.add_suffix("_outside"))
 .assign(Condition=cd8.groupby("section_id")["Condition"].first())
 .to_csv(f"{OUT}/inside_vs_outside_section_means.csv"))
print(inside_outside.round(4).to_string(index=False))

# %% Distance profile: bin 0 = inside an aggregate, then distance to the nearest aggregate cell
nb = len(BINS_UM)
bin_labels = ["inside"] + [f"{BINS_UM[k]}-{BINS_UM[k + 1]}" for k in range(nb - 2)] + [f">={BINS_UM[-2]}"]
dbin = np.where(cd8["inside"], 0, np.clip(np.digitize(cd8["dist_agg_um"], BINS_UM), 1, nb - 1)).astype(float)
dbin[~np.isfinite(cd8["dist_agg_um"]) & ~cd8["inside"]] = np.nan
cd8["dbin"] = dbin

grp = cd8[infected & np.isfinite(dbin)].groupby(["Condition", "section_id", "dbin"])
profile = grp[list(SIGNATURES)].mean()[grp.size() >= MIN_CELLS].reset_index()
profile.to_csv(f"{OUT}/distance_profile_section_means.csv", index=False)

rows = []
for name in SIGNATURES:
    rho = np.array([spearmanr(g["dbin"], g[name])[0] for _, g in profile.groupby("section_id")
                    if g["dbin"].nunique() >= 4])
    rho = rho[np.isfinite(rho)]
    rows.append({"signature": name, "n_sections": len(rho), "median_rho": np.median(rho),
                 "sections_declining": int((rho < 0).sum()), "p_t_vs_0": ttest_1samp(rho, 0).pvalue})
trend = pd.DataFrame(rows)
trend["FDR"] = cfg.bh_fdr(trend["p_t_vs_0"])
trend.to_csv(f"{OUT}/distance_profile_trend.csv", index=False)
print(trend.round(3).to_string(index=False))

fig, axes = plt.subplots(1, 3, figsize=(3 * PANEL_MM / 25.4, PANEL_MM / 25.4), sharex=True)
for ax, name in zip(axes, SIGNATURES):
    for cond in cfg.INFECTED:
        g = profile[profile["Condition"] == cond].groupby("dbin")[name].agg(["mean", "sem"])
        ax.errorbar(g.index, g["mean"], yerr=g["sem"], marker="o", ms=2.5, lw=1, capsize=1.5, label=cond)
    ax.axhline(0, color="0.5", lw=0.6, ls="--")
    ax.set_xticks(range(nb))
    ax.set_xticklabels(bin_labels, rotation=60, ha="right")
    ax.set_title(name.replace("_", " "))
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("score (z)\nmean ± s.e.m. of sections")
axes[0].legend(frameon=False, fontsize=5)
fig.supxlabel("distance to nearest aggregate cell (µm)", fontsize=7)
fig.tight_layout()
fig.savefig(f"{OUT}/distance_profile.pdf")

# %% Spatial map: score averaged over the 20 nearest CD8 T cells, whole section, then cropped
in_sec = (cd8["section_id"] == MAP_SECTION).to_numpy()
p_xy = cd8_xy[in_sec]
score = cd8.loc[in_sec, list(SIGNATURES)].to_numpy(float)

d, nn = cKDTree(p_xy).query(p_xy, k=min(POOL_K, len(p_xy)))
near = d <= POOL_MAX_UM
pooled = np.stack([np.nanmean(np.where(near, score[:, k][nn], np.nan), axis=1) for k in range(score.shape[1])], axis=1)
pooled[near.sum(axis=1) < POOL_MIN] = np.nan

if os.path.exists(MAP_ROI_WKT):
    from shapely import wkt
    with open(MAP_ROI_WKT) as fh:
        x0, y0, x1, y1 = wkt.loads(fh.read()).bounds
else:                                                 # no saved region: whole section
    x0, y0, x1, y1 = *p_xy.min(axis=0), *p_xy.max(axis=0)

m_sec = sec == MAP_SECTION
view = lambda p: (p[:, 0] >= x0) & (p[:, 0] <= x1) & (p[:, 1] >= y0) & (p[:, 1] <= y1)
bg = xy[m_sec][view(xy[m_sec])]
agg = xy[m_sec & inagg][view(xy[m_sec & inagg])]
show = view(p_xy) & np.isfinite(pooled).all(axis=1)
lo, hi = np.percentile(pooled[show], MAP_PCT)
cmap = LinearSegmentedColormap.from_list("magma_cut", plt.get_cmap("magma")(np.linspace(0.05, 0.97, 256)))
norm = Normalize(lo, hi)

fig, axes = plt.subplots(1, 3, figsize=(3 * PANEL_MM / 25.4 + 0.5, PANEL_MM / 25.4), layout="constrained")
dots = []                                             # (axis, collection, diameter in um)
for k, (ax, name) in enumerate(zip(axes, SIGNATURES)):
    dots.append((ax, ax.scatter(bg[:, 0], bg[:, 1], c="#E2E2E2", lw=0, rasterized=True), 8.0))
    dots.append((ax, ax.scatter(agg[:, 0], agg[:, 1], c="black", lw=0, alpha=0.9, rasterized=True), 8.0))
    o = np.where(show)[0]
    o = o[np.argsort(pooled[o, k])]                   # highest scores on top
    dots.append((ax, ax.scatter(p_xy[o, 0], p_xy[o, 1], c=pooled[o, k], cmap=cmap, norm=norm, alpha=0.85,
                                linewidths=0.25, edgecolors="#3A3A3A", rasterized=True), 16.0))
    ax.set(xlim=(x0, x1), ylim=(y1, y0), aspect="equal", xticks=[], yticks=[], title=name.replace("_", " "))
    ax.plot([x1 - 0.05 * (x1 - x0) - 200, x1 - 0.05 * (x1 - x0)], [y1 - 0.05 * (y1 - y0)] * 2, color="black", lw=1.5)
cb = fig.colorbar(ScalarMappable(norm, cmap), ax=list(axes), fraction=0.03, pad=0.01)
cb.set_label(f"score (z), mean of {POOL_K} nearest CD8 T cells")
cb.outline.set_visible(False)
fig.canvas.draw()
for ax, coll, diameter_um in dots:                    # dot diameters in tissue micrometres
    pt_per_um = ax.get_window_extent().width * 72.0 / fig.dpi / (x1 - x0)
    coll.set_sizes([(diameter_um * pt_per_um) ** 2])
fig.savefig(f"{OUT}/signature_map_{MAP_SECTION}.pdf", dpi=600)
print(f"{MAP_SECTION}: {int(show.sum()):,} CD8 T cells drawn; aggregate cells black; scale bar 200 µm")
