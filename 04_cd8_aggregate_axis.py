# %% [markdown]
# # 4. CD8 T cell gene expression along the aggregate axis
#
# * **Distance axis.** Every CD8 T cell of the chronic HBV and poly(I:C) sections gets its
#   distance to the nearest aggregate cell (aggregate-resident cells: 0). Cells are binned
#   at 0-25, 25-50, 50-100, 100-200, 200-400 and >= 400 um, pseudo-bulked per section and
#   bin, and the nearest bin is compared with the farthest by a paired t-test across
#   sections (Benjamini-Hochberg FDR).
# * **Continuum heatmap.** CD8 T cells are pooled into quantile-spaced distance columns;
#   gene-wise z-scores across columns are smoothed, and genes are ordered by the position
#   of their maximum. Sorting by maximum produces a diagonal by construction, so the
#   heatmap is a display of where each gene peaks, not a test.
# * **Aggregate-to-infection axis.** t = d_agg / (d_agg + d_inf), where d_inf is the
#   distance to the nearest HBcAg-positive hepatocyte; cells with d_agg + d_inf <= 600 um.
#
# Source: `MousePrettierFigures.ipynb`, cells 32, 56, 57 and 39.

# %%
import glob
import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

import config as cfg

mpl.rcParams["pdf.fonttype"] = 42
OUT = cfg.out_dir("aggregate_axis")

BINS = np.array([0, 25, 50, 100, 200, 400, 800])   # um; the last bin also holds cells beyond 800
MIN_AGG_CELLS = 10         # aggregate cells a section needs to define the axis
MIN_CELLS_BIN = 15         # CD8 T cells per section and bin
MIN_DETECT = 0.01          # gene detected in >= 1 % of CD8 T cells on the axis
FDR_MAX, LFC_MIN = 0.05, 0.25

N_COLUMNS = 35            # quantile-spaced distance columns of the continuum heatmap
CAP_UM = 800               # quantiles are taken within this distance
MIN_CELLS_COLUMN = 10
SMOOTH_SIGMA = 1.5         # Gaussian smoothing along the axis, in columns
N_ROW_GROUPS = 120         # genes are averaged in this many equal-sized groups for display

T_GROUPS = {"PolyICx3": ["S38355_Liver5", "S38367_Liver5", "S38355_Liver6", "S38367_Liver6"],
            "PolyICx10": ["S38355_Liver7", "S38367_Liver7", "S38355_Liver8", "S38367_Liver8"]}
MIN_INFECTED_HEP = 50      # infected hepatocytes a section needs
MAX_SPAN_UM = 600          # keep CD8 T cells with d_agg + d_inf below this
N_T_BINS = 25
MIN_CELLS_T_BIN = 8
N_ROW_GROUPS_T = 100

# %% Distance of every cell to the nearest aggregate cell of its section
obs, xy = cfg.read_obs()
sec = obs["section_id"].to_numpy()
agg_cell = (obs["aggregate_id"].astype(str) != "none").to_numpy()
infected = obs["Condition"].isin(cfg.INFECTED).to_numpy()
cond_of = cfg.section_condition(obs)

d_agg = np.full(len(obs), np.nan)
for s in np.unique(sec[infected]):
    m = sec == s
    if (m & agg_cell).sum() >= MIN_AGG_CELLS:
        d_agg[m] = cKDTree(xy[m & agg_cell]).query(xy[m], k=1)[0]

is_cd8 = (obs["cell_subtype"] == "CD8_T").to_numpy()
on_axis = is_cd8 & np.isfinite(d_agg)
print(f"CD8 T cells on the axis: {on_axis.sum():,} ({(on_axis & agg_cell).sum():,} aggregate-resident)")

# %% Raw counts of the CD8 T cells on the axis
cd8 = cfg.load_cells(on_axis, lognorm=False)
C = cd8.X.tocsr()
genes = cd8.var_names.astype(str).to_numpy()
c_sec = sec[on_axis]
c_dist = d_agg[on_axis]
detected = np.asarray((C > 0).mean(axis=0)).ravel() >= MIN_DETECT


def log_cpm(counts_matrix):
    """log2(CPM + 1) of pseudo-bulk rows."""
    tot = counts_matrix.sum(axis=1, keepdims=True)
    return np.log2(counts_matrix / np.maximum(tot, 1) * 1e6 + 1)


def pseudobulk(mask):
    return np.asarray(C[mask].sum(axis=0)).ravel()


# %% [markdown]
# ## 4a. Distance bins: nearest vs farthest bin, section as replicate

# %%
n_bins = len(BINS) - 1
c_bin = np.clip(np.digitize(c_dist, BINS) - 1, 0, n_bins - 1)
bin_label = [f"{BINS[i]}-{BINS[i + 1]}" for i in range(n_bins - 1)] + [f">={BINS[-2]}"]
print(pd.crosstab(c_sec, pd.Categorical.from_codes(c_bin, bin_label)).to_string())

rows, meta = [], []
for s in np.unique(c_sec):
    for b in range(n_bins):
        m = (c_sec == s) & (c_bin == b)
        if m.sum() >= MIN_CELLS_BIN:
            rows.append(pseudobulk(m))
            meta.append({"section_id": s, "Condition": cond_of[s], "bin": b, "n_cells": int(m.sum())})
meta = pd.DataFrame(meta)
lcpm = log_cpm(np.vstack(rows))[:, detected]
g_names = genes[detected]

complete = [s for s in meta.section_id.unique()
            if {0, n_bins - 1} <= set(meta.loc[meta.section_id == s, "bin"])]
near = lcpm[[meta.index[(meta.section_id == s) & (meta.bin == 0)][0] for s in complete]]
far = lcpm[[meta.index[(meta.section_id == s) & (meta.bin == n_bins - 1)][0] for s in complete]]
lfc = (near - far).mean(axis=0)
p = stats.ttest_rel(near, far, axis=0).pvalue
rho = np.array([stats.spearmanr(meta.bin.to_numpy(), lcpm[:, j]).statistic for j in range(lcpm.shape[1])])

deg = pd.DataFrame({"gene": g_names, "log2FC_near_vs_far": lfc, "spearman_rho_bins": rho, "p": p,
                    "fdr": cfg.bh_fdr(p),
                    "sections_same_direction": (np.sign(near - far) == np.sign(lfc)).mean(axis=0)})
deg = deg.sort_values("fdr")
deg.to_csv(f"{OUT}/CD8_aggregate_axis_DEG.csv", index=False)
meta.to_csv(f"{OUT}/CD8_aggregate_axis_pseudobulk_meta.csv", index=False)
sig = deg[(deg.fdr < FDR_MAX) & (deg.log2FC_near_vs_far.abs() > LFC_MIN)]
print(f"\n{len(g_names):,} genes tested, {len(complete)} sections with both end bins, "
      f"{len(sig)} significant ({(sig.log2FC_near_vs_far > 0).sum()} higher near aggregates)")


# %% [markdown]
# ## 4b. Continuum heatmap along the distance axis

# %%
def continuum(values, use, n_columns, min_cells, cap=None):
    """Pool cells into quantile columns of `values`; return gene-wise smoothed z (genes sorted by
    the column of their maximum), the gene names, the column centres and the peak column."""
    v = values[use]
    edges = np.unique(np.quantile(v[v <= cap] if cap else v, np.linspace(0, 1, n_columns + 1)))
    if cap:
        edges = np.append(edges, np.inf)             # the last column absorbs cells beyond the cap
    col = np.clip(np.digitize(values, edges) - 1, 0, len(edges) - 2)
    keep = [b for b in range(len(edges) - 1) if (use & (col == b)).sum() >= min_cells]
    centre = np.array([np.median(values[use & (col == b)]) for b in keep])
    det = np.asarray((C[use] > 0).mean(axis=0)).ravel() >= MIN_DETECT
    L = log_cpm(np.vstack([pseudobulk(use & (col == b)) for b in keep]))[:, det].T
    Z = (L - L.mean(1, keepdims=True)) / (L.std(1, keepdims=True) + 1e-9)
    Z = gaussian_filter1d(Z, SMOOTH_SIGMA, axis=1, mode="nearest")
    order = np.argsort(np.argmax(Z, axis=1), kind="stable")
    return Z[order], genes[det][order], centre, np.argmax(Z[order], axis=1)


def draw_continuum(Z, centre, n_groups, xlabel, path, fmt="{:.0f}"):
    grp = np.minimum((np.arange(len(Z)) / len(Z) * n_groups).astype(int), n_groups - 1)
    Zg = np.vstack([Z[grp == g].mean(0) for g in range(n_groups)])
    fig, ax = plt.subplots(figsize=(3.2, 3.2))
    im = ax.imshow(Zg, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2, interpolation="bilinear",
                   rasterized=True)
    ticks = np.linspace(0, len(centre) - 1, 6).astype(int)
    ax.set_xticks(ticks)
    ax.set_xticklabels([fmt.format(centre[i]) for i in ticks], fontsize=6)
    ax.set_yticks([])
    ax.set_xlabel(xlabel)
    fig.colorbar(im, ax=ax, fraction=0.04, label="z-score")
    fig.savefig(path, dpi=600, bbox_inches="tight")


all_cells = np.ones(len(c_dist), dtype=bool)
Z, z_genes, centre, peak = continuum(c_dist, all_cells, N_COLUMNS, MIN_CELLS_COLUMN, cap=CAP_UM)
pd.DataFrame({"gene": z_genes, "peak_um": centre[peak]}).to_csv(
    f"{OUT}/CD8_aggregate_axis_gene_peak_position.csv", index=False)
draw_continuum(Z, centre, N_ROW_GROUPS, "distance to aggregate (um, quantile-spaced)",
               os.path.join(OUT, "CD8_aggregate_axis_continuum.pdf"))

# %% [markdown]
# ## 4c. Aggregate-to-infected-hepatocyte axis (poly(I:C) x3 and x10)

# %%
infected_xy = {}
for f in sorted(glob.glob(os.path.join(cfg.HBCORE_DIR, "HBcore_*.csv"))):
    q = pd.read_csv(f)
    if "infected" not in q or "section" not in q:
        continue
    pts = q.loc[q["infected"].astype(str) == "infected", ["x", "y"]].to_numpy(float)
    if len(pts) >= MIN_INFECTED_HEP:
        infected_xy[str(q["section"].iloc[0])] = pts

for tag, sections in T_GROUPS.items():
    t_all = np.full(len(obs), np.nan)
    span = np.full(len(obs), np.nan)
    for s in sections:
        m = sec == s
        if s in infected_xy and np.isfinite(d_agg[m]).any():
            d_inf = cKDTree(infected_xy[s]).query(xy[m], k=1)[0]
            t_all[m] = d_agg[m] / (d_agg[m] + d_inf + 1e-9)
            span[m] = d_agg[m] + d_inf
    c_t = t_all[on_axis]
    use = np.isfinite(c_t) & (span[on_axis] <= MAX_SPAN_UM)
    print(f"{tag}: {use.sum():,} CD8 T cells on the axis, median t {np.median(c_t[use]):.2f}")
    if use.sum() < N_T_BINS * MIN_CELLS_T_BIN:
        continue

    Z, z_genes, centre, peak = continuum(c_t, use, N_T_BINS, MIN_CELLS_T_BIN)
    pd.DataFrame({"gene": z_genes, "peak_t": centre[peak]}).to_csv(
        f"{OUT}/CD8_t_axis_gene_peak_{tag}.csv", index=False)
    draw_continuum(Z, centre, N_ROW_GROUPS_T, "t  (0 = aggregate, 1 = infected hepatocyte)",
                   os.path.join(OUT, f"CD8_t_axis_continuum_{tag}.pdf"), fmt="{:.2f}")

    # near the aggregate (t <= 0.25) vs near infection (t >= 0.75), per section;
    # with four sections from two livers, the readout is direction consistency, not a P value
    res = {}
    for s in sections:
        a = use & (c_sec == s) & (c_t <= 0.25)
        b = use & (c_sec == s) & (c_t >= 0.75)
        if a.sum() >= 20 and b.sum() >= 20:
            res[s] = log_cpm(pseudobulk(a)[None, :])[0] - log_cpm(pseudobulk(b)[None, :])[0]
    if res:
        nf = pd.DataFrame(res, index=genes)
        nf["mean_log2FC_aggregate_vs_infection"] = nf[list(res)].mean(1)
        nf["sections_same_direction"] = np.sign(nf[list(res)]).eq(
            np.sign(nf["mean_log2FC_aggregate_vs_infection"]), axis=0).mean(1)
        nf.sort_values("mean_log2FC_aggregate_vs_infection").to_csv(
            f"{OUT}/CD8_t_axis_aggregate_vs_infection_{tag}.csv")
