# %% [markdown]
# # 3. Spatially co-expressed ligand-receptor pairs (SpatialDM)
#
# SpatialDM (Li et al., Nat Commun 2023) with its built-in mouse CellChatDB.
#
# * **Inside aggregates.** For every section with at least 300 aggregate cells, the global
#   bivariate Moran statistic (z-score method) is computed on aggregate cells only
#   (Gaussian weights, l = 30 um, cutoff 0.2, single-cell mode, pairs expressed in >= 3 cells).
#   Pairs present in >= 6 sections are ranked by mean z and tested against 0 across sections.
# * **Outside aggregates.** The same pipeline on three random draws of non-aggregate cells
#   per section, each as large as the section's aggregate set (z grows with cell number),
#   averaged over the draws.
# * **Inside vs outside.** Paired t-test across sections on log2(z + 1), z clipped at 0;
#   Benjamini-Hochberg FDR.
#
# Section is the replicate throughout. Source: `Figure4 second half.ipynb`, cells 20, 21, 23, 24.
#
# Expected: 11 eligible sections; about 920 heterotypic pairs ranked, CCL21A_CCR7 and
# CCL21B_CCR7 at ranks 1 and 2; about 75 pairs enriched inside and 2 outside at FDR < 0.05.
# The outside draws were originally seeded with Python's session-dependent hash(), so the
# outside numbers will differ slightly from the tables produced by the notebook.

# %%
import os

import numpy as np
import pandas as pd
import scanpy as sc
import spatialdm as sdm
from scipy.stats import ttest_1samp, ttest_rel, wilcoxon

import config as cfg

L_RANGE = 30          # um, range of the Gaussian weight kernel
CUTOFF = 0.2          # weights below this are set to 0
MIN_CELL = 3          # a pair needs ligand and receptor expressed in >= MIN_CELL cells
MIN_AGG_CELLS = 300   # aggregate cells required per section
MIN_SECTIONS = 6      # sections a pair must be testable in
N_DRAWS = 3           # equal-size outside draws per section
FDR_MAX = 0.05
RUN_LOCAL = True      # per-cell hotspots for FOCUS_PAIRS
FOCUS_PAIRS = ["CCL21A_CCR7", "CCL21B_CCR7", "CCL19_CCR7", "CCL21A_ACKR4", "CCL21B_ACKR4",
               "IL21_IL21R_IL2RG", "CXCL9_CXCR3", "CXCL10_CXCR3", "CCL2_CCR2", "CCL3_CCR5"]
# Ackr4 scavenges Ccl21 without signalling: same ligand, non-signalling receptor.
CONTROL_PAIRS = {"CCL21A": ("CCL21A_CCR7", "CCL21A_ACKR4"), "CCL21B": ("CCL21B_CCR7", "CCL21B_ACKR4")}
OUT = cfg.out_dir("spatialdm")

# %% Eligible sections
obs, xy = cfg.read_obs()
inagg = cfg.in_aggregate(obs)
infected = obs["Condition"].isin(cfg.INFECTED).to_numpy()
sec = obs["section_id"].to_numpy()
cond_of = cfg.section_condition(obs)
eligible = [s for s in pd.unique(sec[infected]) if (inagg & (sec == s)).sum() >= MIN_AGG_CELLS]
print(f"{len(eligible)} sections with >= {MIN_AGG_CELLS} aggregate cells: {eligible}")


# %%
def global_z(ad):
    """SpatialDM global z per ligand-receptor pair on one set of cells (raw counts in X)."""
    ad.raw = ad.copy()                                   # raw counts, as in the original run
    sc.pp.normalize_total(ad, target_sum=cfg.TARGET_SUM)
    sc.pp.log1p(ad)
    sdm.weight_matrix(ad, l=L_RANGE, cutoff=CUTOFF, single_cell=True)
    sdm.extract_lr(ad, species="mouse", mean="algebra", min_cell=MIN_CELL, datahost="package")
    sdm.spatialdm_global(ad, method="z-score", specified_ind=None, nproc=1)
    res = ad.uns["global_res"]
    return pd.Series(res["z"].to_numpy(), index=res.index.astype(str))


def local_hits(ad, pairs):
    """Cells that are significant local hotspots (uncorrected local P < 0.1) of the given pairs."""
    pairs = [p for p in pairs if p in ad.uns["global_res"].index]
    sdm.spatialdm_local(ad, method="z-score", specified_ind=pairs, nproc=1)
    sdm.sig_spots(ad, method="z-score", fdr=False, threshold=0.1)
    p_local = ad.uns["local_z_p"] if "local_z_p" in ad.uns else ad.uns["local_stat"]["local_z_p"]
    rows = []
    for p in pairs:
        if p not in p_local.index:
            continue
        hit = p_local.loc[p].to_numpy() < 0.1
        rows.append(pd.DataFrame({"pair": p, "cell": ad.obs_names[hit].astype(str),
                                  "x": ad.obsm["spatial"][hit, 0], "y": ad.obsm["spatial"][hit, 1],
                                  "cell_subtype": ad.obs["cell_subtype"].astype(str).to_numpy()[hit]}))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


# %% Inside aggregates
inside, hits, agg_composition = [], [], []
for sid in eligible:
    m = (sec == sid) & inagg
    ad = cfg.load_cells(m, lognorm=False)
    z = global_z(ad)
    inside.append(pd.DataFrame({"pair": z.index, "z": z.to_numpy(), "section_id": sid,
                                "Condition": cond_of[sid], "n_cells": ad.n_obs}))
    if RUN_LOCAL:
        h = local_hits(ad, FOCUS_PAIRS)
        if len(h):
            hits.append(h.assign(section_id=sid, Condition=cond_of[sid]))
        agg_composition.append(ad.obs["cell_subtype"].astype(str).value_counts().rename(sid))
    print(f"inside  {sid} ({cond_of[sid]}): {ad.n_obs:,} cells, {len(z):,} pairs")
inside = pd.concat(inside, ignore_index=True)
inside.to_csv(f"{OUT}/spatialdm_per_section_inside.csv", index=False)

# %% Outside aggregates: N_DRAWS random draws of the same number of cells
outside = []
for sid in eligible:
    in_idx = np.where((sec == sid) & inagg)[0]
    out_idx = np.where((sec == sid) & ~inagg)[0]
    rng = np.random.default_rng(cfg.stable_seed(sid))
    for d in range(N_DRAWS):
        m = np.zeros(len(obs), dtype=bool)
        m[rng.choice(out_idx, len(in_idx), replace=False)] = True
        z = global_z(cfg.load_cells(m, lognorm=False))
        outside.append(pd.DataFrame({"pair": z.index, "z": z.to_numpy(), "section_id": sid,
                                     "Condition": cond_of[sid], "draw": d}))
    print(f"outside {sid}: {N_DRAWS} draws of {len(in_idx):,} cells")
outside = pd.concat(outside, ignore_index=True)
outside.to_csv(f"{OUT}/spatialdm_per_section_outside.csv", index=False)


# %% Pairs inside aggregates: mean z across sections, one-sided test against 0
def is_homophilic(pair):
    """Same gene on both sides (e.g. CDH1_CDH1): reduces to a univariate Moran's I."""
    genes = pair.split("_")
    return len(set(genes)) < len(genes)


g = inside.groupby("pair")["z"]
ranked = pd.DataFrame({"mean_z": g.mean(), "sd_z": g.std(), "n_sections": g.size()})
ranked = ranked[ranked.n_sections >= MIN_SECTIONS]
ranked["p"] = [ttest_1samp(inside.loc[inside.pair == p, "z"], 0, alternative="greater").pvalue
               for p in ranked.index]
ranked["fdr"] = cfg.bh_fdr(ranked["p"])
ranked["homophilic"] = [is_homophilic(p) for p in ranked.index]
ranked = ranked.sort_values("mean_z", ascending=False)
ranked.loc[~ranked.homophilic, "rank_heterotypic"] = np.arange(1, (~ranked.homophilic).sum() + 1)
ranked.to_csv(f"{OUT}/spatialdm_inside_ranked.csv")
print(f"{len(ranked):,} pairs in >= {MIN_SECTIONS} sections, "
      f"{(~ranked.homophilic).sum():,} heterotypic, {(ranked.fdr < FDR_MAX).sum():,} at FDR < {FDR_MAX}")
print(ranked[~ranked.homophilic].head(25).round(4).to_string())

# %% Specificity control: Ccr7 vs the scavenger receptor Ackr4, same ligand, same sections
wide_in = inside.pivot_table(index="section_id", columns="pair", values="z")
for ligand, (signalling, scavenger) in CONTROL_PAIRS.items():
    if {signalling, scavenger} <= set(wide_in.columns):
        w = wide_in[[signalling, scavenger]].dropna()
        if len(w) >= MIN_SECTIONS:
            t = ttest_rel(w[signalling], w[scavenger], alternative="greater")
            print(f"{ligand}: CCR7 {w[signalling].mean():.2f} vs ACKR4 {w[scavenger].mean():.2f} "
                  f"(n = {len(w)} sections), paired t P = {t.pvalue:.2e}")

# %% Inside vs outside: paired t-test on log2(z + 1) across sections
out_mean = outside.groupby(["pair", "section_id"], as_index=False)["z"].mean()
paired = inside[["pair", "section_id", "Condition", "z"]].merge(
    out_mean, on=["pair", "section_id"], suffixes=("_in", "_out"))
paired["log_in"] = np.log2(paired.z_in.clip(lower=0) + 1)
paired["log_out"] = np.log2(paired.z_out.clip(lower=0) + 1)
paired["log2_ratio"] = paired.log_in - paired.log_out
paired.to_csv(f"{OUT}/spatialdm_inside_vs_outside_per_section.csv", index=False)

rows = []
for pair, d in paired.groupby("pair"):
    if len(d) < MIN_SECTIONS:
        continue
    rows.append({"pair": pair, "log2_ratio": d.log2_ratio.mean(), "z_in": d.z_in.mean(),
                 "z_out": d.z_out.mean(), "n_sections": len(d),
                 "n_sections_higher_inside": int((d.z_in > d.z_out).sum()),
                 "p": ttest_rel(d.log_in, d.log_out).pvalue,
                 "p_wilcoxon": wilcoxon(d.z_in, d.z_out).pvalue})
contrast = pd.DataFrame(rows).set_index("pair")
contrast["fdr"] = cfg.bh_fdr(contrast["p"])              # over all pairs tested
contrast["homophilic"] = [is_homophilic(p) for p in contrast.index]
contrast = contrast.sort_values("log2_ratio", ascending=False)
contrast.to_csv(f"{OUT}/spatialdm_inside_vs_outside.csv")
contrast = contrast[~contrast.homophilic]                # homophilic pairs stay in the table only
sig = contrast.fdr < FDR_MAX
print(f"{len(contrast):,} heterotypic pairs in >= {MIN_SECTIONS} sections: "
      f"{(sig & (contrast.log2_ratio > 0)).sum()} enriched inside, "
      f"{(sig & (contrast.log2_ratio < 0)).sum()} enriched outside (FDR < {FDR_MAX})")
print(contrast.head(20).round(3).to_string())

# %% Local hotspots: which cell types carry the Ccl21a-Ccr7 hotspots
if RUN_LOCAL and hits:
    hits = pd.concat(hits, ignore_index=True)
    hits.to_csv(f"{OUT}/spatialdm_local_hits.csv", index=False)
    background = pd.concat(agg_composition, axis=1).fillna(0).sum(1)
    background = background / background.sum()
    for pair in ["CCL21A_CCR7", "CCL21B_CCR7"]:
        h = hits.loc[hits.pair == pair, "cell_subtype"].value_counts(normalize=True)
        enrich = np.log2((h.reindex(background.index).fillna(0) + 0.01) / (background + 0.01))
        print(f"\n{pair}: log2 (share among hotspot cells / share among aggregate cells)")
        print(enrich.sort_values(ascending=False).round(2).head(8).to_string())

# %% Volcano
import matplotlib as mpl
import matplotlib.pyplot as plt

mpl.rcParams["pdf.fonttype"] = 42
LABEL = ["CCL21A_CCR7", "CCL21B_CCR7", "CCL19_CCR7", "CXCL13_CXCR5", "CXCL9_CXCR3", "CXCL10_CXCR3",
         "LTA_TNFRSF1B", "TNF_TNFRSF1B", "BTLA_TNFRSF14", "VEGFD_VEGFR3", "IL10_IL10RA_IL10RB"]
v = contrast.assign(nlp=-np.log10(contrast.p.clip(lower=1e-300)))
fig, ax = plt.subplots(figsize=(3.5, 3.5))
ax.scatter(v.log2_ratio[~sig], v.nlp[~sig], s=4, c="#CFCFCF", linewidths=0, rasterized=True)
ax.scatter(v.log2_ratio[sig], v.nlp[sig], s=14, c=np.where(v.log2_ratio[sig] > 0, "#A50F15", "#2471A3"),
           edgecolors="black", linewidths=0.3, rasterized=True)
for p in [p for p in LABEL if p in v.index] + list(v.index[sig & (v.log2_ratio < 0)]):
    ax.annotate(p.replace("_", "→", 1), (v.log2_ratio[p], v.nlp[p]), fontsize=5,
                xytext=(2, 2), textcoords="offset points")
ax.axvline(0, color="#666666", lw=0.6)
ax.set_xlabel("log$_2$ ratio of SpatialDM z, inside / outside aggregates")
ax.set_ylabel("−log$_{10}$ P (paired t-test across sections)")
ax.set_box_aspect(1)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUT, "spatialdm_volcano_inside_vs_outside.pdf"), dpi=600, bbox_inches="tight")
