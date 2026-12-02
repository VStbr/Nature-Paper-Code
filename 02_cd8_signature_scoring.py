# %% [markdown]
# # 2. CD8 T cell state signatures (C2a stem-like, C2b proliferating, C2c effector)
#
# Signatures are the genes up-regulated in the scRNA-seq clusters C2a, C2b and C2c
# (adjusted P < 0.05, log2 fold change > 0.25) that are on the Xenium panel, weighted by
# their log2 fold change. Scores are the univariate linear model (ULM) of decoupler on
# log-normalised counts of all CD8 T cells; each cell is assigned the state with the
# highest score.
#
# Source: `cd8_signature_scoring.ipynb`, cells 1, 11, 12, 39.
#
# Expected: 92 / 108 / 21 panel genes for C2a / C2b / C2c; 59,476 CD8 T cells;
# C2a_Stem 16,045, C2b_Prolif 14,056, C2c_Effector 29,375.

# %%
import numpy as np
import pandas as pd
import scanpy as sc
import decoupler as dc          # decoupler >= 2.0 (dc.mt.ulm)

import config as cfg

LOG2FC_MIN = 0.25
PADJ_MAX = 0.05
ULM_TMIN = 5                    # minimum number of signature genes on the panel
OUT = cfg.out_dir("cd8_signatures")

# %% CD8 T cells, log-normalised from raw counts
cd8 = sc.read_h5ad(cfg.CD8_SUBSET)
cd8.X = cd8.layers["counts"].copy()
cd8.uns.pop("log1p", None)
sc.pp.normalize_total(cd8, target_sum=cfg.TARGET_SUM)
sc.pp.log1p(cd8)
print(f"{cd8.n_obs:,} CD8 T cells x {cd8.n_vars:,} genes")

# %% Signature network: source = cluster, target = gene, weight = log2 fold change
rows = []
for cluster in pd.ExcelFile(cfg.SIGNATURE_XLSX).sheet_names:      # C2a, C2b, C2c
    deg = pd.read_excel(cfg.SIGNATURE_XLSX, sheet_name=cluster)
    fc = "logFC" if "logFC" in deg.columns else "avg_log2FC"
    deg = deg[(deg["p_val_adj"] < PADJ_MAX) & (deg[fc] > LOG2FC_MIN) & deg["gene"].isin(cd8.var_names)]
    rows.append(pd.DataFrame({"source": cluster, "target": deg["gene"].to_numpy(),
                              "weight": deg[fc].to_numpy()}))
net = pd.concat(rows, ignore_index=True)
net.to_csv(f"{OUT}/signature_genes_on_panel.csv", index=False)
print(net.groupby("source").size().rename("genes on panel").to_string())

# %% ULM scores and state assignment
dc.mt.ulm(cd8, net, tmin=ULM_TMIN, verbose=False)
scores = cd8.obsm["score_ulm"].reindex(cd8.obs_names)
for cluster in scores.columns:
    cd8.obs[f"sig2_{cluster}"] = scores[cluster].to_numpy()

sig_cols = [f"sig2_{c}" for c in scores.columns]
best = np.nanargmax(cd8.obs[sig_cols].to_numpy(), axis=1)
cd8.obs["scRNA_state2"] = [scores.columns[i] for i in best]
cd8.obs["scRNA_state2_named"] = cd8.obs["scRNA_state2"].map(cfg.STATE_NAMES).astype("category")

print(cd8.obs["scRNA_state2_named"].value_counts().to_string())
print("\n% of CD8 T cells per condition:")
print((pd.crosstab(cd8.obs["Condition"], cd8.obs["scRNA_state2_named"], normalize="index") * 100)
      .round(1).to_string())

# %% Save
cd8.write_h5ad(cfg.CD8_SCORED)
(cd8.obs[["section_id", "Condition"] + sig_cols + ["scRNA_state2_named"]]
 .assign(x=cd8.obsm["spatial"][:, 0], y=cd8.obsm["spatial"][:, 1])
 .to_csv(f"{OUT}/cd8_signature_scores_per_cell.csv"))
