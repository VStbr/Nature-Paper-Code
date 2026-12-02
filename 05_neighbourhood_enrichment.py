# %% [markdown]
# # 5. Neighbourhood enrichment between cell types
#
# squidpy neighbourhood enrichment, one section at a time: cells within a fixed radius are
# connected (30 um; 20 um inside aggregates), and the z-score of each cell-type pair is the
# observed number of edges against permutations of the cell-type labels within the section
# (1,000; 5,000 inside aggregates). Per-section
# z matrices are averaged across sections (unweighted).
#
# Three runs:
# * all cells of every section,
# * aggregate cells only (graph and permutations restricted to aggregate cells),
# * all cells of the infected sections, with CD8 T cells labelled by their signature state.
#
# z-scores scale with cell number, so magnitudes are not comparable between the runs.
#
# Source: `Neighboorhoodenrich.ipynb` cells 0-5, `Figure4 second half.ipynb` cell 0 and, for
# the aggregate run at 20 um, `CD8_Andreata_vs_C2_signatures.ipynb` cell 28.

# %%
import anndata
import numpy as np
import pandas as pd
import squidpy as sq
from scipy.stats import wilcoxon

import config as cfg

RADIUS_UM = {"all": 30.0, "aggregate": 20.0, "cd8_states": 30.0}   # shorter range inside the dense aggregates
N_PERMS = {"all": 1000, "aggregate": 5000, "cd8_states": 1000}
SEED = 0
MIN_CELLS = 30            # cells a section needs within the scope
OUT = cfg.out_dir("neighbourhood_enrichment")

obs, xy = cfg.read_obs()
sec = obs["section_id"].to_numpy()
inagg = cfg.in_aggregate(obs)
cond_of = cfg.section_condition(obs)
infected_sections = [s for s in pd.unique(sec) if cond_of[s] in cfg.INFECTED]


# %%
def nhood_z(mask, labels, radius, n_perms):
    """Neighbourhood-enrichment z matrix (DataFrame) for the cells in `mask`, or None."""
    lab = pd.Series(labels[mask]).astype("category")
    if mask.sum() < MIN_CELLS or lab.cat.categories.size < 2:
        return None
    ad = anndata.AnnData(X=np.zeros((int(mask.sum()), 1), dtype=np.float32))   # labels + coordinates only
    ad.obs["label"] = pd.Categorical(lab.to_numpy())
    ad.obsm["spatial"] = xy[mask]
    sq.gr.spatial_neighbors(ad, coord_type="generic", radius=radius)
    sq.gr.nhood_enrichment(ad, cluster_key="label", n_perms=n_perms, seed=SEED, show_progress_bar=False)
    cats = ad.obs["label"].cat.categories
    return pd.DataFrame(ad.uns["label_nhood_enrichment"]["zscore"], index=cats, columns=cats)


def mean_matrix(per_section, sections=None):
    """Unweighted mean of the per-section z matrices; pairs absent from a section are skipped."""
    keys = [s for s in per_section if sections is None or s in sections]
    types = sorted(set().union(*[per_section[s].index for s in keys]))
    stack = np.stack([per_section[s].reindex(index=types, columns=types).to_numpy() for s in keys])
    return pd.DataFrame(np.nanmean(stack, axis=0), index=types, columns=types)


def run(scope, labels, sections, drop=()):
    keep = ~np.isin(labels, list(drop))
    per_section = {}
    for s in sections:
        m = (sec == s) & keep & (inagg if scope == "aggregate" else True)
        z = nhood_z(m, labels, RADIUS_UM[scope], N_PERMS[scope])
        if z is not None:
            per_section[s] = z
            z.to_csv(f"{OUT}/{scope}_{s}.csv")
    print(f"{scope}: {len(per_section)} of {len(sections)} sections")
    return per_section


# %% All cells and aggregate cells, labels = cell_subtype
cell_type = obs["cell_subtype"].to_numpy()
z_all = run("all", cell_type, list(pd.unique(sec)))
z_agg = run("aggregate", cell_type, list(pd.unique(sec)))

for scope, res in [("all", z_all), ("aggregate", z_agg)]:
    mean_matrix(res).to_csv(f"{OUT}/{scope}_pooled_all_sections.csv")
    mean_matrix(res, infected_sections).to_csv(f"{OUT}/{scope}_pooled_infected.csv")
    for cond in cfg.CONDITIONS:
        s_cond = [s for s in res if cond_of[s] == cond]
        if s_cond:
            mean_matrix(res, s_cond).to_csv(f"{OUT}/{scope}_{cond}.csv")


# %% Partners of one cell type inside aggregates: mean z, s.e.m. and sections with z > 0
def partner_table(per_section, row, sections):
    vals = pd.DataFrame({s: per_section[s].loc[row] for s in sections
                         if s in per_section and row in per_section[s].index}).T
    return pd.DataFrame({"mean_z": vals.mean(), "sem": vals.sem(), "n_sections": vals.notna().sum(),
                         "n_sections_positive": (vals > 0).sum()}).sort_values("mean_z", ascending=False)


for row in ["CD8_T", "DC", "Lymphatic_Endo"]:
    partner_table(z_agg, row, infected_sections).to_csv(f"{OUT}/aggregate_partners_of_{row}.csv")

# %% Dendritic cells: enrichment with CD8 T cells vs plasma cells, aggregate scope, infected sections
pairs = [(z_agg[s].loc["DC", "CD8_T"], z_agg[s].loc["DC", "Plasma"]) for s in infected_sections
         if s in z_agg and {"DC", "CD8_T", "Plasma"} <= set(z_agg[s].index)]
dc_cd8, dc_plasma = map(np.array, zip(*pairs))
print(f"DC-CD8_T mean z {dc_cd8.mean():.2f}, DC-Plasma {dc_plasma.mean():.2f}, "
      f"DC-CD8_T higher in {(dc_cd8 > dc_plasma).sum()}/{len(pairs)} sections, "
      f"paired Wilcoxon P = {wilcoxon(dc_cd8, dc_plasma).pvalue:.3f}")

# %% CD8 T cells split by signature state, infected sections, all cells
state = cfg.cd8_states_by_coordinate(obs, xy)
label_state = cell_type.copy().astype(object)
is_cd8 = cell_type == "CD8_T"
label_state[is_cd8] = np.where(state[is_cd8] != "", state[is_cd8], "CD8_unmatched")
z_state = run("cd8_states", label_state, infected_sections,
              drop=cfg.HIDE_IN_DISPLAY + ["CD8_unmatched"])
pooled_state = mean_matrix(z_state)
pooled_state.to_csv(f"{OUT}/cd8_states_pooled_infected.csv")
symmetric = (pooled_state + pooled_state.T) / 2          # used for the partner rankings
print(symmetric.loc[list(cfg.STATE_NAMES.values()), ["DC", "Lymphatic_Endo"]].round(1).to_string())
