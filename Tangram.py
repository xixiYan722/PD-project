import os
import numpy as np
import pandas as pd
import scanpy as sc
import tangram as tg
import scipy.sparse as sp

BASE_OUTDIR = "./output/tangram_batch_260203"
os.makedirs(BASE_OUTDIR, exist_ok=True)

RAT_REF_H5AD = "./output/ref_counts_only_rm_rat_oligo.h5ad"
HUMAN_REF_H5AD = "./output/human_ref_from_rds_counts.h5ad"

SPATIAL_DIR = "./data/data"

STAGES = ["1.5M", "3.5M", "5.5M", "8M", "12M", "18M"]
SPATIAL_FILES = {
    "1.5M": os.path.join(SPATIAL_DIR, "h9-3.5M_TACCO_0509_renamed.h5ad"),
    "3.5M": os.path.join(SPATIAL_DIR, "h9-3.5M_TACCO_0509_renamed.h5ad"),
    "5.5M": os.path.join(SPATIAL_DIR, "h9-5.5M_TACCO_0509_renamed.h5ad"),
    "8M":   os.path.join(SPATIAL_DIR, "h9-8M_TACCO_0509_renamed.h5ad"),
    "12M":  os.path.join(SPATIAL_DIR, "h9-12M_TACCO_0509_renamed.h5ad"),
    "18M":  os.path.join(SPATIAL_DIR, "h9-18M_TACCO_0509_renamed.h5ad"),
}

# Rat reference settings
STAGE_COL_RAT = "stages"
RAT_CELLTYPE_COL = "celltypes_250927"
RAT_SPECIES_COL = "species"

# Human reference settings
STAGE_COL_HUMAN = "Stages"
HUMAN_CELLTYPE_COL = "human_celltypes_20251108"

# Spatial data settings
SP_SPECIES_COL = "species"

HUMAN_PREFIX = "GRCh38.109-"


def ensure_X_is_counts(adata, layer_name="counts"):
    if layer_name in adata.layers:
        adata.X = adata.layers[layer_name]
    return adata

def check_required_cols(adata, cols, name):
    for c in cols:
        if c not in adata.obs.columns:
            raise ValueError(f"[{name}] missing obs column: {c}")

def add_prefix_to_varnames(adata, prefix):
    genes = adata.var_names.astype(str)
    has_prefix = pd.Series(genes).str.startswith(prefix).values
    if has_prefix.mean() > 0.9:
        return adata
    adata.var_names = pd.Index([g if g.startswith(prefix) else f"{prefix}{g}" for g in genes])
    adata.var_names_make_unique()
    return adata

def pick_training_genes(sc_adata, sp_adata, n=1500):
    common = np.intersect1d(sc_adata.var_names, sp_adata.var_names)
    if len(common) < 200:
        raise ValueError(f"Too few overlapped genes: {len(common)}")
    X = sc_adata[:, common].X
    mean = np.asarray(X.mean(axis=0)).ravel()
    if sp.issparse(X):
        mean2 = np.asarray(X.power(2).mean(axis=0)).ravel()
    else:
        mean2 = np.mean(np.square(X), axis=0)
    var = mean2 - mean**2
    top = common[np.argsort(var)[::-1][:min(n, len(common))]]
    return list(top)


print("Loading references once...")
ref_rat_all = sc.read_h5ad(RAT_REF_H5AD)
ref_human_all = sc.read_h5ad(HUMAN_REF_H5AD)

check_required_cols(ref_rat_all,   [RAT_SPECIES_COL, STAGE_COL_RAT, RAT_CELLTYPE_COL], "rat_ref")
check_required_cols(ref_human_all, [STAGE_COL_HUMAN, HUMAN_CELLTYPE_COL], "human_ref")

# Rat reference settings: mouse -> rat
ref_rat_all.obs[RAT_SPECIES_COL] = (
    ref_rat_all.obs[RAT_SPECIES_COL].astype(str).replace({"mouse": "rat"}).astype("category")
)

# Add the human genome prefix once before stage-wise subsetting.
print("Add prefix to ALL human ref genes once...")
print("Example human ref genes (before):", ref_human_all.var_names[:5].tolist())
ref_human_all = add_prefix_to_varnames(ref_human_all, HUMAN_PREFIX)
print("Example human ref genes (after): ", ref_human_all.var_names[:5].tolist())

# Use the counts layer when it is available.
ref_human_all = ensure_X_is_counts(ref_human_all)


def run_one_stage(stage: str, spatial_h5ad: str, device="cpu", num_epochs=300):
    print(f"\n==================== RUN {stage} ====================")
    if not os.path.exists(spatial_h5ad):
        raise FileNotFoundError(spatial_h5ad)

    outdir = os.path.join(BASE_OUTDIR, f"h9-{stage}")
    os.makedirs(outdir, exist_ok=True)

    out_spatial  = os.path.join(outdir, f"h9-{stage}_with_tangram_pred_HR.h5ad")
    out_pred_csv = os.path.join(outdir, f"tangram_ct_pred_HR_{stage}.csv")
    out_adge_h   = os.path.join(outdir, f"ad_ge_human_{stage}_clusters.h5ad")
    out_adge_r   = os.path.join(outdir, f"ad_ge_rat_{stage}_clusters.h5ad")

    adata_spatial = sc.read_h5ad(spatial_h5ad)
    print("Spatial:", adata_spatial.shape)
    print("Spatial species (raw):")
    print(adata_spatial.obs[SP_SPECIES_COL].value_counts())

    adata_spatial.obs[SP_SPECIES_COL] = (
        adata_spatial.obs[SP_SPECIES_COL].astype(str).replace({"mouse": "rat"}).astype("category")
    )

    sp_h = adata_spatial[adata_spatial.obs[SP_SPECIES_COL] == "human"].copy()
    sp_r = adata_spatial[adata_spatial.obs[SP_SPECIES_COL] == "rat"].copy()
    print("sp_h:", sp_h.shape, "sp_r:", sp_r.shape)

    sp_h = ensure_X_is_counts(sp_h)
    sp_r = ensure_X_is_counts(sp_r)

    # ---- Stage-specific references; the human prefix has already been added.
    ref_rat_only = ref_rat_all[ref_rat_all.obs[RAT_SPECIES_COL] == "rat"]
    ref_rat_s = ref_rat_only[ref_rat_only.obs[STAGE_COL_RAT].astype(str) == stage].copy()
    ref_rat_s = ensure_X_is_counts(ref_rat_s)
    print("ref_rat_stage:", ref_rat_s.shape)

    ref_human_s = ref_human_all[ref_human_all.obs[STAGE_COL_HUMAN].astype(str) == stage].copy()
    # Prefixing has already been handled above.
    ref_human_s = ensure_X_is_counts(ref_human_s)
    print("ref_human_stage (prefixed already):", ref_human_s.shape)

    # ---- overlap
    common_h = np.intersect1d(ref_human_s.var_names, sp_h.var_names)
    common_r = np.intersect1d(ref_rat_s.var_names,   sp_r.var_names)
    print("Human overlapped genes:", len(common_h))
    print("Rat overlapped genes:", len(common_r))

    markers_h = pick_training_genes(ref_human_s, sp_h, n=1500)
    markers_r = pick_training_genes(ref_rat_s,   sp_r, n=1500)

    tg.pp_adatas(ref_human_s, sp_h, genes=markers_h, gene_to_lowercase=False)
    ad_map_h = tg.map_cells_to_space(
        ref_human_s, sp_h,
        mode="clusters",
        cluster_label=HUMAN_CELLTYPE_COL,
        density_prior="rna_count_based",
        num_epochs=num_epochs,
        device=device
    )

    tg.pp_adatas(ref_rat_s, sp_r, genes=markers_r, gene_to_lowercase=False)
    ad_map_r = tg.map_cells_to_space(
        ref_rat_s, sp_r,
        mode="clusters",
        cluster_label=RAT_CELLTYPE_COL,
        density_prior="rna_count_based",
        num_epochs=num_epochs,
        device=device
    )

    tg.project_cell_annotations(ad_map_h, sp_h, annotation=HUMAN_CELLTYPE_COL)
    pred_h = sp_h.obsm["tangram_ct_pred"].add_prefix("H__")

    tg.project_cell_annotations(ad_map_r, sp_r, annotation=RAT_CELLTYPE_COL)
    pred_r = sp_r.obsm["tangram_ct_pred"].add_prefix("R__")

    pred_all = pd.DataFrame(index=adata_spatial.obs_names)
    pred_all = pred_all.join(pred_h, how="left").join(pred_r, how="left").fillna(0.0)

    adata_spatial.obsm["tangram_ct_pred_HR"] = pred_all
    P = adata_spatial.obsm["tangram_ct_pred_HR"]
    adata_spatial.obs["tangram_pred_ct"] = P.idxmax(axis=1).astype(str)
    adata_spatial.obs["tangram_pred_score"] = P.max(axis=1).values

    P.to_csv(out_pred_csv)
    adata_spatial.write_h5ad(out_spatial, compression="gzip")

    ad_ge_h = tg.project_genes(ad_map_h, ref_human_s, cluster_label=HUMAN_CELLTYPE_COL, scale=True)
    ad_ge_r = tg.project_genes(ad_map_r, ref_rat_s,   cluster_label=RAT_CELLTYPE_COL,   scale=True)
    ad_ge_h.write_h5ad(out_adge_h, compression="gzip")
    ad_ge_r.write_h5ad(out_adge_r, compression="gzip")

    print("Saved:")
    print(" -", out_pred_csv)
    print(" -", out_spatial)
    print(" -", out_adge_h)
    print(" -", out_adge_r)

    print("\nTop predicted CT by spatial species (head):")
    print(adata_spatial.obs.groupby(SP_SPECIES_COL)["tangram_pred_ct"].value_counts().head(30))


for st in STAGES:
    run_one_stage(
        stage=st,
        spatial_h5ad=SPATIAL_FILES[st],
        device="cpu",
        num_epochs=300
    )

print("\nALL DONE.")