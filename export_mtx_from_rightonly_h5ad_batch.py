#!/usr/bin/env python3
import os
import sys
import re
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
from scipy.io import mmwrite


def ensure_csr(X):
    if sp.issparse(X):
        return X.tocsr()
    return sp.csr_matrix(np.asarray(X))


def strip_prefix_and_upper(names, which):
    s = pd.Series(np.asarray(names).astype(str))
    if which == "human":
        s = s.str.replace(r"^grch38\.109-", "", regex=True, flags=re.IGNORECASE)
    elif which == "rat":
        s = s.str.replace(r"^mratbn7\.2-", "", regex=True, flags=re.IGNORECASE)
    else:
        raise ValueError("which must be 'human' or 'rat'")
    return s.str.upper().values.astype(str)


def export_spatial_meta(h5_spatial, outdir):
    sp_ad = ad.read_h5ad(h5_spatial)

    if "X_spatial" in sp_ad.obsm:
        coords = sp_ad.obsm["X_spatial"]
    elif "spatial" in sp_ad.obsm:
        coords = sp_ad.obsm["spatial"]
    else:
        raise RuntimeError("spatial RIGHTONLY missing obsm['X_spatial'] and obsm['spatial']")

    coords_df = pd.DataFrame(
        coords,
        index=sp_ad.obs_names.astype(str),
        columns=["x", "y"]
    )
    coords_df.to_csv(os.path.join(outdir, "coords_RIGHTONLY.csv"))

    cols = [c for c in ["species", "tangram_pred_ct", "hemi"] if c in sp_ad.obs.columns]
    if "species" not in cols:
        raise RuntimeError("spatial RIGHTONLY missing obs['species']")

    meta = sp_ad.obs[cols].copy()
    meta.index = sp_ad.obs_names.astype(str)
    meta.to_csv(os.path.join(outdir, "meta_spatial_RIGHTONLY.csv"))

    print("[WROTE] coords_RIGHTONLY.csv meta_spatial_RIGHTONLY.csv cols=", cols)


def cells_in_spatial_by_species(h5_spatial, species_name):
    sp_ad = ad.read_h5ad(h5_spatial, backed="r")
    sp_species = sp_ad.obs["species"].astype(str)
    sp_species.index = sp_ad.obs_names.astype(str)
    keep = sp_species.index[sp_species == species_name].tolist()
    try:
        sp_ad.file.close()
    except Exception:
        pass
    return keep


def export_expr(expr_h5, out_prefix, keep_cells, which, gene_prefix=None):
    a = ad.read_h5ad(expr_h5, backed="r")

    obs = a.obs_names.astype(str).values
    keep_cells = np.asarray(keep_cells).astype(str)
    cell_mask = np.isin(obs, keep_cells)
    cell_idx = np.where(cell_mask)[0]
    print(f"[INFO] {out_prefix}: matched cells {len(cell_idx)} / {a.n_obs}")
    if len(cell_idx) == 0:
        raise RuntimeError(f"No cells matched for {out_prefix}. Check obs_names consistency.")

    if gene_prefix is not None:
        vn = pd.Series(a.var_names.astype(str))
        gene_mask = vn.str.lower().str.startswith(gene_prefix.lower()).values
        gene_idx = np.where(gene_mask)[0]
        print(f"[INFO] {out_prefix}: genes with prefix '{gene_prefix}' {len(gene_idx)} / {a.n_vars}")
        if len(gene_idx) == 0:
            raise RuntimeError(f"No genes matched prefix {gene_prefix} in {expr_h5}.")
    else:
        gene_idx = np.arange(a.n_vars)

    sub = a[cell_idx, gene_idx].to_memory()
    try:
        a.file.close()
    except Exception:
        pass

    X = ensure_csr(sub.X)  # cells x genes
    genes = strip_prefix_and_upper(sub.var_names.astype(str).values, which)
    cells = sub.obs_names.astype(str).values

    mmwrite(out_prefix + ".mtx", X)
    pd.Series(cells).to_csv(out_prefix + "_cells.txt", index=False, header=False)
    pd.Series(genes).to_csv(out_prefix + "_genes.txt", index=False, header=False)

    print("[WROTE]", out_prefix, "shape(cells x genes)=", X.shape, "nnz=", int(X.nnz))


def infer_stage_from_indir(indir: str) -> str:
    base = os.path.basename(os.path.normpath(indir))

    # Support legacy h9-* directories.
    m = re.match(r"^h9-(.+)$", base)
    if m:
        return m.group(1)

    # Support current ips-* directories.
    m = re.match(r"^ips-(.+)$", base)
    if m:
        return m.group(1)

    raise RuntimeError(
        f"Cannot infer stage from indir='{indir}'. "
        f"Expect folder name like 'h9-3.5M' or 'ips-3M'."
    )


def resolve_input_files(indir: str, stage: str):
    """
    Support both legacy and current file naming conventions.
    """
    candidates = [
        {
            "spatial_right": os.path.join(indir, f"h9-{stage}_with_tangram_pred_HR_RIGHTONLY_for_cellchat.h5ad"),
            "adge_hum_right": os.path.join(indir, f"ad_ge_human_{stage}_clusters_RIGHTONLY.h5ad"),
            "adge_rat_right": os.path.join(indir, f"ad_ge_rat_{stage}_clusters_RIGHTONLY.h5ad"),
        },
        {
            "spatial_right": os.path.join(indir, f"ips-{stage}_with_tangram_pred_HR_RIGHTONLY_for_cellchat.h5ad"),
            "adge_hum_right": os.path.join(indir, f"ad_ge_human_{stage}_clusters_RIGHTONLY.h5ad"),
            "adge_rat_right": os.path.join(indir, f"ad_ge_rat_{stage}_clusters_RIGHTONLY.h5ad"),
        }
    ]

    for cand in candidates:
        if all(os.path.exists(v) for v in cand.values()):
            return cand

    msg = ["Could not find a valid RIGHTONLY input set. Checked:"]
    for cand in candidates:
        msg.append(f"  - {cand['spatial_right']}")
        msg.append(f"  - {cand['adge_hum_right']}")
        msg.append(f"  - {cand['adge_rat_right']}")
    raise FileNotFoundError("\n".join(msg))


def main(indir, stage=None):
    if stage is None:
        stage = infer_stage_from_indir(indir)

    files = resolve_input_files(indir, stage)
    spatial_right = files["spatial_right"]
    adge_hum_right = files["adge_hum_right"]
    adge_rat_right = files["adge_rat_right"]

    print("[INFO] stage =", stage)
    print("[INFO] spatial_right   =", spatial_right)
    print("[INFO] adge_hum_right  =", adge_hum_right)
    print("[INFO] adge_rat_right  =", adge_rat_right)

    export_spatial_meta(spatial_right, indir)

    human_cells = cells_in_spatial_by_species(spatial_right, "human")
    rat_cells = cells_in_spatial_by_species(spatial_right, "rat")
    print("[INFO] spatial RIGHTONLY human cells:", len(human_cells))
    print("[INFO] spatial RIGHTONLY rat cells:", len(rat_cells))

    export_expr(
        adge_hum_right,
        os.path.join(indir, "expr_human_RIGHTONLY"),
        human_cells,
        which="human",
        gene_prefix="grch38.109-",
    )

    export_expr(
        adge_rat_right,
        os.path.join(indir, "expr_rat_RIGHTONLY"),
        rat_cells,
        which="rat",
        gene_prefix="mratbn7.2-",
    )


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("Usage: python export_mtx_from_rightonly_h5ad_batch.py <indir> [stage]")
    indir = sys.argv[1]
    stage = sys.argv[2] if len(sys.argv) >= 3 else None
    main(indir, stage)