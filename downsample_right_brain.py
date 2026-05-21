# iPSC-derived graft, 3M stage
import os
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans

# =========================================================
# 0) Input files and spatial transformation parameters for each stage
#    Output files are written to the same directory as each input file.
# =========================================================
file_params = {
    "3M": {
        "path": "./output/tangram_ips_cellchat/ips-3M/ips-3M_with_tangram_pred_HR.h5ad",
        "ad_ge_rat": "./output/tangram_ips_cellchat/ips-3M/ad_ge_rat_3M_clusters.h5ad",
        "ad_ge_human": "./output/tangram_ips_cellchat/ips-3M/ad_ge_human_3M_clusters.h5ad",
        "params": {"rotation_angle": 0, "flip_x": True, "flip_y": False},
        "label": "3M"
    }
}

# Standardize non-human species labels before downstream analysis.
SOURCE_NONHUMAN_LABELS = {"mouse": "rat"}

# =========================================================
# 1) Rotate and/or flip spatial coordinates
# =========================================================
def apply_rotation_flip(x, y, rotation=0, flip_x=False, flip_y=False):
    """
    rotation: 0 / 90 / 180 / 270
    flip_x=True  -> invert x coordinate (left-right mirror)
    flip_y=True  -> invert y coordinate (dorsal-ventral mirror)
    """
    if rotation == 90:
        x2, y2 = -y, x
    elif rotation == 180:
        x2, y2 = -x, -y
    elif rotation == 270:
        x2, y2 = y, -x
    else:
        x2, y2 = x, y

    if flip_x:
        x2 = -x2
    if flip_y:
        y2 = -y2

    return x2, y2


# =========================================================
# 2) Estimate the midline jointly using human and rat spots/cells
# =========================================================
def estimate_midline_2d(x_rot, y_rot, mask_brain, random_state=0):
    if np.sum(mask_brain) < 5:
        xm = np.median(x_rot)
        ym = np.median(y_rot)
        c1 = np.array([xm - 1.0, ym])
        c2 = np.array([xm + 1.0, ym])
    else:
        coords_brain = np.vstack([x_rot[mask_brain], y_rot[mask_brain]]).T
        km = KMeans(n_clusters=2, n_init=10, random_state=random_state)
        km.fit(coords_brain)
        centers = km.cluster_centers_

        # Sort centers by transformed x coordinate to define left/right centers.
        idx = np.argsort(centers[:, 0])
        c1, c2 = centers[idx[0]], centers[idx[1]]

    m = 0.5 * (c1 + c2)
    d = c2 - c1
    return c1, c2, m, d


# =========================================================
# 3) Assign left/right hemisphere labels
# =========================================================
def assign_hemi_from_midline_all_species(
    adata,
    stage,
    transform_params,
    species_col="species",
    hemi_col="hemi",
    random_state=0
):
    if "spatial" not in adata.obsm:
        raise ValueError(f"[{stage}] missing adata.obsm['spatial']")

    if species_col not in adata.obs.columns:
        raise ValueError(f"[{stage}] missing obs['{species_col}']")

    rotation = transform_params.get("rotation_angle", 0)
    flip_x = transform_params.get("flip_x", False)
    flip_y = transform_params.get("flip_y", False)

    spatial = adata.obsm["spatial"]
    x = spatial[:, 0].astype(float)
    y = spatial[:, 1].astype(float)

    x_rot, y_rot = apply_rotation_flip(
        x, y,
        rotation=rotation,
        flip_x=flip_x,
        flip_y=flip_y
    )

    coords_rot = np.vstack([x_rot, y_rot]).T
    adata.obsm["spatial_rot"] = coords_rot

    species = adata.obs[species_col].astype(str).replace(SOURCE_NONHUMAN_LABELS)
    adata.obs[species_col] = species.astype("category")

    is_human = (species.values == "human")
    is_rat   = (species.values == "rat")
    mask_brain = np.logical_or(is_human, is_rat)

    c1, c2, m_mid, d_vec = estimate_midline_2d(
        x_rot, y_rot, mask_brain, random_state=random_state
    )

    adata.uns["midline_center_rot"] = m_mid
    adata.uns["midline_dir_rot"] = d_vec

    # Project cells/spots onto the left-right axis; proj > 0 is assigned as right.
    if (not np.all(np.isfinite(d_vec))) or (np.linalg.norm(d_vec) < 1e-8):
        proj_all = coords_rot[:, 0] - float(m_mid[0])
    else:
        d_unit = d_vec / np.linalg.norm(d_vec)
        proj_all = (coords_rot - m_mid) @ d_unit

    hemi = np.array(["NA"] * adata.n_obs, dtype=object)
    hemi[np.logical_or(is_human, is_rat) & (proj_all > 0)] = "right"
    hemi[np.logical_or(is_human, is_rat) & (proj_all <= 0)] = "left"

    adata.obs[hemi_col] = pd.Categorical(hemi, categories=["left", "right", "NA"])

    print(
        f"[{stage}] hemi assigned | "
        f"human={int(is_human.sum())}, rat={int(is_rat.sum())}, "
        f"right={int((hemi == 'right').sum())}, left={int((hemi == 'left').sum())}"
    )

    return adata


# =========================================================
# 4) Visual quality control for midline assignment
# =========================================================
def plot_midline_check(
    adata,
    stage,
    outdir,
    species_col="species",
    hemi_col="hemi",
    point_size=1.2
):
    if "spatial_rot" not in adata.obsm:
        raise ValueError(f"[{stage}] missing adata.obsm['spatial_rot']")
    if "midline_center_rot" not in adata.uns:
        raise ValueError(f"[{stage}] missing adata.uns['midline_center_rot']")
    if "midline_dir_rot" not in adata.uns:
        raise ValueError(f"[{stage}] missing adata.uns['midline_dir_rot']")
    if species_col not in adata.obs.columns:
        raise ValueError(f"[{stage}] missing obs['{species_col}']")
    if hemi_col not in adata.obs.columns:
        raise ValueError(f"[{stage}] missing obs['{hemi_col}']")

    coords = adata.obsm["spatial_rot"]
    x = coords[:, 0].astype(float)
    y = coords[:, 1].astype(float)

    species = adata.obs[species_col].astype(str).values
    hemi = adata.obs[hemi_col].astype(str).values

    is_human = (species == "human")
    is_rat = (species == "rat")
    is_right = (hemi == "right")
    is_left = (hemi == "left")

    m = np.asarray(adata.uns["midline_center_rot"], dtype=float)
    d = np.asarray(adata.uns["midline_dir_rot"], dtype=float)

    xmin, xmax = np.min(x), np.max(x)
    ymin, ymax = np.min(y), np.max(y)

    # The anatomical midline is perpendicular to the left-right axis.
    if (not np.all(np.isfinite(d))) or (np.linalg.norm(d) < 1e-8):
        n = np.array([0.0, 1.0])
    else:
        n = np.array([-d[1], d[0]], dtype=float)
        n = n / np.linalg.norm(n)

    L = 2.0 * max(xmax - xmin, ymax - ymin)
    p1 = m - L * n
    p2 = m + L * n

    plt.figure(figsize=(7, 7))
    ax = plt.gca()
    ax.set_facecolor("white")

    if np.any(is_left & is_human):
        ax.scatter(
            x[is_left & is_human], y[is_left & is_human],
            s=point_size, c="#f2f2f2", edgecolors="none",
            rasterized=True, label="human-left"
        )

    if np.any(is_left & is_rat):
        ax.scatter(
            x[is_left & is_rat], y[is_left & is_rat],
            s=point_size, c="#d9d9d9", edgecolors="none",
            rasterized=True, label="rat-left"
        )

    if np.any(is_right & is_human):
        ax.scatter(
            x[is_right & is_human], y[is_right & is_human],
            s=point_size, c="#4C78A8", edgecolors="none",
            rasterized=True, label="human-right"
        )

    if np.any(is_right & is_rat):
        ax.scatter(
            x[is_right & is_rat], y[is_right & is_rat],
            s=point_size, c="#E45756", edgecolors="none",
            rasterized=True, label="rat-right"
        )

    ax.plot(
        [p1[0], p2[0]],
        [p1[1], p2[1]],
        linestyle="--",
        linewidth=1.0,
        color="black",
        alpha=0.9,
        zorder=10
    )

    ax.scatter(
        [m[0]], [m[1]],
        s=20, c="black", marker="x", zorder=11
    )

    ax.set_title(f"{stage} | midline check", fontsize=12)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    ax.legend(loc="upper right", markerscale=4, frameon=False, fontsize=8)

    os.makedirs(outdir, exist_ok=True)
    save_path = os.path.join(outdir, f"{stage}_midline_check.png")
    plt.savefig(save_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close()

    print(f"[{stage}] saved midline check plot: {save_path}")


# =========================================================
# 5) Process one stage and retain right-side cells/spots only
#    - human: retain right side only
#    - rat: retain right side only
#    - save midline QC plot
#    - write spatial / ad_ge_rat / ad_ge_human outputs
# =========================================================
def run_keep_right_one_stage(stage_key: str, cfg: dict):
    stage = cfg["label"]
    spatial = cfg["path"]
    adge_r = cfg["ad_ge_rat"]
    adge_h = cfg["ad_ge_human"]
    transform_params = cfg["params"]

    outdir = os.path.dirname(spatial)
    spatial_prefix = os.path.splitext(os.path.basename(spatial))[0]

    spatial_right = os.path.join(
        outdir,
        f"{spatial_prefix}_RIGHTONLY_for_cellchat.h5ad"
    )
    adge_r_right = os.path.join(
        outdir,
        f"ad_ge_rat_{stage}_clusters_RIGHTONLY.h5ad"
    )
    adge_h_right = os.path.join(
        outdir,
        f"ad_ge_human_{stage}_clusters_RIGHTONLY.h5ad"
    )
    plot_dir = os.path.join(outdir, "midline_check_plots")

    if not os.path.exists(spatial):
        raise FileNotFoundError(f"Missing SPATIAL: {spatial}")
    if not os.path.exists(adge_r):
        raise FileNotFoundError(f"Missing ADGE_R: {adge_r}")
    if not os.path.exists(adge_h):
        raise FileNotFoundError(f"Missing ADGE_H: {adge_h}")

    print(f"\n========== RIGHT ONLY | {stage} ==========")
    print("SPATIAL :", spatial)
    print("ADGE_R  :", adge_r)
    print("ADGE_H  :", adge_h)

    # ---- 1) Read spatial object and assign hemispheres using the estimated midline
    adata_sp = sc.read_h5ad(spatial)

    adata_sp = assign_hemi_from_midline_all_species(
        adata_sp,
        stage=stage,
        transform_params=transform_params,
        species_col="species",
        hemi_col="hemi",
        random_state=0
    )

    # ---- 2) Save midline QC plot
    plot_midline_check(
        adata_sp,
        stage=stage,
        outdir=plot_dir,
        species_col="species",
        hemi_col="hemi",
        point_size=1.2
    )

    species = adata_sp.obs["species"].astype(str).values
    hemi = adata_sp.obs["hemi"].astype(str).values

    # ---- 3) Retain right-side human spots/cells
    human_right_cells = adata_sp.obs_names[
        (species == "human") & (hemi == "right")
    ]

    # ---- 4) Retain right-side rat spots/cells
    rat_right_cells = adata_sp.obs_names[
        (species == "rat") & (hemi == "right")
    ]

    print(f"[{stage}] human right kept: {len(human_right_cells)}")
    print(f"[{stage}] rat right kept: {len(rat_right_cells)}")

    # ---- 5) Spatial output: retain right-side human and rat spots/cells
    cells_keep_all = pd.Index(human_right_cells).append(rat_right_cells).unique()

    adata_sp_right = adata_sp[cells_keep_all].copy()
    adata_sp_right.write_h5ad(spatial_right, compression="gzip")
    print(f"[{stage}] Saved spatial RIGHTONLY: {spatial_right}  shape={adata_sp_right.shape}")

    # ---- 6) Subset ad_ge_rat to right-side rat spots/cells
    ad_r = ad.read_h5ad(adge_r, backed="r")
    idx_r = np.isin(ad_r.obs_names.astype(str), rat_right_cells.astype(str))
    n_match_r = int(idx_r.sum())
    print(f"[{stage}] Matched in ad_ge_rat: {n_match_r} / {ad_r.n_obs}")

    if n_match_r == 0:
        ad_r.file.close()
        raise ValueError(
            f"[{stage}] 0 matched cells between rat_right_cells and ad_ge_rat.obs_names. "
            f"Check obs_names consistency."
        )

    ad_r_sub = ad_r[idx_r, :].to_memory()
    ad_r.file.close()

    ad_r_sub.write_h5ad(adge_r_right, compression="gzip")
    print(f"[{stage}] Saved ad_ge_rat RIGHTONLY: {adge_r_right}  shape={ad_r_sub.shape}")

    # ---- 7) Subset ad_ge_human to right-side human spots/cells
    ad_h = ad.read_h5ad(adge_h, backed="r")
    idx_h = np.isin(ad_h.obs_names.astype(str), human_right_cells.astype(str))
    n_match_h = int(idx_h.sum())
    print(f"[{stage}] Matched in ad_ge_human: {n_match_h} / {ad_h.n_obs}")

    if n_match_h == 0:
        ad_h.file.close()
        raise ValueError(
            f"[{stage}] 0 matched cells between human_right_cells and ad_ge_human.obs_names. "
            f"Check obs_names consistency."
        )

    ad_h_sub = ad_h[idx_h, :].to_memory()
    ad_h.file.close()

    ad_h_sub.write_h5ad(adge_h_right, compression="gzip")
    print(f"[{stage}] Saved ad_ge_human RIGHTONLY: {adge_h_right}  shape={ad_h_sub.shape}")


# =========================================================
# 6) Run all configured stages
# =========================================================
for stage_key, cfg in file_params.items():
    run_keep_right_one_stage(stage_key, cfg)

print("\nALL RIGHT-ONLY DONE.")