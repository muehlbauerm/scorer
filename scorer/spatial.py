"""Spatial (10x Visium) support: place clone detections onto spot coordinates.

Two things make this different from the single-cell path and both are load-bearing.

**The enrichment caller does not apply here.** `assign --method ambient` asks whether a
clone is present above ambient, which needs counts. At the detection rate of an
unenriched Visium library -- roughly 0.1 UMI per spot -- essentially every detected spot
holds exactly one UMI, and for `count == total == 1` the beta-binomial tail is
`P(X >= 1) = p` exactly, for every dispersion. The p-value collapses to the clone's
ambient frequency: identical for every spot carrying that clone, carrying no information
about the spot. So this module reads the counts table directly and never routes through
`assign`.

**A detection map is a depth map until proven otherwise.** Spots differ ~25-fold in
sequencing depth, so barcode detections concentrate in deep spots for reasons that have
nothing to do with biology. `depth_glm` measures that directly, and
`clone_clustering_permutation` sidesteps it by permuting clone labels across the spots
that were actually detected -- conditioning on the observed detection pattern controls for
depth and tissue geometry at once, which is why it is the only test here that can honestly
claim to say something spatial.
"""
import collections
import json
import math

import numpy as np


def bare_barcode(x):
    """Strip a Visium/10x suffix and any sample prefix: `S1_AAAC...-1` -> `AAAC...`."""
    return str(x).split("-")[0].split("_")[-1]


# --------------------------------------------------------------------------
# loading spot geometry
# --------------------------------------------------------------------------

def load_h5ad_spatial(path, library_id=None):
    """Spot table, H&E image and scalefactors from a Space Ranger-style .h5ad.

    Returns (spots_df, image, scalefactors, library_id). `spots_df` is indexed by the
    bare barcode and carries array_row/array_col, full-resolution pixel x/y and the
    per-spot GEX total, which the depth control needs.
    """
    from .cli import _need
    ad = _need("anndata", "h5ad")
    import pandas as pd

    a = ad.read_h5ad(path)
    if "spatial" not in a.obsm:
        raise SystemExit(f"{path} has no obsm['spatial'] -- not a spatial object.")
    libs = list(a.uns.get("spatial", {}))
    if library_id is None:
        if len(libs) != 1:
            raise SystemExit(
                f"{path} holds {len(libs)} spatial libraries ({libs}); pass --library-id.")
        library_id = libs[0]
    entry = a.uns["spatial"][library_id]

    xy = np.asarray(a.obsm["spatial"], dtype=float)
    df = pd.DataFrame(
        {"x_fullres": xy[:, 0], "y_fullres": xy[:, 1]},
        index=[bare_barcode(b) for b in a.obs_names],
    )
    for col in ("array_row", "array_col"):
        if col in a.obs:
            df[col] = np.asarray(a.obs[col], dtype=int)
    # per-spot sequencing depth: the confounder the whole analysis has to control for
    df["gex_total_umi"] = np.asarray(a.X.sum(axis=1)).ravel().astype(int)
    df["in_tissue"] = True
    return df, entry.get("images", {}), dict(entry.get("scalefactors", {})), library_id


def load_coordinates_txt(path):
    """Array coordinates from a Cell Ranger `visium-vN_coordinates.txt`.

    The file is `barcode <TAB> col <TAB> row` and **1-based** -- not (row, col) and not
    0-based, which is the natural reading and is wrong in both respects. Getting it
    backwards transposes the section and shifts it by one spot.
    """
    import pandas as pd

    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            f = line.split()
            if len(f) < 3:
                continue
            rows.append((bare_barcode(f[0]), int(f[1]) - 1, int(f[2]) - 1))
    df = pd.DataFrame(rows, columns=["barcode", "array_col", "array_row"])
    return df.set_index("barcode")


def fit_array_to_pixel_affine(spots):
    """Fit array (row, col) -> full-res pixel (x, y) from spots that have both.

    Used to place off-tissue spots, which have no coordinates in a tissue-filtered
    h5ad. On this slide the array axes are rotated 90 degrees relative to the image --
    array_row drives x and array_col drives y -- so a naive hex formula would render the
    map rotated and mirrored. Fitting it from the data avoids assuming an orientation.

    Returns (predict_fn, diagnostics). Residuals are reported so the caller can say how
    far the imputed positions can be trusted.
    """
    d = spots.dropna(subset=["array_row", "array_col", "x_fullres", "y_fullres"])
    if len(d) < 10:
        return None, {"error": "too few spots with both array and pixel coordinates"}
    A = np.column_stack([d["array_row"].to_numpy(float),
                         d["array_col"].to_numpy(float),
                         np.ones(len(d))])
    coef_x, *_ = np.linalg.lstsq(A, d["x_fullres"].to_numpy(float), rcond=None)
    coef_y, *_ = np.linalg.lstsq(A, d["y_fullres"].to_numpy(float), rcond=None)
    res_x = A @ coef_x - d["x_fullres"].to_numpy(float)
    res_y = A @ coef_y - d["y_fullres"].to_numpy(float)

    def predict(row, col):
        row = np.asarray(row, dtype=float)
        col = np.asarray(col, dtype=float)
        return (coef_x[0] * row + coef_x[1] * col + coef_x[2],
                coef_y[0] * row + coef_y[1] * col + coef_y[2])

    return predict, {
        "coef_x": [float(v) for v in coef_x], "coef_y": [float(v) for v in coef_y],
        "max_abs_residual_x_px": float(np.abs(res_x).max()),
        "max_abs_residual_y_px": float(np.abs(res_y).max()),
        "n_spots_fitted": int(len(d)),
    }


# --------------------------------------------------------------------------
# joining detections
# --------------------------------------------------------------------------

def load_counts(path):
    """Read a `*.cb_clone_umi.tsv`, keyed by bare barcode."""
    import pandas as pd

    df = pd.read_csv(path, sep="\t")
    need = {"cell_barcode", "clone_barcode", "n_umi"}
    if not need.issubset(df.columns):
        raise SystemExit(f"{path} is missing columns {need - set(df.columns)}")
    df["cell_barcode"] = [bare_barcode(b) for b in df["cell_barcode"]]
    return df


def join_detections(counts, spots, whitelist=None, min_clone_umi=1, in_tissue=None):
    """One row per whitelist spot, with the clone detections folded in.

    `in_tissue` must be passed explicitly as the set of barcodes the tissue-filtered
    object actually contained. It cannot be inferred from `spots`, because `spots` may
    have been augmented with array positions for off-tissue spots so they can be drawn --
    inferring membership from the augmented frame silently marks every spot in-tissue and
    destroys the background comparison the enrichment test depends on.
    """
    import pandas as pd

    tot = counts.groupby("clone_barcode")["n_umi"].sum()
    keep = set(tot[tot >= min_clone_umi].index)
    counts = counts[counts["clone_barcode"].isin(keep)]

    index = pd.Index(sorted(whitelist)) if whitelist else spots.index
    out = pd.DataFrame(index=index)
    out.index.name = "spot_barcode"
    for col in ("array_row", "array_col", "x_fullres", "y_fullres", "gex_total_umi"):
        out[col] = spots[col].reindex(index) if col in spots.columns else np.nan
    ref = set(in_tissue) if in_tissue is not None else set(spots.index)
    out["in_tissue"] = index.isin(ref)

    g = counts.groupby("cell_barcode")
    out["n_clone_umi"] = g["n_umi"].sum().reindex(index).fillna(0).astype(int)
    out["n_clones"] = g["clone_barcode"].nunique().reindex(index).fillna(0).astype(int)
    top = (counts.sort_values("n_umi", ascending=False)
                 .groupby("cell_barcode").first().reindex(index))
    out["top_clone"] = top["clone_barcode"].fillna("")
    out["top_umi"] = top["n_umi"].fillna(0).astype(int)
    out["clones"] = (counts.groupby("cell_barcode")["clone_barcode"]
                           .apply(lambda s: ";".join(sorted(set(s))))
                           .reindex(index).fillna(""))
    return out


# --------------------------------------------------------------------------
# the three tests
# --------------------------------------------------------------------------

def intissue_enrichment(spots):
    """Are detections associated with tissue at all?

    Tested against a spot-count null. That null is anticonservative -- off-tissue spots
    capture less RNA, so even depth-driven detections would look tissue-enriched -- which
    means failing this test is decisive and passing it is weak evidence. Reported either
    way rather than dressed up.
    """
    det = spots["n_clone_umi"] > 0
    n_in = int((det & spots["in_tissue"]).sum())
    n_off = int((det & ~spots["in_tissue"]).sum())
    n = n_in + n_off
    p0 = float(spots["in_tissue"].mean())
    if n == 0:
        return {"detected_spots": 0, "note": "no detections"}
    obs = n_in / n
    se = math.sqrt(p0 * (1 - p0) / n)
    z = (obs - p0) / se if se > 0 else float("nan")
    try:
        from scipy import stats
        p = float(stats.binomtest(n_in, n, p0, alternative="greater").pvalue)
    except Exception:
        p = float("nan")
    return {"detected_spots": n, "detected_in_tissue": n_in, "detected_off_tissue": n_off,
            "observed_in_tissue_fraction": round(obs, 4),
            "null_in_tissue_fraction": round(p0, 4),
            "z": round(z, 3) if z == z else None, "p_greater": p,
            "null_is_anticonservative": True}


def depth_glm(spots):
    """Poisson regression of detections on log sequencing depth.

    A slope near 1 means detections scale proportionally with depth and the map is a
    redraw of the depth map. The caller should refuse to describe the result as spatial
    structure when the confidence interval covers 1.
    """
    d = spots.dropna(subset=["gex_total_umi"])
    d = d[d["gex_total_umi"] > 0]
    if len(d) < 50 or d["n_clone_umi"].sum() == 0:
        return {"note": "too few spots or no detections to fit"}
    x = np.log(d["gex_total_umi"].to_numpy(float) + 1.0)
    y = d["n_clone_umi"].to_numpy(float)

    # Newton-Raphson on the Poisson log-likelihood; two parameters, always well behaved
    b = np.array([math.log(max(y.mean(), 1e-9)), 0.0])
    X = np.column_stack([np.ones(len(x)), x])
    for _ in range(100):
        mu = np.exp(np.clip(X @ b, -30, 30))
        grad = X.T @ (y - mu)
        H = -(X * mu[:, None]).T @ X
        try:
            step = np.linalg.solve(H, grad)
        except np.linalg.LinAlgError:
            break
        b_new = b - step
        if not np.all(np.isfinite(b_new)):
            break
        if np.max(np.abs(b_new - b)) < 1e-10:
            b = b_new
            break
        b = b_new
    mu = np.exp(np.clip(X @ b, -30, 30))
    try:
        cov = np.linalg.inv((X * mu[:, None]).T @ X)
        se = float(np.sqrt(cov[1, 1]))
    except np.linalg.LinAlgError:
        se = float("nan")
    lo, hi = b[1] - 1.96 * se, b[1] + 1.96 * se
    return {"slope_log_depth": round(float(b[1]), 4),
            "se": round(se, 4) if se == se else None,
            "ci95": [round(float(lo), 4), round(float(hi), 4)],
            "ci_covers_one": bool(lo <= 1.0 <= hi),
            "interpretation": ("detections scale with depth; the map may be a depth map"
                               if lo <= 1.0 <= hi else
                               "slope differs from 1; detections are not purely depth-driven")}


def clone_clustering_permutation(spots, min_spots=5, n_perm=10_000, seed=0):
    """Is each clone spatially clustered, beyond the detection pattern itself?

    The null permutes clone labels across the spots that were actually detected. That
    conditioning is the point: it holds the detection pattern fixed, so depth bias and
    tissue geometry are absorbed into the null rather than mistaken for signal.
    """
    det = spots[(spots["n_clone_umi"] > 0)].dropna(subset=["x_fullres", "y_fullres"])
    labels = det["top_clone"].to_numpy()
    xy = det[["x_fullres", "y_fullres"]].to_numpy(float)
    counts = collections.Counter(labels)
    testable = [c for c, n in counts.items() if c and n >= min_spots]
    if len(det) < min_spots or not testable:
        return {"note": f"no clone reaches {min_spots} detected spots",
                "detected_spots": int(len(det)),
                "clone_spot_counts": {k: int(v) for k, v in counts.most_common(20) if k}}

    def mean_pairwise(idx):
        p = xy[idx]
        if len(p) < 2:
            return float("nan")
        d = np.sqrt(((p[:, None, :] - p[None, :, :]) ** 2).sum(-1))
        return float(d[np.triu_indices(len(p), 1)].mean())

    rng = np.random.default_rng(seed)
    out = {}
    for clone in testable:
        k = int(counts[clone])
        obs = mean_pairwise(np.where(labels == clone)[0])
        null = np.empty(n_perm)
        n = len(labels)
        for i in range(n_perm):
            null[i] = mean_pairwise(rng.choice(n, size=k, replace=False))
        # one-sided: clustered means a SMALLER mean pairwise distance
        p = float((np.sum(null <= obs) + 1) / (n_perm + 1))
        out[clone] = {"n_spots": k, "observed_mean_pairwise_px": round(obs, 1),
                      "null_median_px": round(float(np.median(null)), 1),
                      "p_clustered": p}
    # BH across the clones tested
    items = sorted(out.items(), key=lambda kv: kv[1]["p_clustered"])
    m = len(items)
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        clone, rec = items[rank]
        q = min(prev, rec["p_clustered"] * m / (rank + 1))
        out[clone]["q"] = round(min(q, 1.0), 5)
        prev = q
    return {"detected_spots": int(len(det)), "clones_tested": m,
            "permutations": n_perm, "per_clone": out}


def bin_array(spots, bin_size=5):
    """Aggregate to array bins: detections per 1,000 GEX UMI.

    Binning rather than smoothing is deliberate. A kernel density over a few hundred
    points is a bandwidth choice that renders as though it were data; integer counts per
    bin, with the depth normalisation visible, can be argued with.
    """
    import pandas as pd

    d = spots.dropna(subset=["array_row", "array_col"]).copy()
    if d.empty:
        return pd.DataFrame()
    d["bin_row"] = (d["array_row"] // bin_size).astype(int)
    d["bin_col"] = (d["array_col"] // bin_size).astype(int)
    g = d.groupby(["bin_row", "bin_col"]).agg(
        n_spots=("n_clone_umi", "size"),
        detections=("n_clone_umi", "sum"),
        gex=("gex_total_umi", "sum"),
        x=("x_fullres", "mean"), y=("y_fullres", "mean")).reset_index()
    g["per_1k_umi"] = 1000.0 * g["detections"] / g["gex"].replace(0, np.nan)
    return g
