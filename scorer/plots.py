"""Figures for scorer, in Illustrator-ready form.

Every figure is a pure function that takes already-loaded data and returns a
matplotlib Figure, so the Streamlit app and a notebook draw exactly the same
thing from exactly the same call. Nothing here reads a file except the small
`load_*` helpers, and nothing writes one except `save_figure`.

Text is kept as text (`svg.fonttype = "none"`, TrueType 42 for PDF/PS) so the
labels stay editable after import into Illustrator.
"""
import json
import math
import os

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

MM = 1 / 25.4

# Colour-blind-safe, matching the palette already used elsewhere in this project.
PALETTE = {
    "primary": "#2E7EBB",
    "good": "#3E9651",
    "bad": "#CC2529",
    "warn": "#DA7C30",
    "accent": "#6B4C9A",
    "muted": "#8E8B87",
}
CALL_COLORS = {
    "assigned": "#3E9651",
    "multiplet": "#DA7C30",
    "ambiguous": "#6B4C9A",
    "low_umi": "#8E8B87",
    "tie": "#B5A99A",
    "not_enriched": "#A9B2BC",
    "no_signal": "#C7C7C7",
}
INK = "#1F2933"
# Okabe-Ito: colour-blind safe, and distinguishable in greyscale print
CLONE_COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7",
                "#E69F00", "#56B4E9", "#F0E442", "#000000"]
# DKTK house colours, read off the explicit fills in DKTK_Poster_Muehlbauer.pptx
# (the pptx theme itself is stock Office, so the brand palette lives in the
# shapes, not the theme). #0062AE and #004994 are corroborated by the Freiburg
# DKTK poster PDF. Ordered for categorical use: the first four separate well,
# and the blues are kept apart so adjacent categories never collide.
DKTK_COLORS = ["#0062AE",   # DKTK blue, the dominant house colour
               "#EF7D00",   # orange
               "#83BB26",   # green
               "#E6007E",   # magenta
               "#E30613",   # red
               "#009FE3",   # light blue
               "#FFE500",   # yellow
               "#009640"]   # dark green
# The house palette holds three blues and two greens. Taking all of them would
# put two near-identical pairs in one categorical scale, so #004994 is left out
# in favour of the yellow: within a brand palette, separability has to win over
# completeness or the reader cannot tell two categories apart.
OTHER_GREY = "#B8B8B8"


def apply_style():
    """Publication rcParams. Call once before drawing."""
    matplotlib.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 9,
        "axes.titleweight": "bold",
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "legend.frameon": False,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "lines.linewidth": 1.2,
        "figure.dpi": 110,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
    })


def save_figure(fig, stem, formats=("svg", "pdf", "png")):
    """Write one figure in every format at once; returns the paths written."""
    os.makedirs(os.path.dirname(os.path.abspath(stem)) or ".", exist_ok=True)
    out = []
    for ext in formats:
        p = f"{stem}.{ext}"
        fig.savefig(p)
        out.append(p)
    return out


def _spatial_ax(w_mm=90, h_mm=90):
    """Axes for a tissue map: equal aspect, y increasing downward, no furniture.

    Image row-major order puts y=0 at the top, so the axis is inverted to match;
    otherwise the spots render mirrored against the H&E.
    """
    fig, ax = plt.subplots(figsize=(w_mm * MM, h_mm * MM))
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.axis("off")
    return fig, ax


def _spots(ax, x, y, diameter, facecolors, edgecolors="none", lw=0.0, zorder=2):
    """Draw spots at their true physical diameter.

    `scatter(s=...)` sizes markers in points squared, so spot size would silently
    depend on figure size and DPI and stop corresponding to the 55 um capture area.
    EllipseCollection in data units keeps the drawn size honest.
    """
    from matplotlib.collections import EllipseCollection
    xy = np.column_stack([np.asarray(x, float), np.asarray(y, float)])
    ec = EllipseCollection(widths=diameter, heights=diameter, angles=0, units="xy",
                           offsets=xy, transOffset=ax.transData,
                           facecolors=facecolors, edgecolors=edgecolors,
                           linewidths=lw, zorder=zorder)
    ax.add_collection(ec)
    return ec


def _fig(w_mm=85, h_mm=55):
    fig, ax = plt.subplots(figsize=(w_mm * MM, h_mm * MM))
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK)
    ax.tick_params(colors=INK)
    return fig, ax


# --------------------------------------------------------------------------
# loaders
# --------------------------------------------------------------------------

def load_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def load_assignment(path):
    import pandas as pd
    return pd.read_csv(path, sep="\t")


def load_counts(path):
    import pandas as pd
    return pd.read_csv(path, sep="\t")


# --------------------------------------------------------------------------
# scan-stage figures
# --------------------------------------------------------------------------

def read_length_hist(scan_json, colors=None):
    """Read-length distribution, from a scan report."""
    c = {**PALETTE, **(colors or {})}
    bins = scan_json.get("read_length_bins") or scan_json.get("r2_length_bins", {})
    xs = sorted(int(k) for k in bins)
    ys = [bins[str(x)] for x in xs]
    fig, ax = _fig()
    width = (xs[1] - xs[0]) * 0.9 if len(xs) > 1 else 80
    ax.bar(xs, ys, width=width, color=c["primary"], linewidth=0)
    ax.set_xlabel("read length (nt)")
    ax.set_ylabel("reads")
    ax.set_title("Read length")
    return fig


def barcode_span_hist(scan_json, construct, colors=None):
    """Observed clone-barcode span lengths.

    The tail either side of the expected length is the indel rate, which is the
    thing to watch on Nanopore -- a span that is short by one is a deletion, not
    a different clone.
    """
    c = {**PALETTE, **(colors or {})}
    try:
        st = scan_json["constructs"][construct]
    except KeyError:
        known = ", ".join(scan_json.get("constructs") or {}) or "none"
        raise ValueError(f"scan report has no construct {construct!r} (it has: {known})")
    if "barcode_span_lengths" not in st:
        # Only the long-read scan measures the span. The short-read parser takes a fixed
        # window after the 5' anchor, so there is no distribution to draw.
        raise ValueError(
            f"this scan report records no barcode-span lengths for {construct!r}. "
            "Only `ont-scan` measures them; the short-read parser uses a fixed window.")
    spans = st["barcode_span_lengths"]
    expect = st["barcode_len"]
    xs = sorted(int(k) for k in spans)
    ys = [spans[str(x)] for x in xs]
    fig, ax = _fig(w_mm=70)
    ax.bar(xs, ys, color=[c["good"] if x == expect else c["warn"] for x in xs],
           linewidth=0, width=0.75)
    ax.set_xticks(xs)
    ax.set_xlabel("barcode span (nt)")
    ax.set_ylabel("reads")
    ax.set_title(f"{construct} barcode span (expected {expect})")
    return fig


def recovery_funnel(scan_json=None, construct=None, extract_qc=None, colors=None):
    """Where reads are lost, stage by stage. Every stage is in reads.

    Pass a scan report, an extract QC, or both. If both, they must come from the
    same run: a scan is usually a subsample, and splicing its stages onto a full
    run's produces a funnel that widens further down, which is worse than no
    plot at all.
    """
    c = {**PALETTE, **(colors or {})}
    if scan_json is None and extract_qc is None:
        raise ValueError("pass scan_json, extract_qc, or both")

    scanned = None
    if scan_json is not None:
        scanned = scan_json.get("reads_scanned") or scan_json.get("read_pairs_scanned")
    if scan_json is not None and extract_qc is not None:
        n_ex = extract_qc.get("reads") or extract_qc.get("read_pairs")
        if n_ex != scanned:
            raise ValueError(
                f"scan covered {scanned:,} reads but the extract QC covers {n_ex:,}. "
                "These are different runs -- pass only one, or rerun the scan over "
                "the same reads.")

    if extract_qc is not None:
        total = extract_qc.get("reads") or extract_qc.get("read_pairs")
        f = extract_qc.get("failures", {})
        if "reads_with_both_barcodes" in extract_qc:
            # ont-extract counts that stage BEFORE cell barcode correction, so the two
            # correction losses still have to come off it
            both = extract_qc["reads_with_both_barcodes"]
            stages = [("reads", total), ("both barcodes read", both),
                      ("cell barcode resolved",
                       both - f.get("cell_bc_uncorrectable", 0)
                       - f.get("clone_bc_unmatched", 0))]
        else:
            # extract counts usable_pairs AFTER the clone barcode resolved, the cell barcode
            # matched the whitelist and the UMI was clean, so the stages have to be built back up
            # from the failures instead. Subtracting those losses from it again drew a last bar
            # well below the truth, and the key it looked for (cell_bc_uncorrectable) is not one
            # this path writes -- the whitelist loss is cell_bc_not_in_whitelist -- so the step
            # the bar was labelled for always read as zero.
            usable = extract_qc.get("usable_pairs", 0)
            bad_umi = f.get("n_in_umi", 0)
            no_wl = f.get("cell_bc_not_in_whitelist", 0)
            stages = [("reads", total),
                      ("clone barcode read", usable + bad_umi + no_wl),
                      ("cell barcode resolved", usable + bad_umi),
                      ("clean UMI", usable)]
    else:
        st = scan_json["constructs"][construct]
        stages = [("reads", scanned),
                  ("clone barcode", st["clone_barcode_reads"]),
                  ("+ cell barcode", st["with_cell_barcode"])]

    # A stage that loses nothing is not a step: a library whose cell barcodes all matched the
    # whitelist drew three bars of identical length, which reads as a broken figure rather than
    # as a clean run. Runs of equal values collapse to the last stage they all passed.
    collapsed = []
    for label, val in stages:
        if collapsed and collapsed[-1][1] == val:
            collapsed[-1] = (label, val)
        else:
            collapsed.append((label, val))
    stages = collapsed

    labels = [s[0] for s in stages]
    vals = [s[1] for s in stages]
    fig, ax = _fig(w_mm=85, h_mm=45)
    ax.barh(range(len(vals))[::-1], vals, color=c["primary"], linewidth=0, height=0.6)
    ax.set_yticks(range(len(vals))[::-1])
    ax.set_yticklabels(labels)
    top = vals[0] or 1
    for i, v in enumerate(vals):
        ax.text(v, len(vals) - 1 - i, f"  {v:,} ({100 * v / top:.1f}%)",
                va="center", fontsize=7, color=INK)
    ax.set_xlabel("reads")
    ax.set_xlim(0, top * 1.35)
    ax.set_title("Recovery")
    return fig


def whitelist_match_bar(fractions, colors=None):
    """Exact-match fraction per candidate 10x whitelist.

    The right chemistry is not a close call -- the matching whitelist lands an
    order of magnitude above the others -- so this doubles as a check that the
    cell barcode is being read correctly at all.
    """
    c = {**PALETTE, **(colors or {})}
    items = sorted(fractions.items(), key=lambda kv: -kv[1])
    names = [k for k, _ in items]
    vals = [100 * v for _, v in items]
    best = max(vals) if vals else 0
    fig, ax = _fig(w_mm=95, h_mm=45)
    ax.barh(range(len(vals))[::-1], vals, height=0.6, linewidth=0,
            color=[c["good"] if v == best else c["muted"] for v in vals])
    ax.set_yticks(range(len(vals))[::-1])
    ax.set_yticklabels(names, fontsize=6)
    for i, v in enumerate(vals):
        ax.text(v, len(vals) - 1 - i, f"  {v:.1f}%", va="center", fontsize=7, color=INK)
    ax.set_xlabel("cell barcodes matching exactly (%)")
    ax.set_xlim(0, max(best * 1.3, 5))
    ax.set_title("Chemistry")
    return fig


# --------------------------------------------------------------------------
# assignment-stage figures
# --------------------------------------------------------------------------

def clone_abundance_rank(assign_qc, top=30, colors=None):
    """Clone sizes, largest first."""
    c = {**PALETTE, **(colors or {})}
    sizes = assign_qc["clone_sizes"]
    items = sorted(sizes.items(), key=lambda kv: -kv[1])[:top]
    fig, ax = _fig(w_mm=95)
    ax.bar(range(len(items)), [v for _, v in items], color=c["primary"],
           linewidth=0, width=0.8)
    ax.set_xticks(range(len(items)))
    ax.set_xticklabels([k[:12] for k, _ in items], rotation=90, fontsize=5)
    ax.set_ylabel("cells")
    ax.set_yscale("log")
    ax.set_title(f"Clone sizes (top {len(items)} of {len(sizes)})")
    return fig


def umi_knee(assignment, colors=None):
    """UMIs per cell, ranked -- the usual knee plot."""
    c = {**PALETTE, **(colors or {})}
    vals = sorted(assignment["total_umi"].tolist(), reverse=True)
    fig, ax = _fig()
    ax.plot(range(1, len(vals) + 1), vals, color=c["primary"])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("cell rank")
    ax.set_ylabel("clone-barcode UMIs")
    ax.set_title("UMIs per cell")
    return fig


def top_fraction_hist(assignment, min_frac=None, colors=None):
    """How dominant the top clone is in each cell -- assignment confidence."""
    c = {**PALETTE, **(colors or {})}
    fig, ax = _fig()
    ax.hist(assignment["top_fraction"], bins=25, color=c["primary"], linewidth=0)
    if min_frac is not None:
        ax.axvline(min_frac, color=c["bad"], linestyle="--", linewidth=0.8)
        ax.text(min_frac, ax.get_ylim()[1] * 0.95, f" threshold {min_frac:g}",
                fontsize=6, color=c["bad"], va="top")
    ax.set_xlabel("top clone share of the cell's UMIs")
    ax.set_ylabel("cells")
    ax.set_title("Assignment confidence")
    return fig


def call_breakdown(assign_qc, colors=None):
    """Cells per call category."""
    c = {**CALL_COLORS, **(colors or {})}
    calls = assign_qc["calls"]
    order = [k for k in ("assigned", "multiplet", "ambiguous", "tie", "not_enriched", "low_umi",
                         "no_signal")
             if k in calls] + [k for k in calls if k not in CALL_COLORS]
    vals = [calls[k] for k in order]
    total = sum(vals) or 1
    fig, ax = _fig(w_mm=70, h_mm=42)
    ax.barh(range(len(vals))[::-1], vals, height=0.6, linewidth=0,
            color=[c.get(k, PALETTE["muted"]) for k in order])
    ax.set_yticks(range(len(vals))[::-1])
    ax.set_yticklabels(order)
    for i, v in enumerate(vals):
        ax.text(v, len(vals) - 1 - i, f"  {v:,} ({100 * v / total:.1f}%)",
                va="center", fontsize=7, color=INK)
    ax.set_xlim(0, max(vals) * 1.4)
    ax.set_xlabel("cells")
    ax.set_title("Calls")
    return fig


def clone_composition_before_after(extract_qc, top=10, colors=None):
    """Clone composition before and after clone-informed correction.

    The whole point of drawing this: a clone-based prior resolves ties toward
    whichever clone is already abundant, so if the dominant clone grows here,
    the correction is inventing signal rather than recovering it.
    """
    c = {**PALETTE, **(colors or {})}
    before = extract_qc.get("clone_composition_before")
    after = extract_qc.get("clone_composition_after")
    if not before or not after:
        raise ValueError("QC has no clone_composition_before/after -- was "
                         "--clone-informed-cb used?")
    keys = [k for k, _ in sorted(before.items(), key=lambda kv: -kv[1])[:top]]
    b = [100 * before.get(k, 0) for k in keys]
    a = [100 * after.get(k, 0) for k in keys]
    x = range(len(keys))
    fig, ax = _fig(w_mm=95)
    ax.bar([i - 0.2 for i in x], b, width=0.4, color=c["muted"],
           linewidth=0, label="before")
    ax.bar([i + 0.2 for i in x], a, width=0.4, color=c["primary"],
           linewidth=0, label="after")
    ax.set_xticks(list(x))
    ax.set_xticklabels([k[:12] for k in keys], rotation=90, fontsize=5)
    ax.set_ylabel("share of reads (%)")
    ax.set_title("Clone composition, clone-informed correction")
    ax.legend()
    return fig


# --------------------------------------------------------------------------
# spatial figures
# --------------------------------------------------------------------------

def _crop(ax, spots, pad=1.5, diameter=1.0):
    d = spots.dropna(subset=["x_plot", "y_plot"])
    if d.empty:
        return
    ax.set_xlim(d["x_plot"].min() - pad * diameter, d["x_plot"].max() + pad * diameter)
    ax.set_ylim(d["y_plot"].max() + pad * diameter, d["y_plot"].min() - pad * diameter)


def spatial_detection_map(spots, image=None, diameter=10.0, title=None):
    """Where a clone barcode was detected at all.

    Every spot is outlined so the reader can see the capture area and judge how sparse
    the detections are; a filled spot means at least one UMI, which the caption has to
    say, because at this detection rate almost every filled spot is exactly one.
    """
    fig, ax = _spatial_ax()
    if image is not None:
        ax.imshow(image, interpolation="nearest", zorder=0)
    _spots(ax, spots["x_plot"], spots["y_plot"], diameter,
           facecolors="none", edgecolors="#00000022", lw=0.15, zorder=1)
    det = spots[spots["n_clone_umi"] > 0]
    if len(det):
        on = det[det["in_tissue"]]
        off = det[~det["in_tissue"]]
        if len(on):
            _spots(ax, on["x_plot"], on["y_plot"], diameter,
                   facecolors=PALETTE["bad"], edgecolors="white", lw=0.3, zorder=3)
        if len(off):
            _spots(ax, off["x_plot"], off["y_plot"], diameter,
                   facecolors="none", edgecolors=PALETTE["bad"], lw=0.8, zorder=3)
    _crop(ax, spots, diameter=diameter)
    n_on = int((spots["n_clone_umi"].gt(0) & spots["in_tissue"]).sum())
    n_off = int((spots["n_clone_umi"].gt(0) & ~spots["in_tissue"]).sum())
    umis = int(spots["n_clone_umi"].sum())
    ax.set_title(title or f"Clone barcode detected ({umis:,} UMI, "
                          f"{n_on} spots in tissue, {n_off} off tissue)",
                 color=INK, fontsize=8)
    fig.tight_layout()
    return fig


def spatial_clone_map(spots, image=None, diameter=10.0, min_spots=5, title=None):
    """Detected spots coloured by clone; rare clones pooled rather than given a colour.

    A clone seen at one or two spots cannot support a colour of its own -- doing so
    invites the eye to find a pattern in what is a single observation.
    """
    fig, ax = _spatial_ax()
    if image is not None:
        ax.imshow(image, interpolation="nearest", zorder=0)
    _spots(ax, spots["x_plot"], spots["y_plot"], diameter,
           facecolors="none", edgecolors="#00000022", lw=0.15, zorder=1)
    det = spots[spots["n_clone_umi"] > 0].copy()
    counts = det["top_clone"].value_counts()
    big = [c for c in counts.index if c and counts[c] >= min_spots]
    cmap = {c: CLONE_COLORS[i % len(CLONE_COLORS)] for i, c in enumerate(big)}
    for clone in big:
        d = det[det["top_clone"] == clone]
        _spots(ax, d["x_plot"], d["y_plot"], diameter,
               facecolors=cmap[clone], edgecolors="white", lw=0.3, zorder=3)
    rest = det[~det["top_clone"].isin(big)]
    if len(rest):
        _spots(ax, rest["x_plot"], rest["y_plot"], diameter,
               facecolors=OTHER_GREY, edgecolors="white", lw=0.3, zorder=2)
    _crop(ax, spots, diameter=diameter)
    handles = [plt.Line2D([], [], marker="o", ls="", ms=4, mfc=cmap[c], mec="white",
                          label=f"{c} ({counts[c]})") for c in big]
    if len(rest):
        handles.append(plt.Line2D([], [], marker="o", ls="", ms=4, mfc=OTHER_GREY,
                                  mec="white", label=f"other ({len(rest)})"))
    if handles:
        ax.legend(handles=handles, loc="upper right", fontsize=5.5, frameon=False,
                  labelcolor=INK)
    ax.set_title(title or f"Clone identity (clones with >= {min_spots} spots)",
                 color=INK, fontsize=8)
    fig.tight_layout()
    return fig


def detection_vs_depth(spots, n_bins=10, colors=None):
    """Detection rate against sequencing depth -- the control that decides the map.

    Spots vary widely in depth, so detections concentrate in deep spots for purely
    technical reasons. If this rises steeply the detection map is largely a depth map,
    and the spatial figures should not be read as biology.
    """
    c = colors or PALETTE
    d = spots.dropna(subset=["gex_total_umi"])
    d = d[d["gex_total_umi"] > 0]
    fig, ax = _fig(85, 55)
    if len(d) < n_bins * 5:
        ax.text(0.5, 0.5, "too few spots with depth", ha="center", va="center",
                transform=ax.transAxes, color=INK, fontsize=7)
        return fig
    q = np.quantile(d["gex_total_umi"], np.linspace(0, 1, n_bins + 1))
    q[-1] += 1
    idx = np.clip(np.digitize(d["gex_total_umi"], q[1:-1]), 0, n_bins - 1)
    xs, ys, lo, hi = [], [], [], []
    for b in range(n_bins):
        m = idx == b
        if m.sum() == 0:
            continue
        k = float(d.loc[m, "n_clone_umi"].sum())
        n = int(m.sum())
        rate = k / n
        # Poisson interval on the count, expressed as a per-spot rate
        se = math.sqrt(k) / n if k > 0 else 1.0 / n
        xs.append(float(np.median(d.loc[m, "gex_total_umi"])))
        ys.append(rate)
        lo.append(max(rate - 1.96 * se, 0))
        hi.append(rate + 1.96 * se)
    ax.errorbar(xs, ys, yerr=[np.array(ys) - np.array(lo), np.array(hi) - np.array(ys)],
                fmt="o-", color=c["primary"], ecolor=c["muted"], ms=3, lw=1, capsize=2)
    ax.set_xscale("log")
    ax.set_xlabel("spot GEX depth (UMI, log)")
    ax.set_ylabel("clone UMI per spot")
    ax.set_title("Detection rate vs sequencing depth", color=INK, fontsize=8)
    fig.tight_layout()
    return fig


def spatial_binned_density(binned, diameter=40.0, title=None, colors=None):
    """Detections per 1,000 GEX UMI in array bins -- depth-normalised, not smoothed."""
    fig, ax = _spatial_ax()
    if binned.empty or binned["per_1k_umi"].isna().all():
        ax.text(0.5, 0.5, "no binned detections", ha="center", va="center",
                transform=ax.transAxes, color=INK, fontsize=7)
        return fig
    v = binned["per_1k_umi"].fillna(0).to_numpy()
    norm = matplotlib.colors.Normalize(vmin=0, vmax=max(v.max(), 1e-9))
    cm = matplotlib.colormaps["magma"]
    _spots(ax, binned["x"], binned["y"], diameter,
           facecolors=[cm(norm(t)) for t in v], edgecolors="none")
    ax.set_xlim(binned["x"].min() - diameter, binned["x"].max() + diameter)
    ax.set_ylim(binned["y"].max() + diameter, binned["y"].min() - diameter)
    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cm)
    cb = fig.colorbar(sm, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("clone UMI per 1,000 GEX UMI", fontsize=6, color=INK)
    cb.ax.tick_params(labelsize=5, colors=INK)
    ax.set_title(title or "Depth-normalised detection density", color=INK, fontsize=8)
    fig.tight_layout()
    return fig


def clone_clustering_plot(clustering, colors=None):
    """Observed mean pairwise distance per clone against its permutation null."""
    c = colors or PALETTE
    fig, ax = _fig(85, 50)
    per = (clustering or {}).get("per_clone") or {}
    if not per:
        ax.text(0.5, 0.5, (clustering or {}).get("note", "no clone testable"),
                ha="center", va="center", transform=ax.transAxes, color=INK, fontsize=7)
        return fig
    names = list(per)
    y = np.arange(len(names))
    obs = [per[n]["observed_mean_pairwise_px"] for n in names]
    nul = [per[n]["null_median_px"] for n in names]
    ax.hlines(y, nul, obs, color=c["muted"], lw=0.8)
    ax.plot(nul, y, "o", color=c["muted"], ms=3.5, label="null median")
    ax.plot(obs, y, "o", color=c["bad"], ms=4, label="observed")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{n}  (n={per[n]['n_spots']}, q={per[n].get('q', float('nan')):.3g})"
                        for n in names], fontsize=5.5)
    ax.set_xlabel("mean pairwise distance between spots (px)")
    ax.legend(fontsize=6, frameon=False, labelcolor=INK)
    ax.set_title("Clone spatial clustering vs label permutation", color=INK, fontsize=8)
    fig.tight_layout()
    return fig
