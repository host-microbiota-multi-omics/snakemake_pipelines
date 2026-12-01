#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Clustered heatmap (with row/column dendrograms) from a square distance matrix.

- Color scale defaults to [0, max off-diagonal distance].
- Sample names are shown on BOTH axes by default (use --no-ticklabels to hide).

Example:
python heatmap_hclust_figure.py \
  --dist data/distances.tsv \
  --out results/hclust/ehi.heatmap.png \
  --method average --optimal-ordering \
  --title "EHI distance – hclust"
"""

import argparse
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # headless rendering
import matplotlib.pyplot as plt
from matplotlib import gridspec
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform

# -------- I/O --------

def read_distance_matrix(path: str) -> pd.DataFrame:
    """Load a square distance matrix with sample IDs both as columns and index."""
    df = None
    for sep, kw in [("\t", {}), (",", {}), (r"\s+", {"engine": "python"})]:
        try:
            tmp = pd.read_csv(path, sep=sep, index_col=0, **kw)
            # Heuristic: index/columns should largely overlap
            if len(set(tmp.index) & set(tmp.columns)) > max(1, len(tmp)//2):
                df = tmp
                break
        except Exception:
            pass
    if df is None or df.empty:
        raise ValueError(f"Could not read distance matrix from: {path}")

    # Align rows/cols to intersection (handles stray token like 'le' in top-left)
    if not df.columns.equals(df.index):
        common = [s for s in df.index if s in df.columns]
        if len(common) < 2:
            raise ValueError("Row/column labels do not match sufficiently to form a square matrix.")
        df = df.loc[common, common]

    if df.shape[0] != df.shape[1]:
        raise ValueError("Distance matrix is not square.")

    # Numeric + sanity checks
    df = df.apply(pd.to_numeric, errors="coerce")
    if df.isna().any().any():
        raise ValueError("Non-numeric values detected in distance matrix.")
    if not np.allclose(df.values, df.values.T, atol=1e-10):
        max_asym = np.abs(df.values - df.values.T).max()
        raise ValueError(f"Distance matrix is not symmetric (max asymmetry={max_asym:.3g}).")
    if (df.values < -1e-12).any():
        raise ValueError("Negative distances found; expected non-negative distances.")
    if not np.allclose(np.diag(df.values), 0.0, atol=1e-12):
        sys.stderr.write("Warning: diagonal not all zeros; setting diagonal to 0.\n")
        v = df.values.copy()
        np.fill_diagonal(v, 0.0)
        df = pd.DataFrame(v, index=df.index, columns=df.columns)

    return df

# -------- Plotting --------

def _draw_dendrogram(ax, dn, orientation: str):
    """
    Draw a precomputed dendrogram (scipy dict, no_plot=True) on `ax` in heatmap
    coordinates: leaf i sits at i + 0.5 along the leaf axis, so it lines up with
    cell i of an imshow with extent (0, n, n, 0).

    orientation="top":  root at the top, leaves touching the heatmap below.
    orientation="left": root at the left, leaves touching the heatmap on the right.
    """
    for ic, dc in zip(dn["icoord"], dn["dcoord"]):
        pos = [(v - 5.0) / 10.0 + 0.5 for v in ic]  # scipy puts leaf i at 5 + 10*i
        if orientation == "top":
            ax.plot(pos, dc, color="black", lw=1.0, solid_capstyle="butt")
        else:
            ax.plot(dc, pos, color="black", lw=1.0, solid_capstyle="butt")
    height = max(max(dc) for dc in dn["dcoord"]) if dn["dcoord"] else 1.0
    height = height if height > 0 else 1.0
    if orientation == "top":
        ax.set_ylim(0, height * 1.05)
    else:
        ax.set_xlim(height * 1.05, 0)  # root on the left, leaves (distance 0) on the right
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(False)
    # The axes are shared with the heatmap: hide ticks without touching its tick set
    ax.tick_params(left=False, right=False, top=False, bottom=False,
                   labelleft=False, labelright=False, labeltop=False, labelbottom=False)


def plot_clustered_heatmap(dist: pd.DataFrame,
                           Z,
                           out_path: Path,
                           cmap: str = "viridis",
                           vmin: float | None = None,
                           vmax: float | None = None,
                           title: str = "Hierarchical clustering heatmap",
                           show_ticks: bool = True):
    """
    Dendrograms + heatmap in one coordinate system (matplotlib only).

    The tree on top and the tree on the left share their axes with the heatmap,
    the colorbar lives in its own grid cell, and the leaf order of the trees is
    checked against the matrix, so trees cannot be flipped or misaligned.
    """
    labels = [str(x) for x in dist.index]
    n = len(labels)

    dn = dendrogram(Z, labels=labels, no_plot=True)
    order = dn["leaves"]

    # The order of the tree leaves must be the order of the heatmap rows/columns
    dist_re = dist.iloc[order, :].iloc[:, order]
    if list(dn["ivl"]) != [str(x) for x in dist_re.index] or \
       list(dn["ivl"]) != [str(x) for x in dist_re.columns]:
        raise RuntimeError("Dendrogram leaf order does not match the heatmap order.")
    if len(dn["icoord"]) != n - 1:
        raise RuntimeError("Dendrogram does not contain n-1 merges.")

    heat_size = min(max(4.0, 0.3 * n), 12.0)  # inches
    dend_size = min(max(1.2, 0.08 * n), 3.0)  # inches
    cbar_size = 0.25
    label_pad = 1.0  # room for the row labels, which sit between the heatmap and the colorbar

    fig = plt.figure(figsize=(dend_size + heat_size + label_pad + cbar_size + 0.8,
                              dend_size + heat_size + 1.6))
    gs = gridspec.GridSpec(nrows=2, ncols=4,
                           width_ratios=[dend_size, heat_size, label_pad, cbar_size],
                           height_ratios=[dend_size, heat_size],
                           wspace=0.03, hspace=0.03)

    ax_heat = fig.add_subplot(gs[1, 1])
    ax_col = fig.add_subplot(gs[0, 1], sharex=ax_heat)
    ax_row = fig.add_subplot(gs[1, 0], sharey=ax_heat)
    ax_cbar = fig.add_subplot(gs[1, 3])

    # Row 0 at the top; cell i spans [i, i+1] on both axes
    im = ax_heat.imshow(dist_re.values, aspect="auto", origin="upper",
                        extent=(0, n, n, 0), interpolation="nearest",
                        cmap=cmap, vmin=vmin, vmax=vmax)
    ax_heat.set_xlim(0, n)
    ax_heat.set_ylim(n, 0)

    _draw_dendrogram(ax_col, dn, "top")
    _draw_dendrogram(ax_row, dn, "left")

    if show_ticks:
        ticks = np.arange(n) + 0.5
        ax_heat.set_xticks(ticks)
        ax_heat.set_xticklabels(dist_re.columns, rotation=90, fontsize=7)
        ax_heat.set_yticks(ticks)
        ax_heat.yaxis.tick_right()
        ax_heat.set_yticklabels(dist_re.index, fontsize=7)
    else:
        ax_heat.set_xticks([])
        ax_heat.set_yticks([])

    cb = fig.colorbar(im, cax=ax_cbar)
    cb.set_label("Distance")

    fig.suptitle(title, fontsize=10)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)

# -------- Main --------

def main():
    ap = argparse.ArgumentParser(description="Clustered heatmap (figure only) from a distance matrix.")
    ap.add_argument("--dist", required=True, help="Path to square distance matrix (TSV/CSV/space).")
    ap.add_argument("--out", required=True, help="Output figure path (.png/.pdf/.svg).")
    ap.add_argument("--method", default="average",
                    choices=["single", "complete", "average", "weighted",
                             "centroid", "median", "ward"],
                    help="Linkage method. Default: average (UPGMA).")
    ap.add_argument("--optimal-ordering", action="store_true",
                    help="Use optimal leaf ordering (prettier, a bit slower).")
    ap.add_argument("--cmap", default="viridis", help="Matplotlib colormap name.")
    ap.add_argument("--vmin", type=float, help="Color scale minimum. Default: 0.")
    ap.add_argument("--vmax", type=float, help="Color scale maximum. Default: max off-diagonal.")
    ap.add_argument("--title", default="Hierarchical clustering heatmap")
    ap.add_argument("--no-ticklabels", action="store_true",
                    help="Hide tick labels (useful for very large matrices).")
    args = ap.parse_args()

    # Load distances
    dist_df = read_distance_matrix(args.dist)
    A = dist_df.values.astype(float)
    n = A.shape[0]
    if n < 3:
        raise ValueError(f"At least 3 samples are needed for hierarchical clustering (found {n}).")

    # Default color scale: [0, max off-diagonal]
    vmin = 0.0 if args.vmin is None else float(args.vmin)
    if args.vmax is None:
        # exclude diagonal from max computation
        A_off = A.copy()
        np.fill_diagonal(A_off, np.nan)
        vmax = float(np.nanmax(A_off)) if np.isfinite(np.nanmax(A_off)) else 0.0
    else:
        vmax = float(args.vmax)
    if not np.isfinite(vmax):
        vmax = 0.0
    if vmax <= vmin:
        vmax = vmin + 1e-9  # avoid invalid range

    # Linkage for rows/columns (same because D is symmetric)
    condensed = squareform(A, checks=False)  # symmetry already validated
    Z = linkage(condensed, method=args.method, optimal_ordering=args.optimal_ordering)

    # Plot
    out_path = Path(args.out)
    plot_clustered_heatmap(
        dist=dist_df, Z=Z, out_path=out_path,
        cmap=args.cmap, vmin=vmin, vmax=vmax,
        title=args.title, show_ticks=not args.no_ticklabels
    )
    print(f"Wrote clustered heatmap: {out_path}")

if __name__ == "__main__":
    main()
