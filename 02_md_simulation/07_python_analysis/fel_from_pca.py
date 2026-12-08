#!/usr/bin/env python3
"""
fel_from_pca.py — Free-energy landscapes (FEL) on the PC1/PC2 plane
=======================================================================

Converts the combined-PCA projections written by pca_<region>.in into a
two-dimensional free-energy landscape for each binding state by Boltzmann
inversion of the joint probability density:

    G(PC1, PC2) = -k_B T · ln[ P(PC1, PC2) / P_max ]

so that the most populated bin of each state is set to 0 kcal/mol. Bins that
are never visited are left empty (NaN). All four states share one bin grid,
so their landscapes are directly comparable.

Input   : pca_projections_<region>.dat, written by 05_pca/pca_<region>.in
          (columns #Frame, Mode1, Mode2;
          frames ordered apo, cd3, integrin, ternary, FRAMES_PER_STATE each)
Output  : fel_<region>_<state>.csv  (PC1 bin center, PC2 bin center, G kcal/mol)
          fel_<region>_minima.csv   (bin of the global minimum and the frame
                                     closest to it, per state)
          fel_<region>.pdf / .png   (one panel per state)

Usage   : python3 fel_from_pca.py [region]       # region = full | a20 | okt3
"""

import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
CONFIG = {
    "region":           sys.argv[1] if len(sys.argv) > 1 else "full",
    "states":           ["apo", "cd3", "integrin", "ternary"],   # order in the PCA input
    "frames_per_state": 15000,       # 50–200 ns at 10 ps per frame
    "temperature_K":    310.0,       # simulation temperature
    "kB_kcal":          0.0019872041,  # Boltzmann constant, kcal mol-1 K-1
    # cpptraj projection file per region (pca_a20.in writes "withA20")
    "projection_file":  {"full": "pca_projections_full.dat",
                         "a20":  "pca_projections_A20.dat",
                         "okt3": "pca_projections_okt3.dat"},
    "n_bins":           70,          # bins per PC axis (shared grid for all states)
    "range_pad":        0.05,        # fractional padding around the pooled data range
    "min_count":        3,           # bins with fewer counts are treated as unvisited
    "g_ceiling":        6.0,         # bins above this are reported as this value
    "g_max_plot":       6.0,         # color-scale ceiling (kcal/mol); None = auto
    "cmap":             "viridis",
}

LABELS = {
    "apo":      "Apo",
    "cd3":      "CD3ε-bound",
    "integrin": "αvβ6-bound",
    "ternary":  "Ternary",
    "full":     "BiPE core",
    "a20":      "A20 arm",
    "okt3":     "OKT3 scFv",
}

MM = 1 / 25.4  # mm -> inch

# Figure style
mpl.rcParams.update({
    "font.family":      "sans-serif",
    "font.sans-serif":  ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size":        7,
    "pdf.fonttype":     42,
    "ps.fonttype":      42,
    "axes.linewidth":   0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size":  2.5, "ytick.major.size":  2.5,
    "legend.frameon":   False,
    "savefig.dpi":      600,
})


# ---------------------------------------------------------------------------
# Functions
# ---------------------------------------------------------------------------
def read_projection(path):
    """Return frame index, PC1, PC2 from a cpptraj projection file."""
    data = np.loadtxt(path, comments="#")
    return data[:, 0].astype(int), data[:, 1], data[:, 2]


def boltzmann_fel(pc1, pc2, edges1, edges2, kT, min_count=1):
    """
    2D histogram -> free energy.
    G = -kT ln(P / P_max). Bins holding fewer than min_count frames are
    treated as unvisited (NaN), because a single-frame bin gives a free
    energy that is not statistically meaningful. The deposited grids used
    min_count = 3.
    """
    counts, _, _ = np.histogram2d(pc1, pc2, bins=[edges1, edges2])
    H, _, _ = np.histogram2d(pc1, pc2, bins=[edges1, edges2], density=True)
    G = np.full_like(H, np.nan, dtype=float)
    visited = counts >= min_count
    G[visited] = -kT * np.log(H[visited] / H[visited].max())
    return G


def apply_ceiling(G, ceiling):
    """Clip to the reporting ceiling and fill unvisited bins with it.

    The deposited grids (MAT_<region>_<state>_filled.csv) use a 6 kcal/mol
    ceiling, so every bin that is unvisited or above 6 reads exactly 6.
    The companion MAT_..._nan.csv files leave those bins blank instead.
    """
    if ceiling is None:
        return G
    out = np.where(np.isnan(G), ceiling, G)
    return np.minimum(out, ceiling)


def main():
    cfg = CONFIG
    region = cfg["region"]
    kT = cfg["kB_kcal"] * cfg["temperature_K"]          # 0.616 kcal/mol at 310 K

    frame, pc1, pc2 = read_projection(cfg["projection_file"][region])
    n_exp = cfg["frames_per_state"] * len(cfg["states"])
    if len(pc1) != n_exp:
        raise ValueError(f"{len(pc1)} frames found, {n_exp} expected "
                         "(check frames_per_state / states)")

    # Shared bin grid over the pooled data
    def edges(x):
        lo, hi = x.min(), x.max()
        pad = cfg["range_pad"] * (hi - lo)
        return np.linspace(lo - pad, hi + pad, cfg["n_bins"] + 1)

    e1, e2 = edges(pc1), edges(pc2)
    c1, c2 = 0.5 * (e1[:-1] + e1[1:]), 0.5 * (e2[:-1] + e2[1:])

    # 00_MATRIX_DIMENSIONS.csv records the FIRST and LAST BIN CENTERS, which
    # sit inside the padded edges by half a bin width. With range_pad = 0.05
    # and n_bins = 70 the recorded offset is 0.05 - 1.1/140 = 0.042143 of the
    # data range on each side.
    with open(f"00_MATRIX_DIMENSIONS_{region}.csv", "w") as fh:
        fh.write("selection,nbins,X_from,X_to,Y_from,Y_to,Z_min,Z_max\n")
        fh.write(f"{region},{cfg['n_bins']},{c1[0]:.4f},{c1[-1]:.4f},"
                 f"{c2[0]:.4f},{c2[-1]:.4f},0.0,{cfg['g_ceiling']}\n")

    landscapes, minima = {}, []
    n = cfg["frames_per_state"]
    for k, state in enumerate(cfg["states"]):
        sl = slice(k * n, (k + 1) * n)
        x, y = pc1[sl], pc2[sl]
        G = boltzmann_fel(x, y, e1, e2, kT, cfg["min_count"])
        landscapes[state] = apply_ceiling(G, cfg["g_ceiling"])

        # Matrix form, matching the deposited MAT_<region>_<state>_filled.csv:
        # rows are PC2 bins and columns PC1 bins, i.e. the transpose of the
        # long-format table written below.
        np.savetxt(f"MAT_{region}_{state}_filled.csv", landscapes[state].T,
                   delimiter=",", fmt="%.5f")
        np.savetxt(f"MAT_{region}_{state}_nan.csv", G.T,
                   delimiter=",", fmt="%.5f")

        # Long-format CSV of the landscape
        X, Y = np.meshgrid(c1, c2, indexing="ij")
        np.savetxt(f"fel_{region}_{state}.csv",
                   np.column_stack([X.ravel(), Y.ravel(), G.ravel()]),
                   delimiter=",", header="PC1,PC2,G_kcal_per_mol", comments="",
                   fmt="%.5f")

        # Global minimum and the frame nearest to it (for structure extraction)
        i, j = np.unravel_index(np.nanargmin(G), G.shape)  # G before the ceiling
        d = (x - c1[i]) ** 2 + (y - c2[j]) ** 2
        f_local = int(np.argmin(d))
        minima.append((state, c1[i], c2[j], f_local + 1, int(frame[sl][f_local])))

    with open(f"fel_{region}_minima.csv", "w") as fh:
        fh.write("state,PC1_min,PC2_min,frame_in_state,frame_in_combined\n")
        for m in minima:
            fh.write("{},{:.4f},{:.4f},{},{}\n".format(*m))

    # ---- Plot ----------------------------------------------------------------
    vmax = cfg["g_max_plot"] or np.nanmax([np.nanmax(G) for G in landscapes.values()])
    fig, axes = plt.subplots(1, len(cfg["states"]), figsize=(180 * MM, 48 * MM),
                             sharex=True, sharey=True, constrained_layout=True)
    for ax, state in zip(axes, cfg["states"]):
        im = ax.pcolormesh(e1, e2, landscapes[state].T, cmap=cfg["cmap"],
                           vmin=0, vmax=vmax, shading="flat", rasterized=True)
        ax.set_title(LABELS[state], fontsize=7)
        ax.set_xlabel("PC1 (Å)")
    axes[0].set_ylabel("PC2 (Å)")
    cb = fig.colorbar(im, ax=axes, shrink=0.9, pad=0.01)
    cb.set_label("ΔG (kcal mol$^{-1}$)")
    cb.outline.set_linewidth(0.6)
    cb.ax.tick_params(width=0.6, length=2.5)
    fig.suptitle(LABELS[region], fontsize=7)
    fig.savefig(f"fel_{region}.pdf")
    fig.savefig(f"fel_{region}.png")
    print(f"kT = {kT:.4f} kcal/mol; wrote fel_{region}_*.csv, fel_{region}.pdf/png")


if __name__ == "__main__":
    main()
