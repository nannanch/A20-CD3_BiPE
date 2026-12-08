#!/usr/bin/env python3
"""
dccm.py — Dynamic cross-correlation matrices (DCCM) of BiPE Cα atoms
=====================================================================

For each binding state, computes the normalized cross-correlation of Cα
displacements

    C_ij = < Δr_i · Δr_j > / sqrt( < |Δr_i|² > < |Δr_j|² > ),   Δr_i = r_i - <r_i>

after removing overall translation and rotation. C_ij ranges from -1
(fully anti-correlated motion) to +1 (fully correlated motion).

Superposition: every frame is fitted (Kabsch, all Cα) to the first frame,
the average structure is computed, and the fit is repeated onto that average
(N_FIT_ITER passes) before the correlations are calculated.

Difference maps are taken as TERNARY MINUS EACH REFERENCE STATE, not as each
state minus apo. The ternary-minus-binary-integrin map is the one the paper
relies on: both states have integrin bound and differ only in whether CD3ε is
engaged, so it isolates the effect of the second engagement event. Apo is
reported but not used quantitatively, because cross-correlation computed after
rigid-body fitting of a flexible two-domain molecule produces spurious
anti-correlation between distal regions, and the apo state shows exactly that
signature.

Input   : Cα-only topology and trajectory per state, written by
          05_pca/strip_full.in  (region "full", residues 1–268,
          50–200 ns, 15,000 frames)
Output  : DCCM_<state>.csv                    N × N matrix, comma separated
          DCCM_diff_ternary_minus_<state>.csv difference maps
          DCCM_crossarm_metrics.csv           mean C and mean |C| between the
                                              A20 and OKT3 arms, and within each
          DCCM_A20_coupling_profile.csv       per-residue change in coupling to
                                              the A20 loop, the 1-D profile
                                              behind the three-segment result
          DCCM_segment_detection.csv          contiguous runs above threshold,
                                              found by scanning rather than
                                              assumed
          DCCM_maps.pdf / .png                heat maps
          DCCM_difference.pdf / .png          difference maps

Usage   : python3 dccm.py
Requires: numpy, matplotlib, MDAnalysis (trajectory reading only)
"""

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
CONFIG = {
    "states":       ["apo", "binary_cd3", "binary_integrin", "ternary"],
    "ternary_key":  "ternary",          # differences are taken relative to this
    "topology":     "full_{state}.stripped.addWAT.top",
    "trajectory":   "full_{state}.nc",
    "selection":    "name CA",
    "start":        0,       # first frame (0-based) of the loaded trajectory
    "stop":         None,    # None = last frame
    "step":         1,
    "n_fit_iter":   2,       # fit to first frame, then to the average (iterated)
    # Residue blocks for the inter-arm summary (BiPE residue numbers)
    "blocks":       {"A20": (1, 20), "OKT3": (29, 268)},
    # Segment scan: contiguous runs of at least `min_run` residues whose mean
    # change in coupling to the A20 loop reaches a threshold.
    "scan_thresholds": [0.25, 0.30, 0.35],
    "min_run":      2,
}

# Trajectory file names use these keys; figure labels use these strings.
LABELS = {
    "apo": "Apo", "binary_cd3": "CD3ε-bound",
    "binary_integrin": "αvβ6-bound", "ternary": "Ternary",
}

MM = 1 / 25.4

mpl.rcParams.update({
    "font.family":       "sans-serif",
    "font.sans-serif":   ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size":         7,
    "pdf.fonttype":      42,
    "ps.fonttype":       42,
    "axes.linewidth":    0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size":  2.5, "ytick.major.size":  2.5,
    "savefig.dpi":       600,
})


# ---------------------------------------------------------------------------
# Functions
# ---------------------------------------------------------------------------
def load_coordinates(top, traj, selection, start, stop, step):
    """Return (n_frames, n_atoms, 3) coordinates and residue numbers."""
    import MDAnalysis as mda
    u = mda.Universe(top, traj)
    ag = u.select_atoms(selection)
    xyz = np.array([ag.positions.copy() for _ in u.trajectory[start:stop:step]],
                   dtype=np.float64)
    return xyz, ag.resids.copy()


def kabsch_fit(xyz, ref):
    """Least-squares superposition of every frame onto ref (equal weights)."""
    ref_c = ref - ref.mean(axis=0)
    out = np.empty_like(xyz)
    for f, X in enumerate(xyz):
        Xc = X - X.mean(axis=0)
        H = Xc.T @ ref_c
        U, _, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
        out[f] = Xc @ R.T
    return out


def iterative_fit(xyz, n_iter):
    """Fit to frame 0, then repeatedly to the running average structure."""
    fitted = kabsch_fit(xyz, xyz[0])
    for _ in range(n_iter - 1):
        fitted = kabsch_fit(fitted, fitted.mean(axis=0))
    return fitted


def dccm(xyz):
    """Normalized Cα cross-correlation matrix from fitted coordinates."""
    disp = xyz - xyz.mean(axis=0)                       # (F, N, 3)
    cov = np.einsum("fik,fjk->ij", disp, disp) / disp.shape[0]
    norm = np.sqrt(np.diag(cov))
    return cov / np.outer(norm, norm)


def block_stats(C, resids, a, b):
    """Mean C and mean |C| between residue ranges a and b (diagonal excluded)."""
    ia = (resids >= a[0]) & (resids <= a[1])
    ib = (resids >= b[0]) & (resids <= b[1])
    sub = C[np.ix_(ia, ib)]
    if a == b:
        sub = sub[~np.eye(sub.shape[0], dtype=bool)]
    return float(np.mean(sub)), float(np.mean(np.abs(sub)))


def coupling_profile(D, resids, block):
    """Mean change in correlation of every residue with the given block."""
    sel = (resids >= block[0]) & (resids <= block[1])
    return D[sel, :].mean(axis=0)


def find_runs(profile, resids, region, threshold, min_run):
    """Contiguous runs within `region` whose profile value reaches threshold."""
    sel = np.where((resids >= region[0]) & (resids <= region[1]))[0]
    p, rid = profile[sel], resids[sel]
    mask, runs, i = p >= threshold, [], 0
    while i < len(mask):
        if mask[i]:
            j = i
            while j + 1 < len(mask) and mask[j + 1]:
                j += 1
            if j - i + 1 >= min_run:
                runs.append((int(rid[i]), int(rid[j]), j - i + 1,
                             float(p[i:j + 1].mean()), float(p[i:j + 1].max())))
            i = j + 1
        else:
            i += 1
    return runs


def heatmap(ax, M, ext, cmap, title):
    im = ax.imshow(M, cmap=cmap, vmin=-1, vmax=1, origin="lower",
                   extent=ext, interpolation="nearest")
    ax.set_title(title, fontsize=7)
    ax.set_xlabel("Residue")
    return im


def main():
    cfg = CONFIG
    mats, resids = {}, None
    for state in cfg["states"]:
        xyz, rid = load_coordinates(cfg["topology"].format(state=state),
                                    cfg["trajectory"].format(state=state),
                                    cfg["selection"], cfg["start"],
                                    cfg["stop"], cfg["step"])
        if resids is None:
            resids = rid
        elif not np.array_equal(resids, rid):
            raise ValueError(f"Cα set of {state} differs from {cfg['states'][0]}")
        C = dccm(iterative_fit(xyz, cfg["n_fit_iter"]))
        mats[state] = C
        np.savetxt(f"DCCM_{state}.csv", C, delimiter=",", fmt="%.6f")
        print(f"{state}: {xyz.shape[0]} frames, {xyz.shape[1]} Cα")

    # ---- inter- and intra-arm summary --------------------------------------
    names = list(cfg["blocks"])
    pairs = [(names[0], names[1])] + [(n, n) for n in names]
    with open("DCCM_crossarm_metrics.csv", "w") as fh:
        fh.write("state,block,mean_C,mean_absC\n")
        for state in cfg["states"]:
            for p, q in pairs:
                m, ma = block_stats(mats[state], resids,
                                    cfg["blocks"][p], cfg["blocks"][q])
                fh.write(f"{state},{p}-{q},{m:.4f},{ma:.4f}\n")

    # ---- difference maps: ternary minus each reference state ---------------
    tern = cfg["ternary_key"]
    refs = [s for s in cfg["states"] if s != tern]
    diffs = {s: mats[tern] - mats[s] for s in refs}
    for s, D in diffs.items():
        np.savetxt(f"DCCM_diff_{tern}_minus_{s}.csv", D, delimiter=",", fmt="%.6f")

    # ---- per-residue coupling to the A20 loop ------------------------------
    prof = {s: coupling_profile(D, resids, cfg["blocks"]["A20"])
            for s, D in diffs.items()}
    with open("DCCM_A20_coupling_profile.csv", "w") as fh:
        fh.write("residue,region," + ",".join(f"delta_{tern}_minus_{s}" for s in refs) + "\n")
        for k, r in enumerate(resids):
            reg = ("A20" if r <= cfg["blocks"]["A20"][1]
                   else "linker" if r < cfg["blocks"]["OKT3"][0] else "OKT3")
            fh.write(f"{r},{reg}," + ",".join(f"{prof[s][k]:.4f}" for s in refs) + "\n")

    # ---- segment scan ------------------------------------------------------
    with open("DCCM_segment_detection.csv", "w") as fh:
        fh.write("comparison,threshold,residues,length,mean_delta,max_delta\n")
        for s in refs:
            for thr in cfg["scan_thresholds"]:
                for lo, hi, n, mean, mx in find_runs(prof[s], resids,
                                                     cfg["blocks"]["OKT3"],
                                                     thr, cfg["min_run"]):
                    fh.write(f"{tern}_minus_{s},{thr},{lo}-{hi},{n},"
                             f"{mean:.4f},{mx:.4f}\n")
        # the control: whole-domain mean, which should be close to zero
        for s in refs:
            whole = prof[s][(resids >= cfg["blocks"]["OKT3"][0]) &
                            (resids <= cfg["blocks"]["OKT3"][1])]
            fh.write(f"{tern}_minus_{s},control,whole OKT3 domain,"
                     f"{len(whole)},{whole.mean():.4f},{whole.max():.4f}\n")

    # ---- plots -------------------------------------------------------------
    ext = [resids[0] - 0.5, resids[-1] + 0.5, resids[0] - 0.5, resids[-1] + 0.5]
    fig, axes = plt.subplots(1, len(cfg["states"]), figsize=(180 * MM, 48 * MM),
                             constrained_layout=True, squeeze=False)
    for k, state in enumerate(cfg["states"]):
        im = heatmap(axes[0, k], mats[state], ext, "RdBu_r", LABELS[state])
    axes[0, 0].set_ylabel("Residue")
    cb = fig.colorbar(im, ax=axes[0, :], shrink=0.9, pad=0.01)
    cb.set_label("C$_{ij}$"); cb.outline.set_linewidth(0.6)
    cb.ax.tick_params(width=0.6, length=2.5)
    fig.savefig("DCCM_maps.pdf"); fig.savefig("DCCM_maps.png")

    fig, axes = plt.subplots(1, len(refs), figsize=(140 * MM, 48 * MM),
                             constrained_layout=True, squeeze=False)
    for k, s in enumerate(refs):
        im = heatmap(axes[0, k], diffs[s], ext, "PuOr_r",
                     f"{LABELS[tern]} − {LABELS[s]}")
    axes[0, 0].set_ylabel("Residue")
    cb = fig.colorbar(im, ax=axes[0, :], shrink=0.9, pad=0.01)
    cb.set_label("ΔC$_{ij}$"); cb.outline.set_linewidth(0.6)
    cb.ax.tick_params(width=0.6, length=2.5)
    fig.savefig("DCCM_difference.pdf"); fig.savefig("DCCM_difference.png")

    print("Wrote DCCM_*.csv, DCCM_maps.pdf/png, DCCM_difference.pdf/png")


if __name__ == "__main__":
    main()
