#!/usr/bin/env python3
"""
pathway_entropy_from_pca.py — Conformational entropy cost of association,
from the combined-PCA projections
=======================================================================

Bounds the conformational entropy term that the MM/PBSA comparison omits.

The reported ddG is a difference between two binding states, not an absolute
affinity, so the cost of ordering the disordered A20 arm is incurred in both
states and cancels to first order. What survives is the DIFFERENCE between
the two costs, along the two pathways by which A20 engages the integrin:

    binary pathway   apo           -> binary integrin
    ternary pathway  binary CD3e   -> ternary

Each cost is estimated in the quasi-harmonic (Karplus-Kushick) approximation
from the covariance of the PC1/PC2 projections of the arm,

    -T.dS = -(RT/2) · ln[ det C_bound / det C_free ]

and the quantity of interest is the extra cost along the ternary pathway,

    ddG_S = (-T.dS)_ternary - (-T.dS)_binary

Because the one standard deviation covariance ellipse has area A = pi*sqrt(det C),
the same cost can be written in terms of the ellipse areas printed on Fig. 5B,

    -T.dS = -RT · ln[ A_bound / A_free ]

which is algebraically identical and lets the pooled estimate be checked
against the figure without rerunning anything: the rounded areas 38.2, 59.9,
17.6 and 5.3 give ddG_S = +1.016 kcal/mol against the +1.013 computed here.

A positive ddG_S opposes the enthalpic strengthening of the integrin
interface; a negative one reinforces it. The estimate is blocked over the
sampling window so that it carries an uncertainty, because its sign is what
decides whether it bears on the reported result at all.

This is a bound, not a measurement: it uses the two stored principal
components (69.8 % of the arm's variance for region a20) rather than a full
3N per-state covariance, and the quasi-harmonic form assumes each state is
sampled around a single basin.

Input   : pca_projections_<region>.dat, written by 05_pca/pca_<region>.in
          (columns #Frame, Mode1, Mode2;
          frames ordered apo, cd3, integrin, ternary, FRAMES_PER_STATE each)
          eigenvalues_summary.csv (optional) for the variance fraction
Output  : entropy_<region>_states.csv    per-state covariance and ln det
          entropy_<region>_pathways.csv  -T.dS per pathway, pooled and blocked
          entropy_<region>_blocks.csv    ddG_S in each sampling block

Usage   : python3 pathway_entropy_from_pca.py [region]   # region = full | a20 | okt3
"""

import os
import sys
import numpy as np

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
CONFIG = {
    "region":           sys.argv[1] if len(sys.argv) > 1 else "a20",
    "states":           ["apo", "cd3", "integrin", "ternary"],   # order in the PCA input
    "frames_per_state": 15000,       # 50-200 ns at 10 ps per frame
    "temperature_K":    310.0,       # simulation temperature
    "kB_kcal":          0.0019872041,  # Boltzmann constant, kcal mol-1 K-1
    # cpptraj projection file per region (pca_a20.in writes "withA20")
    "projection_file":  {"full": "pca_projections_full.dat",
                         "a20":  "pca_projections_A20.dat",
                         "okt3": "pca_projections_okt3.dat"},
    # the two association pathways, as (free state, bound state)
    "pathways":         {"binary":  ("apo", "integrin"),
                         "ternary": ("cd3", "ternary")},
    "n_blocks":         4,           # equal blocks of the sampling window
    "eigenvalue_file":  "eigenvalues_summary.csv",   # optional, for the variance fraction
}

LABELS = {
    "apo":      "Apo",
    "cd3":      "CD3e-bound",
    "integrin": "avb6-bound",
    "ternary":  "Ternary",
    "full":     "BiPE core",
    "a20":      "A20 arm",
    "okt3":     "OKT3 scFv",
}

# Two-sided 95 % Student t, by degrees of freedom. Tabulated rather than taken
# from scipy so that this script needs only numpy, as the other deposited
# analysis scripts do.
T95 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571,
       6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228}


# ---------------------------------------------------------------------------
# Functions
# ---------------------------------------------------------------------------
def read_projection(path):
    """Return frame index, PC1, PC2 from a cpptraj projection file."""
    data = np.loadtxt(path, comments="#")
    return data[:, 0].astype(int), data[:, 1], data[:, 2]


def log_det_cov(pc):
    """ln det of the 2x2 covariance of an (nframes, 2) projection array.

    The determinant of the PC1/PC2 covariance is the generalised variance of
    the state, the quantity reported as 'generalised variance' in the Fig. 5
    workbook. Taking its logarithm here keeps the quasi-harmonic entropy
    difference numerically well behaved when a state is tightly confined.
    """
    return float(np.log(np.linalg.det(np.cov(pc, rowvar=False))))


def association_cost(pc_free, pc_bound, RT):
    """-T.dS of association in the quasi-harmonic approximation, kcal/mol.

    Positive means the arm loses conformational entropy on binding, which
    opposes association. Constants of the quasi-harmonic entropy (the 2.pi.e
    factors) are independent of state and cancel in the difference, so only
    the ratio of determinants is needed.
    """
    return -(RT / 2.0) * (log_det_cov(pc_bound) - log_det_cov(pc_free))


def main():
    cfg = CONFIG
    region = cfg["region"]
    RT = cfg["kB_kcal"] * cfg["temperature_K"]          # 0.616 kcal/mol at 310 K

    frame, pc1, pc2 = read_projection(cfg["projection_file"][region])
    n_exp = cfg["frames_per_state"] * len(cfg["states"])
    if len(pc1) != n_exp:
        raise ValueError(f"{len(pc1)} frames found, {n_exp} expected "
                         "(check frames_per_state / states)")

    n = cfg["frames_per_state"]
    pc = {s: np.column_stack([pc1[k * n:(k + 1) * n], pc2[k * n:(k + 1) * n]])
          for k, s in enumerate(cfg["states"])}

    # ---- Per-state spread ---------------------------------------------------
    # ellipse_area_1SD is pi*sqrt(det C), the quantity printed as A on Fig. 5B,
    # so this table can be checked against the figure directly.
    with open(f"entropy_{region}_states.csv", "w") as fh:
        fh.write("state,var_PC1,var_PC2,cov_PC1_PC2,generalised_variance,"
                 "ellipse_area_1SD,ln_det\n")
        for s in cfg["states"]:
            C = np.cov(pc[s], rowvar=False)
            det = np.linalg.det(C)
            fh.write(f"{s},{C[0, 0]:.4f},{C[1, 1]:.4f},{C[0, 1]:.4f},"
                     f"{det:.4f},{np.pi * np.sqrt(det):.2f},"
                     f"{log_det_cov(pc[s]):.5f}\n")

    # ---- Pooled estimate ----------------------------------------------------
    pooled = {p: association_cost(pc[free], pc[bound], RT)
              for p, (free, bound) in cfg["pathways"].items()}
    ddG_S_pooled = pooled["ternary"] - pooled["binary"]

    # ---- Blocked estimate ---------------------------------------------------
    nb = cfg["n_blocks"]
    bs = n // nb
    rows, ddG_S_blocks = [], []
    for k in range(nb):
        sl = slice(k * bs, (k + 1) * bs)
        cost = {p: association_cost(pc[free][sl], pc[bound][sl], RT)
                for p, (free, bound) in cfg["pathways"].items()}
        d = cost["ternary"] - cost["binary"]
        ddG_S_blocks.append(d)
        rows.append((k + 1, cost["binary"], cost["ternary"], d))

    ddG_S_blocks = np.array(ddG_S_blocks)
    mean = ddG_S_blocks.mean()
    sd = ddG_S_blocks.std(ddof=1)
    sem = sd / np.sqrt(nb)
    half = T95[nb - 1] * sem
    same_sign = max(int((ddG_S_blocks > 0).sum()), int((ddG_S_blocks < 0).sum()))

    with open(f"entropy_{region}_blocks.csv", "w") as fh:
        fh.write("block,frames,minus_TdS_binary,minus_TdS_ternary,ddG_S\n")
        for b, cb, ct, d in rows:
            fh.write(f"{b},{bs},{cb:.4f},{ct:.4f},{d:.4f}\n")

    with open(f"entropy_{region}_pathways.csv", "w") as fh:
        fh.write("quantity,value_kcal_per_mol,note\n")
        for p, (free, bound) in cfg["pathways"].items():
            fh.write(f"minus_TdS_{p},{pooled[p]:.4f},"
                     f"{LABELS[free]} -> {LABELS[bound]} pooled over {n} frames\n")
        fh.write(f"ddG_S_pooled,{ddG_S_pooled:.4f},ternary minus binary pathway\n")
        fh.write(f"ddG_S_blocked_mean,{mean:.4f},mean over {nb} blocks of {bs} frames\n")
        fh.write(f"ddG_S_blocked_SD,{sd:.4f},standard deviation between blocks\n")
        fh.write(f"ddG_S_blocked_SEM,{sem:.4f},standard error of the mean\n")
        fh.write(f"ddG_S_CI95_low,{mean - half:.4f},t({nb - 1}) = {T95[nb - 1]}\n")
        fh.write(f"ddG_S_CI95_high,{mean + half:.4f},t({nb - 1}) = {T95[nb - 1]}\n")
        fh.write(f"blocks_same_sign,{same_sign},of {nb}\n")

    # ---- Variance captured by the two stored components ---------------------
    frac = None
    if os.path.exists(cfg["eigenvalue_file"]):
        ev = np.genfromtxt(cfg["eigenvalue_file"], delimiter=",",
                           names=True, dtype=None, encoding="utf-8")
        sel = np.array([str(s).lower() for s in ev["selection"]])
        keep = (sel == region.lower()) & (ev["mode"] <= 2)
        if keep.any():
            frac = float(ev["pct_of_stored_variance"][keep].sum())

    # ---- Summary ------------------------------------------------------------
    print(f"RT = {RT:.4f} kcal/mol at {cfg['temperature_K']:.0f} K; "
          f"region {region} ({LABELS[region]})")
    for p, (free, bound) in cfg["pathways"].items():
        print(f"  -T.dS {p:8s} ({LABELS[free]} -> {LABELS[bound]}): "
              f"{pooled[p]:+.3f} kcal/mol")
    print(f"  ddG_S pooled  : {ddG_S_pooled:+.3f} kcal/mol")
    print(f"  ddG_S blocked : {mean:+.2f} +/- {sem:.2f} (SEM, {nb} blocks), "
          f"95% CI {mean - half:+.2f} to {mean + half:+.2f}, "
          f"same sign in {same_sign}/{nb}")
    if frac is not None:
        print(f"  PC1+PC2 carry {frac:.1f} % of the stored variance for {region}")
    print(f"wrote entropy_{region}_states.csv, entropy_{region}_pathways.csv, "
          f"entropy_{region}_blocks.csv")


if __name__ == "__main__":
    main()
