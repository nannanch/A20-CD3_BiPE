#!/usr/bin/env python3
"""
02_plot_figures.py -- figures for the public-cohort avb6 expression analysis
============================================================================

Draws the three panels of the transcriptomic figure from the tables written by
01_deg_expression.py. Each panel is selected by a command-line argument so the
three can be sized and placed independently in the final figure.

    boxplot   log2 expression of ITGAV and ITGB6, NPC vs normal, one row per
              cohort; BH-adjusted Welch p annotated per panel        (Fig. 1 ..)
    forest    log2 fold change with 95 percent CI, all six cohort-gene
              comparisons on one axis                                (Fig. 1 ..)
    volcano   genome-wide differential expression for one cohort, ITGAV and
              ITGB6 highlighted among all probes                     (Fig. 1 .. ,
              and the two companion cohorts in the Supporting Information)

Input   : avb6_cohort_summary.csv and <cohort>_full_DEG.csv, from
          01_deg_expression.py
Output  : one PDF and one PNG per panel, named by the argument

Usage   : python3 02_plot_figures.py boxplot
          python3 02_plot_figures.py forest
          python3 02_plot_figures.py volcano GSE12452     # or GSE53819, GSE13597
"""

import sys
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
CONFIG = {
    "cohorts":   ["GSE12452", "GSE53819", "GSE13597"],   # row order, boxplot
    "genes":     ["ITGAV", "ITGB6"],                     # column order, boxplot
    "summary":   "avb6_cohort_summary.csv",
    "deg_file":  "{cohort}_full_DEG.csv",                # per-cohort volcano source
    # DEG thresholds; must match 01_deg_expression.py for the volcano shading
    "padj_threshold":   0.05,
    "log2fc_threshold": 1.0,
    # non-significant cloud is thinned for a smaller vector file; None keeps all
    "volcano_ns_downsample": 8000,
    "volcano_seed":          0,
}

# Colors. Normal and NPC carry one meaning throughout; up and down in the
# volcano reuse the same two colors so the figure reads as one system.
COL_NORMAL = "#4C7EB8"
COL_NPC    = "#C0392B"
COL_NS     = "#BFBFBF"

MM = 1 / 25.4  # mm -> inch

# Figure style (shared with the Python analysis scripts of the MD deposit)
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
    "savefig.bbox":     "tight",
})


def p_label(p):
    """Compact p-value string for a panel annotation."""
    if not np.isfinite(p):
        return "P = n.a."
    return f"P = {p:.1e}" if p < 1e-4 else f"P = {p:.3g}"


# ---------------------------------------------------------------------------
# boxplot : ITGAV and ITGB6, NPC vs normal, per cohort
# ---------------------------------------------------------------------------
def plot_boxplot():
    """Per-cohort box-and-scatter of log2 expression.

    Reads the raw per-sample values back out of each cohort's full DEG table is
    not possible (that table is per-probe, not per-sample), so the individual
    points are reconstructed from the series matrices the same way
    01_deg_expression.py reads them. Kept self-contained here so the figure can
    be redrawn from the deposited inputs alone.
    """
    import re

    # 01_deg_expression.py cannot be imported as a module (its name starts with
    # a digit), so the few readers needed for the raw per-sample points are
    # duplicated here. This keeps the figure reproducible from the deposited
    # inputs alone and leaves the analysis file untouched.
    CFG = {
        "GSE12452": dict(matrix="GSE12452_series_matrix.txt", is_log2=True,
                         normal=r"^normal$", npc=r"nasopharyngeal carcinoma",
                         ITGAV="202351_at", ITGB6="226535_at"),
        "GSE53819": dict(matrix="GSE53819_series_matrix.txt", is_log2=True,
                         normal=r"Non-cancerous nasopharyngeal tissue",
                         npc=r"Nasopharyngeal carcinoma primary tumor",
                         ITGAV="A_23_P50907", ITGB6="A_23_P154217"),
        "GSE13597": dict(matrix="GSE13597_series_matrix.txt", is_log2=False,
                         normal=r"disease state: Normal",
                         npc=r"disease state: Nasopharyngeal carcinoma",
                         ITGAV="202351_at", ITGB6="208083_s_at"),
    }

    def read_matrix(path, normal_pat, npc_pat):
        meta, start = {}, None
        with open(path, encoding="utf-8", errors="ignore") as fh:
            for i, line in enumerate(fh):
                if line.startswith("!series_matrix_table_begin"):
                    start = i + 1
                    break
                if line.startswith("!"):
                    k = line.split("\t", 1)[0]
                    meta.setdefault(k, []).append(
                        [v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]])
        ids = meta["!Sample_geo_accession"][0]
        grp = meta["!Sample_characteristics_ch1"][0]
        lab = ["Normal" if re.search(normal_pat, v, re.I)
               else "NPC" if re.search(npc_pat, v, re.I) else "U" for v in grp]
        expr = pd.read_csv(path, sep="\t", skiprows=start, comment="!",
                           index_col=0, low_memory=False).dropna(how="all")[ids]
        return expr, pd.Series(lab, index=ids)

    summary = pd.read_csv(CONFIG["summary"])
    cohorts, genes = CONFIG["cohorts"], CONFIG["genes"]
    fig, axes = plt.subplots(len(cohorts), len(genes),
                             figsize=(90 * MM, 150 * MM))
    rng = np.random.default_rng(0)

    for r, cohort in enumerate(cohorts):
        cfg = CFG[cohort]
        expr, labels = read_matrix(cfg["matrix"], cfg["normal"], cfg["npc"])
        if not cfg["is_log2"]:
            expr = np.log2(expr.where(expr > 0, np.nan))
        for c, gene in enumerate(genes):
            ax = axes[r, c]
            probe = cfg[gene]
            vals = [expr.loc[probe, labels[labels == g].index].astype(float).values
                    for g in ("Normal", "NPC")]
            colors = [COL_NORMAL, COL_NPC]
            bp = ax.boxplot(vals, positions=[0, 1], widths=0.55, showfliers=False,
                            patch_artist=True,
                            medianprops=dict(color="black", linewidth=1.0),
                            whiskerprops=dict(linewidth=0.6),
                            capprops=dict(linewidth=0.6),
                            boxprops=dict(linewidth=0.6))
            for patch, col in zip(bp["boxes"], colors):
                patch.set_facecolor(col); patch.set_alpha(0.4); patch.set_edgecolor(col)
            for i, (v, col) in enumerate(zip(vals, colors)):
                ax.scatter(rng.normal(i, 0.06, len(v)), v, s=8, color=col,
                           alpha=0.85, linewidth=0, zorder=3)

            row = summary[(summary.Dataset == cohort) & (summary.Gene == gene)].iloc[0]
            ymin, ymax = ax.get_ylim(); span = ymax - ymin
            bar = ymax - 0.10 * span
            ax.plot([0, 1], [bar, bar], color="black", linewidth=0.6)
            ax.text(0.5, bar + 0.01 * span, p_label(row["t_padj_BH"]),
                    ha="center", va="bottom", fontsize=6)
            ax.set_ylim(ymin, bar + 0.18 * span)
            ax.set_xticks([0, 1])
            ax.set_xticklabels([f"Normal\n(n={int(row['N_normal'])})",
                                f"NPC\n(n={int(row['N_NPC'])})"], fontsize=6)
            if c == 0:
                ax.set_ylabel("log2 expression", fontsize=7)
                ax.annotate(cohort, xy=(0, 0.5), xytext=(-26, 0),
                            textcoords="offset points", xycoords="axes fraction",
                            ha="right", va="center", fontsize=8,
                            fontweight="bold", rotation=90)
            if r == 0:
                ax.set_title(gene, fontsize=8, style="italic", pad=4)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)

    plt.subplots_adjust(left=0.16, right=0.97, top=0.95, bottom=0.06,
                        hspace=0.45, wspace=0.40)
    _save("boxplot")


# ---------------------------------------------------------------------------
# forest : log2FC with 95 % CI, all six comparisons
# ---------------------------------------------------------------------------
def plot_forest():
    """Forest plot of log2FC with a 95 percent CI per cohort-gene comparison.

    The CI half-width is 1.96 * SE of the difference of means, with SE rebuilt
    from the two per-group SEMs in the summary table:
        SE = sqrt(SEM_normal^2 + SEM_NPC^2)
    """
    summary = pd.read_csv(CONFIG["summary"])
    summary["SE"] = np.sqrt(summary["SEM_normal"] ** 2 + summary["SEM_NPC"] ** 2)
    summary["ci"] = 1.96 * summary["SE"]

    order = [(g, ds) for g in ["ITGB6", "ITGAV"]
             for ds in ["GSE12452", "GSE53819", "GSE13597"]]
    fig, ax = plt.subplots(figsize=(90 * MM, 60 * MM))
    for k, (gene, cohort) in enumerate(order):
        y = len(order) - 1 - k
        row = summary[(summary.Dataset == cohort) & (summary.Gene == gene)].iloc[0]
        color = COL_NPC if gene == "ITGB6" else COL_NORMAL
        ax.errorbar(row["log2FC"], y, xerr=row["ci"], fmt="o", color=color,
                    ecolor=color, capsize=2.5, markersize=4.5, linewidth=0.9)
    ax.axvline(0, color="gray", linewidth=0.5, linestyle="--")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{g} | {ds}" for g, ds in order[::-1]], fontsize=6)
    ax.set_xlabel("log2 fold change (NPC vs normal)", fontsize=7)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    plt.subplots_adjust(left=0.34, right=0.95, top=0.95, bottom=0.16)
    _save("forest")


# ---------------------------------------------------------------------------
# volcano : one cohort, ITGAV and ITGB6 highlighted
# ---------------------------------------------------------------------------
def plot_volcano(cohort):
    """Genome-wide volcano for one cohort with the two avb6 subunits marked."""
    deg = pd.read_csv(CONFIG["deg_file"].format(cohort=cohort)).dropna(
        subset=["log2FC", "padj_BH"])
    deg["neglog10_padj"] = -np.log10(deg["padj_BH"].clip(lower=1e-300))

    sig  = (deg["padj_BH"] < CONFIG["padj_threshold"]) & \
           (deg["log2FC"].abs() > CONFIG["log2fc_threshold"])
    up   = sig & (deg["log2FC"] > 0)
    down = sig & (deg["log2FC"] < 0)
    ns   = ~sig

    ns_df = deg[ns]
    if CONFIG["volcano_ns_downsample"] and len(ns_df) > CONFIG["volcano_ns_downsample"]:
        ns_df = ns_df.sample(CONFIG["volcano_ns_downsample"],
                             random_state=CONFIG["volcano_seed"])

    fig, ax = plt.subplots(figsize=(90 * MM, 80 * MM))
    ax.scatter(ns_df["log2FC"], ns_df["neglog10_padj"], s=2, color=COL_NS,
               alpha=0.55, linewidth=0, rasterized=True)
    ax.scatter(deg.loc[down, "log2FC"], deg.loc[down, "neglog10_padj"], s=3,
               color=COL_NORMAL, alpha=0.75, linewidth=0, rasterized=True)
    ax.scatter(deg.loc[up, "log2FC"], deg.loc[up, "neglog10_padj"], s=3,
               color=COL_NPC, alpha=0.75, linewidth=0, rasterized=True)

    for gene in CONFIG["genes"]:
        hit = deg[deg["gene_symbol"].astype(str).str.contains(
            rf"(?:^|\W){gene}(?:$|\W)", regex=True, na=False)]
        if hit.empty:
            continue
        hit = hit.loc[hit["log2FC"].abs().idxmax()]
        ax.scatter(hit["log2FC"], hit["neglog10_padj"], s=45, facecolor="white",
                   edgecolor="black", linewidth=1.2, zorder=5)
        ax.annotate(gene, xy=(hit["log2FC"], hit["neglog10_padj"]), xytext=(8, 6),
                    textcoords="offset points", fontsize=7, style="italic",
                    arrowprops=dict(arrowstyle="-", color="black", linewidth=0.6))

    ax.axhline(-np.log10(CONFIG["padj_threshold"]), color="gray",
               linestyle=":", linewidth=0.5)
    for s in (CONFIG["log2fc_threshold"], -CONFIG["log2fc_threshold"]):
        ax.axvline(s, color="gray", linestyle=":", linewidth=0.5)
    ax.set_xlabel("log2 fold change (NPC vs normal)", fontsize=7)
    ax.set_ylabel("-log10 adjusted P", fontsize=7)
    ax.set_title(cohort, fontsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    plt.subplots_adjust(left=0.13, right=0.97, top=0.92, bottom=0.13)
    _save(f"volcano_{cohort}")


# ---------------------------------------------------------------------------
def _save(stem):
    plt.savefig(f"{stem}.pdf")
    plt.savefig(f"{stem}.png")
    plt.close()
    print(f"wrote {stem}.pdf, {stem}.png")


def main():
    if len(sys.argv) < 2:
        sys.exit("usage: python3 02_plot_figures.py boxplot | forest | "
                 "volcano <cohort>")
    panel = sys.argv[1]
    if panel == "boxplot":
        plot_boxplot()
    elif panel == "forest":
        plot_forest()
    elif panel == "volcano":
        cohort = sys.argv[2] if len(sys.argv) > 2 else "GSE12452"
        plot_volcano(cohort)
    else:
        sys.exit(f"unknown panel: {panel}")


if __name__ == "__main__":
    main()
