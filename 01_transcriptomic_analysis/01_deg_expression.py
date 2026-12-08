#!/usr/bin/env python3
# =============================================================================
# 01_deg_expression.py  -  integrin avb6 expression in public NPC cohorts
# -----------------------------------------------------------------------------
# Purpose : Differential expression of the integrin avb6 subunit genes ITGAV
#           and ITGB6 between nasopharyngeal carcinoma (NPC) and normal
#           nasopharyngeal tissue, across three independent public microarray
#           cohorts. Produces the source table behind Table S1 and the per-probe
#           differential-expression tables that feed the volcano plots.
# Run     : python3 01_deg_expression.py
# Input   : one GEO series matrix and its GPL platform annotation per cohort,
#           named in the CONFIG block below. All are read as downloaded from
#           GEO; none is pre-processed.
# Output  : <cohort>_full_DEG.csv      per-probe log2FC, t test and BH-adjusted
#                                      p across every probe on the array
#           avb6_cohort_summary.csv    the six ITGAV/ITGB6 rows of Table S1
# Note    : Expression values are taken as deposited. GSE12452 and GSE53819 are
#           already log2 (RMA and Agilent quantile, respectively); GSE13597 is
#           on a linear scale and is log2-transformed here, the one per-cohort
#           difference in handling. This is set by is_log2 in the CONFIG block.
# =============================================================================

import re
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
# One entry per cohort. Everything that differs between cohorts is here; the
# code below does not special-case any cohort by name.
#
#   matrix      GEO series matrix file (expression values + sample metadata)
#   annotation  GPL platform annotation file (probe -> gene symbol)
#   is_log2     False only for GSE13597, which is deposited on a linear scale
#   normal_pat  regex matching the normal samples in Sample_characteristics_ch1
#   npc_pat     regex matching the NPC samples in the same field
#   symbol_col  gene-symbol column in the annotation file (named by platform)
#   id_col      probe-id column in the annotation file
CONFIG = {
    "GSE12452": {
        "matrix":     "GSE12452_series_matrix.txt",
        "annotation": "GPL570-55999.txt",            # Affymetrix HG-U133 Plus 2.0
        "is_log2":    True,
        "normal_pat": r"^normal$",
        "npc_pat":    r"nasopharyngeal carcinoma",
        "symbol_col": "Gene Symbol",
        "id_col":     "ID",
    },
    "GSE53819": {
        "matrix":     "GSE53819_series_matrix.txt",
        "annotation": "GPL6480-9577.txt",            # Agilent SurePrint G3
        "is_log2":    True,
        "normal_pat": r"Non-cancerous nasopharyngeal tissue",
        "npc_pat":    r"Nasopharyngeal carcinoma primary tumor",
        "symbol_col": "GENE_SYMBOL",
        "id_col":     "ID",
    },
    "GSE13597": {
        "matrix":     "GSE13597_series_matrix.txt",
        "annotation": "GPL96-57554.txt",             # Affymetrix HG-U133A
        "is_log2":    False,                         # deposited on a linear scale
        "normal_pat": r"disease state: Normal",
        "npc_pat":    r"disease state: Nasopharyngeal carcinoma",
        "symbol_col": "Gene Symbol",
        "id_col":     "ID",
    },
}

GENES = ["ITGAV", "ITGB6"]     # the two integrin avb6 subunits

# Probe retained per gene per cohort: the probe with the highest mean expression
# across all samples on that array, which is the collapse rule applied below.
# These are recorded so a reader can see the choice without re-running, and are
# re-derived (and checked against this table) in select_probe() at run time.
SELECTED_PROBE = {
    "GSE12452": {"ITGAV": "202351_at",   "ITGB6": "226535_at"},
    "GSE53819": {"ITGAV": "A_23_P50907", "ITGB6": "A_23_P154217"},
    "GSE13597": {"ITGAV": "202351_at",   "ITGB6": "208083_s_at"},
}

# DEG thresholds used wherever a probe is called differentially expressed
# (the volcano shading in 02_plot_figures.py, and the DEG counts reported in
# the text). They do not affect the per-probe table or the avb6 summary.
PADJ_THRESHOLD   = 0.05
LOG2FC_THRESHOLD = 1.0


# ---------------------------------------------------------------------------
# Readers
# ---------------------------------------------------------------------------
def read_series_matrix(path, normal_pat, npc_pat):
    """Return (expression DataFrame, group labels) from a GEO series matrix.

    The expression table starts after the !series_matrix_table_begin line.
    Group labels come from !Sample_characteristics_ch1, matched against the
    two regexes; any sample matching neither is labeled UNKNOWN and triggers
    an error below, so a mislabeled cohort cannot pass silently.
    """
    meta, table_start = {}, None
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for i, line in enumerate(fh):
            if line.startswith("!series_matrix_table_begin"):
                table_start = i + 1
                break
            if line.startswith("!"):
                key = line.split("\t", 1)[0]
                vals = [v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]]
                meta.setdefault(key, []).append(vals)

    sample_ids = meta["!Sample_geo_accession"][0]
    group_row  = meta["!Sample_characteristics_ch1"][0]
    labels = []
    for v in group_row:
        if re.search(normal_pat, v, re.IGNORECASE):
            labels.append("Normal")
        elif re.search(npc_pat, v, re.IGNORECASE):
            labels.append("NPC")
        else:
            labels.append("UNKNOWN")

    expr = pd.read_csv(path, sep="\t", skiprows=table_start, comment="!",
                       index_col=0, low_memory=False).dropna(how="all")
    expr.index.name = "probe_id"
    return expr[sample_ids], pd.Series(labels, index=sample_ids, name="group")


def read_annotation(path, id_col, symbol_col):
    """Return a probe -> gene-symbol table from a GPL annotation file.

    The header rows begin with '#'; the column header is the first line that
    does not. Multi-gene probes keep their composite symbol (for example
    'ITGB6 /// LOC100505984') and are matched as a whole-word substring in
    probes_for_gene(), so a probe that reports ITGB6 alongside another locus is
    still found.
    """
    header_line = None
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for i, line in enumerate(fh):
            if not line.startswith("#"):
                header_line = i
                break
    annot = pd.read_csv(path, sep="\t", skiprows=header_line, low_memory=False,
                        on_bad_lines="skip", encoding_errors="ignore")
    annot = annot[[id_col, symbol_col]].rename(
        columns={id_col: "probe_id", symbol_col: "gene_symbol"})
    annot = annot.dropna(subset=["gene_symbol"])
    annot["probe_id"]    = annot["probe_id"].astype(str)
    annot["gene_symbol"] = annot["gene_symbol"].astype(str)
    return annot[annot["gene_symbol"].ne("nan")]


# ---------------------------------------------------------------------------
# Probe selection and statistics
# ---------------------------------------------------------------------------
def probes_for_gene(annot, gene, present):
    """Probe ids annotated to `gene` and present on the expression matrix.

    Whole-word match, so 'ITGB6' matches 'ITGB6' and 'ITGB6 /// LOC100505984'
    but not a longer symbol that merely contains those characters.
    """
    pat = re.compile(rf"(^|\W){re.escape(gene)}($|\W)")
    hit = annot["gene_symbol"].apply(lambda s: bool(pat.search(s)))
    return [p for p in annot.loc[hit, "probe_id"] if p in present]


def select_probe(expr, annot, gene, expected=None):
    """Collapse a gene to one probe by highest mean expression across samples.

    If `expected` is given (from SELECTED_PROBE) it is checked against the
    probe the rule actually picks, so the recorded table cannot drift away
    from what the code does.
    """
    candidates = probes_for_gene(annot, gene, set(expr.index.astype(str)))
    if not candidates:
        raise ValueError(f"{gene}: no probe on this array")
    chosen = expr.loc[candidates].mean(axis=1).idxmax()
    if expected is not None and chosen != expected:
        raise ValueError(f"{gene}: rule picked {chosen}, table records {expected}")
    return chosen


def welch_deg(expr, labels):
    """Per-probe Welch t test of NPC vs normal, BH-adjusted across all probes.

    log2FC is mean(NPC) - mean(normal) on the log2 scale. The BH adjustment is
    taken over every probe on the array, so the adjusted p of ITGAV and ITGB6
    is a genome-wide value, which is what Table S1 and the volcano report.
    """
    norm = labels[labels == "Normal"].index
    npc  = labels[labels == "NPC"].index
    Xn, Xt = expr[norm].to_numpy(float), expr[npc].to_numpy(float)

    log2fc = np.nanmean(Xt, axis=1) - np.nanmean(Xn, axis=1)
    tstat, pval = stats.ttest_ind(Xt, Xn, axis=1, equal_var=False, nan_policy="omit")
    pval = np.asarray(pval, float)

    padj = np.full_like(pval, np.nan)
    ok = ~np.isnan(pval)
    padj[ok] = multipletests(pval[ok], method="fdr_bh")[1]

    return pd.DataFrame({
        "probe_id":    expr.index.astype(str),
        "mean_normal": np.nanmean(Xn, axis=1),
        "mean_NPC":    np.nanmean(Xt, axis=1),
        "log2FC":      log2fc,
        "t_stat":      np.asarray(tstat, float),
        "p_value":     pval,
        "padj_BH":     padj,
    })


def targeted_stats(expr, labels, probe):
    """Group means, SEMs, Welch p and Mann-Whitney p for one probe."""
    norm = expr.loc[probe, labels[labels == "Normal"].index].astype(float).dropna()
    npc  = expr.loc[probe, labels[labels == "NPC"].index].astype(float).dropna()
    tstat, t_p = stats.ttest_ind(npc, norm, equal_var=False)
    _,     mw_p = stats.mannwhitneyu(npc, norm, alternative="two-sided")
    return {
        "N_normal":    len(norm),
        "N_NPC":       len(npc),
        "mean_normal": norm.mean(),
        "mean_NPC":    npc.mean(),
        "log2FC":      npc.mean() - norm.mean(),
        "t_p":         t_p,
        "mw_p":        mw_p,
        "SEM_normal":  norm.std(ddof=1) / np.sqrt(len(norm)),
        "SEM_NPC":     npc.std(ddof=1) / np.sqrt(len(npc)),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    summary = []
    for cohort, cfg in CONFIG.items():
        expr, labels = read_series_matrix(cfg["matrix"], cfg["normal_pat"],
                                          cfg["npc_pat"])
        if (labels == "UNKNOWN").any():
            raise ValueError(f"{cohort}: {int((labels=='UNKNOWN').sum())} "
                             "samples matched neither normal nor NPC")
        if not cfg["is_log2"]:
            expr = np.log2(expr.where(expr > 0, np.nan))

        annot = read_annotation(cfg["annotation"], cfg["id_col"], cfg["symbol_col"])
        annot = annot[annot["probe_id"].isin(expr.index.astype(str))]

        # Per-probe DEG across the whole array -> genome-wide BH p, and the
        # volcano source table.
        deg = welch_deg(expr, labels).merge(
            annot.drop_duplicates("probe_id"), on="probe_id", how="left")
        deg["is_DEG_up"]   = (deg["padj_BH"] < PADJ_THRESHOLD) & (deg["log2FC"] >  LOG2FC_THRESHOLD)
        deg["is_DEG_down"] = (deg["padj_BH"] < PADJ_THRESHOLD) & (deg["log2FC"] < -LOG2FC_THRESHOLD)
        deg.sort_values("padj_BH").to_csv(f"{cohort}_full_DEG.csv", index=False)

        padj_by_probe = dict(zip(deg["probe_id"], deg["padj_BH"]))
        for gene in GENES:
            probe = select_probe(expr, annot, gene, SELECTED_PROBE[cohort][gene])
            s = targeted_stats(expr, labels, probe)
            summary.append({
                "Dataset":    cohort,
                "Gene":       gene,
                "Probe":      probe,
                "N_normal":   s["N_normal"],
                "N_NPC":      s["N_NPC"],
                "mean_normal": round(s["mean_normal"], 3),
                "mean_NPC":    round(s["mean_NPC"], 3),
                "log2FC":      round(s["log2FC"], 3),
                "t_p":         s["t_p"],
                "t_padj_BH":   padj_by_probe[probe],   # genome-wide BH value
                "mw_p":        s["mw_p"],
                "SEM_normal":  round(s["SEM_normal"], 3),
                "SEM_NPC":     round(s["SEM_NPC"], 3),
            })

    pd.DataFrame(summary).to_csv("avb6_cohort_summary.csv", index=False)
    print("wrote avb6_cohort_summary.csv and <cohort>_full_DEG.csv")


if __name__ == "__main__":
    main()
