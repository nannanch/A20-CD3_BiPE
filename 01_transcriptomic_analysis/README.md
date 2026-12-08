# Transcriptomic analysis scripts 🧬

This folder holds the analysis and figure scripts behind the public-cohort
expression work in *An avb6-directed bispecific protein engager for
nasopharyngeal carcinoma: dual engagement strengthens the tumor-binding arm in
silico, and antigen prevalence limits cytotoxicity in vitro*.

These two scripts reproduce the differential-expression table and the
expression figure that open the experimental results: the integrin avb6 subunit
genes ITGAV and ITGB6 compared between nasopharyngeal carcinoma and normal
nasopharyngeal tissue, across three independent public microarray cohorts.

## How to read this folder

There are two scripts. `01_deg_expression.py` does the analysis and writes the
tables; `02_plot_figures.py` draws the figures from those tables. Run them in
that order. Each begins with a header saying what it does, what it reads, what
it writes, and which figure or table it feeds, and both carry a single CONFIG
block near the top that holds every per-cohort choice in one place.

**One generalized script per step.** The three cohorts sit on three different
array platforms and are labeled in three different ways, but they are not
handled by three separate scripts. Each cohort is one entry in the CONFIG
dictionary, and the code does not special-case any cohort by name. The one
genuine difference in handling, that GSE13597 is deposited on a linear scale
and is log2-transformed while the other two are already on a log2 scale, is a
single `is_log2` flag in that dictionary. Reading the CONFIG block tells you
everything that differs between cohorts.

---

## 1. What was analyzed

Three publicly available microarray cohorts, each comparing NPC tumor tissue
with normal nasopharyngeal tissue, downloaded from the Gene Expression Omnibus:

| Cohort | Platform | Array | Normal | NPC |
|---|---|---|---|---|
| GSE12452 | GPL570 | Affymetrix HG-U133 Plus 2.0 | 10 | 31 |
| GSE53819 | GPL6480 | Agilent SurePrint G3 | 18 | 18 |
| GSE13597 | GPL96 | Affymetrix HG-U133A | 3 | 25 |

Each cohort is read from two files exactly as GEO serves them: a **series
matrix** holding the expression values and the sample metadata, and a **GPL
platform annotation** mapping probes to gene symbols. No pre-processing is
applied beyond what is stated here. Expression values are taken as deposited,
which for GSE12452 and GSE53819 is already a log2 scale (RMA and Agilent
quantile, respectively) and for GSE13597 is a linear scale that the analysis
script log2-transforms.

Sample groups are assigned by matching the `Sample_characteristics_ch1` field
against two regular expressions per cohort, one for normal and one for NPC,
named in the CONFIG block. A sample that matches neither is labeled UNKNOWN and
stops the run, so a mislabeled cohort cannot pass through silently.

## 2. Software

| Component | Version |
|---|---|
| Python | 3.9 or later |
| numpy, pandas, scipy, statsmodels | any recent release |
| matplotlib | any recent release |

The two scripts import only these libraries. They were last run on the versions
shipped with the analysis environment and depend on no behavior specific to a
single release.

---

## 3. The scripts

### `01_deg_expression.py`

The analysis. For each cohort it reads the series matrix and the platform
annotation, assigns samples to groups, collapses each gene to a single probe,
and runs the differential-expression tests. It writes:

| File | Contents |
|---|---|
| `<cohort>_full_DEG.csv` | every probe on the array, with log2 fold change, Welch t statistic, raw p and Benjamini-Hochberg-adjusted p |
| `avb6_cohort_summary.csv` | the six ITGAV and ITGB6 rows that make up Table S1 |

Three choices in this file are worth stating plainly, because they are the ones
that change the numbers.

**Probe collapse.** A gene is often measured by several probes. The one kept is
the probe with the highest mean expression across all samples on that array.
The chosen probe per gene per cohort is also written out in the `SELECTED_PROBE`
table in the file, and the code checks the recorded probe against the one the
rule actually selects at run time, so the table cannot drift away from the code.

**The adjusted p is genome-wide.** The Benjamini-Hochberg adjustment is taken
over every probe on the array, not over the two genes of interest. So the
adjusted p reported for ITGAV and ITGB6 is their rank among all probes, which
is the value Table S1 and the volcano use. This matters most for GSE13597,
where ITGAV has a large fold change (1.94) but a non-significant adjusted
Welch p (0.69); with only three normal samples the genome-wide correction is
severe. The Mann-Whitney p on the same comparison, reported alongside, remains
significant, and the point is made in the Supporting Information rather than
hidden.

**Two tests, on purpose.** The Welch t test is the primary test and the source
of the adjusted p. The Mann-Whitney U test is reported beside it as a
distribution-free check that does not assume normality, which is a reasonable
precaution at these sample sizes. Both are two-sided.

### `02_plot_figures.py`

The figures. Each of the three panels is selected by a command-line argument,
so the three can be sized and placed independently in the final figure.

```
python3 02_plot_figures.py boxplot            # ITGAV and ITGB6, per cohort
python3 02_plot_figures.py forest             # log2FC with 95% CI, all six
python3 02_plot_figures.py volcano GSE12452   # then GSE53819, GSE13597
```

| Argument | Produces | Feeds |
|---|---|---|
| `boxplot` | log2 expression of ITGAV and ITGB6, NPC vs normal, one row per cohort, BH-adjusted Welch p per panel | main expression figure |
| `forest` | log2 fold change with 95 percent CI, all six cohort-gene comparisons on one axis | main expression figure |
| `volcano <cohort>` | genome-wide differential expression for one cohort, ITGAV and ITGB6 marked | GSE12452 in the main figure; GSE53819 and GSE13597 in the Supporting Information |

Two things about the figure script are worth knowing.

**The box-plot points are re-read from the series matrices.** The per-probe DEG
table cannot supply the individual sample values the box plot scatters, so the
box-plot function re-reads the chosen probe of each gene straight from the
series matrix, by the same logic `01_deg_expression.py` uses. The figure is
therefore reproducible from the deposited inputs alone, without a separate
per-sample export.

**The forest CI comes from the summary table.** The 95 percent interval on each
fold change is 1.96 times the standard error of the difference of means, and
that standard error is rebuilt from the two per-group SEMs in
`avb6_cohort_summary.csv` as `sqrt(SEM_normal^2 + SEM_NPC^2)`. So the figure
needs only the summary table, not the full per-probe output.

The volcano thins its non-significant cloud to 8,000 points by default, for a
smaller vector file; the setting is `volcano_ns_downsample` in the CONFIG block,
and setting it to `None` plots every probe. Only the gray, non-significant
points are ever thinned; every significant probe and both highlighted genes are
always drawn.

---

## 4. Which script produces which figure

| Figure or table | Source |
|---|---|
| Main expression figure, box plots | `02_plot_figures.py boxplot` |
| Main expression figure, forest plot | `02_plot_figures.py forest` |
| Main expression figure, volcano | `02_plot_figures.py volcano GSE12452` |
| Supporting volcanoes | `02_plot_figures.py volcano GSE53819`, `... GSE13597` |
| Table S1 | `avb6_cohort_summary.csv`, from `01_deg_expression.py` |

The panel letters are left out of this table because the final figure layout is
assembled separately; the mapping above is by content.

## 5. What is not included, and why

The input files themselves are not redeposited here. All six are public and are
downloaded unchanged from the Gene Expression Omnibus under their accession
numbers, three series matrices and three GPL platform annotations, named in the
CONFIG block of `01_deg_expression.py`. Depositing a copy would only risk a
version drifting from the record at GEO, which is the authoritative source.

No cohort-driver script is included. The CONFIG dictionary already carries each
cohort as one entry and the code loops over it, so there is no shell loop to
show and nothing a loop would hide.
