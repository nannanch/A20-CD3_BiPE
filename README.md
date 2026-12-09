# An avb6-Directed Bispecific Protein Engager for Nasopharyngeal Carcinoma 🔬

Analysis code and source data for the accompanying paper.

## About the project

Nasopharyngeal carcinoma overexpresses the integrin avb6. This project designs
and tests a bispecific protein engager, A20/aCD3, built to redirect cytotoxic
T cells against it: a short avb6-binding peptide joined by a flexible linker to
an antibody fragment that grips the CD3e subunit of the T-cell receptor. One
arm holds the tumour cell, the other holds the T cell, and the two together are
meant to force a synapse between them.

The work asks two questions that are answered with different tools.

The first is about the molecule. Engagers are designed as modular constructs,
on the assumption that each arm binds independently of the other. Simulation of
the engager alone, bound to each antigen separately, and bound to both at once
tests that assumption directly, by comparing states that differ only in whether
a second antigen is present. It does not hold: engaging CD3e measurably
strengthens the tumour-binding interface, and a calculation performed on the
whole molecule cannot see the effect because large opposing contributions
cancel.

The second is about the cell. Antigen abundance has two components, how many
cells carry the target and how much each one carries, and an averaged
measurement conflates them. Across a panel of nasopharyngeal carcinoma lines
and an isogenic knockdown pair, killing tracks the fraction of antigen-positive
cells and is comparatively insensitive to antigen density on those cells.

## What is in this deposit

| Folder | Holds |
|---|---|
| `01_transcriptomic_analysis/` | Python scripts reproducing the public-cohort expression analysis |
| `02_md_simulation/` | AMBER and cpptraj inputs and Python analyses for every simulation and energy in the paper |
| `03_results/` | Every number plotted in the paper, one workbook per figure |

Each folder has its own `README.md`, and that is where the detail lives: what
each script does, the conventions it follows, the software versions, and the
caveats that apply to its numbers.

To check a number, open `03_results/`; each workbook starts with a `00_INDEX`
sheet naming the panel every other sheet serves. To see how a number was
produced, open the code folder that made it.

Greek letters are written with Latin ones throughout these files, so the
integrin reads `avb6` and the CD3 epsilon chain reads `CD3e`. This keeps every
file readable in a plain text editor on any machine.

## What is not included

**Raw flow cytometry and microscopy files.** The gated values, replicate-level
measurements and statistics are all in `03_results/`. The original FCS and
image files are available on request.

## Contact

Questions about the deposit, and requests for the trajectories or the raw
instrument files, should go to [email](mailto:nanchaiyariti123@gmail.com) or the corresponding author.
