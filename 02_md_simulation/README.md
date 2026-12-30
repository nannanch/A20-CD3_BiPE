# Simulation and analysis scripts 👨🏻‍💻

This folder holds the input files and analysis scripts behind the molecular
dynamics and free energy work in *An avb6-directed bispecific protein engager
for nasopharyngeal carcinoma: dual engagement strengthens the tumor-binding arm
in silico, and antigen prevalence limits cytotoxicity in vitro*.

Everything you need to reproduce the computational figures is here.

## How to read this folder

The folders are numbered in the order the work was done, so reading them from
01 to 07 walks you through the whole pipeline: build the system, equilibrate it,
run it, then analyze it. Section 4 near the end of this file goes the other way
round. If you have a particular figure in front of you and want to know which
file produced it, start there.

Every input file begins with a header comment saying what it does, what it
reads, what it writes, and which figure or table it feeds. The headers also
record the handful of choices that are easy to get wrong, so it is worth
reading the header of a file before running it.

**One generalized input per analysis.** Several analyses were repeated over a
parameter that was swept: the interior dielectric constant, the interface
truncation radius, the sieve seed, each segment-against-antigen pair, or simply
each of the four systems. In every one of those cases you will find a single
input file with that parameter set to one documented value, and a header that
names all the values used. We have deliberately not included shell scripts that
drive the sweeps. The point of this deposit is to show how each calculation was
set up, not to re-run it.

---

## 1. What was simulated

Four systems. Each is an all-atom, explicit-solvent simulation of the same
bispecific protein engager (BiPE), caught in a different binding state:

| Key | State | Residues | Composition |
|---|---|---|---|
| `apo` | engager alone | 290 | BiPE |
| `binary_cd3` | CD3e-bound | 380 | BiPE + CD3e |
| `binary_integrin` | avb6-bound | 1377 | BiPE + integrin ectodomain |
| `ternary` | both antigens bound | 1467 | BiPE + integrin + CD3e |

**The BiPE and the integrin keep the same numbering in every system.** That is
what makes most of the atom masks in the analysis files portable from one
system to the next:

```
   1 -   20   A20FMDV2 peptide      NAVPNLRGDLQVLAQKVART
  21 -   28   G4S linker            TPAGGGGS
  29 -  268   OKT3 scFv
 269 -  290   Myc-His6 tag
 291 -  894   integrin av           (604 residues, from PDB 4UM9)
 895 - 1377   integrin b6           (483 residues, from PDB 4UM9)
```

**CD3e is the exception.** It sits immediately after whatever comes before it,
so where it lands depends on whether the integrin is in the topology at all:

```
1378 - 1467   CD3e, in the full ternary complex (BiPE + integrin + CD3e)
 291 -  380   CD3e, in the binary CD3e complex, and in the ternary once the
              integrin has been stripped
```

This one catches people out, so it is worth saying plainly: the mask `:291-380`
selects CD3e in the binary complex and in the stripped ternary, but in the full
ternary that same mask selects part of the integrin av subunit instead. Check
which topology a mask was written against before you reuse it. Every input file
states which system its masks belong to, in the `Note` line of its header.

Each system was run for 200 ns at 310 K, with coordinates written every 10 ps.
That gives 20,000 frames per system.

Three sampling windows are used downstream, and they are **not**
interchangeable. If you re-run an analysis over a different window you will get
a different number, so check which window applies before comparing anything:

- **50-200 ns** (frames 5001-20000, so 15,000 frames) for PCA, the free energy
  landscapes, DCCM, and the conformational clustering.
- **150-200 ns** (5,000 frames) for the solvation-model benchmark and the
  whole-molecule binding energies that come out of it.
- **The full 200 ns** for the segment-resolved binding energies, the contact
  analysis, and the interface geometry.

### Conventions that apply throughout

**Contacts.** A contact is a pair of heavy atoms within 5 angstrom, hydrogens
excluded from both masks. There are two deliberate exceptions, each flagged in
the header of the file that makes it: the arm-separation distance is a closest
approach, where the nearest atom is the relevant one whether or not it is a
hydrogen, and the interface truncation for the entropy benchmark selects a
region rather than counting contacts.

**Energetics.** Binding free energies are MM/PBSA at an interior dielectric
constant of 6, computed on topologies derived with `ante-MMPBSA.py` using
mbondi2 radii so that every term uses identical parameters. Uncertainties are
block statistics over **four consecutive 50 ns blocks** (0-50, 50-100, 100-150,
150-200 ns). Fifty-nanosecond blocks are used because the fourth block is then
exactly the 150-200 ns window that the whole-molecule and solvation-benchmark
calculations use, so segment and whole-molecule energies can be compared
without a sampling offset between them.

One analysis deliberately keeps 40 ns blocks: `S6B_block_energies` in the
Figure 4 workbook, which compares the A20FMDV2-integrin interface before and
after the 39 ns contact onset. Forty-nanosecond blocks bracket that transition;
fifty-nanosecond blocks would straddle it. That sheet is the only place in the
deposit where a 40 ns block appears, and its header says so.

**The resolution floor.** The segment calculations include twelve cross-control
pairings in which a segment is scored against an antigen it was not built to
bind. Nine of those make no significant van der Waals contact, with mean
|dE_vdW| below 2 kcal/mol, and should therefore return zero. The largest absolute
value any of them returns is 4.55 kcal/mol, and that is adopted as the empirical
resolution floor, +/-4.6 kcal/mol. It measures the numerical noise of the whole
pipeline, and differences smaller than it are not interpreted. Every energetic
claim in the paper is reported as a multiple of it.

The criterion is energetic rather than geometric, and the two do not coincide
exactly. One of the nine, the G4S linker against the integrin in the binary state,
comes within 5 Angstrom of the ectodomain in 54.8% of frames yet still returns
-1.72 kcal/mol. The pair that actually sets the floor, the Myc-His6 tag against the
integrin in the binary state, makes no contact in any frame at a mean closest
approach of 26.2 Angstrom. Per-pair contact numbers are in `4C_segment_energies`.

**MM/GBSA** appears in the solvation benchmark and nowhere else. It is
deposited so the benchmark can be checked, not because any result rests on it.

**One number that appears twice.** The A20FMDV2-integrin ddG is -15.10 kcal/mol
over the full trajectory and -25.99 kcal/mol over the terminal 150-200 ns
window. Both are correct. The full-trajectory value is the one every claim
rests on; the terminal-window value is computed only so that segment and
whole-molecule energies cover the same window. They differ because the binary
interface drifts, weakening from -88.76 to -68.90 kcal/mol across successive
50 ns blocks, while the ternary interface is stable, so the terminal window
reports the endpoint of an unconverged drift and overstates the effect.

## 2. Software

| Component | Version |
|---|---|
| AmberTools / CPPTRAJ | 6.24.0 |
| Amber MD engine | AMBER24, `pmemd.cuda` |
| Force field | ff19SB, TIP3P water |
| MMPBSA.py | from the AmberTools distribution |
| Python | 3.9 or later, with `numpy`, `matplotlib`, `MDAnalysis` |

---

## 3. Pipeline

### `01_system_preparation/`

Finding the disulfides, adding hydrogens, putting the complex in water, and
relaxing it in stages before any dynamics is run.

| File | Purpose |
|---|---|
| `01_check_ssbond.in` | measure the distance between cysteine residues of the S-S bond |
| `02_addH_fixssbonds.in` | add hydrogens and declare the disulfides found above |
| `03_a_minH.in`, `03_b_minH.job` | minimize the hydrogens only |
| `04_addWater.in` | solvate in a truncated octahedron and neutralize |
| `05_a_minWAT.in`, `05_b_minWAT.job` | minimize the solvent with the solute restrained |
| `06_a_minALL.in`, `06_b_minALL.job` | minimize everything together |

The order matters here. Minimizing hydrogens first, then water, then the whole
system, keeps the starting structure from being distorted by a clash that the
solvent would have relieved on its own.

### `02_equilibration_production/`

| File | Purpose |
|---|---|
| `min1.i` to `min4.i` | four-stage minimization, loosening the restraints at each stage |
| `heat.i` | heat from 0 to 310 K under restraint |
| `eq1.i`, `eq2.i` | equilibrate at constant volume, then at constant pressure |
| `md.i` | production: 2 ns per segment, Langevin thermostat (`ntt=3`, `gamma_ln=2.0`), 2 fs timestep, 310 K |
| `07_min_heat.qsub`, `08_runMD.qsub` | scheduler wrappers for our cluster |

Production was not run as one long job. It was run as 100 consecutive 2 ns
segments (`complex_md1.nc` through `complex_md100.nc`), which were then joined
into `sum_MD.nc`. The two `.qsub` files are specific to our queueing system and
will need editing for yours.

### `03_trajectory_analysis/`

| File | Produces | Feeds |
|---|---|---|
| `01_sumtotal.in` | joins the production segments into one trajectory | everything downstream |
| `02_rmsd.in` | RMSD of the BiPE, the whole complex, and the 5 Angstrom interface | Fig. 3B (top), 3C (top) |
| `03_radgyr.in` | radius of gyration and global RMSD | Fig. 3B (bottom) |
| `04_contact_5.in` | native and non-native interface contacts, plus minimum and maximum distance | Fig. 3C (middle), Fig. S6A |
| `05_hbond.in` | interface hydrogen bonds, 3.5 Angstrom donor-acceptor distance and 120 degree angle cutoff | Fig. 3C (bottom) |
| `06_rmsf.in` | per-residue fluctuation and per-atom beta factor | Fig. 5A |
| `07_interface_truncation.in` | the interface residue list at one truncation radius; run once per radius, from 5 to 15 Angstrom | Fig. S7 |
| `08_get_interface.sh` | turns that residue list into cpptraj masks | Fig. S7 |
| `09_sumMD-rms.in` | reduced, re-centered copy of the production trajectory in Amber mdcrd format | Primary Visualization |
| `10_arm_separation.in` | A20-to-scFv distance and linker span, in every frame | Fig. 4A |
| `11_contact_patches.in` | residue-level contact maps, one per segment | Fig. 4B, Table S3 |
| `12_contact_5_segments.in` | linker and tag contacts against both antigens | Fig. 4C |

**How contacts are counted, and why it matters.** Every contact in this paper
is a heavy-atom contact within 5 Angstrom. That is the `&!@H=` term you will see
on both masks of `04_contact_5.in` and of `11_contact_patches.in`, and it means
"within 5 Angstrom" carries one meaning throughout, whether the quantity is a
per-frame count or a residue-level patch.

If you drop the filter, per-frame counts come out roughly five times higher and
contact patches gain 14 to 33 percent more residues at their rim, because
hydrogens sit on the outside of each residue and extend the effective reach by
about 1 Angstrom. Neither convention is wrong, but they are not the same
quantity, so any re-analysis has to keep the filter to be comparable with the
paper. A 5 Angstrom heavy-atom cutoff already spans hydrogen bonds, at 2.8 to
3.2 Angstrom between donor and acceptor, and van der Waals contact at 3.4 to
4.0 Angstrom, so nothing physically relevant is excluded by it.

Two files deliberately do not apply the filter, and say so in their headers.
`10_arm_separation.in` reports the closest approach between the two arms, which
is made by whichever atom is nearest, hydrogens included; excluding them would
overstate the separation. `07_interface_truncation.in` selects a region to
truncate for the entropy calculation rather than counting contacts, and at a
10 Angstrom radius a hydrogen's reach does not change which residues are kept.
The rule is therefore: anything counted or defined as a contact uses heavy
atoms, while a closest-approach distance and a region selection use all atoms.

**`04_contact_5.in` and `11_contact_patches.in` are not the same measurement.**
The first counts contacts per frame; the second builds residue-level patches with
`savenonnative`, at stride 2. They share the 5 Angstrom heavy-atom definition but
they are separate runs, and their numbers do not match: for the binary OKT3
scFv-integrin pair the patch run reports a maximum of 712 contacts, above the 682
maximum anywhere in the per-frame series. `4C_segment_energies` quotes the
per-frame run and `4B_contact_counts` the patch run, so quote each for what it
measures and do not set one against the other.

**Two things that cannot be run in parallel.** `nativecontacts` normally runs
happily under `cpptraj.MPI`, which splits the work across frames. But it
refuses to do so when `savenonnative` is requested, and `savenonnative` is
required for the contact-patch definition. So `11_contact_patches.in` has to
run either serially or under OpenMP. Separately, `cluster` is not
frame-parallel at all, because it needs every frame at once to build the
distance matrix. Run it under `cpptraj.MPI` and each rank will cluster its own
chunk independently and hand back an answer that looks plausible and is wrong.

### `04_clustering/`

`centroid_cluster.in` does hierarchical agglomerative clustering with average
linkage, a cutoff of 2.0 Angstrom, `sieve 10 random`, on CA RMSD over residues
1-290, over the 50-200 ns window. It writes the cluster assignments, a summary
that carries the **centroid frame number** of each cluster, and the
representative structures themselves.

Those centroid frame numbers are worth pointing out, because the interface
geometry in Table S3 was measured on two of them: **frame 9175** for the binary
integrin complex and **frame 18753** for the ternary complex, each the centroid
of its most populated cluster. These are real trajectory frames, not averaged
coordinates, so the bond lengths and angles in them are physical.

The clustering was run twice per system, changing `sieveseed` and nothing else.
The two runs agree, which tells us the ensemble description does not depend on
which frames happen to seed the sieve. To be clear about what this is and is
not: these are two seeds applied to one trajectory, not two independent
simulation replicates.

### `05_pca/`

| File | Purpose |
|---|---|
| `strip_full.in`, `strip_a20.in`, `strip_okt3.in` | pull out CA-only trajectories over frames 5001-20000, for three different atom selections |
| `pca_full.in`, `pca_a20.in`, `pca_okt3.in` | combined PCA across all four states |

Three selections are analyzed separately:

- `full`, the BiPE core, residues 1-268 (804 coordinates)
- `a20`, the A20FMDV2 loop, residues 1-20
- `okt3`, the scFv scaffold, residues 29-268

Each `pca_*.in` file reads all four trajectories in the order **apo, CD3e,
integrin, ternary**, superposes them on one common reference (the first frame
read), builds a single covariance matrix from the pooled data, keeps **20
eigenvectors** (`vecs 20`), and projects onto PC1 and PC2. Doing it this way
rather than one PCA per state is what lets the four states be plotted on the
same axes. The projection file holds 60,000 rows: 15,000 per state, in the
order above.

**Do not compare PC coordinates between selections.** Each selection has its
own covariance matrix, so PC1 of `full` and PC1 of `a20` are different
directions that happen to share a name. Comparisons are valid between states
within one selection.

**A caveat on the variance fraction.** `vecs 20` stores 20 modes, so any
variance percentage computed from this output is a fraction of those 20 stored
modes, not of all 804. The 70.5 % we report for PC1 of the `full` selection is
on that basis, and the paper says so. If you want the fraction of total
variance instead, re-run `diagmatrix` without an `nmodes` limit.

### `06_energetics/`

| File | Purpose |
|---|---|
| `mmpbsa_enthalpy.in` | MM/PBSA and MM/GBSA enthalpy and solvation terms, with per-residue decomposition |
| `mmpbsa_segments.in` | the segment-resolved calculations |
| `mmpbsa_entropy.in` | normal-mode entropy on interface-truncated systems |
| `mmpbsa.job` | scheduler wrapper |

**The interior dielectric constant was swept, not assumed.** The solvation
benchmark covers seven parameterizations: generalized Born models `igb` = 2, 5
and 8, and Poisson-Boltzmann interior dielectrics `indi` = 1, 2, 4 and 6. Each
one is `mmpbsa_enthalpy.in` run again with that single value changed. The
benchmark is in the paper because the answer is not a formality. MM/GBSA fails
outright at the ternary integrin interface, where the polar solvation penalty
comes out above +1,600 kcal/mol. **Poisson-Boltzmann with `indi=6.0` was
adopted for every energy reported in the paper**, and that is the value set in
the deposited file.

**Two sampling protocols, on purpose.** The benchmark samples one stable window
densely: 5,000 frames at `interval=10`, giving 500 snapshots from 150-200 ns.
That is appropriate there, because the only question being asked is how the
solvation models behave relative to one another. The segment-resolved
calculations do the opposite and draw 200 snapshots spread uniformly across the
full 200 ns, so that drift can be measured and so that no window
preferentially samples one part of one trajectory. Where a segment value is
compared directly against a whole-molecule value, the segment value is
recomputed over the matched final window so that the two come from the same
frames.

**The segment-resolved runs.** This is the central analysis of the paper. The
BiPE is partitioned into its four segments and every segment is run against
every antigen, which comes to 16 calculations: four matched pairs, plus twelve
cross-controls in which a segment is paired with an antigen it was never
designed to engage and should therefore return zero. The segments are residues
1-20 (A20FMDV2), 21-28 (linker), 29-268 (scFv) and 269-290 (tag).

All sixteen use `mmpbsa_segments.in`. The only difference between runs is the
pair of masks, `receptor_mask` and `ligand_mask`, and the header of that file
lists every mask so you can see the full matrix in one place. Each receptor and
ligand topology is derived from the complex topology with `ante-MMPBSA.py`,
which matters: it means all sixteen calculations use identical parameters and
`mbondi2` radii, so the numbers can be compared against each other.

Nine of the twelve cross-controls make no significant van der Waals contact,
with mean |dE_vdW| below 2 kcal/mol. Their binding free energies should be zero and
instead span -4.27 to +4.55 kcal/mol. That spread is not noise to be explained
away, it is the measurement: it puts the resolution of the method at
+/-4.6 kcal/mol, and every difference reported in the paper is stated against that
floor. See section 1 for which of the nine does and does not touch its antigen.

### `07_python_analysis/`

Three scripts, none of which is part of the Amber distribution, which is why
they are here in full.

#### `fel_from_pca.py`

Builds free energy landscapes on the PC1/PC2 plane by Boltzmann inversion:

```
G(PC1, PC2) = -kB*T * ln[ P(PC1, PC2) / P_max ]
```

with kB*T = 0.6160 kcal/mol at 310 K, which sets the most populated bin of each
state to zero. All four states share one bin grid, and that is what makes the
four landscapes directly comparable rather than four separate pictures.

```
python3 fel_from_pca.py full      # then a20, then okt3
```

Four settings have to match for the output to reproduce the deposited grids:

| Setting | Value | Why |
|---|---|---|
| `n_bins` | 70 | bins per PC axis, shared across states |
| `range_pad` | 0.05 | padding on each side, as a fraction of the pooled data range |
| `min_count` | 3 | a bin holding one or two frames is treated as unvisited, because a free energy from a single frame is not meaningful |
| `g_ceiling` | 6.0 | unvisited bins, and anything above 6, read as 6 in the `_filled` grids; the `_nan` grids leave them blank instead |

Two output conventions will save you some confusion. First,
`MAT_<region>_<state>_filled.csv` is written with **PC2 down the rows and PC1
across the columns**, which is the transpose of the long-format
`fel_<region>_<state>.csv` table next to it. Second,
`00_MATRIX_DIMENSIONS.csv` records the **first and last bin centers**, not the
padded edges of the grid; the centers sit inside the edges by half a bin width.

Run on the deposited projections, this script reproduces all twelve grids to
within 5e-5 kcal/mol, which is simply the precision of the output format.

#### `pathway_entropy_from_pca.py`

Bounds the conformational entropy term that the MM/PBSA comparison omits. The reported ΔΔG is a difference between two binding states, so the cost of ordering the disordered A20 arm is incurred in both and cancels to first order; what survives is the difference between the two costs, along the two pathways by which A20 engages the integrin. Each is estimated in the quasi-harmonic approximation:

```
-T*dS = -(RT/2) * ln[ det C_bound / det C_free ]
```

with RT = 0.6160 kcal/mol at 310 K and C the covariance of the PC1/PC2 projections. Because the one standard deviation ellipse has area A = pi*sqrt(det C), this is the same as -RT*ln(A_bound/A_free) in the ellipse areas printed on Fig. 5B, so the pooled result can be checked against the figure without running anything: the rounded areas 38.2, 59.9, 17.6 and 5.3 give +1.016 kcal/mol against the +1.013 the script computes.

The difference is blocked into four equal windows of the 50-200 ns interval, because its sign, not its magnitude, is what decides whether it bears on the reported result. It comes out at +0.61 +/- 0.31 kcal/mol, approximately seven-fold below the 4.6 kcal/mol resolution floor and not resolved from zero.

**This is a bound, not a measurement.** It uses the two stored principal components, 69.8 % of the arm's variance, rather than a full 3N per-state covariance, and the quasi-harmonic form assumes each state is sampled around a single basin. The normal-mode entropies that would have measured the term directly did not converge across truncation radii (Fig. S7) and are not used.


#### `dccm.py`

Computes the dynamic cross-correlation of CA displacements:

```
C_ij = < dr_i . dr_j > / sqrt( < |dr_i|^2 > * < |dr_j|^2 > )
```

where dr_i is the displacement of residue i from its mean position. Every frame
is fitted to the first frame, the average structure is computed from that, and
then the fit is repeated onto the average before any correlation is taken. The
second pass matters for a flexible molecule, where the first frame is a poor
reference.

```
python3 dccm.py
```

**The difference maps are ternary minus each reference state**, not each state
minus apo. The one the paper relies on is ternary minus binary integrin: both
of those states have integrin bound and differ only in whether CD3e is also
engaged, so the difference isolates the effect of the second engagement event
and nothing else.

The apo state is reported for completeness but is not used quantitatively, and
it is worth saying why. Cross-correlation computed after rigid-body fitting of a
flexible two-domain molecule can produce anti-correlation between distant
regions that reflects the fitting rather than the dynamics. The apo state shows
that signature, so we do not draw conclusions from it.

The script also writes the analysis that the localization claim rests on.
`DCCM_A20_coupling_profile.csv` gives, for every residue, its mean change in
correlation with the A20 loop. `DCCM_segment_detection.csv` then scans that
profile for contiguous runs above a threshold, rather than us deciding in
advance where to look, and reports the whole-domain mean alongside as a
control. On the ternary-minus-binary-integrin comparison the scan finds three
runs, and only three, at every threshold from 0.25 to 0.35:

| Residues | mean change | max change |
|---|---|---|
| 39-46 | +0.365 | +0.384 |
| 111-120 | +0.366 | +0.415 |
| 143-145 | +0.402 | +0.438 |
| whole scFv domain (control) | **+0.013** | - |

The control line is the whole point of the table. Coupling does not rise across
the domain as a whole. It concentrates in three discrete segments.

---

## 4. Which script produces which figure

| Figure or table | Source |
|---|---|
| Fig. 3A | `04_clustering/centroid_cluster.in` |
| Fig. 3B (top) | `03_trajectory_analysis/02_rmsd.in` |
| Fig. 3B (bottom) | `03_trajectory_analysis/03_radgyr.in` |
| Fig. 3C (top) | `03_trajectory_analysis/02_rmsd.in` |
| Fig. 3C (middle) | `03_trajectory_analysis/04_contact_5.in` |
| Fig. 3C (bottom) | `03_trajectory_analysis/05_hbond.in` |
| Fig. 4A | `03_trajectory_analysis/10_arm_separation.in` |
| Fig. 4B, Table S3 | `03_trajectory_analysis/11_contact_patches.in` |
| Fig. 4C, 4D, Table S5 | `06_energetics/mmpbsa_segments.in` |
| Fig. 4C contact columns | `03_trajectory_analysis/12a`, `12b`, `12c` |
| Fig. 5A | `03_trajectory_analysis/06_rmsf.in` |
| Fig. 5B | `05_pca/`, then `07_python_analysis/fel_from_pca.py` |
| Fig. S3, Table S2 | `04_clustering/centroid_cluster.in` |
| Fig. S4, Table S4 | `06_energetics/mmpbsa_enthalpy.in` |
| Fig. S5, S6B | `06_energetics/mmpbsa_segments.in` |
| Fig. S6A | `03_trajectory_analysis/04_contact_5.in` |
| Fig. S7 | `03_trajectory_analysis/07_interface_truncation.in`, then `06_energetics/mmpbsa_entropy.in` |
| Fig. S8 | `06_energetics/mmpbsa_enthalpy.in`, the `&decomp` block |
| Fig. S9 | `07_python_analysis/dccm.py` |

## 5. What is not included, and why

Two kinds of script are deliberately absent.

The first are scripts that only partition an already-assembled, already
parameterized system into its component parts. They make no parameterization or
sampling choice, and nothing downstream depends on how the split was scripted.
The topologies they produce are fully specified by the residue ranges in
section 1, so you can rebuild any of them from that table alone.

The second are the shell loops that iterate an input file over the four
systems, the seven solvation parameterizations, the five truncation radii, the
two sieve seeds, or the sixteen segment-antigen pairs. These encode no
scientific choice at all. Every value such a loop would have substituted is
named in the header of the input file it belongs to, where it is easier to read
than it would be buried in a loop variable.
