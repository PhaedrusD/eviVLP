# Solvent exposure of the TEMPO nitroxide: kTMV (Lys158) vs nTMV (Tyr139)

Lumata et al. (J. Mater. Chem. B 2024, 12, 3273) attribute the better performance of
kTMV-TEMPO to a more exposed nitroxide. This folder measures that on the structures
EVI builds. It is a **static** comparison: one minimised structure per rod, no
dynamics, no sampling of the linker.

## What you need

Two assembled rods, built with the same code and the same settings:

| Rod | GUI selections | Input fragment |
|---|---|---|
| kTMV | TMV, *Lysine* (K158) | `inputs/TEMPO.pdb` (after `fix_tempo_input.py` and CGenFF, as in the case-study README) |
| nTMV | TMV, *Tyrosine* (Tyr139) | `inputs/nTMV_tempo.pdb`, slots N1 / N2 / C1, H1 deleted |

Both use the same charge-override file (`inputs/nitroxide_overrides.prm` after
`inputs/map_override_atoms.py`). CGenFF names the atoms of the two residues
differently, so run the mapper again for each build; it rewrites the override file
in place and keeps the version it started from as `nitroxide_overrides.prm.premap`
(a backup, not the output). From each run take the **minimised** rod: the solvated PSF
`TMV_naa_capsid_wb.psf` with the NAMD output of `TMV_minimize.conf`
(`TMV_min_out.coor`); water and ions are ignored. Do not use the as-assembled
`TMV_naa_capsid.pdb`: it holds copies of one monomer, and the adduct of each subunit
overlaps the next turn of the rod (nitroxide oxygen 1.3 A from a neighbouring atom),
so every oxygen reads as buried until the rod is minimised.

Python 3 with `numpy`, `scipy`, `MDAnalysis` and, for the figure, `matplotlib`.

## Run

```
python3 nitroxide_sasa.py \
    --run kTMV <kTMV run>/TMV_naa_capsid_wb.psf <kTMV run>/TMV_min_out.coor \
    --run nTMV <nTMV run>/TMV_naa_capsid_wb.psf <nTMV run>/TMV_min_out.coor \
    --attach NZ,CE2 --out sasa
```

`--attach NZ,CE2` names the protein-side atom where the adduct starts (first match
in each residue), which switches on the adduct and attachment-atom SASA. Output:
`sasa_subunits.csv` (one row per subunit), `sasa_summary.txt`, `sasa.png`.

Lysine runs also modify the N-terminus (residue `NPC`). The script analyses only the
residue named by `--resname` (default `NAA`, the Lys158 / Tyr139 residue) and treats
`NPC` as part of the rod. If your run names the modified residue differently, pass
`--resname`.

## What is reported

For every modified residue: SASA of the nitroxide oxygen (A^2 and % of a free
oxygen, 107.2 A^2); SASA of the whole attached group; SASA of the attachment atom;
distance from the oxygen to the nearest TMV atom (the quantity in the paper's ESI
Fig. S2, here for one structure); distance from the rod axis. Summaries are mean and
SD over the **interior** subunits (17 trimmed from each end, `--trim`) and over all subunits, and, for two runs,
the ratio of the mean oxygen SASA.

SASA is Shrake-Rupley, 960 points, probe 1.4 A, Bondi radii; the other adducts and
all protein and RNA atoms occlude, water and ions do not. It was checked against
Biopython's `ShrakeRupley` with the same radii on a synthetic six-subunit system:
the oxygen agrees to 0.5 % and the adduct total to 0.5 %. VMD's `measure sasa` uses
its own radii, so absolute numbers differ slightly; for a VMD cross-check use the
same probe (1.4) and `-restrict` on the nitroxide oxygen of one subunit.

## Reading the result

- The rod is a finite 49-subunit segment and the adduct reaches the subunit one helical
  turn (about 17 subunits) along the rod. Subunits in the last turn have no such
  neighbour, so their nitroxide is artificially exposed; on the Lys158 test rod the
  oxygen SASA is near zero for subunits 0-31 and about 22-26 A^2 for 32-48, a step,
  not a slope. Quote the interior subunits (`--trim 17`, 15 of 49), and check the
  per-subunit CSV for the step.
- Every subunit carries the adduct in the same conformation (the one Minimize
  Monomer produced), so the spread over subunits reflects neighbours, not linker
  mobility, and it is not an error bar on the exposure of a real, flexible linker.
  The oxygen SASA of a single conformer of a flexible linker is one sample; the
  attachment-atom SASA, which does not depend on the linker, is the cross-check.
- State plainly if the kTMV oxygen is not the more exposed one; the script does not
  assume it.
- The oxygen SASA depends on the conformer supplied. `nTMV_tempo.pdb` is an extended
  conformer, so its linker projects from the rod surface; the `TEMPO.pdb` conformer
  lies along the surface. A difference between the rods therefore reflects those
  two conformers as much as the two sites, and it is not a test of the exposure
  reported from dynamics.
- CGenFF accepts the `nTMV_tempo.pdb` fragment with a parameter penalty of 115 and a
  charge penalty of 40.8, so its parameters are by analogy and unvalidated. The
  tyrosine alignment starts the azo C-N bond at 1.54 A (the C-C value of Table S4);
  it relaxes to 1.40 A in the minimised rod.
- The Tyr139 template (`chemical_modification/data/tmv_Y139.pdb`) names the ring so
  that `CE2`, the atom the GUI bonds to, is the solvent-exposed ortho carbon. The
  two ortho carbons are chemically equivalent; with the other naming the adduct is
  built into the subunit.
