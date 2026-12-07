# Does the modified residue behave like a protein residue?

EVI describes a modified residue with two force fields: CHARMM36m on the
protein side and CGenFF on the side of the molecule that was attached. This
folder holds the test of the protein side. An **unmodified** amino acid is
passed through the EVI residue pipeline as if it were a modified one, and the
result is compared with the same amino acid in CHARMM36m, which is the known
answer.

## What is compared

For lysine, cysteine and tyrosine, in the blocked dipeptide
acetyl-X-N-methylamide (gas phase, OpenMM):

| name | residue description |
|---|---|
| `c36` | CHARMM36m, `RESI LYS` / `CYS` / `TYR` of `top_all36_prot.rtf` |
| `evi` | the residue written by the current pipeline |
| `cgq` | the current pipeline without `backbone_charges.py`: the backbone atoms keep the charges CGenFF gave the capped molecule |
| `before` | the pipeline at commit `fd7ca0e`, before the corrections of 2026-12-07 |

The input to the pipeline is CGenFF's own description of each capped amino acid
(`RESI LYE`, `CYE`, `TYE` in `chemical_modification/data/evivlp_cgenff_residues.rtf`),
written as `naa.str` / `naa.pdb`. It then goes through the commands the GUI runs
for *Create Novel Amino Acid*. The hydrogens beyond the attachment atom (HZ1-3
of lysine, HG1 of cysteine, HH of tyrosine) are not in the rename map; they
keep their CGenFF types and play the part of the attached molecule, so the
residue has real cross-force-field terms at that bond. One adaptation is
needed for lysine: the map types NZ as an amide nitrogen, which is right for a
lysine that has reacted, and the test types it as the ammonium nitrogen (`NH3`)
of unmodified lysine.

## Results (2026-12-07)

Terms in the blocked dipeptide. `evi` has the same terms as CHARMM36m; `before`
lacked the CMAP term and two impropers.

| | bonds | angles | dihedrals | impropers | CMAP |
|---|---|---|---|---|---|
| Lys, `c36` and `evi` | 33 | 60 | 77 | 4 | 1 |
| Lys, `before` | 33 | 60 | 77 | 2 | 0 |
| Cys, `c36` and `evi` | 22 | 37 | 44 | 4 | 1 |
| Tyr, `c36` and `evi` | 33 | 55 | 73 | 4 | 1 |

Cys and Tyr `before` could not be simulated: the amide hydrogen kept CGenFF type
`HGP1`, and the angle `C NH1 HGP1` to the previous residue has no parameters.

Relaxed phi/psi map, 15 degree grid (576 points), difference from CHARMM36m in
kcal/mol, each map relative to its own lowest point. "Low region" is the set of
points within 5 kcal/mol of the CHARMM36m minimum (47 points for Lys, 195 for
Cys, 161 for Tyr).

| | RMS, all points | RMS, low region | largest, low region |
|---|---|---|---|
| Lys `evi` | 0.38 | 0.04 | 0.10 |
| Lys `cgq` | 1.63 | 0.63 | 1.56 |
| Lys `before` | 5.81 | 0.94 | 2.27 |
| Cys `evi` | 0.37 | 0.29 | 0.85 |
| Cys `cgq` | 1.62 | 1.78 | 2.53 |
| Tyr `evi` | 0.06 | 0.05 | 0.10 |
| Tyr `cgq` | 2.30 | 2.01 | 3.37 |

Forces on 1000 frames of a 200 ps trajectory at 300 K run with CHARMM36m: RMS
difference from the CHARMM36m force, in kcal/mol/A, and as a percentage of the
RMS CHARMM36m force (38-39 kcal/mol/A on these atoms).

| | backbone of X (N, HN, CA, HA, C, O) | both peptide links (CY, OY, N, HN, C, O, NT, HNT) |
|---|---|---|
| Lys `evi` | 0.26 (0.7%) | 0.29 (0.7%) |
| Lys `cgq` | 1.14 (3.0%) | 1.42 (3.7%) |
| Lys `before` | 7.44 (19.5%) | 6.58 (17.0%) |
| Cys `evi` | 0.21 (0.5%) | 0.02 (0.0%) |
| Cys `cgq` | 1.07 (2.8%) | 1.39 (3.6%) |
| Tyr `evi` | 0.05 (0.1%) | 0.07 (0.2%) |
| Tyr `cgq` | 1.46 (3.8%) | 1.42 (3.7%) |

What remains for `evi` comes from the side chain: CGenFF's charges on CE and
its hydrogens in lysine (0.126 and 0.09 against 0.21 and 0.05), and the thiol
torsion CT1-CT2-S-H in cysteine, which is a cross-force-field term in this test
(CGenFF 0.24/0.15/0.27 kcal/mol for n = 1/2/3, CHARMM36m 0.20/0.65/0.22).

`results/` holds the maps (`*_maps.npz`), every number above (`*_report.json`)
and the figure (`phi_psi_maps.*`).

## Checking a run folder

`check_modified_residue.py <run folder>` checks the `RESI NAA` of any EVI run:
that every bonded term has parameters, that its backbone terms are the same as
in the native residue, and what charges its backbone atoms carry. For the
TEMPO-lysine residue of case study 1, built from the same CGenFF output:

```
before: parameters found; backbone terms DIFFERENT from LYS (no CMAP, no improper at N or C)
after:  parameters found for all 80 bonds, 153 angles, 222 dihedrals, 5 impropers, 1 CMAP term
        backbone terms identical to LYS (18 bond, 30 angle, 32 dihedral, 4 improper, 1 cmap)
        backbone charges N -0.470, HN +0.310, CA +0.070, HA +0.090, C +0.510, O -0.510
```

## Running it

Needs Python 3 with NumPy and OpenMM (`pip install openmm`; 8.6.1 was used),
`g++`, and an EVI run folder for the force-field files
(`top_all36_prot.rtf`, `par_all36m_prot.prm`, `par_all36_cgenff.prm`).
VMD, NAMD and CGenFF are not needed.

```
FF=~/eviVLP_run          # run folder with the force-field files
OUT=~/hybrid_test        # scratch folder

python3 native_through_pipeline.py $FF $OUT/after
python3 native_through_pipeline.py $FF $OUT/cgq --cgenff-backbone-charges
python3 native_through_pipeline.py $FF $OUT/before --git fd7ca0e

python3 compare_native.py $FF $OUT $OUT/work build
python3 compare_native.py $FF $OUT $OUT/work scan      # about 2-4 min per residue
python3 compare_native.py $FF $OUT $OUT/work maps      # about 2-6 min per residue
python3 compare_native.py $FF $OUT $OUT/work forces
python3 compare_native.py $FF $OUT $OUT/work report

python3 check_modified_residue.py ~/eviVLP_run
```

## How the dipeptide is built

`charmm_build.py` assembles the dipeptide from the residue definition and
`PRES ACED` / `PRES CT3` of `top_all36_prot.rtf`, which stand in for the
previous and the next residue. A term that involves a neighbour (`-C`, `+N`) is
included only if the residue definition lists it, as in psfgen, so a residue
written without a CMAP line gets no CMAP term. Angles and dihedrals are
generated from the bonds; `python3 charmm_build.py file.psf` checks that
generator against a PSF written by psfgen (identical for the 4650 angles and
6855 dihedrals of the TMV coat-protein monomer). The residue keeps its own
charges on C and O. Starting coordinates come from the reference residues
(`lys.pdb`, `cys.pdb`, `tyr.pdb`), so the chirality is that of the EVI
templates (improper N-C-CA-CB = +121 to +122 degrees, the L form).

The relaxed map holds phi (CY-N-CA-C) and psi (N-CA-C-NT) with a harmonic
restraint and minimises everything else. Each point is then re-minimised
starting from any neighbouring point that reached a lower energy, until no
point improves, so the map does not depend on the order the points were
visited in.
