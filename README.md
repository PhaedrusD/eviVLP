# eviVLP

A toolkit for visualizing and preparing chemically and genetically modified virus-like particles (VLPs) for molecular dynamics simulation.

## Overview

Virus-like particles are self-assembled nanoparticles derived from viral capsid proteins, with applications in imaging, drug delivery, vaccines, and gene therapy. Experimental work with VLPs often involves modifying coat proteins to display additional proteins, peptides, or small molecules — modifications typically targeted to specific solvent-exposed residues.

Accurately modeling such modified VLPs at atomic resolution is non-trivial. It requires reproducing covalent bonding patterns, respecting steric constraints from the full capsid architecture, and producing topology and parameter files compatible with the simulation force field. eviVLP automates these workflows, including the often-difficult task of reconciling parameters across multiple force fields (e.g., CHARMM36 protein types alongside CGenFF small-molecule types).

## Workflows

The repository contains two project workflows, each built around a wxWidgets GUI:

- **`chemical_modification/`** — attach small drug-like molecules or imaging agents to specific coat-protein residues (Lys, Cys, Tyr, N-terminus). Automates novel amino acid construction, topology and parameter file generation, and cross–force field parameter handling, with hooks to CGenFF, VMD/psfgen, and NAMD.
- **`genetic_modification/`** — fuse an additional protein onto the C-terminus of coat proteins on the exterior of the Qβ capsid (6, 12, 20 or all 60 A-conformer subunits) or the TMV rod (all 49 subunits), join it with an ordinary peptide bond, and minimize the junction (CHARMM36m, NAMD), then optionally solvate and minimize the whole system.

## Repository structure

Each project contains:

- `src/` — C++ source (wxWidgets GUI and supporting code)
- `scripts/` — Python utilities invoked by the GUI
- `tcl/` — VMD / NAMD Tcl scripts
- `data/` — force-field files, structure templates and symmetry matrices (see "What is included" below)

## Quick start

```
git clone https://github.com/PhaedrusD/eviVLP.git
cd eviVLP
./setup.sh                          # run folders default to ~/eviVLP_run and ~/eviVLP_run_genetic; pass a path to choose
cd ~/eviVLP_run && ./GUI             # evi-chem: chemical modification GUI
cd ~/eviVLP_run_genetic && ./GGUI    # evi-gen: genetic modification GUI
```

`setup.sh` checks the build prerequisites (installing them with Homebrew on macOS when it can) and then sets up each GUI in its own flat run folder: it lays that project's `src/`, `scripts/`, `tcl/` and `data/` out side by side, builds the GUI and its helper programs there (the internal-coordinate generators for the chemical GUI, the placement programs `rotate` and `rotate_TMV` for the genetic GUI), and reports where it found VMD and NAMD. The two GUIs need separate folders because they use different files with the same names. Re-running `setup.sh` after a `git pull` refreshes the run folders without overwriting files you have edited there.

VMD and NAMD are located at startup — from `EVIVLP_VMD` / `EVIVLP_NAMD` if set, otherwise from the PATH, otherwise from the usual install locations (`/Applications/VMD*.app`, `~/Downloads/NAMD*`). The status log's first lines show which were chosen.

To update later: `git pull` in the clone, then `./setup.sh` again.

## Case studies

Two worked examples live in `case_studies/`, one per workflow. Each folder has its own `README.md` with the background, the step-by-step run, and notes on the choices made, plus an `inputs/` folder holding the files you load into the GUI.

```
cd case_studies/case_study1_TMV_TEMPO        # chemical modification: TEMPO spin label on TMV lysine
cat README.md                                # or open it in any editor / on GitHub
ls inputs/                                   # TEMPO.pdb is the drug; nitroxide_overrides.prm the charge-override file

cd ../case_study2_QB_zdomain                 # genetic modification: Z domain fused to the Qβ coat protein
cat README.md
ls inputs/                                   # 2SPZ_P8.pdb is the GUI input
```

If you are trying eviVLP for the first time, start with case study 1: it exercises the whole chemical-modification pipeline, and its `inputs/` folder is the test input referred to above. When the GUI asks for a file, browse to the `inputs/` folder of the case study; nothing needs to be copied into the run folder by hand.

## Requirements

Software you install:

- A C++17 compiler and wxWidgets 3.x (`brew install wxwidgets` on macOS)
- Python 3 (developed and tested with 3.11.8) with NumPy and Biopython (`pip install numpy biopython`); the genetic-modification GUI additionally needs MDAnalysis (`pip install MDAnalysis`)
- Open Babel (`brew install open-babel`) — converts the drug structure to MOL2
- VMD 1.9.4 or later (psfgen and viewing)
- NAMD 3.x (minimisation)

  On a Mac, download the VMD and NAMD builds that match your processor: **ARM64** for Apple silicon (M-series), **x86_64** for Intel. `uname -m` tells you which you have. The wrong one fails with "Bad CPU type in executable"; `setup.sh` and the GUI's startup log both check for this and say what to do. Any recent version works, installed anywhere normal.
- An account on the [CGenFF web service](https://cgenff.silcsbio.com/) — the GUI writes the MOL2 files, you upload them there and import the returned stream files

`setup.sh` checks and, on macOS, installs the first three, including the Python packages.

## What is included

You do not need to obtain any force-field files yourself, and none is stored in this repository. `setup.sh` downloads the official CHARMM36 archive (`toppar_c36_jul24.tgz`) from the [MacKerell lab](https://mackerell.umaryland.edu/charmm_ff.shtml) and builds, in the run folder, the CHARMM36m protein and water/ion files (`scripts/build_charmm36_files.py`) and eviVLP's CGenFF files (`scripts/build_cgenff_files.py`, which first checks that the CGenFF 4.6 files match the official release by SHA-256). `charmm36_source.txt` in the run folder records the archive and the checksums of the files taken from it. Setup rebuilds them when it is given a different archive, so pointing it at a newer CHARMM release (`EVIVLP_TOPPAR=/path/to/toppar_c36_<release>.tgz ./setup.sh`) updates them; the CGenFF part is pinned to release 4.6, the version eviVLP's residues were validated against. If the download fails, save `toppar_c36_jul24.tgz` in `~/Downloads` and re-run `./setup.sh`.

| Module | File | What it is |
|---|---|---|
| both | `top_all36_prot.rtf`, `par_all36m_prot.prm` *(built by setup.sh)* | CHARMM36m protein topology and parameters, copied unchanged from the MacKerell lab release |
| both | `par_water_ions.inp` *(built by setup.sh)* | CHARMM TIP3P water and ion parameters: the parameter section of the release's `toppar_water_ions.str`, with its SOD–CLA and POT–CLA NBFIX lines switched on |
| chemical | `par_all36_cgenff.prm` *(built by setup.sh)* | CGenFF 4.6 parameters plus Na⁺/Cl⁻ entries, with the NBFIX pair corrections against nucleic-acid, carbohydrate and lipid types removed (`filter_cgenff_nbfix.py`) so the file loads alongside the protein set in NAMD |
| chemical | `evivlp_cgenff_residues.rtf` → `top_all36_cgenff_CBD_template.rtf` *(built by setup.sh)* | CGenFF 4.6 topology with five corrections psfgen needs, the protein atom types the eviVLP residues share with CHARMM36m, and the eviVLP residues: `LYE`, `CYE`, `TYE` (modified Lys/Cys/Tyr scaffolds) and `BBQ`, `BBT` (the Qβ Ala1 and TMV Ser1 N-terminus models). **This is the modifiable topology.** Run Renaming regenerates the working `top_all36_cgenff_CBD.rtf` from it on every run, and Create Novel Amino Acid appends the run's `RESI NAA` / `RESI NPC` to that working copy — so edit the template in the run folder, never the working copy |
| chemical | `par_GUI_template.prm` | seed for `par_GUI.prm`, the per-run parameter file that collects the CGenFF-derived and cross-force-field terms the released sets lack; regenerated by Run Renaming. It holds eviVLP's own backbone cross-terms only; the CGenFF Lennard-Jones parameters come from `par_all36_cgenff.prm` |
| chemical | `qb_cp{1,2,3}.pdb`, `qb_cp*_{cys,lys}.pdb`, `tmv_Y139.pdb`, `tmv_K53_K68.pdb` | coat-protein chain templates (Qβ A/B/C conformers; TMV with the Tyr139 or native Lys53/Lys68 sites marked `NAA`) |
| chemical | `matrix.txt`, `matrix_TMV.txt` | BIOMT symmetry operators (60 for the Qβ capsid, 49 for the TMV rod) |
| chemical | `lys.pdb`, `cys.pdb`, `tyr.pdb`, `BBS_QB.pdb`, `BBS_TMV.pdb` | reference residue models (`RESI LYE`, `CYE`, `TYE`, `BBQ`, `BBT`) that the drug is oriented against and the patch is built on |
| chemical | `patch_ZAP_*_template.txt`, `conjugation_sites.dat` | patch templates per site type and the site registry |
| genetic | `TMV_template.pdb`, `fix_{a,b,c}.pdb`, `matrix.txt`, `matrix_TMV.txt` | coat-protein templates and symmetry operators |
| genetic | `QB_ready.pdb` | the Qβ coat protein (A conformer) that the added protein is aligned to; its C-terminal carbon (residue 132) is the attachment point |
| genetic | `partial_capsid.xyz`, `TMV_rod.xyz` | the surroundings the placement search checks for collisions: the part of the Qβ capsid within a 175 Å box around the attachment point (written by `tcl/trim_capsid.tcl` from an assembled capsid), and a 49-subunit TMV rod |

Files that are produced during a run — `one.mol2`, `naa.str`, `ntrm.str`, `nad.str`, `ntrm_clean.str`, `par_GUI.prm`, `top_all36_cgenff_CBD.rtf`, the filled `patch_maker_*.py` / `orient_place_drug_*.py` scripts, and every PSF/PDB the pipeline builds — are not tracked. The one input you supply is the drug or label structure as a PDB with all hydrogens; the case studies each provide one.

The CHARMM36m files that `setup.sh` builds (`top_all36_prot.rtf`, `par_all36m_prot.prm`, `par_water_ions.inp`) are the work of the MacKerell laboratory (charmm.org) and remain subject to their developers' terms; they are taken from the official archive on the user's computer and are not distributed here. `par_GUI_template.prm`, which is in the repository, consists of CHARMM36 protein-backbone terms re-typed to CGenFF atom names. CGenFF's own topology and parameter files (cgenff.com) are likewise obtained from their official source at install time and are not part of this repository. The repository does include output that the CGenFF program generated for specific molecules, namely the five residue definitions in `evivlp_cgenff_residues.rtf` (`LYE`, `CYE`, `TYE`, `BBQ`, `BBT`); that output is subject to the CGenFF terms of use. Please cite CHARMM36m (Huang et al., *Nat. Methods* 2017, 14, 71–73) and CGenFF (Vanommeslaeghe et al., *J. Comput. Chem.* 2010, 31, 671–690) in work that uses eviVLP. CGenFF parameters for new molecules come from the CGenFF web service under its own terms of use; commercial users need their own CGenFF access from SilcsBio.

## CGenFF parameterization

Small molecules added to a VLP are parameterized using the CHARMM General Force Field (CGenFF), the CHARMM family's parameter set for non-polymer organic molecules. CGenFF assigns atom types, partial charges, and bonded/non-bonded parameters from its primary library — derived from QM and condensed-phase data and continuously expanded as new fragments are parameterized — and from analogy-based assignments (with penalty scores) where direct parameters are not yet available. The CGenFF program reads a MOL2-format structure and produces a CHARMM-compatible stream (STR) file containing the residue topology together with any parameters not already in the current CGenFF release. 

eviVLP automates the structural preparation and bookkeeping around this step. After the user supplies the modifying small molecule, the program converts it to MOL2 format with Open Babel, writes the file to disk, and pauses. The user uploads the MOL2 file to the SilcsBio CGenFF web service ([cgenff.silcsbio.com](https://cgenff.silcsbio.com/)) and selects the returned STR file (or the downloaded .zip) in the GUI. The GUI then integrates the topology and parameters into the novel-amino-acid construction and merges them into a custom parameter file alongside the CHARMM36m protein terms.

This web step is the same on macOS and Linux; a local CGenFF installation is not required or used. Windows is not currently supported.

## Status

Version 1.0.0 is the version described in the accompanying manuscript, *EVI: A Graphical Tool for Building Modified Virus-Like Particles for Molecular Simulation*. The program is called EVI; this repository is eviVLP; the two interfaces are evi-chem (chemical modification) and evi-gen (genetic modification). Bug reports and requests are handled through the [issue tracker](https://github.com/PhaedrusD/eviVLP/issues).

## Authors

**Cary B. Darwin** and **Steven O. Nielsen**  
Department of Chemistry and Biochemistry, University of Texas at Dallas

## License

The eviVLP source code, scripts and documentation are released under the [MIT License](LICENSE), copyright The University of Texas at Dallas.

The MIT License does not cover the CHARMM force-field files or material derived from them. The CHARMM36m files that `setup.sh` downloads and builds belong to the MacKerell laboratory and remain subject to their developers' terms, as do `par_GUI_template.prm` (CHARMM36 values re-typed to CGenFF atom names) and the CGenFF program output in `evivlp_cgenff_residues.rtf` (see "What is included"). No CHARMM or CGenFF topology or parameter file is part of this repository. The protein structures come from the RCSB Protein Data Bank: the Qβ coat-protein templates from entry 1QBE (Golmohammadi et al., *Structure* 1996, 4, 543–554), the TMV templates from entry 2TMV (Namba et al., *J. Mol. Biol.* 1989, 208, 307–325), and the Z domain of case study 2 from entry 2SPZ (Tashiro et al., *J. Mol. Biol.* 1997, 272, 573–590).

## Citation

Until the article is published, please cite the archived release of this repository on Zenodo; `CITATION.cff` holds the citation details (GitHub shows them under "Cite this repository"). Please also cite CHARMM36m and CGenFF as described under "What is included".
