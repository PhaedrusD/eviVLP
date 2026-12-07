# Case Study 2: Qβ with the Staphylococcus aureus Z Domain

Reproduces the hybrid VLP system described in Brown, Fiedler, and Finn, *Biochemistry* **48**(47), 11155–11157 (2009), in which the IgG-binding Z domain of *S. aureus* protein A is fused to the C-terminus of the Qβ bacteriophage coat protein via an eight-residue spacer. Hybrid capsids form when the fusion protein is co-expressed with the wild-type coat protein, displaying the Z domain on the capsid exterior.

## Inputs

| File | Description |
|---|---|
| `2SPZ.pdb` | NMR solution structure of the Z domain (RCSB PDB 2SPZ, model 1 extracted) |
| `2SPZ_P8.pdb` | Z domain with an N-terminal (G₄S)G₃ spacer; the structure used as the GUI input |

The spacer is required. With the unmodified `2SPZ.pdb` the placement search finds no orientation free of steric overlap with the capsid (no atom pair closer than 0.5 Å); with the spacer it does. Use `2SPZ_P8.pdb`, not `2SPZ.pdb`, as the GUI input.

The Qβ coat protein templates are not duplicated here. `setup.sh` copies them from `genetic_modification/data/` into the genetic run folder: `fix_a.pdb`, `fix_b.pdb`, and `fix_c.pdb` (the three quasi-equivalent T=3 conformations), `QB_ready.pdb` (the chain the Z domain is aligned to), and `partial_capsid.xyz` (the neighbouring capsid the placement search must clear).

## Running it

After `./setup.sh` (see the top-level README):

```
cd ~/eviVLP_run_genetic && ./GGUI
```

1. **VLP & Protein Selection** tab: choose `QBeta` from the VLP-type drop-down menu, click **Select Protein File** and browse to `inputs/2SPZ_P8.pdb` in this folder, then click **Process PDB**. Leave the four **Advanced placement settings** (random seed −873, steric cutoff 0.50 Å, at most 100 scored orientations, boundary radius 122.0 Å) at the values shown to reproduce this case study; they are there for proteins the default search cannot place, and **Restore defaults** puts them back. The settings used are written to `placement_settings.txt`. This aligns the Z domain to the coat protein's C-terminus, searches for an orientation that clears the capsid, and writes `P2_nu.pdb`. It takes a few seconds.
2. **Processing** tab: choose the number of copies (6, 12, 20 or 60) from the drop-down menu and click **Run Selected Option**. This writes the 180 coat-protein chains, the fused copies, and the psfgen script `QB_capsid.pgn`. Only A-conformer chains carry the added protein, which is placed on the capsid exterior; 60 means every A-conformer chain.
3. Click **Display PDB**. VMD builds `capsid.psf` and `capsid.pdb` (the log is `QB_capsid_psfgen.log`) and then opens the capsid with the added proteins highlighted.
4. Click **Minimize Fusion**. NAMD minimizes the added proteins, the last three residues of the coat proteins that carry them, and the atoms psfgen had to guess, with every other atom fixed, and then reports the length of each new peptide bond and the closest heavy-atom contact of the added proteins with their surroundings (`capsid_fusion_report.txt`). It writes `capsid_min.pdb`; use it with `capsid.psf`. No water is involved, so it is quick: about 3 minutes in our test with 6 copies (12-core Apple silicon Mac, NAMD 3.0b5).
5. Optional: click **Solvate and Minimize**. VMD adds a water box (10 Å margin) and 0.2 M NaCl around `capsid_min.pdb`, and NAMD minimizes the whole periodic system (800 steps, then 1000 steps of dynamics at 0.5 fs). The solvated Qβ capsid has about 2.75 million atoms. In our test with 6 copies the whole step took under an hour on a 12-core Apple silicon Mac, of which NAMD took 29 minutes; the system was neutral and the run finished without errors.
6. Click **Get Files** to collect the structure and whichever minimization results exist in a zip archive named `capsid_files_<date>_<time>.zip`. After both minimization steps it holds `capsid.psf` and `capsid.pdb` (as built), `capsid_min.pdb` and `capsid_fusion_report.txt` (after **Minimize Fusion**), and `capsid_wb.psf`, `capsid_wb.pdb`, `capsid_wb_min.coor` and `capsid_wb_min.xsc` (the solvated system, its minimized coordinates, and its periodic cell).

If a step fails, the GUI says which one; the step's own output is in the Terminal window the GUI was started from.

### What the built structure contains

Every coat protein has the standard charged N-terminus, and every chain end that is not fused has the standard charged C-terminus. A coat protein that carries the Z domain has no free C-terminus: its last residue (Tyr132) is joined to the first residue of the added protein by an ordinary peptide bond.

The added protein starts with its N-terminal nitrogen 6 Å from the coat protein's C-terminal carbon (a shift along −x in the frame of the capsid), and the placement search rotates it about that nitrogen. The new peptide bond is therefore about 6 Å long in `capsid.pdb` (the CHARMM36m peptide C–N bond has one minimum, at 1.345 Å, so minimization draws the two atoms together). The search rejects only orientations with an atom pair closer than 0.5 Å, so the accepted orientation still has close contacts with the capsid: in our test the closest heavy-atom contact was 1.06 Å, with 10 heavy-atom pairs per copy closer than 2.0 Å. **Minimize Fusion** closes the bonds and removes those contacts; afterwards the closest heavy-atom contact was 2.68 Å, with none closer than 2.5 Å, and the Z-domain backbone had changed by 0.63 Å RMSD. Use `capsid_min.pdb`, not `capsid.pdb`, as the starting structure for dynamics. The report gives the bond lengths and the closest contact before and after, says so if a bond is still longer than 1.6 Å, and notes any heavy atoms still closer than 2.0 Å. In our test with 6 copies it began `capsid_min.pdb: 6 new peptide bond(s); shortest 1.32 A, longest 1.33 A`. The contact figures here and in the Supporting Information come from `analysis/placement_contacts.py` in this folder. With 60 copies, neighbouring added proteins can also overlap in the starting structure, because the placement search checks each copy against the capsid but not against the other copies; the report's closest contact covers those pairs too.

The force field is CHARMM36m throughout (`top_all36_prot.rtf`, `par_all36m_prot.prm`). The two segments are joined with CHARMM36's `LINK` patch, which also sets the backbone correction maps (CMAP) of the two residues that meet.

## Methodology

1. Obtain the Z domain starting structure from RCSB PDB entry **2SPZ**. 2SPZ contains 10 NMR conformers; extract model 1 (or the lowest-energy model) before further work.
2. Construct the fused sequence in FASTA format: Z domain sequence prepended (or appended, depending on construct orientation) by the chosen linker.
3. Predict the structure of the fused construct. Recommended tools:
   - **AlphaFold 3 server** ([alphafoldserver.com](https://alphafoldserver.com/)) — current state of the art, free tier
   - **ColabFold** ([github.com/sokrypton/ColabFold](https://github.com/sokrypton/ColabFold)) — runs AlphaFold 2 in Google Colab, no local install needed
   - **ESMFold** ([esmatlas.com](https://esmatlas.com/resources?action=fold)) — faster than AlphaFold for short sequences; lower accuracy on complex folds
   For short linkers attached to small, well-folded domains like the Z domain, any of these works. AlphaFold variants tend to predict flexible linkers as disordered, which is honest about the underlying physics.
4. Save the predicted structure as `2SPZ_P8.pdb` (or equivalent name) in this folder. Inspect the pLDDT scores around the linker — they will be low (~30–50), which is expected for a flexible peptide and not a problem for the downstream workflow.
5. Run the genetic modification GUI with `2SPZ_P8.pdb` as the protein insert and select Qβ as the capsid type. Set the number of fusion proteins to match the experimental condition being modeled (Brown et al. report ~6, ~20, or ~33 per particle depending on growth conditions).

## Scientific Record

Predictions in this case study were generated with AlphaFold2/ColabFold v1.6.1 on 6/11/26

## Limitations and assumptions

The original publication does not disclose the linker amino acid sequence beyond stating that it is an "octapeptide spacer." It is named CP8Z, perhaps it is **(Pro)₈** — a rigid, extended linker — based on the desire to project the Z domain away from the capsid surface for IgG binding. We preferred a flexible linker such as (G₄S)G₃ and it does not affect the downstream assembly workflow demonstrated here, only the predicted geometry of the unfused Z–linker–coat protein structure. Anyone reproducing this work with a definitive linker sequence (e.g., obtained from the corresponding author or the deposited pCCP8Z plasmid) can substitute that sequence at step 2 without other changes to the procedure. 

## Citation

Brown, S. D.; Fiedler, J. D.; Finn, M. G. Assembly of Hybrid Bacteriophage Qβ Virus-Like Particles. *Biochemistry* **2009**, *48* (47), 11155–11157. DOI: [10.1021/bi901306p](https://doi.org/10.1021/bi901306p). PMC: [PMC2799296](https://pmc.ncbi.nlm.nih.gov/articles/PMC2799296/).
