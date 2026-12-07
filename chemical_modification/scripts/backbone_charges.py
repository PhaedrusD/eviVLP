#!/usr/bin/env python3
"""
backbone_charges.py
Give the backbone atoms of the modified residue their CHARMM36 charges.

The residue is sent to CGenFF with small groups in place of its neighbours
in the chain (a formyl group on N and an amide on C; an aldehyde hydrogen on
C for the N-terminus model). CGenFF's charges for N, HN, CA, HA, C and O
therefore describe that capped molecule, not a residue inside a protein, and
they differ from the values every CHARMM36 amino acid shares:

    N -0.47   HN 0.31   CA 0.07   HA 0.09   C 0.51   O -0.51

Those shared values are what the CHARMM36 backbone terms (including the
phi/psi correction map, CMAP) were fitted with. The backbone atoms of the
modified residue already carry CHARMM36 atom types and bonded terms; this
script gives them the CHARMM36 charges as well, so that the backbone of the
modified residue is the CHARMM36 backbone in every respect.

The six CHARMM36 values add up to zero. Whatever the six CGenFF values added
up to (a few thousandths of an electron for a side-chain modification) is
moved onto CB, so the net charge of the residue does not change. The effect
on the phi/psi energy surface and on the backbone forces is measured in
validation/hybrid_residue/. (The CHARMM36 force field for non-standard amino
acids, Croitoru et al., J. Chem. Theory Comput. 2021, 17, 3554-3570, likewise
keeps the CHARMM36 backbone atom types and parameters and takes the side
chain from CGenFF.)

Run after charge_fix_naa.py / charge_fix_ntrm.py (which fold the cap charges
into N and C) and before apply_charge_overrides.py. Running it twice gives the
same result.

usage: python3 backbone_charges.py [clean.str]     (default nad.str)
Exits 1, leaving the file unchanged, if a backbone atom or CB is missing.
"""
import re
import sys

# RESI ALA ... VAL in top_all36_prot.rtf (all residues except Gly and Pro)
C36 = {'N': -0.47, 'HN': 0.31, 'CA': 0.07, 'HA': 0.09, 'C': 0.51, 'O': -0.51}
AMIDE_H = ('HN', 'H', 'HN1')          # name used by the reference residues
ANCHOR = 'CB'
ATOM_RE = re.compile(r'^(ATOM\s+\S+\s+\S+)(\s+[+-]?\d+\.\d+)')


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else 'nad.str'
    lines = open(path, errors='replace').readlines()

    # ATOM lines of the residue (the first RESI block only)
    atoms, in_resi = {}, False
    for i, line in enumerate(lines):
        p = line.split()
        if p[:1] == ['RESI']:
            if atoms:
                break
            in_resi = True
        elif in_resi and p[:1] == ['ATOM'] and len(p) >= 4:
            atoms[p[1]] = (i, float(p[3]))
        elif in_resi and p[:1] == ['END']:
            break

    amide_h = [h for h in AMIDE_H if h in atoms]
    target = {k: v for k, v in C36.items() if k != 'HN'}
    missing = [a for a in list(target) + [ANCHOR] if a not in atoms]
    if missing or len(amide_h) != 1:
        sys.exit(f"ERROR: {path}: backbone atom(s) not found: "
                 f"{missing or 'amide hydrogen (HN, H or HN1)'}. File unchanged.")
    target[amide_h[0]] = C36['HN']

    milli = lambda q: int(round(q * 1000))
    moved = sum(milli(atoms[a][1]) - milli(q) for a, q in target.items())
    new = {a: milli(q) for a, q in target.items()}
    new[ANCHOR] = milli(atoms[ANCHOR][1]) + moved
    before = sum(milli(q) for _, q in atoms.values())

    print(f"backbone charges of {path} set to the CHARMM36 values:")
    for a in ('N', amide_h[0], 'CA', 'HA', 'C', 'O', ANCHOR):
        i, old = atoms[a]
        q = new[a] / 1000
        m = ATOM_RE.match(lines[i])
        lines[i] = m.group(1) + f"{q:>{len(m.group(2))}.3f}" + lines[i][m.end():]
        note = '   (takes the difference)' if a == ANCHOR else ''
        print(f"  {a:<4s} {old:+.3f} -> {q:+.3f}{note}")
        atoms[a] = (i, q)
    after = sum(milli(q) for _, q in atoms.values())
    if after != before:
        sys.exit("ERROR: net charge changed; file unchanged.")
    open(path, 'w').writelines(lines)
    print(f"net charge {after / 1000:+.3f} (unchanged); {moved / 1000:+.3f} e moved onto {ANCHOR}")
    if abs(moved) > 50:
        print("  NOTE: more than 0.05 e was moved onto CB. CGenFF's backbone charges are\n"
              "        far from the protein values, which is expected for the N-terminus\n"
              "        residue (its carbonyl is modelled as an aldehyde) and unusual\n"
              "        otherwise.")


if __name__ == '__main__':
    main()
