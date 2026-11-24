#!/usr/bin/env python3
"""fusion_fixed_atoms.py <stem> <psfgen script>

Write <stem>_fix.pdb, the fixed-atom file for the "Minimize Fusion" step.

The coat proteins come from an experimental structure and are laid out by its
symmetry, so they must stay where they are. What has no such claim moves:

  * every atom of an added protein;
  * the last three residues of each coat protein that carries one, so the
    chain end can reach the new peptide bond;
  * every atom psfgen had to guess (hydrogens and terminal oxygens absent
    from the input structures). psfgen marks those with occupancy 0.

Fixed atoms get 1.00 in the B column, moving atoms 0.00 (NAMD: fixedAtomsCol B).
"""
import re
import sys

TAIL = 3    # residues at the C-terminal end of a fused coat protein that move


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    stem, pgn = sys.argv[1], sys.argv[2]

    added, tails = set(), {}
    for line in open(pgn):
        w = line.split()
        if len(w) == 6 and w[0] == 'patch' and w[1] == 'LINK':
            coat_seg, coat_last = w[3].split(':')
            added.add(w[4].split(':')[0])
            tails[coat_seg] = int(coat_last)
    if not added:
        sys.exit(f"{pgn}: no 'patch LINK' lines - nothing is fused, so there is nothing to minimize")

    n = moving = guessed = 0
    occupancies = set()
    out = []
    for line in open(stem + '.pdb'):
        if not line.startswith(('ATOM', 'HETATM')):
            out.append(line)
            continue
        line = line.rstrip('\n').ljust(76)
        seg = line[72:76].strip()
        resid = int(re.sub(r'[^0-9-]', '', line[22:26]) or 0)
        occ = line[54:60].strip()
        occupancies.add(occ)
        was_guessed = (float(occ or 1) == 0.0)
        free = (seg in added
                or (seg in tails and resid > tails[seg] - TAIL)
                or was_guessed)
        n += 1
        moving += free
        guessed += was_guessed
        out.append(line[:60] + ('  0.00' if free else '  1.00') + line[66:] + '\n')

    if n == 0:
        sys.exit(f"{stem}.pdb: no atoms")
    if guessed == 0:
        print("note: no atom is marked as guessed (occupancy 0); only the fused parts will move")
    with open(stem + '_fix.pdb', 'w') as f:
        f.writelines(out)
    print(f"{stem}_fix.pdb: {n} atoms, {moving} free to move, {n - moving} fixed "
          f"({len(added)} added protein(s), {len(tails)} coat-protein tail(s), "
          f"{guessed} guessed atom(s))")


if __name__ == '__main__':
    main()
