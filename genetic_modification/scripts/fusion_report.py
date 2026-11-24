#!/usr/bin/env python3
"""fusion_report.py <structure.pdb> <psfgen script>

Report the length of every new peptide bond: the C of the coat protein's last
residue to the N of the added protein's first residue. An amide C-N bond is
about 1.33 A. Exits 1 if any bond is longer than 1.6 A.
"""
import math
import sys

LIMIT = 1.6


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    pdb, pgn = sys.argv[1], sys.argv[2]

    links = []
    for line in open(pgn):
        w = line.split()
        if len(w) == 6 and w[0] == 'patch' and w[1] == 'LINK':
            links.append((tuple(w[3].split(':')), tuple(w[4].split(':'))))
    if not links:
        sys.exit(f"{pgn}: no 'patch LINK' lines")

    want = {(s, r, 'C') for (s, r), _ in links} | {(s, r, 'N') for _, (s, r) in links}
    xyz = {}
    for line in open(pdb):
        if line.startswith(('ATOM', 'HETATM')):
            key = (line[72:76].strip(), line[22:26].strip(), line[12:16].strip())
            if key in want:
                xyz[key] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))

    lengths = []
    for (cs, cr), (ns, nr) in links:
        try:
            lengths.append((math.dist(xyz[(cs, cr, 'C')], xyz[(ns, nr, 'N')]), cs, ns))
        except KeyError:
            sys.exit(f"{pdb}: cannot find {cs}:{cr}:C or {ns}:{nr}:N")
    lengths.sort()
    long_ones = [x for x in lengths if x[0] > LIMIT]
    print(f"{pdb}: {len(lengths)} new peptide bond(s)")
    print(f"  shortest {lengths[0][0]:.2f} A, longest {lengths[-1][0]:.2f} A (an amide C-N bond is about 1.33 A)")
    if long_ones:
        print(f"  {len(long_ones)} bond(s) longer than {LIMIT} A, for example "
              f"{long_ones[-1][1]} to {long_ones[-1][2]}: {long_ones[-1][0]:.2f} A")
        sys.exit(1)
    print("  all bonds closed")


if __name__ == '__main__':
    main()
