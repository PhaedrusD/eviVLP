#!/usr/bin/env python3
"""fusion_report.py <structure.pdb> <psfgen script>

Report on the fused particle after 'Minimize Fusion'.

1. The length of every new peptide bond: the C of the coat protein's last
   residue to the N of the added protein's first residue. An amide C-N bond is
   about 1.33 A. Exits 1 if any bond is longer than 1.6 A.

2. The closest contact between the heavy atoms of an added protein and the
   heavy atoms around it (the capsid and the other added proteins). The two
   residues on each side of a new peptide bond are bonded neighbours and are
   left out of that pair. When the structure is <name>_min.pdb and <name>.pdb
   is beside it, the same figure is given for the structure before
   minimization. The placement search only rejects orientations with atoms
   closer than 0.5 A, so close contacts are expected before minimization and
   should be gone after it. This part never changes the exit status.
"""
import math
import os
import sys

LIMIT = 1.6      # longest acceptable new peptide bond, A
CLOSE = 2.0      # heavy atoms closer than this after minimization are flagged, A


def read_links(pgn):
    """[(coat seg, [coat resids]), (added seg, [added resids])] per 'patch LINK' line."""
    links = []
    for line in open(pgn):
        w = line.split()
        if len(w) == 6 and w[0] == 'patch' and w[1] == 'LINK':
            (cs, c1), (_, c2), (ns, n1), (_, n2) = (x.split(':') for x in w[2:6])
            links.append(((cs, [c1, c2]), (ns, [n1, n2])))
    return links


def bond_lengths(pdb, links):
    want = {(cs, cr[1], 'C') for (cs, cr), _ in links} | {(ns, nr[0], 'N') for _, (ns, nr) in links}
    xyz = {}
    for line in open(pdb):
        if line.startswith(('ATOM', 'HETATM')):
            key = (line[72:76].strip(), line[22:26].strip(), line[12:16].strip())
            if key in want:
                xyz[key] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    lengths = []
    for (cs, cr), (ns, nr) in links:
        try:
            lengths.append((math.dist(xyz[(cs, cr[1], 'C')], xyz[(ns, nr[0], 'N')]), cs, ns))
        except KeyError:
            sys.exit(f"{pdb}: cannot find {cs}:{cr[1]}:C or {ns}:{nr[0]}:N")
    return sorted(lengths)


def closest_contacts(pdb, links):
    """(closest distance, description, number of heavy-atom pairs closer than CLOSE)."""
    import numpy as np
    seg, resid, resname, name, xyz = [], [], [], [], []
    for line in open(pdb):
        if line.startswith(('ATOM', 'HETATM')):
            n = line[12:16].strip()
            if n.startswith('H'):          # hydrogens are not counted
                continue
            seg.append(line[72:76].strip()); resid.append(line[22:26].strip())
            resname.append(line[17:21].strip()); name.append(n)
            xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    seg = np.array(seg); resid = np.array(resid); xyz = np.array(xyz)
    added = {ns for _, (ns, _) in links}
    is_added = np.isin(seg, sorted(added))
    best = (float('inf'), '')
    n_close = 0
    for (cs, cres), (ns, nres) in links:
        mine = np.where(seg == ns)[0]
        if len(mine) == 0:
            continue
        # surroundings: the capsid, and the added proteins not yet compared with this one
        lo, hi = xyz[mine].min(0) - 4.0, xyz[mine].max(0) + 4.0
        env = np.where(((~is_added) | (seg > ns)) & (xyz >= lo).all(1) & (xyz <= hi).all(1))[0]
        if len(env) == 0:
            continue
        junction_env = (seg[env] == cs) & np.isin(resid[env], cres)
        junction_mine = np.isin(resid[mine], nres)
        for start in range(0, len(mine), 200):
            part = mine[start:start + 200]
            d = np.linalg.norm(xyz[part][:, None, :] - xyz[env][None, :, :], axis=2)
            d[np.ix_(junction_mine[start:start + 200], junction_env)] = np.inf
            n_close += int((d < CLOSE).sum())
            i, j = np.unravel_index(np.argmin(d), d.shape)
            if d[i, j] < best[0]:
                a, b = part[i], env[j]
                best = (float(d[i, j]),
                        f"{seg[a]} {resname[a]} {resid[a]} {name[a]} to {seg[b]} {resname[b]} {resid[b]} {name[b]}")
    return best[0], best[1], n_close


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    pdb, pgn = sys.argv[1], sys.argv[2]
    links = read_links(pgn)
    if not links:
        sys.exit(f"{pgn}: no 'patch LINK' lines")

    lengths = bond_lengths(pdb, links)
    long_ones = [x for x in lengths if x[0] > LIMIT]
    print(f"{pdb}: {len(lengths)} new peptide bond(s)")
    print(f"  shortest {lengths[0][0]:.2f} A, longest {lengths[-1][0]:.2f} A (an amide C-N bond is about 1.33 A)")
    if long_ones:
        print(f"  {len(long_ones)} bond(s) longer than {LIMIT} A, for example "
              f"{long_ones[-1][1]} to {long_ones[-1][2]}: {long_ones[-1][0]:.2f} A")
    else:
        print("  all bonds closed")

    try:
        d, where, n = closest_contacts(pdb, links)
        print(f"  closest heavy-atom contact of an added protein with its surroundings: {d:.2f} A ({where})")
        print(f"  heavy-atom pairs closer than {CLOSE:.1f} A: {n}")
        before = pdb[:-len('_min.pdb')] + '.pdb' if pdb.endswith('_min.pdb') else ''
        if before and os.path.exists(before):
            d0, _, n0 = closest_contacts(before, links)
            print(f"  before minimization ({before}): closest contact {d0:.2f} A, pairs closer than {CLOSE:.1f} A: {n0}")
        if d < CLOSE:
            print(f"  NOTE: heavy atoms closer than {CLOSE:.1f} A remain; look at that contact before using the structure")
    except Exception as e:      # the bond report above must not depend on this part
        print(f"  (close-contact check skipped: {e})")

    if long_ones:
        sys.exit(1)


if __name__ == '__main__':
    main()
