#!/usr/bin/env python3
"""placement_contacts.py: the contact figures reported for Case Study 2.

Run it in the evi-gen run folder (default ~/eviVLP_run_genetic) after
'Process PDB', 'Run Selected Option', 'Display PDB' and 'Minimize Fusion'.
Needs NumPy and SciPy.

    python3 placement_contacts.py survey   [--n 100000]
        How many orientations of the added protein pass a distance test of a
        given size. Uses P2.pdb (the protein at its starting position) and
        partial_capsid.xyz, the same files the placement search reads, and
        the search's own rotation scheme and boundary sphere. The random
        numbers come from NumPy with a fixed seed, not from the search's
        generator, so the orientations are not the ones the search tried.

    python3 placement_contacts.py contacts
        Contacts between each added protein and the capsid in capsid.pdb
        (before Minimize Fusion) and capsid_min.pdb (after), for heavy atoms,
        with the two residues on each side of a new peptide bond left out.
        Also the change in the added protein's backbone.
"""
import sys
import numpy as np
from scipy.spatial import cKDTree

CENTRE, RADIUS = np.array([73.88699, 0.0, 0.0]), 122.0     # boundary sphere of the Qbeta search


def read_xyz(path):
    lines = open(path).read().split('\n')
    n = int(lines[0].split()[0])
    el = np.array([l.split()[0] for l in lines[2:2 + n]])
    return el, np.array([[float(v) for v in l.split()[1:4]] for l in lines[2:2 + n]])


def read_pdb(path):
    seg, res, name, xyz = [], [], [], []
    for l in open(path):
        if l.startswith('ATOM'):
            seg.append(l[72:76].strip()); res.append(int(l[22:26])); name.append(l[12:16].strip())
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return np.array(seg), np.array(res), np.array(name), np.array(xyz)


def rotation(al, be, ga):
    """The matrix built in rotate_matrix_external.cpp from three angles."""
    ca, sa, cb, sb, cg, sg = np.cos(al), np.sin(al), np.cos(be), np.sin(be), np.cos(ga), np.sin(ga)
    return np.array([[cb * cg, cb * sg, -sb],
                     [sa * sb * cg - ca * sg, sa * sb * sg + ca * cg, sa * cb],
                     [ca * sb * cg + sa * sg, ca * sb * sg - sa * cg, ca * cb]])


def survey(n_wanted):
    el, cap = read_xyz('partial_capsid.xyz')
    _, _, _, prot = read_pdb('P2.pdb')
    pivot = prot[0].copy()
    rel = prot - pivot
    near = np.linalg.norm(cap - pivot, axis=1) < np.linalg.norm(rel, axis=1).max() + 6
    heavy_tree, all_tree = cKDTree(cap[near][el[near] != 'H']), cKDTree(cap[near])
    d0, _ = heavy_tree.query(pivot)
    print(f"added protein: {len(prot)} atoms; the atom it is rotated about is {d0:.2f} A from the nearest capsid heavy atom")
    rng = np.random.default_rng(12345)
    tried, rows = 0, []
    while len(rows) < n_wanted:
        for al, be, ga in rng.random((4000, 3)) * 2 * np.pi:
            tried += 1
            x = rel @ rotation(al, be, ga).T + pivot
            if (np.linalg.norm(x - CENTRE, axis=1) <= RADIUS).any():
                continue                                    # fails the boundary test
            rows.append((heavy_tree.query(x)[0].min(), all_tree.query(x)[0].min()))
            if len(rows) >= n_wanted:
                break
    heavy, anyatom = np.array(rows).T
    n = len(heavy)
    print(f"rotations tried: {tried}; passed the boundary test: {n}")
    for label, d, cut in (("every atom at least 0.5 A from every capsid atom (the search's test)", anyatom, 0.5),
                          ("the same at 1.0 A", anyatom, 1.0),
                          ("heavy atoms only, 1.0 A", heavy, 1.0), ("heavy atoms only, 1.5 A", heavy, 1.5),
                          ("heavy atoms only, 2.0 A", heavy, 2.0), ("heavy atoms only, 2.5 A", heavy, 2.5)):
        k = int((d >= cut).sum())
        print(f"  {label:70s} {k:6d}  ({100 * k / n:.2f}%)")
    print(f"largest closest heavy-atom contact found: {heavy.max():.2f} A")


def letters(n):
    s = ''
    while n >= 0:
        s, n = chr(65 + n % 26) + s, n // 26 - 1
    return s


def superposed_rmsd(p, q):
    pc, qc = p - p.mean(0), q - q.mean(0)
    u, _, vt = np.linalg.svd(pc.T @ qc)
    rot = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    return np.sqrt(((pc @ rot - qc) ** 2).sum(1).mean())


def contacts():
    added_names = [letters(i) for i in range(240, 300)]      # segments of the added proteins
    cuts = (1.0, 1.5, 2.0, 2.5, 3.0)
    before = None
    for label, path in (("before Minimize Fusion", "capsid.pdb"), ("after Minimize Fusion", "capsid_min.pdb")):
        seg, res, name, xyz = read_pdb(path)
        heavy = np.array([not n.startswith('H') for n in name])
        is_added = np.isin(seg, added_names)
        coat = np.where(~is_added & heavy)[0]
        tree = cKDTree(xyz[coat])
        print(f"{label} ({path}):")
        for s in sorted(set(seg[is_added])):
            mine = np.where((seg == s) & heavy)[0]
            n1 = np.where((seg == s) & (res == 1) & (name == 'N'))[0][0]
            c_term = np.where(~is_added & (res == 132) & (name == 'C'))[0]
            fused = seg[c_term[np.argmin(np.linalg.norm(xyz[c_term] - xyz[n1], axis=1))]]
            dists = []
            for a, hits in zip(mine, tree.query_ball_point(xyz[mine], cuts[-1])):
                for k in hits:
                    b = coat[k]
                    if seg[b] == fused and res[b] >= 131 and res[a] <= 2:
                        continue                              # the covalent junction
                    dists.append(np.linalg.norm(xyz[a] - xyz[b]))
            dists = np.array(dists)
            counts = ", ".join(f"<{c:.1f} A: {int((dists < c).sum())}" for c in cuts)
            print(f"  {s} on chain {fused}: closest {dists.min():.2f} A; pairs {counts}")
        if before is not None:
            for s in sorted(set(seg[is_added])):
                dom = (seg == s) & (name == 'CA') & (res >= 9)
                print(f"  {s}: Z-domain CA atoms (residues 9-66), RMSD after superposition {superposed_rmsd(before[dom], xyz[dom]):.2f} A")
        before = xyz


if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] not in ('survey', 'contacts'):
        sys.exit(__doc__)
    if sys.argv[1] == 'survey':
        survey(int(sys.argv[sys.argv.index('--n') + 1]) if '--n' in sys.argv else 100000)
    else:
        contacts()
