#!/usr/bin/env python3
"""charmm_build.py

Small helper library for the hybrid-residue validation. It builds a blocked
dipeptide (acetyl-X-N-methylamide) from CHARMM residue definitions, in the
same way psfgen builds a residue inside a chain:

  * atoms, bonds, impropers and CMAP terms are read from the RESI block;
  * the neighbouring peptide groups come from PRES ACED and PRES CT3 of
    top_all36_prot.rtf, standing in for the previous and the next residue;
  * a term that names -C or +N is kept only if the residue definition lists
    it, so a residue written without a CMAP line gets no CMAP term;
  * angles and dihedrals are generated from the bonds (every bonded path),
    as psfgen's "regenerate angles dihedrals" does.

The residue keeps its own charges on C and O (PRES CT3 would reset them to
the standard values), because that is how the residue sits inside a protein.

check_autogen() tests the angle/dihedral generator against a PSF file that
psfgen wrote.
"""
import math
import numpy as np


def _strip(line):
    return line.split('!')[0].strip()


def parse_rtf(path):
    """Residues and patches of a CHARMM topology (or stream) file.

    Returns (residues, masses): residues[name] = dict(atoms=[(name, type,
    charge)], bonds=[(a, b)], impr=[(a, b, c, d)], cmap=[8 names]);
    masses[type] = mass.
    """
    residues, masses, cur = {}, {}, None
    for raw in open(path, errors='replace'):
        s = _strip(raw)
        if not s:
            continue
        p = s.split()
        key = p[0].upper()
        if key == 'MASS' and len(p) >= 4:
            masses[p[2].upper()] = float(p[3])
        elif key in ('RESI', 'PRES'):
            cur = dict(atoms=[], bonds=[], impr=[], cmap=[])
            residues[p[1].upper()] = cur
        elif key == 'END':
            cur = None
        elif cur is None:
            continue
        elif key == 'ATOM' and len(p) >= 4:
            cur['atoms'].append((p[1], p[2].upper(), float(p[3])))
        elif key in ('BOND', 'DOUBLE', 'TRIPLE'):
            n = p[1:]
            cur['bonds'] += list(zip(n[0::2], n[1::2]))
        elif key.startswith('IMPR'):
            n = p[1:]
            cur['impr'] += [tuple(n[i:i + 4]) for i in range(0, len(n) - 3, 4)]
        elif key == 'CMAP':
            cur['cmap'].append(tuple(p[1:9]))
    return residues, masses


def autogenerate(natom, bonds):
    """All angles and dihedrals implied by the bonds."""
    adj = [[] for _ in range(natom)]
    for a, b in bonds:
        adj[a].append(b)
        adj[b].append(a)
    angles = [(i, j, k) for j in range(natom)
              for x, i in enumerate(adj[j]) for k in adj[j][x + 1:]]
    dihedrals = []
    for j, k in bonds:
        for i in adj[j]:
            if i == k:
                continue
            for l in adj[k]:
                if l == j or l == i:
                    continue
                dihedrals.append((i, j, k, l))
    return angles, dihedrals


class Topology:
    """One molecule: names, types, charges and bonded term lists (0-based)."""

    def __init__(self):
        self.names, self.types, self.charges, self.resnames = [], [], [], []
        self.bonds, self.impropers, self.cmaps = [], [], []
        self.angles, self.dihedrals = [], []
        self.dropped = []

    def index(self, name):
        return self.names.index(name)

    def finish(self):
        self.angles, self.dihedrals = autogenerate(len(self.names), self.bonds)

    def write_psf(self, path, masses, title='blocked dipeptide'):
        def block(f, tuples, header, per_line):
            flat = [i + 1 for t in tuples for i in t]
            f.write(f"\n{len(tuples):10d} {header}\n")
            width = per_line * len(tuples[0]) if tuples else 8
            for s in range(0, len(flat), width):
                f.write(''.join(f"{v:10d}" for v in flat[s:s + width]) + '\n')
        with open(path, 'w') as f:
            f.write("PSF EXT CMAP XPLOR\n\n         1 !NTITLE\n")
            f.write(f"* {title}\n\n{len(self.names):10d} !NATOM\n")
            for i, (n, t, q, r) in enumerate(zip(self.names, self.types,
                                                 self.charges, self.resnames)):
                f.write(f"{i + 1:10d} {'A':<8s} {'1':<8s} {r:<8s} {n:<8s} "
                        f"{t:<6s} {q:10.6f} {masses[t]:13.4f} {0:11d}\n")
            block(f, self.bonds, '!NBOND: bonds', 4)
            block(f, self.angles, '!NTHETA: angles', 3)
            block(f, self.dihedrals, '!NPHI: dihedrals', 2)
            block(f, self.impropers, '!NIMPHI: impropers', 2)
            f.write("\n         0 !NDON: donors\n\n\n         0 !NACC: acceptors\n\n")
            f.write("\n         0 !NNB\n\n")
            z = [0] * len(self.names)
            for s in range(0, len(z), 8):
                f.write(''.join(f"{v:10d}" for v in z[s:s + 8]) + '\n')
            f.write("\n         1         0 !NGRP NST2\n         0         0         0\n")
            block(f, self.cmaps, '!NCRTERM: cross-terms', 1)
            f.write('\n')


NEIGHBOUR = {'-C': 'CY', '+N': 'NT', '-CA': 'CAY', '+CA': 'CAT'}


def blocked_dipeptide(resi, prot_rtf, resname='RES'):
    """acetyl-X-N-methylamide from a residue definition (see module text)."""
    aced, ct3 = prot_rtf['ACED'], prot_rtf['CT3']
    own = {a[0] for a in resi['atoms']}
    top = Topology()

    def add_atoms(atoms, rn):
        for n, t, q in atoms:
            top.names.append(n)
            top.types.append(t)
            top.charges.append(q)
            top.resnames.append(rn)

    add_atoms(aced['atoms'], resname)
    add_atoms(resi['atoms'], resname)
    add_atoms([a for a in ct3['atoms'] if a[0] not in own], resname)
    have = set(top.names)

    def resolve(names):
        out = [NEIGHBOUR.get(n, n) for n in names]
        return out if all(n in have for n in out) else None

    def add(kind, store, names, required=True):
        r = resolve(names)
        if r is None:
            if required:
                top.dropped.append((kind, names))
            return
        t = tuple(top.index(n) for n in r)
        if t not in store and t[::-1] not in store:
            store.append(t)

    for b in resi['bonds'] + aced['bonds'] + ct3['bonds']:
        add('bond', top.bonds, b)
    # impropers and CMAP that belong to the residue come from the residue
    # definition only; the patches contribute the terms centred on their atoms
    for i in resi['impr']:
        add('improper', top.impropers, i)
    for i in aced['impr'] + ct3['impr']:
        if i[0] not in own:
            add('improper', top.impropers, i)
    for c in resi['cmap']:
        add('cmap', top.cmaps, c)
    top.finish()
    return top


# ── coordinates ─────────────────────────────────────────────────────────────
def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - np.dot(b0, b1) * b1, b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def _methyl(c, parent, length=1.09):
    """Three hydrogens on carbon c, tetrahedral with respect to c-parent."""
    axis = (c - parent) / np.linalg.norm(c - parent)
    ref = np.cross(axis, [1.0, 0.0, 0.0])
    if np.linalg.norm(ref) < 0.1:
        ref = np.cross(axis, [0.0, 1.0, 0.0])
    ref /= np.linalg.norm(ref)
    out = []
    for k in range(3):
        ang = 2 * math.pi * k / 3
        perp = math.cos(ang) * ref + math.sin(ang) * np.cross(axis, ref)
        out.append(c + length * (math.cos(math.radians(70.5)) * axis
                                 + math.sin(math.radians(70.5)) * perp))
    return out


def dipeptide_coordinates(ref_pdb, top):
    """Starting coordinates from an EVI reference residue (lys/cys/tyr.pdb).

    The reference residues carry a formyl group on N (CX, OX, HX3) and an
    amide on C (NX, HX1, HX2). The formyl hydrogen and one amide hydrogen are
    replaced by methyl groups, which gives acetyl and N-methylamide. Only the
    side-chain and backbone geometry (and so the chirality) is taken from the
    file; every structure is energy-minimised before use.
    """
    xyz = {}
    for line in open(ref_pdb):
        if line.startswith(('ATOM', 'HETATM')):
            xyz[line[12:16].strip()] = np.array([float(line[30:38]),
                                                 float(line[38:46]),
                                                 float(line[46:54])])
    out = dict(xyz)
    for a, b in (('H', 'HN'), ('HN', 'H')):      # amide hydrogen, either name
        if a in xyz and b not in xyz:
            out[b] = xyz[a]
    out['CY'], out['OY'] = xyz['CX'], xyz['OX']
    u = xyz['HX3'] - xyz['CX']
    out['CAY'] = xyz['CX'] + 1.49 * u / np.linalg.norm(u)
    out['HY1'], out['HY2'], out['HY3'] = _methyl(out['CAY'], out['CY'])
    out['NT'] = xyz['NX']
    hx = sorted(('HX1', 'HX2'), key=lambda h: abs(dihedral(
        xyz['CA'], xyz['C'], xyz['NX'], xyz[h])))
    out['HNT'] = xyz[hx[0]]                       # cis to CA
    u = xyz[hx[1]] - xyz['NX']                    # trans to CA: next C-alpha
    out['CAT'] = xyz['NX'] + 1.45 * u / np.linalg.norm(u)
    out['HT1'], out['HT2'], out['HT3'] = _methyl(out['CAT'], out['NT'])
    missing = [n for n in top.names if n not in out]
    if missing:
        raise SystemExit(f"no coordinates for {missing} in {ref_pdb}")
    return np.array([out[n] for n in top.names])


# ── self-check against psfgen ───────────────────────────────────────────────
def read_psf_terms(path):
    """bonds, angles, dihedrals of a PSF file as sets of index tuples."""
    want = {'!NBOND': 2, '!NTHETA': 3, '!NPHI': 4}
    out, cur, n = {}, None, 0
    for line in open(path):
        hit = [k for k in want if k in line]
        if hit:
            cur, n = hit[0], want[hit[0]]
            out[cur] = []
            continue
        if cur and not line.strip():
            cur = None
        elif cur and '!' in line:
            cur = None
        elif cur:
            out[cur] += [int(x) - 1 for x in line.split()]
    def canon(flat, n):
        s = set()
        for i in range(0, len(flat), n):
            t = tuple(flat[i:i + n])
            s.add(min(t, t[::-1]))
        return s
    return (canon(out['!NBOND'], 2), canon(out['!NTHETA'], 3),
            canon(out['!NPHI'], 4))


def check_autogen(psf_path):
    """True if autogenerate() reproduces psfgen's angles and dihedrals."""
    bonds, angles, dihedrals = read_psf_terms(psf_path)
    natom = 1 + max(max(b) for b in bonds)
    a, d = autogenerate(natom, sorted(bonds))
    a = {min(t, t[::-1]) for t in a}
    d = {min(t, t[::-1]) for t in d}
    return a == angles and d == dihedrals, (len(angles), len(a),
                                            len(dihedrals), len(d))


if __name__ == '__main__':
    import sys
    for p in sys.argv[1:]:
        ok, n = check_autogen(p)
        print(f"{p}: psfgen angles {n[0]}, generated {n[1]}; "
              f"psfgen dihedrals {n[2]}, generated {n[3]}  ->  "
              f"{'identical' if ok else 'DIFFERENT'}")
