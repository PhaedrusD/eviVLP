#!/usr/bin/env python3
"""check_modified_residue.py

Check the modified residue of an EVI run folder (RESI NAA, after "Create
Novel Amino Acid") against the CHARMM36m residue it was made from.

The residue is placed between an acetyl and an N-methylamide group, which
stand in for its neighbours in the chain, and three things are reported:

  1. whether every bonded term has parameters in the files a NAMD run loads
     (par_all36m_prot.prm, par_all36_cgenff.prm, par_GUI.prm and, if present,
     charge_overrides.prm). OpenMM stops on the first missing term, as NAMD
     does;
  2. whether the backbone terms (every bond, angle, dihedral, improper and
     CMAP term made only of backbone atoms, CB and the neighbouring peptide
     groups) are the same, with the same atom types, as in the native residue;
  3. the charges of the backbone atoms beside the CHARMM36 values.

usage: python3 check_modified_residue.py <run folder> [RESI name, default NAA]
"""
import sys
from pathlib import Path

from openmm import app

import charmm_build as cb
from compare_native import canon, prm_for_openmm

BACKBONE = {'CAY', 'HY1', 'HY2', 'HY3', 'CY', 'OY', 'N', 'HN', 'CA', 'HA', 'CB',
            'C', 'O', 'NT', 'HNT', 'CAT', 'HT1', 'HT2', 'HT3'}


def native_name(names):
    if 'NZ' in names:
        return 'LYS'
    if 'SG' in names:
        return 'CYS'
    if 'OH' in names and 'CZ' in names:
        return 'TYR'
    sys.exit("cannot tell which amino acid this residue was made from "
             "(no NZ, SG or OH/CZ atom)")


def backbone_terms(top):
    names = [canon(n) for n in top.names]
    out = set()
    for kind, terms in (('bond', top.bonds), ('angle', top.angles),
                        ('dihedral', top.dihedrals), ('improper', top.impropers),
                        ('cmap', top.cmaps)):
        for t in terms:
            if all(names[i] in BACKBONE for i in t):
                n = tuple(names[i] for i in t)
                ty = tuple(top.types[i] for i in t)
                if kind != 'improper' and n[::-1] < n:
                    n, ty = n[::-1], ty[::-1]
                out.add((kind, n, ty))
    return out


def main():
    run = Path(sys.argv[1])
    resname = sys.argv[2] if len(sys.argv) > 2 else 'NAA'
    prot, masses = cb.parse_rtf(run / 'top_all36_prot.rtf')
    masses.update(cb.parse_rtf(run / 'par_all36_cgenff.prm')[1])
    resi = cb.parse_rtf(run / 'top_all36_cgenff_CBD.rtf')[0].get(resname)
    if resi is None:
        sys.exit(f"no RESI {resname} in {run}/top_all36_cgenff_CBD.rtf")
    top = cb.blocked_dipeptide(resi, prot, resname)
    native = native_name(top.names)
    ref = cb.blocked_dipeptide(prot[native], prot, native)
    print(f"RESI {resname} in {run}: {len(resi['atoms'])} atoms, made from {native}, "
          f"net charge {sum(a[2] for a in resi['atoms']):+.3f}")

    # 1. parameters
    tmp = Path('/tmp') / f'check_{resname}'
    tmp.mkdir(exist_ok=True)
    top.write_psf(tmp / 'dipeptide.psf', masses)
    files = [run / 'top_all36_prot.rtf', run / 'par_all36m_prot.prm',
             run / 'par_all36_cgenff.prm',
             prm_for_openmm(run / 'par_GUI.prm', masses, tmp / 'par_GUI.prm')]
    if (run / 'charge_overrides.prm').exists():
        files.append(run / 'charge_overrides.prm')
    try:
        params = app.CharmmParameterSet(*map(str, files))
        app.CharmmPsfFile(str(tmp / 'dipeptide.psf')).createSystem(
            params, nonbondedMethod=app.NoCutoff)
        print(f"1. parameters: found for all {len(top.bonds)} bonds, {len(top.angles)} "
              f"angles, {len(top.dihedrals)} dihedrals, {len(top.impropers)} impropers, "
              f"{len(top.cmaps)} CMAP term")
    except Exception as e:
        print(f"1. parameters: MISSING - {type(e).__name__}: {e}")

    # 2. backbone terms
    a, b = backbone_terms(top), backbone_terms(ref)
    if a == b:
        count = {k: sum(1 for t in a if t[0] == k)
                 for k in ('bond', 'angle', 'dihedral', 'improper', 'cmap')}
        print(f"2. backbone terms: identical to {native} "
              f"({', '.join(f'{v} {k}' for k, v in count.items())})")
    else:
        print(f"2. backbone terms: DIFFERENT from {native}")
        for t in sorted(b - a):
            print(f"     only in {native}: {t[0]} {' '.join(t[1])} ({' '.join(t[2])})")
        for t in sorted(a - b):
            print(f"     only in {resname}: {t[0]} {' '.join(t[1])} ({' '.join(t[2])})")

    # 3. backbone charges
    q = {canon(n): c for n, _, c in resi['atoms']}
    q0 = {canon(n): c for n, _, c in prot[native]['atoms']}
    print("3. backbone charges (this residue / CHARMM36): "
          + ', '.join(f"{n} {q[n]:+.3f}/{q0[n]:+.2f}"
                      for n in ('N', 'HN', 'CA', 'HA', 'C', 'O', 'CB')))


if __name__ == '__main__':
    main()
