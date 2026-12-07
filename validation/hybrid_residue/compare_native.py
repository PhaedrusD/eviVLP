#!/usr/bin/env python3
"""compare_native.py

Compare an unmodified amino acid as the EVI pipeline writes it with the same
amino acid in the CHARMM36m protein force field, in a blocked dipeptide
(acetyl-X-N-methylamide, gas phase, OpenMM).

Three descriptions of each residue (X = Lys, Cys, Tyr):

  c36     CHARMM36m: RESI LYS / CYS / TYR of top_all36_prot.rtf
  evi     the residue written by the current EVI pipeline
          (native_through_pipeline.py <ff> <dir>/after)
  cgq     the same, but with the backbone atoms keeping the charges CGenFF
          gave the capped molecule
          (native_through_pipeline.py <ff> <dir>/cgq --cgenff-backbone-charges)
  before  the residue as an earlier version of the pipeline wrote it
          (native_through_pipeline.py <ff> <dir>/before --git <commit>)

Stages (each can be re-run; long stages stop after --budget seconds and
continue from where they stopped when called again):

  build   topologies, PSF files, starting coordinates, charge table
  scan    relaxed phi/psi map with c36 (15 degree grid, 576 points)
  maps    energies of the other descriptions on the c36 geometries, and
          their own relaxed maps
  forces  300 K trajectory with c36; forces from all three on each frame
  report  numbers for the tables (JSON and text)

usage: python3 compare_native.py <force-field dir> <pipeline dir> <work dir>
                                 <stage> [lys|cys|tyr] [--budget seconds]
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

import charmm_build as cb

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'chemical_modification' / 'data'
NATIVE = {'lys': 'LYS', 'cys': 'CYS', 'tyr': 'TYR'}
VARIANTS = ('c36', 'evi', 'cgq', 'before')
OTHERS = VARIANTS[1:]
GRID = np.arange(-180, 180, 15)
# OpenMM puts each CHARMM energy term in its own force group (0-6); the
# phi/psi restraint used for the scans is group 31 and is never counted.
FF_GROUPS = 0x7FFFFFFF
START = time.time()


def canon(name):
    return 'HN' if name == 'H' else name


def prm_for_openmm(src, known_types, dst):
    """Copy of par_GUI.prm that OpenMM can read.

    par_GUI.prm carries one Lennard-Jones line for a legacy atom type (HB) that
    the current force-field files no longer define. NAMD ignores it; OpenMM
    refuses the file. The copy leaves out NONBONDED lines for undefined types
    and changes nothing else.
    """
    out, nb = [], False
    for line in open(src):
        body = line.split('!')[0].split()
        if body and body[0].upper() in ('BONDS', 'ANGLES', 'DIHEDRALS', 'IMPROPERS',
                                        'IMPROPER', 'CMAP', 'NBFIX', 'END'):
            nb = False
        if nb and len(body) >= 4 and body[0].upper() not in known_types:
            try:
                float(body[1])
                continue                    # an LJ line for an undefined type
            except ValueError:
                pass
        if body and body[0].upper() == 'NONBONDED':
            nb = True
        out.append(line)
    open(dst, 'w').writelines(out)
    return dst


class Model:
    """One description of the blocked dipeptide, ready for energies."""

    def __init__(self, ffdir, pipedir, work, aa, variant):
        prot_rtf, masses = cb.parse_rtf(ffdir / 'top_all36_prot.rtf')
        masses.update(cb.parse_rtf(ffdir / 'par_all36_cgenff.prm')[1])
        if variant == 'c36':
            resi = prot_rtf[NATIVE[aa]]
            files = [ffdir / 'top_all36_prot.rtf', ffdir / 'par_all36m_prot.prm']
        else:
            sub = pipedir / {'evi': 'after', 'cgq': 'cgq', 'before': 'before'}[variant] / aa
            resi = cb.parse_rtf(sub / 'top_all36_cgenff_CBD.rtf')[0]['NAA']
            gui = prm_for_openmm(sub / 'par_GUI.prm', masses,
                                 work / f'{aa}_{variant}_par_GUI.prm')
            files = [ffdir / 'top_all36_prot.rtf', ffdir / 'par_all36m_prot.prm',
                     ffdir / 'par_all36_cgenff.prm', gui]
        self.top = cb.blocked_dipeptide(resi, prot_rtf, NATIVE[aa])
        self.psf_path = work / f'{aa}_{variant}.psf'
        self.top.write_psf(self.psf_path, masses,
                           f'acetyl-{NATIVE[aa]}-N-methylamide, {variant}')
        self.names = [canon(n) for n in self.top.names]
        params = app.CharmmParameterSet(*map(str, files))
        psf = app.CharmmPsfFile(str(self.psf_path))
        self.system = psf.createSystem(params, nonbondedMethod=app.NoCutoff,
                                       constraints=None, removeCMMotion=False)
        self.masses = [masses[t] for t in self.top.types]
        ix = self.names.index
        self.phi = [ix('CY'), ix('N'), ix('CA'), ix('C')]
        self.psi = [ix('N'), ix('CA'), ix('C'), ix('NT')]
        self.restraint = mm.CustomTorsionForce(
            '0.5*k*d^2; d = min(a, 6.283185307179586-a); a = abs(theta-t0)')
        self.restraint.addGlobalParameter('k', 0.0)
        self.restraint.addPerTorsionParameter('t0')
        self.restraint.addTorsion(*self.phi, [0.0])
        self.restraint.addTorsion(*self.psi, [0.0])
        self.restraint.setForceGroup(31)
        self.system.addForce(self.restraint)
        self.ctx = mm.Context(self.system, mm.VerletIntegrator(0.001),
                              mm.Platform.getPlatformByName('Reference'))

    def order_from(self, other_names):
        """Index array that reorders another model's coordinates to this one."""
        return np.array([other_names.index(n) for n in self.names])

    def energy(self, pos, forces=False):
        """Force-field energy in kcal/mol (restraint excluded); pos in nm."""
        self.ctx.setPositions(pos)
        st = self.ctx.getState(getEnergy=True, getForces=forces, groups=FF_GROUPS)
        e = st.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        if not forces:
            return e
        f = st.getForces(asNumpy=True).value_in_unit(
            unit.kilocalories_per_mole / unit.angstrom)
        return e, np.array(f)

    def minimize(self, pos, phi=None, psi=None):
        """Minimise from pos; with phi/psi (degrees) held if given."""
        if phi is None:
            self.ctx.setParameter('k', 0.0)
        else:
            self.ctx.setParameter('k', 10000.0)
            self.restraint.setTorsionParameters(0, *self.phi, [np.radians(phi)])
            self.restraint.setTorsionParameters(1, *self.psi, [np.radians(psi)])
            self.restraint.updateParametersInContext(self.ctx)
        self.ctx.setPositions(pos)
        mm.LocalEnergyMinimizer.minimize(self.ctx, 1.0, 0)
        st = self.ctx.getState(getEnergy=True, getPositions=True, groups=FF_GROUPS)
        return (st.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole),
                np.array(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)))


def out_of_time(budget):
    return time.time() - START > budget


def relaxed_map(model, seed, state_file, budget):
    """Relaxed phi/psi map. seed: one structure, or a 24x24 grid of structures.

    First every grid point is minimised with phi and psi held. Then each point
    is re-minimised starting from any neighbouring point that reached a lower
    energy, until no point improves, so that the map does not depend on the
    order in which the points were visited.
    """
    n = len(GRID)
    if state_file.exists():
        z = np.load(state_file)
        E, X, stage, sweeps = z['E'], z['X'], int(z['stage']), int(z['sweeps'])
    else:
        E = np.full((n, n), np.nan)
        X = np.zeros((n, n) + seed.shape[-2:])
        stage, sweeps = 0, 0

    def save():
        np.savez(state_file, E=E, X=X, stage=stage, sweeps=sweeps)

    if stage == 0:
        prev = seed if seed.ndim == 2 else None
        for i in range(n):
            js = range(n) if i % 2 == 0 else range(n - 1, -1, -1)
            for j in js:
                if not np.isnan(E[i, j]):
                    prev = X[i, j]
                    continue
                start = prev if seed.ndim == 2 else seed[i, j]
                E[i, j], X[i, j] = model.minimize(start, GRID[i], GRID[j])
                prev = X[i, j]
            if out_of_time(budget):
                save()
                return None
        stage = 1
        save()
    while stage == 1:
        changed = 0
        for i in range(n):
            for j in range(n):
                for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    a, b = (i + di) % n, (j + dj) % n
                    if E[a, b] < E[i, j] - 1e-4:
                        e, x = model.minimize(X[a, b], GRID[i], GRID[j])
                        if e < E[i, j] - 1e-4:
                            E[i, j], X[i, j] = e, x
                            changed += 1
            if out_of_time(budget):
                save()
                return None
        sweeps += 1
        if changed == 0 or sweeps >= 60:
            stage = 2
        save()
        print(f"   sweep {sweeps}: {changed} point(s) improved", flush=True)
    return E, X


def models(ffdir, pipedir, work, aa, which=VARIANTS):
    """The descriptions that can be simulated; the others are recorded.

    A residue definition that leaves a bonded term without parameters cannot
    be simulated at all (NAMD stops on the same term). The reason is written
    to <aa>_<variant>_error.txt and that variant is left out of the comparison.
    """
    out = {}
    for v in which:
        err = work / f'{aa}_{v}_error.txt'
        try:
            out[v] = Model(ffdir, pipedir, work, aa, v)
            if err.exists():
                err.unlink()
        except Exception as e:                       # missing parameter
            err.write_text(f'{type(e).__name__}: {e}\n')
    return out


def stage_build(ffdir, pipedir, work, aa):
    ms = models(ffdir, pipedir, work, aa)
    c36 = ms['c36']
    xyz = cb.dipeptide_coordinates(DATA / f'{aa}.pdb', c36.top) / 10.0
    e0 = c36.energy(xyz)
    e, xyz = c36.minimize(xyz)
    np.save(work / f'{aa}_start.npy', xyz)
    info = {'atoms': c36.names, 'terms': {}, 'charges': {}, 'dropped': {}}
    for v, m in ms.items():
        t = m.top
        info['terms'][v] = dict(bonds=len(t.bonds), angles=len(t.angles),
                                dihedrals=len(t.dihedrals),
                                impropers=len(t.impropers), cmap=len(t.cmaps))
        info['charges'][v] = dict(zip(m.names, t.charges))
        info['types'] = info.get('types', {})
        info['types'][v] = dict(zip(m.names, t.types))
        info['dropped'][v] = [list(d) for d in t.dropped]
    # chirality check: improper N-C-CA-CB is about +123 degrees for an L residue
    ix = c36.names.index
    info['chirality_N_C_CA_CB'] = cb.dihedral(*(xyz[ix(n)] for n in ('N', 'C', 'CA', 'CB')))
    json.dump(info, open(work / f'{aa}_build.json', 'w'), indent=1)
    print(f"{aa}: built. c36 energy {e0:.1f} -> {e:.2f} kcal/mol after minimisation; "
          f"N-C-CA-CB improper {info['chirality_N_C_CA_CB']:.1f} deg")
    for v in VARIANTS:
        if v in ms:
            print(f"   {v:7s} {info['terms'][v]}  net charge "
                  f"{sum(info['charges'][v].values()):+.3f}")
        else:
            print(f"   {v:7s} cannot be simulated: "
                  + (work / f'{aa}_{v}_error.txt').read_text().strip()[:150])


def stage_scan(ffdir, pipedir, work, aa, budget):
    m = models(ffdir, pipedir, work, aa, ('c36',))['c36']
    r = relaxed_map(m, np.load(work / f'{aa}_start.npy'),
                    work / f'{aa}_c36_scan_state.npz', budget)
    if r is None:
        print(f"{aa}: c36 scan not finished; run this stage again")
        return False
    np.savez(work / f'{aa}_c36_map.npz', E=r[0], X=r[1])
    print(f"{aa}: c36 relaxed map finished")
    return True


def stage_maps(ffdir, pipedir, work, aa, budget):
    ms = models(ffdir, pipedir, work, aa)
    z = np.load(work / f'{aa}_c36_map.npz')
    done = True
    for v in OTHERS:
        if v not in ms:
            continue
        m = ms[v]
        order = m.order_from(ms['c36'].names)
        seed = z['X'][:, :, order, :]
        fixed = np.array([[m.energy(seed[i, j]) for j in range(len(GRID))]
                          for i in range(len(GRID))])
        np.save(work / f'{aa}_{v}_fixed.npy', fixed)
        out = work / f'{aa}_{v}_map.npz'
        if out.exists():
            continue
        r = relaxed_map(m, seed, work / f'{aa}_{v}_scan_state.npz', budget)
        if r is None:
            print(f"{aa}: {v} relaxed map not finished; run this stage again")
            done = False
            break
        np.savez(out, E=r[0], X=r[1])
        print(f"{aa}: {v} relaxed map finished")
    return done


def stage_forces(ffdir, pipedir, work, aa, nframes=1000):
    ms = models(ffdir, pipedir, work, aa)
    c36 = ms['c36']
    integ = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond,
                                        0.001 * unit.picoseconds)
    integ.setRandomNumberSeed(20261207)
    psf = app.CharmmPsfFile(str(c36.psf_path))
    params = app.CharmmParameterSet(str(ffdir / 'top_all36_prot.rtf'),
                                    str(ffdir / 'par_all36m_prot.prm'))
    system = psf.createSystem(params, nonbondedMethod=app.NoCutoff, constraints=None)
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName('Reference'))
    ctx.setPositions(np.load(work / f'{aa}_start.npy'))
    ctx.setVelocitiesToTemperature(300 * unit.kelvin, 20261207)
    integ.step(20000)                              # 20 ps to equilibrate
    frames = []
    for _ in range(nframes):
        integ.step(200)                            # one frame every 0.2 ps
        frames.append(np.array(ctx.getState(getPositions=True).getPositions(
            asNumpy=True).value_in_unit(unit.nanometer)))
    frames = np.array(frames)
    F, phipsi = {}, []
    for v, m in ms.items():
        order = m.order_from(c36.names)
        back = np.argsort(order)
        F[v] = np.array([m.energy(x[order], forces=True)[1][back] for x in frames])
    for x in frames:
        phipsi.append((cb.dihedral(*x[c36.phi]), cb.dihedral(*x[c36.psi])))
    np.savez(work / f'{aa}_forces.npz', frames=frames, phipsi=np.array(phipsi),
             **{f'F_{v}': F[v] for v in F})
    print(f"{aa}: forces on {nframes} frames stored")


def local_minima(E):
    n = E.shape[0]
    out = []
    for i in range(n):
        for j in range(n):
            nb = [E[(i + a) % n, (j + b) % n] for a in (-1, 0, 1) for b in (-1, 0, 1)
                  if (a, b) != (0, 0)]
            if E[i, j] < min(nb):
                out.append((i, j))
    return out


def stage_report(work, aa):
    info = json.load(open(work / f'{aa}_build.json'))
    rep = {'residue': NATIVE[aa], 'terms': info['terms'], 'dropped': info['dropped']}
    have = [v for v in OTHERS if v in info['terms']]
    for v in OTHERS:
        if v not in have:
            rep[f'{v}_error'] = (work / f'{aa}_{v}_error.txt').read_text().strip()
    # charges
    q0 = info['charges']['c36']
    for v in have:
        d = {n: info['charges'][v][n] - q0[n] for n in q0}
        rep[f'charge_{v}'] = {
            'rms': float(np.sqrt(np.mean(np.square(list(d.values()))))),
            'max_abs': float(max(abs(x) for x in d.values())),
            'max_atom': max(d, key=lambda n: abs(d[n])),
            'per_atom': {n: [q0[n], info['charges'][v][n]] for n in q0},
            'types': {n: [info['types']['c36'][n], info['types'][v][n]] for n in q0}}
    # maps
    E0 = np.load(work / f'{aa}_c36_map.npz')['E']
    i0 = np.unravel_index(np.argmin(E0), E0.shape)
    rel0 = E0 - E0[i0]
    low = rel0 <= 5.0
    rep['map'] = {'c36_minimum_phi_psi': [int(GRID[i0[0]]), int(GRID[i0[1]])],
                  'points': int(E0.size), 'points_within_5': int(low.sum()),
                  'c36_max': float(rel0.max())}
    mins0 = [m for m in local_minima(E0) if rel0[m] <= 8.0]
    for v in have:
        fixed = np.load(work / f'{aa}_{v}_fixed.npy')
        relf = fixed - fixed[i0]
        Er = np.load(work / f'{aa}_{v}_map.npz')['E']
        relr = Er - Er.min()
        minsv = local_minima(Er)
        rows = []
        for (i, j) in mins0:
            near = min(minsv, key=lambda m: np.hypot(
                min(abs(m[0] - i), 24 - abs(m[0] - i)), min(abs(m[1] - j), 24 - abs(m[1] - j))))
            rows.append({'phi': int(GRID[i]), 'psi': int(GRID[j]),
                         'E_c36': float(rel0[i, j]),
                         'E_variant_same_point': float(relr[i, j]),
                         'nearest_minimum': [int(GRID[near[0]]), int(GRID[near[1]])],
                         'E_variant': float(relr[near])})
        rep['map'][v] = {
            'fixed_rms_all': float(np.sqrt(np.mean((relf - rel0) ** 2))),
            'fixed_rms_within_5': float(np.sqrt(np.mean((relf - rel0)[low] ** 2))),
            'fixed_max_abs_within_5': float(np.abs((relf - rel0)[low]).max()),
            'relaxed_rms_all': float(np.sqrt(np.mean((relr - rel0) ** 2))),
            'relaxed_rms_within_5': float(np.sqrt(np.mean((relr - rel0)[low] ** 2))),
            'relaxed_max_abs_within_5': float(np.abs((relr - rel0)[low]).max()),
            'minimum_phi_psi': [int(GRID[k]) for k in np.unravel_index(np.argmin(Er), Er.shape)],
            'minima': rows}
    # forces
    z = np.load(work / f'{aa}_forces.npz')
    names = info['atoms']
    groups = {'backbone of X (N, HN, CA, HA, C, O)': ['N', 'HN', 'CA', 'HA', 'C', 'O'],
              'both peptide links (CY, OY, N, HN, C, O, NT, HNT)':
                  ['CY', 'OY', 'N', 'HN', 'C', 'O', 'NT', 'HNT'],
              'all atoms': names}
    rep['forces'] = {'frames': int(z['frames'].shape[0])}
    F0 = z['F_c36']
    for v in have:
        rep['forces'][v] = {}
        for g, members in groups.items():
            idx = [names.index(n) for n in members]
            a, b = F0[:, idx, :], z[f'F_{v}'][:, idx, :]
            rep['forces'][v][g] = {
                'rms_force_c36': float(np.sqrt(np.mean(np.sum(a ** 2, axis=2)))),
                'rms_difference': float(np.sqrt(np.mean(np.sum((b - a) ** 2, axis=2)))),
                'correlation': float(np.corrcoef(a.ravel(), b.ravel())[0, 1])}
    json.dump(rep, open(work / f'{aa}_report.json', 'w'), indent=1)

    print(f"\n=== {NATIVE[aa]} ===")
    for v in OTHERS:
        if v not in have:
            print(f"[{v}] cannot be simulated: {rep[f'{v}_error'][:160]}")
            continue
        c, m, f = rep[f'charge_{v}'], rep['map'][v], rep['forces'][v]
        print(f"[{v}] terms {rep['terms'][v]} (c36: {rep['terms']['c36']})")
        print(f"   charges: RMS difference {c['rms']:.3f} e, largest {c['max_abs']:.3f} e on {c['max_atom']}")
        print(f"   phi/psi map, c36 geometries: RMS {m['fixed_rms_all']:.2f} (all {rep['map']['points']} points), "
              f"{m['fixed_rms_within_5']:.2f} (the {rep['map']['points_within_5']} points within 5 kcal/mol), "
              f"largest there {m['fixed_max_abs_within_5']:.2f} kcal/mol")
        print(f"   phi/psi map, relaxed:        RMS {m['relaxed_rms_all']:.2f} (all), "
              f"{m['relaxed_rms_within_5']:.2f} (within 5), largest there {m['relaxed_max_abs_within_5']:.2f} kcal/mol")
        for r in m['minima']:
            print(f"      c36 minimum ({r['phi']:4d},{r['psi']:4d}) {r['E_c36']:5.2f}; same point "
                  f"{r['E_variant_same_point']:5.2f}; nearest minimum "
                  f"({r['nearest_minimum'][0]:4d},{r['nearest_minimum'][1]:4d}) {r['E_variant']:5.2f}")
        for g, x in f.items():
            print(f"   forces, {g}: RMS force {x['rms_force_c36']:.1f}, RMS difference "
                  f"{x['rms_difference']:.2f} kcal/mol/A ({100 * x['rms_difference'] / x['rms_force_c36']:.1f}%), "
                  f"r = {x['correlation']:.4f}")


def main():
    args = sys.argv[1:]
    budget = 1e9
    if '--budget' in args:
        i = args.index('--budget')
        budget = float(args[i + 1])
        del args[i:i + 2]
    ffdir, pipedir, work, stage = Path(args[0]), Path(args[1]), Path(args[2]), args[3]
    work.mkdir(parents=True, exist_ok=True)
    for aa in (args[4:] or list(NATIVE)):
        if stage == 'build':
            stage_build(ffdir, pipedir, work, aa)
        elif stage == 'scan':
            stage_scan(ffdir, pipedir, work, aa, budget)
        elif stage == 'maps':
            stage_maps(ffdir, pipedir, work, aa, budget)
        elif stage == 'forces':
            stage_forces(ffdir, pipedir, work, aa)
        elif stage == 'report':
            stage_report(work, aa)
        else:
            sys.exit(__doc__)


if __name__ == '__main__':
    main()
