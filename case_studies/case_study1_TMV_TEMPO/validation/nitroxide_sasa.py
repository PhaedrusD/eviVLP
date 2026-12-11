#!/usr/bin/env python3
"""nitroxide_sasa.py - solvent exposure of the TEMPO nitroxide oxygen on an assembled TMV rod.

Case Study 1 check against Lumata et al., J. Mater. Chem. B 2024, 12, 3273, which
attributes the better performance of kTMV-TEMPO (Lys158) over nTMV-TEMPO (Tyr139)
to a more exposed TEMPO. This script measures that exposure on the structures EVI
builds: one structure per rod, no dynamics.

usage
  python3 nitroxide_sasa.py \
      --run kTMV TMV_naa_capsid.psf TMV_naa_capsid.pdb \
      --run nTMV TMV_naa_capsid.psf TMV_naa_capsid.pdb \
      [--resname NAA] [--attach NZ,CE2] [--trim 17] [--out sasa]

  --run LABEL PSF COORDS   one assembled rod per --run (PDB or NAMD .coor); the
                           PSF and coordinates must belong together. The solvated
                           files (TMV_naa_capsid_wb.*) work too: water and ions
                           are ignored.
  --resname NAA            residue name of the modified residue (NPC = N-terminus)
  --attach NAMES           comma list of the protein-side atom where the adduct
                           starts, first match wins: NZ for lysine, CE2 for
                           tyrosine. Enables the adduct SASA.
  --trim N                 leave out the N subunits at each end of the rod (by z of
                           the modified residue's CA) in the "interior" summary
                           (default 17, a little more than one helical turn of
                           16.3 subunits). The adduct reaches the subunit one turn
                           along the rod, so the last turn at either end has a
                           missing neighbour and its nitroxide is artificially
                           exposed; for the Lys158 rod this is a step, not a slope.
  --middle F               alternative to --trim: keep the central fraction F of
                           the rod by length instead.
  --out STEM               writes STEM_subunits.csv, STEM_summary.txt, STEM.png

WHAT IT MEASURES, per modified residue (one per subunit)
  SASA(O)       solvent-accessible surface area of the nitroxide oxygen (A^2), and
                as a percentage of a free oxygen (107.2 A^2).
  SASA(adduct)  the same summed over every atom of the attached group, from the
                nitroxide back to (not including) the protein-side attachment atom.
  SASA(attach)  of the attachment atom itself (NZ or CE2); it depends on the
                site, not on the linker conformation.
  d(TMV)        distance from the oxygen to the nearest atom of protein or RNA
                other than the modified residues. This is the quantity of the
                paper's ESI Fig. S2, here for one structure instead of a trajectory.
  rho(O)        distance of the oxygen from the rod axis (z), A.

  The nitroxide oxygen is the oxygen of the modified residue that has one bond,
  to a nitrogen; it is found from the PSF bonds, so atom names do not matter.
  SASA is Shrake-Rupley, 960 points, probe radius 1.4 A, Bondi radii (H 1.20,
  C 1.70, N 1.55, O 1.52, S and P 1.80). Everything except water and ions
  occludes, including the other adducts. VMD's `measure sasa` uses its own radii,
  so absolute values differ a little; the comparison between rods does not.

READ THIS BEFORE QUOTING A NUMBER
  Every subunit of a built rod carries the adduct in the same conformation (the
  one Minimize Monomer produced), so the 49 values differ only because the
  neighbours differ, and their spread is NOT a measure of the linker's mobility.
  One conformer of a flexible linker is one sample. The comparison between rods
  is therefore only as good as that conformer; the attachment-atom SASA, which
  does not depend on it, is the cross-check.

Needs: numpy, scipy, MDAnalysis (already required by EVI), matplotlib for the figure.
"""
import argparse
import csv
import sys
from collections import deque

import numpy as np
from scipy.spatial import cKDTree

try:
    import MDAnalysis as mda
except ImportError:  # pragma: no cover
    sys.exit("MDAnalysis is required: pip install MDAnalysis scipy matplotlib")

SOLVENT = "TIP3 TIP3P HOH WAT SOD CLA NA CL POT K"
PROBE = 1.4
BONDI = {1: 1.20, 6: 1.70, 7: 1.55, 8: 1.52, 15: 1.80, 16: 1.80}
N_POINTS = 960
FREE_O = 4 * np.pi * (BONDI[8] + PROBE) ** 2


def element_numbers(masses):
    """Atomic number from mass (CHARMM PSFs carry masses, not elements)."""
    z = np.zeros(len(masses), dtype=int)
    for num, lo, hi in ((1, 0.9, 1.5), (6, 11.5, 12.5), (7, 13.5, 14.5), (8, 15.5, 16.5),
                        (15, 30.5, 31.5), (16, 31.5, 32.5)):
        z[(masses >= lo) & (masses < hi)] = num
    return z


def unit_sphere(n=N_POINTS):
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    theta = np.pi * (1 + 5 ** 0.5) * k
    return np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


SPHERE = unit_sphere()


def sasa_of_atom(center, r_atom, exclude, occ_pos, occ_rad, tree, r_max=1.8):
    """Shrake-Rupley SASA (A^2) of ONE atom against the occluders, leaving out
    the occluder with index `exclude` (the atom itself)."""
    reach = r_atom + PROBE
    cand = np.array([c for c in tree.query_ball_point(center, reach + r_max + PROBE)
                     if c != exclude], dtype=int)
    area = 4 * np.pi * reach ** 2
    if len(cand) == 0:
        return area
    pts = center + reach * SPHERE
    cp, cr = occ_pos[cand], occ_rad[cand] + PROBE
    d2 = ((pts[:, None, :] - cp[None, :, :]) ** 2).sum(-1)
    return area * (1.0 - (d2 < cr[None, :] ** 2).any(axis=1).mean())


def bond_graph(u):
    adj = {}
    for i, j in u.bonds.indices:
        adj.setdefault(int(i), []).append(int(j))
        adj.setdefault(int(j), []).append(int(i))
    return adj


def find_nitroxide_oxygens(u, adj, resname):
    """One oxygen per residue: bonded only to a nitrogen."""
    sel = u.select_atoms(f"resname {resname}")
    if len(sel) == 0:
        sys.exit(f"no residues named {resname} in the topology")
    out = {}
    for a, zz in zip(sel, element_numbers(sel.masses)):
        if zz != 8:
            continue
        nb = adj.get(a.index, [])
        if len(nb) == 1 and element_numbers(np.array([u.atoms[nb[0]].mass]))[0] == 7:
            out.setdefault(a.resindex, []).append(a.index)
    nres = len(set(sel.resindices))
    bad = {r: v for r, v in out.items() if len(v) != 1}
    if bad or len(out) != nres:
        sys.exit(f"{resname}: expected exactly one nitroxide oxygen in each of {nres} residues, "
                 f"found {len(out)} residues with one ({len(bad)} with several). "
                 f"Is this the right residue name?")
    return {r: v[0] for r, v in out.items()}


def adduct_atoms(adj, o_index, attach_index, residue_indices):
    """Atoms joined to the oxygen through the residue once the attachment atom is
    removed: the attached group, nitroxide back to the linker end at the protein."""
    keep = set(residue_indices)
    seen, queue = {o_index}, deque([o_index])
    while queue:
        a = queue.popleft()
        for b in adj.get(a, []):
            if b in keep and b != attach_index and b not in seen:
                seen.add(b)
                queue.append(b)
    return sorted(seen)


def analyse_run(label, top, coords, args):
    u = mda.Universe(top, coords)
    if len(u.trajectory) > 1:
        print(f"  {label}: {coords} holds {len(u.trajectory)} frames; using the first.", file=sys.stderr)
    u.trajectory[0]
    adj = bond_graph(u)
    o_of = find_nitroxide_oxygens(u, adj, args.resname)
    resindices = sorted(o_of)
    o_idx = np.array([o_of[r] for r in resindices])

    non_solvent = u.select_atoms(f"not resname {SOLVENT}")
    tmv = u.select_atoms(f"not resname {SOLVENT} {args.resname} NPC")
    prot = u.select_atoms(f"protein and not resname {args.resname} NPC")
    ca = u.select_atoms("protein and name CA")
    if len(tmv) == 0 or len(prot) == 0 or len(ca) == 0:
        sys.exit("no protein atoms found next to the modified residues")

    pos_all = u.atoms.positions
    occ_pos = pos_all[non_solvent.indices]
    rad_occ = np.array([BONDI.get(int(z), 1.70) for z in element_numbers(non_solvent.masses)])
    occ_index = {int(a): i for i, a in enumerate(non_solvent.indices)}
    tree_occ = cKDTree(occ_pos)
    tree_tmv = cKDTree(tmv.positions)
    tree_prot = cKDTree(prot.positions)
    axis_xy = ca.positions[:, :2].mean(axis=0)

    names = [n.strip() for n in args.attach.split(",")] if args.attach else []
    rows = []
    for j, r in enumerate(resindices):
        res = u.residues[r]
        po = pos_all[o_idx[j]]
        d_tmv, _ = tree_tmv.query(po)
        d_prot, _ = tree_prot.query(po)
        sas_o = sasa_of_atom(po, BONDI[8], occ_index[int(o_idx[j])], occ_pos, rad_occ, tree_occ)
        a_sas = a_rho = ad_sas = float("nan")
        n_ad = 0
        if names:
            found = [a.index for n in names for a in res.atoms.select_atoms(f"name {n}")]
            if not found:
                sys.exit(f"--attach {args.attach}: residue {res.resid} ({res.segid}) has none of these atoms")
            ai = found[0]
            pa = pos_all[ai]
            a_sas = sasa_of_atom(pa, rad_occ[occ_index[ai]], occ_index[ai], occ_pos, rad_occ, tree_occ)
            a_rho = float(np.linalg.norm(pa[:2] - axis_xy))
            grp = adduct_atoms(adj, int(o_idx[j]), ai, res.atoms.indices)
            n_ad = len(grp)
            ad_sas = float(sum(sasa_of_atom(pos_all[g], rad_occ[occ_index[g]], occ_index[g],
                                            occ_pos, rad_occ, tree_occ) for g in grp))
        z_ca = float(res.atoms.select_atoms("name CA")[0].position[2])
        rows.append(dict(run=label, segid=str(res.segid), resid=int(res.resid), z_A=z_ca,
                         d_TMV_A=float(d_tmv), d_protein_A=float(d_prot), sasa_O_A2=float(sas_o),
                         sasa_O_pct_free=100.0 * float(sas_o) / FREE_O,
                         rho_O_A=float(np.linalg.norm(po[:2] - axis_xy)),
                         sasa_attach_A2=float(a_sas), rho_attach_A=a_rho,
                         sasa_adduct_A2=ad_sas, n_adduct_atoms=n_ad))
    extra = f", {rows[0]['n_adduct_atoms']} adduct atoms each" if names else ""
    print(f"  {label}: {len(rows)} modified residues ({args.resname}){extra}", file=sys.stderr)
    return rows


def interior_mask(z, args):
    """Subunits kept for the interior summary: --middle F if given, else drop
    --trim N subunits from each end of the rod."""
    if args.middle is not None:
        lo, hi = z.min(), z.max()
        c, half = (lo + hi) / 2, (hi - lo) / 2 * args.middle
        return np.abs(z - c) <= half
    order = np.argsort(z)
    keep = np.zeros(len(z), bool)
    if 2 * args.trim >= len(z):
        sys.exit(f"--trim {args.trim} leaves no subunits out of {len(z)}; use a smaller value")
    keep[order[args.trim:len(z) - args.trim]] = True
    return keep


def interior_label(args):
    return (f"central {args.middle:.0%} of the rod" if args.middle is not None
            else f"all but {args.trim} subunits at each end")


def col(rows, key):
    return np.array([r[key] for r in rows], dtype=float)


def stats(x):
    x = x[~np.isnan(x)]
    if len(x) == 0:
        return "n/a"
    return f"{x.mean():7.2f} +/- {x.std():5.2f}  (range {x.min():.2f} to {x.max():.2f})"


def summarise(rows_by_run, args):
    lines = []
    summary = {}
    for label, rows in rows_by_run.items():
        z = col(rows, "z_A")
        mid = interior_mask(z, args)
        lines.append(f"== {label}: {len(rows)} subunits; interior ({interior_label(args)}): "
                     f"{int(mid.sum())} subunits (z {z[mid].min():.1f} to {z[mid].max():.1f} A)")
        for name, m in (("interior", mid), ("all", np.ones(len(rows), bool))):
            lines.append(f"  {name} subunits (n = {int(m.sum())}); mean +/- SD over subunits")
            lines.append(f"    SASA(O)        A^2   {stats(col(rows, 'sasa_O_A2')[m])}")
            lines.append(f"    SASA(O)        % of free O  {stats(col(rows, 'sasa_O_pct_free')[m])}")
            if args.attach:
                lines.append(f"    SASA(adduct)   A^2   {stats(col(rows, 'sasa_adduct_A2')[m])}")
                lines.append(f"    SASA(attach)   A^2   {stats(col(rows, 'sasa_attach_A2')[m])}")
            lines.append(f"    d(TMV)         A     {stats(col(rows, 'd_TMV_A')[m])}")
            lines.append(f"    d(protein)     A     {stats(col(rows, 'd_protein_A')[m])}")
            lines.append(f"    rho(O)         A     {stats(col(rows, 'rho_O_A')[m])}")
        summary[label] = (rows, mid)
    labels = list(summary)
    if len(labels) == 2:
        a, b = labels
        ra, ma = summary[a]
        rb, mb = summary[b]
        sa, sb = col(ra, "sasa_O_A2")[ma].mean(), col(rb, "sasa_O_A2")[mb].mean()
        lines.append("")
        lines.append(f"Interior mean SASA(O): {a} {sa:.2f} A^2, {b} {sb:.2f} A^2 "
                     f"(ratio {a}/{b} = {sa / sb if sb else float('inf'):.2f})")
        if args.attach:
            ta = col(ra, "sasa_adduct_A2")[ma].mean()
            tb = col(rb, "sasa_adduct_A2")[mb].mean()
            lines.append(f"Interior mean SASA(adduct): {a} {ta:.1f} A^2, {b} {tb:.1f} A^2")
    lines.append("")
    lines.append("One structure per rod: every subunit carries the same linker conformation, so the "
                 "spread over subunits reflects neighbours, not linker mobility.")
    return "\n".join(lines), summary


def make_figure(summary, args, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; skipping the figure", file=sys.stderr)
        return
    panels = [("sasa_O_A2", "SASA of the nitroxide O (A$^2$)"),
              ("d_TMV_A", "O to nearest TMV atom (A)")]
    if args.attach:
        panels.insert(1, ("sasa_adduct_A2", "SASA of the attached group (A$^2$)"))
    fig, axes = plt.subplots(1, len(panels), figsize=(2.6 * len(panels) + 0.6, 3.1))
    labels = list(summary)
    for ax, (key, title) in zip(axes, panels):
        means, sds = [], []
        for lab in labels:
            rows, mid = summary[lab]
            x = col(rows, key)[mid]
            means.append(x.mean())
            sds.append(x.std())
        ax.bar(range(len(labels)), means, yerr=sds, capsize=4, width=0.6,
               color=["#4C72B0", "#DD8452", "#55A868", "#C44E52"][:len(labels)])
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels)
        ax.set_title(title, fontsize=8)
        ax.tick_params(labelsize=8)
    fig.suptitle(f"{interior_label(args)}; mean and SD over subunits", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", nargs=3, action="append", metavar=("LABEL", "PSF", "COORDS"), required=True)
    ap.add_argument("--resname", default="NAA")
    ap.add_argument("--attach", default=None)
    ap.add_argument("--trim", type=int, default=17)
    ap.add_argument("--middle", type=float, default=None)
    ap.add_argument("--out", default="sasa")
    args = ap.parse_args()

    rows_by_run = {}
    for label, top, coords in args.run:
        rows_by_run[label] = analyse_run(label, top, coords, args)

    with open(f"{args.out}_subunits.csv", "w", newline="") as fh:
        first = next(iter(rows_by_run.values()))[0]
        w = csv.DictWriter(fh, fieldnames=list(first))
        w.writeheader()
        for rows in rows_by_run.values():
            w.writerows(rows)
    text, summary = summarise(rows_by_run, args)
    open(f"{args.out}_summary.txt", "w").write(text + "\n")
    print(text)
    make_figure(summary, args, f"{args.out}.png")
    print(f"\nwrote {args.out}_subunits.csv, {args.out}_summary.txt, {args.out}.png")


if __name__ == "__main__":
    main()
