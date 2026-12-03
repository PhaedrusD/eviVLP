#!/usr/bin/env python3
"""
charge_fix_naa.py
Keep the net charge of the modified residue when its cap atoms are removed.

The residue is sent to CGenFF with one extra backbone group on each side (the
atoms whose names contain 'X'), so CGenFF's charges sum to the residue's net
charge only while those caps are present. noX_psf.py removes the caps; the
charge they carried (typically about +0.016 e in total) would otherwise be
lost, leaving every modified residue slightly off its stated net charge.

For each cap, this script adds the cap's summed charge to the atom the cap was
bonded to (the N-side cap goes onto N, the C-side cap onto C). The N-terminus
path does the same for its single cap hydrogen in charge_fix_ntrm.py.

The cap atoms are taken to be the atoms present in the capped file and absent
from the clean file, so the script corrects exactly what was removed. Each
anchor charge is set from the capped file's value, not incremented, so running
the script twice gives the same result.

usage: python3 charge_fix_naa.py [capped.str] [clean.str]
       defaults: naa.str nad.str
Exits 1, leaving the clean file unchanged, if the caps cannot be traced to an
anchor atom or the corrected net charge does not match the capped file's.
"""
import re
import sys

ATOM_RE = re.compile(r'^(ATOM\s+\S+\s+\S+)(\s+[+-]?\d+\.\d+)')


def read_atoms(path):
    """Atom name -> charge, in file order, from the ATOM lines of a .str file."""
    charges = {}
    with open(path, errors='replace') as f:
        for line in f:
            if line.startswith('ATOM'):
                p = line.split()
                if len(p) >= 4:
                    charges[p[1]] = float(p[3])
    return charges


def read_bonds(path):
    pairs = []
    with open(path, errors='replace') as f:
        for line in f:
            if line.startswith(('BOND', 'DOUBLE', 'TRIPLE')):
                names = line.split('!')[0].split()[1:]
                pairs += list(zip(names[0::2], names[1::2]))
    return pairs


def cap_groups(removed, bonds):
    """Connected groups of removed atoms, each with the kept atoms it bonds to."""
    neigh = {a: set() for a in removed}
    anchors = {a: set() for a in removed}
    for a, b in bonds:
        for x, y in ((a, b), (b, a)):
            if x in removed:
                (neigh if y in removed else anchors)[x].add(y)
    groups, seen = [], set()
    for start in sorted(removed):
        if start in seen:
            continue
        members, stack = [], [start]
        while stack:
            a = stack.pop()
            if a in seen:
                continue
            seen.add(a)
            members.append(a)
            stack += list(neigh[a] - seen)
        attach = sorted(set().union(*(anchors[m] for m in members)))
        groups.append((sorted(members), attach))
    return groups


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    capped = args[0] if len(args) > 0 else 'naa.str'
    clean = args[1] if len(args) > 1 else 'nad.str'

    q_capped = read_atoms(capped)
    q_clean = read_atoms(clean)
    if not q_capped or not q_clean:
        sys.exit(f"ERROR: no ATOM lines read from {capped} or {clean}")

    removed = set(q_capped) - set(q_clean)
    if not removed:
        print(f"No atoms were removed between {capped} and {clean}; nothing to do.")
        return

    # Work in whole thousandths of an electron: the files carry three decimals.
    milli = lambda q: int(round(q * 1000))
    new_charge = {}
    for members, attach in cap_groups(removed, read_bonds(capped)):
        total = sum(milli(q_capped[m]) for m in members)
        if not attach:
            sys.exit(f"ERROR: removed atoms {members} are not bonded to any atom "
                     f"kept in {clean}; their charge ({total / 1000:+.3f}) has no "
                     f"anchor. {clean} is unchanged.")
        share, extra = divmod(total, len(attach))
        for i, anchor in enumerate(attach):
            add = share + (extra if i == 0 else 0)
            new_charge[anchor] = new_charge.get(anchor, milli(q_capped[anchor])) + add
        print(f"cap {' '.join(members)}: {total / 1000:+.3f} e -> {', '.join(attach)}")

    final = sum(milli(q) for a, q in q_clean.items() if a not in new_charge) \
        + sum(new_charge.values())
    expected = sum(milli(q) for q in q_capped.values())
    if final != expected:
        sys.exit(f"ERROR: corrected net charge {final / 1000:+.3f} does not match "
                 f"{capped} ({expected / 1000:+.3f}). A charge in {clean} was changed "
                 f"before this step. {clean} is unchanged.")

    out = []
    with open(clean, errors='replace') as f:
        for line in f:
            m = ATOM_RE.match(line)
            if m and line.split()[1] in new_charge:
                name = line.split()[1]
                q = new_charge[name] / 1000
                width = len(m.group(2))
                line = m.group(1) + f"{q:>{width}.3f}" + line[m.end():]
                print(f"  {name:<5s} {q_clean[name]:+.3f} -> {q:+.3f}")
            out.append(line)
    with open(clean, 'w') as f:
        f.writelines(out)
    print(f"net charge of {clean}: {final / 1000:+.3f} over {len(q_clean)} atoms "
          f"(was {sum(milli(q) for q in q_clean.values()) / 1000:+.3f})")


if __name__ == "__main__":
    main()
