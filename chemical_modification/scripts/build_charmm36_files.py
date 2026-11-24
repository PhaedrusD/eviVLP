#!/usr/bin/env python3
"""build_charmm36_files.py - build eviVLP's CHARMM36m files from the official release.

eviVLP does not redistribute the CHARMM force-field files. setup.sh downloads
the official CHARMM36 toppar archive from the MacKerell lab, and this script
takes the three files the GUIs read from it:

  top_all36_prot.rtf   CHARMM36m protein topology (the released file, plus the
                       one line "AUTOGENERATE ANGLE DIHE" that psfgen needs
                       to build angles and dihedrals for patched residues)
  par_all36m_prot.prm  CHARMM36m protein parameters, copied unchanged
  par_water_ions.inp   TIP3P water and ion parameters in the format NAMD reads:
                       the parameter section of toppar_water_ions.str with the
                       SOD-CLA and POT-CLA NBFIX lines switched on

usage:
  python3 build_charmm36_files.py <toppar archive .tgz/.tar/.tar.gz or folder> [run folder]
  python3 build_charmm36_files.py --check <toppar archive or folder>
  python3 build_charmm36_files.py --built-from <toppar archive> [run folder]

The archive may be any recent toppar_c36_*.tgz. The files are checked for what
they should contain, and charmm36_source.txt in the run folder records the
archive and the SHA-256 of every file taken from it, so a run folder always
says which CHARMM release it was built from. --check only reports, by exit
status, whether the archive holds all three source files; --built-from reports
whether the run folder was already built from exactly this archive (setup.sh
uses it to rebuild when, and only when, a different archive is supplied).

The CGenFF files are built from the same archive by build_cgenff_files.py.
"""
import hashlib
import os
import re
import sys
import tarfile

WANTED = ("top_all36_prot.rtf", "par_all36m_prot.prm", "toppar_water_ions.str")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def file_sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def recorded_archive(run):
    """SHA-256 of the archive the run folder was built from, or None."""
    try:
        for line in open(os.path.join(run, "charmm36_source.txt")):
            if line.startswith("archive SHA-256:"):
                return line.split(":", 1)[1].split()[0]
    except OSError:
        pass
    return None


def find_sources(source):
    """Return {basename: bytes} for the three source files in an archive or folder.

    When a name occurs more than once (the archive also carries copies for other
    programs under non_charmm/), the copy nearest the top of the archive wins.
    """
    best = {}

    def consider(path, read):
        base = os.path.basename(path)
        if base not in WANTED:
            return
        depth = path.replace("\\", "/").count("/")
        if base not in best or depth < best[base][0]:
            best[base] = (depth, read)

    if os.path.isdir(source):
        for root, _, files in os.walk(source):
            for f in files:
                p = os.path.join(root, f)
                consider(p, lambda p=p: open(p, "rb").read())
    else:
        with tarfile.open(source, "r:*") as tar:
            for m in tar.getmembers():
                if m.isfile():
                    consider(m.name, lambda m=m: tar.extractfile(m).read())
            return {k: v[1]() for k, v in best.items()}   # read before the archive closes
    return {k: v[1]() for k, v in best.items()}


def build_topology(data):
    text = data.decode("utf-8")
    lines = text.split("\n")
    if "CHARMM36 All-Hydrogen Topology" not in "\n".join(lines[:5]):
        sys.exit("error: top_all36_prot.rtf in the archive is not the CHARMM36 protein topology")
    if not any(l.startswith("RESI ALA") for l in lines):
        sys.exit("error: top_all36_prot.rtf in the archive has no RESI ALA")
    # The file starts with comment lines, the "36  1" version line and a blank line.
    i = next((k for k, l in enumerate(lines) if re.match(r"^36\s+1\s*$", l)), None)
    if i is None or lines[i + 1].strip():
        sys.exit("error: unexpected header in top_all36_prot.rtf; cannot place the AUTOGENERATE line")
    lines[i + 2:i + 2] = ["AUTOGENERATE ANGLE DIHE", ""]
    return "\n".join(lines).encode("utf-8")


def check_parameters(data):
    text = data.decode("utf-8", errors="replace")
    if "CHARMM36 All-Hydrogen Parameter File" not in text[:600]:
        sys.exit("error: par_all36m_prot.prm in the archive is not the CHARMM36 protein parameter file")
    if "\nCMAP" not in text:
        sys.exit("error: par_all36m_prot.prm in the archive has no CMAP section")
    return data


def build_water_ions(data):
    """The parameter section of toppar_water_ions.str, as a NAMD parameter file."""
    lines = data.decode("utf-8").split("\n")
    start = next((k for k, l in enumerate(lines) if l.lower().startswith("read para")), None)
    if start is None:
        sys.exit("error: toppar_water_ions.str has no parameter section")
    end = next((k for k in range(start + 1, len(lines)) if lines[k].strip() == "END"), None)
    if end is None:
        sys.exit("error: toppar_water_ions.str: the parameter section has no END")
    block = lines[start + 1:end + 1]
    # The released file keeps the two ion-ion NBFIX lines commented out in this
    # section and repeats them, with other values, further down. NAMD needs
    # them here, where their atom types (SOD, POT, CLA) are defined.
    wanted = [r"SOD\s+CLA\s+-0\.083875\s+3\.731\b", r"POT\s+CLA\s+-0\.114236\s+4\.081\b"]
    for pattern in wanted:
        hits = [k for k, l in enumerate(block) if re.match(r"^!\s*" + pattern, l)]
        if len(hits) != 1:
            sys.exit(f"error: toppar_water_ions.str: expected one commented NBFIX line matching {pattern}")
        block[hits[0]] = block[hits[0]].lstrip("!").lstrip()
    for needed in ("HT    OT", "SOD", "CLA", "NBFIX"):
        if not any(needed in l for l in block):
            sys.exit(f"error: toppar_water_ions.str: the parameter section has no {needed!r}")
    return ("\n".join(block) + "\n").encode("utf-8")


def main():
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
        print(__doc__.strip())
        sys.exit(0 if len(sys.argv) > 1 else 1)
    if sys.argv[1] == "--check":
        if len(sys.argv) < 3:
            sys.exit("usage: build_charmm36_files.py --check <toppar archive or folder>")
        src = os.path.abspath(os.path.expanduser(sys.argv[2]))
        try:
            ok = os.path.exists(src) and len(find_sources(src)) == len(WANTED)
        except (tarfile.TarError, OSError, EOFError):
            ok = False
        sys.exit(0 if ok else 1)

    if sys.argv[1] == "--built-from":
        if len(sys.argv) < 3:
            sys.exit("usage: build_charmm36_files.py --built-from <toppar archive> [run folder]")
        src = os.path.abspath(os.path.expanduser(sys.argv[2]))
        run = os.path.abspath(os.path.expanduser(sys.argv[3] if len(sys.argv) > 3 else "."))
        have = all(os.path.exists(os.path.join(run, n))
                   for n in ("top_all36_prot.rtf", "par_all36m_prot.prm", "par_water_ions.inp"))
        sys.exit(0 if have and os.path.isfile(src) and recorded_archive(run) == file_sha(src) else 1)

    source = os.path.abspath(os.path.expanduser(sys.argv[1]))
    if not os.path.exists(source):
        sys.exit(f"error: {source} does not exist")
    run = os.path.abspath(os.path.expanduser(sys.argv[2] if len(sys.argv) > 2 else "."))
    os.makedirs(run, exist_ok=True)

    found = find_sources(source)
    missing = [w for w in WANTED if w not in found]
    if missing:
        sys.exit(f"error: {source} does not contain {', '.join(missing)}.\n"
                 "       Use toppar_c36_jul24.tgz (or a later release) from "
                 "https://mackerell.umaryland.edu/charmm_ff.shtml")

    outputs = {
        "top_all36_prot.rtf": build_topology(found["top_all36_prot.rtf"]),
        "par_all36m_prot.prm": check_parameters(found["par_all36m_prot.prm"]),
        "par_water_ions.inp": build_water_ions(found["toppar_water_ions.str"]),
    }
    for name, data in outputs.items():
        with open(os.path.join(run, name), "wb") as f:
            f.write(data)

    with open(os.path.join(run, "charmm36_source.txt"), "w") as f:
        f.write(f"CHARMM36 files built by build_charmm36_files.py from {os.path.basename(source)}\n")
        if os.path.isfile(source):
            f.write(f"archive SHA-256: {file_sha(source)}\n")
        f.write("SHA-256 of the released files they were built from:\n")
        for name in WANTED:
            f.write(f"  {sha(found[name])}  {name}\n")
    print(f"CHARMM36m files built from {os.path.basename(source)}:")
    print("  top_all36_prot.rtf   (released file + AUTOGENERATE ANGLE DIHE)")
    print("  par_all36m_prot.prm  (released file, unchanged)")
    print("  par_water_ions.inp   (parameter section of toppar_water_ions.str)")


if __name__ == "__main__":
    main()
