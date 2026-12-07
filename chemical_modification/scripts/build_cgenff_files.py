#!/usr/bin/env python3
"""build_cgenff_files.py - build eviVLP's CGenFF files from the official release.

eviVLP does not redistribute the CHARMM General Force Field. setup.sh downloads
the official CHARMM36 toppar archive from the MacKerell lab, and this script
builds the three files the GUI reads from CGenFF 4.6 inside it:

  top_all36_cgenff_CBD_template.rtf   CGenFF 4.6 topology + eviVLP edits + residues
  top_all36_cgenff_CBD.rtf            working copy of the above (the GUI resets it)
  par_all36_cgenff.prm                CGenFF 4.6 parameters, NBFIX-filtered for NAMD

usage:
  python3 build_cgenff_files.py <toppar archive .tgz or folder> [run folder]
  python3 build_cgenff_files.py --check <toppar archive .tgz or folder>

--check only reports (by exit status) whether the archive holds the official
CGenFF 4.6 files; setup.sh uses it to pick a usable archive.

The archive may be toppar_c36_jul22.tgz, toppar_c36_jul24.tgz or
toppar_c36_feb26.tgz (which ships CGenFF 4.6 as *_cgenff_v4.6.*). Both input
files are checked against the SHA-256 of the official CGenFF 4.6 release, and
the topology result is checked against the file eviVLP was validated with, so
a different or edited input stops the build instead of producing something
subtly different.

The run folder (default: current directory) must already contain
par_all36m_prot.prm and par_GUI.prm or par_GUI_template.prm (setup.sh copies
them there); they decide which NBFIX lines NAMD can satisfy.
"""
import hashlib
import os
import sys
import tarfile

HERE = os.path.dirname(os.path.abspath(__file__))

# Official CGenFF 4.6 files (identical in toppar_c36_jul22, _jul24 and the
# *_v4.6 copies in _feb26).
RTF_SHA = "e65b135e6fe721a77f89e097318ede9e33d3af19cfb9599788d99ce489f4f81e"
PRM_SHA = "a648bec684712a56fc64262a6be14613989eb9f2ada9f60223036a9bc6f984cd"
RTF_NAMES = ("top_all36_cgenff.rtf", "top_all36_cgenff_v4.6.rtf")
PRM_NAMES = ("par_all36_cgenff.prm", "par_all36_cgenff_v4.6.prm")
# top_all36_cgenff_CBD_template.rtf as built from the shipped residue file, and
# that residue file. (2026-12-07: in the residue file, two BOND lines of RESI
# CYE named the sulfur "S" instead of "SG", and one IMPR line of RESI BBQ named
# the cap hydrogen "H8" instead of "HX"; both hashes were updated with the fix.)
TEMPLATE_SHA = "84b8ba08a86afe8b6089a093bf5b26083c85532903299f298bf483dc209e1cec"
RESIDUES_SHA = "9b50f49bc7631466ba812b9f6c52845dd8f01ef5abb54b004d73f2782b2a4473"

RESIDUES = "evivlp_cgenff_residues.rtf"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def find_inputs(source, quiet=False):
    """Return {kind: bytes} for the CGenFF 4.6 rtf and prm in an archive or folder.

    With quiet=True an unusable source returns None instead of exiting.
    """
    found = {}
    want = {"rtf": (RTF_NAMES, RTF_SHA), "prm": (PRM_NAMES, PRM_SHA)}

    def consider(name, read):
        base = os.path.basename(name)
        for kind, (names, digest) in want.items():
            if base in names and kind not in found:
                data = read()
                if sha(data) == digest:
                    found[kind] = data

    if os.path.isdir(source):
        for root, _, files in os.walk(source):
            for f in files:
                p = os.path.join(root, f)
                consider(p, lambda p=p: open(p, "rb").read())
    else:
        try:
            with tarfile.open(source, "r:*") as tar:
                for m in tar.getmembers():
                    if m.isfile():
                        consider(m.name, lambda m=m: tar.extractfile(m).read())
        except (tarfile.TarError, OSError, EOFError) as e:
            if quiet:
                return None
            sys.exit(f"error: {source} could not be read as a toppar archive ({e}).\n"
                     "       Delete it and re-run ./setup.sh to download it again.")
    missing = [k for k in want if k not in found]
    if missing and quiet:
        return None
    if missing:
        sys.exit(
            f"error: {source} does not contain the official CGenFF 4.6 "
            + " and ".join({"rtf": "topology", "prm": "parameters"}[k] for k in missing)
            + ".\n       Use toppar_c36_jul24.tgz (or jul22 / feb26) from "
            "https://mackerell.umaryland.edu/charmm_ff.shtml")
    return found


def find_line(lines, text, start=0):
    for i in range(start, len(lines)):
        if lines[i] == text:
            return i
    sys.exit(f"error: expected line not found in CGenFF 4.6 topology: {text!r}")


def replace_line(lines, old, new):
    lines[find_line(lines, old)] = new


def build_rtf(official, residues_path):
    L = official.decode("utf-8").split("\n")

    # 1. Corrections to the released file that psfgen needs.
    replace_line(L, "IMPR N6 H62 H61 C6 C6 C5  N1  N6",
                 "IMPR N6   C6   H61  H62        C6   N1   C5   N6        ")
    replace_line(L, "IMPR C\tOT1 OT2\tCA", "IMPR OT1 CA OT2 C")
    replace_line(L, "ATOM,   CG1   CG2R61   0.215", "ATOM   CG1   CG2R61   0.215")
    for a, b in (("H12", "H2 "), ("H13", "H3 ")):
        i = next((k for k, l in enumerate(L)
                  if l.startswith("IC     H11     B1      *C1     " + a)), None)
        if i is None:
            sys.exit(f"error: BORN IC line for {a} not found")
        L[i] = L[i].replace("*C1     " + a, "*C1     " + b, 1)
    replace_line(L, "!RESI TIP3          0.00 NOANG NODIH ! H2O, tip3p water model, "
                    "generate using noangle nodihedral",
                 "!RESI TIP3          0.00  ! H2O, tip3p water model, "
                 "generate using noangle nodihedral")

    # 2. Protein atom types the eviVLP residues share with CHARMM36m, and
    #    automatic angle/dihedral generation for them.
    def insert_after(anchor, new):
        i = find_line(L, anchor)
        L[i + 1:i + 1] = new

    i = find_line(L, "!hydrogens")
    L[i:i] = ["AUTOGENERATE ANGLE DIHE", ""]
    insert_after("!hydrogens", [
        "MASS  -1  H          1.00800 H ! polar H",
        "MASS  -1  HB1        1.00800 H ! backbone H",
        "MASS  -1  HA3        1.00800 H !"])
    insert_after("!carbons", [
        "MASS  -1  C         12.01100 C ! carbonyl C, peptide backbone",
        "MASS  -1  CT1       12.01100 C ! aliphatic sp3 C for CH",
        "MASS  -1  CT3       12.01100 C ! aliphatic sp3 C for CH3"])
    insert_after("!nitrogens", ["MASS  -1  NH1       14.00700 N ! peptide nitrogen"])
    insert_after("!oxygens", ["MASS  -1  O         15.99940 O ! carbonyl oxygen"])

    # 3. The eviVLP reference residues replace the closing comment block.
    end = max(k for k, l in enumerate(L) if l.startswith("IC H11  CA1  *C1  H14"))
    head = "\n".join(L[:end + 1]) + "\n\n"
    res = open(residues_path, encoding="utf-8").read()
    block = res.split("!---\n", 1)[1]
    return (head + block + "END").encode("utf-8")


def build_prm_release(official):
    """CGenFF 4.6 parameters + the SOD/CLA entries eviVLP's release copy carries."""
    L = official.decode("utf-8").split("\n")
    i = find_line(L, "!miscellaneous")
    L[i + 1:i + 1] = ["MASS  -1  SOD       22.98977 ! Sodium Ion",
                      "MASS  -1  CLA       35.45000 ! Chloride Ion"]
    j = next((k for k, l in enumerate(L) if l.startswith("BRGA3    0.0 ")), None)
    if j is None:
        sys.exit("error: BRGA3 nonbonded line not found in CGenFF 4.6 parameters")
    L[j + 1:j + 1] = ["SOD      0.0       -0.0469     1.41075! Na",
                      "CLA      0.0       -0.1500     2.2700 ! Cl"]
    return "\n".join(L).encode("utf-8")


def main():
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
        print(__doc__.strip())
        sys.exit(0 if len(sys.argv) > 1 else 1)
    if sys.argv[1] == "--check":
        if len(sys.argv) < 3:
            sys.exit("usage: build_cgenff_files.py --check <toppar archive or folder>")
        src = os.path.abspath(os.path.expanduser(sys.argv[2]))
        sys.exit(0 if os.path.exists(src) and find_inputs(src, quiet=True) else 1)
    if sys.argv[1] == "--residues-current":
        # exit 0 if the template in the run folder was built with the residue
        # file that is there now (setup.sh rebuilds the template otherwise)
        run = os.path.abspath(os.path.expanduser(sys.argv[2] if len(sys.argv) > 2 else "."))
        try:
            block = open(os.path.join(run, RESIDUES), encoding="utf-8").read().split("!---\n", 1)[1]
            template = open(os.path.join(run, "top_all36_cgenff_CBD_template.rtf"),
                            encoding="utf-8").read()
        except (OSError, IndexError):
            sys.exit(1)
        sys.exit(0 if template.endswith(block + "END") else 1)
    source = os.path.abspath(os.path.expanduser(sys.argv[1]))
    if not os.path.exists(source):
        sys.exit(f"error: {source} does not exist")
    run = os.path.abspath(os.path.expanduser(sys.argv[2] if len(sys.argv) > 2 else "."))

    residues = next((p for p in (os.path.join(run, RESIDUES),
                                 os.path.join(HERE, "..", "data", RESIDUES))
                     if os.path.exists(p)), None)
    if residues is None:
        sys.exit(f"error: {RESIDUES} not found in {run}")

    inputs = find_inputs(source)
    print(f"CGenFF 4.6 topology and parameters found in {os.path.basename(source)} "
          "(SHA-256 verified)")

    rtf = build_rtf(inputs["rtf"], residues)
    if sha(open(residues, "rb").read()) == RESIDUES_SHA:
        if sha(rtf) != TEMPLATE_SHA:
            sys.exit("error: the rebuilt topology does not match the validated "
                     "top_all36_cgenff_CBD_template.rtf")
        note = "matches the shipped residue file"
    else:
        note = f"built with a locally edited {RESIDUES}"
    with open(os.path.join(run, "top_all36_cgenff_CBD_template.rtf"), "wb") as f:
        f.write(rtf)
    working = os.path.join(run, "top_all36_cgenff_CBD.rtf")
    if not os.path.exists(working):
        with open(working, "wb") as f:
            f.write(rtf)
    print(f"  top_all36_cgenff_CBD_template.rtf  ({note})")

    release = os.path.join(run, "par_all36_cgenff_release_v4.6.prm")
    with open(release, "wb") as f:
        f.write(build_prm_release(inputs["prm"]))
    others = [os.path.join(run, "par_all36m_prot.prm")]
    gui = os.path.join(run, "par_GUI.prm")
    others.append(gui if os.path.exists(gui) else os.path.join(run, "par_GUI_template.prm"))
    for o in others:
        if not os.path.exists(o):
            sys.exit(f"error: {o} is missing; run setup.sh so the run folder is complete")
    sys.path.insert(0, HERE)
    import filter_cgenff_nbfix
    sys.argv = ["filter_cgenff_nbfix.py", release,
                os.path.join(run, "par_all36_cgenff.prm")] + others
    cwd = os.getcwd()
    os.chdir(run)
    try:
        sys.argv = [sys.argv[0]] + [os.path.basename(p) for p in sys.argv[1:]]
        filter_cgenff_nbfix.main()
    finally:
        os.chdir(cwd)


if __name__ == "__main__":
    main()
