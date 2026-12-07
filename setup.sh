#!/bin/bash
# EVI (repository eviVLP) one-command setup: evi-chem, the chemical-modification
# GUI (./GUI), and evi-gen, the genetic-modification GUI (./GGUI), each in its
# own run folder.
#
#   git clone https://github.com/PhaedrusD/eviVLP.git
#   cd eviVLP
#   ./setup.sh            # run folders default to ~/eviVLP_run and ~/eviVLP_run_genetic
#   ./setup.sh ~/my_dir   # or choose one: ~/my_dir and ~/my_dir_genetic
#
# What it does: checks the build prerequisites (installing them with Homebrew
# on macOS when it can), lays out the flat run folder the GUI needs, builds the
# GUI and the IC generators there, downloads the CHARMM36m and CGenFF force
# fields from their official source and builds eviVLP's copies of them (no
# force-field file is stored in this repository), and reports where VMD and
# NAMD were found.
# Re-running it is safe: files you edited in the run folder are never
# overwritten (sync_repo.py skips a newer destination).
set -e
RUN_DIR="${1:-$HOME/eviVLP_run}"
RUN_DIR="${RUN_DIR%/}"
GEN_DIR="${RUN_DIR}_genetic"
REPO="$(cd "$(dirname "$0")" && pwd)"
OS="$(uname -s)"
ok()   { printf '  [ok]   %s\n' "$*"; }
warn() { printf '  [!!]   %s\n' "$*"; }
need_brew() {
    if command -v brew >/dev/null 2>&1; then return 0; fi
    warn "Homebrew not found - install it from https://brew.sh then re-run, or install '$1' yourself."
    return 1
}

echo "eviVLP setup"
echo "  repo:       $REPO"
echo "  run folder: $RUN_DIR   (chemical modification)"
echo "              $GEN_DIR   (genetic modification)"
echo
echo "1. Build prerequisites"
if [ "$OS" = "Darwin" ] && ! xcode-select -p >/dev/null 2>&1; then
    warn "Xcode command-line tools missing; running 'xcode-select --install' (finish the dialog, then re-run)."
    xcode-select --install || true
    exit 1
fi
command -v g++ >/dev/null 2>&1 && ok "g++ $(g++ --version | head -1)" || { warn "g++ not found"; exit 1; }

for tool in wx-config:wxwidgets obabel:open-babel python3:python; do
    exe="${tool%%:*}"; pkg="${tool##*:}"
    if command -v "$exe" >/dev/null 2>&1; then
        ok "$exe ($(command -v "$exe"))"
    elif [ "$OS" = "Darwin" ] && need_brew "$pkg"; then
        echo "  installing $pkg with Homebrew..."
        brew install "$pkg"
    else
        warn "$exe not found - install package '$pkg' and re-run."; exit 1
    fi
done
# Python packages the pipeline scripts import: NumPy throughout, Biopython in
# the capsid makers (Bio.PDB). MDAnalysis is needed only by the genetic GUI.
for mod in numpy:numpy Bio:biopython; do
    imp="${mod%%:*}"; pkg="${mod##*:}"
    if python3 -c "import $imp" >/dev/null 2>&1; then
        ok "python package $pkg"
    else
        echo "  installing $pkg..."
        python3 -m pip install --user "$pkg" || python3 -m pip install --user --break-system-packages "$pkg"
    fi
done

echo
echo "2. Run folder (flat layout of chemical_modification/{src,scripts,tcl,data})"
python3 "$REPO/sync_repo.py" --pull --module chemical_modification --gui "$RUN_DIR" | tail -4

echo
echo "2b. CHARMM36m and CGenFF 4.6 (downloaded from the MacKerell lab; eviVLP does not redistribute them)"
# One official archive supplies everything: the CHARMM36m protein and water/ion
# files (build_charmm36_files.py) and CGenFF 4.6 (build_cgenff_files.py).
# An archive is used when it is given with EVIVLP_TOPPAR, sits in the run
# folder or in ~/Downloads, and otherwise it is downloaded. The files are
# rebuilt whenever a different archive from the one they were built from is
# found, so pointing EVIVLP_TOPPAR at a newer release updates them.
TOPPAR_URL="https://mackerell.umaryland.edu/download.php?filename=CHARMM_ff_params_files/toppar_c36_jul24.tgz"
TOPPAR="${EVIVLP_TOPPAR:-}"
if [ -z "$TOPPAR" ]; then
    # use the first saved archive that really holds both (an older or incomplete
    # download is skipped, not treated as an error)
    for f in "$RUN_DIR"/toppar_c36_*.tgz "$HOME"/Downloads/toppar_c36_*.tgz \
             "$HOME"/Downloads/toppar_c36_*.tar "$HOME"/Downloads/toppar_c36_*.tar.gz; do
        if [ -f "$f" ] && python3 "$RUN_DIR/build_cgenff_files.py" --check "$f" \
                       && python3 "$RUN_DIR/build_charmm36_files.py" --check "$f"; then
            TOPPAR="$f"; break
        fi
    done
fi
FF_FILES="top_all36_prot.rtf par_all36m_prot.prm par_water_ions.inp top_all36_cgenff_CBD_template.rtf par_all36_cgenff.prm"
FF_COMPLETE=1
for f in $FF_FILES; do [ -f "$RUN_DIR/$f" ] || FF_COMPLETE=0; done
if [ -z "$TOPPAR" ] && [ "$FF_COMPLETE" = 0 ]; then
    TOPPAR="$RUN_DIR/toppar_c36_jul24.tgz"
    echo "  downloading toppar_c36_jul24.tgz (CHARMM36 + CGenFF force-field files)..."
    if ! curl -fL --retry 2 -o "$TOPPAR" "$TOPPAR_URL"; then
        rm -f "$TOPPAR"
        warn "download failed. Download toppar_c36_jul24.tgz yourself from"
        warn "  https://mackerell.umaryland.edu/charmm_ff.shtml"
        warn "save it in ~/Downloads (as the .tgz, or the .tar Safari unpacks it to), then re-run ./setup.sh"
        exit 1
    fi
fi
if [ -z "$TOPPAR" ]; then
    ok "force-field files already in the run folder (built from $(sed -n 1p "$RUN_DIR/charmm36_source.txt" 2>/dev/null | sed 's/.* from //'))"
elif [ "$FF_COMPLETE" = 1 ] && python3 "$RUN_DIR/build_charmm36_files.py" --built-from "$TOPPAR" "$RUN_DIR" \
                            && python3 "$RUN_DIR/build_cgenff_files.py" --residues-current "$RUN_DIR"; then
    ok "force-field files already built from $(basename "$TOPPAR")"
else
    # Reached for a new archive, and also when evivlp_cgenff_residues.rtf has
    # changed since the template was built (the template embeds those residues).
    # The CGenFF topology template is a file you may edit; keep the previous one.
    [ -f "$RUN_DIR/top_all36_cgenff_CBD_template.rtf" ] && \
        cp "$RUN_DIR/top_all36_cgenff_CBD_template.rtf" "$RUN_DIR/top_all36_cgenff_CBD_template.rtf.previous"
    if python3 "$RUN_DIR/build_charmm36_files.py" "$TOPPAR" "$RUN_DIR" \
       && python3 "$RUN_DIR/build_cgenff_files.py" "$TOPPAR" "$RUN_DIR"; then
        ok "CHARMM36m and CGenFF files built from $(basename "$TOPPAR")"
    else
        warn "could not build the force-field files from $TOPPAR (see the message above)."
        exit 1
    fi
fi

echo
echo "3. Build"
if ( cd "$RUN_DIR" && make -s all ); then
    ok "GUI, IC_naa, IC_ntrm_NPC, IC_table_one built in $RUN_DIR"
else
    warn "build failed - see the compiler output above. Nothing else to do until it builds."
    exit 1
fi

echo
echo "4. Genetic-modification GUI (flat layout of genetic_modification/{src,scripts,tcl,data})"
# Nothing in this step can stop the chemical GUI from being usable, so its
# failures are warnings.
if python3 -c "import MDAnalysis" >/dev/null 2>&1; then
    ok "python package MDAnalysis"
else
    echo "  installing MDAnalysis..."
    python3 -m pip install --user MDAnalysis || python3 -m pip install --user --break-system-packages MDAnalysis \
        || warn "could not install MDAnalysis; the genetic GUI's 'Process PDB' step needs it (pip install MDAnalysis)"
fi
python3 "$REPO/sync_repo.py" --pull --module genetic_modification --gui "$GEN_DIR" | tail -4
# The genetic GUI builds with CHARMM36m: the files built from the official
# archive in step 2b are copied here, so both run folders always use the same ones.
for f in top_all36_prot.rtf par_all36m_prot.prm par_water_ions.inp charmm36_source.txt; do
    cp "$RUN_DIR/$f" "$GEN_DIR/$f"
done
ok "CHARMM36m protein and water/ion files in $GEN_DIR"
if ( cd "$GEN_DIR" && make -s all ); then
    ok "GGUI, rotate, rotate_TMV built in $GEN_DIR"
    # Earlier versions named this binary GUI; remove a stale copy so ./GUI is never the old genetic build.
    rm -f "$GEN_DIR/GUI"
else
    warn "the genetic build failed - see the compiler output above. The chemical GUI is not affected."
fi

echo
echo "5. Simulation programs (the GUIs look these up at startup; override with EVIVLP_VMD / EVIVLP_NAMD)"
VMD="${EVIVLP_VMD:-$(command -v vmd || ls -d /Applications/VMD*.app/Contents/MacOS/startup.command.csh 2>/dev/null | tail -1)}"
NAMD="${EVIVLP_NAMD:-$(command -v namd3 || ls "$HOME"/Downloads/NAMD*/namd3 /Applications/NAMD*/namd3 2>/dev/null | tail -1)}"
[ -n "$VMD"  ] && ok "VMD:  $VMD"   || warn "VMD not found. Install VMD 1.9.4+ into /Applications (https://www.ks.uiuc.edu/Research/vmd/) or export EVIVLP_VMD=/path/to/vmd"
[ -n "$NAMD" ] && ok "NAMD: $NAMD"  || warn "NAMD not found. Unpack NAMD 3.x into ~/Downloads (https://www.ks.uiuc.edu/Research/namd/) or export EVIVLP_NAMD=/path/to/namd3"
# Right build for this Mac's processor, and not quarantined? (macOS only)
if [ "$OS" = "Darwin" ]; then
    case "$(uname -m)" in
        arm64)  echo "  This Mac has an Apple-silicon processor: download the ARM64 builds of VMD and NAMD." ;;
        x86_64) echo "  This Mac has an Intel processor: download the x86_64 builds of VMD and NAMD." ;;
    esac
    sh "$RUN_DIR/check_tools.sh" "$VMD" "$NAMD" | while IFS= read -r line; do
        case "$line" in WARNING:*) warn "${line#WARNING: }" ;; *) ok "$line" ;; esac
    done
fi

echo
echo "Done. Start a GUI from its own run folder:"
echo "  cd \"$RUN_DIR\" && ./GUI     # evi-chem: chemical modification"
echo "  cd \"$GEN_DIR\" && ./GGUI    # evi-gen:  genetic modification"
echo "Test inputs:"
echo "  chemical: $REPO/case_studies/case_study1_TMV_TEMPO/inputs/TEMPO.pdb (override file nitroxide_overrides.prm beside it)"
echo "  genetic:  $REPO/case_studies/case_study2_QB_zdomain/inputs/2SPZ_P8.pdb"
