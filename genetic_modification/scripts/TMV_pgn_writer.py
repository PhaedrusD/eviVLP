# Writes TMV_capsid.pgn, the psfgen script that builds a 49-subunit TMV rod
# with the added protein fused to the C-terminus of every coat protein.
import os

LAST_COAT_RESID = 158        # C-terminal residue of the TMV coat protein

def number_to_letters(n):
    """Convert a number to a letter combination (e.g., 0 -> A, 25 -> Z, 26 -> AA, 27 -> AB, etc.)."""
    result = []
    while n >= 0:
        remainder = n % 26
        result.append(chr(ord('A') + remainder))
        n = n // 26 - 1
        if n < 0:
            break
    return ''.join(reversed(result))

def first_two_resids(pdb):
    """Residue numbers of the first two residues in a PDB file."""
    seen = []
    with open(pdb) as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')):
                r = line[22:26].strip()
                if r not in seen:
                    seen.append(r)
                    if len(seen) == 2:
                        return seen
    raise SystemExit(f'{pdb}: fewer than two residues; cannot join it to the coat protein')

def generate_vmd_script():
    base_dir = os.getcwd()  # the flat run folder the GUI launches scripts from
    output_file = f"{base_dir}/TMV_capsid.pgn"

    # Build the script content
    script_content = []

    # Header
    script_content.extend([
        '# vmd -dispdev text -e TMV_capsid.pgn',
        'package require psfgen',
        'topology top_all36_prot.rtf',
        'pdbalias residue HIS HSE',
        'pdbalias atom ILE CD1 CD',
        # TMV_template.pdb names the C-terminal oxygens of Thr158 OT1/OT2.
        # In a fused chain that residue is a plain residue with one oxygen, O,
        # so read OT1's coordinates as O (OT2 is dropped).
        'pdbalias atom THR OT1 O',
        ''
    ])

    # Coat proteins. Every one carries the added protein, so none has a free
    # C-terminus: the last residue stays a plain residue (last NONE) and the
    # LINK patch below joins its carbonyl carbon to the added protein's
    # nitrogen. The N-terminus keeps the topology default (NTER, -NH3+).
    for i in range(0, 49):
        letters = number_to_letters(i)
        script_content.append(f'segment {letters} {{pdb TMV{i}.pdb; last NONE}}')
        script_content.append(f'coordpdb TMV{i}.pdb {letters}')

    # The added protein, one copy per coat protein. Its first residue is a
    # plain residue (first NONE): that nitrogen becomes the amide nitrogen of
    # the new peptide bond. Its own C-terminus keeps the default CTER.
    #
    # LINK is CHARMM36's patch for joining two segments. It names four
    # residues: the last two of the coat protein and the first two of the
    # added protein, so that it can also set the backbone correction maps
    # (CMAP) of the two residues that meet.
    for i in range(0, 49):
        letters2 = number_to_letters(i+49)
        letters = number_to_letters(i)
        pdb = f'TMV_patch_com{i}.pdb'
        r1, r2 = first_two_resids(pdb)
        script_content.append(f'segment {letters2} {{pdb {pdb}; first NONE}}')
        script_content.append(f'coordpdb {pdb} {letters2}')
        script_content.append(f'patch LINK {letters}:{LAST_COAT_RESID - 1} {letters}:{LAST_COAT_RESID} {letters2}:{r1} {letters2}:{r2}')

    script_content.extend(['', ''])  # Blank lines

    # Footer. Solvation is a separate, later step (the GUI's "Solvate and
    # Minimize"), so that the water is built around the minimized structure.
    script_content.extend([
        'guesscoord',
        'regenerate angles dihedrals',
        'guesscoord',
        'writepdb rod.pdb',
        'writepsf rod.psf',
        'exit'
    ])

    # Write everything at once
    with open(output_file, 'w') as f:
        f.write('\n'.join(script_content))

    print(f"Script completed successfully! {output_file} has been generated.")

generate_vmd_script()
