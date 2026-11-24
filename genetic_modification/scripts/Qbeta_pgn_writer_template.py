# Writes QB_capsid.pgn, the psfgen script that builds the Qbeta capsid with the
# added protein fused to the C-terminus of selected coat proteins.
#
# The two values below are placeholders. The GUI fills them in before it runs
# this script (FileProcessor::ProcessQbetaFile) and restores the template
# afterwards, so this file is not valid Python until they are filled in.
#
#   FUSE_EVERY   every Nth A-conformer chain carries the added protein:
#                10 gives 6 copies, 5 gives 12, 3 gives 20. A value of 1
#                means "All": every chain of all three conformers (180).
#   FIRST_RESID  residue number of the added protein's first residue.
FUSE_EVERY = **
FIRST_RESID = "r*s"

FUSE_ALL = (FUSE_EVERY == 1)
LAST_COAT_RESID = 132        # C-terminal residue of the Qbeta coat protein

# Define the initial lines to write to the file
lines = [
    "# vmd -dispdev text -e QB_capsid.pgn",
    "package require psfgen",
    "topology top_all27_prot_na_CBD.inp",
    "pdbalias residue HIS HSE",
    "pdbalias atom ILE CD1 CD"
]

# Write the initial lines to the file
file_path = 'QB_capsid.pgn'
with open(file_path, 'w') as f:
    for line in lines:
        f.write(line + '\n')
    f.write('\n')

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

def coat_chain(seg, pdb, fused):
    """psfgen lines for one coat protein chain.

    Every coat protein keeps the topology's default N-terminus (NTER, -NH3+).
    A chain that is not fused also keeps the default C-terminus (CTER, -COO-).
    A fused chain has no free C-terminus: its last residue stays a plain
    residue (last NONE) and the CLNK patch joins its carbonyl carbon to the
    added protein's nitrogen, giving an ordinary peptide bond.
    """
    ends = '; last NONE' if fused else ''
    return [f'segment {seg} {{pdb {pdb}{ends}}}',
            f'coordpdb {pdb} {seg}']

def added_protein(seg, pdb, coat_seg):
    """psfgen lines for one copy of the added protein and its peptide link.

    Its first residue is a plain residue (first NONE): that nitrogen becomes
    the amide nitrogen of the new peptide bond. Its own C-terminus is free and
    keeps the default CTER.
    """
    return [f'segment {seg} {{pdb {pdb}; first NONE}}',
            f'coordpdb {pdb} {seg}',
            f'patch CLNK  {coat_seg}:{LAST_COAT_RESID} {seg}:{FIRST_RESID}']

# Generate segments and coordinates for the fit_puzzle
fit_puzzle = []

# Segment names: A-conformer chains are numbers 0-59, B 60-119, C 120-179;
# the added proteins fused to them are 240-299, 300-359 and 360-419.
# tcl/load_capsid.tcl highlights the added proteins by these names.
conformers = [('QB_A', 0, 240, lambda i: i % FUSE_EVERY == 0),
              ('QB_B', 60, 300, lambda i: FUSE_ALL),
              ('QB_C', 120, 360, lambda i: FUSE_ALL)]

for prefix, coat_offset, added_offset, is_fused in conformers:
    for i in range(0, 60):
        fit_puzzle += coat_chain(number_to_letters(i + coat_offset),
                                 f'{prefix}_com{i}.pdb', is_fused(i))
    for i in range(0, 60):
        if is_fused(i):
            fit_puzzle += added_protein(number_to_letters(i + added_offset),
                                        f'patch_com{i}.pdb',
                                        number_to_letters(i + coat_offset))

# Write the fit_puzzle data to the file
with open(file_path, 'a') as f:
    f.write('\n'.join(fit_puzzle) + '\n\n')

# Define the final lines to append to the file
lines = [
    "guesscoord",
    "regenerate angles dihedrals",
    "guesscoord",
    "writepdb capsid.pdb",
    "writepsf capsid.psf",
    "exit"
]

# Append the final lines to the file
with open(file_path, 'a') as f:
    for line in lines:
        f.write(line + '\n')
