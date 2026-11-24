# solvate.tcl - written by the GUI from solvate_template.tcl
# vmd -dispdev text -e solvate.tcl
#
# Build a water box around the minimized structure and add NaCl:
# 10 A of water beyond the protein in every direction, 0.2 M salt.
package require solvate
package require autoionize
solvate {{STEM}}.psf {{STEM}}_min.pdb -t 10 -o {{STEM}}_water
autoionize -psf {{STEM}}_water.psf -pdb {{STEM}}_water.pdb -sc 0.2 -o {{STEM}}_wb
exit
