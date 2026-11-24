# Show the built TMV rod in VMD, with one coat protein and the protein fused
# to it highlighted.
#
#   vmd -e load_rod.tcl                     shows rod.pdb
#   vmd -e load_rod.tcl -args rod_min.pdb   shows another coordinate file
#
# The GUI runs this after 'Display PDB' and after 'Minimize Fusion'.

set coords rod.pdb
if {[info exists argv] && [llength $argv] > 0} { set coords [lindex $argv 0] }

mol new rod.psf
mol addfile $coords waitfor all
mol delrep 0 top

# Coat protein A and the added protein fused to it, AX
# (segment names as written by TMV_pgn_writer_template.py).
mol representation CPK
mol color ColorID 1
mol selection "segname A AX"
mol material Opaque
mol addrep top

# Everything, as lines coloured by atom.
mol representation Lines
mol color Name
mol selection "all"
mol material Transparent
mol addrep top

puts "Showing $coords."
