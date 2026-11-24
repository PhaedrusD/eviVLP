# Show the built Qbeta capsid in VMD, with the added proteins highlighted.
#
#   vmd -e load_capsid.tcl                        shows capsid.pdb
#   vmd -e load_capsid.tcl -args capsid_min.pdb   shows another coordinate file
#
# The GUI runs this after 'Display PDB' and after 'Minimize Fusion'.

set coords capsid.pdb
if {[info exists argv] && [llength $argv] > 0} { set coords [lindex $argv 0] }

mol new capsid.psf
mol addfile $coords waitfor all
mol delrep 0 top

# Segment names are letters counted like spreadsheet columns
# (0 -> A, 25 -> Z, 26 -> AA, ...), as in Qbeta_pgn_writer_template.py.
proc number_to_letters {n} {
    set s ""
    while {$n >= 0} {
        set s "[format %c [expr {65 + $n % 26}]]$s"
        set n [expr {$n / 26 - 1}]
    }
    return $s
}

# The added proteins are segments 240-299 (IG ... KN); only those fused in
# this build exist. One cartoon representation covers all of them.
set added {}
for {set i 240} {$i < 300} {incr i} { lappend added [number_to_letters $i] }
set sel [atomselect top "segname $added"]
set found [lsort -unique [$sel get segname]]
$sel delete
if {[llength $found] > 0} {
    mol representation NewCartoon
    mol color ColorID 7
    mol selection "segname $found"
    mol material Glossy
    mol addrep top
}

# Everything, as lines coloured by atom.
mol representation Lines
mol color Name
mol selection "all"
mol material Transparent
mol addrep top

puts "Showing $coords: [llength $found] added protein(s) highlighted."
