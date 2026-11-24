# VMD TCL script to trim capsid.pdb around a central atom
# Centers on segname A, resid 132, atom name C
# Cuts to 100 Angstrom box and exports as XYZ
# vmd -dispdev text -e trim_capsid.tcl

# Load the PDB file
mol new capsid.pdb type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all

# Get the molecule ID (should be 0 for the first loaded molecule)
set molid [molinfo top]

# Define the central atom selection
# Try resid 132 first, then 131 as backup
set central_atom_sel [atomselect $molid "segname A and resid 132 and name C"]
if {[$central_atom_sel num] == 0} {
    puts "Resid 132 not found, trying resid 131..."
    $central_atom_sel delete
    set central_atom_sel [atomselect $molid "segname A and resid 131 and name C"]
}

# Check if we found the central atom
if {[$central_atom_sel num] == 0} {
    puts "ERROR: Central atom not found! Check segname A, resid 132/131, name C"
    exit
} elseif {[$central_atom_sel num] > 1} {
    puts "WARNING: Multiple atoms match the criteria. Using the first one."
}

# Get the coordinates of the central atom
set center_coords [lindex [$central_atom_sel get {x y z}] 0]
set center_x [lindex $center_coords 0]
set center_y [lindex $center_coords 1]
set center_z [lindex $center_coords 2]

puts "Central atom found at coordinates: $center_x, $center_y, $center_z"

# Define the box size (100 Angstroms in each direction)
set box_size 175.0
set half_box [expr $box_size / 2.0]

# Calculate box boundaries
set x_min [expr $center_x - $half_box]
set x_max [expr $center_x + $half_box]
set y_min [expr $center_y - $half_box]
set y_max [expr $center_y + $half_box]
set z_min [expr $center_z - $half_box]
set z_max [expr $center_z + $half_box]

puts "Box boundaries:"
puts "X: $x_min to $x_max"
puts "Y: $y_min to $y_max"
puts "Z: $z_min to $z_max"

# Create selection for atoms within the box
set box_selection [atomselect $molid "x >= $x_min and x <= $x_max and y >= $y_min and y <= $y_max and z >= $z_min and z <= $z_max"]

puts "Number of atoms in original structure: [atomselect $molid all] num]"
puts "Number of atoms within box: [$box_selection num]"

# Check if we have atoms in the selection
if {[$box_selection num] == 0} {
    puts "ERROR: No atoms found within the specified box!"
    exit
}

# Get atom information for XYZ file
set atoms [$box_selection get {element x y z}]
set num_atoms [$box_selection num]

# Write XYZ file
set outfile [open "partial_capsid.xyz" w]

# Write number of atoms
puts $outfile $num_atoms

# Write comment line
puts $outfile "Trimmed capsid centered on segname A resid 132 atom C, box size ${box_size}A"

# Write atom coordinates
foreach atom $atoms {
    set element [lindex $atom 0]
    set x [lindex $atom 1]
    set y [lindex $atom 2]
    set z [lindex $atom 3]
    
    # Handle cases where element might be empty or numeric
    if {$element == "" || [string is integer $element]} {
        set element "C"  ; # Default to carbon if element is unclear
    }
    
    # Format: element x y z
    puts $outfile [format "%s %.6f %.6f %.6f" $element $x $y $z]
}

close $outfile

puts "Successfully wrote partial_capsid.xyz with $num_atoms atoms"

# Clean up selections
$central_atom_sel delete
$box_selection delete

puts "Script completed successfully!"

exit