# calc_fnat_all-poses.tcl  (run in VMD:  vmd -dispdev text -e calc_fnat_all-poses.tcl)
#
# Fnat (fraction of native contacts recovered) for every pose in a concatenated
# multi-frame PDB (e.g. all docking poses of an ensemble). Native contacts are
# taken from the reference; each frame is scored against them.
#
# Input:  ref.pdb     (reference / native complex)
#         concat.pdb  (all poses as consecutive frames)
# Output: fnat_all.txt  ("<frame_index> <fnat>" per line)

# ===================== EDIT THIS BLOCK ==============================
set ligname "ADP"     ;# ligand residue name
set ligresid ""       ;# optional: specific ligand resid (e.g. "182"); "" = any
set cutoff 5.0        ;# contact cutoff in Angstrom
set outfile "fnat_all.txt"
# ===================================================================

set ligsel "noh resname $ligname"
if {$ligresid ne ""} { set ligsel "$ligsel and resid $ligresid" }
set contact "protein and same residue as (noh and within $cutoff of ($ligsel))"

# Native contacts from the reference.
mol new ref.pdb type pdb
set native_res [lsort -integer -unique [[atomselect 0 $contact] get resid]]
set n_native [llength $native_res]
puts "Native contact residues ($n_native): $native_res"
if {$n_native == 0} {
    puts "ERROR: no native contacts in ref.pdb (check ligname '$ligname', resid '$ligresid', cutoff $cutoff)."
    quit
}

# Score every frame of the pose trajectory.
mol new concat.pdb type pdb waitfor all
set nframes [molinfo 1 get numframes]
puts "Total frames in concat.pdb: $nframes"

set fp [open $outfile w]
for {set i 0} {$i < $nframes} {incr i} {
    set model_res [lsort -integer -unique [[atomselect 1 $contact frame $i] get resid]]
    set recovered 0
    foreach r $native_res {
        if {[lsearch -exact $model_res $r] >= 0} { incr recovered }
    }
    puts $fp "$i [expr {double($recovered) / double($n_native)}]"
    if {$i % 100 == 0} { puts "Frame $i / $nframes" }
}
close $fp
puts "Done. Wrote $nframes Fnat values to $outfile"
quit
