# calc_fnat.tcl  (run in VMD:  vmd -dispdev text -e calc_fnat.tcl)
#
# Fnat (fraction of native contacts recovered) for a single docked complex.
# Native contacts = protein residues within CUTOFF A of the ligand in the
# reference; Fnat = fraction of those residues also contacted in the model.
#
# Input:  ref.pdb          (reference / native complex)
#         complex_rec.pdb  (model complex to score)
# Output: printed to stdout.

# ===================== EDIT THIS BLOCK ==============================
set ligname "ADP"     ;# ligand residue name
set ligresid ""       ;# optional: specific ligand resid (e.g. "182"); "" = any
set cutoff 5.0        ;# contact cutoff in Angstrom
# ===================================================================

set ligsel "noh resname $ligname"
if {$ligresid ne ""} { set ligsel "$ligsel and resid $ligresid" }
set contact "protein and same residue as (noh and within $cutoff of ($ligsel))"

mol new ref.pdb type pdb
mol new complex_rec.pdb type pdb waitfor all

set native_res [lsort -integer -unique [[atomselect 0 $contact] get resid]]
set n_native [llength $native_res]
set model_res [lsort -integer -unique [[atomselect 1 $contact] get resid]]

set recovered 0
foreach r $native_res {
    if {[lsearch -exact $model_res $r] >= 0} { incr recovered }
}
set fnat [expr {$n_native > 0 ? double($recovered) / double($n_native) : 0.0}]

puts [format "Native contacts:    %d" $n_native]
puts [format "Native residues:    %s" $native_res]
puts [format "Model contacts:     %d" [llength $model_res]]
puts [format "Recovered:          %d" $recovered]
puts [format "Fnat:               %.2f" $fnat]
quit
