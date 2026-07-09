#------------------------------------------------------------
# reorder_ref_to_autodock.tcl
#
# Reorders atom lines in new_ref_reordered.pdb so that for each
# residue the heavy-atom order matches that in the AutoDock-GPU
# redocked model PDB.
#------------------------------------------------------------

proc get_resname {line} { return [string trim [string range $line 17 19]] }
proc get_chain   {line} { return [string trim [string range $line 21 21]] }
proc get_resnum  {line} { return [string trim [string range $line 22 25]] }
proc get_atom_name {line} { return [string trim [string range $line 12 15]] }

proc is_atom_line {line} {
    return [expr {[string match "ATOM*" $line] || [string match "HETATM*" $line]}]
}

proc is_hydrogen {atom_name} {
    set first [string index $atom_name 0]
    if {$first eq "H"} { return 1 }
    if {[string is digit $first] && [string length $atom_name] > 1} {
        if {[string index $atom_name 1] eq "H"} { return 1 }
    }
    return 0
}

proc normalize_atom_name {atom} {
    if {$atom eq "OP1"} { return "O1P" }
    if {$atom eq "OP2"} { return "O2P" }
    return $atom
}

proc normalize_resname {resname} {
    if {$resname eq "HIE" || $resname eq "HID" || $resname eq "HIP"} { return "HIS" }
    if {$resname eq "CYX" || $resname eq "CYM"} { return "CYS" }
    if {$resname eq "ASH"} { return "ASP" }
    if {$resname eq "GLH"} { return "GLU" }
    return $resname
}

# --- Step 1: Read AutoDock-GPU redocked model ---
set model_file "pipeline_results_gpu/redock/model_0/pose_0000/docking_rigid/1.0/complex_rec.pdb"
set f [open $model_file r]
set model_lines [split [read $f] "\n"]
close $f

array set model_resname_count {}
array set model_atom_order {}
set prev_resid ""
set cur_key ""

foreach line $model_lines {
    if {[string match "ENDMDL*" $line]} { break }
    if {![is_atom_line $line]} { continue }

    set resname [get_resname $line]
    set resnum  [get_resnum $line]
    set atom    [get_atom_name $line]
    set resid   "${resname}_${resnum}"

    if {$resid ne $prev_resid} {
        set norm_rn [normalize_resname $resname]
        if {![info exists model_resname_count($norm_rn)]} {
            set model_resname_count($norm_rn) 0
        }
        set cur_idx $model_resname_count($norm_rn)
        set cur_key "${norm_rn}#${cur_idx}"
        incr model_resname_count($norm_rn)
        set model_atom_order($cur_key) {}
        set prev_resid $resid
    }

    if {[is_hydrogen $atom]} { continue }

    # Normalize atom name before storing so ref names will match
    lappend model_atom_order($cur_key) [normalize_atom_name $atom]
}

puts "Model residue types found:"
foreach rn [lsort [array names model_resname_count]] {
    puts "  $rn: $model_resname_count($rn) residue(s)"
}

# --- Step 2: Read reference PDB ---
set ref_file "new_ref_reordered.pdb"
set f [open $ref_file r]
set ref_lines [split [read $f] "\n"]
close $f

set header {}
set footer {}
set atom_lines {}

foreach line $ref_lines {
    if {[is_atom_line $line]} {
        lappend atom_lines $line
    } elseif {[string match "TER*" $line] || [string match "END*" $line]} {
        lappend footer $line
    } else {
        lappend header $line
    }
}

# --- Step 3: Group reference atoms by residue ---
array set ref_resname_count {}
set ref_residue_keys {}
array set ref_atom_lines {}
set prev_ref_resid ""
set cur_ref_key ""

foreach line $atom_lines {
    set resname [get_resname $line]
    set chain   [get_chain $line]
    set resnum  [get_resnum $line]
    set resid   "${chain}_${resname}_${resnum}"

    if {$resid ne $prev_ref_resid} {
        set norm_rn [normalize_resname $resname]
        if {![info exists ref_resname_count($norm_rn)]} {
            set ref_resname_count($norm_rn) 0
        }
        set cur_idx $ref_resname_count($norm_rn)
        set cur_ref_key "${norm_rn}#${cur_idx}"
        incr ref_resname_count($norm_rn)
        lappend ref_residue_keys $cur_ref_key
        set ref_atom_lines($cur_ref_key) {}
        set prev_ref_resid $resid
    }

    lappend ref_atom_lines($cur_ref_key) $line
}

puts ""
puts "Reference residue types found:"
foreach rn [lsort [array names ref_resname_count]] {
    puts "  $rn: $ref_resname_count($rn) residue(s)"
}

# --- Step 4: Reorder each reference residue using model atom order ---
set new_atom_lines {}
set reordered_count 0
set kept_count 0
array set reordered_lines_per_key {}

set standard_aa {ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL}

foreach key $ref_residue_keys {
    set lines_list $ref_atom_lines($key)

    array unset atom_dict
    array set atom_dict {}
    set orig_order {}

    foreach line $lines_list {
        set atom [get_atom_name $line]
        if {![info exists atom_dict($atom)]} {
            set atom_dict($atom) {}
            lappend orig_order $atom
        }
        lappend atom_dict($atom) $line
    }

    if {[info exists model_atom_order($key)]} {
        set target_order $model_atom_order($key)
        incr reordered_count

        set resname [lindex [split $key "#"] 0]
        if {[lsearch -exact $standard_aa $resname] == -1} {
            puts ""
            puts "DEBUG $key:"
            puts "  Model target order ([llength $target_order] atoms): [join $target_order {, }]"
            puts "  Ref original order ([llength $orig_order] atoms):   [join $orig_order {, }]"
        }
    } else {
        set target_order $orig_order
        incr kept_count
    }

    set new_lines {}
    array unset used
    array set used {}

    foreach atom $target_order {
        if {[info exists atom_dict($atom)] && ![info exists used($atom)]} {
            foreach l $atom_dict($atom) { lappend new_lines $l }
            set used($atom) 1
        }
    }

    # Append any remaining ref atoms not present in model target order
    foreach atom $orig_order {
        if {![info exists used($atom)] && [info exists atom_dict($atom)]} {
            foreach l $atom_dict($atom) { lappend new_lines $l }
            set used($atom) 1
        }
    }

    # Store reordered lines per key for accurate verification
    set reordered_lines_per_key($key) $new_lines

    foreach l $new_lines { lappend new_atom_lines $l }
}

# --- Step 5: Write output ---
set out_file "ref.pdb"
set f [open $out_file w]
foreach l $header { if {[string length $l] > 0} { puts $f $l } }
puts $f ""
foreach l $new_atom_lines { puts $f $l }
puts $f ""
foreach l $footer { if {[string length $l] > 0} { puts $f $l } }
close $f

puts ""
puts "Reordered: $reordered_count residues, Kept original: $kept_count residues"
puts "Output written to $out_file"

# --- Verification: show non-standard residue atom order ---
puts ""
puts "=== Non-standard residue atom order comparison ==="
foreach key [lsort [array names model_atom_order]] {
    set resname [lindex [split $key "#"] 0]
    if {[lsearch -exact $standard_aa $resname] == -1} {
        puts ""
        puts "Residue: $key"
        puts "  Model order:  [join $model_atom_order($key) {, }]"
        if {[info exists reordered_lines_per_key($key)]} {
            set ref_atoms_out {}
            foreach line $reordered_lines_per_key($key) {
                lappend ref_atoms_out [get_atom_name $line]
            }
            puts "  Ref order:    [join $ref_atoms_out {, }]"
        } else {
            puts "  Ref order:    (key not found in ref)"
        }
    }
}

quit

