# create_concat_autodock.tcl
# Concatenate AutoDock-GPU redock poses into a single multi-MODEL PDB.
# Mirrors the logic of create_concat.tcl (Homology modeling), adapted for:
#   redock/model_<N>/pose_<NNNN>/docking_rigid/<boxscale>/complex_rec.pdb
#
# Differences handled here:
#   - Protein records kept as ATOM
#   - Ligand records (resname AP5/ADP/AMP/AP5/B4P/GP5/G5P) relabeled ATOM -> HETATM
#   - AutoDock columns (e.g. "+0.00 +0.07   +0.494 C") rewritten to standard
#     occupancy/tempFactor/element so atom records are PDB-conformant
#   - Atom-count parity enforced: only poses whose (protein, ligand) counts
#     match the detected mode are written; others logged and skipped
#
# Usage:  vmd -dispdev text -e create_concat_autodock.tcl
#    or:  tclsh create_concat_autodock.tcl   (pure Tcl, no VMD needed)

# ---------------- Configuration ----------------
set SOURCE_DIR   "redock"
set FILE_TAIL    "docking_rigid"          ;# boxscale dir auto-detected below
set OUTFILE      "concat.pdb"
set SKIPLOG      "skipped_files.log"

# Residue names treated as ligand (relabel to HETATM)
set LIG_RESNAMES {AP5 ADP AMP B4P GP5 G5P A5P}

# ---------------- Helpers ----------------

# Numeric sort of model_<N> directories
proc sort_models {dirs} {
    set pairs {}
    foreach d $dirs {
        set n 999999
        if {[regexp {model_(\d+)$} $d -> m]} { scan $m %d n }
        lappend pairs [list $n $d]
    }
    set out {}
    foreach p [lsort -integer -index 0 $pairs] { lappend out [lindex $p 1] }
    return $out
}

# Numeric sort of pose_<NNNN> directories
proc sort_poses {dirs} {
    set pairs {}
    foreach d $dirs {
        set n 999999
        if {[regexp {pose_(\d+)$} $d -> m]} { scan $m %d n }
        lappend pairs [list $n $d]
    }
    set out {}
    foreach p [lsort -integer -index 0 $pairs] { lappend out [lindex $p 1] }
    return $out
}

# Is this residue name a ligand?
proc is_ligand {resname lig_list} {
    return [expr {[lsearch -exact $lig_list [string trim $resname]] >= 0}]
}

# Reformat one ATOM/HETATM line into a clean, fixed-column PDB record.
# Reads coords + serial/name/resname/chain/resid from fixed columns,
# rewrites occupancy=1.00, tempFactor=0.00, and a sane element guess.
# record_override: "ATOM  " or "HETATM" (6 chars) forces the leading tag.
proc reformat_pdb_line {line record_override lig_list} {
    # PDB fixed columns (1-based -> 0-based substr):
    #   1-6  record, 7-11 serial, 13-16 name, 17 altLoc, 18-20 resName,
    #   22 chain, 23-26 resSeq, 31-38 x, 39-46 y, 47-54 z,
    #   55-60 occ, 61-66 temp, 77-78 element
    set serial  [string trim [string range $line 6 10]]
    set name    [string range $line 12 15]
    set altloc  [string range $line 16 16]
    set resname [string range $line 17 19]
    set chain   [string range $line 21 21]
    set resseq  [string trim [string range $line 22 25]]
    set x [string trim [string range $line 30 37]]
    set y [string trim [string range $line 38 45]]
    set z [string trim [string range $line 46 53]]

    # Element: trust cols 77-78 if alnum, else derive from atom name
    set elem [string trim [string range $line 76 77]]
    if {![regexp {^[A-Za-z]{1,2}$} $elem]} {
        # AutoDog element field may be AD types (NA, OA, HD...) -> map to real element
        set raw [string trim $name]
        regexp {([A-Za-z]+)} $raw -> letters
        set elem [string range $letters 0 0]
        # two-letter elements
        if {[regexp {^(CL|BR|NA|MG|ZN|FE|MN|CA|SE)} [string toupper $raw] -> two]} {
            set elem [string totitle $two]
        }
    }
    # Normalize AutoDock pseudo-elements in the element slot
    switch -- [string toupper $elem] {
        OA { set elem O }
        NA { set elem N }
        SA { set elem S }
        HD { set elem H }
        HS { set elem H }
        A  { set elem C }
    }

    set rec $record_override
    # Right-justify serial in 5, name handling per PDB convention (keep as-is, 4 wide)
    return [format "%-6s%5d %-4s%1s%-3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s" \
        $rec $serial $name $altloc $resname $chain $resseq $x $y $z 1.00 0.00 [string toupper $elem]]
}

# ---------------- Detect boxscale ----------------
set first_model [lindex [sort_models [glob -nocomplain -type d $SOURCE_DIR/model_*]] 0]
if {$first_model eq ""} { puts "ERROR: no model_* dirs in $SOURCE_DIR"; exit 1 }
set first_pose [lindex [sort_poses [glob -nocomplain -type d $first_model/pose_*]] 0]
set boxscale ""
foreach bs [glob -nocomplain -type d $first_pose/$FILE_TAIL/*] {
    set boxscale [file tail $bs]; break
}
if {$boxscale eq ""} { puts "ERROR: cannot detect boxscale under $first_pose/$FILE_TAIL/"; exit 1 }
set PATTERN "$FILE_TAIL/$boxscale/complex_rec.pdb"
puts "Boxscale: $boxscale"
puts "Pattern : $PATTERN"

# ---------------- Pass 1: survey atom counts ----------------
puts "\n=== Pass 1: surveying counts ==="
set records {}   ;# list of {pdbfile n_prot n_lig label}
array set protcount {}
array set ligcount {}

foreach model_dir [sort_models [glob -nocomplain -type d $SOURCE_DIR/model_*]] {
    foreach pose_dir [sort_poses [glob -nocomplain -type d $model_dir/pose_*]] {
        set pdb "$pose_dir/$PATTERN"
        if {![file exists $pdb]} continue
        set np 0; set nl 0
        set fh [open $pdb r]
        while {[gets $fh line] >= 0} {
            if {![regexp {^(ATOM|HETATM)} $line]} continue
            set resname [string range $line 17 19]
            if {[is_ligand $resname $LIG_RESNAMES]} { incr nl } else { incr np }
        }
        close $fh
        set label "[file tail $model_dir]/[file tail $pose_dir]"
        lappend records [list $pdb $np $nl $label]
        incr protcount($np)
        incr ligcount($nl)
    }
}
puts "Total poses found: [llength $records]"

# Mode of protein and ligand counts
proc mode_of {arrname} {
    upvar 1 $arrname a
    set best ""; set bestc -1
    foreach k [array names a] {
        if {$a($k) > $bestc} { set bestc $a($k); set best $k }
    }
    return $best
}
set exp_prot [mode_of protcount]
set exp_lig  [mode_of ligcount]
puts "Expected protein atoms: $exp_prot"
puts "Expected ligand  atoms: $exp_lig"

# ---------------- Pass 2: write concat ----------------
puts "\n=== Pass 2: writing $OUTFILE ==="
file delete -force $OUTFILE $SKIPLOG
set out [open $OUTFILE w]
set log [open $SKIPLOG w]
set model 1
set kept 0; set skipped 0

foreach rec $records {
    lassign $rec pdb np nl label
    if {$np != $exp_prot || $nl != $exp_lig} {
        puts $log "$label: prot=$np (exp $exp_prot) lig=$nl (exp $exp_lig)"
        incr skipped
        continue
    }
    puts $out [format "MODEL     %4d" $model]
    set fh [open $pdb r]
    while {[gets $fh line] >= 0} {
        if {![regexp {^(ATOM|HETATM)} $line]} continue
        set resname [string range $line 17 19]
        if {[is_ligand $resname $LIG_RESNAMES]} {
            puts $out [reformat_pdb_line $line "HETATM" $LIG_RESNAMES]
        } else {
            puts $out [reformat_pdb_line $line "ATOM  " $LIG_RESNAMES]
        }
    }
    close $fh
    puts $out "TER"
    puts $out "ENDMDL"
    incr model
    incr kept
}
puts $out "END"
close $out
close $log

puts "Frames written : $kept"
puts "Frames skipped : $skipped (see $SKIPLOG)"

# ---------------- Sanity ----------------
set na 0; set nh 0; set nm 0
set fh [open $OUTFILE r]
while {[gets $fh line] >= 0} {
    if {[string match "ATOM*"   $line]} { incr na }
    if {[string match "HETATM*" $line]} { incr nh }
    if {[string match "MODEL*"  $line]} { incr nm }
}
close $fh
puts "\n=== Sanity on $OUTFILE ==="
puts "MODEL frames : $nm"
puts "ATOM lines   : $na"
puts "HETATM lines : $nh"
if {$kept > 0} {
    puts "Protein/frame: [expr {$na/$kept}] (exp $exp_prot)"
    puts "Ligand/frame : [expr {$nh/$kept}] (exp $exp_lig)"
}
if {[info exists quit]} { quit }
quit