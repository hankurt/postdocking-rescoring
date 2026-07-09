set outfile [open "RMSD.dat" w]

# Reference structure
mol new ref.pdb type pdb

# Structure to be aligned
set mol [mol new complex.pdb type pdb waitfor all]

#expr bs
set reference_bs [atomselect 0 "noh protein and resid 14 15 16 17 18 19 20 40 41 58 62 64 91 94 98 125 129 139 140 158 169 195"]
set compare_bs   [atomselect 1 "noh protein and resid 14 15 16 17 18 19 20 40 41 58 62 64 91 94 98 125 129 139 140 158 169 195"]

# RMSD calculation selection for ligand
set reference_ligand [atomselect 0 {resname AP5 and not name ".*H.*}]
set aligned_ligand [atomselect 1 {resname AP5 and not name ".*H.*}]

## Get the number of frames in the complex.pdb file
set num_steps [molinfo $mol get numframes]
for {set frame 0} {$frame < $num_steps} {incr frame} {
    $compare_bs frame $frame
    animate goto $frame
    set trans_mat [measure fit $compare_bs $reference_bs]
    $compare_bs move $trans_mat
    $aligned_ligand frame $frame
    $aligned_ligand move $trans_mat
    set rmsd_lig [measure rmsd $aligned_ligand $reference_ligand]
    puts $outfile "$frame $rmsd_lig"
}

close $outfile
quit
