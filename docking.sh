#!/bin/bash

source /etc/modules.sh
module load autodock-gpu

# MGLTools environment
source $HOME/mgltools_x86_64Linux2_1.5.7/bin/mglenv.sh
dir=$HOME/mgltools_x86_64Linux2_1.5.7/MGLToolsPckgs/AutoDockTools/Utilities24

# Define box scales to iterate through
#BOXSCALES=(0.8 1.0 1.25 1.5)
BOXSCALES=(1.0)

# Save starting directory
START_DIR=$(pwd)

# Function to check required files
check_required_files() {
    local missing_files=0
    
    if [ ! -f "${START_DIR}/bs_dim_center.tcl" ]; then
        echo "Error: bs_dim_center.tcl not found in ${START_DIR}"
        missing_files=1
    fi
    
    # Check if ref.pdb exists (for redocking mode)
    if [ -f "${START_DIR}/ref.pdb" ]; then
        REDOCKING_MODE=1
        if [ ! -f "${START_DIR}/calc_RMSD_lig-complex.tcl" ]; then
            echo "Error: calc_RMSD_lig-complex.tcl not found in ${START_DIR}"
            missing_files=1
        fi
    else
        REDOCKING_MODE=0
        # For regular docking, check for holo complex and different RMSD script
        if [ -f "${START_DIR}/holo_processed_complex.pdb" ] && [ -f "${START_DIR}/calc_RMSD_lig-complex.tcl" ]; then
            RMSD_AVAILABLE=1
        else
            RMSD_AVAILABLE=0
            echo "Note: RMSD calculation will be skipped (missing holo_processed_complex.pdb or calc_RMSD_lig-complex.tcl)"
        fi
    fi
    
    return $missing_files
}

# Function to count receptors
count_receptors() {
    local count=0
    for rec_file in ${START_DIR}/rec/*.pdb; do
        if [ -f "$rec_file" ]; then
            ((count++))
        fi
    done
    echo $count
}

# Check required files
if ! check_required_files; then
    exit 1
fi

# Determine if single or multiple receptor mode
NUM_RECEPTORS=$(count_receptors)
if [ $NUM_RECEPTORS -eq 0 ]; then
    echo "Error: No PDB files found in rec directory"
    exit 1
elif [ $NUM_RECEPTORS -eq 1 ]; then
    echo "Single receptor mode detected"
    SINGLE_RECEPTOR_MODE=1
else
    echo "Multiple receptor mode detected ($NUM_RECEPTORS receptors)"
    SINGLE_RECEPTOR_MODE=0
fi

# Main docking loop for each ligand
cd ${START_DIR}/ligands
for ligand_file in *.pdbqt; do
    if [ ! -f "$ligand_file" ]; then
        echo "No PDBQT files found in ligands directory"
        continue
    fi
    
    ligand_base="${ligand_file%.*}"
    echo "Processing ligand: $ligand_file"
    
    # Loop through each box scale
    for boxscale in "${BOXSCALES[@]}"; do
        echo "=========================================="
        echo "Processing ligand $ligand_file with boxscale $boxscale"
        echo "=========================================="
        
        # Create boxscale-specific directory for this ligand
        ligand_dir="${ligand_base}_boxscale_${boxscale}"
        mkdir -p ${START_DIR}/ligands/$ligand_dir
        
        # Process each receptor with current boxscale
        for rec_file in ${START_DIR}/rec/*.pdb; do
            if [ ! -f "$rec_file" ]; then
                echo "No PDB files found in rec directory"
                continue
            fi
            
            rec_name=$(basename "$rec_file" .pdb)
            echo "  Processing receptor: $rec_name"
            
            # Go to rec directory to prepare receptor and grid
            cd ${START_DIR}/rec
            
            # VMD for box calculation
            vmd -dispdev none $rec_file -e ${START_DIR}/bs_dim_center.tcl
            
            # Check if bs_dimension.dat was created
            if [ ! -f "bs_dimension.dat" ]; then
                echo "Error: bs_dimension.dat not created by VMD"
                continue
            fi
            
            # Scale the grid points
            pts=$(head -n 1 bs_dimension.dat | awk -v scale="${boxscale}" 'BEGIN{FS=",";OFS=","}{printf "%d,%d,%d\n", $1*scale,$2*scale,$3*scale}')
            cnt=$(tail -n 1 bs_dimension.dat)
            
            # Clean up bs_dimension.dat
            rm -f bs_dimension.dat
            
            # Prepare receptor (only once, not for each boxscale)
            if [ ! -f ${rec_name}.pdbqt ]; then
                echo "  Preparing receptor PDBQT..."
                python $dir/prepare_receptor4.py -r $rec_file -o ${rec_name}.pdbqt -U nphs_lps_nonstdres -A checkhydrogens
            fi
            
            # Create a subdirectory for this boxscale to avoid overwriting grid files
            grid_dir="grid_boxscale_${boxscale}"
            mkdir -p ${grid_dir}
            cd ${grid_dir}
            
            # Copy receptor files to grid directory
            cp ../${rec_name}.pdb ./
            cp ../${rec_name}.pdbqt ./
            
            # Grid creation
            if [ ! -f ${rec_name}.glg ]; then
                # -y for to change the gridcenter relateive to crystal ligand
                echo "  Generating grid with boxscale ${boxscale}..."
                $dir/prepare_gpf4.py -r ${rec_name}.pdbqt -p npts="${pts}" -p gridcenter="${cnt}" -p spacing=0.375 -l ${START_DIR}/ligands/$ligand_file -p ligand_types="A,C,NA,OA,N,SA,HD,F,S,Cl,Br,P" -o ${rec_name}.gpf -y
                $HOME/AUTODOCK/autogrid4 -p ${rec_name}.gpf -l ${rec_name}.glg
                
                # Check if grid files were created
                if [ ! -f "${rec_name}.maps.fld" ]; then
                    echo "  Error: Grid generation failed. Expected file ${rec_name}.maps.fld not found"
                    ls -la
                fi
            fi
            
            # Go to ligand directory for docking
            cd ${START_DIR}/ligands/$ligand_dir
            
            # Prepare docking based on single or multiple receptor mode
            if [ $SINGLE_RECEPTOR_MODE -eq 0 ]; then
                # Multiple receptor mode
                
                # Create receptor subdirectory
                mkdir -p ${rec_name}
                cd ${rec_name}
                
                # Prepare docking parameter file
                echo "  Preparing docking parameters..."
                python $dir/prepare_dpf4.py -l ${START_DIR}/ligands/$ligand_file -r ${START_DIR}/rec/${rec_name}.pdbqt -o ${rec_name}_dock.dpf
                
                # Go back to ligand_boxscale directory
                cd ..
                
                # Run autodock_gpu
                echo "  Running docking..."
                #autodock_gpu_128wi -ffile ${START_DIR}/rec/${grid_dir}/${rec_name}.maps.fld -lfile ${START_DIR}/ligands/$ligand_file -nrun 10 > ${rec_name}.log 2> ${rec_name}.err
                autodock_gpu_128wi -ffile ${START_DIR}/rec/${grid_dir}/${rec_name}.maps.fld -lfile ${START_DIR}/ligands/$ligand_file -nrun 1 > ${rec_name}.log 2> ${rec_name}.err
                
                # Go up one level to where output files are created
                cd ../
                
                # Move files back
                mv ${ligand_base}.dlg ${ligand_dir}/${rec_name}.dlg
                mv ${ligand_base}.xml ${ligand_dir}/${rec_name}.xml
                
                # Go back to working directory
                cd ${ligand_dir}
                
                # Move all files to receptor subdirectory
                mv ${rec_name}.dlg ${rec_name}/
                mv ${rec_name}.xml ${rec_name}/
                mv ${rec_name}.log ${rec_name}/
                mv ${rec_name}.err ${rec_name}/
                
                # Processing in receptor subdirectory
                cd ${rec_name}
                
            else
                # Single receptor mode - work in current directory
                echo "  Preparing docking parameters..."
                python $dir/prepare_dpf4.py -l ${START_DIR}/ligands/$ligand_file -r ${START_DIR}/rec/${rec_name}.pdbqt -o ${rec_name}_dock.dpf
                
                echo "  Running docking..."
                autodock_gpu_128wi -ffile ${START_DIR}/rec/${grid_dir}/${rec_name}.maps.fld -lfile ${START_DIR}/ligands/$ligand_file -resnam ${rec_name} -nrun 1 #-nrun 10
                
                # Wait for output files
                sleep 2
            fi
            
            # Check if docking was successful
            if [ -f ${rec_name}.dlg ]; then
                echo "  Docking completed successfully"
            else
                echo "  Warning: ${rec_name}.dlg not found"
                echo "  Current directory: $(pwd)"
                ls -la *.dlg *.xml 2>/dev/null || echo "  No output files found"
                if [ $SINGLE_RECEPTOR_MODE -eq 0 ]; then
                    cd ..
                fi
                continue
            fi
            
            # Process docking results
            echo "  Processing docking results..."
            grep -e "DOCKED: MODEL" -e "DOCKED: USER    Estimated Free Energy of Binding" -e "DOCKED: ATOM" -e "DOCKED: ENDMDL" ${rec_name}.dlg | \
            sed -e 's/DOCKED: MODEL/MODEL/g' -e 's/DOCKED: USER/REMARK/g' -e 's/DOCKED: ATOM/ATOM/g' -e 's/DOCKED: ENDMDL/ENDMDL/g' > ${rec_name}.tmp
            
            # Split ligand poses and create rec-lig complex
            csplit -z -f ${rec_name}_pose ${rec_name}.tmp '/^MODEL/' '{*}'
            
            # Copy receptor file to current directory
            cp ${START_DIR}/rec/${rec_name}.pdb ./
            
            n=1
            for i in ${rec_name}_pose*; do
                if [ -f "$i" ]; then
                    mv "$i" "${rec_name}_pose$n.pdb"
                    (grep -v "END" ${rec_name}.pdb && cat "${rec_name}_pose$n.pdb") > ${rec_name}_complex$n.pdb
                    cat ${rec_name}_complex$n.pdb >> complex_${rec_name}.pdb
                    rm ${rec_name}_complex$n.pdb
                    ((n++))
                fi
            done
            
            # Clean up temporary files
            rm -f ${rec_name}.pdb ${rec_name}.tmp ${rec_name}_pose*.pdb
            
            # RMSD calculation
            if [ -f complex_${rec_name}.pdb ]; then
                echo "  Calculating RMSD..."
                mkdir -p ${rec_name}_rmsd/
                
                if [ $REDOCKING_MODE -eq 1 ]; then
                    # Redocking mode - use ref.pdb
                    cp ${START_DIR}/ref.pdb ${START_DIR}/calc_RMSD_lig-complex.tcl ./complex_${rec_name}.pdb ${rec_name}_rmsd/
                    cd ${rec_name}_rmsd/
                    mv complex_${rec_name}.pdb complex.pdb
                    vmd -dispdev none -e calc_RMSD_lig-complex.tcl
                elif [ $RMSD_AVAILABLE -eq 1 ]; then
                    # Regular docking with RMSD - use holo complex
                    cp ${START_DIR}/holo_processed_complex.pdb ${START_DIR}/calc_RMSD_lig-complex.tcl ./complex_${rec_name}.pdb ${rec_name}_rmsd/
                    cd ${rec_name}_rmsd/
                    mv complex_${rec_name}.pdb complex.pdb
                    vmd -dispdev none -e calc_RMSD_lig-complex.tcl
                fi
                
                if [ -f RMSD.dat ]; then
                    mv RMSD.dat ../RMSD_complex_${rec_name}.dat
                fi
                cd ../
                rm -rf ${rec_name}_rmsd/
            fi
            
            # Return to parent directory if in multiple receptor mode
            if [ $SINGLE_RECEPTOR_MODE -eq 0 ]; then
                cd ..
            fi
        done
        
        # Generate sorted results for this boxscale
        echo "  Generating sorted results..."
        cd ${START_DIR}/ligands/$ligand_dir
        
        if [ $SINGLE_RECEPTOR_MODE -eq 1 ]; then
            # Single receptor mode
            if ls RMSD_complex* 1> /dev/null 2>&1; then
                grep '' RMSD_complex* | awk '{printf("%s\t %.5f\n", $1, $2);}' | sort -nk2 > sorted_RMSD.dat
            fi
            if ls *.dlg 1> /dev/null 2>&1; then
                grep "RANKING" *.dlg | awk '{printf("%s\t %.2f\n", $3, $4);}' > sorted_scoring.dat
            fi
        else
            # Multiple receptor mode
            if ls */RMSD_complex* 1> /dev/null 2>&1; then
                grep '' */RMSD_complex* | awk '{printf("%s\t %.5f\n", $1, $2);}' | sort -nk2 > sorted_RMSD.dat
            fi
            if ls */*.dlg 1> /dev/null 2>&1; then
                grep "RANKING" */*.dlg | awk '{printf("%s\t %d\t %.2f\n", $1, $4, $5);}' | sort -nk3 > sorted_scoring.dat
            fi
        fi
    done
done

# Return to starting directory
cd $START_DIR
echo "Docking completed for all boxscales"
echo "Mode: $([ $SINGLE_RECEPTOR_MODE -eq 1 ] && echo "Single receptor" || echo "Multiple receptors ($NUM_RECEPTORS)")"