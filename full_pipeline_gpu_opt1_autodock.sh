#!/bin/bash
#==============================================================================
# full_pipeline_gpu.sh
#
# GPU VERSION: Complete pipeline using pmemd.cuda for AMBER rescoring
#
# Key differences from CPU version:
#   - Uses pmemd.cuda with periodic box (no explicit water)
#   - Processes one model at a time on GPU (GPU is single-threaded for AMBER)
#   - Much faster than CPU despite sequential processing
#
# Flow: Extract poses -> Fit coordinates -> Solvate (ions only) -> GPU minimize -> Redock (using opt1)
# amber keeping resid added! @ 9June2026 -> after N-C-domain trimmed HM; critical to keep same BS-box def for redocking!
#==============================================================================

# Colors
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
CYAN='\033[0;36m'
NC='\033[0m'

usage() {
    cat << EOF
================================================================================
Full Pipeline GPU: AMBER Rescoring (pmemd.cuda) + Redocking
================================================================================

USAGE:
  $0 -i <input_dir> -p <param_dir> [options]

REQUIRED:
  -i, --input           Input directory with model folders (contains DLG files)
  -p, --param-dir       Ligand parameter directory (from 00_setup_ligand_library.sh)

OPTIONS:
  -o, --output          Output directory (default: ./pipeline_results_gpu)
  -l, --ligand          Ligand residue name (default: AP5)
  -r, --ref             Reference structure for RMSD calculation
  -c, --charge          Ligand net charge (default: -5)
  -b, --boxscale        Box scale for redocking (default: 1.0)
  -n, --nposes          Number of poses per model (default: 10)
  --start               Start from this model number (default: 0)
  --end                 End at this model number (default: 129)
  --only-amber          Only run AMBER rescoring, skip redocking
  --only-redock         Only run redocking (requires existing AMBER results)
  --redock-parallel     Number of parallel redocking jobs (default: 4)
  --dry-run             Show what would be done
  -h, --help            Show this help

EXAMPLES:
  # AP5 ligand (charge -5)
  $0 -i /path/to/docking/AP5 -p ./ligand_parameters/AP5 -r ref.pdb

  # ADP ligand (charge -3)
  $0 -i /path/to/docking/ADP -p ./ligand_parameters/ADP -l ADP -c -3 -r ref.pdb

  # AMP ligand (charge -2), models 0-50 only
  $0 -i /path/to/docking/AMP -p ./ligand_parameters/AMP -l AMP -c -2 --start 0 --end 50

  # Test single model (110)
  $0 -i /path/to/docking/AP5 -p ./ligand_parameters/AP5 --start 110 --end 110

  # Only AMBER rescoring (skip redocking)
  $0 -i /path/to/docking/AP5 -p ./ligand_parameters/AP5 --only-amber
    
================================================================================
EOF
    exit 1
}

# Defaults
INPUT_BASE=""
OUTPUT_DIR="./pipeline_results_gpu"
LIGAND="AP5"
PARAM_DIR=""
REF_STRUCTURE=""
LIG_CHARGE=-5
BOXSCALE="1.0"
START_MODEL=0
END_MODEL=129
ONLY_AMBER=0
ONLY_REDOCK=0
DRY_RUN=0
NPOSES=10
REDOCK_PARALLEL=4
BOX_BUFFER=12

while [[ $# -gt 0 ]]; do
    case $1 in
        -i|--input) INPUT_BASE="$2"; shift 2;;
        -o|--output) OUTPUT_DIR="$2"; shift 2;;
        -l|--ligand) LIGAND="$2"; shift 2;;
        -p|--param-dir) PARAM_DIR="$2"; shift 2;;
        -r|--ref) REF_STRUCTURE="$2"; shift 2;;
        -c|--charge) LIG_CHARGE="$2"; shift 2;;
        -b|--boxscale) BOXSCALE="$2"; shift 2;;
        --start) START_MODEL="$2"; shift 2;;
        --end) END_MODEL="$2"; shift 2;;
        --only-amber) ONLY_AMBER=1; shift;;
        --only-redock) ONLY_REDOCK=1; shift;;
        -n|--nposes) NPOSES="$2"; shift 2;;
        --redock-parallel) REDOCK_PARALLEL="$2"; shift 2;;
        --dry-run) DRY_RUN=1; shift;;
        -h|--help) usage;;
        *) echo "Unknown: $1"; usage;;
    esac
done

# Validate
if [[ -z "$INPUT_BASE" ]]; then
    echo -e "${RED}Error: -i/--input required (input directory with model folders)${NC}"
    usage
fi

if [[ -z "$PARAM_DIR" ]] && [[ $ONLY_REDOCK -eq 0 ]]; then
    echo -e "${RED}Error: -p/--param-dir required for AMBER rescoring${NC}"
    usage
fi

# Convert paths
INPUT_BASE=$(realpath "$INPUT_BASE")
OUTPUT_DIR=$(realpath -m "$OUTPUT_DIR")
SCRIPT_DIR=$(dirname $(realpath "$0"))

[[ -n "$PARAM_DIR" ]] && PARAM_DIR=$(realpath "$PARAM_DIR")
[[ -n "$REF_STRUCTURE" ]] && REF_STRUCTURE=$(realpath "$REF_STRUCTURE")

# Check for GPU
if ! command -v pmemd.cuda &> /dev/null && [[ $ONLY_REDOCK -eq 0 ]]; then
    echo -e "${RED}Error: pmemd.cuda not found! This script requires GPU-enabled AMBER.${NC}"
    exit 1
fi

# Find models
MODELS=()
for i in $(seq $START_MODEL $END_MODEL); do
    [[ -d "$INPUT_BASE/$i" ]] && MODELS+=($i)
done
NUM_MODELS=${#MODELS[@]}

if [[ $NUM_MODELS -eq 0 ]]; then
    echo -e "${RED}Error: No model directories found in $INPUT_BASE${NC}"
    exit 1
fi

echo ""
echo -e "${BLUE}================================================================${NC}"
echo -e "${BLUE}Full Pipeline GPU: AMBER Rescoring + Redocking${NC}"
echo -e "${BLUE}================================================================${NC}"
echo "Input:           $INPUT_BASE"
echo "Output:          $OUTPUT_DIR"
echo "Ligand:          $LIGAND"
echo "Parameters:      $PARAM_DIR"
echo "Ligand charge:   $LIG_CHARGE"
echo "Reference:       ${REF_STRUCTURE:-"(use docked pose)"}"
echo "Box scale:       $BOXSCALE"
echo "Poses/model:     $NPOSES"
echo "Models:          $NUM_MODELS (${START_MODEL}-${END_MODEL})"
echo "Redock parallel: $REDOCK_PARALLEL"
echo "Mode:            $([[ $ONLY_AMBER -eq 1 ]] && echo "AMBER only" || ([[ $ONLY_REDOCK -eq 1 ]] && echo "Redock only" || echo "Full pipeline"))"
echo "Engine:          pmemd.cuda (GPU)"
echo -e "${BLUE}================================================================${NC}"

[[ $DRY_RUN -eq 1 ]] && { echo -e "${YELLOW}DRY RUN - exiting${NC}"; exit 0; }

# Create directories
mkdir -p "$OUTPUT_DIR"/{amber,redock,logs,summary}

# Copy helper scripts
for f in bs_dim_center.tcl calc_RMSD_lig-complex.tcl docking.sh; do
    if [[ -f "./$f" ]]; then
        cp "./$f" "$OUTPUT_DIR/"
    elif [[ -f "$SCRIPT_DIR/$f" ]]; then
        cp "$SCRIPT_DIR/$f" "$OUTPUT_DIR/"
    fi
done

[[ -n "$REF_STRUCTURE" ]] && [[ -f "$REF_STRUCTURE" ]] && cp "$REF_STRUCTURE" "$OUTPUT_DIR/ref.pdb"

#==============================================================================
# Embedded GPU AMBER processing function
#==============================================================================
process_model_amber_gpu() {
    local MODEL=$1
    local DLG=$2
    local REC=$3
    local AMBER_OUT=$4
    
    echo "  Processing Model $MODEL with GPU..."
    
    # Create output directory
    mkdir -p "$AMBER_OUT"
    cd "$AMBER_OUT"
    
    #--------------------------------------------------------------------------
    # Extract poses from DLG
    #--------------------------------------------------------------------------
    grep '^DOCKED' "$DLG" | cut -c9- > all_docked.pdbqt
    cut -c-66 all_docked.pdbqt > all_docked.pdb
    
    TOTAL_POSES=$(grep -c "^ENDMDL" all_docked.pdb || echo "0")
    PROCESS_POSES=$((TOTAL_POSES < NPOSES ? TOTAL_POSES : NPOSES))
    
    if [[ $TOTAL_POSES -eq 0 ]]; then
        echo "    ERROR: No poses found in DLG"
        return 1
    fi
    
    echo "    Found $TOTAL_POSES poses, processing $PROCESS_POSES"
    
    # Split poses
    awk -v prefix="pose_" '
        /^MODEL/ { n++; filename = sprintf("%s%04d.pdb", prefix, n-1) }
        { if (n > 0) print > filename }
    ' all_docked.pdb
    
    #--------------------------------------------------------------------------
    # Prepare receptor (remove OXT atoms)
    #--------------------------------------------------------------------------
    grep -E "^(ATOM|HETATM|TER)" "$REC" | \
        grep -v "^END" | \
        grep -v " OXT " > receptor_clean.pdb
    
    #--------------------------------------------------------------------------
    # Create minimization input files
    #--------------------------------------------------------------------------
    cat > opt-restr1.in << 'MININ'
Minimization step 1: heavy restraints
 &cntrl
  imin=1, maxcyc=25000, ncyc=1000,
  ntb=1, ntr=1, cut=12.0,
  ntwx=100, ntwr=100,
  restraint_wt=0.3, restraintmask="!@H=",
  ntf=1, ntc=1,
 /
MININ

    cat > opt-restr2.in << 'MININ'
Minimization step 2: medium restraints
 &cntrl
  imin=1, maxcyc=25000, ncyc=1000,
  ntb=1, ntr=1, cut=12.0,
  ntwx=100, ntwr=100,
  restraint_wt=0.2, restraintmask="!@H=",
  ntf=1, ntc=1,
 /
MININ

    cat > opt-restr3.in << 'MININ'
Minimization step 3: light restraints
 &cntrl
  imin=1, maxcyc=25000, ncyc=1000,
  ntb=1, ntr=1, cut=12.0,
  ntwx=100, ntwr=100,
  restraint_wt=0.1, restraintmask="!@H=",
  ntf=1, ntc=1,
 /
MININ

    cat > opt-short.in << 'MININ'
Minimization step 4: unrestrained
 &cntrl
  imin=1, maxcyc=20000, ncyc=2000,
  ntb=1, cut=12.0,
  ntwx=100, ntwr=100,
  ntf=1, ntc=1,
 /
MININ

    #--------------------------------------------------------------------------
    # Create coordinate fitting script
    #--------------------------------------------------------------------------
    cat > fit_ligand.py << 'PYEOF'
#!/usr/bin/env python3
import sys
import numpy as np

def parse_mol2(filename):
    atoms = []
    in_atom_section = False
    with open(filename, 'r') as f:
        for line in f:
            if '@<TRIPOS>ATOM' in line:
                in_atom_section = True
                continue
            if '@<TRIPOS>' in line and in_atom_section:
                break
            if in_atom_section and line.strip():
                parts = line.split()
                if len(parts) >= 6:
                    atoms.append({
                        'id': int(parts[0]), 'name': parts[1],
                        'x': float(parts[2]), 'y': float(parts[3]), 'z': float(parts[4]),
                        'type': parts[5], 'element': parts[1][0] if parts[1] else 'X'
                    })
    return atoms

def get_heavy_atoms(atoms):
    heavy_idx, coords = [], []
    for i, atom in enumerate(atoms):
        if not atom['name'].startswith('H') and atom['element'] != 'H':
            heavy_idx.append(i)
            coords.append([atom['x'], atom['y'], atom['z']])
    return heavy_idx, np.array(coords) if coords else np.array([])

def kabsch_rmsd(P, Q):
    C = np.dot(np.transpose(P), Q)
    V, S, W = np.linalg.svd(C)
    if (np.linalg.det(V) * np.linalg.det(W)) < 0.0:
        S[-1] = -S[-1]
        V[:, -1] = -V[:, -1]
    return np.dot(V, W)

def superimpose(mobile, target):
    mobile_center = np.mean(mobile, axis=0)
    target_center = np.mean(target, axis=0)
    mobile_centered = mobile - mobile_center
    target_centered = target - target_center
    U = kabsch_rmsd(mobile_centered, target_centered)
    return mobile_center, target_center, U

def write_mol2_with_new_coords(template_file, new_coords, output_file):
    with open(template_file, 'r') as f:
        lines = f.readlines()
    new_lines = []
    in_atom_section = False
    atom_idx = 0
    for line in lines:
        if '@<TRIPOS>ATOM' in line:
            in_atom_section = True
            new_lines.append(line)
            continue
        if '@<TRIPOS>' in line and in_atom_section:
            in_atom_section = False
        if in_atom_section and line.strip() and atom_idx < len(new_coords):
            parts = line.split()
            if len(parts) >= 6:
                x, y, z = new_coords[atom_idx]
                new_line = f"{parts[0]:>7} {parts[1]:<8} {x:>10.4f} {y:>10.4f} {z:>10.4f} {parts[5]:<5}"
                if len(parts) > 6:
                    new_line += " " + " ".join(parts[6:])
                new_lines.append(new_line + "\n")
                atom_idx += 1
                continue
        new_lines.append(line)
    with open(output_file, 'w') as f:
        f.writelines(new_lines)

if len(sys.argv) != 4:
    print("Usage: python fit_ligand.py <docked.mol2> <param.mol2> <output.mol2>")
    sys.exit(1)

docked_atoms = parse_mol2(sys.argv[1])
param_atoms = parse_mol2(sys.argv[2])
_, docked_heavy_coords = get_heavy_atoms(docked_atoms)
_, param_heavy_coords = get_heavy_atoms(param_atoms)

n_match = min(len(docked_heavy_coords), len(param_heavy_coords))
if n_match == 0:
    print("ERROR: No heavy atoms found")
    sys.exit(1)

param_center, docked_center, U = superimpose(param_heavy_coords[:n_match], docked_heavy_coords[:n_match])
all_param_coords = np.array([[a['x'], a['y'], a['z']] for a in param_atoms])
all_param_transformed = np.dot(all_param_coords - param_center, U) + docked_center
write_mol2_with_new_coords(sys.argv[2], all_param_transformed, sys.argv[3])
print("OK")
PYEOF

    #--------------------------------------------------------------------------
    # Process each pose
    #--------------------------------------------------------------------------
    local POSE_SUCCESS=0
    
    for i in $(seq 0 $((PROCESS_POSES - 1))); do
        POSE_FILE=$(printf "pose_%04d.pdb" $i)
        POSE_DIR=$(printf "pose_%04d" $i)
        
        [[ ! -f "$POSE_FILE" ]] && continue
        
        echo "    Processing $POSE_DIR..."
        
        mkdir -p "$POSE_DIR"
        mv "$POSE_FILE" "$POSE_DIR/"
        cd "$POSE_DIR"
        
        # Convert to MOL2
        grep -E "^(ATOM|HETATM)" "$POSE_FILE" > docked_clean.pdb
        obabel -ipdb docked_clean.pdb -omol2 -O docked_lig.mol2 2>/dev/null
        
        if [[ ! -f "docked_lig.mol2" ]]; then
            echo "      MOL2 conversion failed"
            cd ..
            continue
        fi
        
        # Fit coordinates
        python3 ../fit_ligand.py docked_lig.mol2 "$PARAM_DIR/ligand_gaff.mol2" lig_fitted.mol2 > /dev/null 2>&1
        
        if [[ ! -f "lig_fitted.mol2" ]]; then
            echo "      Coordinate fitting failed"
            cd ..
            continue
        fi
        
        # Create ligand library
        cat > tleap_lig.in << EOF
source leaprc.protein.ff19SB
source leaprc.gaff2
source leaprc.water.tip3p
$LIGAND = loadmol2 lig_fitted.mol2
check $LIGAND
loadamberparams $PARAM_DIR/ligand.frcmod
saveoff $LIGAND ligand.lib
saveamberparm $LIGAND ligand.prmtop ligand.inpcrd
quit
EOF
        tleap -f tleap_lig.in > tleap_lig.log 2>&1
        
        # Create complex with periodic box (no water)
        cat > tleap_complex.in << EOF
source leaprc.protein.ff19SB
source leaprc.gaff2
source leaprc.water.tip3p
loadamberparams $PARAM_DIR/ligand.frcmod
loadoff ligand.lib
rec = loadpdb ../receptor_clean.pdb
lig = loadmol2 lig_fitted.mol2
complex = combine { rec lig }
setbox complex vdw $BOX_BUFFER
check complex
addions complex Na+ 0
addions complex Cl- 0
saveamberparm complex complex.prmtop complex.inpcrd
savepdb complex complex_prepared.pdb
quit
EOF
        tleap -f tleap_complex.in > tleap_complex.log 2>&1
        
        if [[ ! -f "complex.prmtop" ]] || [[ ! -s "complex.prmtop" ]]; then
            echo "      tLEaP failed"
            cd ..
            continue
        fi
        
        # Run GPU minimization - opt1 only
        pmemd.cuda -O -i ../opt-restr1.in -p complex.prmtop -c complex.inpcrd \
                   -r opt1.rst7 -o opt1.out -ref complex.inpcrd 2>/dev/null || { cd ..; continue; }
        
        [[ ! -f "opt1.rst7" ]] && { cd ..; continue; }
        
        # Convert opt1 to PDB for redocking
        ambpdb -p complex.prmtop -c opt1.rst7 > com_opt1_raw.pdb 2>/dev/null

        # Restore original protein residue numbering.
        # tleap/ambpdb renumber sequentially from 1, which breaks the
        # binding-site resid selection in bs_dim_center.tcl during redock.
        # Rebuild a per-residue map (sequential-internal -> original resSeq)
        # from receptor_clean.pdb and reapply it to com_opt1.pdb.
        python3 - "$LIGAND" <<'PYEOF'
import sys
ligand = sys.argv[1]

# 1) ordered list of original resSeq from the receptor that went into tleap
orig = []
seen = set()
with open("../receptor_clean.pdb") as f:
    for line in f:
        if line[:6] in ("ATOM  ", "HETATM"):
            key = (line[21], line[22:26])           # chain + resSeq field
            if key not in seen:
                seen.add(key)
                orig.append(line[22:26])            # 4-char resSeq string

# 2) walk com_opt1_raw.pdb; protein residues appear first in tleap order,
#    so the i-th distinct protein residue gets orig[i]. Ligand keeps its own.
out = []
prot_idx = -1
last_key = None
with open("com_opt1_raw.pdb") as f:
    for line in f:
        if line[:6] in ("ATOM  ", "HETATM"):
            resname = line[17:20].strip()
            key = line[22:26]
            if resname == ligand:
                out.append(line)                    # leave ligand untouched
                continue
            if key != last_key:
                prot_idx += 1
                last_key = key
            if prot_idx < len(orig):
                line = line[:22] + orig[prot_idx] + line[26:]
            out.append(line)
        else:
            out.append(line)

with open("com_opt1.pdb", "w") as f:
    f.writelines(out)
PYEOF

        # fallback if python step produced nothing
        [[ ! -s com_opt1.pdb ]] && cp com_opt1_raw.pdb com_opt1.pdb
        
        # Extract energy from opt1
        FINAL_ENERGY=$(grep -E "^\s+[0-9]+\s+[-0-9.]+" opt1.out 2>/dev/null | tail -1 | awk '{print $2}')
        if [[ -n "$FINAL_ENERGY" ]] && [[ "$FINAL_ENERGY" =~ ^-?[0-9]+\.?[0-9]*$ ]]; then
            echo "$FINAL_ENERGY" > final_energy.txt
        else
            FINAL_ENERGY=$(grep "EAMBER" opt1.out 2>/dev/null | tail -1 | awk '{print $NF}')
            [[ -n "$FINAL_ENERGY" ]] && echo "$FINAL_ENERGY" > final_energy.txt
        fi
        
        # Cleanup
        rm -f tleap_*.in docked_clean.pdb
        
        POSE_SUCCESS=$((POSE_SUCCESS + 1))
        cd ..
    done
    
    echo "    AMBER completed: $POSE_SUCCESS / $PROCESS_POSES poses"
    return 0
}

#==============================================================================
# Function to collect results
#==============================================================================
collect_results() {
    echo ""
    echo -e "${CYAN}Collecting results...${NC}"
    
    cd "$OUTPUT_DIR/summary"
    
    # AMBER results
    echo -e "Model\tPose\tAMBER_Energy" > amber.tsv
    for M in "${MODELS[@]}"; do
        for POSE_DIR in "$OUTPUT_DIR/amber/model_$M"/pose_*/; do
            if [[ -d "$POSE_DIR" ]]; then
                POSE=$(basename "$POSE_DIR")
                EN="NA"
                if [[ -f "$POSE_DIR/final_energy.txt" ]]; then
                    # Read and validate it's a number
                    EN_RAW=$(cat "$POSE_DIR/final_energy.txt" | tr -d '[:space:]')
                    if [[ "$EN_RAW" =~ ^-?[0-9]+\.?[0-9]*$ ]]; then
                        EN="$EN_RAW"
                    fi
                fi
                # If still NA, try to extract from opt-short.out directly
                if [[ "$EN" == "NA" ]] && [[ -f "$POSE_DIR/opt1.out" ]]; then
                    EN=$(grep -E "^\s+[0-9]+\s+[-0-9.]+" "$POSE_DIR/opt1.out" 2>/dev/null | tail -1 | awk '{print $2}')
                    [[ ! "$EN" =~ ^-?[0-9]+\.?[0-9]*$ ]] && EN="NA"
                fi
                echo -e "$M\t$POSE\t${EN}" >> amber.tsv
            fi
        done
    done
    
    # Redocking results
    echo -e "Model\tPose\tRedock_Score\tRedock_RMSD" > redock.tsv
    for M in "${MODELS[@]}"; do
        for POSE_DIR in "$OUTPUT_DIR/redock/model_$M"/pose_*/; do
            if [[ -d "$POSE_DIR" ]]; then
                POSE=$(basename "$POSE_DIR")
                SC="NA"; RM="NA"
                SCORE_FILE="$POSE_DIR/docking_rigid/$BOXSCALE/sorted_scoring.dat"
                RMSD_FILE="$POSE_DIR/docking_rigid/$BOXSCALE/sorted_RMSD.dat"
                [[ -f "$SCORE_FILE" ]] && SC=$(head -1 "$SCORE_FILE" 2>/dev/null | awk '{print $NF}')
                [[ -f "$RMSD_FILE" ]] && RM=$(head -1 "$RMSD_FILE" 2>/dev/null | awk '{print $2}')
                echo -e "$M\t$POSE\t${SC:-NA}\t${RM:-NA}" >> redock.tsv
            fi
        done
    done
    
    # Combined results
    echo -e "Model\tPose\tAMBER_Energy\tRedock_Score\tRedock_RMSD" > all_results.tsv
    for M in "${MODELS[@]}"; do
        for i in $(seq 0 $((NPOSES - 1))); do
            POSE=$(printf "pose_%04d" $i)
            A=$(grep "^$M	$POSE	" amber.tsv 2>/dev/null | cut -f3)
            R=$(grep "^$M	$POSE	" redock.tsv 2>/dev/null | cut -f3,4)
            echo -e "$M\t$POSE\t${A:-NA}\t${R:-NA	NA}" >> all_results.tsv
        done
    done
    
    # Ranked by AMBER Energy
    echo "# Ranked by AMBER Energy (lower is better)" > ranked_amber.tsv
    echo -e "Model\tPose\tAMBER_Energy" >> ranked_amber.tsv
    tail -n +2 amber.tsv 2>/dev/null | grep -v "	NA$" | sort -t$'\t' -k3 -n >> ranked_amber.tsv
    
    # Ranked by Redock RMSD
    echo "# Ranked by Redock RMSD (lower is better)" > ranked_redock_rmsd.tsv
    echo -e "Model\tPose\tRedock_Score\tRedock_RMSD" >> ranked_redock_rmsd.tsv
    tail -n +2 redock.tsv 2>/dev/null | grep -v "	NA$" | sort -t$'\t' -k4 -n >> ranked_redock_rmsd.tsv
    
    # Count successes
    AMBER_DONE=$(ls "$OUTPUT_DIR/amber"/model_*/pose_*/com_opt1.pdb 2>/dev/null | wc -l)
    REDOCK_DONE=$(ls "$OUTPUT_DIR/redock"/model_*/pose_*/docking_rigid/$BOXSCALE/complex_rec.pdb 2>/dev/null | wc -l)
    TOTAL_EXPECTED=$((NUM_MODELS * NPOSES))
    
    echo ""
    echo -e "${BLUE}================================================================${NC}"
    echo -e "${BLUE}SUMMARY${NC}"
    echo -e "${BLUE}================================================================${NC}"
    echo "Models:            $NUM_MODELS"
    echo "Poses per model:   $NPOSES"
    echo "AMBER completed:   $AMBER_DONE / $TOTAL_EXPECTED"
    echo "Redock completed:  $REDOCK_DONE / $TOTAL_EXPECTED"
    echo ""
    echo "Results: $OUTPUT_DIR/summary/"
    echo ""
    
    if [[ -s ranked_amber.tsv ]]; then
        echo -e "${GREEN}Top 10 by AMBER Energy:${NC}"
        head -12 ranked_amber.tsv | tail -10
        echo ""
    fi
    
    if [[ -s ranked_redock_rmsd.tsv ]]; then
        echo -e "${GREEN}Top 10 by Redock RMSD:${NC}"
        head -12 ranked_redock_rmsd.tsv | tail -10
    fi
}

# Trap to collect results on interrupt
trap 'echo -e "\n${YELLOW}Interrupted! Collecting partial results...${NC}"; collect_results; exit 1' INT TERM

#==============================================================================
# Source AMBER environment
#==============================================================================
# Load module if available
module load amber24 2>/dev/null || true

for AMBER_PATH in "/usr/local/amber24/amber.sh" "/usr/local/amber22/amber.sh" \
                  "/usr/local/amber20/amber.sh" "$AMBERHOME/amber.sh"; do
    if [[ -f "$AMBER_PATH" ]]; then
        source "$AMBER_PATH"
        echo -e "${GREEN}✓ Loaded AMBER from: $AMBER_PATH${NC}"
        break
    fi
done

# MGLTools path for redocking
MGLTOOLS="$HOME/mgltools_x86_64Linux2_1.5.7/MGLToolsPckgs/AutoDockTools/Utilities24"

#==============================================================================
# Process each model sequentially (GPU is single-threaded)
#==============================================================================
echo ""
echo -e "${CYAN}Processing $NUM_MODELS models sequentially on GPU...${NC}"

SUCCESS=0
FAILED=0

for M in "${MODELS[@]}"; do
    echo ""
    echo -e "${BLUE}━━━ Model $M ━━━${NC}"
    
    MODEL_INPUT="$INPUT_BASE/$M"
    AMBER_OUT="$OUTPUT_DIR/amber/model_$M"
    REDOCK_BASE="$OUTPUT_DIR/redock/model_$M"
    LOG="$OUTPUT_DIR/logs/model_$M.log"
    
    #--------------------------------------------------------------------------
    # STEP 1: AMBER Rescoring (GPU)
    #--------------------------------------------------------------------------
    if [[ $ONLY_REDOCK -eq 0 ]]; then
        DLG="$MODEL_INPUT/$M.dlg"
        REC="$MODEL_INPUT/$M.pdb"
        
        # Try alternative receptor locations
        [[ ! -f "$REC" ]] && REC=$(find "$INPUT_BASE/../../../rec" -name "${M}.pdb" 2>/dev/null | head -1)
        
        if [[ ! -f "$DLG" ]]; then
            echo -e "  ${RED}✗ DLG not found: $DLG${NC}"
            FAILED=$((FAILED + 1))
            continue
        fi
        
        if [[ ! -f "$REC" ]]; then
            # Try extracting from complex
            COMPLEX="$MODEL_INPUT/complex_${M}.pdb"
            if [[ -f "$COMPLEX" ]]; then
                mkdir -p "$AMBER_OUT"
                awk '!/^ATOM.*'$LIGAND'/ && !/^HETATM.*'$LIGAND'/' "$COMPLEX" | head -n -1 > "$AMBER_OUT/receptor.pdb"
                REC="$AMBER_OUT/receptor.pdb"
            else
                echo -e "  ${RED}✗ Receptor not found${NC}"
                FAILED=$((FAILED + 1))
                continue
            fi
        fi
        
        # Run GPU AMBER processing
        process_model_amber_gpu "$M" "$DLG" "$REC" "$AMBER_OUT" > "$LOG" 2>&1
        
        AMBER_SUCCESS=$(ls "$AMBER_OUT"/pose_*/com_opt1.pdb 2>/dev/null | wc -l)
        echo "  AMBER: $AMBER_SUCCESS / $NPOSES poses"
    fi
    
    #--------------------------------------------------------------------------
    # STEP 2: Redocking (parallel within model)
    #--------------------------------------------------------------------------
    if [[ $ONLY_AMBER -eq 0 ]]; then
        POSE_DIRS=($(ls -d "$AMBER_OUT"/pose_* 2>/dev/null | sort))
        NUM_POSES_FOUND=${#POSE_DIRS[@]}
        
        if [[ $NUM_POSES_FOUND -eq 0 ]]; then
            echo "  No poses to redock"
            FAILED=$((FAILED + 1))
            continue
        fi
        
        echo "  Redocking $NUM_POSES_FOUND poses ($REDOCK_PARALLEL parallel)..."
        
        REDOCK_SUCCESS=0
        
        for ((batch_start=0; batch_start<NUM_POSES_FOUND; batch_start+=REDOCK_PARALLEL)); do
            batch_end=$((batch_start + REDOCK_PARALLEL - 1))
            [[ $batch_end -ge $NUM_POSES_FOUND ]] && batch_end=$((NUM_POSES_FOUND - 1))
            
            PIDS=()
            
            for ((i=batch_start; i<=batch_end; i++)); do
                POSE_PATH="${POSE_DIRS[$i]}"
                POSE_NAME=$(basename "$POSE_PATH")
                RELAXED="$POSE_PATH/com_opt1.pdb"
                
                [[ ! -f "$RELAXED" ]] && continue
                
                (
                    REDOCK_OUT="$REDOCK_BASE/$POSE_NAME"
                    mkdir -p "$REDOCK_OUT"
                    cd "$REDOCK_OUT"
                    
                    mkdir -p rec ligands
                    
                    # Extract receptor and ligand - REMOVE ions (Na+, Cl-, Na, CL) and water (WAT, HOH)
                    # This is critical because AutoGrid doesn't recognize ion atom types
                    awk '!/'$LIGAND'/ && !/Na\+/ && !/Cl-/ && !/^.*\s+Na\s+/ && !/^.*\s+CL\s+/ && !/WAT/ && !/HOH/' "$RELAXED" | grep -v "^END" > rec/rec.pdb
                    grep "$LIGAND" "$RELAXED" > lig_rigid.pdb
                    
                    # Prepare ligand PDBQT - topology-preserving method
                    # After AMBER optimization, bonds can stretch beyond OpenBabel/MGLTools
                    # bond perception cutoffs, causing molecule fragmentation.
                    # Fix: use lig_fitted.mol2 (correct topology) with updated coordinates.
                    FITTED_MOL2="$POSE_PATH/lig_fitted.mol2"
                    PDBQT_DONE=0
                    
                    if [[ -f "$FITTED_MOL2" ]]; then
                        # Update coordinates from AMBER-optimized PDB into fitted mol2
                        python3 -c "
pdb_coords = []
with open('lig_rigid.pdb') as f:
    for line in f:
        if line.startswith('ATOM') or line.startswith('HETATM'):
            pdb_coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
with open('$FITTED_MOL2') as f:
    lines = f.readlines()
out, in_atoms, idx = [], False, 0
for line in lines:
    if '@<TRIPOS>ATOM' in line:
        in_atoms = True; out.append(line); continue
    if '@<TRIPOS>' in line and in_atoms:
        in_atoms = False
    if in_atoms and line.strip():
        parts = line.split()
        if len(parts) >= 6 and idx < len(pdb_coords):
            x, y, z = pdb_coords[idx]
            new_line = f'{parts[0]:>7} {parts[1]:<8} {x:>10.4f} {y:>10.4f} {z:>10.4f} {parts[5]:<5}'
            if len(parts) > 6: new_line += ' ' + ' '.join(parts[6:])
            out.append(new_line + '\n'); idx += 1; continue
    out.append(line)
if idx == len(pdb_coords):
    with open('lig_refit.mol2', 'w') as f: f.writelines(out)
" 2>/dev/null
                        
                        if [[ -s "lig_refit.mol2" ]]; then
                            # Convert GAFF2 -> Sybyl atom types
                            antechamber -i lig_refit.mol2 -fi mol2 -o lig_sybyl.mol2 -fo mol2 -at sybyl -dr no > /dev/null 2>&1
                            if [[ -s "lig_sybyl.mol2" ]]; then
                                obabel lig_sybyl.mol2 -O ligands/lig1.pdbqt 2>/dev/null
                                if [[ -s "ligands/lig1.pdbqt" ]]; then
                                    N_ROOTS=$(grep -c "^ROOT" ligands/lig1.pdbqt)
                                    [[ "$N_ROOTS" -eq 1 ]] && PDBQT_DONE=1
                                fi
                            fi
                        fi
                    fi
                    
                    # Fallback: original MGLTools method
                    if [[ $PDBQT_DONE -eq 0 ]]; then
                        (
                            unset PYTHONHOME
                            unset PYTHONPATH
                            source $HOME/mgltools_x86_64Linux2_1.5.7/bin/mglenv.sh
                            timeout 60s python "$MGLTOOLS/prepare_ligand4.py" -l lig_rigid.pdb -o ligands/lig1.pdbqt -Z
                        ) 2>/dev/null
                    fi
                    
                    [[ ! -f "ligands/lig1.pdbqt" ]] && exit 1
                    
                    # Reference
                    if [[ -f "$OUTPUT_DIR/ref.pdb" ]]; then
                        cp "$OUTPUT_DIR/ref.pdb" ref.pdb
                    else
                        cp lig_rigid.pdb ref.pdb
                    fi
                    
                    # Helper scripts
                    cp "$OUTPUT_DIR/bs_dim_center.tcl" . 2>/dev/null || true
                    cp "$OUTPUT_DIR/calc_RMSD_lig-complex.tcl" . 2>/dev/null || true
                    cp "$OUTPUT_DIR/docking.sh" . 2>/dev/null || true
                    
                    sed -i "s/BOXSCALES=(.*)/BOXSCALES=($BOXSCALE)/" docking.sh
                    
                    # Run docking
                    bash docking.sh > docking_output.log 2>&1
                    
                    # Organize
                    mkdir -p docking_rigid
                    if [[ -d "ligands/lig1_boxscale_$BOXSCALE" ]]; then
                        rm -rf "docking_rigid/$BOXSCALE"
                        mv "ligands/lig1_boxscale_$BOXSCALE" "docking_rigid/$BOXSCALE"
                    fi
                    
                    rm -f ref.pdb
                ) &
                
                PIDS+=($!)
            done
            
            # Wait for batch
            for PID in "${PIDS[@]}"; do
                wait "$PID" || true
            done
        done
        
        REDOCK_SUCCESS=$(ls "$REDOCK_BASE"/pose_*/docking_rigid/$BOXSCALE/complex_rec.pdb 2>/dev/null | wc -l)
        echo "  Redock: $REDOCK_SUCCESS / $NUM_POSES_FOUND poses"
    fi
    
    SUCCESS=$((SUCCESS + 1))
done

#==============================================================================
# Collect results
#==============================================================================
collect_results

echo ""
echo -e "${GREEN}Pipeline completed!${NC}"
echo "Successful models: $SUCCESS / $NUM_MODELS"
[[ $FAILED -gt 0 ]] && echo -e "${YELLOW}Failed models: $FAILED${NC}"
