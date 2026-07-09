#!/bin/bash
#==============================================================================
# full_pipeline_gpu_gnina.sh
#
# GPU VERSION: AMBER opt1 rescoring + GNINA --minimize redocking
#
# Updated: PDBQT-consistent workflow matching gnina_ensemble_parallel_BS.sh
#   - GNINA redocking now outputs PDBQT (consistent with upstream docking)
#   - Score parsing from PDBQT REMARK lines (Affinity, CNNscore, CNNaffinity)
#   - Complex creation uses create_complex_from_pdbqt() logic
#   - Consistent MODEL numbering format with docking script
#
# Input:  GNINA docking results (X_complex.pdb with receptor + 10 ligand poses)
# Flow:   Split poses -> Extract rec/lig -> AMBER opt1 -> GNINA --minimize -> Scores + RMSD
#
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
Full Pipeline GPU: AMBER opt1 + GNINA Redocking (PDBQT workflow)
================================================================================

USAGE:
  $0 -i <input_dir> -p <param_dir> [options]

REQUIRED:
  -i, --input           Input directory with GNINA results (X_complex.pdb files)
  -p, --param-dir       Ligand parameter directory (from 00_setup_ligand_library.sh)

OPTIONS:
  -o, --output          Output directory (default: ./pipeline_results_gpu_gnina)
  -l, --ligand          Ligand residue name (default: auto-detect)
  -r, --ref             Reference structure for RMSD calculation
  -c, --charge          Ligand net charge (default: -5)
  -n, --nposes          Number of poses per model (default: 10)
  --start               Start from this model number (default: 0)
  --end                 End at this model number (default: 129)
  --bs-residues         Binding site residues for RMSD (space-separated, quoted)
  --gnina-bin           GNINA binary name (default: gnina.1.3.2)
  --only-amber          Only run AMBER rescoring, skip GNINA redocking
  --only-gnina          Only run GNINA redocking (requires existing AMBER results)
  --box-buffer          Box buffer for tleap solvation in Angstroms (default: 12)
  --dry-run             Show what would be done
  -h, --help            Show this help

EXAMPLES:
  # Full pipeline
  $0 -i /path/to/gnina_results/complexes -p ./ligand_parameters/AP5 -r ref.pdb

  # Only models 0-50
  $0 -i /path/to/gnina_results/complexes -p ./ligand_parameters/AP5 --start 0 --end 50

  # Only AMBER opt1 (skip GNINA redocking)
  $0 -i /path/to/gnina_results/complexes -p ./ligand_parameters/AP5 --only-amber

  # Only GNINA redocking (requires existing AMBER opt1 results)
  $0 -i /path/to/gnina_results/complexes -p ./ligand_parameters/AP5 --only-gnina

================================================================================
EOF
    exit 1
}

# Defaults
INPUT_BASE=""
OUTPUT_DIR="./pipeline_results_gpu_gnina"
LIGAND=""
PARAM_DIR=""
REF_STRUCTURE=""
LIG_CHARGE=""
START_MODEL=0
END_MODEL=129
ONLY_AMBER=0
ONLY_GNINA=0
DRY_RUN=0
NPOSES=10
BOX_BUFFER=12
BS_RESIDUES=""
GNINA_BIN="gnina.1.3.2"
SEED=0

while [[ $# -gt 0 ]]; do
    case $1 in
        -i|--input) INPUT_BASE="$2"; shift 2;;
        -o|--output) OUTPUT_DIR="$2"; shift 2;;
        -l|--ligand) LIGAND="$2"; shift 2;;
        -p|--param-dir) PARAM_DIR="$2"; shift 2;;
        -r|--ref) REF_STRUCTURE="$2"; shift 2;;
        -c|--charge) LIG_CHARGE="$2"; shift 2;;
        --start) START_MODEL="$2"; shift 2;;
        --end) END_MODEL="$2"; shift 2;;
        -n|--nposes) NPOSES="$2"; shift 2;;
        --bs-residues) BS_RESIDUES="$2"; shift 2;;
        --gnina-bin) GNINA_BIN="$2"; shift 2;;
        --only-amber) ONLY_AMBER=1; shift;;
        --only-gnina) ONLY_GNINA=1; shift;;
        --box-buffer) BOX_BUFFER="$2"; shift 2;;
        --dry-run) DRY_RUN=1; shift;;
        -h|--help) usage;;
        *) echo "Unknown: $1"; usage;;
    esac
done

# Validate
if [[ -z "$INPUT_BASE" ]]; then
    echo -e "${RED}Error: -i/--input required${NC}"
    usage
fi

if [[ -z "$PARAM_DIR" ]] && [[ $ONLY_GNINA -eq 0 ]]; then
    echo -e "${RED}Error: -p/--param-dir required for AMBER rescoring${NC}"
    usage
fi

if [[ -z "$PARAM_DIR" ]] && [[ $ONLY_GNINA -eq 1 ]]; then
    echo -e "${RED}Error: -p/--param-dir required for GNINA redocking (_rigid.pdbqt needed)${NC}"
    usage
fi

# Convert paths
INPUT_BASE=$(realpath "$INPUT_BASE")
OUTPUT_DIR=$(realpath -m "$OUTPUT_DIR")
SCRIPT_DIR=$(dirname $(realpath "$0"))

[[ -n "$PARAM_DIR" ]] && PARAM_DIR=$(realpath "$PARAM_DIR")
[[ -n "$REF_STRUCTURE" ]] && REF_STRUCTURE=$(realpath "$REF_STRUCTURE")

# (Tool availability checks are done after module loading below)

# Find models
MODELS=()
for i in $(seq $START_MODEL $END_MODEL); do
    if [[ -f "$INPUT_BASE/${i}_complex.pdb" ]]; then
        MODELS+=($i)
    fi
done
NUM_MODELS=${#MODELS[@]}

if [[ $NUM_MODELS -eq 0 ]]; then
    echo -e "${RED}Error: No complex PDB files found in $INPUT_BASE${NC}"
    exit 1
fi

echo ""
echo -e "${BLUE}================================================================${NC}"
echo -e "${BLUE}Full Pipeline GPU: AMBER opt1 + GNINA Redocking (PDBQT)${NC}"
echo -e "${BLUE}================================================================${NC}"
echo "Input:           $INPUT_BASE"
echo "Output:          $OUTPUT_DIR"
echo "Ligand:          ${LIGAND:-auto-detect}"
echo "Parameters:      $PARAM_DIR"
echo "Ligand charge:   $LIG_CHARGE"
echo "Reference:       ${REF_STRUCTURE:-"(use docked pose)"}"
echo "BS residues:     $BS_RESIDUES"
echo "Poses/model:     $NPOSES"
echo "Models:          $NUM_MODELS (${START_MODEL}-${END_MODEL})"
echo "GNINA binary:    $GNINA_BIN"
echo "Output format:   PDBQT"
echo "Mode:            $([[ $ONLY_AMBER -eq 1 ]] && echo "AMBER only" || ([[ $ONLY_GNINA -eq 1 ]] && echo "GNINA only" || echo "Full pipeline"))"
echo "Engine:          pmemd.cuda (GPU)"
echo -e "${BLUE}================================================================${NC}"

[[ $DRY_RUN -eq 1 ]] && { echo -e "${YELLOW}DRY RUN - exiting${NC}"; exit 0; }

# Create directories
mkdir -p "$OUTPUT_DIR"/{amber,gnina_redock,logs,summary}
mkdir -p "$OUTPUT_DIR/gnina_redock"/{complexes,pdbqt,logs,extracted}

[[ -n "$REF_STRUCTURE" ]] && [[ -f "$REF_STRUCTURE" ]] && cp "$REF_STRUCTURE" "$OUTPUT_DIR/ref.pdb"

#==============================================================================
# Helper: Split complex PDB into per-pose complexes
#==============================================================================
split_complex_poses() {
    local COMPLEX_PDB=$1
    local OUT_DIR=$2
    local MAX_POSES=$3

    mkdir -p "$OUT_DIR"

    awk -v outdir="$OUT_DIR" -v maxp="$MAX_POSES" '
        /^MODEL/ {
            n++
            if (n > maxp) exit
            filename = sprintf("%s/pose_%04d.pdb", outdir, n-1)
        }
        /^ATOM/ || /^HETATM/ || /^TER/ {
            if (n > 0 && n <= maxp) print > filename
        }
        /^ENDMDL/ {
            if (n > 0 && n <= maxp) print "END" > filename
        }
    ' "$COMPLEX_PDB"

    # Count how many were created
    ls "$OUT_DIR"/pose_*.pdb 2>/dev/null | wc -l
}

#==============================================================================
# Helper: Extract receptor from pose PDB (exclude ligand, water, ions)
#==============================================================================
extract_receptor() {
    local COMPLEX_PDB=$1
    local OUTPUT_REC=$2
    local LIG_RES=$3

    awk -v lig="$LIG_RES" '
        /^ATOM/ || /^HETATM/ {
            resname = substr($0, 18, 3)
            gsub(/ /, "", resname)
            if (resname != lig && resname != "WAT" && resname != "HOH" &&
                resname != "NA" && resname != "CL" && resname != "Na+" && resname != "Cl-") {
                if (resname ~ /^(ALA|ARG|ASN|ASP|CYS|GLN|GLU|GLY|HIS|ILE|LEU|LYS|MET|PHE|PRO|SER|THR|TRP|TYR|VAL|HIE|HID|HIP|CYX)$/) {
                    print "ATOM  " substr($0, 7)
                } else {
                    print
                }
            }
        }
        /^TER/ { print }
    ' "$COMPLEX_PDB" > "$OUTPUT_REC"
    echo "END" >> "$OUTPUT_REC"
}

#==============================================================================
# Helper: Extract ligand from pose PDB
#==============================================================================
extract_ligand() {
    local COMPLEX_PDB=$1
    local OUTPUT_LIG=$2
    local LIG_RES=$3

    awk -v lig="$LIG_RES" '
        /^ATOM/ || /^HETATM/ {
            resname = substr($0, 18, 3)
            gsub(/ /, "", resname)
            if (resname == lig) { print }
        }
    ' "$COMPLEX_PDB" > "$OUTPUT_LIG"
    echo "END" >> "$OUTPUT_LIG"
}

#==============================================================================
# Helper: Detect ligand residue name
#==============================================================================
detect_ligand_resname() {
    local COMPLEX_PDB=$1

    local resname=$(awk '
        /^HETATM/ {
            resname = substr($0, 18, 3)
            gsub(/ /, "", resname)
            if (resname != "WAT" && resname != "HOH" &&
                resname != "NA" && resname != "CL" && resname != "Na+" && resname != "Cl-") {
                print resname; exit
            }
        }
    ' "$COMPLEX_PDB")

    if [ -z "$resname" ]; then
        resname=$(awk '
            /^ATOM/ {
                resname = substr($0, 18, 3)
                gsub(/ /, "", resname)
                if (resname == "UNL" || resname == "LIG" || resname == "MOL" || resname == "DRG" || \
    resname == "AP5" || resname == "ADP" || resname == "ATP" || resname == "AMP" || \
    resname == "GTP" || resname == "GDP" || resname == "GMP" || resname == "NAD" || \
    resname == "FAD" || resname == "COA" || resname == "B4P" || resname == "G5P" || \
    resname == "GP5") {
                    print resname; exit
                }
            }
        ' "$COMPLEX_PDB")
    fi

    echo "$resname"
}

#==============================================================================
# Helper: Create complex PDB from PDBQT output
# (Consistent with gnina_ensemble_parallel_BS.sh)
# Handles both multi-model (MODEL/ENDMDL) and single-pose (no MODEL) PDBQT
#==============================================================================
create_complex_from_pdbqt() {
    local RECEPTOR_PDB=$1
    local OUTPUT_PDBQT=$2
    local COMPLEX_PDB=$3

    > "${COMPLEX_PDB}"

    # Check if the PDBQT contains MODEL lines
    if grep -q "^MODEL" "${OUTPUT_PDBQT}"; then
        # Multi-model format (standard GNINA ensemble output)
        local MODEL_NUM=0
        local IN_MODEL=0

        while IFS= read -r line; do
            if [[ "${line}" == MODEL* ]]; then
                MODEL_NUM=$((MODEL_NUM + 1))
                IN_MODEL=1
                echo "MODEL ${MODEL_NUM}" >> "${COMPLEX_PDB}"
                grep "^ATOM\|^TER" "${RECEPTOR_PDB}" >> "${COMPLEX_PDB}"
                continue
            fi
            if [[ "${line}" == ENDMDL* ]]; then
                IN_MODEL=0
                echo "ENDMDL" >> "${COMPLEX_PDB}"
                continue
            fi
            if [ ${IN_MODEL} -eq 1 ] && [[ "${line}" == ATOM* ]]; then
                echo "HETATM${line:6}" >> "${COMPLEX_PDB}"
            fi
        done < "${OUTPUT_PDBQT}"
    else
        # Single-pose format (GNINA --minimize --num_modes 1)
        echo "MODEL 1" >> "${COMPLEX_PDB}"
        grep "^ATOM\|^TER" "${RECEPTOR_PDB}" >> "${COMPLEX_PDB}"

        while IFS= read -r line; do
            if [[ "${line}" == ATOM* ]]; then
                echo "HETATM${line:6}" >> "${COMPLEX_PDB}"
            fi
        done < "${OUTPUT_PDBQT}"

        echo "ENDMDL" >> "${COMPLEX_PDB}"
    fi

    echo "END" >> "${COMPLEX_PDB}"
}

#==============================================================================
# Coordinate fitting script (embedded)
#==============================================================================
create_fit_script() {
    cat > "$1" << 'PYEOF'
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
}

#==============================================================================
# RMSD calculation script (Python-based, no VMD dependency)
#==============================================================================
create_rmsd_script() {
    cat > "$1" << 'PYEOF'
#!/usr/bin/env python3
"""
Calculate ligand RMSD after binding-site superposition.
Usage: python calc_rmsd.py <ref.pdb> <concat_all.pdb> <ligand_resname> <bs_residues> <output.dat>

bs_residues: comma-separated residue numbers (e.g., "14,15,16,17")
"""
import sys
import numpy as np

def parse_pdb_models(filename):
    """Parse multi-model PDB, return list of models (each model = list of atom dicts)."""
    models = []
    current = []
    in_model = False
    with open(filename) as f:
        for line in f:
            if line.startswith("MODEL"):
                in_model = True
                current = []
            elif line.startswith("ENDMDL"):
                if current:
                    models.append(current)
                current = []
                in_model = False
            elif line.startswith("ATOM") or line.startswith("HETATM"):
                atom = {
                    'record': line[:6].strip(),
                    'name': line[12:16].strip(),
                    'resname': line[17:20].strip(),
                    'chain': line[21],
                    'resid': int(line[22:26]),
                    'x': float(line[30:38]),
                    'y': float(line[38:46]),
                    'z': float(line[46:54]),
                    'line': line
                }
                current.append(atom)
    # If no MODEL/ENDMDL, treat entire file as one model
    if not models and current:
        models.append(current)
    return models

def get_coords(atoms, selector):
    """Get coordinates of atoms matching selector function, excluding H."""
    selected = []
    for a in atoms:
        if selector(a) and not a['name'].startswith('H'):
            selected.append([a['x'], a['y'], a['z']])
    return np.array(selected) if selected else np.array([]).reshape(0, 3)

def kabsch_fit(mobile, target):
    """Return rotation matrix and translations to superimpose mobile onto target."""
    mob_center = mobile.mean(axis=0)
    tgt_center = target.mean(axis=0)
    mob_c = mobile - mob_center
    tgt_c = target - tgt_center
    H = mob_c.T @ tgt_c
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    sign_matrix = np.diag([1, 1, np.sign(d)])
    R = Vt.T @ sign_matrix @ U.T
    return R, mob_center, tgt_center

def apply_transform(coords, R, mob_center, tgt_center):
    return (coords - mob_center) @ R.T + tgt_center

def rmsd(coords1, coords2):
    diff = coords1 - coords2
    return np.sqrt((diff * diff).sum() / len(coords1))

if __name__ == "__main__":
    if len(sys.argv) != 6:
        print("Usage: python calc_rmsd.py <ref.pdb> <concat.pdb> <lig_resname> <bs_residues_csv> <output.dat>")
        sys.exit(1)

    ref_file = sys.argv[1]
    concat_file = sys.argv[2]
    lig_resname = sys.argv[3]
    bs_residues = set(int(x) for x in sys.argv[4].split(","))
    out_file = sys.argv[5]

    # Parse reference (single model)
    ref_models = parse_pdb_models(ref_file)
    if not ref_models:
        print("ERROR: No atoms in reference")
        sys.exit(1)
    ref = ref_models[0]

    # Parse concat (multi-model)
    models = parse_pdb_models(concat_file)
    if not models:
        print("ERROR: No models in concat file")
        sys.exit(1)

    # Reference selections
    bs_sel = lambda a: a['resid'] in bs_residues and a['resname'] != lig_resname
    lig_sel = lambda a: a['resname'] == lig_resname

    ref_bs = get_coords(ref, bs_sel)
    ref_lig = get_coords(ref, lig_sel)

    if len(ref_bs) == 0:
        print("ERROR: No BS atoms in reference")
        sys.exit(1)
    if len(ref_lig) == 0:
        print("ERROR: No ligand atoms in reference")
        sys.exit(1)

    with open(out_file, 'w') as f:
        for i, model in enumerate(models):
            mob_bs = get_coords(model, bs_sel)
            mob_lig = get_coords(model, lig_sel)

            if len(mob_bs) == 0 or len(mob_lig) == 0:
                f.write(f"{i} NA\n")
                continue

            # Match atom counts
            n_bs = min(len(ref_bs), len(mob_bs))
            n_lig = min(len(ref_lig), len(mob_lig))

            if n_bs < 3:
                f.write(f"{i} NA\n")
                continue

            # Fit on BS
            R, mob_c, tgt_c = kabsch_fit(mob_bs[:n_bs], ref_bs[:n_bs])

            # Apply to ligand
            mob_lig_transformed = apply_transform(mob_lig[:n_lig], R, mob_c, tgt_c)
            lig_rmsd = rmsd(mob_lig_transformed, ref_lig[:n_lig])

            f.write(f"{i} {lig_rmsd:.4f}\n")

    print(f"Calculated RMSD for {len(models)} frames -> {out_file}")
PYEOF
}

#==============================================================================
# AMBER opt1 minimization input
#==============================================================================
create_amber_inputs() {
    local DIR=$1

    cat > "$DIR/opt1.in" << 'MININ'
Minimization: restraints on heavy atoms
 &cntrl
  imin=1, maxcyc=25000, ncyc=1000,
  ntb=1, ntr=1, cut=12.0,
  ntwx=100, ntwr=100,
  restraint_wt=0.3, restraintmask="!@H=",
  ntf=1, ntc=1,
 /
MININ
}

#==============================================================================
# GNINA redocking function (on a single com_opt1.pdb) -- PDBQT output
#==============================================================================
gnina_redock_pose() {
    local COM_OPT1=$1
    local OUTPUT_PDBQT=$2
    local LOG_FILE=$3
    local TEMP_DIR=$4
    local LIG_RES=$5

    mkdir -p "$TEMP_DIR"

    # Extract receptor and ligand
    local TEMP_REC="$TEMP_DIR/receptor.pdb"
    local TEMP_LIG_PDB="$TEMP_DIR/ligand.pdb"

    extract_receptor "$COM_OPT1" "$TEMP_REC" "$LIG_RES"
    extract_ligand "$COM_OPT1" "$TEMP_LIG_PDB" "$LIG_RES"

    if [[ ! -s "$TEMP_REC" ]] || [[ ! -s "$TEMP_LIG_PDB" ]]; then
        return 1
    fi

    # -------------------------------------------------------------------------
    # Prepare ligand for GNINA: use _rigid.pdbqt with AMBER-optimized coords
    # This enforces rigid-body (non-torsion) docking because _rigid.pdbqt has
    # all atoms inside ROOT...ENDROOT with TORSDOF 0 -- no BRANCH lines.
    # GNINA reads the PDBQT torsion tree, so zero branches = rigid ligand.
    # This is the same _rigid.pdbqt used for AutoDock-GPU and Vina docking.
    # -------------------------------------------------------------------------
    local LIG_INPUT=""

    # Find the _rigid.pdbqt template in the parameter directory
    local RIGID_PDBQT_TEMPLATE=""
    for f in "${PARAM_DIR}"/*_rigid.pdbqt; do
        if [[ -f "$f" ]]; then
            RIGID_PDBQT_TEMPLATE="$f"
            break
        fi
    done

    if [[ -n "$RIGID_PDBQT_TEMPLATE" ]]; then
        # Update rigid PDBQT coordinates from AMBER-optimized ligand PDB
        local TEMP_RIGID="$TEMP_DIR/lig_rigid_updated.pdbqt"
        python3 -c "
import sys

# Read AMBER-optimized ligand coordinates from PDB (keyed by atom name)
pdb_atoms = []
with open('$TEMP_LIG_PDB') as f:
    for line in f:
        if line.startswith('ATOM') or line.startswith('HETATM'):
            aname = line[12:16].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            pdb_atoms.append((aname, x, y, z))

# Build lookup: atom_name -> (x,y,z).  Handle duplicates by index.
pdb_by_name = {}
for aname, x, y, z in pdb_atoms:
    if aname not in pdb_by_name:
        pdb_by_name[aname] = []
    pdb_by_name[aname].append((x, y, z))

# Also build a flat coordinate list for fallback (index-based)
pdb_coords_flat = [(x, y, z) for _, x, y, z in pdb_atoms]

# Read the rigid PDBQT template and replace coordinates
with open('$RIGID_PDBQT_TEMPLATE') as f:
    lines = f.readlines()

# First pass: try atom-name matching
name_usage = {}  # track which index of each atom name we've used
out = []
coord_idx = 0
matched_by_name = 0
for line in lines:
    if (line.startswith('ATOM') or line.startswith('HETATM')):
        aname = line[12:16].strip()
        used = name_usage.get(aname, 0)
        if aname in pdb_by_name and used < len(pdb_by_name[aname]):
            x, y, z = pdb_by_name[aname][used]
            name_usage[aname] = used + 1
            matched_by_name += 1
        elif coord_idx < len(pdb_coords_flat):
            # Fallback: use index-based
            x, y, z = pdb_coords_flat[coord_idx]
        else:
            out.append(line)
            coord_idx += 1
            continue
        new_line = line[:30] + '%8.3f%8.3f%8.3f' % (x, y, z) + line[54:]
        out.append(new_line)
        coord_idx += 1
    else:
        out.append(line)

with open('$TEMP_RIGID', 'w') as f:
    f.writelines(out)

total_atoms = coord_idx
method = 'name-matched' if matched_by_name == total_atoms else 'mixed(name+index)'
print('OK: updated %d atoms (%s)' % (total_atoms, method), file=sys.stderr)
" 2>>"$LOG_FILE"

        if [[ -s "$TEMP_RIGID" ]]; then
            LIG_INPUT="$TEMP_RIGID"
            echo "      Using rigid PDBQT with AMBER-optimized coordinates" >&2
        fi
    fi

    # Fallback: if no _rigid.pdbqt found or coord update failed, use PDB->SDF
    # WARNING: SDF/MOL2 will have active torsions (flexible ligand)!
    if [[ -z "$LIG_INPUT" ]] || [[ ! -s "$LIG_INPUT" ]]; then
        echo "      WARNING: No _rigid.pdbqt found in $PARAM_DIR, falling back to SDF (flexible!)" >&2
        local TEMP_LIG_SDF="$TEMP_DIR/ligand.sdf"
        obabel "$TEMP_LIG_PDB" -O "$TEMP_LIG_SDF" 2>/dev/null
        if [[ -s "$TEMP_LIG_SDF" ]]; then
            LIG_INPUT="$TEMP_LIG_SDF"
        else
            LIG_INPUT="$TEMP_LIG_PDB"
        fi
    fi

    # -------------------------------------------------------------------------
    # Run GNINA --minimize with PDBQT output (rigid docking via PDBQT tree)
    # -------------------------------------------------------------------------
    $GNINA_BIN \
        -r "$TEMP_REC" \
        -l "$LIG_INPUT" \
        --minimize \
        --num_modes 1 \
        --seed $SEED \
        -o "$OUTPUT_PDBQT" \
        --log "$LOG_FILE" 2>>"$LOG_FILE"

    if [[ ! -f "$OUTPUT_PDBQT" ]] || [[ ! -s "$OUTPUT_PDBQT" ]]; then
        echo "      GNINA redocking failed (empty or missing output)" >&2
        return 1
    fi

    return 0
}

#==============================================================================
# Source AMBER and GNINA environment
# NOTE: Both are loaded unconditionally because the AMBER rescoring step
#       requires antechamber/tleap for parameterization,
#       and gnina for the actual redocking using _rigid.pdbqt (rigid ligand).
#==============================================================================
source /etc/profile.d/modules.sh 2>/dev/null || true
module load amber24 2>/dev/null || true
module load gnina 2>/dev/null || true

for AMBER_PATH in "/usr/local/amber24/amber.sh" "/usr/local/amber22/amber.sh" \
                  "/usr/local/amber20/amber.sh" "$AMBERHOME/amber.sh"; do
    if [[ -f "$AMBER_PATH" ]]; then
        source "$AMBER_PATH"
        echo -e "${GREEN}Loaded AMBER from: $AMBER_PATH${NC}"
        break
    fi
done

# Verify critical tools are available
if [[ $ONLY_GNINA -eq 0 ]] && ! command -v pmemd.cuda &> /dev/null; then
    echo -e "${RED}Error: pmemd.cuda not found! GPU-enabled AMBER required.${NC}"
    exit 1
fi
if [[ $ONLY_AMBER -eq 0 ]] && ! command -v "$GNINA_BIN" &> /dev/null; then
    echo -e "${RED}Error: $GNINA_BIN not found!${NC}"
    exit 1
fi
if ! command -v antechamber &> /dev/null; then
    echo -e "${YELLOW}Warning: antechamber not found. MOL2->sybyl conversion will be skipped.${NC}"
fi

# Create helper scripts
create_fit_script "$OUTPUT_DIR/fit_ligand.py"
create_rmsd_script "$OUTPUT_DIR/calc_rmsd.py"
create_amber_inputs "$OUTPUT_DIR"

#==============================================================================
# Trap to collect results on interrupt
#==============================================================================
trap 'echo -e "\n${YELLOW}Interrupted! Collecting partial results...${NC}"; collect_results; exit 1' INT TERM

#==============================================================================
# MAIN LOOP: Process each model sequentially
#==============================================================================
echo ""
echo -e "${CYAN}Processing $NUM_MODELS models sequentially on GPU...${NC}"

SUCCESS=0
FAILED=0

for M in "${MODELS[@]}"; do
    echo ""
    echo -e "${BLUE}--- Model $M ---${NC}"

    COMPLEX_INPUT="$INPUT_BASE/${M}_complex.pdb"
    AMBER_OUT="$OUTPUT_DIR/amber/model_$M"
    LOG="$OUTPUT_DIR/logs/model_$M.log"

    #==========================================================================
    # STEP 1: AMBER opt1
    #==========================================================================
    if [[ $ONLY_GNINA -eq 0 ]]; then
        echo "  [AMBER] Splitting poses and running opt1..."

        mkdir -p "$AMBER_OUT"
        cd "$AMBER_OUT"

        # Split complex into per-pose PDBs
        SPLIT_DIR="$AMBER_OUT/split_poses"
        NUM_SPLIT=$(split_complex_poses "$COMPLEX_INPUT" "$SPLIT_DIR" "$NPOSES")

        if [[ $NUM_SPLIT -eq 0 ]]; then
            echo -e "  ${RED}No poses extracted from $COMPLEX_INPUT${NC}"
            FAILED=$((FAILED + 1))
            continue
        fi

        echo "    Extracted $NUM_SPLIT poses"

        # Prepare receptor from first pose (receptor is the same across poses)
        FIRST_POSE="$SPLIT_DIR/pose_0000.pdb"
        LIG_RESNAME=$(detect_ligand_resname "$FIRST_POSE")
        [[ -z "$LIG_RESNAME" ]] && LIG_RESNAME="$LIGAND"

        # Clean receptor (remove OXT)
        extract_receptor "$FIRST_POSE" "$AMBER_OUT/receptor_clean.pdb" "$LIG_RESNAME"
        grep -v " OXT " "$AMBER_OUT/receptor_clean.pdb" > "$AMBER_OUT/receptor_clean_noOXT.pdb"
        mv "$AMBER_OUT/receptor_clean_noOXT.pdb" "$AMBER_OUT/receptor_clean.pdb"

        POSE_SUCCESS=0

        for i in $(seq 0 $((NUM_SPLIT - 1))); do
            POSE_FILE=$(printf "pose_%04d.pdb" $i)
            POSE_DIR=$(printf "pose_%04d" $i)

            [[ ! -f "$SPLIT_DIR/$POSE_FILE" ]] && continue

            # Skip if already done
            if [[ -f "$AMBER_OUT/$POSE_DIR/com_opt1.pdb" ]]; then
                echo "    $POSE_DIR: already done, skipping"
                POSE_SUCCESS=$((POSE_SUCCESS + 1))
                continue
            fi

            echo "    Processing $POSE_DIR..."

            mkdir -p "$AMBER_OUT/$POSE_DIR"
            cd "$AMBER_OUT/$POSE_DIR"

            # Extract ligand from this pose
            extract_ligand "$SPLIT_DIR/$POSE_FILE" "docked_lig.pdb" "$LIG_RESNAME"

            # Convert to MOL2
            obabel -ipdb docked_lig.pdb -omol2 -O docked_lig.mol2 2>/dev/null

            if [[ ! -f "docked_lig.mol2" ]]; then
                echo "      MOL2 conversion failed"
                cd "$AMBER_OUT"
                continue
            fi

            # Fit coordinates to parameter topology
            python3 "$OUTPUT_DIR/fit_ligand.py" docked_lig.mol2 "$PARAM_DIR/ligand_gaff.mol2" lig_fitted.mol2 > /dev/null 2>&1

            if [[ ! -f "lig_fitted.mol2" ]]; then
                echo "      Coordinate fitting failed"
                cd "$AMBER_OUT"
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

            # Create complex with periodic box
            cat > tleap_complex.in << EOF
source leaprc.protein.ff19SB
source leaprc.gaff2
source leaprc.water.tip3p
loadamberparams $PARAM_DIR/ligand.frcmod
loadoff ligand.lib
rec = loadpdb $AMBER_OUT/receptor_clean.pdb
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
                cd "$AMBER_OUT"
                continue
            fi

            # Run GPU minimization - opt1 ONLY
            pmemd.cuda -O -i "$OUTPUT_DIR/opt1.in" -p complex.prmtop -c complex.inpcrd \
                       -r opt1.rst7 -o opt1.out -ref complex.inpcrd 2>/dev/null

            if [[ ! -f "opt1.rst7" ]]; then
                echo "      pmemd.cuda failed"
                cd "$AMBER_OUT"
                continue
            fi

            # Convert opt1 to PDB
            ambpdb -p complex.prmtop -c opt1.rst7 > com_opt1.pdb 2>/dev/null

            # Extract energy from opt1
            FINAL_ENERGY=$(grep -E "^\s+[0-9]+\s+[-0-9.]+" opt1.out 2>/dev/null | tail -1 | awk '{print $2}')
            if [[ -n "$FINAL_ENERGY" ]] && [[ "$FINAL_ENERGY" =~ ^-?[0-9]+\.?[0-9]*$ ]]; then
                echo "$FINAL_ENERGY" > final_energy.txt
            else
                FINAL_ENERGY=$(grep "EAMBER" opt1.out 2>/dev/null | tail -1 | awk '{print $NF}')
                [[ -n "$FINAL_ENERGY" ]] && echo "$FINAL_ENERGY" > final_energy.txt
            fi

            # Cleanup intermediate files
            rm -f tleap_*.in docked_lig.pdb

            POSE_SUCCESS=$((POSE_SUCCESS + 1))
            cd "$AMBER_OUT"
        done

        echo "  [AMBER] Completed: $POSE_SUCCESS / $NUM_SPLIT poses"

        # Cleanup split directory
        rm -rf "$SPLIT_DIR"
    fi

    #==========================================================================
    # STEP 2: GNINA redocking on com_opt1.pdb -- PDBQT output
    #==========================================================================
    if [[ $ONLY_AMBER -eq 0 ]]; then
        AMBER_OUT="$OUTPUT_DIR/amber/model_$M"
        POSE_DIRS=($(ls -d "$AMBER_OUT"/pose_* 2>/dev/null | sort))
        NUM_POSES_FOUND=${#POSE_DIRS[@]}

        if [[ $NUM_POSES_FOUND -eq 0 ]]; then
            echo "  [GNINA] No poses to redock"
            FAILED=$((FAILED + 1))
            continue
        fi

        echo "  [GNINA] Redocking $NUM_POSES_FOUND poses (PDBQT output)..."

        GNINA_SUCCESS=0

        for POSE_PATH in "${POSE_DIRS[@]}"; do
            POSE_NAME=$(basename "$POSE_PATH")
            COM_OPT1="$POSE_PATH/com_opt1.pdb"

            [[ ! -f "$COM_OPT1" ]] && continue

            # Output files -- PDBQT instead of SDF
            GNINA_PDBQT="$OUTPUT_DIR/gnina_redock/pdbqt/model_${M}/${POSE_NAME}_redocked.pdbqt"
            GNINA_LOG="$OUTPUT_DIR/gnina_redock/logs/model_${M}/${POSE_NAME}.log"
            GNINA_COMPLEX="$OUTPUT_DIR/gnina_redock/complexes/model_${M}/${POSE_NAME}_redocked.pdb"
            TEMP_DIR="$OUTPUT_DIR/gnina_redock/extracted/model_${M}_${POSE_NAME}"

            mkdir -p "$(dirname "$GNINA_PDBQT")" "$(dirname "$GNINA_LOG")" "$(dirname "$GNINA_COMPLEX")"

            # Skip if already done (must be non-empty)
            if [[ -s "$GNINA_PDBQT" ]]; then
                GNINA_SUCCESS=$((GNINA_SUCCESS + 1))
                continue
            fi

            # Detect ligand resname from opt1 complex
            LIG_RES=$(detect_ligand_resname "$COM_OPT1")
            [[ -z "$LIG_RES" ]] && LIG_RES="$LIGAND"

            # Run GNINA redocking -- PDBQT output
            gnina_redock_pose "$COM_OPT1" "$GNINA_PDBQT" "$GNINA_LOG" "$TEMP_DIR" "$LIG_RES"

            if [[ $? -eq 0 ]] && [[ -f "$GNINA_PDBQT" ]]; then
                # Create complex PDB from PDBQT output
                # (consistent with gnina_ensemble_parallel_BS.sh)
                TEMP_REC="$TEMP_DIR/receptor.pdb"
                if [[ -f "$TEMP_REC" ]]; then
                    create_complex_from_pdbqt "$TEMP_REC" "$GNINA_PDBQT" "$GNINA_COMPLEX"
                fi

                GNINA_SUCCESS=$((GNINA_SUCCESS + 1))
            fi

            # Clean temp
            rm -rf "$TEMP_DIR"
        done

        echo "  [GNINA] Completed: $GNINA_SUCCESS / $NUM_POSES_FOUND poses"
    fi

    SUCCESS=$((SUCCESS + 1))
done

# Cleanup extracted directory
rm -rf "$OUTPUT_DIR/gnina_redock/extracted"

#==============================================================================
# Collect results
#==============================================================================
collect_results() {
    echo ""
    echo -e "${CYAN}Collecting results...${NC}"

    mkdir -p "$OUTPUT_DIR/summary"
    cd "$OUTPUT_DIR/summary"

    #--------------------------------------------------------------------------
    # AMBER energies
    #--------------------------------------------------------------------------
    echo -e "Model\tPose\tAMBER_Energy" > amber.tsv
    for M in "${MODELS[@]}"; do
        for POSE_DIR in "$OUTPUT_DIR/amber/model_$M"/pose_*/; do
            if [[ -d "$POSE_DIR" ]]; then
                POSE=$(basename "$POSE_DIR")
                EN="NA"
                if [[ -f "$POSE_DIR/final_energy.txt" ]]; then
                    EN_RAW=$(cat "$POSE_DIR/final_energy.txt" | tr -d '[:space:]')
                    [[ "$EN_RAW" =~ ^-?[0-9]+\.?[0-9]*$ ]] && EN="$EN_RAW"
                fi
                if [[ "$EN" == "NA" ]] && [[ -f "$POSE_DIR/opt1.out" ]]; then
                    EN=$(grep -E "^\s+[0-9]+\s+[-0-9.]+" "$POSE_DIR/opt1.out" 2>/dev/null | tail -1 | awk '{print $2}')
                    [[ ! "$EN" =~ ^-?[0-9]+\.?[0-9]*$ ]] && EN="NA"
                fi
                echo -e "$M\t$POSE\t${EN}" >> amber.tsv
            fi
        done
    done

    #--------------------------------------------------------------------------
    # GNINA scores -- parsed from PDBQT REMARK lines
    # (consistent with gnina_ensemble_parallel_BS.sh score summary)
    #--------------------------------------------------------------------------
    echo -e "Model\tPose\tAffinity\tCNNscore\tCNNaffinity" > gnina_scores.tsv
    for M in "${MODELS[@]}"; do
        for PDBQT_FILE in "$OUTPUT_DIR/gnina_redock/pdbqt/model_$M"/*_redocked.pdbqt; do
            if [[ -f "$PDBQT_FILE" ]]; then
                POSE=$(basename "$PDBQT_FILE" _redocked.pdbqt)

                # Parse scores from PDBQT REMARK lines
                # (same format as gnina_ensemble_parallel_BS.sh output)
                AFFINITY=$(grep "REMARK minimizedAffinity" "$PDBQT_FILE" 2>/dev/null | head -1 | awk '{print $3}')
                CNNSCORE=$(grep "REMARK CNNscore" "$PDBQT_FILE" 2>/dev/null | head -1 | awk '{print $3}')
                CNNAFFINITY=$(grep "REMARK CNNaffinity" "$PDBQT_FILE" 2>/dev/null | head -1 | awk '{print $3}')

                # Fallback: try log file if PDBQT lacks REMARKs
                if [[ -z "$CNNSCORE" ]]; then
                    GNINA_LOG="$OUTPUT_DIR/gnina_redock/logs/model_$M/${POSE}.log"
                    if [[ -f "$GNINA_LOG" ]]; then
                        SCORES_LINE=$(grep "^   1" "$GNINA_LOG" 2>/dev/null | head -1)
                        if [[ -n "$SCORES_LINE" ]]; then
                            AFFINITY=$(echo "$SCORES_LINE" | awk '{print $2}')
                            CNNSCORE=$(echo "$SCORES_LINE" | awk '{print $3}')
                            CNNAFFINITY=$(echo "$SCORES_LINE" | awk '{print $4}')
                        fi
                    fi
                fi

                echo -e "$M\t$POSE\t${AFFINITY:-NA}\t${CNNSCORE:-NA}\t${CNNAFFINITY:-NA}" >> gnina_scores.tsv
            fi
        done
    done

    #--------------------------------------------------------------------------
    # Concatenate all redocked complexes for RMSD
    # (MODEL numbering consistent with gnina_ensemble_parallel_BS.sh)
    #--------------------------------------------------------------------------
    echo "Concatenating redocked complexes..."
    CONCAT_FILE="$OUTPUT_DIR/summary/concat_all.pdb"
    FRAME_MAP="$OUTPUT_DIR/summary/frame_map.tsv"
    > "$CONCAT_FILE"
    echo -e "Frame\tModel\tPose" > "$FRAME_MAP"

    FRAME_COUNT=0
    for M in "${MODELS[@]}"; do
        for i in $(seq 0 $((NPOSES - 1))); do
            POSE_NAME=$(printf "pose_%04d" $i)
            COMPLEX_PDB="$OUTPUT_DIR/gnina_redock/complexes/model_${M}/${POSE_NAME}_redocked.pdb"

            if [[ -f "$COMPLEX_PDB" ]]; then
                # Read each model from the complex and renumber globally
                # (matches gnina_ensemble_parallel_BS.sh concatenation logic)
                while IFS= read -r line; do
                    if [[ "${line}" == MODEL* ]]; then
                        FRAME_COUNT=$((FRAME_COUNT + 1))
                        echo "MODEL     ${FRAME_COUNT}" >> "$CONCAT_FILE"
                    elif [[ "${line}" == END ]]; then
                        # Skip individual END lines; we add one at the very end
                        continue
                    else
                        echo "${line}" >> "$CONCAT_FILE"
                    fi
                done < "$COMPLEX_PDB"

                echo -e "$((FRAME_COUNT - 1))\t$M\t$POSE_NAME" >> "$FRAME_MAP"
            fi
        done
    done
    echo "END" >> "$CONCAT_FILE"
    echo "Total concatenated frames: $FRAME_COUNT"

    #--------------------------------------------------------------------------
    # RMSD calculation
    #--------------------------------------------------------------------------
    if [[ -f "$OUTPUT_DIR/ref.pdb" ]] && [[ $FRAME_COUNT -gt 0 ]]; then
        echo "Calculating ligand RMSD (BS-superposed)..."

        BS_CSV=$(echo "$BS_RESIDUES" | tr ' ' ',')

        # Detect ligand resname from reference
        LIG_RES_REF=$(detect_ligand_resname "$OUTPUT_DIR/ref.pdb")
        [[ -z "$LIG_RES_REF" ]] && LIG_RES_REF="$LIGAND"

        python3 "$OUTPUT_DIR/calc_rmsd.py" \
            "$OUTPUT_DIR/ref.pdb" \
            "$CONCAT_FILE" \
            "$LIG_RES_REF" \
            "$BS_CSV" \
            "$OUTPUT_DIR/summary/RMSD.dat"

        # Merge RMSD with frame map
        if [[ -f "$OUTPUT_DIR/summary/RMSD.dat" ]]; then
            echo -e "Model\tPose\tLigand_RMSD" > rmsd.tsv
            while IFS=$'\t' read -r FRAME MODEL POSE; do
                [[ "$FRAME" == "Frame" ]] && continue
                RMSD_VAL=$(awk -v f="$FRAME" '$1 == f {print $2}' "$OUTPUT_DIR/summary/RMSD.dat")
                echo -e "$MODEL\t$POSE\t${RMSD_VAL:-NA}" >> rmsd.tsv
            done < "$FRAME_MAP"

            # Sorted RMSD
            echo "# Ranked by Ligand RMSD (lower is better)" > sorted_RMSD_lig.dat
            tail -n +2 rmsd.tsv | grep -v "NA$" | sort -t$'\t' -k3 -n >> sorted_RMSD_lig.dat
        fi
    else
        echo "Skipping RMSD (no reference structure or no frames)"
    fi

    #--------------------------------------------------------------------------
    # Combined results (updated columns for PDBQT scores)
    #--------------------------------------------------------------------------
    echo -e "Model\tPose\tAMBER_Energy\tAffinity\tCNNscore\tCNNaffinity\tLigand_RMSD" > all_results.tsv
    for M in "${MODELS[@]}"; do
        for i in $(seq 0 $((NPOSES - 1))); do
            POSE=$(printf "pose_%04d" $i)
            A=$(grep -P "^$M\t$POSE\t" amber.tsv 2>/dev/null | cut -f3)
            G=$(grep -P "^$M\t$POSE\t" gnina_scores.tsv 2>/dev/null | cut -f3,4,5)
            R=$(grep -P "^$M\t$POSE\t" rmsd.tsv 2>/dev/null | cut -f3)
            echo -e "$M\t$POSE\t${A:-NA}\t${G:-NA\tNA\tNA}\t${R:-NA}" >> all_results.tsv
        done
    done

    # Ranked by AMBER
    echo "# Ranked by AMBER Energy (lower is better)" > ranked_amber.tsv
    echo -e "Model\tPose\tAMBER_Energy" >> ranked_amber.tsv
    tail -n +2 amber.tsv 2>/dev/null | grep -v "	NA$" | sort -t$'\t' -k3 -n >> ranked_amber.tsv

    # Ranked by Affinity (Vinardo/minimizedAffinity, lower/more negative is better)
    echo "# Ranked by minimizedAffinity (lower is better)" > ranked_affinity.tsv
    echo -e "Model\tPose\tAffinity\tCNNscore\tCNNaffinity" >> ranked_affinity.tsv
    tail -n +2 gnina_scores.tsv 2>/dev/null | grep -v "	NA	" | sort -t$'\t' -k3 -n >> ranked_affinity.tsv

    # Ranked by CNNscore (higher is better)
    echo "# Ranked by CNNscore (higher is better)" > ranked_cnnscore.tsv
    echo -e "Model\tPose\tAffinity\tCNNscore\tCNNaffinity" >> ranked_cnnscore.tsv
    tail -n +2 gnina_scores.tsv 2>/dev/null | grep -v "	NA	" | sort -t$'\t' -k4 -rn >> ranked_cnnscore.tsv

    # Ranked by CNNaffinity (higher is better)
    echo "# Ranked by CNNaffinity (higher is better)" > ranked_cnnaffinity.tsv
    echo -e "Model\tPose\tAffinity\tCNNscore\tCNNaffinity" >> ranked_cnnaffinity.tsv
    tail -n +2 gnina_scores.tsv 2>/dev/null | grep -v "	NA	" | sort -t$'\t' -k5 -rn >> ranked_cnnaffinity.tsv

    #--------------------------------------------------------------------------
    # Summary
    #--------------------------------------------------------------------------
    AMBER_DONE=$(ls "$OUTPUT_DIR/amber"/model_*/pose_*/com_opt1.pdb 2>/dev/null | wc -l)
    GNINA_DONE=$(ls "$OUTPUT_DIR/gnina_redock/pdbqt"/model_*/*.pdbqt 2>/dev/null | wc -l)
    TOTAL_EXPECTED=$((NUM_MODELS * NPOSES))

    echo ""
    echo -e "${BLUE}================================================================${NC}"
    echo -e "${BLUE}SUMMARY${NC}"
    echo -e "${BLUE}================================================================${NC}"
    echo "Models:            $NUM_MODELS"
    echo "Poses per model:   $NPOSES"
    echo "AMBER completed:   $AMBER_DONE / $TOTAL_EXPECTED"
    echo "GNINA completed:   $GNINA_DONE / $TOTAL_EXPECTED"
    echo "Output format:     PDBQT"
    echo "Concat frames:     $FRAME_COUNT"
    echo ""
    echo "Results: $OUTPUT_DIR/summary/"
    echo ""

    # Score summary table (consistent with gnina_ensemble_parallel_BS.sh)
    echo -e "${GREEN}=============================================="
    echo "Score Summary (from PDBQT REMARK lines)"
    echo -e "==============================================${NC}"

    if [[ -s ranked_amber.tsv ]]; then
        echo -e "${GREEN}Top 10 by AMBER Energy:${NC}"
        head -12 ranked_amber.tsv | tail -10
        echo ""
    fi

    if [[ -s ranked_affinity.tsv ]]; then
        echo -e "${GREEN}Top 10 by minimizedAffinity:${NC}"
        printf "%-12s %-12s %-12s %-10s %-12s\n" "Model" "Pose" "Affinity" "CNNscore" "CNNaffinity"
        echo "--------------------------------------------------------------"
        tail -n +3 ranked_affinity.tsv | head -10 | while IFS=$'\t' read -r mod pose aff cnn cnnaff; do
            printf "%-12s %-12s %-12s %-10s %-12s\n" "$mod" "$pose" "$aff" "$cnn" "$cnnaff"
        done
        echo ""
    fi

    if [[ -s ranked_cnnscore.tsv ]]; then
        echo -e "${GREEN}Top 10 by CNNscore:${NC}"
        printf "%-12s %-12s %-12s %-10s %-12s\n" "Model" "Pose" "Affinity" "CNNscore" "CNNaffinity"
        echo "--------------------------------------------------------------"
        tail -n +3 ranked_cnnscore.tsv | head -10 | while IFS=$'\t' read -r mod pose aff cnn cnnaff; do
            printf "%-12s %-12s %-12s %-10s %-12s\n" "$mod" "$pose" "$aff" "$cnn" "$cnnaff"
        done
        echo ""
    fi

    if [[ -s sorted_RMSD_lig.dat ]]; then
        echo -e "${GREEN}Top 10 by Ligand RMSD:${NC}"
        head -11 sorted_RMSD_lig.dat | tail -10
    fi
}

collect_results

echo ""
echo -e "${GREEN}Pipeline completed!${NC}"
echo "Successful models: $SUCCESS / $NUM_MODELS"
[[ $FAILED -gt 0 ]] && echo -e "${YELLOW}Failed models: $FAILED${NC}"
