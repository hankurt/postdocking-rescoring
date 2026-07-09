#!/bin/bash
#==============================================================================
# full_pipeline_gpu_opt1_vina.sh
#
# GPU VERSION: AMBER opt1 rescoring + Vina --local_only redocking
#
# Input:  Docking results (X_complex.pdb with receptor + 10 ligand poses)
# Flow:   Split poses -> Extract rec/lig -> AMBER opt1 -> Vina --local_only -> Scores + RMSD
#
# Note:   Vina --local_only is the equivalent of GNINA --minimize and
#         AutoDock-GPU -y (local optimization only, no global search)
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
Full Pipeline GPU: AMBER opt1 + Vina --local_only Redocking
================================================================================

USAGE:
  $0 -i <input_dir> -p <param_dir> [options]

REQUIRED:
  -i, --input           Input directory with docking results (X_complex.pdb files)
  -p, --param-dir       Ligand parameter directory (from 00_setup_ligand_library.sh)

OPTIONS:
  -o, --output          Output directory (default: ./pipeline_results_gpu_vina)
  -l, --ligand          Ligand residue name (default: UNL)
  -r, --ref             Reference structure for RMSD calculation
  -c, --charge          Ligand net charge (default: -5)
  -n, --nposes          Number of poses per model (default: 10)
  --start               Start from this model number (default: 0)
  --end                 End at this model number (default: 129)
  --bs-residues         Binding site residues for RMSD (space-separated, quoted)
  --vina-bin            Vina binary path (default: vina)
  --only-amber          Only run AMBER rescoring, skip Vina redocking
  --only-vina           Only run Vina redocking (requires existing AMBER results)
  --box-buffer          Box buffer for tleap solvation in Angstroms (default: 12)
  --box-padding         Padding around ligand for Vina box in Angstroms (default: 4)
  --exhaustiveness      Vina exhaustiveness (default: 8)
  --dry-run             Show what would be done
  -h, --help            Show this help

EXAMPLES:
  # Full pipeline
  $0 -i /path/to/docking_results -p ./ligand_parameters/AP5 -r ref.pdb

  # Only models 0-50
  $0 -i /path/to/docking_results -p ./ligand_parameters/AP5 --start 0 --end 50

  # Only AMBER opt1 (skip Vina redocking)
  $0 -i /path/to/docking_results -p ./ligand_parameters/AP5 --only-amber

  # Only Vina redocking (requires existing AMBER opt1 results)
  $0 -i /path/to/docking_results -p ./ligand_parameters/AP5 --only-vina

================================================================================
EOF
    exit 1
}

# Defaults
INPUT_BASE=""
OUTPUT_DIR="./pipeline_results_gpu_vina"
LIGAND=""
PARAM_DIR=""
REF_STRUCTURE=""
LIG_CHARGE=""
START_MODEL=0
END_MODEL=129
ONLY_AMBER=0
ONLY_VINA=0
DRY_RUN=0
NPOSES=10
BOX_BUFFER=12
BOX_PADDING=4
EXHAUSTIVENESS=8
BS_RESIDUES=""
VINA_BIN="vina"
SEED=0
NUM_CPU=1

# MGLTools for prepare_receptor4.py / prepare_ligand4.py
# NOTE: Do NOT source mglenv.sh globally -- it breaks system python3.
# Instead, use pythonsh to run MGLTools scripts.
MGLTOOLS_DIR="$HOME/mgltools_x86_64Linux2_1.5.7"
MGLTOOLS_UTIL="${MGLTOOLS_DIR}/MGLToolsPckgs/AutoDockTools/Utilities24"
PYTHONSH="${MGLTOOLS_DIR}/bin/pythonsh"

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
        --vina-bin) VINA_BIN="$2"; shift 2;;
        --only-amber) ONLY_AMBER=1; shift;;
        --only-vina) ONLY_VINA=1; shift;;
        --box-buffer) BOX_BUFFER="$2"; shift 2;;
        --box-padding) BOX_PADDING="$2"; shift 2;;
        --exhaustiveness) EXHAUSTIVENESS="$2"; shift 2;;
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

if [[ -z "$PARAM_DIR" ]] && [[ $ONLY_VINA -eq 0 ]]; then
    echo -e "${RED}Error: -p/--param-dir required for AMBER rescoring${NC}"
    usage
fi

# Convert paths
INPUT_BASE=$(realpath "$INPUT_BASE")
OUTPUT_DIR=$(realpath -m "$OUTPUT_DIR")
SCRIPT_DIR=$(dirname $(realpath "$0"))

[[ -n "$PARAM_DIR" ]] && PARAM_DIR=$(realpath "$PARAM_DIR")
[[ -n "$REF_STRUCTURE" ]] && REF_STRUCTURE=$(realpath "$REF_STRUCTURE")

# Check for GPU (unless only doing Vina)
if ! command -v pmemd.cuda &> /dev/null && [[ $ONLY_VINA -eq 0 ]]; then
    echo -e "${RED}Error: pmemd.cuda not found! This script requires GPU-enabled AMBER.${NC}"
    exit 1
fi

# Check for Vina (unless only doing AMBER)
if [[ $ONLY_AMBER -eq 0 ]]; then
    if ! command -v "$VINA_BIN" &> /dev/null; then
        # Try common paths
        for VPATH in "$HOME/autodock_vina_1_1_2_linux_x86/bin/vina" \
                     "/usr/local/bin/vina" "/usr/bin/vina"; do
            if [[ -x "$VPATH" ]]; then
                VINA_BIN="$VPATH"
                break
            fi
        done
        if ! command -v "$VINA_BIN" &> /dev/null && [[ ! -x "$VINA_BIN" ]]; then
            echo -e "${RED}Error: Vina not found! Set --vina-bin${NC}"
            exit 1
        fi
    fi
fi

if [[ $ONLY_AMBER -eq 0 ]]; then
    if [[ -x "$PYTHONSH" ]] && [[ -f "${MGLTOOLS_UTIL}/prepare_receptor4.py" ]]; then
        USE_OBABEL_PDBQT=0
        echo -e "${GREEN}Using MGLTools (pythonsh) for PDBQT conversion${NC}"
    else
        echo -e "${YELLOW}Warning: MGLTools pythonsh or prepare_receptor4.py not found${NC}"
        echo -e "${YELLOW}Will use obabel for PDBQT conversion instead${NC}"
        USE_OBABEL_PDBQT=1
    fi
fi

# Find models - support two layouts:
#   Layout A (GNINA-style): INPUT_BASE/{M}_complex.pdb
#   Layout B (Vina-style):  INPUT_BASE/{M}/complex_{M}.pdb
MODELS=()
INPUT_LAYOUT=""
for i in $(seq $START_MODEL $END_MODEL); do
    if [[ -f "$INPUT_BASE/${i}_complex.pdb" ]]; then
        MODELS+=($i)
        INPUT_LAYOUT="gnina"
    elif [[ -f "$INPUT_BASE/${i}/complex_${i}.pdb" ]]; then
        MODELS+=($i)
        INPUT_LAYOUT="vina"
    fi
done
NUM_MODELS=${#MODELS[@]}

if [[ $NUM_MODELS -eq 0 ]]; then
    echo -e "${RED}Error: No complex PDB files found in $INPUT_BASE${NC}"
    echo -e "${RED}Tried: {M}_complex.pdb and {M}/complex_{M}.pdb${NC}"
    exit 1
fi

# Helper to resolve complex PDB path based on layout
get_complex_path() {
    local M=$1
    if [[ "$INPUT_LAYOUT" == "vina" ]]; then
        echo "$INPUT_BASE/${M}/complex_${M}.pdb"
    else
        echo "$INPUT_BASE/${M}_complex.pdb"
    fi
}

echo ""
echo -e "${BLUE}================================================================${NC}"
echo -e "${BLUE}Full Pipeline GPU: AMBER opt1 + Vina --local_only Redocking${NC}"
echo -e "${BLUE}================================================================${NC}"
echo "Input:           $INPUT_BASE"
echo "Input layout:    $INPUT_LAYOUT"
echo "Output:          $OUTPUT_DIR"
echo "Ligand:          $LIGAND"
echo "Parameters:      $PARAM_DIR"
echo "Ligand charge:   $LIG_CHARGE"
echo "Reference:       ${REF_STRUCTURE:-"(use docked pose)"}"
echo "BS residues:     $BS_RESIDUES"
echo "Poses/model:     $NPOSES"
echo "Models:          $NUM_MODELS (${START_MODEL}-${END_MODEL})"
echo "Vina binary:     $VINA_BIN"
echo "Vina exh:        $EXHAUSTIVENESS"
echo "Box padding:     $BOX_PADDING A"
echo "Mode:            $([[ $ONLY_AMBER -eq 1 ]] && echo "AMBER only" || ([[ $ONLY_VINA -eq 1 ]] && echo "Vina only" || echo "Full pipeline"))"
echo "Engine:          pmemd.cuda (GPU)"
echo -e "${BLUE}================================================================${NC}"

[[ $DRY_RUN -eq 1 ]] && { echo -e "${YELLOW}DRY RUN - exiting${NC}"; exit 0; }

# Create directories
mkdir -p "$OUTPUT_DIR"/{amber,vina_redock,logs,summary}
mkdir -p "$OUTPUT_DIR/vina_redock"/{complexes,pdbqt,logs,extracted}

[[ -n "$REF_STRUCTURE" ]] && [[ -f "$REF_STRUCTURE" ]] && cp "$REF_STRUCTURE" "$OUTPUT_DIR/ref.pdb"

#==============================================================================
# Helper: Split complex PDB into per-pose complexes
#==============================================================================
split_complex_poses() {
    local COMPLEX_PDB=$1
    local OUT_DIR=$2
    local MAX_POSES=$3

    mkdir -p "$OUT_DIR"

    # Check if file has MODEL/ENDMDL records
    if grep -q "^MODEL" "$COMPLEX_PDB"; then
        # Standard multi-model PDB (GNINA-style)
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
    else
        # Flat concatenated PDB (Vina-style): receptor+ligand blocks repeated
        # without MODEL/ENDMDL. Ligand may be ATOM (not HETATM).
        # Vina flat concatenation: ONE receptor copy followed by ALL ligand poses.
        # All atom names may be unique across poses, so we determine atoms_per_pose
        # from the ligand parameter file or from the scores file.
        SPLIT_LIGAND="$LIGAND" SPLIT_MAXPOSES="$MAX_POSES" \
        SPLIT_OUTDIR="$OUT_DIR" SPLIT_COMPLEX="$COMPLEX_PDB" \
        SPLIT_PARAMDIR="${PARAM_DIR:-}" \
        python3 -c '
import os, sys, glob

lig_res = os.environ["SPLIT_LIGAND"]
max_poses = int(os.environ["SPLIT_MAXPOSES"])
outdir = os.environ["SPLIT_OUTDIR"]
complex_pdb = os.environ["SPLIT_COMPLEX"]
param_dir = os.environ.get("SPLIT_PARAMDIR", "")

with open(complex_pdb) as f:
    lines = f.readlines()

# Separate receptor lines and ligand lines
rec_lines = []
lig_lines = []
for line in lines:
    s = line.strip()
    if s in ("END", ""):
        continue
    if s.startswith("TER"):
        rec_lines.append(line)
        continue
    if s.startswith("ATOM") or s.startswith("HETATM"):
        resname = line[17:20].strip()
        if resname == lig_res:
            lig_lines.append(line)
        else:
            rec_lines.append(line)

if not lig_lines:
    print(f"SPLIT: ERROR no ligand atoms found for {lig_res}", file=sys.stderr)
    sys.exit(0)

n_total = len(lig_lines)

# Determine atoms_per_pose from the parameter mol2 (count non-H atoms in original ligand)
atoms_per_pose = 0

# Determine atoms_per_pose. Vina PDB may include some/all/no hydrogens.
# Most reliable: count poses from scores file, then divide.
atoms_per_pose = 0

# Method 1 (most reliable): count poses from scores.dat in same directory
complex_dir = os.path.dirname(complex_pdb)
# complex is at {M}/complex_{M}.pdb, scores at {M}/{M}_scores.dat
import glob
score_files = glob.glob(os.path.join(complex_dir, "*_scores.dat"))
if score_files:
    with open(score_files[0]) as f:
        n_scores = sum(1 for line in f if line.strip())
    if n_scores > 0 and n_total % n_scores == 0:
        atoms_per_pose = n_total // n_scores
        print(f"SPLIT: from scores file: {n_scores} poses, {atoms_per_pose} atoms/pose", file=sys.stderr)

# Method 2: try heavy atom count from parameter mol2
if atoms_per_pose == 0 and param_dir:
    mol2_file = os.path.join(param_dir, "ligand_gaff.mol2")
    if os.path.exists(mol2_file):
        in_atoms = False
        heavy_count = 0
        total_count = 0
        with open(mol2_file) as f:
            for line in f:
                if "@<TRIPOS>ATOM" in line:
                    in_atoms = True
                    continue
                if "@<TRIPOS>" in line and in_atoms:
                    break
                if in_atoms and line.strip():
                    total_count += 1
                    parts = line.split()
                    if len(parts) >= 6:
                        atype = parts[5].lower()
                        if atype[0] != "h":
                            heavy_count += 1
        # Try heavy count first, then total
        for candidate in [heavy_count, total_count]:
            if candidate > 0 and n_total % candidate == 0:
                atoms_per_pose = candidate
                break
        print(f"SPLIT: mol2 total={total_count} heavy={heavy_count}", file=sys.stderr)

# Method 3: try common divisors
if atoms_per_pose == 0:
    for n_poses_try in range(min(max_poses, 20), 0, -1):
        if n_total % n_poses_try == 0:
            candidate = n_total // n_poses_try
            if 5 <= candidate <= 300:
                atoms_per_pose = candidate
                break
if atoms_per_pose == 0:
    for n_poses_try in range(max_poses, 0, -1):
        if n_total % n_poses_try == 0:
            candidate = n_total // n_poses_try
            if 5 <= candidate <= 200:  # reasonable ligand atom count
                atoms_per_pose = candidate
                break

if atoms_per_pose == 0:
    atoms_per_pose = n_total  # fallback: treat as 1 pose

n_poses = n_total // atoms_per_pose

# Split ligand lines into poses
lig_poses = []
for p in range(n_poses):
    start = p * atoms_per_pose
    end = start + atoms_per_pose
    lig_poses.append(lig_lines[start:end])

# Write each pose = ONE receptor copy + ligand_pose
# rec_lines may contain multiple identical copies of the receptor
# (one per pose in the concatenated file). Use only one copy.
rec_per_pose = len(rec_lines) // n_poses if n_poses > 0 else len(rec_lines)
print(f"SPLIT: lig={lig_res} rec_lines={len(rec_lines)} rec_per_pose={rec_per_pose} lig_atoms={n_total} atoms_per_pose={atoms_per_pose} poses={n_poses}", file=sys.stderr)

for i, lpose in enumerate(lig_poses[:max_poses]):
    fname = os.path.join(outdir, f"pose_{i:04d}.pdb")
    with open(fname, "w") as f:
        for rl in rec_lines[:rec_per_pose]:
            f.write(rl)
        for ll in lpose:
            f.write(ll)
        f.write("END\n")
'
    fi

    # Return count (single number)
    local COUNT=$(ls "$OUT_DIR"/pose_*.pdb 2>/dev/null | wc -l)
    echo "$COUNT"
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
                if (resname == "UNL" || resname == "LIG" || resname == "MOL" || resname == "DRG" || resname == "AP5") {
                    print resname; exit
                }
            }
        ' "$COMPLEX_PDB")
    fi

    echo "$resname"
}

#==============================================================================
# Helper: Calculate ligand center and box dimensions from PDB
#==============================================================================
calc_ligand_box() {
    local LIG_PDB=$1
    local PADDING=$2

    python3 -c "
import sys

coords = []
with open('$LIG_PDB') as f:
    for line in f:
        if line.startswith('ATOM') or line.startswith('HETATM'):
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            coords.append((x, y, z))

if not coords:
    print('ERROR')
    sys.exit(1)

xs = [c[0] for c in coords]
ys = [c[1] for c in coords]
zs = [c[2] for c in coords]

cx = (max(xs) + min(xs)) / 2.0
cy = (max(ys) + min(ys)) / 2.0
cz = (max(zs) + min(zs)) / 2.0

sx = max(xs) - min(xs) + 2.0 * $PADDING
sy = max(ys) - min(ys) + 2.0 * $PADDING
sz = max(zs) - min(zs) + 2.0 * $PADDING

print(f'{cx:.4f} {cy:.4f} {cz:.4f} {sx:.4f} {sy:.4f} {sz:.4f}')
"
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
    if not models and current:
        models.append(current)
    return models

def get_coords(atoms, selector):
    selected = []
    for a in atoms:
        if selector(a) and not a['name'].startswith('H'):
            selected.append([a['x'], a['y'], a['z']])
    return np.array(selected) if selected else np.array([]).reshape(0, 3)

def kabsch_fit(mobile, target):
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

    ref_models = parse_pdb_models(ref_file)
    if not ref_models:
        print("ERROR: No atoms in reference")
        sys.exit(1)
    ref = ref_models[0]

    models = parse_pdb_models(concat_file)
    if not models:
        print("ERROR: No models in concat file")
        sys.exit(1)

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

            n_bs = min(len(ref_bs), len(mob_bs))
            n_lig = min(len(ref_lig), len(mob_lig))

            if n_bs < 3:
                f.write(f"{i} NA\n")
                continue

            R, mob_c, tgt_c = kabsch_fit(mob_bs[:n_bs], ref_bs[:n_bs])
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
# Vina --local_only redocking function (on a single com_opt1.pdb)
#==============================================================================
vina_redock_pose() {
    local COM_OPT1=$1
    local OUTPUT_PDBQT=$2
    local LOG_FILE=$3
    local TEMP_DIR=$4
    local LIG_RES=$5

    mkdir -p "$TEMP_DIR"

    # Extract receptor and ligand
    local TEMP_REC="$TEMP_DIR/receptor.pdb"
    local TEMP_LIG_PDB="$TEMP_DIR/ligand.pdb"
    local TEMP_REC_PDBQT="$TEMP_DIR/receptor.pdbqt"
    local TEMP_LIG_PDBQT="$TEMP_DIR/ligand.pdbqt"

    extract_receptor "$COM_OPT1" "$TEMP_REC" "$LIG_RES"

    # AMBER com_opt1.pdb contains full solvated system (water + ions)
    # extract_receptor filters WAT/HOH but AMBER may use other water names
    # Also strip any remaining water/ion residues
    local TEMP_REC_NOSOLV="$TEMP_DIR/receptor_nosolv.pdb"
    awk '
        /^ATOM/ || /^HETATM/ {
            resname = substr($0, 18, 3)
            gsub(/ /, "", resname)
            # Skip water (various naming conventions) and ions
            if (resname == "WAT" || resname == "HOH" || resname == "TIP" || resname == "T3P" || resname == "TP3" || \
                resname == "SOL" || resname == "SPC" || resname == "Na+" || resname == "Cl-" || \
                resname == "NA" || resname == "CL" || resname == "K+" || resname == "K" || \
                resname == "Na" || resname == "Cl" || resname == "WAT" || resname == "IP3") {
                next
            }
            print
        }
        /^TER/ { print }
    ' "$TEMP_REC" > "$TEMP_REC_NOSOLV"
    echo "END" >> "$TEMP_REC_NOSOLV"
    mv "$TEMP_REC_NOSOLV" "$TEMP_REC"

    extract_ligand "$COM_OPT1" "$TEMP_LIG_PDB" "$LIG_RES"

    if [[ ! -s "$TEMP_REC" ]] || [[ ! -s "$TEMP_LIG_PDB" ]]; then
        return 1
    fi

    # Convert receptor to PDBQT
    # Strip ions and water (AutoDock doesn't recognize their atom types)
    local TEMP_REC_CLEAN="$TEMP_DIR/receptor_clean.pdb"
    awk '!/Na\+/ && !/Cl-/ && !/WAT/ && !/HOH/' "$TEMP_REC" | grep -v "^END$" > "$TEMP_REC_CLEAN"
    echo "END" >> "$TEMP_REC_CLEAN"

    if [[ $USE_OBABEL_PDBQT -eq 1 ]]; then
        obabel "$TEMP_REC_CLEAN" -O "$TEMP_REC_PDBQT" -xr 2>/dev/null
    else
        (
            unset PYTHONHOME
            unset PYTHONPATH
            source "${MGLTOOLS_DIR}/bin/mglenv.sh"
            python "${MGLTOOLS_UTIL}/prepare_receptor4.py" \
                -r "$TEMP_REC_CLEAN" -o "$TEMP_REC_PDBQT" \
                -U nphs_lps_nonstdres -A checkhydrogens
        ) 2>/dev/null

        # Fallback: if MGLTools produced empty/missing PDBQT, try OpenBabel
        if [[ ! -s "$TEMP_REC_PDBQT" ]]; then
            echo "      MGLTools receptor PDBQT failed, trying OpenBabel fallback..."
            obabel "$TEMP_REC_CLEAN" -O "$TEMP_REC_PDBQT" -xr 2>/dev/null
        fi
    fi

    # Convert ligand to PDBQT
    # AMBER optimization can stretch bonds, causing OpenBabel to fragment the molecule.
    # Strategy: use the fitted mol2 (from AMBER prep) which preserves correct topology,
    # then convert that to PDBQT. Fall back to direct PDB conversion if needed.
    local TEMP_LIG_MOL2="$TEMP_DIR/ligand.mol2"
    local TEMP_LIG_SDF="$TEMP_DIR/ligand.sdf"
    local POSE_NAME_SHORT=$(basename "$(dirname "$COM_OPT1")")
    local AMBER_MODEL_DIR=$(dirname "$(dirname "$COM_OPT1")")
    local FITTED_MOL2="${AMBER_MODEL_DIR}/${POSE_NAME_SHORT}/lig_fitted.mol2"

    # Method A: Use the fitted mol2 from AMBER prep (has correct topology + optimized coords)
    # Update coordinates from com_opt1.pdb into the fitted mol2 template
    local PDBQT_DONE=0

    if [[ -f "$FITTED_MOL2" ]]; then
        local TEMP_REFIT_MOL2="$TEMP_DIR/lig_refit.mol2"
        python3 -c "
import sys
pdb_coords = []
with open('$TEMP_LIG_PDB') as f:
    for line in f:
        if line.startswith('ATOM') or line.startswith('HETATM'):
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            pdb_coords.append((x, y, z))

with open('$FITTED_MOL2') as f:
    lines = f.readlines()

out = []
in_atoms = False
atom_idx = 0
for line in lines:
    if '@<TRIPOS>ATOM' in line:
        in_atoms = True
        out.append(line)
        continue
    if '@<TRIPOS>' in line and in_atoms:
        in_atoms = False
    if in_atoms and line.strip():
        parts = line.split()
        if len(parts) >= 6 and atom_idx < len(pdb_coords):
            x, y, z = pdb_coords[atom_idx]
            new_line = f'{parts[0]:>7} {parts[1]:<8} {x:>10.4f} {y:>10.4f} {z:>10.4f} {parts[5]:<5}'
            if len(parts) > 6:
                new_line += ' ' + ' '.join(parts[6:])
            out.append(new_line + '\n')
            atom_idx += 1
            continue
    out.append(line)

if atom_idx == len(pdb_coords):
    with open('$TEMP_REFIT_MOL2', 'w') as f:
        f.writelines(out)
    print('OK')
else:
    print(f'MISMATCH: pdb={len(pdb_coords)} mol2={atom_idx}', file=sys.stderr)
" 2>"$TEMP_DIR/refit.log"

        if [[ -s "$TEMP_REFIT_MOL2" ]]; then
            # Convert GAFF2 atom types to Sybyl for OpenBabel compatibility
            local TEMP_SYBYL_MOL2="${TEMP_REFIT_MOL2%.mol2}_sybyl.mol2"
            antechamber -i "$TEMP_REFIT_MOL2" -fi mol2 -o "$TEMP_SYBYL_MOL2" -fo mol2 -at sybyl -dr no > /dev/null 2>&1
            if [[ -s "$TEMP_SYBYL_MOL2" ]]; then
                TEMP_REFIT_MOL2="$TEMP_SYBYL_MOL2"
            fi
            # Verify single molecule before converting
            local N_MOL2_MOLS=$(grep -c "@<TRIPOS>MOLECULE" "$TEMP_REFIT_MOL2")
            if [[ "$N_MOL2_MOLS" -eq 1 ]]; then
                obabel "$TEMP_REFIT_MOL2" -O "$TEMP_LIG_PDBQT" 2>/dev/null
                
                # Verify single molecule in PDBQT (no multiple ROOT blocks)
                if [[ -s "$TEMP_LIG_PDBQT" ]]; then
                    local N_ROOTS=$(grep -c "^ROOT" "$TEMP_LIG_PDBQT")
                    if [[ "$N_ROOTS" -eq 1 ]]; then
                        PDBQT_DONE=1
                    else
                        echo "      PDBQT has $N_ROOTS fragments, retrying..."
                        rm -f "$TEMP_LIG_PDBQT"
                    fi
                fi
            fi
        fi
    fi

    # Method B: Direct PDB -> MOL2 -> PDBQT (original approach, fallback)
    if [[ $PDBQT_DONE -eq 0 ]]; then
        obabel "$TEMP_LIG_PDB" -O "$TEMP_LIG_MOL2" 2>"$TEMP_DIR/obabel_mol2.log"
    fi

    if [[ $USE_OBABEL_PDBQT -eq 1 ]]; then
        if [[ $PDBQT_DONE -eq 0 ]]; then
            if [[ -s "$TEMP_LIG_MOL2" ]]; then
                obabel "$TEMP_LIG_MOL2" -O "$TEMP_LIG_PDBQT" 2>/dev/null
            else
                obabel "$TEMP_LIG_PDB" -O "$TEMP_LIG_PDBQT" 2>/dev/null
            fi
        fi
    else
        if [[ $PDBQT_DONE -eq 0 ]]; then
            # Attempt 1: MOL2 input
            if [[ -s "$TEMP_LIG_MOL2" ]]; then
                (
                    unset PYTHONHOME; unset PYTHONPATH
                    source "${MGLTOOLS_DIR}/bin/mglenv.sh"
                    python "${MGLTOOLS_UTIL}/prepare_ligand4.py" \
                        -l "$TEMP_LIG_MOL2" -o "$TEMP_LIG_PDBQT" -Z
                ) 2>"$TEMP_DIR/mgl_mol2.log"
                [[ -s "$TEMP_LIG_PDBQT" ]] && PDBQT_DONE=1
            fi

            # Attempt 2: SDF intermediate
            if [[ $PDBQT_DONE -eq 0 ]]; then
                obabel "$TEMP_LIG_PDB" -O "$TEMP_LIG_SDF" 2>/dev/null
                if [[ -s "$TEMP_LIG_SDF" ]]; then
                    (
                        unset PYTHONHOME; unset PYTHONPATH
                        source "${MGLTOOLS_DIR}/bin/mglenv.sh"
                        python "${MGLTOOLS_UTIL}/prepare_ligand4.py" \
                            -l "$TEMP_LIG_SDF" -o "$TEMP_LIG_PDBQT" -Z
                    ) 2>"$TEMP_DIR/mgl_sdf.log"
                    [[ -s "$TEMP_LIG_PDBQT" ]] && PDBQT_DONE=1
                fi
            fi

            # Attempt 3: obabel direct PDB -> PDBQT (last resort)
            if [[ $PDBQT_DONE -eq 0 ]]; then
                obabel "$TEMP_LIG_PDB" -O "$TEMP_LIG_PDBQT" 2>"$TEMP_DIR/obabel_pdbqt.log"
            fi
        fi
    fi

    # Final validation: reject multi-fragment PDBQT
    if [[ -s "$TEMP_LIG_PDBQT" ]]; then
        local N_ROOTS=$(grep -c "^ROOT" "$TEMP_LIG_PDBQT")
        if [[ "$N_ROOTS" -gt 1 ]]; then
            echo "      Ligand PDBQT has $N_ROOTS fragments (molecule fragmented), skipping pose"
            return 1
        fi
    fi

    # Calculate box centered on the ligand
    local BOX_INFO
    BOX_INFO=$(calc_ligand_box "$TEMP_LIG_PDB" "$BOX_PADDING")

    if [[ "$BOX_INFO" == "ERROR" ]] || [[ -z "$BOX_INFO" ]]; then
        echo "      Box calculation failed"
        return 1
    fi

    local CENTER_X=$(echo "$BOX_INFO" | awk '{print $1}')
    local CENTER_Y=$(echo "$BOX_INFO" | awk '{print $2}')
    local CENTER_Z=$(echo "$BOX_INFO" | awk '{print $3}')
    local SIZE_X=$(echo "$BOX_INFO" | awk '{print $4}')
    local SIZE_Y=$(echo "$BOX_INFO" | awk '{print $5}')
    local SIZE_Z=$(echo "$BOX_INFO" | awk '{print $6}')

    # Run Vina with --local_only (equivalent of GNINA --minimize / ADgpu -y)
    $VINA_BIN \
        --receptor "$TEMP_REC_PDBQT" \
        --ligand "$TEMP_LIG_PDBQT" \
        --center_x "$CENTER_X" \
        --center_y "$CENTER_Y" \
        --center_z "$CENTER_Z" \
        --size_x "$SIZE_X" \
        --size_y "$SIZE_Y" \
        --size_z "$SIZE_Z" \
        --local_only \
        --exhaustiveness "$EXHAUSTIVENESS" \
        --num_modes 1 \
        --cpu "$NUM_CPU" \
        --seed "$SEED" \
        --out "$OUTPUT_PDBQT" \
        --log "$LOG_FILE" 2>/dev/null

    if [[ ! -f "$OUTPUT_PDBQT" ]]; then
        return 1
    fi

    return 0
}

#==============================================================================
# Source AMBER environment
#==============================================================================
if [[ $ONLY_VINA -eq 0 ]]; then
    module load amber24 2>/dev/null || true

    for AMBER_PATH in "/usr/local/amber24/amber.sh" "/usr/local/amber22/amber.sh" \
                      "/usr/local/amber20/amber.sh" "$AMBERHOME/amber.sh"; do
        if [[ -f "$AMBER_PATH" ]]; then
            source "$AMBER_PATH"
            echo -e "${GREEN}Loaded AMBER from: $AMBER_PATH${NC}"
            break
        fi
    done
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

    COMPLEX_INPUT=$(get_complex_path $M)
    AMBER_OUT="$OUTPUT_DIR/amber/model_$M"
    LOG="$OUTPUT_DIR/logs/model_$M.log"

    #==========================================================================
    # STEP 1: AMBER opt1
    #==========================================================================
    if [[ $ONLY_VINA -eq 0 ]]; then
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

        # Prepare receptor from first pose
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
    # STEP 2: Vina --local_only redocking on com_opt1.pdb
    #==========================================================================
    if [[ $ONLY_AMBER -eq 0 ]]; then
        POSE_DIRS=($(ls -d "$AMBER_OUT"/pose_* 2>/dev/null | sort))
        NUM_POSES_FOUND=${#POSE_DIRS[@]}

        if [[ $NUM_POSES_FOUND -eq 0 ]]; then
            echo "  [VINA] No poses to redock"
            FAILED=$((FAILED + 1))
            continue
        fi

        echo "  [VINA] Redocking $NUM_POSES_FOUND poses (--local_only)..."

        VINA_SUCCESS=0

        for POSE_PATH in "${POSE_DIRS[@]}"; do
            POSE_NAME=$(basename "$POSE_PATH")
            COM_OPT1="$POSE_PATH/com_opt1.pdb"

            [[ ! -f "$COM_OPT1" ]] && continue

            # Output files
            VINA_PDBQT="$OUTPUT_DIR/vina_redock/pdbqt/model_${M}/${POSE_NAME}_redocked.pdbqt"
            VINA_LOG="$OUTPUT_DIR/vina_redock/logs/model_${M}/${POSE_NAME}.log"
            VINA_COMPLEX="$OUTPUT_DIR/vina_redock/complexes/model_${M}/${POSE_NAME}_redocked.pdb"
            TEMP_DIR="$OUTPUT_DIR/vina_redock/extracted/model_${M}_${POSE_NAME}"

            mkdir -p "$(dirname "$VINA_PDBQT")" "$(dirname "$VINA_LOG")" "$(dirname "$VINA_COMPLEX")"

            # Skip if already done
            if [[ -f "$VINA_PDBQT" ]]; then
                VINA_SUCCESS=$((VINA_SUCCESS + 1))
                continue
            fi

            # Detect ligand resname from opt1 complex
            LIG_RES=$(detect_ligand_resname "$COM_OPT1")
            [[ -z "$LIG_RES" ]] && LIG_RES="$LIGAND"

            # Run Vina --local_only
            vina_redock_pose "$COM_OPT1" "$VINA_PDBQT" "$VINA_LOG" "$TEMP_DIR" "$LIG_RES"

            if [[ $? -eq 0 ]]; then
                # Create redocked complex PDB
                TEMP_DOCKED_PDB="$TEMP_DIR/docked_out.pdb"
                # Convert PDBQT output to PDB
                obabel "$VINA_PDBQT" -O "$TEMP_DOCKED_PDB" 2>/dev/null

                TEMP_REC="$TEMP_DIR/receptor.pdb"
                {
                    echo "MODEL 1"
                    grep -E "^ATOM|^TER" "$TEMP_REC" | grep -v "^END"
                    if [[ -s "$TEMP_DOCKED_PDB" ]]; then
                        grep "^HETATM" "$TEMP_DOCKED_PDB" 2>/dev/null || \
                            grep "^ATOM" "$TEMP_DOCKED_PDB" 2>/dev/null | sed 's/^ATOM  /HETATM/'
                    fi
                    echo "ENDMDL"
                } > "$VINA_COMPLEX"

                VINA_SUCCESS=$((VINA_SUCCESS + 1))
                # Clean temp on success
                rm -rf "$TEMP_DIR"
            else
                echo "        (temp dir kept for inspection: $TEMP_DIR)"
            fi
        done

        echo "  [VINA] Completed: $VINA_SUCCESS / $NUM_POSES_FOUND poses"
    fi

    SUCCESS=$((SUCCESS + 1))
done

# Cleanup extracted directory
#rm -rf "$OUTPUT_DIR/vina_redock/extracted"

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
    # Vina scores (parse from log files)
    #--------------------------------------------------------------------------
    echo -e "Model\tPose\tVina_Affinity\tRMSD_LB\tRMSD_UB" > vina_scores.tsv
    for M in "${MODELS[@]}"; do
        for LOG_FILE in "$OUTPUT_DIR/vina_redock/logs/model_$M"/*.log; do
            if [[ -f "$LOG_FILE" ]]; then
                POSE=$(basename "$LOG_FILE" .log)
                # Vina --local_only log format: "Affinity: -9.54165 (kcal/mol)"
                # Standard Vina log format: "   1     -9.5    0.000    0.000"
                # Try both formats
                scores=""
                # Try --local_only format first
                affinity=$(grep "^Affinity:" "$LOG_FILE" 2>/dev/null | head -1 | awk '{print $2}')
                if [[ -n "$affinity" ]]; then
                    scores="${affinity}\t0.000\t0.000"
                else
                    # Try standard table format
                    scores=$(grep "^   1" "$LOG_FILE" 2>/dev/null | head -1 | awk '{print $2"\t"$3"\t"$4}')
                fi
                if [[ -n "$scores" ]]; then
                    echo -e "$M\t$POSE\t${scores}" >> vina_scores.tsv
                fi
            fi
        done
    done

    #--------------------------------------------------------------------------
    # Concatenate all redocked complexes for RMSD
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
            COMPLEX_PDB="$OUTPUT_DIR/vina_redock/complexes/model_${M}/${POSE_NAME}_redocked.pdb"

            if [[ -f "$COMPLEX_PDB" ]]; then
                FRAME_COUNT=$((FRAME_COUNT + 1))
                printf "MODEL %8d\n" $FRAME_COUNT >> "$CONCAT_FILE"
                grep -E "^ATOM|^HETATM" "$COMPLEX_PDB" >> "$CONCAT_FILE"
                echo "ENDMDL" >> "$CONCAT_FILE"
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

        LIG_RES_REF=$(detect_ligand_resname "$OUTPUT_DIR/ref.pdb")
        [[ -z "$LIG_RES_REF" ]] && LIG_RES_REF="$LIGAND"

        python3 "$OUTPUT_DIR/calc_rmsd.py" \
            "$OUTPUT_DIR/ref.pdb" \
            "$CONCAT_FILE" \
            "$LIG_RES_REF" \
            "$BS_CSV" \
            "$OUTPUT_DIR/summary/RMSD.dat"

        if [[ -f "$OUTPUT_DIR/summary/RMSD.dat" ]]; then
            echo -e "Model\tPose\tLigand_RMSD" > rmsd.tsv
            while IFS=$'\t' read -r FRAME MODEL POSE; do
                [[ "$FRAME" == "Frame" ]] && continue
                RMSD_VAL=$(awk -v f="$FRAME" '$1 == f {print $2}' "$OUTPUT_DIR/summary/RMSD.dat")
                echo -e "$MODEL\t$POSE\t${RMSD_VAL:-NA}" >> rmsd.tsv
            done < "$FRAME_MAP"

            echo "# Ranked by Ligand RMSD (lower is better)" > sorted_RMSD_lig.dat
            tail -n +2 rmsd.tsv | grep -v "NA$" | sort -t$'\t' -k3 -n >> sorted_RMSD_lig.dat
        fi
    else
        echo "Skipping RMSD (no reference structure or no frames)"
    fi

    #--------------------------------------------------------------------------
    # Combined results
    #--------------------------------------------------------------------------
    echo -e "Model\tPose\tAMBER_Energy\tVina_Affinity\tRMSD_LB\tRMSD_UB\tLigand_RMSD" > all_results.tsv
    for M in "${MODELS[@]}"; do
        for i in $(seq 0 $((NPOSES - 1))); do
            POSE=$(printf "pose_%04d" $i)
            A=$(grep -P "^$M\t$POSE\t" amber.tsv 2>/dev/null | cut -f3)
            V=$(grep -P "^$M\t$POSE\t" vina_scores.tsv 2>/dev/null | cut -f3,4,5)
            R=$(grep -P "^$M\t$POSE\t" rmsd.tsv 2>/dev/null | cut -f3)
            echo -e "$M\t$POSE\t${A:-NA}\t${V:-NA\tNA\tNA}\t${R:-NA}" >> all_results.tsv
        done
    done

    # Ranked by AMBER
    echo "# Ranked by AMBER Energy (lower is better)" > ranked_amber.tsv
    echo -e "Model\tPose\tAMBER_Energy" >> ranked_amber.tsv
    tail -n +2 amber.tsv 2>/dev/null | grep -v "    NA$" | sort -t$'\t' -k3 -n >> ranked_amber.tsv

    # Ranked by Vina affinity (more negative = better)
    echo "# Ranked by Vina Affinity (more negative is better)" > ranked_vina_affinity.tsv
    echo -e "Model\tPose\tVina_Affinity\tRMSD_LB\tRMSD_UB" >> ranked_vina_affinity.tsv
    tail -n +2 vina_scores.tsv 2>/dev/null | sort -t$'\t' -k3 -n >> ranked_vina_affinity.tsv

    #--------------------------------------------------------------------------
    # Summary
    #--------------------------------------------------------------------------
    AMBER_DONE=$(ls "$OUTPUT_DIR/amber"/model_*/pose_*/com_opt1.pdb 2>/dev/null | wc -l)
    VINA_DONE=$(ls "$OUTPUT_DIR/vina_redock/pdbqt"/model_*/*.pdbqt 2>/dev/null | wc -l)
    TOTAL_EXPECTED=$((NUM_MODELS * NPOSES))

    echo ""
    echo -e "${BLUE}================================================================${NC}"
    echo -e "${BLUE}SUMMARY${NC}"
    echo -e "${BLUE}================================================================${NC}"
    echo "Models:            $NUM_MODELS"
    echo "Poses per model:   $NPOSES"
    echo "AMBER completed:   $AMBER_DONE / $TOTAL_EXPECTED"
    echo "Vina completed:    $VINA_DONE / $TOTAL_EXPECTED"
    echo "Concat frames:     $FRAME_COUNT"
    echo ""
    echo "Results: $OUTPUT_DIR/summary/"
    echo ""

    if [[ -s ranked_amber.tsv ]]; then
        echo -e "${GREEN}Top 10 by AMBER Energy:${NC}"
        head -12 ranked_amber.tsv | tail -10
        echo ""
    fi

    if [[ -s ranked_vina_affinity.tsv ]]; then
        echo -e "${GREEN}Top 10 by Vina Affinity:${NC}"
        head -12 ranked_vina_affinity.tsv | tail -10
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
