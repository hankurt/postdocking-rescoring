#!/bin/bash
#------------------------------------------------------------
# prepare_ref_gnina.sh
#
# Prepares ref.pdb for GNINA RMSD calculations by:
#   1. Running gnina --score_only to get ligand in GNINA's atom order
#   2. Converting to PDB via obabel (generic UNL atom names)
#   3. Fixing chain ID and residue number
#   4. Replacing the original ligand in new_ref_reordered.pdb with UNL version
#   5. Running protein atom reordering via VMD
#
# The ligand is kept as UNL with generic atom names (P, O, C, N)
# to match GNINA's docked output for correct index-based RMSD.
#
# Usage:
#   bash prepare_ref_gnina.sh <PROTEIN_PDB> <LIGAND_FILE> <LIGAND_RESNAME> [CHAIN] [RESNUM]
#   e.g.:
#   bash prepare_ref_gnina.sh 3x2s_nolig.pdb AP5.mol2 AP5 A 215
#------------------------------------------------------------

set -euo pipefail

PROTEIN_PDB="$1"
LIGAND_FILE="$2"
LIGAND_RESNAME="$3"
CHAIN="${4:-A}"
RESNUM="${5:-215}"

# Find gnina binary
if command -v gnina.1.3.2 &>/dev/null; then
    GNINA_BIN="gnina.1.3.2"
elif command -v gnina &>/dev/null; then
    GNINA_BIN="gnina"
else
    echo "ERROR: gnina not found. Run 'module load gnina' first."
    exit 1
fi
echo "Using: $GNINA_BIN"

echo ""
echo "=== Step 1: Generate GNINA-ordered ligand ==="
$GNINA_BIN -r "${PROTEIN_PDB}" -l "${LIGAND_FILE}" --score_only -o reference_gnina.sdf
echo "Done."

echo ""
echo "=== Step 2: Convert SDF to PDB ==="
obabel reference_gnina.sdf -O reference_gnina_lig.pdb
echo "Done."

echo ""
echo "=== Step 3: Fix ligand chain and resnum (kept as UNL) ==="
python3 fix_gnina_lig.py "${CHAIN}" "${RESNUM}"
echo "Done."

echo ""
echo "=== Step 4: Replace ligand in new_ref_reordered.pdb ==="
if [ ! -f new_ref_reordered.pdb ]; then
    echo "ERROR: new_ref_reordered.pdb not found!"
    exit 1
fi

# Backup
cp new_ref_reordered.pdb new_ref_reordered.pdb.bak

# Remove original ligand lines (match resname in cols 18-20)
# Also remove any existing UNL lines, TER after ligand, and END
awk -v rn="$LIGAND_RESNAME" '
    /^(ATOM|HETATM)/ {
        resname = substr($0, 18, 3)
        gsub(/^ +| +$/, "", resname)
        if (resname == rn || resname == "UNL") next
    }
    /^TER/ { next }
    /^END/ { next }
    { print }
' new_ref_reordered.pdb > ref_protein_only.pdb

# Combine: protein + UNL ligand (GNINA order) + TER + END
cat ref_protein_only.pdb reference_gnina_lig_fixed.pdb > new_ref_reordered.pdb
echo "TER" >> new_ref_reordered.pdb
echo "END" >> new_ref_reordered.pdb

echo "Ligand replaced in new_ref_reordered.pdb (as UNL)"

echo ""
echo "=== Step 5: Run protein atom reordering ==="
# Pass UNL as the ligand name since that's what's in new_ref_reordered.pdb now
vmd -dispdev text -e reorder_ref_to_gnina.tcl -args UNL

echo ""
echo "=== Done! ref.pdb is ready ==="
echo ""
echo "Verify with:"
echo "  grep UNL ref.pdb | head"
echo "  grep UNL pipeline_results_gpu_gnina/gnina_redock/complexes/model_0/pose_0000_redocked.pdb | head"
