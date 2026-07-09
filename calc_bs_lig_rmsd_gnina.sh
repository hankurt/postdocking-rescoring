#!/bin/bash
# Robust script to calculate binding site RMSD and ligand RMSD
# Adapted for gnina_redock/complexes/model_X/pose_XXXX_redocked.pdb structure
#
# Strategy:
#   - ATOM lines (protein) are always consistent across poses
#   - non-H HETATM lines (ligand) can vary if gnina produced partial placements
#   - We determine the most common (mode) non-H HETATM count and ONLY include
#     poses matching that count. Poses with incomplete ligands are skipped.
#   - This ensures VMD sees identical atom counts in every frame.

PIPELINE_DIR="$(pwd)"
SOURCE_DIR="${PIPELINE_DIR}/gnina_redock/complexes"

if [ ! -d "$SOURCE_DIR" ]; then
    echo "ERROR: Directory not found: $SOURCE_DIR"
    exit 1
fi

echo "=== Configuration ==="
echo "Source: $SOURCE_DIR"

# Get list of model directories (sorted numerically)
MODEL_DIRS=($(find ${SOURCE_DIR} -maxdepth 1 -type d -name "model_*" | sort -V))
NUM_MODELS=${#MODEL_DIRS[@]}

if [ "$NUM_MODELS" -eq 0 ]; then
    echo "ERROR: No model directories found in $SOURCE_DIR"
    exit 1
fi

echo "Found $NUM_MODELS model directories"
echo "First model: $(basename ${MODEL_DIRS[0]})"
echo "Last model: $(basename ${MODEL_DIRS[-1]})"

cd "${PIPELINE_DIR}"

# =====================================================
# Pass 1: Survey all poses to find the correct ligand heavy atom count
# =====================================================
echo ""
echo "=== Pass 1: Surveying ligand heavy atom counts across all poses ==="

tmpfile=$(mktemp)

for model_dir in "${MODEL_DIRS[@]}"; do
    for pdb_file in $(find "${model_dir}" -maxdepth 1 -name "pose_*_redocked.pdb" | sort -V); do
        n_atom=$(grep -c "^ATOM" "$pdb_file")
        n_hetatm_noh=$(grep '^HETATM' "$pdb_file" | awk 'substr($0,77,2) != " H"' | wc -l)
        echo "$pdb_file $n_atom $n_hetatm_noh" >> "$tmpfile"
    done
done

total_files=$(wc -l < "$tmpfile")
echo "Total PDB files: $total_files"

# Find the mode (most common) HETATM non-H count
echo ""
echo "--- Ligand heavy atom count distribution ---"
awk '{print $3}' "$tmpfile" | sort -n | uniq -c | sort -rn | head -10
echo ""

expected_hetatm=$(awk '{print $3}' "$tmpfile" | sort -n | uniq -c | sort -rn | head -1 | awk '{print $2}')
expected_atom=$(awk '{print $2}' "$tmpfile" | sort -n | uniq -c | sort -rn | head -1 | awk '{print $2}')
expected_total=$((expected_atom + expected_hetatm))

matching=$(awk -v ea="$expected_atom" -v eh="$expected_hetatm" '$2==ea && $3==eh' "$tmpfile" | wc -l)

echo "Expected ATOM lines:          $expected_atom"
echo "Expected non-H HETATM lines:  $expected_hetatm"
echo "Expected total per frame:     $expected_total"
echo "Poses matching:               $matching / $total_files"

# =====================================================
# Pass 2: Build concat.pdb with only complete-ligand poses
# =====================================================
echo ""
echo "=== Pass 2: Creating concatenated PDB (complete ligand poses only) ==="
rm -f concat.pdb
rm -f skipped_files.log
count=0
skipped=0

while read pdb_file n_atom n_hetatm_noh; do
    model_name=$(basename $(dirname "$pdb_file"))
    pose_name=$(basename "$pdb_file" .pdb)

    if [ "$n_atom" -eq "$expected_atom" ] && [ "$n_hetatm_noh" -eq "$expected_hetatm" ]; then
        echo "MODEL     $count" >> concat.pdb
        awk '(/^ATOM/) || (/^HETATM/ && substr($0,77,2) != " H")' "$pdb_file" >> concat.pdb
        echo "ENDMDL" >> concat.pdb
        ((count++))
    else
        echo "${model_name}/${pose_name}: ATOM=$n_atom HETATM_noH=$n_hetatm_noh (expected $expected_atom / $expected_hetatm)" >> skipped_files.log
        ((skipped++))
    fi
done < "$tmpfile"

echo "END" >> concat.pdb
rm -f "$tmpfile"

echo "Frames added: $count"
echo "Frames skipped: $skipped (incomplete ligand)"

if [ "$skipped" -gt 0 ]; then
    echo ""
    echo "Skipped files logged in: skipped_files.log"
    echo "First 20 skipped:"
    head -20 skipped_files.log
fi

# Sanity check
echo ""
echo "=== Sanity check on concat.pdb ==="
echo "ATOM lines:   $(grep -c '^ATOM' concat.pdb)"
echo "HETATM lines: $(grep -c '^HETATM' concat.pdb)"
echo "MODEL count:  $(grep -c '^MODEL' concat.pdb)"
if [ "$count" -gt 0 ]; then
    total_coord=$(($(grep -c '^ATOM' concat.pdb) + $(grep -c '^HETATM' concat.pdb)))
    echo "Atoms per frame: $((total_coord / count)) (should be $expected_total)"
fi

# =====================================================
# STEP 1: Binding Site RMSD
# =====================================================
echo ""
echo "=========================================="
echo "=== [1/2] Calculating BS RMSD with VMD ==="
echo "=========================================="

if [ ! -f "calc_RMSD_BS.tcl" ]; then
    echo "WARNING: calc_RMSD_BS.tcl not found, skipping BS RMSD"
else
    vmd -dispdev text -e calc_RMSD_BS.tcl
    sort -nk2 rmsd_BS.txt > sorted_rmsd_BS.txt
    sort -nk2 rmsd_wholepro.txt > sorted_rmsd_wholepro.txt
    echo "BS RMSD calculation complete."
fi

# =====================================================
# STEP 2: Ligand RMSD
# =====================================================
echo ""
echo "=============================================="
echo "=== [2/2] Calculating Ligand RMSD with VMD ==="
echo "=============================================="

if [ ! -f "calc_RMSD_lig-complex.tcl" ]; then
    echo "WARNING: calc_RMSD_lig-complex.tcl not found, skipping Ligand RMSD"
else
    vmd -dispdev text -e calc_RMSD_lig-complex.tcl
    if [ -f "rmsd_lig.txt" ]; then
        sort -nk2 rmsd_lig.txt > sorted_rmsd_lig.txt
    fi
    if [ -f "rmsd_complex.txt" ]; then
        sort -nk2 rmsd_complex.txt > sorted_rmsd_complex.txt
    fi
    echo "Ligand RMSD calculation complete."
fi

# =====================================================
# COMBINED RESULTS SUMMARY
# =====================================================
echo ""
echo "=========================================="
echo "=== COMBINED RESULTS SUMMARY ==="
echo "=========================================="
echo ""
echo "Total frames processed: $count"
echo "Frames skipped: $skipped (incomplete ligand)"
echo ""

if [ -f "sorted_rmsd_BS.txt" ]; then
    echo "--- Top 10 Best Binding Site RMSD ---"
    head -10 sorted_rmsd_BS.txt
    echo "Total BS entries: $(wc -l < rmsd_BS.txt)"
    echo ""
fi

if [ -f "sorted_rmsd_wholepro.txt" ]; then
    echo "--- Top 10 Best Whole Protein RMSD ---"
    head -10 sorted_rmsd_wholepro.txt
    echo ""
fi

if [ -f "sorted_rmsd_lig.txt" ]; then
    echo "--- Top 10 Best Ligand RMSD ---"
    head -10 sorted_rmsd_lig.txt
    echo "Total ligand entries: $(wc -l < rmsd_lig.txt)"
    echo ""
fi

if [ -f "sorted_rmsd_complex.txt" ]; then
    echo "--- Top 10 Best Complex RMSD ---"
    head -10 sorted_rmsd_complex.txt
    echo ""
fi

echo "=== Output Files ==="
echo "  BS RMSD:        rmsd_BS.txt / sorted_rmsd_BS.txt"
echo "  Whole Protein:  rmsd_wholepro.txt / sorted_rmsd_wholepro.txt"
[ -f "sorted_rmsd_lig.txt" ] && echo "  Ligand RMSD:    rmsd_lig.txt / sorted_rmsd_lig.txt"
[ -f "sorted_rmsd_complex.txt" ] && echo "  Complex RMSD:   rmsd_complex.txt / sorted_rmsd_complex.txt"
echo ""
echo "=== All done! ==="