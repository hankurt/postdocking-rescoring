#!/bin/bash
# Robust script to calculate binding site RMSD and ligand RMSD
# For AutoDock-GPU rescoring pipeline (uses redock/model_X/pose_X/docking_rigid/1.0/complex_rec.pdb)
#
# Strategy:
#   - Reads complex_rec.pdb from redock directory
#   - ATOM lines (protein) should be consistent
#   - Ligand (AP5/ADP/AMP) lines can vary due to fragmentation
#   - We determine the most common ATOM and ligand atom counts
#   - Only include poses matching expected count (or rescue clean multiples)
#   - This ensures VMD sees identical atom counts in every frame

PIPELINE_DIR="$(pwd)"
SOURCE_DIR="${PIPELINE_DIR}/redock_opt1"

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

# Auto-detect boxscale from first available pose
BOXSCALE=""
FIRST_MODEL="${MODEL_DIRS[0]}"
FIRST_POSE=$(find ${FIRST_MODEL} -maxdepth 1 -type d -name "pose_*" | sort -V | head -1)
if [ -d "${FIRST_POSE}/docking_rigid" ]; then
    BOXSCALE=$(ls "${FIRST_POSE}/docking_rigid/" | head -1)
fi

if [ -z "$BOXSCALE" ]; then
    echo "ERROR: Cannot detect boxscale from ${FIRST_POSE}/docking_rigid/"
    exit 1
fi

FILE_PATTERN="docking_rigid/${BOXSCALE}/complex_rec.pdb"
echo "File pattern: $FILE_PATTERN"
echo "Boxscale: $BOXSCALE"

cd "${PIPELINE_DIR}"

# =====================================================
# Pass 1: Survey all poses to find correct atom counts
# =====================================================
echo ""
echo "=== Pass 1: Surveying atom counts across all poses ==="

tmpfile=$(mktemp)

for model_dir in "${MODEL_DIRS[@]}"; do
    for pose_dir in $(find "${model_dir}" -maxdepth 1 -type d -name "pose_*" | sort -V); do
        pdb_file="${pose_dir}/${FILE_PATTERN}"
        if [ -f "$pdb_file" ]; then
            n_atom=$(grep -c "^ATOM" "$pdb_file")
            echo "$pdb_file $n_atom" >> "$tmpfile"
        fi
    done
done

total_files=$(wc -l < "$tmpfile")
echo "Total PDB files: $total_files"

# Find the mode (most common) atom count
echo ""
echo "--- ATOM count distribution ---"
awk '{print $2}' "$tmpfile" | sort -n | uniq -c | sort -rn | head -10
echo ""

expected_atoms=$(awk '{print $2}' "$tmpfile" | sort -n | uniq -c | sort -rn | head -1 | awk '{print $2}')
matching=$(awk -v ea="$expected_atoms" '$2==ea' "$tmpfile" | wc -l)
rescuable=$(awk -v ea="$expected_atoms" '$2 > ea && $2 % ea == 0' "$tmpfile" | wc -l)
corrupt=$(awk -v ea="$expected_atoms" '$2 != ea && ($2 % ea != 0 || $2 < ea)' "$tmpfile" | wc -l)

echo "Expected ATOM lines per frame: $expected_atoms"
echo "Poses matching exactly:        $matching / $total_files"
echo "Poses rescuable (duplicated):  $rescuable / $total_files"
echo "Poses truly corrupt:           $corrupt / $total_files"

# =====================================================
# Pass 2: Build concat.pdb with only complete poses
# =====================================================
echo ""
echo "=== Pass 2: Creating concatenated PDB (complete poses only) ==="
rm -f concat.pdb
rm -f skipped_files.log
rm -f rescued_files.log
count=0
skipped=0
rescued=0

while read pdb_file n_atom; do
    # Extract model and pose names from path
    # Path: .../redock/model_X/pose_XXXX/docking_rigid/1.0/complex_rec.pdb
    pose_path=$(dirname $(dirname $(dirname "$pdb_file")))
    model_name=$(basename $(dirname "$pose_path"))
    pose_name=$(basename "$pose_path")

    if [ "$n_atom" -eq "$expected_atoms" ]; then
        # Normal case: atom count matches exactly
        echo "MODEL     $count" >> concat.pdb
        grep "^ATOM" "$pdb_file" >> concat.pdb
        echo "ENDMDL" >> concat.pdb
        ((count++))

    elif [ "$n_atom" -gt "$expected_atoms" ] && [ "$((n_atom % expected_atoms))" -eq 0 ]; then
        # Bloated file: exact multiple of expected → upstream concat bug
        # Rescue by extracting only the first expected_atoms ATOM lines
        copies=$((n_atom / expected_atoms))
        echo "MODEL     $count" >> concat.pdb
        grep "^ATOM" "$pdb_file" | head -n "$expected_atoms" >> concat.pdb
        echo "ENDMDL" >> concat.pdb
        echo "${model_name}/${pose_name}: RESCUED (took first $expected_atoms of $n_atom ATOM lines, had $copies copies)" >> rescued_files.log
        ((count++))
        ((rescued++))

    else
        # Truly corrupt: not a clean multiple, skip entirely
        echo "${model_name}/${pose_name}: SKIPPED ATOM=$n_atom (expected $expected_atoms, not a clean multiple)" >> skipped_files.log
        ((skipped++))
    fi

done < "$tmpfile"

echo "END" >> concat.pdb
rm -f "$tmpfile"

echo "Frames added:    $count"
echo "Frames rescued:  $rescued (de-duplicated bloated files)"
echo "Frames skipped:  $skipped (truly corrupt, non-multiple atom count)"

if [ "$rescued" -gt 0 ]; then
    echo ""
    echo "Rescued files logged in: rescued_files.log"
    echo "First 20 rescued:"
    head -20 rescued_files.log
fi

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
echo "MODEL count:  $(grep -c '^MODEL' concat.pdb)"
if [ "$count" -gt 0 ]; then
    total_coord=$(grep -c '^ATOM' concat.pdb)
    atoms_per_frame=$((total_coord / count))
    echo "Atoms per frame: $atoms_per_frame (should be $expected_atoms)"
    if [ "$atoms_per_frame" -ne "$expected_atoms" ]; then
        echo "WARNING: Atom count mismatch! VMD will likely fail."
    else
        echo "OK: Atom count is consistent across all frames."
    fi
fi

# Warn about upstream bug
if [ "$rescued" -gt 0 ]; then
    echo ""
    echo "=== WARNING: Upstream concat bug detected ==="
    echo "  $rescued complex_rec.pdb files contained duplicate copies of the structure."
    echo "  This is caused by a script using >> instead of > when writing complex_rec.pdb."
    echo "  To find and fix it, run:"
    echo "    grep -rn 'complex_rec.pdb' /data/HomologyModeling_Project2/rescoring_postdocking/ --include='*.sh' | grep '>>'"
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
echo "  - Exact matches:  $((count - rescued))"
echo "  - Rescued frames: $rescued"
echo "Frames skipped:     $skipped (truly corrupt)"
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
[ -f "sorted_rmsd_lig.txt" ]     && echo "  Ligand RMSD:    rmsd_lig.txt / sorted_rmsd_lig.txt"
[ -f "sorted_rmsd_complex.txt" ] && echo "  Complex RMSD:   rmsd_complex.txt / sorted_rmsd_complex.txt"
[ -f "rescued_files.log" ]       && echo "  Rescued log:    rescued_files.log"
[ -f "skipped_files.log" ]       && echo "  Skipped log:    skipped_files.log"
echo ""
echo "=== All done! ==="

