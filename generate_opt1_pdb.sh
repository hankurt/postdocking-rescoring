#!/bin/bash
#==============================================================================
# generate_opt1_pdb.sh
#
# Generates com_opt1.pdb from existing opt1.rst7 files
# Run this BEFORE using full_pipeline_gpu_opt1.sh with --only-redock
#
# Usage: ./generate_opt1_pdb.sh <amber_results_dir>
# Example: ./generate_opt1_pdb.sh pipeline_results_gpu/amber
#==============================================================================

AMBER_DIR="${1:-./pipeline_results_gpu/amber}"

if [[ ! -d "$AMBER_DIR" ]]; then
    echo "Error: Directory not found: $AMBER_DIR"
    echo "Usage: $0 <amber_results_dir>"
    exit 1
fi

# Source AMBER
module load amber24 2>/dev/null || true
for AMBER_PATH in "/usr/local/amber24/amber.sh" "/usr/local/amber22/amber.sh" \
                  "/usr/local/amber20/amber.sh" "$AMBERHOME/amber.sh"; do
    if [[ -f "$AMBER_PATH" ]]; then
        source "$AMBER_PATH"
        echo "Loaded AMBER from: $AMBER_PATH"
        break
    fi
done

echo "Processing: $AMBER_DIR"
echo ""

TOTAL=0
SUCCESS=0
SKIP=0

for MODEL_DIR in "$AMBER_DIR"/model_*; do
    [[ ! -d "$MODEL_DIR" ]] && continue
    MODEL=$(basename "$MODEL_DIR")
    
    for POSE_DIR in "$MODEL_DIR"/pose_*; do
        [[ ! -d "$POSE_DIR" ]] && continue
        POSE=$(basename "$POSE_DIR")
        TOTAL=$((TOTAL + 1))
        
        RST7="$POSE_DIR/opt1.rst7"
        PRMTOP="$POSE_DIR/complex.prmtop"
        OUTPUT="$POSE_DIR/com_opt1.pdb"
        
        # Skip if already exists
        if [[ -f "$OUTPUT" ]]; then
            SKIP=$((SKIP + 1))
            continue
        fi
        
        if [[ ! -f "$RST7" ]] || [[ ! -f "$PRMTOP" ]]; then
            echo "  Missing files for $MODEL/$POSE"
            continue
        fi
        
        # Generate PDB
        ambpdb -p "$PRMTOP" -c "$RST7" > "$OUTPUT" 2>/dev/null
        
        if [[ -f "$OUTPUT" ]] && [[ -s "$OUTPUT" ]]; then
            SUCCESS=$((SUCCESS + 1))
        else
            echo "  Failed: $MODEL/$POSE"
            rm -f "$OUTPUT"
        fi
    done
done

echo ""
echo "======================================"
echo "Summary:"
echo "  Total poses:     $TOTAL"
echo "  Already existed: $SKIP"
echo "  Generated:       $SUCCESS"
echo "  Failed:          $((TOTAL - SKIP - SUCCESS))"
echo "======================================"
