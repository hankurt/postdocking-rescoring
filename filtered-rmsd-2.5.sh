{
echo "=== Filtered lines (RMSD < 2.55) ==="
awk 'NR>2 && $4 < 2.55' ranked_redock_rmsd.tsv | nl
echo "---"
echo "Total filtered lines: $(awk 'NR>2 && $4 < 2.55' ranked_redock_rmsd.tsv | wc -l)"
echo "Unique models: $(awk 'NR>2 && $4 < 2.55' ranked_redock_rmsd.tsv | awk '{print $1}' | sort -u | wc -l)"
echo "---"
echo "Unique model names (sorted numerically):"
awk 'NR>2 && $4 < 2.55' ranked_redock_rmsd.tsv | awk '{print $1}' | sort -un
} | tee filtered_rmsd.txt
