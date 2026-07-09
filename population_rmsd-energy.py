#!/usr/bin/env python3
"""
Analyze redock.tsv to calculate:
1. Percentage of samples with RMSD <= 2.54 (truncated to 2 decimals)
2. Rank of minimum RMSD when sorted by energy (Redock_Score)
"""

import sys
import math

def truncate_to_2_decimals(value):
    """Truncate (not round) to 2 decimal places"""
    return math.floor(value * 100) / 100

def analyze_redock(filepath):
    data = []
    skipped_na = 0
    
    # Read the file
    with open(filepath, 'r') as f:
        header = f.readline()  # Skip header
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 4:
                model = parts[0]
                pose = parts[1]
                
                # Handle NA values
                if parts[2] == 'NA' or parts[3] == 'NA':
                    skipped_na += 1
                    continue
                
                try:
                    energy = float(parts[2])
                    rmsd = float(parts[3])
                except ValueError:
                    skipped_na += 1
                    continue
                    
                data.append({
                    'model': model,
                    'pose': pose,
                    'energy': energy,
                    'rmsd': rmsd
                })
    
    # Sort by energy (lowest first)
    data.sort(key=lambda x: x['energy'])
    
    total = len(data)
    below_cutoff = 0
    min_rmsd = float('inf')
    min_rmsd_rank = 0
    min_rmsd_entry = None
    
    for rank, entry in enumerate(data, 1):
        # Truncate RMSD to 2 decimals
        rmsd_truncated = truncate_to_2_decimals(entry['rmsd'])
        
        # Count samples with RMSD <= 2.54
        if rmsd_truncated <= 2.54:
            below_cutoff += 1
        
        # Track minimum RMSD
        if entry['rmsd'] < min_rmsd:
            min_rmsd = entry['rmsd']
            min_rmsd_rank = rank
            min_rmsd_entry = entry
    
    # Print results
    print("=" * 50)
    print("RMSD Analysis (sorted by Redock_Score)")
    print("=" * 50)
    print()
    print(f"Total samples: {total}")
    if skipped_na > 0:
        print(f"Skipped (NA values): {skipped_na}")
    print(f"Samples with RMSD <= 2.54: {below_cutoff}")
    print(f"Percentage: {(below_cutoff/total)*100:.2f}%")
    print()
    print("=" * 50)
    print("Minimum RMSD Information")
    print("=" * 50)
    print(f"Min RMSD value: {min_rmsd:.5f}")
    print(f"Rank (by energy): {min_rmsd_rank}")
    print(f"Model: {min_rmsd_entry['model']}")
    print(f"Pose: {min_rmsd_entry['pose']}")
    print(f"Energy: {min_rmsd_entry['energy']}")
    print()
    
    # Show first few entries for verification
    print("=" * 50)
    print("Top 10 entries by energy (for verification)")
    print("=" * 50)
    print(f"{'Rank':<6}{'Model':<8}{'Pose':<12}{'Energy':<12}{'RMSD':<12}{'RMSD_trunc':<12}{'<=2.54?'}")
    print("-" * 70)
    for i, entry in enumerate(data[:10], 1):
        rmsd_trunc = truncate_to_2_decimals(entry['rmsd'])
        is_below = "Yes" if rmsd_trunc <= 2.54 else "No"
        print(f"{i:<6}{entry['model']:<8}{entry['pose']:<12}{entry['energy']:<12.2f}{entry['rmsd']:<12.5f}{rmsd_trunc:<12.2f}{is_below}")

if __name__ == "__main__":
    if len(sys.argv) > 1:
        filepath = sys.argv[1]
    else:
        filepath = "redock.tsv"
    
    analyze_redock(filepath)