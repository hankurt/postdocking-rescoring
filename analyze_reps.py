#!/usr/bin/env python3
"""
Compute n_contacts and centroid_dist for each cluster representative PDB.

Usage:
    python analyze_reps.py <reps_dir> <output.tsv> <lig_resname> <bs_residues>

Arguments:
    reps_dir      Directory containing cluster_reps.cN.pdb files
    output.tsv    Output TSV path
    lig_resname   Ligand residue name (e.g., AP5, AMP, B4P)
    bs_residues   Comma-separated BS residue numbers (e.g., 9,10,11,31,36)

Example:
    python analyze_reps.py clusters_cpptraj rep_geometry.tsv AP5 9,10,11,12,13,14,15,31,36,53
"""
import sys
import re
import numpy as np
from pathlib import Path

CONTACT_CUTOFF = 4.0  # Å


def parse_pdb(pdb_file, lig_resname, bs_residues):
    """Return (lig_coords, bs_coords) as Nx3 arrays of heavy atoms only."""
    lig, bs = [], []
    with open(pdb_file) as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            atom_name = line[12:16].strip()
            # Skip hydrogens (H-prefix and digit-H-prefix like 1HO2)
            if atom_name.startswith('H') or (len(atom_name) > 1 and atom_name[0].isdigit() and atom_name[1] == 'H'):
                continue
            resname = line[17:20].strip()
            try:
                resnum = int(line[22:26])
            except ValueError:
                continue
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue

            if resname == lig_resname:
                lig.append([x, y, z])
            elif resnum in bs_residues:
                bs.append([x, y, z])
    return np.array(lig), np.array(bs)


def count_contacts(lig, bs, cutoff=CONTACT_CUTOFF):
    """Count ligand heavy atoms within cutoff of any BS heavy atom."""
    if len(lig) == 0 or len(bs) == 0:
        return 0
    diffs = lig[:, None, :] - bs[None, :, :]
    dists = np.sqrt(np.sum(diffs**2, axis=-1))
    return int(np.sum(np.any(dists < cutoff, axis=1)))


def centroid_dist(lig, bs):
    """Distance between ligand centroid and BS residue centroid."""
    if len(lig) == 0 or len(bs) == 0:
        return float('inf')
    return float(np.linalg.norm(lig.mean(axis=0) - bs.mean(axis=0)))


def main():
    if len(sys.argv) != 5:
        print(__doc__)
        sys.exit(1)

    reps_dir = Path(sys.argv[1])
    output = sys.argv[2]
    lig_resname = sys.argv[3]
    try:
        bs_residues = set(int(x) for x in sys.argv[4].split(','))
    except ValueError:
        print(f"Error: BS residues must be comma-separated integers, got: {sys.argv[4]}")
        sys.exit(1)

    rep_files = sorted(reps_dir.glob("cluster_reps.c*.pdb"))
    if not rep_files:
        print(f"Error: No cluster_reps.c*.pdb files found in {reps_dir}")
        sys.exit(1)

    print(f"Found {len(rep_files)} cluster representatives", file=sys.stderr)
    print(f"Ligand: {lig_resname}", file=sys.stderr)
    print(f"BS residues ({len(bs_residues)}): {sorted(bs_residues)}", file=sys.stderr)

    with open(output, 'w') as out:
        out.write("cluster_id\tn_lig_atoms\tn_bs_atoms\tn_contacts\tcentroid_dist\n")
        for pdb in rep_files:
            m = re.search(r'cluster_reps\.c(\d+)\.pdb$', pdb.name)
            if not m:
                continue
            cid = int(m.group(1))
            lig, bs = parse_pdb(pdb, lig_resname, bs_residues)
            nc = count_contacts(lig, bs)
            cd = centroid_dist(lig, bs)
            out.write(f"{cid}\t{len(lig)}\t{len(bs)}\t{nc}\t{cd:.2f}\n")

    print(f"Written {output}", file=sys.stderr)


if __name__ == "__main__":
    main()
