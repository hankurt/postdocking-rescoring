#!/usr/bin/env python3
"""
fix_gnina_lig.py - Fix chain and resnum in obabel-generated PDB.

The ligand stays as UNL with generic atom names (P, O, C, N) to match
GNINA's docked output. This script only fixes chain ID and residue number,
and ensures all lines are HETATM with resname UNL.

Usage:
    python3 fix_gnina_lig.py <CHAIN> <RESNUM>

    CHAIN:   Chain ID (e.g., A)
    RESNUM:  Residue number (e.g., 215)

Input:   reference_gnina_lig.pdb  (from obabel conversion of GNINA --score_only SDF)
Output:  reference_gnina_lig_fixed.pdb (UNL, correct chain/resnum)
"""
import sys

if len(sys.argv) < 3:
    print("Usage: python3 fix_gnina_lig.py <CHAIN> <RESNUM>")
    sys.exit(1)

chain = sys.argv[1]       # e.g. A
resnum = int(sys.argv[2])  # e.g. 215

with open("reference_gnina_lig.pdb", "r") as f:
    lines = f.readlines()

out = []
for line in lines:
    if line.startswith("HETATM") or line.startswith("ATOM  "):
        # Ensure HETATM
        line = "HETATM" + line[6:]
        # Pad to at least 80 chars
        line = line.rstrip("\n").ljust(80) + "\n"
        # Set residue name to UNL (cols 17-19)
        line = line[:17] + "UNL" + line[20:]
        # Set chain (col 21)
        line = line[:21] + chain + line[22:]
        # Set resnum (cols 22-25, right-justified)
        line = line[:22] + f"{resnum:>4d}" + line[26:]
        out.append(line)

with open("reference_gnina_lig_fixed.pdb", "w") as f:
    for line in out:
        f.write(line)

print(f"Fixed ligand: resname=UNL, chain={chain}, resnum={resnum}")
print(f"  Wrote {len(out)} HETATM lines to reference_gnina_lig_fixed.pdb")
