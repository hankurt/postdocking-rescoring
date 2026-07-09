#!/usr/bin/env python3
"""
Merge lig_rmsd, bs_rmsd, wholepro_rmsd, and optionally fnat + docking scores
into a single TSV.

Frame index mapping (from VMD concat PDB):
  frame 0-9     -> model_0/pose_0 to model_0/pose_9
  frame 10-19   -> model_1/pose_0 to model_1/pose_9
  ...
  frame 1290-1299 -> model_129/pose_0 to model_129/pose_9

Usage:
  python merge_rmsds.py <rmsd_lig.txt> <rmsd_BS.txt> <rmsd_wholepro.txt> \
      --fnat fnat_all.txt --docking-dir redock -o merged_rmsds.tsv
"""

import argparse
import glob
import os
import re
import sys


def read_rmsd_file(filepath):
    """Read a VMD RMSD file: 'frame_index rmsd_value' per line."""
    data = {}
    with open(filepath) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) == 2:
                frame = int(parts[0])
                rmsd = float(parts[1])
                data[frame] = rmsd
    return data


def frame_to_model_pose(frame):
    model = frame // 10
    pose = frame % 10
    return model, pose


def parse_dlg_score(dlg_path):
    """Extract Estimated Free Energy of Binding from a DLG file."""
    with open(dlg_path) as f:
        for line in f:
            if "Estimated Free Energy of Binding" in line:
                match = re.search(r"=\s+([-+]?\d+\.\d+)\s+kcal/mol", line)
                if match:
                    return float(match.group(1))
    return float("nan")


def read_docking_scores(docking_dir):
    scores = {}
    model_index_map = {}   # int index -> str name
    pattern = os.path.join(docking_dir, "model_*", "pose_*", "docking_rigid", "1.0", "rec.dlg")
    dlg_paths = sorted(glob.glob(pattern))
    
    # Collect unique model names in sorted order to assign stable integer indices
    model_names = sorted({
        [p for p in dlg.split(os.sep) if p.startswith("model_")][-1].split("_", 1)[1]
        for dlg in dlg_paths
    })
    model_index_map = {i: name for i, name in enumerate(model_names)}
    name_to_index  = {name: i for i, name in enumerate(model_names)}

    for dlg_path in dlg_paths:
        parts = dlg_path.split(os.sep)
        model_name = [p for p in parts if p.startswith("model_")][-1].split("_", 1)[1]
        pose_str   = [p for p in parts if p.startswith("pose_")][-1]
        model_idx  = name_to_index[model_name]
        pose       = int(pose_str.split("_")[1])
        scores[(model_idx, pose)] = parse_dlg_score(dlg_path)

    if scores:
        print(f"Parsed docking scores for {len(scores)} model/pose pairs", file=sys.stderr)
    return scores, model_index_map


def main():
    parser = argparse.ArgumentParser(description="Merge RMSD files into one TSV")
    parser.add_argument("lig_rmsd", help="Path to rmsd_lig.txt")
    parser.add_argument("bs_rmsd", help="Path to rmsd_BS.txt")
    parser.add_argument("wholepro_rmsd", help="Path to rmsd_wholepro.txt")
    parser.add_argument("--fnat", default=None, help="Path to fnat_all.txt (optional)")
    parser.add_argument("--docking-dir", default=None,
                        help="Path to redock/ directory containing DLG files (optional)")
    parser.add_argument("-o", "--output", default="merged_rmsds.tsv", help="Output TSV file")
    parser.add_argument(
        "--sort-by",
        choices=["lig_rmsd", "bs_rmsd", "wholepro_rmsd", "fnat", "docking_score", "model"],
        default="lig_rmsd",
        help="Column to sort by (default: lig_rmsd)",
    )
    args = parser.parse_args()

    # Read all files
    lig = read_rmsd_file(args.lig_rmsd)
    bs = read_rmsd_file(args.bs_rmsd)
    wp = read_rmsd_file(args.wholepro_rmsd)

    fnat_data = {}
    if args.fnat:
        fnat_data = read_rmsd_file(args.fnat)

    docking_scores = {}
    model_index_map = {}
    if args.docking_dir:
        docking_scores, model_index_map = read_docking_scores(args.docking_dir)

    has_fnat = bool(fnat_data)
    has_docking = bool(docking_scores)

    print(f"Frames found: lig={len(lig)}, bs={len(bs)}, wholepro={len(wp)}", file=sys.stderr, end="")
    if has_fnat:
        print(f", fnat={len(fnat_data)}", file=sys.stderr, end="")
    if has_docking:
        print(f", docking={len(docking_scores)}", file=sys.stderr, end="")
    print(file=sys.stderr)

    # Sanity check
    all_frames = set(lig.keys()) | set(bs.keys()) | set(wp.keys())
    if fnat_data:
        all_frames |= set(fnat_data.keys())

    # Merge
    rows = []
    for frame in sorted(all_frames):
        model, pose = frame_to_model_pose(frame)
        label = f"model_{model}/pose_{pose}"
        row = {
        "model_pose": label,
        "model_name": model_index_map.get(model, "?"),
        "model": model,
        "pose": pose,
            "lig_rmsd": lig.get(frame, float("nan")),
            "bs_rmsd": bs.get(frame, float("nan")),
            "wholepro_rmsd": wp.get(frame, float("nan")),
        }
        if has_fnat:
            row["fnat"] = fnat_data.get(frame, float("nan"))
        if has_docking:
            row["docking_score"] = docking_scores.get((model, pose), float("nan"))
        rows.append(row)

    # Compute docking score rank (1 = most negative = best)
    if has_docking:
        ranked = sorted(rows, key=lambda r: r["docking_score"])
        for rank, r in enumerate(ranked, 1):
            r["docking_rank"] = rank

    # Sort by user-chosen column
    sort_key = args.sort_by if args.sort_by != "model" else "model"
    reverse = args.sort_by == "fnat"
    rows.sort(key=lambda r: (r[sort_key], r.get("pose", 0)), reverse=reverse)

    # Write
    with open(args.output, "w") as f:
        cols = ["model/pose"]
        if has_fnat:
            cols.append("fnat")
        cols.extend(["lig_rmsd", "bs_rmsd", "wholepro_rmsd"])
        if has_docking:
            cols.extend(["docking_score", "docking_rank"])
        f.write("\t".join(cols) + "\n")

        for r in rows:
            vals = [r["model_pose"]]
            if has_fnat:
                vals.append(f"{r['fnat']:.3f}")
            vals.extend([
                f"{r['lig_rmsd']:.4f}",
                f"{r['bs_rmsd']:.4f}",
                f"{r['wholepro_rmsd']:.4f}",
            ])
            if has_docking:
                vals.append(f"{r['docking_score']:.2f}")
                vals.append(str(r["docking_rank"]))
            f.write("\t".join(vals) + "\n")

    print(f"Written {len(rows)} rows to {args.output}", file=sys.stderr)
    print(f"Sorted by: {args.sort_by}", file=sys.stderr)


if __name__ == "__main__":
    main()
