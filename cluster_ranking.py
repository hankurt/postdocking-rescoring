#!/usr/bin/env python3
"""
Post-process cpptraj clustering: rank clusters by average of top-3 docking scores.

Usage:
  python cluster_ranking.py cnumvtime.dat merged_all.tsv -o cluster_ranks.tsv
"""

import argparse
import math
import sys
from collections import defaultdict


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("cnumvtime", help="cpptraj cnumvtime.dat")
    parser.add_argument("merged_tsv", help="merged_all.tsv with docking_score and lig_rmsd")
    parser.add_argument("-o", "--output", default="cluster_ranks.tsv")
    parser.add_argument("--top-n", type=int, default=3, help="Average top N scores per cluster (default: 3)")
    args = parser.parse_args()

    # Read cluster assignments (cpptraj is 1-based frames)
    frame_to_cluster = {}
    with open(args.cnumvtime) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split()
            frame_1based = int(parts[0])
            cluster_id = int(parts[1])
            frame_0based = frame_1based - 1
            frame_to_cluster[frame_0based] = cluster_id

    # Read merged TSV for docking scores and RMSDs
    scores = {}
    with open(args.merged_tsv) as f:
        header = f.readline().strip().split("\t")
        for line in f:
            parts = line.strip().split("\t")
            row = dict(zip(header, parts))
            mp = row["model/pose"]
            model = int(mp.split("/")[0].split("_")[1])
            pose = int(mp.split("/")[1].split("_")[1])
            scores[(model, pose)] = {
                "docking_score": float(row["docking_score"]),
                "lig_rmsd": float(row["lig_rmsd"]),
                "fnat": float(row.get("fnat", "nan")),
                "bs_rmsd": float(row.get("bs_rmsd", "nan")),
                "wholepro_rmsd": float(row.get("wholepro_rmsd", "nan")),
            }

    # Group by cluster
    clusters = defaultdict(list)
    for frame_0based, cluster_id in frame_to_cluster.items():
        model = frame_0based // 10
        pose = frame_0based % 10
        info = scores.get((model, pose), {})
        clusters[cluster_id].append({
            "model": model,
            "pose": pose,
            "frame": frame_0based,
            "docking_score": info.get("docking_score", float("nan")),
            "lig_rmsd": info.get("lig_rmsd", float("nan")),
            "fnat": info.get("fnat", float("nan")),
            "bs_rmsd": info.get("bs_rmsd", float("nan")),
            "wholepro_rmsd": info.get("wholepro_rmsd", float("nan")),
        })

    # For each cluster: top-N average score, best lig_rmsd, size
    cluster_stats = []
    for cid, members in clusters.items():
        valid_scores = sorted([m["docking_score"] for m in members if not math.isnan(m["docking_score"])])
        top_n = valid_scores[:args.top_n]
        avg_score = sum(top_n) / len(top_n) if top_n else float("nan")

        best_rmsd_member = min(members, key=lambda m: m["lig_rmsd"])

        cluster_stats.append({
            "cluster_id": cid,
            "size": len(members),
            "avg_top3_score": avg_score,
            "best_lig_rmsd": best_rmsd_member["lig_rmsd"],
            "best_bs_rmsd": best_rmsd_member["bs_rmsd"],
            "best_wholepro_rmsd": best_rmsd_member["wholepro_rmsd"],
            "best_lig_rmsd_pose": f"model_{best_rmsd_member['model']}/pose_{best_rmsd_member['pose']}",
            "best_fnat": max(m["fnat"] for m in members),
            "best_score": valid_scores[0] if valid_scores else float("nan"),
        })

    # Rank by avg_top3_score (ascending = most negative first)
    cluster_stats.sort(key=lambda c: c["avg_top3_score"])

    with open(args.output, "w") as f:
        f.write("rank\tcluster_id\tsize\tavg_top3_score\tbest_score\t"
                "best_lig_rmsd\tbest_bs_rmsd\tbest_wholepro_rmsd\t"
                "best_lig_rmsd_pose\tbest_fnat\n")
        for rank, c in enumerate(cluster_stats, 1):
            f.write(
                f"{rank}\t{c['cluster_id']}\t{c['size']}\t{c['avg_top3_score']:.2f}\t"
                f"{c['best_score']:.2f}\t{c['best_lig_rmsd']:.4f}\t{c['best_bs_rmsd']:.4f}\t"
                f"{c['best_wholepro_rmsd']:.4f}\t{c['best_lig_rmsd_pose']}\t"
                f"{c['best_fnat']:.3f}\n"
            )

    print(f"Written {len(cluster_stats)} cluster ranks to {args.output}", file=sys.stderr)

    # Quick summary
    print("\nTop 10 clusters:", file=sys.stderr)
    for rank, c in enumerate(cluster_stats[:10], 1):
        flag = " <-- GOOD" if c["best_lig_rmsd"] < 2.0 else ""
        print(
            f"  Rank {rank}: cluster {c['cluster_id']}, "
            f"size={c['size']}, avg_top3={c['avg_top3_score']:.2f}, "
            f"best_lig_rmsd={c['best_lig_rmsd']:.2f}, "
            f"best_bs_rmsd={c['best_bs_rmsd']:.2f}, "
            f"best_wholepro_rmsd={c['best_wholepro_rmsd']:.2f}, "
            f"best_fnat={c['best_fnat']:.3f}{flag}",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
