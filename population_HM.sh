#!/bin/bash
#calculate population of Homology Models
#bs_rmsd< 2.55
#wholepro_rmsd < 2.55
#wholepro_rmsd < 2.04

awk -F'\t' 'NR>1 {
    split($1, a, "/")
    model = a[1]
    bs = $4
    wp = $5
    # keep min per model
    if (!(model in bs_min) || bs < bs_min[model]) bs_min[model] = bs
    if (!(model in wp_min) || wp < wp_min[model]) wp_min[model] = wp
}
END {
    n = 0
    c1 = c2 = c3 = 0
    for (m in bs_min) {
        n++
        if (bs_min[m] < 2.55) c1++
        if (wp_min[m] < 2.55) c2++
        if (wp_min[m] < 2.04) c3++
    }
    printf "Total unique models: %d\n\n", n
    printf "bs_rmsd       < 2.55 : %3d / %3d  (%.1f%%)\n", c1, n, 100*c1/n
    printf "wholepro_rmsd < 2.55 : %3d / %3d  (%.1f%%)\n", c2, n, 100*c2/n
    printf "wholepro_rmsd < 2.04 : %3d / %3d  (%.1f%%)\n", c3, n, 100*c3/n
}' merged_all.tsv