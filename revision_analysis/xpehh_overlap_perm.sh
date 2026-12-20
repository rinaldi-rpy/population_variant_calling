#!/usr/bin/env bash
# Uji permutasi overlap XP-EHH vs F_ST top (sama dengan step 13 di run_revision.sh versi terbaru).
# Pakai: bash xpehh_overlap_perm.sh /path/to/project/revision_out_main [SEED]
set -euo pipefail
O=${1:?folder output}; SEED=${2:-2026}; D=$O/13_xpehh
{ echo -e "group\tobserved\tnull_mean\tnull_95pct\tp_perm\tfold"
  for P in STM PTM; do
    obs=$(bedtools intersect -u -a "$D/xpehh_regions_$P.bed" -b "$O/07_fst/fst_top_regions.bed" | wc -l)
    for i in $(seq 1 1000); do
      bedtools shuffle -i "$D/xpehh_regions_$P.bed" -g "$O/00_setup/autosomes.genome" -chrom -seed $((SEED + i)) |
        bedtools intersect -u -a - -b "$O/07_fst/fst_top_regions.bed" | wc -l
    done | sort -n | awk -v P="$P" -v o="$obs" '{v[NR]=$1; s+=$1; if($1>=o) k++}
      END{m=s/NR; printf "%s\t%d\t%.1f\t%d\t%.4f\t%.2f\n", P, o, m, v[int(NR*0.95)], (k+1)/(NR+1), o/m}'
  done; } > "$D/xpehh_fst_overlap_perm.tsv"
cat "$D/xpehh_fst_overlap_perm.tsv"
