#!/usr/bin/env bash
# usage: create_qualimap_summary.sh <output.tsv> <genome_results.txt>...
set -euo pipefail

out=$1
shift

printf 'Sample\tMean coverage\tMapping rate\tMean mapping quality\n' > "$out"

for results in "$@"; do
    sample_name=$(basename "$(dirname "$results")")
    mean_map_qual=$(grep -m1 "mean mapping quality" "$results" | awk -F '=' '{gsub(/ /, "", $NF); print $NF}')
    coverage=$(grep -m1 "mean coverage" "$results" | awk -F '=' '{gsub(/ /, "", $NF); print $NF}')
    map_rate=$(grep -m1 "number of mapped reads" "$results" | awk -F '(' '{print $NF}' | grep -o '[0-9.%]\+')
    printf '%s\t%s\t%s\t%s\n' "$sample_name" "$coverage" "$map_rate" "$mean_map_qual" >> "$out"
done
