#!/usr/bin/env bash
###############################################################################
# EVALUASI LIFTOVER Bos indicus: ARS-UCD1.2 (allchr.beagle.AAI.vcf.gz) -> ARS-UCD2.0
#
# Pemakaian:
#   bash liftover_eval.sh -p allchr.beagle.AAI.vcf.gz -l liftover.vcf.gz [-r reject.vcf.gz] \
#        [-f ARS-UCD2.0.fa] [-o ARS-UCD1.2.fa] [-m madura.vcf.gz] [-b bosjava.vcf.gz] [-d outdir] [-t threads]
#
#   -p  VCF indicine asli (ARS-UCD1.2)                 [wajib]
#   -l  VCF hasil Picard LiftoverVcf (ARS-UCD2.0)      [wajib]
#   -r  file REJECT dari Picard (REJECT=...)           [disarankan: alasan penolakan]
#   -f  fasta ARS-UCD2.0 (+ .fai)                      [disarankan: cek REF setelah liftover]
#   -o  fasta ARS-UCD1.2 (+ .fai)                      [opsional: cek REF sebelum liftover]
#   -m  VCF Madura (ARS-UCD2.0)                        [opsional: konkordansi alel di situs bersama]
#   -b  VCF Bos javanicus (ARS-UCD2.0)                 [opsional]
#
# Kebutuhan: python3, coreutils (sort, join). Tidak perlu bcftools.
###############################################################################
set -euo pipefail
SD="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; PY="python3 $SD/liftover_eval.py"
PRE=""; POST=""; REJ=""; FA2=""; FA1=""; MAD=""; BJ=""; OUT="liftover_eval_out"; T=4
while getopts "p:l:r:f:o:m:b:d:t:" opt; do
  case $opt in p) PRE=$OPTARG;; l) POST=$OPTARG;; r) REJ=$OPTARG;; f) FA2=$OPTARG;; o) FA1=$OPTARG;;
               m) MAD=$OPTARG;; b) BJ=$OPTARG;; d) OUT=$OPTARG;; t) T=$OPTARG;; *) exit 1;; esac
done
[[ -f "$PRE" && -f "$POST" ]] || { sed -n '2,20p' "$0"; exit 1; }
mkdir -p "$OUT/tmp"; export LC_ALL=C
SORT="sort -S 4G --parallel=$T -T $OUT/tmp"
tbl(){ if command -v column >/dev/null 2>&1; then column -t -s$'\t' "$1"; else cat "$1"; fi; }
log(){ echo "[$(date '+%T')] $*" >&2; }

# Picard mempertahankan kolom ID; jika ID kosong, pakai OriginalContig/OriginalStart
KEYMODE=id
HEADSAMPLE="$( (zcat -f "$POST" 2>/dev/null || true) | head -20000 )"
NID=$(printf '%s\n' "$HEADSAMPLE" | awk -F'\t' '!/^#/ && $3!="."{n++} END{print n+0}')
if [[ "$NID" -eq 0 ]]; then
  KEYMODE=original
  [[ "$HEADSAMPLE" == *OriginalStart* ]] || { echo "ID kosong dan tidak ada OriginalStart; jalankan ulang Picard dengan WRITE_ORIGINAL_POSITION=true" >&2; exit 1; }
  log "ID kosong -> pencocokan pakai OriginalContig/OriginalStart"
fi

log "1/6 ekstraksi pre";  $PY extract "$PRE"  "$OUT/tmp/pre.raw.tsv"
if [[ $KEYMODE == original ]]; then   # key pre = chr_pos agar cocok
  awk 'BEGIN{FS=OFS="\t"} {$1=$2"_"$3; print}' "$OUT/tmp/pre.raw.tsv" > "$OUT/tmp/pre.k.tsv" && mv "$OUT/tmp/pre.k.tsv" "$OUT/tmp/pre.raw.tsv"
fi
log "2/6 ekstraksi post"; $PY extract "$POST" "$OUT/tmp/post.raw.tsv" --key "$KEYMODE"
$SORT -t$'\t' -k1,1 "$OUT/tmp/pre.raw.tsv"  > "$OUT/tmp/pre.sorted.tsv"
$SORT -t$'\t' -k1,1 "$OUT/tmp/post.raw.tsv" > "$OUT/tmp/post.sorted.tsv"

log "3/6 join pre-post"
join -t$'\t' -j1 "$OUT/tmp/pre.sorted.tsv" "$OUT/tmp/post.sorted.tsv" |
  $SORT -t$'\t' -k12,12 -k13,13n > "$OUT/tmp/joined.tsv"        # urut posisi post
join -t$'\t' -j1 -v1 "$OUT/tmp/pre.sorted.tsv" "$OUT/tmp/post.sorted.tsv" > "$OUT/tmp/pre_only.tsv"
DUPK=$(cut -f1 "$OUT/tmp/post.sorted.tsv" | uniq -d | wc -l)

REJT=""
if [[ -n "$REJ" && -f "$REJ" ]]; then
  $PY extract "$REJ" "$OUT/tmp/rej.tsv"; REJT="$OUT/tmp/rej.tsv"
fi

log "4/6 ringkasan"
$PY summary --pre "$OUT/tmp/pre.raw.tsv" --joined "$OUT/tmp/joined.tsv" --preonly "$OUT/tmp/pre_only.tsv" \
            ${REJT:+--rejected "$REJT"} --out "$OUT/liftover"
echo -e "keys_appearing_more_than_once_in_lifted_file\t$DUPK\tone old variant mapped to >1 new position" >> "$OUT/liftover_summary.tsv"

log "5/6 cek REF terhadap fasta"
[[ -n "$FA1" && -f "$FA1" ]] && $PY refcheck "$OUT/tmp/pre.raw.tsv"  "$FA1" "$OUT/refcheck_pre_ARS-UCD1.2.tsv"
if [[ -n "$FA2" && -f "$FA2" ]]; then
  $PY refcheck "$OUT/tmp/post.raw.tsv" "$FA2" "$OUT/refcheck_post_ARS-UCD2.0.tsv"
fi

log "6/6 konkordansi dengan dataset lain"
[[ -n "$MAD" && -f "$MAD" ]] && $PY overlap "$OUT/tmp/post.raw.tsv" "$MAD" "$OUT/overlap_with_Madura.tsv"
[[ -n "$BJ"  && -f "$BJ"  ]] && $PY overlap "$OUT/tmp/post.raw.tsv" "$BJ"  "$OUT/overlap_with_Bos_javanicus.tsv"

# laporan
{
  echo "# Evaluasi liftover ARS-UCD1.2 -> ARS-UCD2.0 ($(date '+%F'))"
  echo; echo "Pre: \`$PRE\`  |  Post: \`$POST\`  |  Reject: \`${REJ:--}\`"
  for f in liftover_summary liftover_per_chrom liftover_by_maf refcheck_pre_ARS-UCD1.2 refcheck_post_ARS-UCD2.0 overlap_with_Madura overlap_with_Bos_javanicus; do
    [[ -s "$OUT/$f.tsv" ]] || continue
    echo; echo "## $f"; echo; echo '```'; tbl "$OUT/$f.tsv"; echo '```'
  done
} > "$OUT/LIFTOVER_REPORT.md"
[[ "${KEEP_TMP:-0}" == 1 ]] || rm -rf "$OUT/tmp"
log "selesai -> $OUT/LIFTOVER_REPORT.md"
