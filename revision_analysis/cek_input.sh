#!/usr/bin/env bash
###############################################################################
# Cek cepat sebelum menjalankan pipeline: file input, software, nama kromosom, ID sampel.
# Pemakaian (di cluster):
#   cd /path/to/project
#   bash revision_analysis/cek_input.sh revision_analysis/config.sh
# Tidak mengubah file apa pun.
###############################################################################
CONFIG="${1:-$(dirname "$0")/config.sh}"
# shellcheck disable=SC1090
source "$CONFIG"
ok(){ printf "  [OK]   %s\n" "$*"; }; no(){ printf "  [--]   %s\n" "$*"; }; warn(){ printf "  [!!]   %s\n" "$*"; }

echo "== Isi folder data: $DATA_DIR"
ls -lh "$DATA_DIR" 2>/dev/null | grep -vE '^total' | head -60

echo; echo "== File input di config"
for v in MADURA_RAW_VCF BOSJAVA_VCF INDIA_VCF INDIA_VCF_PRELIFT LIFTOVER_REJECT STM_LIST PTM_LIST SEX_FILE BATCH_FILE GTF REF_FASTA REF_FASTA_OLD BEAGLE_JAR META_CSV QUALIMAP_DIR VEP_CACHE; do
  f="${!v}"
  if [[ -z "$f" ]]; then
    case $v in GTF) warn "GTF belum ada -> step 14-15 (anotasi gen, enrichment) tidak bisa jalan; unduh (lihat README)";;
               META_CSV) warn "META_CSV belum ditemukan -> gambar gaya paper memakai label dari sample_info (isi path meta_data.csv)";;
               QUALIMAP_DIR) no "QUALIMAP_DIR kosong -> mapping rate & duplikat (R1, R3-6) tidak dilaporkan";;
               VEP_CACHE) no "VEP_CACHE kosong -> anotasi VEP & pie dampak (Venn_VEP_impact) dilewati";;
               BEAGLE_JAR) no "BEAGLE_JAR belum ada -> step 13 (XP-EHH) dilewati";;
               *) no "$v (kosong)";; esac
  elif [[ -e "$f" ]]; then ok "$v = $f ($(du -h "$f" | cut -f1))"
  else
    case $v in SEX_FILE) no "SEX_FILE tidak ada: $f -> analisis jenis kelamin dilewati (opsional)";;
               *) warn "$v TIDAK ADA: $f";; esac
  fi
done
for v in MADURA_RAW_VCF BOSJAVA_VCF INDIA_VCF INDIA_VCF_PRELIFT; do
  f="${!v}"; [[ -f "$f" ]] || continue
  [[ -f "$f.tbi" || -f "$f.csi" ]] && ok "index ada: $(basename "$f")" || warn "belum ada index: $(basename "$f") -> bcftools index -t $f"
done
if [[ -n "$BAM_DIR" && -d "$BAM_DIR" ]]; then ok "BAM_DIR berisi $(ls "$BAM_DIR"/*"$BAM_SUFFIX" 2>/dev/null | wc -l) file *$BAM_SUFFIX"
else ok "tanpa BAM: step 01 memakai FORMAT/DP dari VCF Madura sebagai proxy coverage"; fi

echo; echo "== Software"
echo "  PATH aktif: ${PATH%%:*} ..."
for t in bcftools vcftools plink plink2 bedtools bgzip tabix samtools admixture java Rscript python3 "$VEP_BIN" vcffilter "$CURRENTNE_BIN"; do
  command -v "$t" >/dev/null 2>&1 && ok "$t: $(command -v "$t")" || no "$t tidak ditemukan"
done
if command -v Rscript >/dev/null 2>&1; then
  rf=$(mktemp)
  printf '%s\n' 'for (p in c("ggplot2","data.table","rehh","circlize","ggalluvial","ggrepel","clusterProfiler","org.Bt.eg.db")) {' \
    '  ok <- requireNamespace(p, quietly = TRUE)' \
    '  cat(sprintf("  [%s]   R paket %s %s\n", if (ok) "OK" else "--", p, if (ok) as.character(packageVersion(p)) else "(belum terpasang)"))' \
    '}' > "$rf"
  Rscript "$rf" 2>&1; rm -f "$rf"
fi
if command -v bcftools >/dev/null 2>&1; then
  bv=$(bcftools --version | head -1 | awk '{print $2}')
  if awk -v v="$bv" 'BEGIN{split(v,a,"."); exit !((a[1]+0)>1 || ((a[1]+0)==1 && (a[2]+0)>=15))}'; then ok "bcftools $bv"
  else warn "bcftools $bv TERLALU TUA (perlu >= 1.15). Pasang versi baru & isi EXTRA_PATH di config.sh (lihat README)"; fi
  bcftools plugin -l 2>/dev/null | grep -qE 'setGT' && ok "plugin bcftools +setGT/+fill-tags tersedia" || warn "plugin bcftools tidak terdeteksi (set BCFTOOLS_PLUGINS)"
fi

if command -v bedtools >/dev/null 2>&1; then
  bdv=$(bedtools --version | awk '{print $2}' | tr -d v)
  if awk -v v="$bdv" 'BEGIN{split(v,a,"."); exit !((a[1]+0)>2 || ((a[1]+0)==2 && (a[2]+0)>=27))}'; then ok "bedtools $bdv"
  else warn "bedtools $bdv lama (disarankan >= 2.27)"; fi
fi

if command -v bcftools >/dev/null 2>&1; then
  echo; echo "== Nama kromosom (harus 1..29 atau chr1..chr29, sama di semua VCF)"
  for v in MADURA_RAW_VCF BOSJAVA_VCF INDIA_VCF INDIA_VCF_PRELIFT; do
    f="${!v}"; [[ -f "$f" ]] || continue
    c=$( (bcftools view -h "$f" | grep '^##contig' | sed -E 's/.*ID=([^,>]+).*/\1/' | head -5 | paste -sd' ') 2>/dev/null)
    [[ -z "$c" ]] && c=$( (bcftools query -f '%CHROM\n' "$f" 2>/dev/null || true) | uniq | head -5 | paste -sd' ')
    echo "  $v: $c ..."
  done

  echo; echo "== Sampel"
  for v in MADURA_RAW_VCF BOSJAVA_VCF INDIA_VCF INDIA_VCF_PRELIFT; do
    f="${!v}"; [[ -f "$f" ]] && echo "  $v: $(bcftools query -l "$f" | wc -l) sampel"
  done
  if [[ -f "$MADURA_RAW_VCF" && -f "$STM_LIST" && -f "$PTM_LIST" ]]; then
    for L in "$STM_LIST" "$PTM_LIST"; do
      [[ -n "$(tail -c1 "$L")" ]] && no "$(basename "$L") tidak diakhiri baris baru (aman: pipeline membersihkannya otomatis)"
    done
    _S=$(mktemp); _P=$(mktemp)
    awk '{gsub(/\r/,""); gsub(/^[ \t]+|[ \t]+$/,"")} NF' "$STM_LIST" > "$_S"
    awk '{gsub(/\r/,""); gsub(/^[ \t]+|[ \t]+$/,"")} NF' "$PTM_LIST" > "$_P"
    STM_LIST=$_S; PTM_LIST=$_P
    bcftools query -l "$MADURA_RAW_VCF" | sort > /tmp/_vcf_ids.$$
    for L in STM_LIST PTM_LIST; do
      n=$(grep -c . "${!L}"); m=$(sort "${!L}" | comm -23 - /tmp/_vcf_ids.$$ | wc -l)
      [[ $m -eq 0 ]] && ok "$L: $n ID, semua ada di VCF Madura" || warn "$L: $m dari $n ID tidak ada di VCF Madura: $(sort "${!L}" | comm -23 - /tmp/_vcf_ids.$$ | paste -sd' ')"
    done
    d=$(cat "$STM_LIST" "$PTM_LIST" | sed '/^[[:space:]]*$/d' | sort | uniq -d | paste -sd' ')
    b=$(comm -12 <(sort -u "$STM_LIST") <(sort -u "$PTM_LIST") | paste -sd' ')
    [[ -n "$b" ]] && warn "ID ada di STM DAN PTM sekaligus: $b"
    [[ -n "$d" ]] && warn "ID DOBEL di daftar STM/PTM: $d"
    [[ -z "$b$d" ]] && ok "tidak ada ID dobel / ganda kelompok ($(cat "$STM_LIST" "$PTM_LIST" | sort -u | grep -c .) ID unik)"
    grep -q $'\r' "$STM_LIST" "$PTM_LIST" && warn "daftar sampel mengandung \\r (format Windows): sed -i 's/\\r$//' $STM_LIST $PTM_LIST"
    extra=$(cat "$STM_LIST" "$PTM_LIST" | sort -u | comm -13 - /tmp/_vcf_ids.$$ | paste -sd' ')
    [[ -n "$extra" ]] && no "Sampel di VCF Madura di luar daftar STM/PTM (tidak dianalisis; hanya ikut QC kedalaman step 01): $extra"
    echo "  Anggota STM ($(grep -c . "$_S")): $(sed -E 's/_FKDN.*//' "$_S" | paste -sd' ')"
    echo "  Anggota PTM ($(grep -c . "$_P")): $(sed -E 's/_FKDN.*//' "$_P" | paste -sd' ')"
    rm -f /tmp/_vcf_ids.$$ "$_S" "$_P"
  fi
  if [[ -f "$SEX_FILE" ]]; then
    awk '$2!="M" && $2!="F"{b++} END{if(b) print "  [!!]   sex.txt: "b" baris bukan M/F"; else print "  [OK]   sex.txt format benar ("NR" baris)"}' "$SEX_FILE"
  fi
fi
if [[ -n "${META_CSV:-}" && -f "$META_CSV" ]]; then
  echo; echo "== meta_data.csv"
  head -1 "$META_CSV" | tr -d '\r' | grep -q 'ID' && head -1 "$META_CSV" | tr -d '\r' | grep -q 'Breed' && head -1 "$META_CSV" | tr -d '\r' | grep -q 'Bangsa' \
    && ok "kolom ID, Breed, Bangsa ada" || warn "header harus memuat ID, Breed, Bangsa: $(head -1 "$META_CSV")"
  if command -v bcftools >/dev/null 2>&1; then
    allids=$( { for f in "$MADURA_RAW_VCF" "$BOSJAVA_VCF" "$INDIA_VCF"; do [[ -f "$f" ]] && bcftools query -l "$f"; done; } | sort -u)
    inmeta=$(tail -n +2 "$META_CSV" | tr -d '\r' | cut -d, -f1 | sed 's/^"//; s/"$//' | sort -u)
    miss=$(comm -23 <(echo "$allids") <(echo "$inmeta") | grep -c . || true)
    [[ "$miss" -eq 0 ]] && ok "semua $(echo "$allids" | grep -c .) sampel VCF ada di meta_data.csv" || warn "$miss sampel VCF tidak ada di meta_data.csv: $(comm -23 <(echo "$allids") <(echo "$inmeta") | head -5 | paste -sd' ')"
  fi
fi

if command -v bcftools >/dev/null 2>&1 && [[ -f "$MADURA_RAW_VCF" ]]; then
  echo; echo "== Anotasi VEP di VCF Madura"
  if bcftools view -h "$MADURA_RAW_VCF" | grep -q '##INFO=<ID=CSQ'; then ok "INFO/CSQ ada -> dampak SNP dibaca langsung (VEP tidak perlu dijalankan ulang)"
  else no "INFO/CSQ tidak ada di $(basename "$MADURA_RAW_VCF") (normal: dampak diambil dari VEP atau VCF lama beranotasi)"; fi
  if [[ -n "${VEP_BIN:-}" && -x "${VEP_BIN:-/x}" ]]; then ok "program vep: $VEP_BIN"; else no "program vep tidak ditemukan (PATH maupun /cluster/apps/envs/*/bin)"; fi
  if [[ -n "${VEP_CACHE:-}" && -d "$VEP_CACHE/bos_taurus" ]]; then ok "cache VEP: $VEP_CACHE/bos_taurus ($(ls "$VEP_CACHE/bos_taurus" | paste -sd' '))"; else no "cache VEP tidak ditemukan"; fi
  nold=$(find "$DATA_DIR" -path "$DATA_DIR/${VEP_ANNOT_GLOB:-07_isec/*.snps.vep.vcf.gz}" 2>/dev/null | wc -l)
  if [[ "$nold" -gt 0 ]]; then ok "VCF lama beranotasi VEP: $nold file (cadangan bila program vep tidak ada)"; fi
fi
qs=$(find "$DATA_DIR" -maxdepth 1 -name "${QUALIMAP_SUMMARY_GLOB:-sample_quality_summary*.tsv}" 2>/dev/null | wc -l)
[[ "$qs" -gt 0 ]] && ok "ringkasan Qualimap: $qs file ($QUALIMAP_SUMMARY_GLOB)" || no "ringkasan Qualimap ($QUALIMAP_SUMMARY_GLOB) tidak ada di DATA_DIR"

echo; echo "== Ringkas: step yang akan dilewati bila input opsional tidak ada"
[[ -f "${GTF:-}" ]]         || echo "  - step 14-15 (anotasi gen, enrichment) dan Gambar 4"
[[ -f "${BEAGLE_JAR:-}" ]]  || echo "  - step 13 (XP-EHH) -> unduh beagle.jar"
if ! { [[ -x "${VEP_BIN:-/x}" && -d "${VEP_CACHE:-/x}" ]] || [[ "${nold:-0}" -gt 0 ]] || bcftools view -h "$MADURA_RAW_VCF" 2>/dev/null | grep -q '##INFO=<ID=CSQ'; }; then
  echo "  - anotasi VEP + Venn_VEP_impact (tidak ada INFO/CSQ, program vep, maupun VCF lama beranotasi)"
elif ! [[ -x "${VEP_BIN:-/x}" && -d "${VEP_CACHE:-/x}" ]]; then
  echo "  - (sebagian) VEP: hanya situs yang ada di VCF lama beranotasi yang mendapat dampak; cari program vep untuk anotasi penuh"
fi
[[ -d "${QUALIMAP_DIR:-/x}" || "$qs" -gt 0 ]] || echo "  - mapping rate & coverage dari Qualimap"
[[ -f "${LIFTOVER_REJECT:-}" ]] || echo "  - alasan varian yang ditolak liftover (isi LIFTOVER_REJECT)"
[[ -f "${REF_FASTA:-}" ]]   || echo "  - cek REF terhadap fasta ARS-UCD2.0 (isi REF_FASTA)"

echo; echo "Selesai. Perbaiki baris [!!] dulu, lalu jalankan: bash $CODE_DIR/run_revision.sh $CONFIG all"
