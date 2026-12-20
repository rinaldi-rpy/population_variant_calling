#!/usr/bin/env bash
###############################################################################
# REVISION ANALYSIS PIPELINE - VETWORLD-2026-09-459
# Genomic differentiation of Sonok-type (STM) and production-type (PTM) Madura cattle
#
# Usage:
#   bash run_revision.sh config.sh all          # all steps in order
#   bash run_revision.sh config.sh 02 05 07     # selected steps
#   bash run_revision.sh config.sh list         # list the steps
#   FORCE=1 bash run_revision.sh config.sh 07   # rerun a finished step
#
# Step:
#   00 setup          software/file checks, sample_info, autosome lengths, software versions
#   01 bamqc          per-sample depth (Qualimap or FORMAT/DP), mapping rate, mapping quality
#   02 filter         stepwise SNP filtering with counts per step; HQ, MAF and LD-pruned datasets
#   03 harmonize      liftover evaluation of the B. indicus panel, shared-site merge, batch statistics
#   04 structure      PCA (variance from the GRM trace), ADMIXTURE K = 2-5 with replicates
#   05 kinship        KING kinship, related pairs, list of unrelated animals
#   06 diversity      Ho/He, F, nucleotide diversity, Tajima's D, LD decay and historical Ne (Sved)
#   07 fst            window F_ST, threshold, label permutation, jackknife, sex and unrelated subsets
#   08 daf            signed allele frequency difference, candidate SNPs, genotype support (DP/GQ)
#   09 private        group-specific SNPs (AC >= 2) and balanced downsampling of STM
#   10 roh            ROH without LD pruning, length classes, F_ROH, tests, parameter sensitivity
#   11 islands        ROH islands at several thresholds and overlap with F_ST regions (permutation)
#   12 loo            leave-one-out F_ST
#   13 xpehh          Beagle phasing and XP-EHH (rehh), overlap with F_ST regions (permutation)
#   14 annotate       gene annotation of regions (overlapping and nearest genes, distance), VEP
#   15 enrich         GO/KEGG enrichment (explicit background, BH-FDR)
#   16 report         summary of the numbers used in the manuscript
#   17 vcfqc          QC of every input, filtered and merged VCF (SNPs, Ts/Tv, QUAL, DP, missingness, MAF)
#   18 paperfigs      main figures from the revised data
#   19 paperbase      reproduction of the original-submission analysis (comparison only)
#   20 qcsummary      SNP quality summary from raw calls to each analysis dataset
#   21 sens           sensitivity analyses (genotype DP >= 8, coverage outliers, depth vs metrics)
#   22 bcfroh         ROH with bcftools roh as a comparison with PLINK
#   23 supp           collects supplementary tables and figures
#
# Comments and log messages inside the script are partly in Indonesian.
###############################################################################
set -euo pipefail
set -o errtrace
trap 'rc=$?; msg="[$(date "+%F %T")] ERROR: perintah gagal (exit $rc) di baris $LINENO: $BASH_COMMAND"; echo "$msg" >&2; [[ -n "${LOGDIR:-}" && -d "${LOGDIR:-}" ]] && echo "$msg" >> "$LOGDIR/pipeline.log"' ERR

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RDIR="${SCRIPT_DIR}/R"

CONFIG="${1:-}"
if [[ -z "$CONFIG" || ! -f "$CONFIG" ]]; then
  echo "Pemakaian: bash run_revision.sh config.sh [all|list|00 01 ...]" >&2; exit 1
fi
# shellcheck disable=SC1090
source "$CONFIG"
shift
STEPS=("$@"); [[ ${#STEPS[@]} -eq 0 ]] && STEPS=(all)

mkdir -p "$OUTDIR"
OUTDIR="$(cd "$OUTDIR" && pwd)"
DONE="$OUTDIR/.done"; LOGDIR="$OUTDIR/logs"; TMP="$OUTDIR/tmp"
mkdir -p "$DONE" "$LOGDIR" "$TMP"

# ---------- dataset antar-step ----------
D02="$OUTDIR/02_filter"
MAD_HQ="$D02/madura.HQ.vcf.gz"        # SNP biallelic, QUAL/DP, GT-level, autosom, call rate (tanpa MAF)
MAD_MAF="$D02/madura.MAF.vcf.gz"      # MAD_HQ + MAF >= MAF_MIN
MAD_HQ_BED="$D02/madura.HQ"           # PLINK dari MAD_HQ (untuk ROH, diversitas)
MAD_MAF_BED="$D02/madura.MAF"         # PLINK dari MAD_MAF (untuk kekerabatan)
MAD_PRUNED="$D02/madura.MAF.pruned"   # LD-pruned (PCA Madura, ADMIXTURE Madura)
SINFO="$OUTDIR/00_setup/sample_info.tsv"
GENOME="$OUTDIR/00_setup/autosomes.genome"    # nama kromosom tanpa 'chr' + panjang
AUTO_LIST="$OUTDIR/00_setup/autosomes.txt"     # nama kromosom seperti di VCF
GENES_BED="$OUTDIR/00_setup/genes.bed"

# ---------- daftar sampel dibersihkan (CR Windows, spasi, baris kosong, baris terakhir tanpa newline) ----------
# Semua step memakai salinan bersih ini, jadi 'cat STM PTM' tidak pernah menggabungkan dua ID jadi satu baris.
mkdir -p "$OUTDIR/00_setup"
for _v in STM_LIST PTM_LIST; do
  _src="${!_v}"; _dst="$OUTDIR/00_setup/$(basename "$_src" .txt).clean.txt"
  [[ -f "$_src" ]] && awk '{gsub(/\r/,""); gsub(/^[ \t]+|[ \t]+$/,"")} NF' "$_src" > "$_dst" && printf -v "$_v" '%s' "$_dst"
done
unset _v _src _dst
# sampel yang dikeluarkan dari analisis (EXCLUDE_SAMPLES di config; awalan ID, mis. "HL21_03" -> HL21_03_FKDN...)
if [[ -n "${EXCLUDE_SAMPLES:-}" ]]; then
  for _v in STM_LIST PTM_LIST; do
    awk -v ex="$EXCLUDE_SAMPLES" 'BEGIN{n=split(ex,e," ")} {k=1; for(i=1;i<=n;i++) if($1==e[i] || index($1, e[i]"_")==1) k=0} k' "${!_v}" > "${!_v}.tmp"
    mv "${!_v}.tmp" "${!_v}"
  done
  printf '%s\n' $EXCLUDE_SAMPLES > "$OUTDIR/00_setup/excluded_samples.txt"
fi
unset _v

###############################################################################
# Fungsi bantu
###############################################################################
log()  { echo "[$(date '+%F %T')] $*" | tee -a "$LOGDIR/pipeline.log" >&2; }
die()  { log "ERROR: $*"; exit 1; }
have() { command -v "$1" >/dev/null 2>&1; }
need() { for t in "$@"; do have "$t" || die "software '$t' tidak ditemukan di PATH"; done; }
have column || column() { cat "${@: -1}"; }   # cadangan jika util 'column' tidak terpasang

nvar() { # jumlah record VCF (pakai index jika ada)
  local f=$1
  if [[ -f "$f.tbi" || -f "$f.csi" ]]; then bcftools index -n "$f"
  else bcftools view -H "$f" | wc -l; fi
}
idx()  { bcftools index -f -t --threads "$THREADS" "$1"; }

nochr() { sed -E 's/^chr//'; }  # samakan penamaan kromosom (1..29)

plink_from_vcf() { # $1 vcf  $2 prefix
  plink --vcf "$1" --double-id --allow-extra-chr --chr-set 29 \
        --set-missing-var-ids @:# --keep-allele-order --vcf-half-call m \
        --threads "$THREADS" --make-bed --out "$2" > "$2.plinklog" 2>&1
}

keepfile() { awk '{print $1"\t"$1}' "$1" > "$2"; }   # format FID IID untuk PLINK

# vcftools windowed F_ST: $1 vcf $2 pop1 $3 pop2 $4 out-prefix
fst_win() {
  vcftools --gzvcf "$1" --weir-fst-pop "$2" --weir-fst-pop "$3" \
           --fst-window-size "$FST_WIN" --fst-window-step "$FST_STEP" \
           --out "$4" > "$4.vcftools.log" 2>&1
}

# ambang top fraksi & maksimum dari kolom WEIGHTED_FST (window dengan N_VARIANTS >= minsnp)
fst_q() { # $1 windowed.weir.fst -> "q max nwin"
  awk -v m="$FST_MIN_SNP" 'NR>1 && $4>=m {print $5}' "$1" | sort -g |
  awk -v t="$TOP_FRAC" '{a[NR]=$1} END{ if(NR==0){print "NA NA 0"; exit}
       i=int(NR*(1-t)); if(i<1)i=1; print a[i], a[NR], NR }'
}

# set window top: "chr:start" untuk window >= ambang
fst_topset() { # $1 windowed  $2 threshold
  awk -v m="$FST_MIN_SNP" -v q="$2" 'NR>1 && $4>=m && $5>=q {print $1":"$2}' "$1"
}

shuffle_ids() { # $1 seed, stdin daftar -> stdout teracak (deterministik)
  awk -v s="$1" 'BEGIN{srand(s)} {a[NR]=$0} END{
     for(i=NR;i>1;i--){j=int(rand()*i)+1; t=a[i]; a[i]=a[j]; a[j]=t}
     for(i=1;i<=NR;i++) print a[i]}'
}

is_done() { [[ "$FORCE" != "1" && -f "$DONE/$1" ]]; }
mark()    { touch "$DONE/$1"; }

###############################################################################
# 00 SETUP
###############################################################################
step00() {
  local D="$OUTDIR/00_setup"; mkdir -p "$D"
  log "00 setup: cek software dan input"
  need bcftools vcftools plink bedtools bgzip tabix awk sort Rscript
  local bv; bv=$(bcftools --version | awk 'NR==1{print $2}')
  awk -v v="$bv" 'BEGIN{split(v,a,"."); exit !((a[1]+0)>1 || ((a[1]+0)==1 && (a[2]+0)>=15))}' \
    || die "bcftools $bv terlalu tua (perlu >= 1.15: tag F_MISSING, +setGT -t q). Pasang versi baru dan isi EXTRA_PATH di config.sh (lihat README)."
  log "  bcftools $bv"
  local bdv; bdv=$(bedtools --version | awk 'NR==1{gsub(/^v/,"",$2); print $2}')
  awk -v v="$bdv" 'BEGIN{split(v,a,"."); exit !((a[1]+0)>2 || ((a[1]+0)==2 && (a[2]+0)>=27))}' \
    || log "  PERINGATAN: bedtools $bdv lama; disarankan >= 2.27 (shuffle -noOverlapping, window)"
  for t in plink2 mosdepth samtools admixture java "$CURRENTNE_BIN"; do
    have "$t" && log "  ada: $t" || log "  (opsional, tidak ada): $t"
  done
  for f in "$MADURA_RAW_VCF" "$STM_LIST" "$PTM_LIST"; do [[ -f "$f" ]] || die "file tidak ada: $f"; done

  # versi software (untuk repo GitHub / Methods; R3-23)
  {
    echo "# dibuat $(date '+%F %T') di $(hostname)"
    for c in "bcftools --version" "vcftools --version" "plink --version" "plink2 --version" "bedtools --version" \
             "samtools --version" "mosdepth --version" "admixture --help" "java -version" "R --version" "python3 --version"; do
      t=${c%% *}; have "$t" || continue
      echo -e "$t\t$(timeout 20 $c 2>&1 | grep -m1 -iE 'v[0-9]|version|[0-9]+\.[0-9]+' || true)"
    done
    [[ -f "$BEAGLE_JAR" ]] && echo -e "beagle\t$(timeout 20 java -jar "$BEAGLE_JAR" 2>&1 | head -1 || true)"
    printf '%s\n' 'for (p in c("ggplot2","data.table","rehh","clusterProfiler","org.Bt.eg.db"))' \
      '  if (requireNamespace(p, quietly = TRUE)) cat("R:", p, "\t", as.character(packageVersion(p)), "\n", sep = "")' > "$TMP/rpk.R"
    Rscript "$TMP/rpk.R" 2>/dev/null || true
  } > "$D/software_versions.tsv"
  cp "$CONFIG" "$D/config_used.sh"
  [[ "$(basename "$CONFIG")" != config.sh && -f "$(dirname "$CONFIG")/config.sh" ]] && cp "$(dirname "$CONFIG")/config.sh" "$D/config_base_used.sh"
  echo -e "EXCLUDE_SAMPLES\t${EXCLUDE_SAMPLES:-none}\nn_STM\t$(wc -l < "$STM_LIST")\nn_PTM\t$(wc -l < "$PTM_LIST")" > "$D/samples_used.tsv"

  # cek ID sampel: CR (Windows), spasi, duplikat, dan sampel di dua kelompok sekaligus
  grep -q $'\r' "$STM_LIST" "$PTM_LIST" && die "STM/PTM list mengandung karakter Windows (\\r). Perbaiki: sed -i 's/\\r$//' $STM_LIST $PTM_LIST"
  local dup both
  dup=$(cat "$STM_LIST" "$PTM_LIST" | sed '/^[[:space:]]*$/d' | sort | uniq -d | paste -sd' ')
  both=$(comm -12 <(sort -u "$STM_LIST") <(sort -u "$PTM_LIST") | paste -sd' ')
  [[ -z "$both" ]] || die "ID ada di STM dan PTM sekaligus: $both"
  [[ -z "$dup"  ]] || die "ID dobel di daftar STM/PTM: $dup"
  bcftools query -l "$MADURA_RAW_VCF" > "$D/madura_vcf_samples.txt"
  cat "$STM_LIST" "$PTM_LIST" | sort > "$D/listed.txt"
  local miss; miss=$(comm -23 "$D/listed.txt" <(sort "$D/madura_vcf_samples.txt") | wc -l)
  [[ "$miss" -eq 0 ]] || die "$miss ID di STM/PTM list tidak ada di VCF Madura (lihat $D/listed.txt)"
  log "  STM=$(wc -l < "$STM_LIST")  PTM=$(wc -l < "$PTM_LIST")"

  # autosom & panjangnya dari header VCF
  bcftools view -h "$MADURA_RAW_VCF" | grep '^##contig' |
    sed -E 's/.*ID=([^,>]+).*length=([0-9]+).*/\1\t\2/' |
    awk -F'\t' '{c=$1; sub(/^chr/,"",c); if(c ~ /^[0-9]+$/ && c>=1 && c<=29) print $1"\t"$2}' > "$D/autosomes_vcfnames.tsv"
  [[ -s "$D/autosomes_vcfnames.tsv" ]] || die "panjang contig tidak ditemukan di header VCF"
  cut -f1 "$D/autosomes_vcfnames.tsv" > "$AUTO_LIST"
  nochr < "$D/autosomes_vcfnames.tsv" | sort -k1,1 > "$GENOME"
  awk '{s+=$2} END{print s}' "$GENOME" > "$D/autosome_length_bp.txt"
  log "  panjang autosom = $(cat "$D/autosome_length_bp.txt") bp"

  # sample_info: ID group source sex batch
  {
    echo -e "ID\tgroup\tsource\tsex\tbatch"
    awk '{print $1"\tSTM\tThis_study_WGS"}' "$STM_LIST"
    awk '{print $1"\tPTM\tThis_study_WGS"}' "$PTM_LIST"
    [[ -f "$BOSJAVA_VCF" ]] && bcftools query -l "$BOSJAVA_VCF" | awk '{print $1"\tBos_javanicus\tENA_PRJNA1243309"}'
    [[ -f "$INDIA_VCF" ]] && bcftools query -l "$INDIA_VCF" | awk '{print $1"\tBos_indicus\tGao2026_VCF"}'
  } | awk -F'\t' -v sx="$SEX_FILE" -v bt="$BATCH_FILE" 'BEGIN{OFS="\t"
        if(sx!="" && (getline l < sx) > 0){ do{split(l,a,/[ \t]+/); S[a[1]]=a[2]} while((getline l < sx)>0)}
        if(bt!="" && (getline l < bt) > 0){ do{split(l,a,/[ \t]+/); B[a[1]]=a[2]} while((getline l < bt)>0)} }
      NR==1{print; next}
      {s=($1 in S)?S[$1]:"NA"; b=($1 in B)?B[$1]:$3; print $1,$2,$3,s,b}' > "$SINFO"

  # gen dari GTF
  if [[ -f "$GTF" ]]; then
    zcat -f "$GTF" | awk -F'\t' '$3=="gene"{id=nm=bt="";
        if(match($9,/gene_id "[^"]+"/))      id=substr($9,RSTART+9, RLENGTH-10);
        if(match($9,/gene_name "[^"]+"/))    nm=substr($9,RSTART+11,RLENGTH-12);
        if(match($9,/gene_biotype "[^"]+"/)) bt=substr($9,RSTART+14,RLENGTH-15);
        if(nm=="") nm=id; print $1"\t"$4-1"\t"$5"\t"nm"\t"id"\t"bt}' |
      nochr | awk 'NR==FNR{a[$1];next} ($1 in a)' "$GENOME" - | sort -k1,1 -k2,2n > "$GENES_BED"
    log "  gen dari GTF: $(wc -l < "$GENES_BED")"
  else
    log "  PERINGATAN: GTF tidak ada, step 14-15 tidak bisa jalan"
  fi
}

###############################################################################
# 01 QC PER SAMPEL (BAM jika ada; selalu juga proxy dari FORMAT/DP VCF)
###############################################################################
qualimap_summary() { # $1 outdir. Mapping rate, duplikat, coverage dari Qualimap genome_results.txt (pipeline Snakemake)
  local D=$1
  [[ -n "${QUALIMAP_DIR:-}" && -d "$QUALIMAP_DIR" ]] || { log "  QUALIMAP_DIR kosong/tidak ada -> mapping rate & duplikat dilewati"; return 0; }
  echo -e "ID\tgroup\tqualimap_sample\ttotal_reads\tmapped_reads\tmapped_pct\tduplicated_reads\tdup_pct\tmean_coverage\tsd_coverage\tpct_ge1x\tpct_ge10x\tpct_ge20x" > "$D/per_sample_qualimap.tsv"
  local f s id grp
  while IFS= read -r f; do
    s=$(basename "$(dirname "$f")")
    id=$(awk -v s="$s" '$1==s || index($1, s"_")==1 || index(s, $1)==1 {print $1; exit}' "$STM_LIST" "$PTM_LIST")
    [[ -z "$id" ]] && id="$s"
    if grep -qx "$id" "$STM_LIST"; then grp=STM; elif grep -qx "$id" "$PTM_LIST"; then grp=PTM; else grp=other; fi
    awk -v id="$id" -v g="$grp" -v s="$s" '
      function val(l){ sub(/.*= */,"",l); return l }
      /number of reads =/          { v=val($0); gsub(/,/,"",v); rd=v }
      /number of mapped reads =/   { v=val($0); split(v,a," "); gsub(/,/,"",a[1]); mp=a[1]; q=a[2]; gsub(/[()%]/,"",q); mpp=q }
      /number of duplicated reads/ { v=val($0); split(v,a," "); gsub(/,/,"",a[1]); du=a[1] }
      /mean coverageData =/        { v=val($0); sub(/X.*/,"",v); gsub(/,/,"",v); mc=v }
      /std coverageData =/         { v=val($0); sub(/X.*/,"",v); gsub(/,/,"",v); sc=v }
      /coverageData >= 1X/         { v=$0; sub(/.*There is a /,"",v); sub(/%.*/,"",v); c1=v }
      /coverageData >= 10X/        { v=$0; sub(/.*There is a /,"",v); sub(/%.*/,"",v); c10=v }
      /coverageData >= 20X/        { v=$0; sub(/.*There is a /,"",v); sub(/%.*/,"",v); c20=v }
      END{ printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", id, g, s, rd, mp, mpp, (du==""?"NA":du),
             ((du!="" && rd>0)?sprintf("%.2f", du/rd*100):"NA"), mc, sc, (c1==""?"NA":c1), (c10==""?"NA":c10), (c20==""?"NA":c20) }' "$f" >> "$D/per_sample_qualimap.tsv"
  done < <(find "$QUALIMAP_DIR" -name genome_results.txt | sort)
  awk -F'\t' 'NR>1{n[$2]++; for(i=6;i<=13;i++) if($i!="NA" && $i!=""){s[$2,i]+=$i; c[$2,i]++}}
    END{print "group\tn\tmapped_pct\tduplicated_reads_mean\tdup_pct\tmean_coverage\tsd_coverage\tpct_ge1x\tpct_ge10x\tpct_ge20x";
        for(g in n){printf "%s\t%d",g,n[g]; for(i=6;i<=13;i++) printf "\t%s",(c[g,i]?sprintf("%.2f",s[g,i]/c[g,i]):"NA"); print ""}}' \
    "$D/per_sample_qualimap.tsv" > "$D/per_group_qualimap.tsv"
  log "  Qualimap: $(( $(wc -l < "$D/per_sample_qualimap.tsv") - 1 )) sampel"
  column -t -s$'\t' "$D/per_group_qualimap.tsv" | tee -a "$LOGDIR/pipeline.log" >&2
}

idkey_awk='function key(x,  p,r){ sub(/_FKDN.*/,"",x); x=toupper(x); if(match(x,/^[A-Z]+/)){p=substr(x,1,RLENGTH); r=substr(x,RLENGTH+1); sub(/^0+/,"",r); return p r}; return x }'
qualimap_from_summary() { # $1 outdir. Baca ringkasan Qualimap (TSV) dan cocokkan nama sampel ke ID VCF (HL015 -> HL15_FKDN...)
  local D=$1 files=()
  while IFS= read -r -d '' f; do files+=("$f"); done < <(find "$DATA_DIR" -maxdepth 1 -name "$QUALIMAP_SUMMARY_GLOB" -print0 2>/dev/null)
  [[ ${#files[@]} -gt 0 ]] || { log "  ringkasan Qualimap ($QUALIMAP_SUMMARY_GLOB) tidak ditemukan di DATA_DIR"; return 0; }
  { bcftools query -l "$MADURA_RAW_VCF"; [[ -f "$BOSJAVA_VCF" ]] && bcftools query -l "$BOSJAVA_VCF"; } > "$D/vcf_ids.txt"
  {
    echo -e "ID\tgroup\tqualimap_sample\tsource_file\tmean_coverage\tmapped_pct\tmean_mapping_quality"
    local f
    for f in "${files[@]}"; do
      tr -d '\r' < "$f" | awk -F'\t' -v src="$(basename "$f")" -v S="$STM_LIST" -v P="$PTM_LIST" -v B="$BOSJAVA_VCF" -v V="$D/vcf_ids.txt" "$idkey_awk"'
        BEGIN{ while((getline l < V)>0){ ids[key(l)]=l }
               while((getline l < S)>0) g[l]="STM"; while((getline l < P)>0) g[l]="PTM" }
        $1=="Sample" || NF<3 { next }
        { k=key($1); id=(k in ids)?ids[k]:$1
          grp=(id in g)?g[id]:((src ~ /bosjava|javanicus|banteng/)?"Bos_javanicus":"excluded_or_unmatched")
          c=$2; sub(/X$/,"",c); m=$3; sub(/%$/,"",m)
          printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n", id, grp, $1, src, c, m, $4 }'
    done
  } > "$D/per_sample_qualimap_summary.tsv"
  awk -F'\t' 'NR>1{n[$2]++; c[$2]+=$5; cc[$2]+=$5*$5; m[$2]+=$6; q[$2]+=$7; if(!($2 in mn)||$5<mn[$2]){mn[$2]=$5; mi[$2]=$1}; if(!($2 in mx)||$5>mx[$2]){mx[$2]=$5; ma[$2]=$1}}
    END{print "group\tn\tmean_coverage\tsd_coverage\tmin_coverage(ID)\tmax_coverage(ID)\tmapped_pct\tmean_mapping_quality";
        for(g in n){mu=c[g]/n[g]; v=(n[g]>1)?(cc[g]-n[g]*mu*mu)/(n[g]-1):0; if(v<0)v=0; sub(/_FKDN.*/,"",mi[g]); sub(/_FKDN.*/,"",ma[g])
          printf "%s\t%d\t%.2f\t%.2f\t%.2f (%s)\t%.2f (%s)\t%.2f\t%.2f\n", g, n[g], mu, sqrt(v), mn[g], mi[g], mx[g], ma[g], m[g]/n[g], q[g]/n[g]}}' \
    "$D/per_sample_qualimap_summary.tsv" | { IFS= read -r h; printf '%s\n' "$h"; sort; } > "$D/per_group_qualimap_summary.tsv"
  log "  ringkasan Qualimap: $(( $(wc -l < "$D/per_sample_qualimap_summary.tsv") - 1 )) sampel dari ${#files[@]} file"
  column -t -s$'\t' "$D/per_group_qualimap_summary.tsv" | tee -a "$LOGDIR/pipeline.log" >&2
  local um; um=$(awk -F'\t' 'NR>1 && $2=="excluded_or_unmatched"{printf "%s ", $3}' "$D/per_sample_qualimap_summary.tsv")
  [[ -n "$um" ]] && log "  sampel Qualimap di luar daftar STM/PTM atau tak cocok dengan VCF: $um"
  return 0
}
depth_best() { # $1 outdir. Tabel kedalaman per sampel: coverage Qualimap (BAM) bila ada, selain itu rata-rata FORMAT/DP (VCF)
  local D=$1 V="$1/per_sample_depth_from_VCF.tsv" Q="$1/per_sample_qualimap_summary.tsv"
  [[ -s "$V" ]] || return 0
  awk -F'\t' 'BEGIN{OFS="\t"} NR==FNR{ if(FNR>1) q[$1]=$5; next }
    FNR==1{ print $0, "mean_DP_VCF", "depth_source"; next }
    { v=$4; if(($1 in q) && q[$1]!=""){ $4=q[$1]; src="Qualimap" } else src="FORMAT/DP"; print $0, v, src }' \
    <( [[ -s "$Q" ]] && cat "$Q" || printf 'x\n' ) "$V" > "$D/per_sample_depth_best.tsv"
}

depth_from_vcf() { # $1 outdir. Kedalaman per sampel di situs SNP biallelic VCF Madura mentah
  local D=$1
  grep -q '##FORMAT=<ID=DP,' <(bcftools view -h "$MADURA_RAW_VCF") || { log "  FORMAT/DP tidak ada di VCF Madura; proxy coverage dilewati"; return 0; }
  # semua sampel di VCF (termasuk yang dikeluarkan dari analysis), agar alasan eksklusi bisa didokumentasikan
  local ord; ord=$(bcftools query -l "$MADURA_RAW_VCF" | paste -sd,)
  log "  menghitung kedalaman per sampel dari FORMAT/DP (satu kali baca VCF Madura)"
  bcftools view --threads "$THREADS" -v snps -m2 -M2 -s "$ord" "$MADURA_RAW_VCF" -Ou |
    bcftools query -f '[%DP\t]\n' |
    awk -F'\t' -v ids="$ord" -v stm="$(paste -sd, "$STM_LIST")" -v ptm="$(paste -sd, "$PTM_LIST")" '
      BEGIN{n=split(ids,id,","); m=split(stm,st,","); for(i=1;i<=m;i++) isS[st[i]]=1
            m=split(ptm,pt,","); for(i=1;i<=m;i++) isP[pt[i]]=1}
      { ns++
        for(i=1;i<=n;i++){ d=$i; if(d=="." || d==""){ mi[i]++; continue }
          d+=0; c[i]++; s[i]+=d; if(d>=1)g1[i]++; if(d>=10)g10[i]++; if(d>=20)g20[i]++
          b=(d>500)?500:int(d); h[i,b]++ } }
      END{ print "ID\tgroup\tSNP_sites\tmean_DP\tmedian_DP\tpct_sites_DP>=1\tpct_sites_DP>=4\tpct_sites_DP>=10\tpct_sites_DP>=20\tpct_DP_missing"
        for(i=1;i<=n;i++){ t=c[i]/2; cum=0; med="NA"; g4=0
          for(b=0;b<=500;b++){ cum+=h[i,b]; if(med=="NA" && cum>=t) med=b; if(b>=4) g4+=h[i,b] }
          printf "%s\t%s\t%d\t%.2f\t%s\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\n", id[i], (id[i] in isS)?"STM":((id[i] in isP)?"PTM":"excluded"), ns,
            (c[i]?s[i]/c[i]:0), med, (ns?g1[i]/ns*100:0), (ns?g4/ns*100:0), (ns?g10[i]/ns*100:0), (ns?g20[i]/ns*100:0), (ns?mi[i]/ns*100:0) } }' \
    > "$D/per_sample_depth_from_VCF.tsv"
  awk -F'\t' 'NR>1{n[$2]++; for(i=4;i<=10;i++) if($i!="NA"){s[$2,i]+=$i}}
    END{print "group\tn\tmean_DP\tmedian_DP\tpct_DP>=1\tpct_DP>=4\tpct_DP>=10\tpct_DP>=20\tpct_DP_missing";
        for(g in n){printf "%s\t%d",g,n[g]; for(i=4;i<=10;i++) printf "\t%.2f",s[g,i]/n[g]; print ""}}' \
    "$D/per_sample_depth_from_VCF.tsv" > "$D/per_group_depth_from_VCF.tsv"
  column -t -s$'\t' "$D/per_group_depth_from_VCF.tsv" | tee -a "$LOGDIR/pipeline.log" >&2
}
step01() {
  local D="$OUTDIR/01_bamqc"; mkdir -p "$D"
  log "01 QC per sampel (coverage)"
  # proxy coverage dari VCF (selalu dihitung; satu-satunya sumber jika BAM tidak tersedia)
  depth_from_vcf "$D"
  qualimap_summary "$D"
  qualimap_from_summary "$D"
  depth_best "$D"
  local nb=0; [[ -d "$BAM_DIR" ]] && nb=$(find "$BAM_DIR" -maxdepth 1 -name "*$BAM_SUFFIX" 2>/dev/null | wc -l)
  if [[ "$nb" -eq 0 ]]; then
    log "  BAM tidak tersedia -> hanya proxy coverage dari FORMAT/DP VCF (mapping rate & duplikat: ambil dari laporan penyedia sekuensing)"
    return 0
  fi
  have samtools || { log "  samtools tidak ada, QC BAM dilewati"; return 0; }
  echo -e "ID\tgroup\ttotal_reads\tmapped_pct\tproperly_paired_pct\tdup_pct\tmean_depth\tpct_ge1x\tpct_ge10x\tpct_ge20x" > "$D/per_sample_bam_qc.tsv"
  while IFS=$'\t' read -r id grp _; do
    local bam="$BAM_DIR/${id}${BAM_SUFFIX}"
    [[ -f "$bam" ]] || { log "  BAM tidak ada: $bam"; continue; }
    samtools flagstat -@ "$THREADS" -O tsv "$bam" > "$D/$id.flagstat.tsv"
    local tot mp pp dup="NA"
    tot=$(awk -F'\t' '$3=="primary"{print $1; exit}' "$D/$id.flagstat.tsv")
    [[ -z "$tot" ]] && tot=$(awk -F'\t' 'NR==1{print $1}' "$D/$id.flagstat.tsv")
    mp=$(awk -F'\t' '$3=="primary mapped %"{print $1; exit}' "$D/$id.flagstat.tsv")
    [[ -z "$mp" ]] && mp=$(awk -F'\t' '$3=="mapped %"{print $1; exit}' "$D/$id.flagstat.tsv")
    pp=$(awk -F'\t' '$3=="properly paired %"{print $1; exit}' "$D/$id.flagstat.tsv")
    if [[ -n "$SAMBLASTER_LOG_DIR" && -f "$SAMBLASTER_LOG_DIR/$id.samblaster.log" ]]; then
      dup=$(grep -o '([0-9.]*%)' "$SAMBLASTER_LOG_DIR/$id.samblaster.log" | tail -1 | tr -d '()%')
    elif [[ -n "$FASTP_JSON_DIR" && -f "$FASTP_JSON_DIR/$id.json" ]]; then
      dup=$(grep -A1 '"duplication"' "$FASTP_JSON_DIR/$id.json" | grep -o '[0-9.]*' | tail -1 | awk '{printf "%.2f",$1*100}')
    fi
    local md="NA" g1="NA" g10="NA" g20="NA"
    if have mosdepth; then
      mosdepth -t 4 -n --fast-mode -Q 20 "$D/$id" "$bam"
      md=$(awk '$1=="total"{print $4}' "$D/$id.mosdepth.summary.txt")
      g1=$(awk  '$1=="total" && $2==1 {printf "%.2f",$3*100}'  "$D/$id.mosdepth.global.dist.txt")
      g10=$(awk '$1=="total" && $2==10{printf "%.2f",$3*100}'  "$D/$id.mosdepth.global.dist.txt")
      g20=$(awk '$1=="total" && $2==20{printf "%.2f",$3*100}'  "$D/$id.mosdepth.global.dist.txt")
    else
      read -r md g1 g10 g20 < <(samtools depth -a -Q 20 "$bam" |
        awk '{n++; s+=$3; if($3>=1)a++; if($3>=10)b++; if($3>=20)c++}
             END{printf "%.2f %.2f %.2f %.2f\n", s/n, a/n*100, b/n*100, c/n*100}')
    fi
    echo -e "$id\t$grp\t$tot\t$mp\t$pp\t$dup\t$md\t$g1\t$g10\t$g20" >> "$D/per_sample_bam_qc.tsv"
    log "  $id selesai"
  done < <(awk -F'\t' 'NR>1 && ($2=="STM"||$2=="PTM")' "$SINFO")

  # ringkasan per populasi
  awk -F'\t' 'NR>1{n[$2]++; for(i=4;i<=10;i++) if($i!="NA"){s[$2,i]+=$i; c[$2,i]++}}
    END{print "group\tn\tmapped_pct\tproperly_paired_pct\tdup_pct\tmean_depth\tpct_ge1x\tpct_ge10x\tpct_ge20x";
        for(g in n){printf "%s\t%d",g,n[g]; for(i=4;i<=10;i++) printf "\t%s",(c[g,i]?sprintf("%.2f",s[g,i]/c[g,i]):"NA"); print ""}}' \
    "$D/per_sample_bam_qc.tsv" > "$D/per_group_bam_qc.tsv"
}

###############################################################################
# 02 FILTER BERTAHAP (MADURA)
###############################################################################
step02() {
  mkdir -p "$D02"; log "02 filter bertahap Madura"
  local C="$D02/filter_counts.tsv"
  echo -e "step\tdescription\tn_variants" > "$C"
  local s21; s21=$(cat "$STM_LIST" "$PTM_LIST" | paste -sd,)
  rm -f "$D02"/s[0-4]*.vcf.gz* 2>/dev/null || true      # sisa run sebelumnya

  # sumber: VCF asli langsung jika sampelnya sudah persis 21 (tidak perlu salinan 10 GB)
  local SRC="$MADURA_RAW_VCF" SAMPOPT=()
  if ! cmp -s <(bcftools query -l "$MADURA_RAW_VCF" | sort) <(cat "$STM_LIST" "$PTM_LIST" | sort); then
    SAMPOPT=(-s "$s21")
    log "  VCF berisi sampel di luar daftar -> disubset ke $(cat "$STM_LIST" "$PTM_LIST" | wc -l) sampel"
  fi
  local AUTOS; AUTOS=$(cut -f1 "$OUTDIR/00_setup/autosomes_vcfnames.tsv" | paste -sd,)

  # jumlah tiap tahap dalam SATU kali baca (tanpa menulis file antara)
  log "  menghitung jumlah varian per tahap filter (1x baca)"
  local n0 n1 n2 n3
  n0=$(nvar "$SRC")
  read -r n1 n2 n3 < <(bcftools view --threads "$THREADS" ${SAMPOPT[@]+"${SAMPOPT[@]}"} -v snps -m2 -M2 "$SRC" -Ou |
      bcftools query -f '%CHROM\t%QUAL\t%INFO/DP\n' |
      awk -F'\t' -v q="$QUAL_MIN" -v d="$SITE_DP_MIN" -v A="$AUTOS" '
        BEGIN{n=split(A,a,","); for(i=1;i<=n;i++) au[a[i]]=1}
        {n1++; if($2!="." && $2>q && $3!="." && $3>d){n2++; if($1 in au) n3++}}
        END{print n1+0, n2+0, n3+0}')
  echo -e "0\tRaw FreeBayes calls, all variant types (21 Madura)\t$n0" >> "$C"
  echo -e "1\tBiallelic SNPs only\t$n1" >> "$C"
  echo -e "2\tQUAL>${QUAL_MIN} and total site depth INFO/DP>${SITE_DP_MIN}\t$n2" >> "$C"
  echo -e "3\tAutosomes BTA1-29\t$n3" >> "$C"

  # level genotipe: FORMAT/DP < GT_DP_MIN atau FORMAT/GQ < GT_GQ_MIN -> missing (satu pipeline, satu file ditulis)
  local gexpr="FMT/DP<${GT_DP_MIN}"
  grep -q '##FORMAT=<ID=GQ' <(bcftools view -h "$SRC") && gexpr="FMT/DP<${GT_DP_MIN} | FMT/GQ<${GT_GQ_MIN}"
  echo "$gexpr" > "$D02/genotype_filter_expression.txt"
  log "  filter situs + genotipe -> s4 (genotype filter: $gexpr)"
  bcftools view --threads "$THREADS" ${SAMPOPT[@]+"${SAMPOPT[@]}"} -v snps -m2 -M2 -r "$AUTOS" \
      -i "QUAL>${QUAL_MIN} && INFO/DP>${SITE_DP_MIN}" "$SRC" -Ou |
    bcftools +setGT -Ou - -- -t q -n . -i "$gexpr" 2> "$LOGDIR/setGT.log" |
    bcftools +fill-tags -Ou - -- -t AN,AC,AF,MAF,F_MISSING |
    bcftools view --threads "$THREADS" -i 'INFO/AC>0 && INFO/AC<INFO/AN' -Oz -o "$D02/s4.vcf.gz"
  idx "$D02/s4.vcf.gz"
  echo -e "4\tGenotype-level: ${gexpr} set to missing; sites remaining polymorphic\t$(nvar "$D02/s4.vcf.gz")" >> "$C"

  bcftools view --threads "$THREADS" -i "INFO/F_MISSING<=${MAX_MISSING}" "$D02/s4.vcf.gz" -Oz -o "$MAD_HQ"; idx "$MAD_HQ"
  rm -f "$D02"/s4.vcf.gz*
  echo -e "5\tSite call rate >= $(awk -v m="$MAX_MISSING" 'BEGIN{print (1-m)*100}')% [HQ dataset: ROH, diversity, private SNPs]\t$(nvar "$MAD_HQ")" >> "$C"

  bcftools view --threads "$THREADS" -i "INFO/MAF>=${MAF_MIN}" "$MAD_HQ" -Oz -o "$MAD_MAF"; idx "$MAD_MAF"
  echo -e "6\tMAF>=${MAF_MIN} [MAF dataset: FST, dAF, kinship, XP-EHH]\t$(nvar "$MAD_MAF")" >> "$C"

  plink_from_vcf "$MAD_HQ"  "$MAD_HQ_BED"
  plink_from_vcf "$MAD_MAF" "$MAD_MAF_BED"
  plink --bfile "$MAD_MAF_BED" --chr-set 29 --allow-extra-chr --indep-pairwise "$LD_WIN" "$LD_STEP" "$LD_R2" \
        --out "$MAD_PRUNED" > /dev/null 2>&1
  plink --bfile "$MAD_MAF_BED" --chr-set 29 --allow-extra-chr --extract "$MAD_PRUNED.prune.in" \
        --make-bed --out "$MAD_PRUNED" > /dev/null 2>&1
  echo -e "7\tLD-pruned (${LD_WIN} SNP window, step ${LD_STEP}, r2<${LD_R2}) [Madura PCA/ADMIXTURE]\t$(wc -l < "$MAD_PRUNED.bim")" >> "$C"

  # QC level sampel
  bcftools stats -s - "$MAD_HQ" > "$D02/madura.HQ.bcftools_stats.txt"
  local nsite; nsite=$(nvar "$MAD_HQ")
  { echo -e "ID\tnRefHom\tnNonRefHom\tnHets\tTs\tTv\tavgDepth\tnSingletons\tnMissing\tmissing_rate\tflag"
    awk -F'\t' -v n="$nsite" -v mx="$SAMPLE_MAX_MISSING" '$1=="PSC"{mr=$14/n;
       print $3"\t"$4"\t"$5"\t"$6"\t"$7"\t"$8"\t"$10"\t"$11"\t"$14"\t"sprintf("%.4f",mr)"\t"(mr>mx?"HIGH_MISSING":"ok")}' "$D02/madura.HQ.bcftools_stats.txt"
  } > "$D02/per_sample_vcf_qc.tsv"
  rm -f "$D02"/s4.vcf.gz*      # hemat ruang; hapus baris ini jika ingin menyimpan
  log "  jumlah per tahap:"; column -t -s$'\t' "$C" | tee -a "$LOGDIR/pipeline.log" >&2
}

###############################################################################
# 03 HARMONISASI DATA PEMBANDING
###############################################################################
step03() {
  local D="$OUTDIR/03_harmonize"; mkdir -p "$D"; log "03 harmonisasi dataset pembanding"
  local C="$D/harmonization_counts.tsv"; echo -e "dataset\tstep\tn_variants" > "$C"

  # ---- cek penamaan kromosom antar dataset (output Picard bisa memakai nama RefSeq, mis. NC_037328.1) ----
  for f in "$MAD_HQ" "$BOSJAVA_VCF" "$INDIA_VCF"; do
    [[ -f "$f" ]] || continue
    local nm; nm=$(bcftools view -h "$f" | awk -F'[=,>]' '/^##contig=/{if(n<40) printf "%s%s", (n?" ":""), $3; n++} END{print ""}')
    echo -e "$(basename "$f")\t$nm"
    awk -v l="$nm" 'BEGIN{n=split(l,a," "); for(i=1;i<=n;i++){c=a[i]; sub(/^chr/,"",c); if(c ~ /^[0-9]+$/) ok=1}; exit !ok}' \
      || die "nama kromosom di $f bukan 1..29/chr1..chr29 ($nm). Ganti nama dulu: bcftools annotate --rename-chrs"
  done > "$D/chromosome_names.tsv"

  # ---- 03a evaluasi liftover indicine (ARS-UCD1.2 -> ARS-UCD2.0) ----
  if [[ -n "$INDIA_VCF_PRELIFT" && -f "$INDIA_VCF_PRELIFT" ]]; then
    log "  03a evaluasi liftover: $INDIA_VCF_PRELIFT -> $INDIA_VCF"
    local la=(-p "$INDIA_VCF_PRELIFT" -l "$INDIA_VCF" -m "$MAD_MAF" -d "$D/liftover_eval" -t "$THREADS")
    [[ -n "$LIFTOVER_REJECT" && -f "$LIFTOVER_REJECT" ]] && la+=(-r "$LIFTOVER_REJECT")
    [[ -n "$REF_FASTA"       && -f "$REF_FASTA"       ]] && la+=(-f "$REF_FASTA")
    [[ -n "$REF_FASTA_OLD"   && -f "$REF_FASTA_OLD"   ]] && la+=(-o "$REF_FASTA_OLD")
    [[ -n "$BOSJAVA_VCF"     && -f "$BOSJAVA_VCF"     ]] && la+=(-b "$BOSJAVA_VCF")
    bash "$SCRIPT_DIR/tools/liftover_eval.sh" "${la[@]}" > "$LOGDIR/liftover_eval.log" 2>&1 || die "evaluasi liftover gagal (lihat $LOGDIR/liftover_eval.log)"
    [[ -f "$D/liftover_eval/liftover_summary.tsv" ]] && cp "$D/liftover_eval/liftover_summary.tsv" "$D/liftover_stats.tsv"
    Rscript "$RDIR/liftover_plot.R" "$D/liftover_eval" > "$LOGDIR/liftover_plot.log" 2>&1 || log "  PERINGATAN: gambar liftover gagal (lihat log)"
  else
    log "  PERINGATAN: INDIA_VCF_PRELIFT tidak ada -> evaluasi liftover dilewati"
  fi
  # karakter data per dataset: proporsi genotipe missing (data imputasi = 0)
  for P in MADURA BOSJAVA INDIA; do
    local IN; case $P in MADURA) IN="$MAD_HQ";; BOSJAVA) IN="$BOSJAVA_VCF";; INDIA) IN="$INDIA_VCF";; esac
    [[ -f "$IN" ]] || continue
    grep -q 'ID=DR2' <(bcftools view -h "$IN") && imp=yes || imp=unknown
    ( bcftools query -f '[%GT\t]\n' "$IN" 2>/dev/null || true ) | head -200000 |
      awk -v p="$P" -v im="$imp" '{for(i=1;i<=NF;i++){n++; if($i ~ /\./)m++; if($i ~ /\|/)ph++}}
        END{printf "%s\tfirst_200k_sites\tmissing_GT=%.4f phased=%.3f DR2_header=%s\n", p, m/n, ph/n, im}'
  done > "$D/dataset_character.tsv"

  # filter seragam untuk pembanding: SNP biallelic, autosom, call rate
  local R="$D/autosomes.regions"; awk '{print $1"\t1\t"$2}' "$OUTDIR/00_setup/autosomes_vcfnames.tsv" > "$R"
  for P in bosjava india; do
    local IN; [[ $P == bosjava ]] && IN="$BOSJAVA_VCF" || IN="$INDIA_VCF"
    [[ -f "$IN" ]] || die "file pembanding tidak ada: $IN"
    [[ -f "$IN.tbi" || -f "$IN.csi" ]] || idx "$IN"
    echo -e "$P\tinput\t$(nvar "$IN")" >> "$C"
    bcftools view --threads "$THREADS" -v snps -m2 -M2 -R "$R" "$IN" -Ou |
      bcftools +fill-tags -Ou -- -t AN,AC,F_MISSING |
      bcftools view -i "INFO/F_MISSING<=${MAX_MISSING}" -Oz -o "$D/$P.flt.vcf.gz"; idx "$D/$P.flt.vcf.gz"
    echo -e "$P\tbiallelic SNP, autosome, call rate>=$(awk -v m="$MAX_MISSING" 'BEGIN{print (1-m)*100}')%\t$(nvar "$D/$P.flt.vcf.gz")" >> "$C"
  done
  echo -e "madura\tHQ (step 02)\t$(nvar "$MAD_HQ")" >> "$C"

  # konkordansi alel pada situs bersama
  bcftools isec -n=3 -c all  "$MAD_HQ" "$D/bosjava.flt.vcf.gz" "$D/india.flt.vcf.gz" -o "$D/isec_pos_all.txt"
  bcftools isec -n=3 -c none "$MAD_HQ" "$D/bosjava.flt.vcf.gz" "$D/india.flt.vcf.gz" -o "$D/isec_pos_none.txt"
  local npos nall; npos=$(wc -l < "$D/isec_pos_all.txt"); nall=$(wc -l < "$D/isec_pos_none.txt")
  echo -e "all3\tsame position (any alleles)\t$npos" >> "$C"
  echo -e "all3\tsame position AND identical REF/ALT\t$nall" >> "$C"

  # irisan situs (REF/ALT identik), merge, filter missing & MAF gabungan
  bcftools isec -n=3 -c none -p "$D/isec" "$MAD_HQ" "$D/bosjava.flt.vcf.gz" "$D/india.flt.vcf.gz" -Oz
  for i in 0000 0001 0002; do [[ -f "$D/isec/$i.vcf.gz.tbi" || -f "$D/isec/$i.vcf.gz.csi" ]] || idx "$D/isec/$i.vcf.gz"; done
  bcftools merge --threads "$THREADS" "$D/isec/0000.vcf.gz" "$D/isec/0001.vcf.gz" "$D/isec/0002.vcf.gz" -Oz -o "$D/merged.common.raw.vcf.gz"
  idx "$D/merged.common.raw.vcf.gz"
  echo -e "merged_common\tshared sites, identical REF/ALT, before merged filters\t$(nvar "$D/merged.common.raw.vcf.gz")" >> "$C"
  bcftools +fill-tags "$D/merged.common.raw.vcf.gz" -Ou -- -t AN,AC,MAF,F_MISSING |
    bcftools view -i "INFO/F_MISSING<=${MERGED_MAX_MISSING} && INFO/MAF>=${MAF_MIN}" -Oz -o "$D/merged.common.vcf.gz"
  idx "$D/merged.common.vcf.gz"
  echo -e "merged_common\tshared sites, missing<=${MERGED_MAX_MISSING}, MAF>=${MAF_MIN}\t$(nvar "$D/merged.common.vcf.gz")" >> "$C"
  plink_from_vcf "$D/merged.common.vcf.gz" "$D/merged.common"
  plink --bfile "$D/merged.common" --chr-set 29 --allow-extra-chr --indep-pairwise "$LD_WIN" "$LD_STEP" "$LD_R2" --out "$D/merged.common" >/dev/null 2>&1
  plink --bfile "$D/merged.common" --chr-set 29 --allow-extra-chr --extract "$D/merged.common.prune.in" --make-bed --out "$D/merged.common.pruned" >/dev/null 2>&1
  echo -e "merged_common\tLD-pruned [PCA/ADMIXTURE global]\t$(wc -l < "$D/merged.common.pruned.bim")" >> "$C"

  # diagnostik batch per sampel pada situs bersama (heterozigositas & missing per sumber data)
  bcftools stats -s - "$D/merged.common.vcf.gz" > "$D/merged.common.stats.txt"
  local nc; nc=$(nvar "$D/merged.common.vcf.gz")
  { echo -e "ID\tgroup\tsource\tnHets\tnNonRefHom\tnMissing\thet_rate\tmissing_rate"
    awk -F'\t' -v n="$nc" 'NR==FNR{g[$1]=$2; s[$1]=$3; next}
       $1=="PSC"{c=n-$14; printf "%s\t%s\t%s\t%d\t%d\t%d\t%.4f\t%.4f\n",$3,g[$3],s[$3],$6,$5,$14,(c>0?$6/c:0),$14/n}' \
       "$SINFO" "$D/merged.common.stats.txt"; } > "$D/batch_sample_stats.tsv"
  awk -F'\t' 'NR>1{k=$2"\t"$3; n[k]++; h[k]+=$7; m[k]+=$8}
    END{print "group\tsource\tn\tmean_het_rate\tmean_missing_rate"; for(k in n) printf "%s\t%d\t%.4f\t%.4f\n",k,n[k],h[k]/n[k],m[k]/n[k]}' \
    "$D/batch_sample_stats.tsv" > "$D/batch_group_stats.tsv"

  # versi sensitivitas: union (cara lama, situs yang hilang di satu dataset = missing)
  bcftools merge --threads "$THREADS" "$MAD_MAF" "$D/bosjava.flt.vcf.gz" "$D/india.flt.vcf.gz" -Oz -o "$D/merged.union.vcf.gz"
  idx "$D/merged.union.vcf.gz"
  plink_from_vcf "$D/merged.union.vcf.gz" "$D/merged.union.raw"
  plink --bfile "$D/merged.union.raw" --chr-set 29 --allow-extra-chr --geno 0.1 --maf "$MAF_MIN" --make-bed --out "$D/merged.union" >/dev/null 2>&1
  plink --bfile "$D/merged.union" --chr-set 29 --allow-extra-chr --indep-pairwise "$LD_WIN" "$LD_STEP" "$LD_R2" --out "$D/merged.union" >/dev/null 2>&1
  plink --bfile "$D/merged.union" --chr-set 29 --allow-extra-chr --extract "$D/merged.union.prune.in" --make-bed --out "$D/merged.union.pruned" >/dev/null 2>&1
  echo -e "merged_union\tunion sites, geno<=0.1, MAF>=${MAF_MIN}, LD-pruned [sensitivity]\t$(wc -l < "$D/merged.union.pruned.bim")" >> "$C"
  column -t -s$'\t' "$C" | tee -a "$LOGDIR/pipeline.log" >&2
}

###############################################################################
# 04 STRUKTUR POPULASI: PCA + ADMIXTURE
###############################################################################
pca_run() { # $1 bfile  $2 outprefix
  plink --bfile "$1" --chr-set 29 --allow-extra-chr --pca 10 --out "$2" >/dev/null 2>&1
  plink --bfile "$1" --chr-set 29 --allow-extra-chr --make-rel square --out "$2.rel" >/dev/null 2>&1
  awk '{s+=$NR} END{print s}' "$2.rel.rel" > "$2.trace"     # total varians = trace GRM
}

step04() {
  local D="$OUTDIR/04_structure"; mkdir -p "$D"; log "04 PCA & ADMIXTURE"
  local H="$OUTDIR/03_harmonize"
  pca_run "$H/merged.common.pruned" "$D/pca_global_common"
  pca_run "$H/merged.union.pruned"  "$D/pca_global_union"
  pca_run "$MAD_PRUNED"             "$D/pca_madura"
  for p in pca_global_common pca_global_union pca_madura; do
    Rscript "$RDIR/pca_plot.R" "$D/$p.eigenvec" "$D/$p.eigenval" "$D/$p.trace" "$SINFO" "$D/$p" \
      > "$LOGDIR/$p.R.log" 2>&1 || log "  PERINGATAN: plot $p gagal (lihat log)"
  done

  if have admixture; then
    local A="$D/admixture_global"; mkdir -p "$A"
    plink --bfile "$H/merged.common.pruned" --chr-set 29 --allow-extra-chr --geno "$MERGED_MAX_MISSING" \
          --make-bed --out "$A/data" >/dev/null 2>&1
    # ADMIXTURE butuh kode kromosom numerik
    awk '{sub(/^chr/,"",$1); print}' OFS='\t' "$A/data.bim" > "$A/data.bim.tmp" && mv "$A/data.bim.tmp" "$A/data.bim"
    echo -e "K\trep\tseed\tloglik\tCV" > "$A/cv_loglik.tsv"
    for K in $(seq "$ADMIX_K_MIN" "$ADMIX_K_MAX"); do
      for r in $(seq 1 "$ADMIX_REPS"); do
        local W="$A/K${K}_r${r}"; mkdir -p "$W"; local s=$((SEED + K*100 + r))
        ( cd "$W" && admixture --cv=10 -s "$s" -j"$THREADS" ../data.bed "$K" > log.out 2>&1 )
        local ll cv
        ll=$(grep '^Loglikelihood:' "$W/log.out" | tail -1 | awk '{print $2}')
        cv=$(grep 'CV error' "$W/log.out" | awk '{print $NF}')
        echo -e "$K\t$r\t$s\t$ll\t$cv" >> "$A/cv_loglik.tsv"
      done
    done
    # ringkasan CV & replikasi terbaik per K
    awk -F'\t' 'NR>1{n[$1]++; s[$1]+=$5; ss[$1]+=$5*$5; if(!($1 in b)||$4>b[$1]){b[$1]=$4; br[$1]=$2}}
      END{print "K\tCV_mean\tCV_sd\tbest_rep\tbest_loglik";
          for(k in n){m=s[k]/n[k]; v=(n[k]>1)?(ss[k]-n[k]*m*m)/(n[k]-1):0; if(v<0)v=0;
          printf "%s\t%.5f\t%.5f\t%s\t%s\n",k,m,sqrt(v),br[k],b[k]}}' "$A/cv_loglik.tsv" | sort -k1,1n > "$A/cv_summary.tsv"
    Rscript "$RDIR/admixture_plot.R" "$A" "$A/data.fam" "$SINFO" > "$LOGDIR/admixture_plot.log" 2>&1 || log "  PERINGATAN: plot ADMIXTURE gagal"
    column -t "$A/cv_summary.tsv" | tee -a "$LOGDIR/pipeline.log" >&2
  else
    log "  admixture tidak ada, ADMIXTURE dilewati"
  fi
}

###############################################################################
# 05 KEKERABATAN
###############################################################################
step05() {
  local D="$OUTDIR/05_kinship"; mkdir -p "$D"; log "05 kekerabatan / GRM"
  if have plink2; then
    plink2 --bfile "$MAD_MAF_BED" --chr-set 29 --allow-extra-chr --threads "$THREADS" \
           --make-king-table --out "$D/king" >/dev/null 2>&1
    Rscript "$RDIR/kinship.R" king "$D/king.kin0" "$SINFO" "$D" "$STM_LIST" "$PTM_LIST" > "$LOGDIR/kinship.log" 2>&1
  else
    plink --bfile "$MAD_PRUNED" --chr-set 29 --allow-extra-chr --genome full --out "$D/ibd" >/dev/null 2>&1
    Rscript "$RDIR/kinship.R" genome "$D/ibd.genome" "$SINFO" "$D" "$STM_LIST" "$PTM_LIST" > "$LOGDIR/kinship.log" 2>&1
  fi
  plink --bfile "$MAD_PRUNED" --chr-set 29 --allow-extra-chr --make-rel square --out "$D/grm" >/dev/null 2>&1
  cut -f2 "$MAD_PRUNED.fam" -d' ' > "$D/grm.ids"
  log "  pasangan kerabat derajat-1: $(awk 'NR>1 && $NF=="first_degree"' "$D/related_pairs.tsv" | wc -l)"
  log "  hewan tidak berkerabat: STM=$(wc -l < "$D/unrelated_STM.txt") PTM=$(wc -l < "$D/unrelated_PTM.txt")"
}

###############################################################################
# 06 KERAGAMAN GENETIK
###############################################################################
step06() {
  local D="$OUTDIR/06_diversity"; mkdir -p "$D"; log "06 keragaman genetik"
  for P in STM PTM; do
    local L; [[ $P == STM ]] && L="$STM_LIST" || L="$PTM_LIST"
    keepfile "$L" "$D/keep_$P.txt"
    # Ho/He per SNP dengan frekuensi di dalam populasi (dataset HQ, tanpa filter MAF)
    plink --bfile "$MAD_HQ_BED" --chr-set 29 --allow-extra-chr --keep "$D/keep_$P.txt" --hardy --out "$D/hwe_$P" >/dev/null 2>&1
    plink --bfile "$MAD_HQ_BED" --chr-set 29 --allow-extra-chr --keep "$D/keep_$P.txt" --het   --out "$D/het_$P" >/dev/null 2>&1
    vcftools --gzvcf "$MAD_HQ" --keep "$L" --window-pi 50000 --out "$D/pi_$P"     >/dev/null 2>&1
    vcftools --gzvcf "$MAD_HQ" --keep "$L" --TajimaD   50000 --out "$D/tajima_$P" >/dev/null 2>&1
  done
  # pi dengan STM di-downsample ke 9 (pembanding setara)
  shuffle_ids "$SEED" < "$STM_LIST" | awk -v n="$(wc -l < "$PTM_LIST")" 'NR<=n' > "$D/STM_down9.txt"
  vcftools --gzvcf "$MAD_HQ" --keep "$D/STM_down9.txt" --window-pi 50000 --out "$D/pi_STMdown9" >/dev/null 2>&1
  Rscript "$RDIR/diversity.R" "$D" > "$LOGDIR/diversity.log" 2>&1 || log "  PERINGATAN: ringkasan diversitas gagal"

  # LD decay + Ne historis (pendekatan Sved 1971 / koreksi ukuran sampel 1/n)
  for P in STM PTM; do
    plink --bfile "$MAD_MAF_BED" --chr-set 29 --allow-extra-chr --keep "$D/keep_$P.txt" --maf "$MAF_MIN" --geno 0 \
          --thin-count "$LD_THIN" --seed "$SEED" --make-bed --out "$D/ld_$P" >/dev/null 2>&1
    plink --bfile "$D/ld_$P" --chr-set 29 --allow-extra-chr --r2 gz --ld-window-kb "$LD_MAX_KB" \
          --ld-window 999999 --ld-window-r2 0 --out "$D/ld_$P" >/dev/null 2>&1
  done
  Rscript "$RDIR/ld_ne.R" "$D" "$(wc -l < "$STM_LIST")" "$(wc -l < "$PTM_LIST")" "$CM_PER_MB" > "$LOGDIR/ld_ne.log" 2>&1 \
    || log "  PERINGATAN: ld_ne.R gagal"
  rm -f "$D"/ld_STM.ld.gz "$D"/ld_PTM.ld.gz

  # Ne kontemporer (opsional)
  if have "$CURRENTNE_BIN"; then
    for P in STM PTM; do
      local L; [[ $P == STM ]] && L="$STM_LIST" || L="$PTM_LIST"
      bcftools view -S "$L" --min-ac 1 "$MAD_MAF" -Ov -o "$D/ne_$P.vcf"
      # sintaks currentNe: currentNe [opsi] <file> <jumlah_kromosom>; periksa versi Anda
      ( cd "$D" && "$CURRENTNE_BIN" -t "$THREADS" "ne_$P.vcf" 29 > "ne_$P.currentNe.log" 2>&1 ) || log "  currentNe $P gagal, cek $D/ne_$P.currentNe.log"
      rm -f "$D/ne_$P.vcf"
    done
  else
    log "  currentNe tidak ada; Ne dilewati (sebutkan sebagai keterbatasan atau jalankan manual)"
  fi
}

###############################################################################
# 07 F_ST WINDOW + NULL MODEL
###############################################################################
perm_one() { # dipanggil paralel: $1 nomor permutasi
  local r=$1 W="$OUTDIR/07_fst/perm"
  cat "$STM_LIST" "$PTM_LIST" | shuffle_ids $((SEED + r)) > "$W/p$r.all"
  head -n "$(wc -l < "$STM_LIST")" "$W/p$r.all" > "$W/p$r.g1"
  tail -n +"$(( $(wc -l < "$STM_LIST") + 1 ))" "$W/p$r.all" > "$W/p$r.g2"
  fst_win "$MAD_MAF" "$W/p$r.g1" "$W/p$r.g2" "$W/p$r"
  echo -e "$r\t$(fst_q "$W/p$r.windowed.weir.fst" | tr ' ' '\t')" > "$W/p$r.res"
  rm -f "$W/p$r.windowed.weir.fst" "$W/p$r.log" "$W/p$r.all"
}
export -f perm_one fst_win fst_q shuffle_ids

step07() {
  local D="$OUTDIR/07_fst"; mkdir -p "$D/perm"; log "07 F_ST window"
  fst_win "$MAD_MAF" "$STM_LIST" "$PTM_LIST" "$D/fst_STM_PTM"
  vcftools --gzvcf "$MAD_MAF" --weir-fst-pop "$STM_LIST" --weir-fst-pop "$PTM_LIST" --out "$D/fst_STM_PTM_persite" >/dev/null 2>&1
  grep -E 'weighted Fst|mean Fst' "$D/fst_STM_PTM.log" "$D/fst_STM_PTM.vcftools.log" 2>/dev/null | sed 's/.*: //' > "$D/genomewide_fst.txt" || true

  read -r Q MX NW < <(fst_q "$D/fst_STM_PTM.windowed.weir.fst")
  echo -e "n_windows_analyzed\t$NW\nmin_SNPs_per_window\t$FST_MIN_SNP\ntop_fraction\t$TOP_FRAC\nthreshold_weighted_FST\t$Q\nmax_weighted_FST\t$MX" > "$D/fst_threshold.tsv"
  log "  window=$NW  ambang top ${TOP_FRAC}=$Q  maks=$MX"

  # window top -> BED (tanpa 'chr'), dan region gabungan
  awk -v m="$FST_MIN_SNP" -v q="$Q" 'NR>1 && $4>=m && $5>=q {print $1"\t"$2-1"\t"$3"\t"$5"\t"$4}' \
    "$D/fst_STM_PTM.windowed.weir.fst" | nochr | sort -k1,1 -k2,2n > "$D/fst_top_windows.bed"
  bedtools merge -i "$D/fst_top_windows.bed" -c 4,4,5 -o max,count,sum > "$D/fst_top_regions.bed"
  awk -v m="$FST_MIN_SNP" 'NR>1 && $4>=m {print $1"\t"$2-1"\t"$3"\t"$5}' "$D/fst_STM_PTM.windowed.weir.fst" |
    nochr | sort -k1,1 -k2,2n > "$D/fst_all_windows.bed"
  log "  region top setelah digabung: $(wc -l < "$D/fst_top_regions.bed")"

  # null model: permutasi label populasi
  if [[ "$N_PERM" -gt 0 ]]; then
    log "  permutasi label ($N_PERM x, $PAR_JOBS paralel)"
    export OUTDIR MAD_MAF STM_LIST PTM_LIST FST_WIN FST_STEP FST_MIN_SNP TOP_FRAC SEED
    seq 1 "$N_PERM" | xargs -P "$PAR_JOBS" -I{} bash -c 'perm_one {}'
    { echo -e "perm\tq_top\tmax\tn_windows"; cat "$D"/perm/p*.res | sort -k1,1n; } > "$D/permutation_null.tsv"
    rm -f "$D"/perm/p*.res
  fi

  # sensitivitas: tanpa kerabat derajat-1
  local K="$OUTDIR/05_kinship"
  if [[ -f "$K/unrelated_STM.txt" ]] && \
     { ! cmp -s <(sort "$K/unrelated_STM.txt") <(sort "$STM_LIST") || ! cmp -s <(sort "$K/unrelated_PTM.txt") <(sort "$PTM_LIST"); }; then
    fst_win "$MAD_MAF" "$K/unrelated_STM.txt" "$K/unrelated_PTM.txt" "$D/fst_unrelated"
    read -r Qu _ _ < <(fst_q "$D/fst_unrelated.windowed.weir.fst")
    local A B I
    A=$(fst_topset "$D/fst_STM_PTM.windowed.weir.fst" "$Q" | sort -u | wc -l)
    B=$(fst_topset "$D/fst_unrelated.windowed.weir.fst" "$Qu" | sort -u | wc -l)
    I=$(comm -12 <(fst_topset "$D/fst_STM_PTM.windowed.weir.fst" "$Q" | sort -u) <(fst_topset "$D/fst_unrelated.windowed.weir.fst" "$Qu" | sort -u) | wc -l)
    echo -e "top_windows_full\t$A\ntop_windows_unrelated\t$B\nshared\t$I\npct_full_retained\t$(awk -v i="$I" -v a="$A" 'BEGIN{printf "%.1f", i/a*100}')" > "$D/fst_unrelated_overlap.tsv"
  else
    log "  tidak ada kerabat derajat-1 (atau step 05 belum jalan); sensitivitas unrelated dilewati"
  fi

  # pengaruh jenis kelamin: F_ST jantan vs betina (gabungan 21 ekor)
  if [[ -f "$SEX_FILE" ]]; then
    awk '$2=="M"{print $1}' "$SEX_FILE" > "$D/males.txt"; awk '$2=="F"{print $1}' "$SEX_FILE" > "$D/females.txt"
    fst_win "$MAD_MAF" "$D/males.txt" "$D/females.txt" "$D/fst_male_female"
    read -r Qs MXs NWs < <(fst_q "$D/fst_male_female.windowed.weir.fst")
    echo -e "comparison\tthreshold_top\tmax\tn_windows\nSTM_vs_PTM\t$Q\t$MX\t$NW\nmale_vs_female\t$Qs\t$MXs\t$NWs" > "$D/fst_sex_comparison.tsv"
    local Is; Is=$(comm -12 <(fst_topset "$D/fst_STM_PTM.windowed.weir.fst" "$Q" | sort -u) <(fst_topset "$D/fst_male_female.windowed.weir.fst" "$Qs" | sort -u) | wc -l)
    echo -e "shared_top_windows_STMPTM_vs_sex\t$Is" >> "$D/fst_sex_comparison.tsv"
    # STM vs PTM hanya betina (pengaruh komposisi jenis kelamin)
    grep -Fxf "$D/females.txt" "$STM_LIST" > "$D/STM_F.txt" || true
    grep -Fxf "$D/females.txt" "$PTM_LIST" > "$D/PTM_F.txt" || true
    if [[ $(wc -l < "$D/STM_F.txt") -ge 3 && $(wc -l < "$D/PTM_F.txt") -ge 3 ]]; then
      fst_win "$MAD_MAF" "$D/STM_F.txt" "$D/PTM_F.txt" "$D/fst_females_only"
      read -r Qf _ _ < <(fst_q "$D/fst_females_only.windowed.weir.fst")
      local If Af; Af=$(fst_topset "$D/fst_STM_PTM.windowed.weir.fst" "$Q" | sort -u | wc -l)
      If=$(comm -12 <(fst_topset "$D/fst_STM_PTM.windowed.weir.fst" "$Q" | sort -u) <(fst_topset "$D/fst_females_only.windowed.weir.fst" "$Qf" | sort -u) | wc -l)
      echo -e "females_only_STM_vs_PTM\tn_STM=$(wc -l < "$D/STM_F.txt") n_PTM=$(wc -l < "$D/PTM_F.txt") threshold=$Qf" >> "$D/fst_sex_comparison.tsv"
      echo -e "females_only_top_windows_shared_with_full\t$If of $Af" >> "$D/fst_sex_comparison.tsv"
    fi
  fi
  Rscript "$RDIR/fst_summary.R" "$D" "$FST_MIN_SNP" "$TOP_FRAC" > "$LOGDIR/fst_summary.log" 2>&1 || log "  PERINGATAN: ringkasan F_ST gagal"
}

###############################################################################
# 08 dAF BERARAH + KANDIDAT SNP
###############################################################################
step08() {
  local D="$OUTDIR/08_daf"; mkdir -p "$D"; log "08 dAF berarah"
  for P in STM PTM; do
    local L; [[ $P == STM ]] && L="$STM_LIST" || L="$PTM_LIST"
    bcftools view -S "$L" "$MAD_MAF" -Ou | bcftools +fill-tags -Ou -- -t AN,AC,AF |
      bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AN\t%AC\t%AF\n' > "$D/af_$P.tsv"
  done
  local nS nP; nS=$(wc -l < "$STM_LIST"); nP=$(wc -l < "$PTM_LIST")
  # gabung (urutan situs identik karena berasal dari file yang sama)
  paste "$D/af_STM.tsv" <(cut -f5-7 "$D/af_PTM.tsv") |
    awk -F'\t' -v nS="$nS" -v nP="$nP" -v cr="$MIN_POP_CALLRATE" 'BEGIN{OFS="\t"; print "CHROM","POS","REF","ALT","AN_STM","AF_STM","AN_PTM","AF_PTM","dAF_STM_minus_PTM"}
      $5>=2*nS*cr && $8>=2*nP*cr {c=$1; sub(/^chr/,"",c); print c,$2,$3,$4,$5,$7,$8,$10,sprintf("%.4f",$7-$10)}' > "$D/daf_all.tsv"
  rm -f "$D/af_STM.tsv" "$D/af_PTM.tsv"

  # ambang empiris dua ekor (positif = ALT lebih tinggi di STM, negatif = lebih tinggi di PTM)
  local qhi qlo
  qhi=$(awk 'NR>1{print $9}' "$D/daf_all.tsv" | sort -g | awk -v t="$TOP_FRAC" '{a[NR]=$1} END{i=int(NR*(1-t)); if(i<1)i=1; print a[i]}')
  qlo=$(awk 'NR>1{print $9}' "$D/daf_all.tsv" | sort -g | awk -v t="$TOP_FRAC" '{a[NR]=$1} END{i=int(NR*t); if(i<1)i=1; print a[i]}')
  awk -F'\t' -v h="$qhi" 'NR>1 && $9>=h && $9>0 {print $1"\t"$2-1"\t"$2"\t"$9"\tSTM"}' "$D/daf_all.tsv" > "$D/daf_top_STM.bed"
  awk -F'\t' -v l="$qlo" 'NR>1 && $9<=l && $9<0 {print $1"\t"$2-1"\t"$2"\t"$9"\tPTM"}' "$D/daf_all.tsv" > "$D/daf_top_PTM.bed"
  # kriteria lama (AF>0.6 vs <0.3) untuk perbandingan di surat respons
  local oldS oldP
  oldS=$(awk -F'\t' 'NR>1 && $6>0.6 && $8<0.3' "$D/daf_all.tsv" | wc -l)
  oldP=$(awk -F'\t' 'NR>1 && $8>0.6 && $6<0.3' "$D/daf_all.tsv" | wc -l)

  # kandidat: SNP dAF top di dalam window F_ST top
  local F="$OUTDIR/07_fst/fst_top_windows.bed"
  for P in STM PTM; do
    sort -k1,1 -k2,2n "$D/daf_top_$P.bed" | bedtools intersect -u -a - -b "$F" > "$D/candidates_$P.bed"
  done
  cat "$D/candidates_STM.bed" "$D/candidates_PTM.bed" | sort -k1,1 -k2,2n > "$D/candidates_all.bed"
  {
    echo -e "item\tvalue"
    echo -e "SNPs_tested_(callrate>=${MIN_POP_CALLRATE}_per_pop)\t$(( $(wc -l < "$D/daf_all.tsv") - 1 ))"
    echo -e "dAF_threshold_STM_tail_(top_${TOP_FRAC})\t$qhi"
    echo -e "dAF_threshold_PTM_tail_(bottom_${TOP_FRAC})\t$qlo"
    echo -e "SNPs_top_dAF_STM\t$(wc -l < "$D/daf_top_STM.bed")"
    echo -e "SNPs_top_dAF_PTM\t$(wc -l < "$D/daf_top_PTM.bed")"
    echo -e "SNPs_in_top_FST_windows_and_top_dAF_STM\t$(wc -l < "$D/candidates_STM.bed")"
    echo -e "SNPs_in_top_FST_windows_and_top_dAF_PTM\t$(wc -l < "$D/candidates_PTM.bed")"
    echo -e "old_criterion_AF_STM>0.6_PTM<0.3\t$oldS"
    echo -e "old_criterion_AF_PTM>0.6_STM<0.3\t$oldP"
  } > "$D/daf_funnel.tsv"
  column -t -s$'\t' "$D/daf_funnel.tsv" | tee -a "$LOGDIR/pipeline.log" >&2

  # dukungan data di SNP kandidat (pengganti sementara validasi lab): kedalaman & kualitas genotipe
  if [[ -s "$D/candidates_all.bed" ]]; then
    local pf=""; [[ "$(awk 'NR==1' "$AUTO_LIST")" == chr* ]] && pf="chr"
    awk -v p="$pf" '{print p$1"\t"$3}' "$D/candidates_all.bed" > "$D/candidates.regions"
    local fmt='%CHROM\t%POS[\t%GT:%DP]\n'
    grep -q '##FORMAT=<ID=GQ' <(bcftools view -h "$MAD_HQ") && fmt='%CHROM\t%POS[\t%GT:%DP:%GQ]\n'
    { echo -e "chr\tpos\tn_called\tn_missing\tmean_DP\tmin_DP\tmean_GQ\tmin_GQ"
      bcftools query -R "$D/candidates.regions" -f "$fmt" "$MAD_HQ" |
      awk -F'\t' 'BEGIN{OFS="\t"} {c=m=sd=sq=0; mn=1e9; mq=1e9
        for(i=3;i<=NF;i++){split($i,a,":"); if(a[1] ~ /\./){m++; continue}
          c++; sd+=a[2]; if(a[2]<mn)mn=a[2]; if(a[3]!=""){sq+=a[3]; if(a[3]<mq)mq=a[3]}}
        print $1,$2,c,m,(c?sprintf("%.1f",sd/c):"NA"),(c?mn:"NA"),(c&&sq?sprintf("%.1f",sq/c):"NA"),(c&&sq?mq:"NA")}'
    } > "$D/candidate_SNP_genotype_support.tsv"
    awk -F'\t' 'NR>1{n++; dp+=$5; if($6>=8)g8++; if($4==0)nm++} END{printf "candidate_SNPs\t%d\nmean_of_mean_DP\t%.1f\npct_SNPs_all_genotypes_DP>=8\t%.1f\npct_SNPs_no_missing\t%.1f\n", n, dp/n, g8/n*100, nm/n*100}' \
      "$D/candidate_SNP_genotype_support.tsv" > "$D/candidate_support_summary.tsv"
  fi
}

###############################################################################
# 09 SNP SPESIFIK POPULASI + DOWNSAMPLING
###############################################################################
private_count() { # $1 gt.gz  $2 kolom A (koma)  $3 kolom B  -> "tested privA privB shared"
  zcat "$1" | awk -v A="$2" -v B="$3" -v mac="$PRIVATE_MIN_AC" -v cr="$MIN_POP_CALLRATE" '
    BEGIN{na=split(A,a,","); nb=split(B,b,",")}
    { acA=cA=acB=cB=0
      for(i=1;i<=na;i++){g=$(a[i]); if(g!~/\./){cA++; acA+=(substr(g,1,1)=="1")+(substr(g,3,1)=="1")}}
      for(i=1;i<=nb;i++){g=$(b[i]); if(g!~/\./){cB++; acB+=(substr(g,1,1)=="1")+(substr(g,3,1)=="1")}}
      if(cA<na*cr || cB<nb*cr) next
      if(acA+acB==0) next
      t++
      if(acA>=mac && acB==0) pa++; else if(acB>=mac && acA==0) pb++; else if(acA>0 && acB>0) sh++ }
    END{printf "%d\t%d\t%d\t%d\n", t, pa, pb, sh}'
}
down_one() { # $1 replikasi
  local r=$1 W="$OUTDIR/09_private"
  local sel; sel=$(tr ',' '\n' < "$W/cols_STM.txt" | shuffle_ids $((SEED + 1000 + r)) | awk -v n="$(tr ',' '\n' < "$W/cols_PTM.txt" | wc -l)" 'NR<=n' | sort -n | paste -sd,)
  echo -e "$r\t$(private_count "$W/gt.gz" "$sel" "$(cat "$W/cols_PTM.txt")")" > "$W/down_$r.res"
}
export -f private_count down_one

step09() {
  local D="$OUTDIR/09_private"; mkdir -p "$D"; log "09 SNP spesifik populasi + downsampling"
  bcftools query -l "$MAD_HQ" > "$D/samples.txt"
  awk 'NR==FNR{a[$1];next} ($1 in a){print FNR}' "$STM_LIST" "$D/samples.txt" | paste -sd, > "$D/cols_STM.txt"
  awk 'NR==FNR{a[$1];next} ($1 in a){print FNR}' "$PTM_LIST" "$D/samples.txt" | paste -sd, > "$D/cols_PTM.txt"
  bcftools query -f '[%GT\t]\n' "$MAD_HQ" | gzip -1 > "$D/gt.gz"

  export OUTDIR PRIVATE_MIN_AC MIN_POP_CALLRATE SEED
  {
    echo -e "analysis\tnSTM\tnPTM\tmin_AC\tSNPs_tested\tSTM_only\tPTM_only\tshared"
    PRIVATE_MIN_AC=1 private_count "$D/gt.gz" "$(cat "$D/cols_STM.txt")" "$(cat "$D/cols_PTM.txt")" |
      awk -v s="$(wc -l < "$STM_LIST")" -v p="$(wc -l < "$PTM_LIST")" '{print "original_definition\t"s"\t"p"\t1\t"$0}'
    private_count "$D/gt.gz" "$(cat "$D/cols_STM.txt")" "$(cat "$D/cols_PTM.txt")" |
      awk -v s="$(wc -l < "$STM_LIST")" -v p="$(wc -l < "$PTM_LIST")" -v m="$PRIVATE_MIN_AC" '{print "min_AC\t"s"\t"p"\t"m"\t"$0}'
  } > "$D/private_snps.tsv"

  log "  downsampling STM ke n=PTM ($N_DOWNSAMPLE ulangan)"
  seq 1 "$N_DOWNSAMPLE" | xargs -P "$PAR_JOBS" -I{} bash -c 'down_one {}'
  { echo -e "rep\tSNPs_tested\tSTM_only\tPTM_only\tshared"; cat "$D"/down_*.res | sort -k1,1n; } > "$D/downsampling_reps.tsv"
  rm -f "$D"/down_*.res
  awk -F'\t' 'NR>1{for(i=2;i<=5;i++){s[i]+=$i; ss[i]+=$i*$i}; n++}
    END{split("SNPs_tested STM_only PTM_only shared",h," ");
        for(i=2;i<=5;i++){m=s[i]/n; sd=sqrt((ss[i]-n*m*m)/(n>1?n-1:1)); printf "balanced_downsampling_mean_sd\t%s\t%.0f\t%.0f\n", h[i-1], m, sd}}' \
    "$D/downsampling_reps.tsv" > "$D/downsampling_summary.tsv"
  cat "$D/private_snps.tsv" "$D/downsampling_summary.tsv" | tee -a "$LOGDIR/pipeline.log" >&2
  rm -f "$D/gt.gz"
}

###############################################################################
# 10 ROH (TANPA LD PRUNING)
###############################################################################
roh_run() { # $1 bfile $2 out
  plink --bfile "$1" --chr-set 29 --allow-extra-chr --homozyg \
    --homozyg-window-snp "$ROH_WINDOW_SNP" --homozyg-snp "$ROH_SNP" --homozyg-kb "$ROH_KB" \
    --homozyg-density "$ROH_DENSITY" --homozyg-gap "$ROH_GAP" --homozyg-window-missing "$ROH_WINDOW_MISSING" \
    --homozyg-window-threshold "$ROH_WINDOW_THRESHOLD" --homozyg-window-het "$ROH_WINDOW_HET" \
    --out "$2" >/dev/null 2>&1
}
step10() {
  local D="$OUTDIR/10_roh"; mkdir -p "$D"; log "10 ROH tanpa LD pruning"
  roh_run "$MAD_HQ_BED" "$D/roh_HQ"
  local AL; AL=$(cat "$OUTDIR/00_setup/autosome_length_bp.txt")
  local U="$OUTDIR/05_kinship/unrelated_all.txt"; [[ -f "$U" ]] || U="NA"
  Rscript "$RDIR/roh_stats.R" "$D/roh_HQ.hom" "$MAD_HQ_BED.fam" "$SINFO" "$AL" "$U" "$D/roh_HQ" > "$LOGDIR/roh_stats.log" 2>&1 \
    || log "  PERINGATAN: roh_stats.R gagal"
  if [[ "$ROH_COMPARE_PRUNED" == "1" ]]; then
    roh_run "$MAD_PRUNED" "$D/roh_pruned_OLD"
    Rscript "$RDIR/roh_stats.R" "$D/roh_pruned_OLD.hom" "$MAD_PRUNED.fam" "$SINFO" "$AL" "$U" "$D/roh_pruned_OLD" > "$LOGDIR/roh_stats_old.log" 2>&1 || true
  fi
  # sensitivitas parameter ROH (R2: justifikasi parameter untuk data WGS)
  echo -e "set\tID\tn_ROH\ttotal_kb\tFROH" > "$D/roh_sensitivity_per_individual.tsv"
  for S in $ROH_SENS_SETS; do
    IFS=: read -r nm ws sn kb de ga wm wt wh <<< "$S"
    plink --bfile "$MAD_HQ_BED" --chr-set 29 --allow-extra-chr --homozyg --homozyg-window-snp "$ws" --homozyg-snp "$sn" \
      --homozyg-kb "$kb" --homozyg-density "$de" --homozyg-gap "$ga" --homozyg-window-missing "$wm" \
      --homozyg-window-threshold "$wt" --homozyg-window-het "$wh" --out "$D/sens_$nm" >/dev/null 2>&1
    awk -v s="$nm" -v L="$AL" 'NR>1{printf "%s\t%s\t%d\t%.1f\t%.5f\n", s, $2, $4, $5, $5*1000/L}' "$D/sens_$nm.hom.indiv" >> "$D/roh_sensitivity_per_individual.tsv"
  done
  Rscript "$RDIR/roh_sensitivity.R" "$D/roh_sensitivity_per_individual.tsv" "$SINFO" "$D/roh_sensitivity" > "$LOGDIR/roh_sens.log" 2>&1 || log "  PERINGATAN: roh_sensitivity.R gagal"
  [[ -f "$D/roh_HQ_group_summary.tsv" ]] && column -t -s$'\t' "$D/roh_HQ_group_summary.tsv" | tee -a "$LOGDIR/pipeline.log" >&2 || true
}

###############################################################################
# 11 ROH ISLAND + OVERLAP F_ST
###############################################################################
step11() {
  local D="$OUTDIR/11_islands"; mkdir -p "$D"; log "11 ROH island multi-ambang"
  local HOM="$OUTDIR/10_roh/roh_HQ.hom" F="$OUTDIR/07_fst/fst_top_regions.bed"
  bedtools makewindows -g "$GENOME" -w "$ISLAND_WIN" | sort -k1,1 -k2,2n > "$D/windows.bed"
  echo -e "group\tthreshold\tn_individuals_required\tn_islands\ttotal_Mb\tbp_overlap_FST_top\tperm_mean_overlap\tperm_p" > "$D/island_robustness.tsv"
  for P in STM PTM; do
    local L n; [[ $P == STM ]] && L="$STM_LIST" || L="$PTM_LIST"; n=$(wc -l < "$L")
    awk 'NR==FNR{a[$1];next} FNR>1 && ($2 in a){c=$4; sub(/^chr/,"",c); print c"\t"$7-1"\t"$8"\t"$2}' "$L" "$HOM" |
      sort -k1,1 -k2,2n > "$D/roh_$P.bed"
    # frekuensi = proporsi individu yang memiliki ROH di window
    bedtools intersect -a "$D/windows.bed" -b "$D/roh_$P.bed" -wa -wb |
      awk -v n="$n" '{k=$1"\t"$2"\t"$3; if(!((k,$7) in s)){s[k,$7]; c[k]++}} END{for(k in c) printf "%s\t%d\t%.4f\n",k,c[k],c[k]/n}' |
      sort -k1,1 -k2,2n > "$D/roh_freq_$P.bed"
    local q99; q99=$(cut -f5 "$D/roh_freq_$P.bed" | sort -g | awk '{a[NR]=$1} END{i=int(NR*0.99); if(i<1)i=1; print a[i]}')
    for T in $ISLAND_THRESHOLDS "top1pct:$q99"; do
      local thr=${T#top1pct:} lab=$T
      awk -v t="$thr" '$5>=t' "$D/roh_freq_$P.bed" | bedtools merge -i - -c 5 -o max > "$D/islands_${P}_${lab%%:*}.bed" || true
      local I="$D/islands_${P}_${lab%%:*}.bed" ni mb ov pm pp
      ni=$(wc -l < "$I"); mb=$(awk '{s+=$3-$2} END{printf "%.2f", s/1e6}' "$I")
      if [[ "$ni" -gt 0 && -s "$F" ]]; then
        ov=$(bedtools intersect -a "$I" -b "$F" | awk '{s+=$3-$2} END{print s+0}')
        read -r pm pp < <(for s in $(seq 1 "$N_SHUFFLE"); do
             bedtools shuffle -i "$I" -g "$GENOME" -chrom -noOverlapping -seed "$s" | sort -k1,1 -k2,2n |
             bedtools intersect -a - -b "$F" | awk '{s+=$3-$2} END{print s+0}'; done |
           awk -v o="$ov" '{s+=$1; if($1>=o)g++} END{printf "%.0f %.4f\n", s/NR, (g+1)/(NR+1)}')
      else ov=0; pm=NA; pp=NA; fi
      echo -e "$P\t$lab\t$(awk -v t="$thr" -v n="$n" 'BEGIN{x=t*n; printf "%d", (x==int(x))?x:int(x)+1}')\t$ni\t$mb\t$ov\t$pm\t$pp" >> "$D/island_robustness.tsv"
    done
  done
  column -t -s$'\t' "$D/island_robustness.tsv" | tee -a "$LOGDIR/pipeline.log" >&2
}

###############################################################################
# 12 LEAVE-ONE-OUT F_ST
###############################################################################
loo_one() { # $1 ID sampel
  local id=$1 W="$OUTDIR/12_loo"
  grep -vx "$id" "$STM_LIST" > "$W/$id.stm"; grep -vx "$id" "$PTM_LIST" > "$W/$id.ptm"
  fst_win "$MAD_MAF" "$W/$id.stm" "$W/$id.ptm" "$W/$id"
  local q; read -r q _ _ < <(fst_q "$W/$id.windowed.weir.fst")
  fst_topset "$W/$id.windowed.weir.fst" "$q" | sort -u > "$W/$id.top"
  local a b i
  a=$(wc -l < "$W/full.top"); b=$(wc -l < "$W/$id.top"); i=$(comm -12 "$W/full.top" "$W/$id.top" | wc -l)
  local grp; grp=$(grep -qx "$id" "$STM_LIST" && echo STM || echo PTM)
  awk -v id="$id" -v g="$grp" -v q="$q" -v a="$a" -v b="$b" -v i="$i" 'BEGIN{printf "%s\t%s\t%s\t%d\t%.3f\t%.3f\n", id,g,q,b,i/a,i/(a+b-i)}' > "$W/$id.res"
  rm -f "$W/$id.windowed.weir.fst" "$W/$id.log" "$W/$id.stm" "$W/$id.ptm"
}
export -f loo_one fst_topset

step12() {
  local D="$OUTDIR/12_loo"; mkdir -p "$D"; log "12 leave-one-out F_ST"
  local FW="$OUTDIR/07_fst/fst_STM_PTM.windowed.weir.fst"
  local q; q=$(awk '$1=="threshold_weighted_FST"{print $2}' "$OUTDIR/07_fst/fst_threshold.tsv")
  fst_topset "$FW" "$q" | sort -u > "$D/full.top"
  export OUTDIR MAD_MAF STM_LIST PTM_LIST FST_WIN FST_STEP FST_MIN_SNP TOP_FRAC
  cat "$STM_LIST" "$PTM_LIST" | xargs -P "$PAR_JOBS" -I{} bash -c 'loo_one {}'
  { echo -e "removed_ID\tgroup\tthreshold\tn_top_windows\tfrac_full_top_retained\tjaccard"; cat "$D"/*.res; } > "$D/loo_summary.tsv"
  rm -f "$D"/*.res
  awk -F'\t' 'NR>1{s+=$5; if(min==""||$5<min){min=$5; id=$1}} END{printf "LOO: rata-rata top window dipertahankan = %.3f; terendah %.3f (tanpa %s)\n", s/(NR-1), min, id}' \
    "$D/loo_summary.tsv" | tee "$D/loo_overview.txt" | tee -a "$LOGDIR/pipeline.log" >&2
  # window inti: top di semua run LOO
  cp "$D/full.top" "$D/core.top"
  for f in "$D"/*.top; do [[ "$f" == *full.top || "$f" == *core.top ]] && continue; comm -12 "$D/core.top" "$f" > "$D/core.tmp"; mv "$D/core.tmp" "$D/core.top"; done
  echo "window top yang bertahan di semua LOO: $(wc -l < "$D/core.top") dari $(wc -l < "$D/full.top")" | tee -a "$D/loo_overview.txt" >&2
}

###############################################################################
# 13 PHASING + XP-EHH
###############################################################################
step13() {
  local D="$OUTDIR/13_xpehh"; mkdir -p "$D/phased"; log "13 phasing Beagle + XP-EHH"
  [[ -f "$BEAGLE_JAR" ]] || { log "  beagle.jar tidak ada, step 13 dilewati"; return 0; }
  need java
  while read -r c; do
    local cc; cc=$(echo "$c" | nochr)
    [[ -f "$D/phased/STM.chr$cc.vcf.gz" ]] && continue
    # Beagle menolak GT missing haploid "." (hasil filter genotipe) di sampel diploid -> jadikan "./."
    bcftools view -r "$c" "$MAD_MAF" |
      awk 'BEGIN{FS=OFS="\t"} /^#/{print; next} {for(i=10;i<=NF;i++) if($i=="." || substr($i,1,2)==".:") $i="./." substr($i,2); print}' |
      bgzip -c > "$TMP/chr$cc.vcf.gz"; idx "$TMP/chr$cc.vcf.gz"
    local mapopt=""; [[ -n "$GENETIC_MAP" && -f "$GENETIC_MAP" ]] && mapopt="map=$GENETIC_MAP"
    java -Xmx"$BEAGLE_MEM" -jar "$BEAGLE_JAR" gt="$TMP/chr$cc.vcf.gz" out="$D/phased/all.chr$cc" \
         nthreads="$THREADS" seed="$SEED" $mapopt > "$LOGDIR/beagle_chr$cc.log" 2>&1
    idx "$D/phased/all.chr$cc.vcf.gz"
    bcftools view -S "$STM_LIST" "$D/phased/all.chr$cc.vcf.gz" -Oz -o "$D/phased/STM.chr$cc.vcf.gz"
    bcftools view -S "$PTM_LIST" "$D/phased/all.chr$cc.vcf.gz" -Oz -o "$D/phased/PTM.chr$cc.vcf.gz"
    rm -f "$TMP/chr$cc.vcf.gz"*
  done < "$AUTO_LIST"
  # shortcut: thinning 1 SNP/kb (maxAF) setelah phasing; 29 jta SNP penuh butuh >2 hari di scan_hh
  mkdir -p "$D/thin"
  while read -r c; do
    local cc; cc=$(echo "$c" | nochr)
    [[ -f "$D/thin/PTM.chr$cc.vcf.gz" ]] && continue
    bcftools +prune -w 1kb -n 1 "$D/phased/all.chr$cc.vcf.gz" -Oz -o "$D/thin/all.chr$cc.vcf.gz"; idx "$D/thin/all.chr$cc.vcf.gz"
    bcftools view -S "$STM_LIST" "$D/thin/all.chr$cc.vcf.gz" -Oz -o "$D/thin/STM.chr$cc.vcf.gz"
    bcftools view -S "$PTM_LIST" "$D/thin/all.chr$cc.vcf.gz" -Oz -o "$D/thin/PTM.chr$cc.vcf.gz"
  done < "$AUTO_LIST"
  log "  SNP setelah thinning: $(for f in "$D"/thin/all.chr*.vcf.gz; do bcftools index -n "$f"; done | awk '{s+=$1} END{print s}')"
  Rscript "$RDIR/xpehh.R" "$D/thin" "$D" "$THREADS" > "$LOGDIR/xpehh.log" 2>&1 || die "xpehh.R gagal (lihat $LOGDIR/xpehh.log)"
  # overlap XP-EHH dengan region F_ST top
  for P in STM PTM; do
    [[ -s "$D/xpehh_regions_$P.bed" ]] || continue
    echo -e "$P\tXP-EHH_regions\t$(wc -l < "$D/xpehh_regions_$P.bed")\toverlapping_FST_top_regions\t$(bedtools intersect -u -a "$D/xpehh_regions_$P.bed" -b "$OUTDIR/07_fst/fst_top_regions.bed" | wc -l)"
  done > "$D/xpehh_fst_overlap.tsv"
  cat "$D/xpehh_fst_overlap.tsv" >&2 || true
  # uji peluang acak: region XP-EHH diacak dalam kromosom yang sama (panjang tetap), 1000x
  { echo -e "group\tobserved\tnull_mean\tnull_95pct\tp_perm\tfold"
    for P in STM PTM; do
      [[ -s "$D/xpehh_regions_$P.bed" ]] || continue
      local obs; obs=$(bedtools intersect -u -a "$D/xpehh_regions_$P.bed" -b "$OUTDIR/07_fst/fst_top_regions.bed" | wc -l)
      for i in $(seq 1 1000); do
        bedtools shuffle -i "$D/xpehh_regions_$P.bed" -g "$OUTDIR/00_setup/autosomes.genome" -chrom -seed $((SEED + i)) |
          bedtools intersect -u -a - -b "$OUTDIR/07_fst/fst_top_regions.bed" | wc -l
      done | sort -n | awk -v P="$P" -v o="$obs" '{v[NR]=$1; s+=$1; if($1>=o) k++}
        END{m=s/NR; printf "%s\t%d\t%.1f\t%d\t%.4f\t%.2f\n", P, o, m, v[int(NR*0.95)], (k+1)/(NR+1), o/m}'
    done; } > "$D/xpehh_fst_overlap_perm.tsv"
  cat "$D/xpehh_fst_overlap_perm.tsv" >&2 || true
}

###############################################################################
# 14 ANOTASI GEN PER REGION
###############################################################################
annot_regions() { # $1 bed region (chr start end ...)  $2 out.tsv  -> overlap genes + nearest gene & jarak
  local in=$1 out=$2
  [[ -s "$in" ]] || { : > "$out"; return 0; }
  sort -k1,1 -k2,2n "$in" | cut -f1-3 | uniq > "$TMP/r.bed"
  bedtools window -a "$TMP/r.bed" -b "$GENES_BED" -w "$GENE_FLANK" |
    awk '{k=$1"\t"$2"\t"$3; g[k]=(k in g)?g[k]","$7:$7} END{for(k in g) print k"\t"g[k]}' | sort -k1,1 -k2,2n > "$TMP/ov.tsv"
  bedtools closest -a "$TMP/r.bed" -b "$GENES_BED" -d -t first |
    awk '{print $1"\t"$2"\t"$3"\t"$7"\t"$8"\t"$NF}' > "$TMP/cl.tsv"
  { echo -e "chr\tstart\tend\tlength_kb\tgenes_overlapping\tnearest_gene\tnearest_gene_id\tdistance_bp"
    awk -F'\t' 'NR==FNR{o[$1"\t"$2"\t"$3]=$4; next}
      {k=$1"\t"$2"\t"$3; printf "%s\t%s\t%s\t%.1f\t%s\t%s\t%s\t%s\n",$1,$2,$3,($3-$2)/1000,(k in o)?o[k]:"-",$4,$5,$6}' "$TMP/ov.tsv" "$TMP/cl.tsv"
  } > "$out"
}
step14() {
  local D="$OUTDIR/14_annotation"; mkdir -p "$D"; log "14 anotasi gen"
  [[ -s "$GENES_BED" ]] || { log "  PERINGATAN: GTF/genes.bed belum ada -> step 14 dilewati (unduh GTF, jalankan FORCE=1 step 00 14 15)"; return 0; }
  local F="$OUTDIR/07_fst" A="$OUTDIR/08_daf"

  # region F_ST top + arah berdasarkan SNP dAF di dalamnya
  bedtools intersect -a "$F/fst_top_regions.bed" -b "$A/candidates_STM.bed" -c > "$TMP/s.bed"
  bedtools intersect -a "$F/fst_top_regions.bed" -b "$A/candidates_PTM.bed" -c > "$TMP/p.bed"
  paste "$TMP/s.bed" <(cut -f7 "$TMP/p.bed") |
    awk 'BEGIN{OFS="\t"} {d=($7>0&&$8>0)?"both":($7>0)?"STM":($8>0)?"PTM":"none"; print $1,$2,$3,$4,$5,$7,$8,d}' > "$D/fst_regions_direction.bed"
  annot_regions "$D/fst_regions_direction.bed" "$TMP/ann.tsv"
  { echo -e "chr\tstart\tend\tmax_weighted_FST\tn_windows\tn_dAF_SNP_STM\tn_dAF_SNP_PTM\tdirection\tlength_kb\tgenes_overlapping\tnearest_gene\tnearest_gene_id\tdistance_bp"
    awk -F'\t' 'NR==FNR{if(FNR>1)a[$1"\t"$2"\t"$3]=$4"\t"$5"\t"$6"\t"$7"\t"$8; next}
      {k=$1"\t"$2"\t"$3; print $0"\t"((k in a)?a[k]:"NA\t-\tNA\tNA\tNA")}' "$TMP/ann.tsv" "$D/fst_regions_direction.bed" |
      sort -t$'\t' -k4,4gr
  } > "$D/Table1_candidate_regions.tsv"

  # kandidat SNP -> gen terdekat + jarak (pengganti 'SNP F_ST tertinggi per gen')
  for P in STM PTM; do
    [[ -s "$A/candidates_$P.bed" ]] || continue
    { echo -e "chr\tpos\tdAF\tgroup\tnearest_gene\tgene_id\tdistance_bp"
      sort -k1,1 -k2,2n "$A/candidates_$P.bed" | bedtools closest -a - -b "$GENES_BED" -d -t first |
        awk 'BEGIN{OFS="\t"} {print $1,$3,$4,$5,$9,$10,$NF}'; } > "$D/candidate_SNPs_${P}_nearest_gene.tsv"
  done

  # ROH island (ambang 0.5 & top1%) dan XP-EHH
  for f in "$OUTDIR"/11_islands/islands_*_0.5.bed "$OUTDIR"/11_islands/islands_*_top1pct.bed "$OUTDIR"/13_xpehh/xpehh_regions_*.bed; do
    [[ -s "$f" ]] && annot_regions "$f" "$D/$(basename "${f%.bed}")_genes.tsv"
  done

  # daftar gen untuk enrichment (Ensembl ID) + background eksplisit
  for P in STM PTM; do
    awk -v p="$P" '$8==p||$8=="both"' "$D/fst_regions_direction.bed" | cut -f1-3 |
      bedtools window -a - -b "$GENES_BED" -w "$GENE_FLANK" | awk '$9=="protein_coding"{print $8}' | sort -u > "$D/genes_$P.ensembl.txt"
  done
  cut -f1-3 "$F/fst_top_regions.bed" | bedtools window -a - -b "$GENES_BED" -w "$GENE_FLANK" | awk '$9=="protein_coding"{print $8}' | sort -u > "$D/genes_allTopFST.ensembl.txt"
  cut -f1-3 "$F/fst_all_windows.bed" | bedtools merge -i - | bedtools intersect -u -a "$GENES_BED" -b - |
    awk '$6=="protein_coding"{print $5}' | sort -u > "$D/background_tested_genes.ensembl.txt"
  for P in STM PTM; do
    local IB="$OUTDIR/11_islands/islands_${P}_${ISLAND_ENRICH_THR}.bed"
    [[ -s "$IB" ]] && cut -f1-3 "$IB" | bedtools window -a - -b "$GENES_BED" -w "$GENE_FLANK" | awk '$9=="protein_coding"{print $8}' | sort -u > "$D/genes_ROHisland_$P.ensembl.txt"
  done
  { echo -e "gene_set\tn_genes"
    for f in "$D"/genes_*.ensembl.txt "$D/background_tested_genes.ensembl.txt"; do echo -e "$(basename "$f" .ensembl.txt)\t$(wc -l < "$f")"; done; } > "$D/gene_set_sizes.tsv"
  column -t "$D/gene_set_sizes.tsv" | tee -a "$LOGDIR/pipeline.log" >&2
  vep_annotate || log "  PERINGATAN: VEP gagal (lihat $LOGDIR/vep_*.log)"
}

vep_run() { # $1 vcf.gz  $2 out prefix -> $2.vep.tsv + $2.impact.tsv  (CSQ yang ada bila tersedia, selain itu jalankan VEP)
  if [[ "${CSQ_MODE:-0}" == "1" ]]; then
    local IN="$1"
    if [[ -n "${CSQ_SRC:-}" ]]; then
      bcftools annotate -a "$CSQ_SRC" -c INFO/CSQ "$1" -Oz -o "$2.csq.vcf.gz"; idx "$2.csq.vcf.gz"; IN="$2.csq.vcf.gz"
      echo -e "set\tSNPs\twith_CSQ\n$(basename "$2")\t$(nvar "$IN")\t$(bcftools view -H -i 'INFO/CSQ!="."' "$IN" | wc -l)" > "$2.csq_coverage.tsv"
    fi
    { echo "#Uploaded_variation\tLocation\tAllele\tConsequence\tIMPACT\tSYMBOL\tGene"
      bcftools +split-vep "$IN" -s worst -f '%CHROM:%POS\t%CHROM:%POS\t%ALT\t%Consequence\t%IMPACT\t%SYMBOL\t%Gene\n' 2> "$LOGDIR/splitvep_$(basename "$2").log"
    } > "$2.vep.tsv"
    awk -F'\t' '!/^#/{c[$5]++} END{print "IMPACT\tCOUNT"; for(k in c) print k"\t"c[k]}' "$2.vep.tsv" > "$2.impact.tsv"
    return 0
  fi
  "$VEP_BIN" -i "$1" -o "$2.vep.tsv" --tab --cache --offline --dir_cache "$VEP_CACHE" --species bos_taurus \
    --cache_version "$VEP_CACHE_VERSION" --fork "$THREADS" --buffer_size 20000 --pick --symbol --no_stats --force_overwrite \
    --fields "Uploaded_variation,Location,Allele,Consequence,IMPACT,SYMBOL,Gene" > "$LOGDIR/vep_$(basename "$2").log" 2>&1
  awk -F'\t' '!/^#/{c[$5]++} END{print "IMPACT\tCOUNT"; for(k in c) print k"\t"c[k]}' "$2.vep.tsv" > "$2.impact.tsv"
}
vep_annotate() { # anotasi fungsional VEP (opsional): SNP kandidat + SNP spesifik STM/PTM + bersama
  CSQ_MODE=0; CSQ_SRC=""
  if grep -q '##INFO=<ID=CSQ' <(bcftools view -h "$MAD_HQ"); then
    CSQ_MODE=1; log "  VCF Madura sudah berisi anotasi VEP (INFO/CSQ) -> dibaca dengan bcftools +split-vep"
  elif [[ -n "${VEP_BIN:-}" && -x "${VEP_BIN:-/nonexistent}" && -n "${VEP_CACHE:-}" && -d "${VEP_CACHE:-/nonexistent}" ]]; then
    log "  VEP dijalankan: $VEP_BIN (cache $VEP_CACHE, versi $VEP_CACHE_VERSION)"
  else
    # cadangan: gabungkan INFO/CSQ dari VCF lama beranotasi VEP, lalu salin ke set SNP baru
    local olds=() f
    while IFS= read -r -d '' f; do olds+=("$f"); done < <(find "$DATA_DIR" -path "$DATA_DIR/${VEP_ANNOT_GLOB}" -print0 2>/dev/null)
    if [[ ${#olds[@]} -eq 0 ]]; then log "  tidak ada INFO/CSQ, program VEP, maupun VCF lama beranotasi -> anotasi VEP dilewati"; return 0; fi
    local VDx="$OUTDIR/14_annotation/vep"; mkdir -p "$VDx"
    log "  program vep tidak ditemukan -> INFO/CSQ disalin dari ${#olds[@]} VCF lama beranotasi VEP (situs yang tidak ada di file lama tidak teranotasi)"
    for f in "${olds[@]}"; do
      bcftools view -G -Ou "$f" | bcftools annotate -x ^INFO/CSQ -Oz -o "$VDx/old_$(basename "$f")"; idx "$VDx/old_$(basename "$f")"
    done
    bcftools concat -a -D "$VDx"/old_*.vcf.gz -Ou | bcftools sort -Oz -o "$VDx/old_csq_sites.vcf.gz"; idx "$VDx/old_csq_sites.vcf.gz"
    CSQ_MODE=1; CSQ_SRC="$VDx/old_csq_sites.vcf.gz"
  fi
  local VD="$OUTDIR/14_annotation/vep"; mkdir -p "$VD"; local A="$OUTDIR/08_daf"
  local pf=""; [[ "$(awk 'NR==1' "$AUTO_LIST")" == chr* ]] && pf="chr"
  if [[ -s "$A/candidates_all.bed" ]]; then
    awk -v p="$pf" '{print p$1"\t"$3}' "$A/candidates_all.bed" > "$VD/cand.regions"
    bcftools view -R "$VD/cand.regions" "$MAD_MAF" -Oz -o "$VD/candidates.vcf.gz"; idx "$VD/candidates.vcf.gz"
    log "  VEP: SNP kandidat"; vep_run "$VD/candidates.vcf.gz" "$VD/candidates"
    awk -F'\t' 'NR==FNR{k=$1":"$3; d[k]=$5; daf[k]=$4; next} !/^#/{split($2,a,"[:-]"); c=a[1]; sub(/^chr/,"",c); k=c":"a[2];
         print c"\t"a[2]"\t"((k in d)?d[k]:"NA")"\t"((k in daf)?daf[k]:"NA")"\t"$4"\t"$5"\t"$6"\t"$7}' \
      "$A/candidates_all.bed" "$VD/candidates.vep.tsv" | sort -u | sort -k1,1n -k2,2n |
      { echo -e "chr\tpos\tdirection\tdAF\tconsequence\timpact\tsymbol\tgene_id"; cat; } > "$VD/candidate_SNPs_VEP.tsv"
  fi
  [[ "${VEP_PRIVATE:-1}" == "1" ]] || return 0
  local G="$VD/groups.txt" nS nP aS aP st ex
  { awk '{print $1"\tSTM"}' "$STM_LIST"; awk '{print $1"\tPTM"}' "$PTM_LIST"; } > "$G"
  nS=$(wc -l < "$STM_LIST"); nP=$(wc -l < "$PTM_LIST")
  aS=$(awk -v n="$nS" -v c="$MIN_POP_CALLRATE" 'BEGIN{x=2*n*c; print (x==int(x))?x:int(x)+1}')
  aP=$(awk -v n="$nP" -v c="$MIN_POP_CALLRATE" 'BEGIN{x=2*n*c; print (x==int(x))?x:int(x)+1}')
  bcftools +fill-tags "$MAD_HQ" -Ou -- -S "$G" -t AC,AN |
    bcftools view -i "INFO/AN_STM>=$aS && INFO/AN_PTM>=$aP" -Oz -o "$VD/hq_groups.vcf.gz"; idx "$VD/hq_groups.vcf.gz"
  local sets=(STM_specific PTM_specific); [[ "${VEP_SHARED:-1}" == "1" ]] && sets+=(shared)
  for st in "${sets[@]}"; do
    case $st in STM_specific) ex="INFO/AC_STM>=$PRIVATE_MIN_AC && INFO/AC_PTM==0";;
                PTM_specific) ex="INFO/AC_PTM>=$PRIVATE_MIN_AC && INFO/AC_STM==0";;
                shared)       ex="INFO/AC_STM>0 && INFO/AC_PTM>0";; esac
    bcftools view -i "$ex" "$VD/hq_groups.vcf.gz" -Oz -o "$VD/$st.vcf.gz"; idx "$VD/$st.vcf.gz"
    log "  VEP: $st ($(nvar "$VD/$st.vcf.gz") SNP)"; vep_run "$VD/$st.vcf.gz" "$VD/$st"
    gzip -f "$VD/$st.vep.tsv"
    rm -f -- "${VD:?}/${st:?}.vcf.gz" "${VD:?}/${st:?}.vcf.gz.tbi"
  done
  rm -f -- "${VD:?}/hq_groups.vcf.gz" "${VD:?}/hq_groups.vcf.gz.tbi"
}

###############################################################################
# 15 ENRICHMENT (FDR)
###############################################################################
step15() {
  local D="$OUTDIR/15_enrichment"; mkdir -p "$D"; log "15 enrichment GO/KEGG (BH-FDR)"
  local A="$OUTDIR/14_annotation"
  [[ -s "$A/background_tested_genes.ensembl.txt" ]] || { log "  step 14 belum menghasilkan daftar gen -> step 15 dilewati"; return 0; }
  Rscript "$RDIR/enrichment.R" "$A/background_tested_genes.ensembl.txt" "$D" \
     "STM=$A/genes_STM.ensembl.txt" "PTM=$A/genes_PTM.ensembl.txt" "allTopFST=$A/genes_allTopFST.ensembl.txt" \
     $( [[ -s "$A/genes_ROHisland_STM.ensembl.txt" ]] && echo "ROHisland_STM=$A/genes_ROHisland_STM.ensembl.txt" ) \
     $( [[ -s "$A/genes_ROHisland_PTM.ensembl.txt" ]] && echo "ROHisland_PTM=$A/genes_ROHisland_PTM.ensembl.txt" ) \
     > "$LOGDIR/enrichment.log" 2>&1 || log "  PERINGATAN: enrichment.R gagal; daftar gen + background bisa diunggah ke DAVID (laporkan Benjamini)"
  cp "$A"/genes_*.ensembl.txt "$A/background_tested_genes.ensembl.txt" "$D/" 2>/dev/null || true
}

###############################################################################
# 16 LAPORAN RINGKAS
###############################################################################
step16() {
  local R="$OUTDIR/REVISION_RESULTS.md"; log "16 menyusun $R"
  sec() { local t=$1 f=$2; [[ -s "$f" ]] || return 0; echo -e "\n## $t\n\nFile: \`${f#"$OUTDIR"/}\`\n\n\`\`\`"; cat "$f"; echo '```'; }
  {
    echo "# Ringkasan hasil analisis revisi (dibuat $(date '+%F %T'))"
    sec "Sampel yang dipakai"                       "$OUTDIR/00_setup/samples_used.tsv"
    sec "Kedalaman per sampel dari VCF (per kelompok)" "$OUTDIR/01_bamqc/per_group_depth_from_VCF.tsv"
    sec "Kedalaman per sampel dari VCF"            "$OUTDIR/01_bamqc/per_sample_depth_from_VCF.tsv"
    sec "QC BAM per kelompok"                      "$OUTDIR/01_bamqc/per_group_bam_qc.tsv"
    sec "Jumlah SNP per tahap filter"               "$D02/filter_counts.tsv"
    sec "QC VCF per sampel"                         "$D02/per_sample_vcf_qc.tsv"
    sec "QC per VCF (SNP, Ts/Tv, QUAL, DP, missing, MAF, densitas)" "$OUTDIR/17_vcfqc/vcf_qc_summary_all.tsv"
    sec "Jumlah SNP per kromosom per VCF"           "$OUTDIR/17_vcfqc/snps_per_chrom_wide.tsv"
    sec "QC per sampel: ringkasan per tahap & kelompok" "$OUTDIR/17_vcfqc/per_sample_qc_group_summary.tsv"
    sec "Harmonisasi dataset"                       "$OUTDIR/03_harmonize/harmonization_counts.tsv"
    sec "Evaluasi liftover indicine (ringkasan)"    "$OUTDIR/03_harmonize/liftover_eval/liftover_summary.tsv"
    sec "Liftover per kromosom"                     "$OUTDIR/03_harmonize/liftover_eval/liftover_per_chrom.tsv"
    sec "Liftover per kelas MAF"                    "$OUTDIR/03_harmonize/liftover_eval/liftover_by_maf.tsv"
    sec "Liftover: cek REF ARS-UCD2.0"              "$OUTDIR/03_harmonize/liftover_eval/refcheck_post_ARS-UCD2.0.tsv"
    sec "Liftover: konkordansi alel dengan Madura"  "$OUTDIR/03_harmonize/liftover_eval/overlap_with_Madura.tsv"
    sec "Karakter dataset (missing/phased/imputed)" "$OUTDIR/03_harmonize/dataset_character.tsv"
    sec "Diagnostik batch per sumber data"          "$OUTDIR/03_harmonize/batch_group_stats.tsv"
    sec "PCA: % varians (global, irisan situs)"     "$OUTDIR/04_structure/pca_global_common_variance.tsv"
    sec "PCA: % varians (Madura)"                   "$OUTDIR/04_structure/pca_madura_variance.tsv"
    sec "PCA: uji batch (PERMANOVA/korelasi PC)"    "$OUTDIR/04_structure/pca_global_common_batch_test.tsv"
    sec "ADMIXTURE CV error"                        "$OUTDIR/04_structure/admixture_global/cv_summary.tsv"
    sec "ADMIXTURE konsistensi replikasi"           "$OUTDIR/04_structure/admixture_global/replicate_consistency.tsv"
    sec "Kekerabatan: pasangan"                     "$OUTDIR/05_kinship/related_pairs.tsv"
    sec "Kekerabatan: ringkasan"                    "$OUTDIR/05_kinship/kinship_summary.tsv"
    sec "Keragaman genetik"                         "$OUTDIR/06_diversity/diversity_summary.tsv"
    sec "LD decay & Ne historis"                    "$OUTDIR/06_diversity/ne_historical.tsv"
    sec "Software versions"                         "$OUTDIR/00_setup/software_versions.tsv"
    sec "F_ST: ambang dan jumlah window"            "$OUTDIR/07_fst/fst_threshold.tsv"
    sec "F_ST: distribusi"                          "$OUTDIR/07_fst/fst_distribution.tsv"
    sec "F_ST: null model permutasi"                "$OUTDIR/07_fst/permutation_summary.tsv"
    sec "F_ST: tanpa kerabat"                       "$OUTDIR/07_fst/fst_unrelated_overlap.tsv"
    sec "F_ST: jantan vs betina"                    "$OUTDIR/07_fst/fst_sex_comparison.tsv"
    sec "dAF funnel"                                "$OUTDIR/08_daf/daf_funnel.tsv"
    sec "Dukungan genotipe SNP kandidat"            "$OUTDIR/08_daf/candidate_support_summary.tsv"
    sec "SNP spesifik populasi"                     "$OUTDIR/09_private/private_snps.tsv"
    sec "SNP spesifik: downsampling"                "$OUTDIR/09_private/downsampling_summary.tsv"
    sec "ROH per kelompok (tanpa pruning)"          "$OUTDIR/10_roh/roh_HQ_group_summary.tsv"
    sec "ROH kelas panjang"                         "$OUTDIR/10_roh/roh_HQ_class_summary.tsv"
    sec "F_ROH uji statistik"                       "$OUTDIR/10_roh/roh_HQ_tests.tsv"
    sec "ROH versi lama (LD-pruned) pembanding"     "$OUTDIR/10_roh/roh_pruned_OLD_group_summary.tsv"
    sec "ROH sensitivitas parameter"                "$OUTDIR/10_roh/roh_sensitivity_summary.tsv"
    sec "ROH: PLINK vs bcftools roh (suplemen)"     "$OUTDIR/22_bcftools_roh/TableS_ROH_plink_vs_bcftools.tsv"
    sec "ROH bcftools roh per kelompok"             "$OUTDIR/22_bcftools_roh/bcfroh_group_summary.tsv"
    sec "ROH island multi-ambang + overlap F_ST"    "$OUTDIR/11_islands/island_robustness.tsv"
    sec "Leave-one-out"                             "$OUTDIR/12_loo/loo_overview.txt"
    sec "XP-EHH vs F_ST"                            "$OUTDIR/13_xpehh/xpehh_fst_overlap.tsv"
    sec "XP-EHH vs F_ST (permutasi)"                "$OUTDIR/13_xpehh/xpehh_fst_overlap_perm.tsv"
    sec "Ukuran gene set"                           "$OUTDIR/14_annotation/gene_set_sizes.tsv"
    sec "Enrichment (FDR<0.05)"                     "$OUTDIR/15_enrichment/enrichment_significant_FDR05.tsv"
    sec "Paper lama vs revisi (angka kunci)"        "$OUTDIR/19_paper_baseline/tables/paper_vs_revision.tsv"
    sec "Aliran SNP per VCF (mentah -> analisis)"   "$OUTDIR/20_qc_summary/TableS_SNP_flow_per_VCF.tsv"
    sec "Tahap filter Madura per kelompok"          "$OUTDIR/20_qc_summary/TableS_Madura_filter_steps_by_group.tsv"
    sec "Kualitas per kelompok"                     "$OUTDIR/20_qc_summary/TableS_quality_per_group.tsv"
    sec "STM vs PTM: uji kualitas"                  "$OUTDIR/20_qc_summary/TableS_STM_vs_PTM_quality_tests.tsv"
    sec "Qualimap per kelompok (mapping, duplikat)"  "$OUTDIR/01_bamqc/per_group_qualimap.tsv"
    sec "Sensitivitas: kedalaman vs metrik"         "$OUTDIR/21_sensitivity/depth_vs_metrics.tsv"
    sec "Sensitivitas: ringkasan"                   "$OUTDIR/21_sensitivity/TableS_sensitivity_summary.tsv"
    sec "VEP: dampak SNP spesifik STM"              "$OUTDIR/14_annotation/vep/STM_specific.impact.tsv"
    sec "VEP: dampak SNP spesifik PTM"              "$OUTDIR/14_annotation/vep/PTM_specific.impact.tsv"
    sec "PCA kovariat (global): uji R2"             "$OUTDIR/18_paper_figures/PCA_covariates_global_common_tests.tsv"
    sec "PCA kovariat (Madura): uji R2"             "$OUTDIR/18_paper_figures/PCA_covariates_madura_tests.tsv"
    sec "Utama vs 21 hewan (dengan HL21_03)"        "$OUTDIR/00_setup/main_vs_n21_key_metrics.tsv"
  } > "$R"
  log "  selesai: $R"
}

###############################################################################
# 17 QC PER VCF (jumlah SNP, QUAL, DP, missing, MAF, Ts/Tv, distribusi & densitas SNP)
###############################################################################
vcf_qc_one() { # $1 nama  $2 vcf  $3 outdir
  local nm=$1 f=$2 D=$3 dpf='.\t'
  grep -q '##INFO=<ID=DP,' <(bcftools view -h "$f") && dpf='%INFO/DP\t'
  bcftools view --threads "$THREADS" -v snps "$f" -Ou |
    bcftools +fill-tags -Ou -- -t AN,AC,F_MISSING |
    bcftools query -f "%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t${dpf}%INFO/AN\t%INFO/AC\t%INFO/F_MISSING\n" |
  awk -F'\t' -v nm="$nm" -v D="$D" -v W=1000000 '
    function hq(h, n, mx, p,   i, c, t) { if(n==0) return "NA"; t=n*p; c=0; for(i=0;i<=mx;i++){c+=h[i]; if(c>=t) return i}; return mx }
    { n++; c=$1; sub(/^chr/,"",c); nc[c]++; b=int($2/W); den[c"\t"b]++; if(!(c in mxb) || b>mxb[c]) mxb[c]=b
      multi=($4 ~ /,/)
      if(multi) nmul++
      else { r=$3 $4; if(r=="AG"||r=="GA"||r=="CT"||r=="TC") ts++; else tv++ }
      q=$5; if(q!="." && q!=""){nq++; qs+=q; qi=int(q); if(qi>20000)qi=20000; qh[qi]++; if(qi>mq)mq=qi; if(q>20)q20++}
      d=$6; if(d!="." && d!=""){nd++; ds+=d; di=int(d); if(di>5000)di=5000; dh[di]++; if(di>md)md=di; if(d>4)d4++}
      an=$7; split($8,a,","); ac=0; for(i in a) ac+=a[i]
      if(!multi && an>0){ mi=(ac<an-ac)?ac:an-ac; m=mi/an; nb++
        if(m==0)mo++; else if(m<0.01)f1++; else if(m<0.05)f2++; else if(m<0.1)f3++; else if(m<0.2)f4++; else f5++ }
      fm=$9; if(fm!="." && fm!=""){nm2++; ms+=fm; if(fm<=0.1)cr++; if(fm==0)cr0++} }
    END{
      o=D"/"nm".summary.tsv"
      printf "dataset\t%s\nSNP_records\t%d\nbiallelic_SNPs\t%d\nmultiallelic_SNP_records\t%d\nTs/Tv_biallelic\t%s\n", nm, n, n-nmul, nmul, (tv?sprintf("%.3f",ts/tv):"NA") > o
      printf "QUAL_mean\t%s\nQUAL_median\t%s\nQUAL_p5\t%s\nQUAL_p95\t%s\npct_QUAL>20\t%s\n", (nq?sprintf("%.1f",qs/nq):"NA"), hq(qh,nq,mq,.5), hq(qh,nq,mq,.05), hq(qh,nq,mq,.95), (nq?sprintf("%.2f",q20/nq*100):"NA") >> o
      printf "siteDP_mean\t%s\nsiteDP_median\t%s\nsiteDP_p5\t%s\nsiteDP_p95\t%s\npct_siteDP>4\t%s\n", (nd?sprintf("%.1f",ds/nd):"NA"), hq(dh,nd,md,.5), hq(dh,nd,md,.05), hq(dh,nd,md,.95), (nd?sprintf("%.2f",d4/nd*100):"NA") >> o
      printf "mean_site_missing\t%s\npct_sites_callrate>=90\t%s\npct_sites_no_missing\t%s\n", (nm2?sprintf("%.4f",ms/nm2):"NA"), (nm2?sprintf("%.2f",cr/nm2*100):"NA"), (nm2?sprintf("%.2f",cr0/nm2*100):"NA") >> o
      printf "MAF_monomorphic\t%d\nMAF_<0.01\t%d\nMAF_0.01-0.05\t%d\nMAF_0.05-0.1\t%d\nMAF_0.1-0.2\t%d\nMAF_0.2-0.5\t%d\nn_biallelic_with_AN>0\t%d\n", mo, f1, f2, f3, f4, f5, nb >> o
      tot=0; nw=0
      for(c in mxb) for(b=0;b<=mxb[c];b++){ k=c"\t"b; v=(k in den)?den[k]:0; print nm"\t"c"\t"b*W"\t"(b+1)*W"\t"v > D"/"nm".density_1Mb.tsv"; tot+=v; nw++ }
      printf "SNPs_per_Mb_mean\t%.1f\n", (nw?tot/nw:0) >> o
      for(c in nc) print nm"\t"c"\t"nc[c] > D"/"nm".per_chrom.tsv"
      for(i=0;i<=mq;i++) if(qh[i]) print nm"\tQUAL\t"i"\t"qh[i] > D"/"nm".hist.tsv"
      for(i=0;i<=md;i++) if(dh[i]) print nm"\tDP\t"i"\t"dh[i] >> D"/"nm".hist.tsv"
    }'
  local ns nall
  ns=$(bcftools query -l "$f" | wc -l)
  nall=$(nvar "$f" 2>/dev/null || bcftools view -H "$f" | wc -l)
  { echo -e "n_samples\t$ns"; echo -e "all_records_incl_indels\t$nall"; } >> "$D/$nm.summary.tsv"

  # QC per sampel (SNP saja): heterozigositas, hom-alt, missing, kedalaman rata-rata, singleton
  bcftools stats -i 'TYPE="snp"' -s - "$f" > "$D/$nm.bcftools_stats.txt" 2>/dev/null || true
  awk -F'\t' -v nm="$nm" 'NR==FNR{if(FNR>1){g[$1]=$2; s[$1]=$3}; next}
     $1=="PSC"{c=$4+$5+$6; t=c+$14
       printf "%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%.4f\t%.4f\t%s\t%d\n", nm, $3, ($3 in g)?g[$3]:"NA", ($3 in s)?s[$3]:"NA",
              c, $4, $5, $6, (c?$6/c:0), (t?$14/t:0), $10, $11}' "$SINFO" "$D/$nm.bcftools_stats.txt" > "$D/$nm.per_sample.tsv"
}

step17() {
  local D="$OUTDIR/17_vcfqc"; mkdir -p "$D"; log "17 QC per VCF"
  local H="$OUTDIR/03_harmonize"
  # urutan = tahap: awal -> akhir -> situs bersama, per dataset; lalu gabungan awal -> akhir
  local list=(
    "01_Madura_raw_FreeBayes|$MADURA_RAW_VCF"
    "02_Madura_final_HQ|$MAD_HQ"
    "03_Madura_final_MAF|$MAD_MAF"
    "04_Madura_shared_sites|$H/isec/0000.vcf.gz"
    "05_Bjavanicus_input|$BOSJAVA_VCF"
    "06_Bjavanicus_filtered|$H/bosjava.flt.vcf.gz"
    "07_Bjavanicus_shared_sites|$H/isec/0001.vcf.gz"
    "08_Bindicus_input_ARS-UCD1.2|$INDIA_VCF_PRELIFT"
    "09_Bindicus_lifted_ARS-UCD2.0|$INDIA_VCF"
    "10_Bindicus_filtered|$H/india.flt.vcf.gz"
    "11_Bindicus_shared_sites|$H/isec/0002.vcf.gz"
    "12_Merged_before_filter|$H/merged.common.raw.vcf.gz"
    "13_Merged_final|$H/merged.common.vcf.gz"
    "14_Merged_union_sensitivity|$H/merged.union.vcf.gz" )
  for it in "${list[@]}"; do
    local nm=${it%%|*} f=${it#*|}
    [[ -n "$f" && -f "$f" ]] || { log "  lewati $nm (file tidak ada)"; continue; }
    log "  $nm"; vcf_qc_one "$nm" "$f" "$D"
  done
  # dataset akhir dalam format PLINK (LD-pruned): hanya jumlah SNP & sampel
  for it in "15_Madura_LDpruned_PCA|$MAD_PRUNED" "16_Merged_LDpruned_PCA_ADMIXTURE|$H/merged.common.pruned"; do
    local nm=${it%%|*} b=${it#*|}
    [[ -f "$b.bim" ]] || continue
    echo -e "dataset\t$nm\nSNP_records\t$(wc -l < "$b.bim")\nbiallelic_SNPs\t$(wc -l < "$b.bim")\nn_samples\t$(wc -l < "$b.fam")" > "$D/$nm.summary.tsv"
  done

  # QC per sampel semua tahap + ringkasan per kelompok
  { echo -e "dataset\tsample\tgroup\tsource\tn_called_SNPs\tnRefHom\tnNonRefHom\tnHets\thet_rate\tmissing_rate\tmean_depth\tn_singletons"
    cat "$D"/*.per_sample.tsv 2>/dev/null; } > "$D/per_sample_qc_all.tsv"
  awk -F'\t' 'NR>1{k=$1"\t"$3; n[k]++; h[k]+=$9; m[k]+=$10; d[k]+=$11; c[k]+=$5}
    END{print "dataset\tgroup\tn_samples\tmean_called_SNPs\tmean_het_rate\tmean_missing_rate\tmean_depth";
        for(k in n) printf "%s\t%d\t%.0f\t%.4f\t%.4f\t%.2f\n", k, n[k], c[k]/n[k], h[k]/n[k], m[k]/n[k], d[k]/n[k]}' \
    "$D/per_sample_qc_all.tsv" | sort > "$D/per_sample_qc_group_summary.tsv"

  # tabel gabungan: baris = metrik, kolom = dataset (urut tahap)
  local files=( "$D"/*.summary.tsv )
  [[ -e "${files[0]}" ]] || { log "  tidak ada VCF yang diproses"; return 0; }
  awk -F'\t' '{ if(!($1 in seen)){seen[$1]=1; ord[++no]=$1}; v[$1,FILENAME]=$2; if(FNR==1) fl[++nf]=FILENAME }
    END{ for(i=1;i<=no;i++){ line=ord[i]; for(j=1;j<=nf;j++) line=line"\t"(((ord[i],fl[j]) in v)?v[ord[i],fl[j]]:"NA"); print line } }' \
    "${files[@]}" > "$D/vcf_qc_summary_all.tsv"
  { cat "$D"/*.per_chrom.tsv 2>/dev/null || true; } | sort -k2,2n -k1,1 > "$D/snps_per_chrom_long.tsv"
  awk -F'\t' '{ if(!($1 in ds)){ds[$1]; dl[++nd]=$1}; if(!($2 in cs)){cs[$2]; cl[++nc]=$2}; v[$1,$2]=$3 }
    END{ printf "chr"; for(i=1;i<=nd;i++) printf "\t%s", dl[i]; print ""
         for(j=1;j<=nc;j++){ printf "%s", cl[j]; for(i=1;i<=nd;i++) printf "\t%s", ((dl[i],cl[j]) in v)?v[dl[i],cl[j]]:0; print "" } }' \
    "$D/snps_per_chrom_long.tsv" > "$D/snps_per_chrom_wide.tsv"
  { cat "$D"/*.density_1Mb.tsv 2>/dev/null || true; } > "$D/density_1Mb_all.tsv"
  cat "$D"/*.hist.tsv > "$D/hist_all.tsv" 2>/dev/null || true
  Rscript "$RDIR/vcf_qc_plot.R" "$D" > "$LOGDIR/vcf_qc_plot.log" 2>&1 || log "  PERINGATAN: plot QC VCF gagal"
  column -t -s$'\t' "$D/vcf_qc_summary_all.tsv" | tee -a "$LOGDIR/pipeline.log" >&2
}

###############################################################################
# 21 SENSITIVITAS: KETIMPANGAN COVERAGE (STM ~8x vs PTM ~12x) & HEWAN COVERAGE RENDAH
###############################################################################
private_groups() { # $1 vcf  $2 groups.txt  $3 nS  $4 nP -> "tested STM_only PTM_only shared"
  bcftools +fill-tags "$1" -Ou -- -S "$2" -t AC,AN | bcftools query -f '%INFO/AC_STM\t%INFO/AN_STM\t%INFO/AC_PTM\t%INFO/AN_PTM\n' |
    awk -F'\t' -v nS="$3" -v nP="$4" -v cr="$MIN_POP_CALLRATE" -v mac="$PRIVATE_MIN_AC" '
      { for(i=1;i<=4;i++) if($i=="."||$i=="") $i=0
        if($2<2*nS*cr || $4<2*nP*cr || $1+$3==0) next; t++
        if($1>=mac && $3==0) a++; else if($3>=mac && $1==0) b++; else if($1>0 && $3>0) c++ }
      END{print t+0, a+0, b+0, c+0}'
}
step21() {
  local SD="$OUTDIR/21_sensitivity"; mkdir -p "$SD"; log "21 sensitivitas coverage & hewan coverage rendah"
  local DPF="$OUTDIR/01_bamqc/per_sample_depth_best.tsv" AL; AL=$(cat "$OUTDIR/00_setup/autosome_length_bp.txt")
  [[ -s "$DPF" ]] || DPF="$OUTDIR/01_bamqc/per_sample_depth_from_VCF.tsv"
  if [[ -s "$DPF" ]]; then
    awk -F'\t' -v t="$LOWCOV_MAX_DEPTH" -v h="${HIGHCOV_MIN_DEPTH:-1000000}" 'NR>1 && ($2=="STM"||$2=="PTM") && ($4<t || $4>h) {print $1}' "$DPF" > "$SD/low_coverage_samples.txt"
  else : > "$SD/low_coverage_samples.txt"; fi
  { cat "$STM_LIST" "$PTM_LIST" | grep -vxFf <(cat "$SD/low_coverage_samples.txt"; echo "__none__") || true; } > "$SD/samples_without_low_coverage.txt"
  { grep -xFf "$SD/samples_without_low_coverage.txt" "$STM_LIST" || true; } > "$SD/STM_nolow.txt"
  { grep -xFf "$SD/samples_without_low_coverage.txt" "$PTM_LIST" || true; } > "$SD/PTM_nolow.txt"
  log "  pencilan coverage (< ${LOWCOV_MAX_DEPTH}x atau > ${HIGHCOV_MIN_DEPTH:-NA}x): $(sed 's/_FKDN.*//' "$SD/low_coverage_samples.txt" | paste -sd' ') (n=$(wc -l < "$SD/low_coverage_samples.txt"))"

  # (a) dataset genotipe DP >= SENS_GT_DP
  bcftools +setGT "$MAD_HQ" -Ou -- -t q -n . -i "FMT/DP<${SENS_GT_DP}" 2> "$LOGDIR/sens_setGT.log" |
    bcftools +fill-tags -Ou -- -t AN,AC,MAF,F_MISSING |
    bcftools view -i "INFO/F_MISSING<=${SENS_MAX_MISSING:-$MAX_MISSING} && INFO/AC>0 && INFO/AC<INFO/AN" -Oz -o "$SD/dp8.HQ.vcf.gz"; idx "$SD/dp8.HQ.vcf.gz"
  bcftools view -i "INFO/MAF>=${MAF_MIN}" "$SD/dp8.HQ.vcf.gz" -Oz -o "$SD/dp8.MAF.vcf.gz"; idx "$SD/dp8.MAF.vcf.gz"
  { echo -e "dataset\tSNPs"
    echo -e "main_HQ (genotype DP>=${GT_DP_MIN})\t$(nvar "$MAD_HQ")"
    echo -e "genotype_DP>=${SENS_GT_DP}_callrate>=$(awk -v m="${SENS_MAX_MISSING:-$MAX_MISSING}" 'BEGIN{print (1-m)*100}')%_HQ\t$(nvar "$SD/dp8.HQ.vcf.gz")"
    echo -e "main_MAF\t$(nvar "$MAD_MAF")"
    echo -e "genotype_DP>=${SENS_GT_DP}_MAF\t$(nvar "$SD/dp8.MAF.vcf.gz")"; } > "$SD/dp8_snp_counts.tsv"
  plink_from_vcf "$SD/dp8.HQ.vcf.gz" "$SD/dp8.HQ"
  local P L
  { echo -e "ID\tgroup\tHo_ind\tF_hom"
    for P in STM PTM; do
      if [[ $P == STM ]]; then L="$STM_LIST"; else L="$PTM_LIST"; fi
      keepfile "$L" "$SD/keep_$P.txt"
      plink --bfile "$SD/dp8.HQ" --chr-set 29 --allow-extra-chr --keep "$SD/keep_$P.txt" --het --out "$SD/dp8_het_$P" >/dev/null 2>&1
      if [[ -s "$SD/dp8_het_$P.het" ]]; then
        awk -v g="$P" 'NR>1 && $5>0 {printf "%s\t%s\t%.6f\t%.6f\n", $2, g, 1-$3/$5, $6}' "$SD/dp8_het_$P.het"
      else log "  PERINGATAN: plink --het (DP>=${SENS_GT_DP}) $P gagal"; fi
    done; } > "$SD/dp8_individual_heterozygosity.tsv"
  roh_run "$SD/dp8.HQ" "$SD/dp8_roh"
  Rscript "$RDIR/roh_stats.R" "$SD/dp8_roh.hom" "$SD/dp8.HQ.fam" "$SINFO" "$AL" NA "$SD/dp8_roh" > "$LOGDIR/sens_roh.log" 2>&1 || log "  PERINGATAN: ROH DP8 gagal"

  # (b) F_ST: utama vs DP>=8 vs tanpa hewan coverage rendah -> overlap top window
  local FM="$OUTDIR/07_fst/fst_STM_PTM.windowed.weir.fst" qm q8 qn nm n8 nn i8 in_
  fst_win "$SD/dp8.MAF.vcf.gz" "$STM_LIST" "$PTM_LIST" "$SD/dp8_fst" || true
  fst_win "$MAD_MAF" "$SD/STM_nolow.txt" "$SD/PTM_nolow.txt" "$SD/nolow_fst" || true
  if [[ ! -s "$FM" || ! -s "$SD/dp8_fst.windowed.weir.fst" || ! -s "$SD/nolow_fst.windowed.weir.fst" ]]; then
    log "  PERINGATAN: file F_ST (utama step 07 / DP8 / tanpa coverage rendah) tidak lengkap -> perbandingan F_ST dilewati"
  else
  read -r qm _ _ < <(fst_q "$FM"); read -r q8 _ _ < <(fst_q "$SD/dp8_fst.windowed.weir.fst"); read -r qn _ _ < <(fst_q "$SD/nolow_fst.windowed.weir.fst")
  fst_topset "$FM" "$qm" | sort -u > "$SD/top_main"; fst_topset "$SD/dp8_fst.windowed.weir.fst" "$q8" | sort -u > "$SD/top_dp8"
  fst_topset "$SD/nolow_fst.windowed.weir.fst" "$qn" | sort -u > "$SD/top_nolow"
  nm=$(wc -l < "$SD/top_main"); n8=$(wc -l < "$SD/top_dp8"); nn=$(wc -l < "$SD/top_nolow")
  i8=$(comm -12 "$SD/top_main" "$SD/top_dp8" | wc -l); in_=$(comm -12 "$SD/top_main" "$SD/top_nolow" | wc -l)
  { echo -e "item\tmain\tgenotype_DPmin\twithout_low_coverage\tnote"
    echo -e "top1pct_threshold\t$qm\t$q8\t$qn\t"
    echo -e "n_top_windows\t$nm\t$n8\t$nn\t"
    echo -e "pct_main_top_windows_retained\t100\t$(awk -v a="$i8" -v b="$nm" 'BEGIN{printf "%.1f", (b?a/b*100:0)}')\t$(awk -v a="$in_" -v b="$nm" 'BEGIN{printf "%.1f", (b?a/b*100:0)}')\toverlap of top windows with main analysis"
  } > "$SD/fst_top_overlap.tsv"
  fi

  # (c) SNP spesifik: utama vs DP>=8 vs tanpa hewan coverage rendah
  local G="$SD/groups.txt" Gn="$SD/groups_nolow.txt" r8 rn rm8
  { awk '{print $1"\tSTM"}' "$STM_LIST"; awk '{print $1"\tPTM"}' "$PTM_LIST"; } > "$G"
  { awk '{print $1"\tSTM"}' "$SD/STM_nolow.txt"; awk '{print $1"\tPTM"}' "$SD/PTM_nolow.txt"; } > "$Gn"
  rm8=$(awk -F'\t' '$1=="min_AC"{print $5, $6, $7, $8}' "$OUTDIR/09_private/private_snps.tsv" 2>/dev/null || true); [[ -z "$rm8" ]] && rm8="NA NA NA NA"
  log "  SNP spesifik pada dataset DP>=${SENS_GT_DP} dan tanpa hewan coverage rendah"
  r8=$(private_groups "$SD/dp8.HQ.vcf.gz" "$G" "$(wc -l < "$STM_LIST")" "$(wc -l < "$PTM_LIST")")
  rn=$(private_groups "$MAD_HQ" "$Gn" "$(wc -l < "$SD/STM_nolow.txt")" "$(wc -l < "$SD/PTM_nolow.txt")")
  paste <(printf 'item\nSNPs_tested\nSTM_only\nPTM_only\nshared\n') <(echo main; tr ' ' '\n' <<< "$rm8") \
        <(echo genotype_DPmin; tr ' ' '\n' <<< "$r8") <(echo without_low_coverage; tr ' ' '\n' <<< "$rn") > "$SD/private_snps_sensitivity.tsv"

  Rscript "$RDIR/sens_summary.R" "$OUTDIR" > "$LOGDIR/sens_summary.log" 2>&1 || log "  PERINGATAN: sens_summary.R gagal"
  if [[ -s "$SD/TableS_sensitivity_summary.tsv" ]]; then column -t -s$'\t' "$SD/TableS_sensitivity_summary.tsv" | tee -a "$LOGDIR/pipeline.log" >&2; fi
  rm -f -- "${SD:?}/dp8.HQ.vcf.gz" "${SD:?}/dp8.HQ.vcf.gz.tbi" "${SD:?}/dp8.MAF.vcf.gz" "${SD:?}/dp8.MAF.vcf.gz.tbi" \
           "${SD:?}/dp8_fst.windowed.weir.fst" "${SD:?}/nolow_fst.windowed.weir.fst"
}

###############################################################################
# 20 RINGKASAN KUALITAS SNP: MENTAH -> DATASET ANALISIS, PER VCF & PER KELOMPOK
###############################################################################
grp_counts() { # $1 tahap  $2 vcf  $3 groups.txt -> satu baris jumlah SNP per kelompok
  bcftools view --threads "$THREADS" -v snps -m2 -M2 "$2" -Ou |
    bcftools +fill-tags -Ou -- -S "$3" -t AC,AN |
    bcftools query -f '%INFO/AC_STM\t%INFO/AN_STM\t%INFO/AC_PTM\t%INFO/AN_PTM\n' |
    awk -F'\t' -v st="$1" 'BEGIN{OFS="\t"}
      { for(i=1;i<=4;i++) if($i=="."||$i=="") $i=0
        n++; s=($1>0 && $1<$2); p=($3>0 && $3<$4)
        if(s)a++; if(p)b++; if(s&&p)c++; if(s&&!p)e++; if(p&&!s)f++
        if($2>0 && $4>0 && (($1==0 && $3==$4) || ($1==$2 && $3==0))) x++ }
      END{print st, n+0, a+0, b+0, c+0, e+0, f+0, x+0}'
}
step20() {
  local D="$OUTDIR/20_qc_summary"; mkdir -p "$D"; log "20 ringkasan kualitas SNP (mentah -> analisis)"
  { awk '{print $1"\tSTM"}' "$STM_LIST"; awk '{print $1"\tPTM"}' "$PTM_LIST"; } > "$D/groups.txt"
  {
    echo -e "stage\tbiallelic_SNPs_all\tpolymorphic_STM\tpolymorphic_PTM\tpolymorphic_both\tsegregating_only_STM\tsegregating_only_PTM\tfixed_difference"
    log "  hitung SNP per kelompok: VCF mentah"; grp_counts raw "$MADURA_RAW_VCF" "$D/groups.txt"
    [[ -f "$MAD_HQ"  ]] && { log "  ... dataset HQ";  grp_counts HQ  "$MAD_HQ"  "$D/groups.txt"; }
    [[ -f "$MAD_MAF" ]] && { log "  ... dataset MAF"; grp_counts MAF "$MAD_MAF" "$D/groups.txt"; }
  } > "$D/madura_snps_by_group.tsv"
  Rscript "$RDIR/qc_summary.R" "$OUTDIR" > "$LOGDIR/qc_summary.log" 2>&1 || log "  PERINGATAN: qc_summary.R gagal (lihat log)"
  for f in "$D"/TableS_*.tsv; do [[ -f "$f" ]] && { echo "== $(basename "$f")"; column -t -s$'\t' "$f"; } ; done | tee -a "$LOGDIR/pipeline.log" >&2 || true
}

###############################################################################
# 22 ROH DENGAN BCFTOOLS ROH (HMM) - PEMBANDING PLINK (SUPLEMEN)
###############################################################################
step22() {
  local D="$OUTDIR/22_bcftools_roh"; mkdir -p "$D"; log "22 ROH bcftools roh (HMM) sebagai pembanding PLINK"
  local AL; AL=$(cat "$OUTDIR/00_setup/autosome_length_bp.txt")
  local minkb=${BCFROH_MIN_KB:-$ROH_KB} minsnp=${BCFROH_MIN_SNP:-$ROH_SNP} minq=${BCFROH_MIN_QUAL:-0}
  local P L
  for P in STM PTM; do
    if [[ $P == STM ]]; then L="$STM_LIST"; else L="$PTM_LIST"; fi
    # AF populasi dihitung dulu (subset sampel + fill-tags AF) lalu dipakai lewat --AF-tag.
    # (opsi -e GT,<daftar> membuat bcftools roh 1.21 segmentation fault pada data PTM; hasil setara)
    # hanya GT dipakai (-G 30), laju rekombinasi tetap
    bcftools view --threads "$THREADS" -S "$L" "$MAD_HQ" -Ou |
      bcftools +fill-tags -Ou - -- -t AN,AC,AF |
      bcftools roh -G "${BCFROH_GT_PHRED:-30}" --AF-tag AF -M "${BCFROH_REC_RATE:-1e-8}" \
      -O r -o "$D/bcfroh_$P.txt" - 2> "$LOGDIR/bcfroh_$P.log" \
      || { rc=$?; log "  PERINGATAN: bcftools roh $P gagal (exit $rc; 137 = kehabisan memori/killed): $(tail -n 3 "$LOGDIR/bcfroh_$P.log" | tr '\n' ' ')"; rm -f -- "$D/bcfroh_$P.txt"; continue; }
  done
  if [[ ! -s "$D/bcfroh_STM.txt" || ! -s "$D/bcfroh_PTM.txt" ]]; then
    log "  PERINGATAN: keluaran bcftools roh tidak lengkap (STM/PTM) -> ringkasan & perbandingan dilewati agar tidak menyesatkan"
    rm -f -- "$D"/TableS_ROH_plink_vs_bcftools.tsv "$D"/FigureS_ROH_plink_vs_bcftools.png; return 0
  fi
  # RG: sample chrom start end length n_markers quality -> tabel mirip PLINK .hom (FID IID CHR POS1 POS2 KB NSNP QUAL)
  { echo -e "FID\tIID\tCHR\tPOS1\tPOS2\tKB\tNSNP\tQUAL"
    for f in "$D"/bcfroh_STM.txt "$D"/bcfroh_PTM.txt; do if [[ -s "$f" ]]; then cat "$f"; fi; done |
      awk -F'\t' -v kb="$minkb" -v ns="$minsnp" -v q="$minq" '$1=="RG" && $6/1000>=kb && $7>=ns && $8>=q {
        printf "%s\t%s\t%s\t%s\t%s\t%.3f\t%s\t%s\n", $2, $2, $3, $4, $5, $6/1000, $7, $8}'
  } > "$D/bcfroh.hom"
  cat "$STM_LIST" "$PTM_LIST" | awk '{print $1" "$1" 0 0 0 -9"}' > "$D/samples.fam"
  echo -e "filter\tvalue\nmin_length_kb\t$minkb\nmin_markers\t$minsnp\nmin_quality\t$minq\nGT_phred(-G)\t${BCFROH_GT_PHRED:-30}\nrec_rate_per_bp(-M)\t${BCFROH_REC_RATE:-1e-8}\nAF\tper population: subset samples + bcftools +fill-tags AF, used via --AF-tag" > "$D/bcfroh_settings.tsv"
  local U="$OUTDIR/05_kinship/unrelated_all.txt"; [[ -f "$U" ]] || U="NA"
  Rscript "$RDIR/roh_stats.R" "$D/bcfroh.hom" "$D/samples.fam" "$SINFO" "$AL" "$U" "$D/bcfroh" > "$LOGDIR/bcfroh_stats.log" 2>&1 \
    || log "  PERINGATAN: roh_stats.R (bcftools roh) gagal"
  Rscript "$RDIR/roh_compare.R" "$OUTDIR/10_roh/roh_HQ_per_individual.tsv" "$D/bcfroh_per_individual.tsv" "$D" > "$LOGDIR/bcfroh_compare.log" 2>&1 \
    || log "  PERINGATAN: roh_compare.R gagal"
  [[ -s "$D/TableS_ROH_plink_vs_bcftools.tsv" ]] && column -t -s$'\t' "$D/TableS_ROH_plink_vs_bcftools.tsv" | tee -a "$LOGDIR/pipeline.log" >&2 || true
}

###############################################################################
# 23 PAKET SUPLEMEN: semua QC & analisis pendukung -> Figure S / Table S bernomor
###############################################################################
supp_cmp_main_vs_all() { # $1 out.tsv : angka kunci analisis utama (OUTDIR) vs dataset 21 hewan (SUPP_COMPARE_DIR)
  local A="$OUTDIR" B="$SUPP_COMPARE_DIR"
  val() { awk -F'\t' -v k="$2" -v c="$3" '$1==k{print $c; exit}' "$1" 2>/dev/null; }
  roh() { awk -F'\t' -v g="$2" -v c="$3" '$1==g{print $c; exit}' "$1/10_roh/roh_HQ_group_summary.tsv" 2>/dev/null; }
  prv() { awk -F'\t' -v c="$2" '$1=="min_AC"{print $c; exit}' "$1/09_private/private_snps.tsv" 2>/dev/null; }
  pc()  { awk -F'\t' -v r="$2" 'NR==r+1{print $3; exit}' "$1/04_structure/pca_madura_variance.tsv" 2>/dev/null; }
  local ov=NA
  if [[ -s "$A/07_fst/fst_top_regions.bed" && -s "$B/07_fst/fst_top_regions.bed" ]]; then
    ov=$(bedtools intersect -a "$A/07_fst/fst_top_regions.bed" -b "$B/07_fst/fst_top_regions.bed" | awk '{s+=$3-$2} END{print s+0}' |
         awk -v t="$(awk '{s+=$3-$2} END{print s}' "$A/07_fst/fst_top_regions.bed")" '{printf "%.1f", 100*$1/t}')
  fi
  { echo -e "metric\tmain_without_HL21_03\twith_HL21_03_(n=21)"
    echo -e "Madura animals (STM/PTM)\t$(wc -l < "$STM_LIST")/$(wc -l < "$PTM_LIST")\t$(awk -F'\t' '$1=="n_STM"{a=$2} $1=="n_PTM"{b=$2} END{print (a?a:12)"/"(b?b:9)}' "$B/00_setup/samples_used.tsv" 2>/dev/null)"
    echo -e "HQ SNPs (call rate filter)\t$(val "$A/02_filter/filter_counts.tsv" 5 3)\t$(val "$B/02_filter/filter_counts.tsv" 5 3)"
    echo -e "MAF SNPs\t$(val "$A/02_filter/filter_counts.tsv" 6 3)\t$(val "$B/02_filter/filter_counts.tsv" 6 3)"
    echo -e "PCA Madura PC1 / PC2 (% total)\t$(pc "$A" 1) / $(pc "$A" 2)\t$(pc "$B" 1) / $(pc "$B" 2)"
    echo -e "F_ST top 1% threshold\t$(val "$A/07_fst/fst_threshold.tsv" threshold_weighted_FST 2)\t$(val "$B/07_fst/fst_threshold.tsv" threshold_weighted_FST 2)"
    echo -e "F_ST top regions: % bp of main shared with n=21\t100\t$ov"
    echo -e "F_ROH STM\t$(roh "$A" STM 8)\t$(roh "$B" STM 8)"
    echo -e "F_ROH PTM\t$(roh "$A" PTM 8)\t$(roh "$B" PTM 8)"
    echo -e "nROH per animal STM\t$(roh "$A" STM 3)\t$(roh "$B" STM 3)"
    echo -e "nROH per animal PTM\t$(roh "$A" PTM 3)\t$(roh "$B" PTM 3)"
    echo -e "STM-specific SNPs (AC>=2)\t$(prv "$A" 6)\t$(prv "$B" 6)"
    echo -e "PTM-specific SNPs (AC>=2)\t$(prv "$A" 7)\t$(prv "$B" 7)"
  } > "$1"
}
step23() {
  local S="$OUTDIR/Supplementary"; log "23 paket suplemen -> $S"
  rm -rf -- "${S:?}"; mkdir -p "$S/figures" "$S/tables"
  local X="${SUPP_COMPARE_DIR:-}"
  [[ -n "$X" && -d "$X" && "$X" != "$OUTDIR" ]] || X=""
  [[ -n "$X" ]] && supp_cmp_main_vs_all "$OUTDIR/00_setup/main_vs_n21_key_metrics.tsv"
  # kode | file (relatif OUTDIR; awalan N21: = folder 21 hewan) | judul | komentar reviewer | juga diringkas di Results?
  local items=(
    "FigS01|17_vcfqc/per_sample_qc.png|Per-sample heterozygosity, missingness and depth at each QC stage|R1, R3-5, R3-6|ringkas"
    "FigS02|20_qc_summary/FigureS_SNP_flow.png|Number of SNPs from raw FreeBayes calls to each analysis dataset|R1, R3-5, R3-6|ya"
    "FigS03|20_qc_summary/FigureS_quality_per_group.png|Sequencing depth, heterozygosity and missingness per group (STM, PTM, B. javanicus, B. indicus)|R1, R3-6|ringkas"
    "FigS04|17_vcfqc/hist_QUAL.png 17_vcfqc/hist_DP.png|Distribution of variant QUAL and site depth before and after filtering|R3-5|tidak"
    "FigS05|17_vcfqc/snps_per_chromosome.png 17_vcfqc/snp_density_1Mb.png|SNPs per chromosome and SNP density (1-Mb windows)|R3-5|tidak"
    "FigS06|03_harmonize/liftover_eval/FigureS_liftover.png|Evaluation of the B. indicus liftover from ARS-UCD1.2 to ARS-UCD2.0|R1, R3-1|ringkas"
    "FigS07|18_paper_figures/PCA_covariates_global_common.png|Global PCA coloured by data source, sequencing run, depth and location (batch effect check)|R1, R2, R3-1|ringkas"
    "FigS08|18_paper_figures/PCA_covariates_madura.png|Madura PCA coloured by sequencing run, depth and location|R1, R2|ringkas"
    "FigS09|18_paper_figures/PCA_global_common_PC3_PC4.png 18_paper_figures/PCA_madura_PC3_PC4.png|PC3 versus PC4 (global and Madura)|R1|tidak"
    "FigS10|18_paper_figures/PCA_global_union.png 18_paper_figures/PCA_covariates_global_union.png|PCA of the union-merged dataset (method of the original submission) showing the batch effect|R1, R3-1|ringkas"
    "FigS11|04_structure/admixture_global/admixture_cv.png|ADMIXTURE cross-validation error, K = 2-5, 10 replicates|R3-8|ringkas"
    "FigS12|05_kinship/kinship_heatmap.png|Pairwise KING kinship among Madura cattle|R1, R2, R3-3|ya"
    "FigS13|06_diversity/pi_violin.png 06_diversity/tajimaD_density.png 06_diversity/ld_decay.png 06_diversity/ne_historical.png|Nucleotide diversity, Tajima's D, LD decay and historical Ne|R1, R3-7, R3-17|ringkas"
    "FigS14|07_fst/fst_manhattan.png 07_fst/fst_histogram.png|Genome-wide weighted F_ST (40-kb windows) and its distribution|R1, R3-9|ya"
    "FigS15|10_roh/roh_HQ_per_individual_classes.png 10_roh/roh_HQ_length_distribution.png 10_roh/roh_HQ_FROH_boxplot.png|ROH per animal by length class, ROH length distribution and F_ROH|R1, R3-10, R3-12|ya"
    "FigS16|22_bcftools_roh/FigureS_ROH_plink_vs_bcftools.png|F_ROH per animal: PLINK versus bcftools roh|R1, R3-10|ringkas"
    "FigS17|21_sensitivity/FigureS_depth_vs_metrics.png|Per-animal metrics versus sequencing depth (coverage sensitivity)|R1, R3-3, R3-6|ringkas"
    "FigS18|18_paper_figures/Enrichment_dotplot_allTopFST.png 18_paper_figures/Enrichment_dotplot_ROHisland_STM_PTM.png|GO/KEGG enrichment of genes in all top F_ST regions and in ROH islands|R1, R3-13|ringkas"
    "FigS19|N21:18_paper_figures/PCA_madura.png N21:18_paper_figures/ROH_island_AB.png N21:18_paper_figures/circos_dAF_FST.png|Main analyses repeated with all 21 animals (including the low-coverage animal HL21_03)|R1, R3-3|ringkas"
    "FigS20|N21:19_paper_baseline/figure|Reproduction of the analyses of the original submission (for comparison)|R1, R3|tidak"
    "TabS01|00_setup/sample_info.tsv 01_bamqc/per_sample_depth_best.tsv|Animals, groups, data sources and per-animal sequencing depth|R1, R2, R3-6|ringkas"
    "TabS02|01_bamqc/per_sample_qualimap_summary.tsv 01_bamqc/per_group_qualimap_summary.tsv|Qualimap mapping rate, duplicates and coverage per animal and group|R1, R3-6|ringkas"
    "TabS03|20_qc_summary/TableS_Madura_filter_steps_by_group.tsv 02_filter/filter_counts.tsv|Madura SNP filtering steps and polymorphic SNPs per group|R1, R3-5, R3-6|ya"
    "TabS04|20_qc_summary/TableS_SNP_flow_per_VCF.tsv|SNP numbers and quality from raw VCF to analysis dataset, per data source|R1, R3-1, R3-5|ya"
    "TabS05|17_vcfqc/vcf_qc_summary_all.tsv 17_vcfqc/snps_per_chrom_wide.tsv|QC summary per VCF (Ts/Tv, QUAL, depth, missingness, MAF) and SNPs per chromosome|R3-5|tidak"
    "TabS06|02_filter/per_sample_vcf_qc.tsv 17_vcfqc/per_sample_qc_group_summary.tsv|Per-animal VCF QC (genotypes, heterozygosity, missingness)|R1, R3-6|ringkas"
    "TabS07|20_qc_summary/TableS_quality_per_group.tsv 20_qc_summary/TableS_STM_vs_PTM_quality_tests.tsv|Data quality per group and STM vs PTM tests|R1, R3-6|ya"
    "TabS08|03_harmonize/liftover_eval/liftover_summary.tsv 03_harmonize/liftover_eval/liftover_per_chrom.tsv 03_harmonize/liftover_eval/liftover_by_maf.tsv 03_harmonize/liftover_eval/overlap_with_Madura.tsv|Liftover evaluation of the B. indicus dataset|R1, R3-1|ringkas"
    "TabS09|03_harmonize/harmonization_counts.tsv 03_harmonize/dataset_character.tsv 03_harmonize/batch_group_stats.tsv|Harmonisation of the comparison datasets and batch diagnostics|R1, R3-1|ya"
    "TabS10|04_structure/pca_global_common_variance.tsv 04_structure/pca_madura_variance.tsv 18_paper_figures/PCA_covariates_global_common_tests.tsv 18_paper_figures/PCA_covariates_madura_tests.tsv|PCA variance explained (of total variance) and covariate/batch tests|R1, R2, R3-1|ya"
    "TabS11|04_structure/admixture_global/cv_summary.tsv 04_structure/admixture_global/replicate_consistency.tsv|ADMIXTURE cross-validation and replicate consistency|R3-8|ringkas"
    "TabS12|05_kinship/related_pairs.tsv 05_kinship/kinship_summary.tsv|Related pairs and kinship summary|R1, R2, R3-3|ya"
    "TabS13|06_diversity/diversity_summary.tsv 06_diversity/ne_historical.tsv|Genetic diversity and historical Ne|R1, R3-7, R3-17|ya"
    "TabS14|07_fst/fst_threshold.tsv 07_fst/fst_distribution.tsv 07_fst/permutation_summary.tsv 12_loo/loo_overview.txt|F_ST thresholds, distribution, permutation null model and leave-one-out|R1, R3-3, R3-9|ya"
    "TabS15|08_daf/daf_funnel.tsv 08_daf/candidate_support_summary.tsv|Directional allele-frequency differences and genotype support of candidate SNPs|R1, R3-9, R3-18|ringkas"
    "TabS16|09_private/private_snps.tsv 09_private/downsampling_summary.tsv|Population-specific SNPs and balanced downsampling|R1, R3-4|ya"
    "TabS17|10_roh/roh_HQ_group_summary.tsv 10_roh/roh_HQ_class_summary.tsv 10_roh/roh_HQ_tests.tsv 10_roh/roh_HQ_per_individual.tsv|ROH per group, length classes, tests and per animal (PLINK, no LD pruning)|R1, R3-10, R3-12|ya"
    "TabS18|10_roh/roh_sensitivity_summary.tsv 10_roh/roh_pruned_OLD_group_summary.tsv|ROH parameter sensitivity and the LD-pruned version of the original submission|R2, R3-10|ringkas"
    "TabS19|22_bcftools_roh/TableS_ROH_plink_vs_bcftools.tsv 22_bcftools_roh/bcfroh_group_summary.tsv 22_bcftools_roh/bcfroh_settings.tsv|ROH from bcftools roh compared with PLINK|R1, R3-10|ringkas"
    "TabS20|11_islands/island_robustness.tsv 18_paper_figures/ROH_island_islands_with_genes.tsv|ROH islands at several thresholds, overlap with F_ST regions, and genes|R1, R3-11|ya"
    "TabS21|14_annotation/Table1_candidate_regions.tsv 14_annotation/candidate_SNPs_STM_nearest_gene.tsv 14_annotation/candidate_SNPs_PTM_nearest_gene.tsv|All top F_ST candidate regions with genes, and candidate SNPs with nearest genes|R1, R3-14, R3-18|ya (Tabel 1 = ringkasan)"
    "TabS22|15_enrichment/enrichment_all_terms.tsv 15_enrichment/enrichment_gene_set_sizes.tsv|GO/KEGG enrichment, all tested terms with BH-FDR and explicit background|R1, R3-13, R3-24|ringkas"
    "TabS23|21_sensitivity/TableS_sensitivity_summary.tsv 21_sensitivity/dp8_snp_counts.tsv 21_sensitivity/depth_vs_metrics.tsv|Coverage sensitivity analyses|R1, R3-3, R3-6|ringkas"
    "TabS24|00_setup/main_vs_n21_key_metrics.tsv|Key results with and without the low-coverage animal HL21_03|R1, R3-3|ringkas"
    "TabS25|N21:19_paper_baseline/tables/paper_vs_revision.tsv|Original submission versus revised analysis|R1, R3|tidak"
    "FigS21|13_xpehh/xpehh_manhattan.png|Genome-wide XP-EHH between STM and PTM (Beagle-phased haplotypes, thinned to 1 SNP/kb)|R1|ya"
    "TabS27|13_xpehh/xpehh_summary.tsv 13_xpehh/xpehh_fst_overlap_perm.tsv 14_annotation/xpehh_regions_STM_genes.tsv 14_annotation/xpehh_regions_PTM_genes.tsv|XP-EHH summary, candidate regions with genes, and overlap with top F_ST regions (permutation test)|R1|ya"
    "TabS26|00_setup/software_versions.tsv 00_setup/config_used.sh 00_setup/config_base_used.sh|Software versions and all analysis parameters (reproducibility)|R3-23|tidak"
  )
  local idx="$S/SUPPLEMENTARY_INDEX.tsv" it code files title rev main f src base sfx n
  echo -e "item\tfile_in_package\tsource\ttitle\treviewer_comment\talso_in_Results\tstatus" > "$idx"
  for it in "${items[@]}"; do
    IFS='|' read -r code files title rev main <<< "$it"
    n=0
    for f in $files; do
      n=$((n + 1)); sfx=""; [[ $(wc -w <<< "$files") -gt 1 ]] && sfx=$(echo abcdefghijklmnop | cut -c"$n")
      if [[ "$f" == N21:* ]]; then [[ -n "$X" ]] || { echo -e "$code$sfx\t-\t$f\t$title\t$rev\t$main\tskip (no SUPP_COMPARE_DIR)" >> "$idx"; continue; }
        src="$X/${f#N21:}"; else src="$OUTDIR/$f"; fi
      base=$(basename "$src")
      local dst; [[ $code == FigS* ]] && dst="$S/figures/${code}${sfx}_$base" || dst="$S/tables/${code}${sfx}_$base"
      if [[ -d "$src" ]]; then mkdir -p "$dst"; cp -r "$src"/. "$dst"/ 2>/dev/null || true; echo -e "$code$sfx\t${dst#"$S"/}\t$f\t$title\t$rev\t$main\tok (folder)" >> "$idx"
      elif [[ -s "$src" ]]; then cp "$src" "$dst"; echo -e "$code$sfx\t${dst#"$S"/}\t$f\t$title\t$rev\t$main\tok" >> "$idx"
      else echo -e "$code$sfx\t-\t$f\t$title\t$rev\t$main\tMISSING" >> "$idx"; fi
    done
  done
  # semua tabel dalam satu workbook (satu sheet per file), bila openxlsx/writexl tersedia
  Rscript "$RDIR/supp_tables_xlsx.R" "$S/tables" "$S/Supplementary_Tables.xlsx" > "$LOGDIR/supp_xlsx.log" 2>&1 \
    || log "  (xlsx dilewati: openxlsx/writexl tidak ada; tabel TSV tetap lengkap)"
  log "  suplemen: $(awk -F'\t' 'NR>1 && $7 ~ /^ok/' "$idx" | wc -l) file ok, $(awk -F'\t' '$7=="MISSING"' "$idx" | wc -l) hilang (lihat SUPPLEMENTARY_INDEX.tsv)"
  awk -F'\t' '$7=="MISSING"{print "    hilang: "$1" "$3}' "$idx" | tee -a "$LOGDIR/pipeline.log" >&2 || true
}

###############################################################################
# 18 GAMBAR GAYA PAPER DARI DATA REVISI
###############################################################################
step18() {
  local D="$OUTDIR/18_paper_figures"; mkdir -p "$D"; log "18 gambar gaya paper (data revisi)"
  local meta="NA"; [[ -n "${META_CSV:-}" && -f "$META_CSV" ]] && meta="$META_CSV"
  [[ "$meta" == NA ]] && log "  meta_data.csv tidak ditemukan -> Breed/Bangsa diturunkan dari sample_info (isi META_CSV di config)"
  local S4="$OUTDIR/04_structure"
  for p in pca_global_common pca_global_union pca_madura; do
    [[ -f "$S4/$p.eigenvec" ]] || continue
    Rscript "$RDIR/paper_pca.R" "$S4/$p.eigenvec" "$S4/$p.eigenval" "$meta" "$SINFO" "$D/PCA_${p#pca_}" trace "$S4/$p.trace" \
      > "$LOGDIR/paper_pca_$p.log" 2>&1 || log "  PERINGATAN: paper_pca $p gagal (lihat log)"
  done
  # PCA kovariat (efek batch, lokasi, run sekuensing, kedalaman, jenis kelamin) -> suplemen
  local DPF="$OUTDIR/01_bamqc/per_sample_depth_best.tsv"; [[ -s "$DPF" ]] || DPF="$OUTDIR/01_bamqc/per_sample_depth_from_VCF.tsv"; [[ -s "$DPF" ]] || DPF=NA
  for p in pca_global_common pca_global_union pca_madura; do
    [[ -f "$S4/$p.eigenvec" ]] || continue
    Rscript "$RDIR/paper_pca_covariates.R" "$S4/$p.eigenvec" "$S4/$p.eigenval" "$S4/$p.trace" "$meta" "$SINFO" "$DPF" \
      "$D/PCA_covariates_${p#pca_}" "$(case $p in pca_global_common) echo "Global PCA (shared sites)";; pca_global_union) echo "Global PCA (union merge, original submission)";; *) echo "Madura PCA";; esac): population, data source, sequencing run, depth and location" \
      > "$LOGDIR/paper_pca_cov_$p.log" 2>&1 || log "  PERINGATAN: PCA kovariat $p gagal (lihat log)"
  done

  local A="$S4/admixture_global"
  if [[ -s "$A/cv_summary.tsv" ]]; then
    local ks=()
    for K in ${PAPER_K//,/ }; do
      local b; b=$(awk -v k="$K" 'NR>1 && $1==k{print $4}' "$A/cv_summary.tsv")
      [[ -n "$b" && -f "$A/K${K}_r${b}/data.$K.Q" ]] || continue
      cp "$A/K${K}_r${b}/data.$K.Q" "$D/admix_best.$K.Q"; ks+=("$K")
    done
    awk 'NR>1{print "CV error (K="$1"): "$2}' "$A/cv_summary.tsv" > "$D/admix_cv.txt"
    if [[ ${#ks[@]} -gt 0 ]]; then
      Rscript "$RDIR/paper_admixture.R" "$A/data.fam" "$meta" "$SINFO" "$D/admix_best.{K}.Q" "$D/admix_cv.txt" \
        "$(IFS=,; echo "${ks[*]}")" "$D/ADMIXTURE_common.png" paper > "$LOGDIR/paper_admixture.log" 2>&1 \
        || log "  PERINGATAN: paper_admixture gagal (lihat log)"
    fi
  fi
  local I="$OUTDIR/11_islands"
  if [[ -s "$I/roh_freq_STM.bed" || -s "$I/roh_freq_PTM.bed" ]]; then
    Rscript "$RDIR/paper_roh_island.R" "$I/roh_freq_STM.bed" "$I/roh_freq_PTM.bed" "$GENES_BED" "$D/ROH_island" \
      "$PAPER_ISLAND_THR" "$((ISLAND_WIN/1000))" > "$LOGDIR/paper_roh_island.log" 2>&1 || log "  PERINGATAN: paper_roh_island gagal"
  fi
  local P9="$OUTDIR/09_private/private_snps.tsv"
  if [[ -s "$OUTDIR/08_daf/daf_top_STM.bed" && -s "$P9" ]]; then
    awk -F'\t' 'BEGIN{print "item\tvalue"} $1=="min_AC"{print "STM_only\t"$6; print "PTM_only\t"$7; print "shared\t"$8}' "$P9" > "$D/venn_counts.tsv"
    Rscript "$RDIR/paper_circos.R" "$OUTDIR/08_daf/daf_top_STM.bed" "$OUTDIR/08_daf/daf_top_PTM.bed" "$OUTDIR/07_fst/fst_all_windows.bed" \
      "$GENOME" "$D/venn_counts.tsv" "$D/circos_dAF_FST.png" STM PTM > "$LOGDIR/paper_circos.log" 2>&1 \
      || log "  PERINGATAN: paper_circos gagal (paket circlize?)"
  fi
  # (Venn + pie dampak VEP tidak dipakai di naskah revisi)
  local EN="$OUTDIR/15_enrichment/enrichment_all_terms.tsv"
  if [[ -s "$EN" ]]; then
    rm -f -- "${D:?}"/Enrichment_alluvial_* 2>/dev/null || true
    Rscript "$RDIR/paper_dotplot.R" "$EN" "$D/Enrichment_dotplot" "${DOT_PMAX:-0.05}" "${DOT_TOPN:-10}" \
      STM PTM allTopFST ROHisland_STM ROHisland_PTM > "$LOGDIR/paper_dotplot.log" 2>&1 \
      || log "  PERINGATAN: dot plot enrichment gagal (lihat log)"
  fi
  # daftar gambar: utama (analisis revisi) vs suplemen (pembanding)
  {
    echo -e "gambar_naskah\tfile\tisi"
    echo -e "Figure 1A\tPCA_global_common.png\tPCA global, irisan situs (analisis utama), % dari total varians"
    echo -e "Figure 1B\tPCA_madura.png\tPCA Madura (STM vs PTM)"
    echo -e "Figure 1C\tADMIXTURE_common.png\tADMIXTURE K=${PAPER_K}, replikasi log-likelihood tertinggi"
    echo -e "Figure 2\tcircos_dAF_FST.png\tdAF top 1% STM/PTM, F_ST window, Venn SNP spesifik (AC>=${PRIVATE_MIN_AC})"
    echo -e "Figure 3A-B\tROH_island_AB.png\tROH island STM/PTM tanpa LD pruning, window $((ISLAND_WIN/1000)) kb, >= $(awk -v t="$PAPER_ISLAND_THR" 'BEGIN{print t*100}')%"
    echo -e "Figure 4A-D\tEnrichment_dotplot_STM_PTM.png\tdot plot KEGG (A,C) & GO BP/CC/MF (B,D) STM dan PTM (gaya dot_plot_pathway.r); term P<${DOT_PMAX:-0.05}, warna = Benjamini (BH)"
    echo -e "Figure 4 (opsi) / Supplementary\tEnrichment_dotplot_allTopFST.png, Enrichment_dotplot_ROHisland_STM_PTM.png (+ _terms_plotted.tsv)\tdot plot gen region F_ST teratas dan gen ROH island"
    echo -e "Supplementary\t../22_bcftools_roh/ (TableS_ROH_plink_vs_bcftools.tsv, FigureS_ROH_plink_vs_bcftools.png)\tROH bcftools roh (HMM) vs PLINK tanpa pruning"
    echo -e "Supplementary\t../21_sensitivity/TableS_sensitivity_summary.tsv, FigureS_depth_vs_metrics.png\tsensitivitas: genotipe DP>=${SENS_GT_DP}, tanpa pencilan coverage (<${LOWCOV_MAX_DEPTH}x / >${HIGHCOV_MIN_DEPTH}x), korelasi kedalaman"
    echo -e "Supplementary\t../14_annotation/vep/candidate_SNPs_VEP.tsv\tkonsekuensi & dampak VEP SNP kandidat"
    echo -e "Supplementary\t../01_bamqc/per_sample_qualimap.tsv\tmapping rate, duplikat, coverage (Qualimap)"
    echo -e "Supplementary\tPCA_covariates_global_common.png (+ _tests.tsv)\tPCA global: Species/Breed, sumber data, run sekuensing, kedalaman, sex, lokasi + uji R2 (R1, R2, R3-1)"
    echo -e "Supplementary\tPCA_covariates_madura.png (+ _tests.tsv, _group_by_location.tsv)\tPCA Madura: run sekuensing, kedalaman, sex (dikoreksi STM/PTM); tipe = lokasi (confounding)"
    echo -e "Supplementary\tPCA_covariates_global_union.png\tsama, untuk union merge (cara paper lama)"
    echo -e "Supplementary\t../03_harmonize/liftover_eval/FigureS_liftover.png (+ liftover_summary.tsv)\tliftover B. indicus: varian sebelum/sesudah per kromosom & MAF, status alel, pergeseran (R1, R3-1)"
    echo -e "Supplementary\t../20_qc_summary/TableS_SNP_flow_per_VCF.tsv, FigureS_SNP_flow.png\tjumlah & kualitas SNP per VCF dari mentah sampai dataset analisis (R1, R3-5, R3-6)"
    echo -e "Supplementary\t../20_qc_summary/TableS_Madura_filter_steps_by_group.tsv\ttahap filter Madura + SNP polimorfik per kelompok STM/PTM"
    echo -e "Supplementary\t../20_qc_summary/TableS_quality_per_group.tsv, FigureS_quality_per_group.png\tkedalaman, heterozigositas, missing per kelompok"
    echo -e "Supplementary\tPCA_global_union.png\tPCA union merge (cara paper lama) - pembanding efek batch"
    echo -e "Supplementary\t../04_structure/pca_global_common_by_source.png\tPCA diwarnai sumber data (uji batch)"
    echo -e "Supplementary\t../19_paper_baseline/figure/*\treproduksi gambar paper lama + tables/paper_vs_revision.tsv"
  } > "$D/FIGURE_MAP.tsv"
  log "  gambar: $(find "$D" -maxdepth 1 -name '*.png' | wc -l) file di $D (peta: FIGURE_MAP.tsv)"
}

###############################################################################
# 19 REPRODUKSI PERSIS ANALISIS PAPER LAMA (analysis.sh di server)
###############################################################################
roh_window_freq() { # $1 .hom  $2 list  $3 n  $4 windows.bed  -> stdout: chr start end n_ind freq
  awk 'NR==FNR{a[$1];next} FNR>1 && ($2 in a){c=$4; sub(/^chr/,"",c); print c"\t"$7-1"\t"$8"\t"$2}' "$2" "$1" |
    sort -k1,1 -k2,2n | bedtools intersect -a "$4" -b - -wa -wb |
    awk -v n="$3" '{k=$1"\t"$2"\t"$3; if(!((k,$7) in s)){s[k,$7]; c[k]++}} END{for(k in c) printf "%s\t%d\t%.4f\n",k,c[k],c[k]/n}' |
    sort -k1,1 -k2,2n
}
step19() {
  local D="$OUTDIR/19_paper_baseline"; local W="$D/work" F="$D/figure" T="$D/tables"
  mkdir -p "$W"/{01_qc,02_filter,04_merge,05_pca,05_pca_madura,06_subset,07_isec,07_isec_stats,09_fst,10_roh,11_islands,12_admixture,13_admixture_madura,14_af} "$F" "$T"
  log "19 reproduksi analisis paper lama (MAF=$PAPER_MAF, max-missing=$PAPER_MISS)"
  local meta="NA"; [[ -n "${META_CSV:-}" && -f "$META_CSV" ]] && meta="$META_CSV"

  # 01 QC QUAL/DP (vcffilter seperti aslinya; bila tidak ada, bcftools dengan arti yang sama)
  local P IN
  for P in madura bosjava india; do
    case $P in madura) IN="$MADURA_RAW_VCF";; bosjava) IN="$BOSJAVA_VCF";; india) IN="$INDIA_VCF";; esac
    if have vcffilter; then
      vcffilter -f 'QUAL > 20 & DP > 4' "$IN" | bgzip -c > "$W/01_qc/$P.qc.vcf.gz"
    elif grep -q '##INFO=<ID=DP,' <(bcftools view -h "$IN"); then
      bcftools view --threads "$THREADS" -i 'QUAL>20 && INFO/DP>4' "$IN" -Oz -o "$W/01_qc/$P.qc.vcf.gz"
    else
      log "  $P: tidak ada INFO/DP dan vcffilter tidak tersedia -> filter QUAL/DP dilewati (data imputasi)"
      bcftools view --threads "$THREADS" "$IN" -Oz -o "$W/01_qc/$P.qc.vcf.gz"
    fi
    tabix -f -p vcf "$W/01_qc/$P.qc.vcf.gz"
    vcftools --gzvcf "$W/01_qc/$P.qc.vcf.gz" --maf "$PAPER_MAF" --max-missing "$PAPER_MISS" --recode --recode-INFO-all \
      --out "$W/02_filter/$P" > "$W/02_filter/$P.vcftools.log" 2>&1
    bgzip -f "$W/02_filter/$P.recode.vcf"; tabix -f -p vcf "$W/02_filter/$P.recode.vcf.gz"
    rm -f "$W/01_qc/$P.qc.vcf.gz"*
  done

  # 04-05 merge (union, tanpa filter tambahan) + PCA global
  bcftools merge "$W/02_filter/bosjava.recode.vcf.gz" "$W/02_filter/india.recode.vcf.gz" "$W/02_filter/madura.recode.vcf.gz" \
    -Oz -o "$W/04_merge/merged.autosome.vcf.gz"; tabix -f -p vcf "$W/04_merge/merged.autosome.vcf.gz"
  local pl=(--allow-extra-chr --chr-set 29)
  plink --vcf "$W/04_merge/merged.autosome.vcf.gz" "${pl[@]}" --snps-only --double-id --make-bed --out "$W/05_pca/pca_all" >/dev/null 2>&1
  plink --bfile "$W/05_pca/pca_all" "${pl[@]}" --indep-pairwise 50 10 0.2 --out "$W/05_pca/pca_all" >/dev/null 2>&1
  plink --bfile "$W/05_pca/pca_all" "${pl[@]}" --extract "$W/05_pca/pca_all.prune.in" --make-bed --out "$W/05_pca/pca_all.pruned" >/dev/null 2>&1
  plink --bfile "$W/05_pca/pca_all.pruned" "${pl[@]}" --pca 4 --out "$W/05_pca/pca_all.pruned" >/dev/null 2>&1
  plink --vcf "$W/02_filter/madura.recode.vcf.gz" "${pl[@]}" --snps-only --double-id --make-bed --out "$W/05_pca_madura/madura" >/dev/null 2>&1
  plink --bfile "$W/05_pca_madura/madura" "${pl[@]}" --indep-pairwise 50 10 0.2 --out "$W/05_pca_madura/madura" >/dev/null 2>&1
  plink --bfile "$W/05_pca_madura/madura" "${pl[@]}" --extract "$W/05_pca_madura/madura.prune.in" --make-bed --out "$W/05_pca_madura/madura.pruned" >/dev/null 2>&1
  plink --bfile "$W/05_pca_madura/madura.pruned" "${pl[@]}" --pca 4 --out "$W/05_pca_madura/madura.pruned" >/dev/null 2>&1

  # 06-07 subset (--min-ac=1) + isec  (0000 = PTM saja, 0001 = STM saja, 0002 = bersama)
  bcftools view -S "$PTM_LIST" --min-ac=1 "$W/02_filter/madura.recode.vcf.gz" -Oz -o "$W/06_subset/pelaihari.vcf.gz"; tabix -f -p vcf "$W/06_subset/pelaihari.vcf.gz"
  bcftools view -S "$STM_LIST" --min-ac=1 "$W/02_filter/madura.recode.vcf.gz" -Oz -o "$W/06_subset/madura.vcf.gz";    tabix -f -p vcf "$W/06_subset/madura.vcf.gz"
  bcftools isec -p "$W/07_isec" "$W/06_subset/pelaihari.vcf.gz" "$W/06_subset/madura.vcf.gz"
  local i; for i in 0000 0001 0002; do
    bcftools view -H -v snps -m2 -M2 "$W/07_isec/$i.vcf" | wc -l > "$W/07_isec_stats/${i}_snp_count.txt"
  done
  { echo -e "item\tvalue"; echo -e "STM_only\t$(cat "$W/07_isec_stats/0001_snp_count.txt")"
    echo -e "PTM_only\t$(cat "$W/07_isec_stats/0000_snp_count.txt")"; echo -e "shared\t$(cat "$W/07_isec_stats/0002_snp_count.txt")"; } > "$T/venn_counts.tsv"
  rm -f "$W"/07_isec/*.vcf

  # 08 F_ST (urutan pop seperti aslinya: Pelaihari lalu Madura)
  vcftools --gzvcf "$W/02_filter/madura.recode.vcf.gz" --weir-fst-pop "$PTM_LIST" --weir-fst-pop "$STM_LIST" \
    --fst-window-size 40000 --fst-window-step 20000 --out "$W/09_fst/fst_madura" > "$W/09_fst/vcftools.log" 2>&1

  # 09 ROH pada data LD-pruned dengan parameter Methods (persis seperti aslinya)
  plink --bfile "$W/05_pca_madura/madura.pruned" --chr-set 29 --homozyg --homozyg-window-snp 50 --homozyg-snp 50 --homozyg-kb 300 \
    --homozyg-density 50 --homozyg-gap 1000 --homozyg-window-missing 5 --homozyg-window-threshold 0.05 --homozyg-window-het 3 \
    --out "$W/10_roh/roh_madura" >/dev/null 2>&1
  Rscript "$RDIR/roh_stats.R" "$W/10_roh/roh_madura.hom" "$W/05_pca_madura/madura.pruned.fam" "$SINFO" \
    "$(cat "$OUTDIR/00_setup/autosome_length_bp.txt")" NA "$T/roh_paper" > "$LOGDIR/paperbase_roh.log" 2>&1 || log "  PERINGATAN: roh_stats (paper) gagal"
  bedtools makewindows -g "$GENOME" -w "$PAPER_ISLAND_WIN" | sort -k1,1 -k2,2n > "$W/11_islands/windows.bed"
  roh_window_freq "$W/10_roh/roh_madura.hom" "$STM_LIST" "$(wc -l < "$STM_LIST")" "$W/11_islands/windows.bed" > "$W/11_islands/roh_freq_STM.bed"
  roh_window_freq "$W/10_roh/roh_madura.hom" "$PTM_LIST" "$(wc -l < "$PTM_LIST")" "$W/11_islands/windows.bed" > "$W/11_islands/roh_freq_PTM.bed"

  # 12-13 ADMIXTURE (--geno 0.95 seperti aslinya; 1 run per K)
  plink --bfile "$W/05_pca/pca_all.pruned" --geno 0.95 --make-bed --chr-set 29 --out "$W/12_admixture/pca_all.clean" >/dev/null 2>&1
  plink --bfile "$W/05_pca_madura/madura.pruned" --geno 0.95 --chr-set 29 --make-bed --out "$W/13_admixture_madura/madura.clean" >/dev/null 2>&1
  if have admixture; then
    local K
    for K in 2 3 4; do ( cd "$W/12_admixture" && admixture --cv -j"$THREADS" pca_all.clean.bed "$K" > "log$K.out" 2>&1 ); done
    grep -h CV "$W"/12_admixture/log*.out > "$W/12_admixture/cv_error.txt" || true
    for K in 1 2 3; do ( cd "$W/13_admixture_madura" && admixture --cv -j"$THREADS" madura.clean.bed "$K" > "log$K.out" 2>&1 ); done
    grep -h CV "$W"/13_admixture_madura/log*.out > "$W/13_admixture_madura/cv_error.txt" || true
  fi

  # 14 AF divergence (frekuensi alel PERTAMA dari vcftools --freq, AF > 0.6 vs < 0.3, persis seperti aslinya)
  vcftools --gzvcf "$W/06_subset/pelaihari.vcf.gz" --freq --out "$W/14_af/pelaihari" >/dev/null 2>&1
  vcftools --gzvcf "$W/06_subset/madura.vcf.gz"    --freq --out "$W/14_af/madura"    >/dev/null 2>&1
  for P in pelaihari madura; do
    awk 'NR>1{match($5,/:[0-9.]+/); af=substr($5,RSTART+1,RLENGTH-1)+0; print $1":"$2, af}' "$W/14_af/$P.frq" | LC_ALL=C sort > "$W/14_af/${P}_AF.txt"
  done
  LC_ALL=C join "$W/14_af/pelaihari_AF.txt" "$W/14_af/madura_AF.txt" > "$W/14_af/AF_merged.txt"
  awk '$2>0.6 && $3<0.3' "$W/14_af/AF_merged.txt" > "$W/14_af/pelaihari_specific_snps.txt"
  awk '$3>0.6 && $2<0.3' "$W/14_af/AF_merged.txt" > "$W/14_af/madura_specific_snps.txt"
  awk '{split($1,a,":"); c=a[1]; sub(/^chr/,"",c); print c"\t"a[2]-1"\t"a[2]"\t"$3-$2}' "$W/14_af/madura_specific_snps.txt"    > "$W/14_af/STM_specific.bed"
  awk '{split($1,a,":"); c=a[1]; sub(/^chr/,"",c); print c"\t"a[2]-1"\t"a[2]"\t"$2-$3}' "$W/14_af/pelaihari_specific_snps.txt" > "$W/14_af/PTM_specific.bed"
  awk 'NR>1{c=$1; sub(/^chr/,"",c); print c"\t"$2-1"\t"$3"\t"$5}' "$W/09_fst/fst_madura.windowed.weir.fst" > "$W/09_fst/fst_windows.bed"

  # gambar gaya paper
  Rscript "$RDIR/paper_pca.R" "$W/05_pca/pca_all.pruned.eigenvec" "$W/05_pca/pca_all.pruned.eigenval" "$meta" "$SINFO" "$F/PCA_all" top NA \
    > "$LOGDIR/paperbase_pca_all.log" 2>&1 || log "  PERINGATAN: PCA_all (paper) gagal"
  Rscript "$RDIR/paper_pca.R" "$W/05_pca_madura/madura.pruned.eigenvec" "$W/05_pca_madura/madura.pruned.eigenval" "$meta" "$SINFO" "$F/PCA_Madura" top NA \
    > "$LOGDIR/paperbase_pca_madura.log" 2>&1 || log "  PERINGATAN: PCA_Madura (paper) gagal"
  if [[ -s "$W/12_admixture/cv_error.txt" ]]; then
    Rscript "$RDIR/paper_admixture.R" "$W/12_admixture/pca_all.clean.fam" "$meta" "$SINFO" "$W/12_admixture/pca_all.clean.{K}.Q" \
      "$W/12_admixture/cv_error.txt" 2,3,4 "$F/ADMIXTURE_all.png" paper > "$LOGDIR/paperbase_admix.log" 2>&1 || log "  PERINGATAN: ADMIXTURE (paper) gagal"
    Rscript "$RDIR/paper_admixture.R" "$W/13_admixture_madura/madura.clean.fam" "$meta" "$SINFO" "$W/13_admixture_madura/madura.clean.{K}.Q" \
      "$W/13_admixture_madura/cv_error.txt" 1,2,3 "$F/ADMIXTURE_Madura.png" rainbow > "$LOGDIR/paperbase_admix_mad.log" 2>&1 || true
  fi
  Rscript "$RDIR/paper_roh_island.R" "$W/11_islands/roh_freq_STM.bed" "$W/11_islands/roh_freq_PTM.bed" "$GENES_BED" "$F/ROH_island" \
    "$PAPER_ISLAND_THR" "$((PAPER_ISLAND_WIN/1000))" > "$LOGDIR/paperbase_roh_island.log" 2>&1 || log "  PERINGATAN: ROH island (paper) gagal"
  Rscript "$RDIR/paper_circos.R" "$W/14_af/STM_specific.bed" "$W/14_af/PTM_specific.bed" "$W/09_fst/fst_windows.bed" "$GENOME" \
    "$T/venn_counts.tsv" "$F/circos_AF_FST.png" STM PTM > "$LOGDIR/paperbase_circos.log" 2>&1 || log "  PERINGATAN: circos (paper) gagal"

  paper_vs_revision "$D"
  rm -f "$W/04_merge/merged.autosome.vcf.gz"*
  log "  selesai: $D (tabel perbandingan: $T/paper_vs_revision.tsv)"
}

paper_vs_revision() { # tabel ringkas: angka analisis paper lama vs pipeline revisi
  local D=$1 W="$1/work" T="$1/tables" O="$OUTDIR"
  pcts() { [[ -f "$1" ]] && awk 'NR<=4{v[NR]=$1; t+=$1} END{printf "%.2f / %.2f\n", v[1]/t*100, v[2]/t*100}' "$1" || echo NA; }   # % dari 4 PC pertama (cara paper)
  col() { [[ -f "$1" ]] && awk -F'\t' -v k="$2" -v c="$3" '$1==k{print $c; exit}' "$1" || echo NA; }
  cnt() { [[ -f "$1" ]] && wc -l < "$1" || echo NA; }
  cv()  { [[ -f "$1" ]] && awk '/CV error/{k=$3; gsub(/[^0-9]/,"",k); printf "%sK%s=%s", (n++?" ":""), k, $4} END{print ""}' "$1" || echo NA; }
  fstq(){ [[ -f "$1" ]] && awk 'NR>1{print $5}' "$1" | sort -g | awk '{a[NR]=$1} END{i=int(NR*0.99); print a[i]" (n="NR")"}' || echo NA; }
  isl() { [[ -f "$1" ]] && awk -v t="$PAPER_ISLAND_THR" '$5>=t' "$1" | wc -l || echo NA; }
  {
    echo -e "metric\tpaper_lama\trevisi\tcatatan"
    echo -e "SNP PCA global (LD-pruned)\t$(cnt "$W/05_pca/pca_all.pruned.bim")\t$(cnt "$O/03_harmonize/merged.common.pruned.bim")\tlama: union merge; revisi: irisan situs alel identik"
    echo -e "PC1 / PC2 global (% dari 4 PC, cara paper)\t$(pcts "$W/05_pca/pca_all.pruned.eigenval")\t$(pcts "$O/04_structure/pca_global_common.eigenval")\tkeduanya dihitung dari 4 PC pertama agar sebanding"
    echo -e "PC1 / PC2 global (% total varians)\tNA\t$(col "$O/04_structure/pca_global_common_variance.tsv" PC1 3) / $(col "$O/04_structure/pca_global_common_variance.tsv" PC2 3)\tcara hitung revisi"
    echo -e "SNP PCA Madura (LD-pruned)\t$(cnt "$W/05_pca_madura/madura.pruned.bim")\t$(cnt "$O/02_filter/madura.MAF.pruned.bim")\t"
    echo -e "PC1 / PC2 Madura (% dari 4 PC)\t$(pcts "$W/05_pca_madura/madura.pruned.eigenval")\t$(pcts "$O/04_structure/pca_madura.eigenval")\t"
    echo -e "ADMIXTURE CV\t$(cv "$W/12_admixture/cv_error.txt")\t$(awk 'NR>1{printf "%sK%s=%s", (n++?" ":""), $1, $2}' "$O/04_structure/admixture_global/cv_summary.tsv" 2>/dev/null || echo NA)\trevisi: rata-rata 10 replikasi"
    echo -e "F_ST window: ambang top 1%\t$(fstq "$W/09_fst/fst_madura.windowed.weir.fst")\t$(col "$O/07_fst/fst_threshold.tsv" threshold_weighted_FST 2) (n=$(col "$O/07_fst/fst_threshold.tsv" n_windows_analyzed 2))\trevisi: window >= $FST_MIN_SNP SNP"
    echo -e "SNP spesifik STM / PTM / bersama\t$(col "$T/venn_counts.tsv" STM_only 2) / $(col "$T/venn_counts.tsv" PTM_only 2) / $(col "$T/venn_counts.tsv" shared 2)\t$(awk -F'\t' '$1=="min_AC"{print $6" / "$7" / "$8}' "$O/09_private/private_snps.tsv" 2>/dev/null || echo NA)\trevisi: AC>=$PRIVATE_MIN_AC, call rate per kelompok"
    echo -e "SNP AF>0.6/<0.3 STM / PTM\t$(cnt "$W/14_af/madura_specific_snps.txt") / $(cnt "$W/14_af/pelaihari_specific_snps.txt")\t$(col "$O/08_daf/daf_funnel.tsv" "old_criterion_AF_STM>0.6_PTM<0.3" 2) / $(col "$O/08_daf/daf_funnel.tsv" "old_criterion_AF_PTM>0.6_STM<0.3" 2)\tlama: AF alel pertama (REF); revisi: AF alel ALT"
    echo -e "ROH: jumlah per ekor STM\t$(col "$T/roh_paper_group_summary.tsv" STM 3)\t$(col "$O/10_roh/roh_HQ_group_summary.tsv" STM 3)\tlama: data LD-pruned; revisi: tanpa pruning"
    echo -e "ROH: jumlah per ekor PTM\t$(col "$T/roh_paper_group_summary.tsv" PTM 3)\t$(col "$O/10_roh/roh_HQ_group_summary.tsv" PTM 3)\t"
    echo -e "F_ROH STM\t$(col "$T/roh_paper_group_summary.tsv" STM 8)\t$(col "$O/10_roh/roh_HQ_group_summary.tsv" STM 8)\t"
    echo -e "F_ROH PTM\t$(col "$T/roh_paper_group_summary.tsv" PTM 8)\t$(col "$O/10_roh/roh_HQ_group_summary.tsv" PTM 8)\t"
    echo -e "Window ROH island >= ${PAPER_ISLAND_THR} STM\t$(isl "$W/11_islands/roh_freq_STM.bed") (${PAPER_ISLAND_WIN} bp)\t$(isl "$O/11_islands/roh_freq_STM.bed") (${ISLAND_WIN} bp)\t"
    echo -e "Window ROH island >= ${PAPER_ISLAND_THR} PTM\t$(isl "$W/11_islands/roh_freq_PTM.bed") (${PAPER_ISLAND_WIN} bp)\t$(isl "$O/11_islands/roh_freq_PTM.bed") (${ISLAND_WIN} bp)\t"
  } > "$T/paper_vs_revision.tsv"
  column -t -s$'\t' "$T/paper_vs_revision.tsv" | tee -a "$LOGDIR/pipeline.log" >&2
}

###############################################################################
# MAIN
###############################################################################
ALL=(00 01 02 03 17 20 04 05 06 07 08 09 10 11 12 13 14 15 21 22 18 19 23 16)
if [[ "${STEPS[0]}" == "list" ]]; then sed -n '/^# Step:/,/^####/p' "$0" | sed '$d'; exit 0; fi
[[ "${STEPS[0]}" == "all" ]] && STEPS=("${ALL[@]}")
log "=== mulai: step ${STEPS[*]} | config $CONFIG | output $OUTDIR ==="
# step 00 wajib selesai dulu (menyiapkan daftar autosom, sample_info, dll.)
if [[ "${STEPS[0]}" != "00" ]] && ! is_done step00 || [[ ! -s "$OUTDIR/00_setup/autosomes_vcfnames.tsv" || ! -s "$SINFO" ]]; then
  if [[ " ${STEPS[*]} " != *" 00 "* ]]; then
    log "step 00 belum selesai / file setup tidak lengkap -> step 00 dijalankan dulu"
    rm -f "$DONE/step00"; step00; mark step00; log "step 00 selesai"
  fi
fi
for s in "${STEPS[@]}"; do
  s=$(printf "%02d" "$((10#$s))")
  declare -F "step$s" >/dev/null || die "step tidak dikenal: $s"
  if is_done "step$s"; then log "step $s sudah selesai (FORCE=1 untuk mengulang)"; continue; fi
  "step$s"; mark "step$s"; log "step $s selesai"
done
log "=== semua step yang diminta selesai ==="
