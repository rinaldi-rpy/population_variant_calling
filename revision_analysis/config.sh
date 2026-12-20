#!/usr/bin/env bash
###############################################################################
# KONFIGURASI - Analisis revisi VETWORLD-2026-09-459
# Sesuaikan path dan parameter di bawah ini sebelum menjalankan run_revision.sh
###############################################################################

## ---------- Lokasi di cluster ----------
DATA_DIR=/path/to/project                    # semua VCF & daftar sampel
CODE_DIR=/path/to/project/revision_analysis  # paket skrip ini

## ---------- Software ----------
# bcftools di shared conda env adalah versi 1.6 (terlalu tua). Pasang bcftools >= 1.15 di env sendiri
# (lihat README) lalu isi folder bin-nya di sini; folder ini didahulukan di PATH.
EXTRA_PATH=""          # contoh: /path/to/home/envs/bcf/bin
BASE_PATH=/path/to/conda/env/bin
if [[ -n "$EXTRA_PATH" ]]; then export PATH="$EXTRA_PATH:$BASE_PATH:$PATH"; else export PATH="$BASE_PATH:$PATH"; fi

## ---------- Sumber daya ----------
THREADS=16            # thread per proses
PAR_JOBS=4            # jumlah job paralel (permutasi F_ST, leave-one-out, downsampling)
BEAGLE_MEM=32g        # memori Java untuk Beagle

## ---------- Folder output ----------
OUTDIR=${DATA_DIR}/revision_out

## ---------- Input utama ----------
# VCF joint-calling FreeBayes 21 sapi Madura, SEBELUM filter QUAL/DP
# (di analysis.sh lama: Madura.filtered2.autosome.rmHL197.vcf.gz)
MADURA_RAW_VCF=${DATA_DIR}/Madura.filtered2.autosome.rmHL197.vcf.gz

# VCF pembanding
BOSJAVA_VCF=${DATA_DIR}/bosjava.filtered2.autosome.vcf.gz      # 8 banteng (PRJNA1243309)
INDIA_VCF=${DATA_DIR}/liftover.chr123.vcf.gz                   # indicine, sudah di-liftover ke ARS-UCD2.0

# Evaluasi liftover (step 03): file indicine ASLI sebelum liftover (ARS-UCD1.2, Beagle-imputed, 15 sampel)
INDIA_VCF_PRELIFT=${DATA_DIR}/allchr.beagle.AAI.vcf.gz
LIFTOVER_REJECT=""          # file REJECT dari Picard LiftoverVcf (sangat disarankan)
REF_FASTA_OLD=""            # ARS-UCD1.2 fasta + .fai (opsional, cek REF sebelum liftover)

# Daftar sampel (satu ID per baris, harus sama persis dengan header VCF)
STM_LIST=${DATA_DIR}/madura.txt         # 12 Sonok-type (Madura Island), termasuk HL10
PTM_LIST=${DATA_DIR}/pelaihari.txt      # 9 production-type (Pelaihari)

# File jenis kelamin: ID<TAB>M atau F  (untuk semua 21 Madura)
# Kosongkan ("") jika belum ada -> analisis jenis kelamin dilewati, step lain tetap jalan
SEX_FILE=${DATA_DIR}/sex.txt

# (opsional) batch sekuensing: ID<TAB>batch (flowcell/lane/tanggal run). Kosongkan jika tidak ada
BATCH_FILE=""

## ---------- BAM (opsional) ----------
# Data proyek ini dimulai dari VCF (tidak ada BAM): step 01 memakai FORMAT/DP di VCF sebagai proxy coverage.
BAM_DIR=""
BAM_SUFFIX=".sorted.bam"    # file = ${BAM_DIR}/${ID}${BAM_SUFFIX}
# (opsional) sumber laju duplikat, karena duplikat sudah dibuang Samblaster
SAMBLASTER_LOG_DIR=""       # file ${ID}.samblaster.log
FASTP_JSON_DIR=""           # file ${ID}.json dari fastp

## ---------- Referensi & anotasi ----------
REF_FASTA=""                # ARS-UCD2.0 fasta + .fai (cek REF setelah liftover)
# deteksi otomatis GTF Ensembl ARS-UCD2.0 di DATA_DIR (unduh dulu; lihat README bagian "File yang perlu diunduh")
GTF=$( { ls ${DATA_DIR}/Bos_taurus.ARS-UCD2.0.*.gtf.gz 2>/dev/null | grep -v -E 'chr|abinitio' | head -1; } || true )

## ---------- Software opsional ----------
BEAGLE_JAR=$( { ls ${DATA_DIR}/beagle*.jar 2>/dev/null | head -1; } || true )       # Beagle 5.x untuk phasing (XP-EHH); jika tidak ada, step 13 dilewati
GENETIC_MAP=""              # peta genetik PLINK format (opsional untuk Beagle)
CURRENTNE_BIN=currentNe     # currentNe (estimasi Ne kontemporer); dilewati jika tidak ada

## ---------- Parameter QC varian ----------
QUAL_MIN=20                 # QUAL > 20
SITE_DP_MIN=4               # INFO/DP (total kedalaman situs) > 4
GT_DP_MIN=4                 # genotipe dengan FORMAT/DP < 4 dijadikan missing
GT_GQ_MIN=20                # genotipe dengan FORMAT/GQ < 20 dijadikan missing
MAX_MISSING=0.10            # call rate situs minimal 90%
MAF_MIN=0.05                # MAF untuk F_ST, dAF, PCA, kekerabatan, XP-EHH
SAMPLE_MAX_MISSING=0.10     # sampel dengan missing > 10% ditandai
MERGED_MAX_MISSING=0.05     # missingness untuk dataset gabungan (PCA/ADMIXTURE)

## ---------- LD pruning ----------
LD_WIN=50; LD_STEP=10; LD_R2=0.2

## ---------- ADMIXTURE ----------
ADMIX_K_MIN=2; ADMIX_K_MAX=5; ADMIX_REPS=10

## ---------- F_ST / dAF ----------
FST_WIN=40000; FST_STEP=20000; FST_MIN_SNP=5
TOP_FRAC=0.01               # top 1%
MIN_POP_CALLRATE=0.8        # call rate minimal di tiap populasi untuk dAF / SNP privat
N_PERM=100                  # permutasi label populasi (null model F_ST)

## ---------- SNP spesifik populasi ----------
PRIVATE_MIN_AC=2            # minimal allele count di populasi pemilik
N_DOWNSAMPLE=50             # ulangan downsampling STM 12 -> 9

## ---------- ROH ----------
ROH_WINDOW_SNP=50; ROH_SNP=50; ROH_KB=300; ROH_DENSITY=50; ROH_GAP=1000
ROH_WINDOW_MISSING=5; ROH_WINDOW_THRESHOLD=0.05; ROH_WINDOW_HET=3
ROH_COMPARE_PRUNED=1        # 1 = jalankan juga versi lama (data LD-pruned) untuk perbandingan
# Set parameter alternatif untuk uji sensitivitas ROH (nama:window_snp:snp:kb:density:gap:win_missing:win_threshold:win_het)
ROH_SENS_SETS="default:50:50:300:50:1000:5:0.05:3 strict_het1:50:50:300:50:1000:5:0.05:1 len500kb:100:100:500:50:500:5:0.05:1 len1Mb:100:100:1000:50:500:5:0.05:1"
ISLAND_WIN=50000
ISLAND_THRESHOLDS="0.3 0.4 0.5"
ISLAND_ENRICH_THR=0.5       # ambang island yang gen-nya diuji enrichment
N_SHUFFLE=1000              # permutasi overlap ROH island vs F_ST

## ---------- LD decay & Ne historis ----------
LD_THIN=100000              # jumlah SNP acak per populasi untuk r2
LD_MAX_KB=2000              # jarak maksimum pasangan SNP
CM_PER_MB=1.0               # asumsi laju rekombinasi

## ---------- Anotasi gen ----------
GENE_FLANK=0                # bp di kiri-kanan region saat mencari gen yang overlap

## ---------- Gambar gaya paper (step 18) & reproduksi paper lama (step 19) ----------
# meta_data.csv (kolom ID, Breed, Bangsa) yang dipakai untuk gambar paper; dicari otomatis di lokasi lama
META_CSV=$( { ls ${CODE_DIR}/data/meta_data.csv ${CODE_DIR}/meta_data.csv ${DATA_DIR}/meta_data.csv ${DATA_DIR}/05_pca/meta_data.csv ${DATA_DIR}/05_pca_madura/meta_data.csv ${DATA_DIR}/13_admixture_madura/meta_data.csv 2>/dev/null | head -1; } || true )
PAPER_K="2,3,4"             # K ADMIXTURE yang digambar (seperti paper)
PAPER_MAF=0.05              # parameter analysis.sh lama
PAPER_MISS=0.9
PAPER_ISLAND_WIN=40000      # ROH_detection.r lama memakai window 40 kb
PAPER_ISLAND_THR=0.3

## ---------- Sensitivitas (step 21) ----------
SENS_GT_DP=6                # genotipe dengan FORMAT/DP < 6 dijadikan missing (uji ketimpangan coverage STM vs PTM)
SENS_MAX_MISSING=0.20       # call rate situs >= 80% untuk dataset sensitivitas (DP>=8 & call rate 90% hanya menyisakan 378 rb SNP yang bias ke region berkedalaman tinggi)
LOWCOV_MAX_DEPTH=5          # hewan Madura dengan coverage rata-rata < 5x (Qualimap; bila tidak ada: FORMAT/DP) -> analisis tanpa mereka (mis. HL21_03, 3,6x)
HIGHCOV_MIN_DEPTH=30        # ... dan > 30x (mis. HL166, 47x): pencilan coverage di kedua sisi dikeluarkan pada analisis sensitivitas

## ---------- Qualimap (mapping rate & duplikat; dari pipeline Snakemake) ----------
QUALIMAP_DIR=""             # (opsional) folder berisi <sampel>/genome_results.txt (dicari rekursif)
# ringkasan Qualimap dari create_qualimap_summary.sh (Sample, Mean coverage, Mapping rate, Mean mapping quality);
# semua file yang cocok dengan pola ini dibaca (nama boleh mengandung spasi)
QUALIMAP_SUMMARY_GLOB="sample_quality_summary*.tsv"   # dicari di DATA_DIR

## ---------- VEP (anotasi fungsional; opsional) ----------
# VEP TIDAK dijalankan ulang: dampak SNP diambil dari VCF lama yang sudah beranotasi (VEP_ANNOT_GLOB).
# Untuk menjalankan VEP lagi, isi: VEP_BIN=/cluster/apps/envs/vep/bin/vep
VEP_BIN=""
# cache VEP: ~/.vep bila berisi bos_taurus
VEP_CACHE=$( [[ -d "$HOME/.vep/bos_taurus" ]] && echo "$HOME/.vep" || true )
VEP_CACHE_VERSION=$( { ls "$VEP_CACHE/bos_taurus" 2>/dev/null | grep -o '^[0-9]*' | sort -n | tail -1; } || true ); VEP_CACHE_VERSION=${VEP_CACHE_VERSION:-115}
# cadangan bila program vep tidak ada: salin INFO/CSQ dari VCF lama yang sudah beranotasi VEP
VEP_ANNOT_GLOB="07_isec/*.snps.vep.vcf.gz"   # relatif terhadap DATA_DIR
VEP_PRIVATE=1               # 1 = anotasi juga SNP spesifik STM/PTM (pie dampak seperti paper)
VEP_SHARED=1                # 1 = anotasi juga SNP bersama (jutaan varian; lama)

## ---------- Sampel yang dikeluarkan ----------
# awalan ID (dipisah spasi), mis. "HL21_03". Kosong = semua 21 Madura (config.sh -> revision_out, kini SUPLEMEN).
# Analisis utama memakai config_main.sh (EXCLUDE_SAMPLES="HL21_03", OUTDIR revision_out_main).
EXCLUDE_SAMPLES=""

## ---------- bcftools roh (step 22, pembanding PLINK di suplemen) ----------
BCFROH_GT_PHRED=30          # -G: pakai GT saja (FreeBayes tidak menulis PL), phred 30 untuk genotipe lain
BCFROH_REC_RATE=1e-8        # -M: laju rekombinasi tetap per bp (~1 cM/Mb)
BCFROH_MIN_KB=300           # panjang minimal segmen (sama dengan PLINK --homozyg-kb)
BCFROH_MIN_SNP=50           # jumlah marker minimal per segmen
BCFROH_MIN_QUAL=0           # kualitas rata-rata minimal (kolom 8 keluaran RG); 0 = tanpa filter

## ---------- Dot plot enrichment (step 18; gaya dot_plot_pathway.r) ----------
DOT_PMAX=0.05               # term dengan P nominal < DOT_PMAX digambar (warna = Benjamini)
DOT_TOPN=10                 # maks. term per KEGG dan per ontologi GO

## ---------- Lain-lain ----------
SEED=2026
FORCE=${FORCE:-0}            # 1 = jalankan ulang step yang sudah selesai (bisa dari luar: FORCE=1 bash run_revision.sh ...)
