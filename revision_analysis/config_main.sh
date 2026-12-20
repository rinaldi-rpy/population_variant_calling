#!/usr/bin/env bash
###############################################################################
# KONFIGURASI ANALISIS UTAMA NASKAH (n = 20 Madura: tanpa HL21_03, coverage 3,4x, missing 56%)
# Semua parameter diambil dari config.sh; hanya sampel dan folder output yang berbeda.
# Hasil dengan 21 hewan (termasuk HL21_03) tetap di revision_out -> suplemen.
#   bash revision_analysis/run_revision.sh revision_analysis/config_main.sh all
###############################################################################
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
EXCLUDE_SAMPLES="HL21_03"
OUTDIR=${DATA_DIR}/revision_out_main
SUPP_COMPARE_DIR=${DATA_DIR}/revision_out   # folder 21 hewan: Figure/Table S pembanding (step 23)
