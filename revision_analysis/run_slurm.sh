#!/usr/bin/env bash
#SBATCH --job-name=madura_rev
#SBATCH --output=/path/to/project/revision_slurm_%j.log
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
###############################################################################
# Contoh job SLURM. Sesuaikan partition/qos dan modul sesuai cluster Anda.
#   sbatch /path/to/project/revision_analysis/run_slurm.sh            # semua step
#   sbatch /path/to/project/revision_analysis/run_slurm.sh 00 02 03 17 # sebagian
###############################################################################
set -euo pipefail
CODE_DIR=/path/to/project/revision_analysis
cd /path/to/project

# --- software: shared conda env di cluster (sudah berisi bcftools, vcftools, plink, plink2, admixture, R, java) ---
export PATH=/path/to/conda/env/bin:$PATH
# alternatif lain bila perlu:
# module load bcftools vcftools plink/1.9 plink/2.0 bedtools samtools R java
# source ~/miniconda3/etc/profile.d/conda.sh && conda activate rev

STEPS=("$@"); [[ ${#STEPS[@]} -eq 0 ]] && STEPS=(all)
# config: utama (n=20, tanpa HL21_03) -> CONFIG=$CODE_DIR/config_main.sh ; suplemen (n=21) -> config.sh (default)
CONFIG=${CONFIG:-$CODE_DIR/config.sh}
bash "$CODE_DIR/run_revision.sh" "$CONFIG" "${STEPS[@]}"
