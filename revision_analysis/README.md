# Revision analyses: Sonok-type versus production-type Madura cattle

Scripts for the analyses added in the revision of the manuscript
"Genomic differentiation in Madura cattle between traditional Sonok type and production type in Indonesia"
(Veterinary World, VETWORLD-2026-09-459).

The pipeline starts from the joint FreeBayes VCF produced by the variant-calling workflow in the root of this
repository (`Snakefile`), together with the VCFs of the *Bos javanicus* and *Bos indicus* comparison panels.
Raw reads of the Madura cattle are available in the European Nucleotide Archive (PRJEB110252).

## Contents

| File | Purpose |
|---|---|
| `config.sh` | input paths and all parameters (edit before running) |
| `config_main.sh` | main analysis of the manuscript: 20 Madura cattle (the low-coverage animal HL21_03 excluded) |
| `run_revision.sh` | the pipeline, steps 00–23 (`bash run_revision.sh config.sh list`) |
| `run_slurm.sh` | example SLURM job |
| `cek_input.sh` | read-only check of input files, software, sample IDs and chromosome names |
| `xpehh_overlap_perm.sh` | permutation test of the overlap between XP-EHH and F_ST regions (stand-alone) |
| `sex_effects.R` | effect of sex on per-animal metrics |
| `R/` | statistics and figures called by the pipeline; `R/original/` holds the plotting scripts of the original submission (`project/code`) |
| `tools/` | evaluation of the liftover of the *B. indicus* panel |
| `data/` | sample metadata (`meta_data.csv`), sex of the 20 Madura cattle (`sex_main.tsv`), template for the sex file |

## Software

Versions used for the manuscript (Table S22):

| Software | Version |
|---|---|
| bcftools / htslib | 1.21 |
| VCFtools | 0.1.16 |
| PLINK | 1.9 (b7.7) and 2.0 (a6.9) |
| BEDTools | 2.31.1 |
| SAMtools | 1.22.1 |
| ADMIXTURE | 1.3.0 |
| Picard LiftoverVcf (UCSC chain file) | 3.0.0 |
| Beagle | 5.x |
| R | 4.3.1, with ggplot2 3.5.2, data.table 1.15.2, rehh 3.2.2, clusterProfiler 4.10.0, org.Bt.eg.db 3.18.0 |

Example installation:

```bash
conda create -n rev -c conda-forge -c bioconda bcftools=1.21 htslib vcftools plink plink2 bedtools samtools \
      admixture r-base r-ggplot2 r-data.table r-rehh bioconductor-clusterprofiler bioconductor-org.bt.eg.db openjdk
```

Beagle 5.x (https://faculty.washington.edu/browning/beagle/beagle.html) is needed for step 13, and the Ensembl
ARS-UCD2.0 GTF (release 115) for steps 14–15. `config.sh` finds both automatically in `DATA_DIR`.

## Input

1. Joint FreeBayes VCF of the Madura cattle (autosomes, before QUAL/DP filtering): `MADURA_RAW_VCF`.
2. VCFs of *B. javanicus* (`BOSJAVA_VCF`) and of *B. indicus* lifted over from ARS-UCD1.2 to ARS-UCD2.0
   (`INDIA_VCF`; the original file in `INDIA_VCF_PRELIFT` for the liftover evaluation).
3. Sample lists: `madura.txt` (STM) and `pelaihari.txt` (PTM), one ID per line, identical to the VCF header.
4. Sex file: `ID<TAB>M|F` (optional; sex analyses are skipped without it).

Chromosome names must be `1..29` or `chr1..chr29` in all VCFs.

## Running

```bash
bash revision_analysis/cek_input.sh revision_analysis/config_main.sh       # check inputs
bash revision_analysis/run_revision.sh revision_analysis/config_main.sh all  # main analysis (n = 20)
bash revision_analysis/run_revision.sh revision_analysis/config.sh all       # all 21 animals (supplement)
```

Each finished step writes a marker in `<OUTDIR>/.done/`, so steps can be run separately; set `FORCE=1` to rerun one.
Step 02 must run first; 05 before 07 and 10; 07 before 08, 11 and 12; 07 and 08 before 14 and 15.
A summary of the key numbers is written to `<OUTDIR>/REVISION_RESULTS.md`.

## Main filtering parameters

| Filter | Value |
|---|---|
| Site quality | QUAL > 20 |
| Site depth | INFO/DP > 4 |
| Genotype | FORMAT/DP < 4 or GQ < 20 set to missing |
| Call rate | ≥ 90% |
| Minor allele frequency | ≥ 0.05 (F_ST, allele frequency difference, PCA, kinship, XP-EHH) |
| LD pruning | window 50 SNPs, step 10, r² 0.2 |

All other parameters (ROH, F_ST windows, permutations, thresholds) are documented in `config.sh`.
