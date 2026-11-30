# Population Mapping and Variant Calling Pipeline

This repository provides a **Snakemake-based pipeline** for integrated population mapping and variant calling.  
The workflow is designed for **multi-sample whole-genome sequencing (WGS)** data and automates the process from raw FASTQ files to a filtered population-level VCF.

The pipeline supports both **local execution** and **HPC environments (SLURM)** and uses a **parallelized FreeBayes strategy** for scalable variant calling.

**Author:** Rizal  
**Based on:** Carolina Pita Barros framework and WUR pipelines  
**Execution mode:** Local and HPC (SLURM)  
**Year:** 2025


## Table of Contents

1. Introduction  
2. Workflow Overview  
3. Setup and Configuration  
4. Execution  
5. Output Structure  

## Introduction

This pipeline automates the transition from raw sequencing reads to a filtered population-level VCF file.  
It is optimized for **multi-sample datasets** and includes automated directory initialization, logging, and quality control at both read and alignment levels.

The workflow emphasizes **reproducibility**, **modularity**, and **scalability** for population-scale variant discovery.

## Workflow Overview

The pipeline implements the following main steps:

1. **Read Trimming**  
   Adapter removal and quality filtering using `fastp` with a sliding window approach.

2. **Reference Indexing**  
   Automated indexing of the reference genome using `samtools` and `bwa-mem2`.

3. **Read Mapping**  
   Each FASTQ pair (lane/run) is aligned with `bwa-mem2`, streamed through `samblaster -r` (duplicates are **removed**) and coordinate-sorted with `samtools sort` in one pipe. Read groups are `ID=<unit>`, `SM=<animal>`.

4. **Post-processing**  
   All lanes of one animal are merged into one BAM (`samtools merge`) and indexed.

5. **Quality Control**  
   Mapping statistics and coverage assessment using `Qualimap BamQC`.

6. **Variant Calling**  
   The genome is split into `NUM_CHUNKS` blocks of 100 kb regions. Each block is one SLURM job running `freebayes-parallel` on `FB_THREADS` cores. Blocks are concatenated with `bcftools concat` and filtered with `vcffilter` (QUAL > 20). A failed region fails its job, so only that block is re-run.

## Setup and Configuration

### 1. Prerequisites

Ensure the following tools are available in your environment (recommended via Conda):

- Snakemake  
- bwa-mem2  
- samtools  
- samblaster  
- fastp  
- qualimap  
- freebayes  
- vcflib  
- htslib / bcftools  
- GNU parallel  
## Workflow overview

![Workflow DAG](dag.png)

### 2. Configuration File

All environment- and dataset-specific settings are defined in `config.yaml`.  
This design decouples file paths and parameters from the workflow logic.

Example configuration:

```yaml
OUTDIR: "results/"
ASSEMBLY: "/path/to/reference.fa"
PREFIX: "prefix"
PATHS_WITH_FILES:
  group1: "/path/to/raw_fastq_data1"
  group2: "/path/to/raw_fastq_data2"
NUM_CHUNKS: 100   # number of FreeBayes jobs
FB_THREADS: 8     # cores per FreeBayes job
```

Expected FASTQ layout (one folder per animal; an animal may have several pairs, which are merged):

```
raw_fastq_data1/
  SAPI01/
    SAPI01_FC1_L1_1.fq.gz   SAPI01_FC1_L1_2.fq.gz
    SAPI01_FC1_L2_1.fq.gz   SAPI01_FC1_L2_2.fq.gz
  SAPI02/
    SAPI02_FC3_L1_1.fq.gz   SAPI02_FC3_L1_2.fq.gz
```

Files must end in `_1` / `_2` (`.fq.gz`, `.fastq.gz`, `.fq`, `.fastq`). The pipeline stops with an error if a file has no mate.


## Execution
### Activate environment on ABGSC Servers
activating the environment are available on this server and to activate can run:

```bash
conda activate /mnt/abgclust/conda/envs/population_variant_calling/
```

### Dry Run

Always validate the workflow before execution:

```bash
snakemake -np
```
Local Execution
Run the pipeline locally using a defined number of cores:

```bash
snakemake --cores 24
```
SLURM (HPC) Execution
For execution on an HPC cluster with SLURM (settings in `profiles/slurm/config.yaml`; each job requests its own `threads` and `mem_mb`):
```bash
snakemake --profile profiles/slurm
```
Light rules (faidx, bam list, region split, summary) run on the login node.
Output Structure
All results are organized within the directory specified by OUTDIR:

trimmed_reads/
Cleaned FASTQ files and fastp HTML/JSON reports.

processed_reads/
Final sorted and indexed BAM files (*.sorted.bam).

mapping_stats/
Qualimap reports and a consolidated sample_quality_summary.tsv.

results/variant_calling/
Final population VCF file ({PREFIX}.vcf.gz) and index.

logs/
Per-rule tool logs (fastp, bwa_map, qualimap, freebayes, ...).

logs_slurm/
Standard output and error logs from SLURM jobs.

## Usage (Downstream Analysis)

Run QC first, then run the main pipeline.

---

### 1. QC Simulation (to determine thresholds)

Run QC on each VCF:

```bash
bash qc_vcf.sh data/madura.vcf.gz qc/madura/
bash qc_vcf.sh data/bosjava.vcf.gz qc/bosjava/
bash qc_vcf.sh data/india.vcf.gz qc/india/
```

Use the outputs (e.g. `maf_distribution.txt`, `missing_filter.txt`) to decide:

* MAF threshold (e.g. 0.01 or 0.05)
* Missing threshold (e.g. 0.9 or 0.95)

---

### 2. Run Main Pipeline

```bash
bash analysis.sh \
  data/madura.vcf.gz \
  data/bosjava.vcf.gz \
  data/india.vcf.gz \
  input/pelaihari.txt \
  input/madura.txt \
  input/meta_data.csv \
  input/Bos_taurus.gtf \
  0.05 0.9
```

Where:

* `0.05` = MAF threshold
* `0.9` = max-missing threshold

---

QC is used only to guide threshold selection; the pipeline applies those thresholds for analysis.
