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

Run all commands from the repository folder (where `Snakefile` and `config.yaml` are). Output goes to `OUTDIR`.

### 1. Activate the environment

On the ABGSC servers the environment is already installed:

```bash
conda activate /cluster/apps/envs/population_variant_calling/
```

Elsewhere, create it from `environment.yml`:

```bash
conda env create -f environment.yml
conda activate population_var_calling
```

### 2. Dry run (always do this first)

```bash
snakemake -np
```

Check the `[INFO]` line (number of animals and FASTQ pairs) and the job table. An unpaired FASTQ file stops here with an error.

### 3a. Local execution

```bash
snakemake --cores 24
```

### 3b. SLURM (HPC) execution — recommended

Snakemake runs as a small controller process and submits **every rule as its own `sbatch` job**. Each job requests the CPUs (`threads`) and memory (`mem_mb`) defined for that rule in the `Snakefile` (see the table below).

The full command:

```bash
snakemake \
  --jobs 5 \
  --latency-wait 60 \
  --rerun-incomplete \
  --keep-going \
  --printshellcmds \
  --cluster-cancel scancel \
  --cluster "sbatch --parsable -p main -c {threads} --mem={resources.mem_mb}M -J {rule} -o logs_slurm/%x_%j.out -e logs_slurm/%x_%j.err"
```

| Option | Meaning |
|---|---|
| `--jobs 50` | Maximum number of SLURM jobs queued/running at the same time. Lower it if your cluster limits jobs per user. |
| `--latency-wait 60` | Wait up to 60 s for output files to appear after a job finishes (shared file systems can be slow). Prevents false "missing output" errors. |
| `--rerun-incomplete` | Re-run jobs whose output is incomplete (e.g. a job killed mid-way), instead of stopping with an error. |
| `--keep-going` | If one job fails, keep running all jobs that do not depend on it (other animals, other FreeBayes chunks). |
| `--printshellcmds` | Print the shell command of every job in the controller log. |
| `--cluster-cancel scancel` | Pressing Ctrl+C on the controller cancels all its running SLURM jobs. |
| `--cluster "sbatch ..."` | Template used to submit each job. Snakemake fills in the placeholders per job. |

Inside the `sbatch` template:

| Part | Meaning |
|---|---|
| `--parsable` | `sbatch` prints only the job ID, so Snakemake can track and cancel the job. |
| `-p main` | Partition. Change to your cluster's partition. |
| `-c {threads}` | CPUs for the job, taken from the rule's `threads:`. |
| `--mem={resources.mem_mb}M` | Memory for the job, taken from the rule's `resources: mem_mb`. |
| `-J {rule}` | Job name = rule name (visible in `squeue`). |
| `-o` / `-e logs_slurm/%x_%j.out/.err` | SLURM stdout/stderr per job (`%x` = job name, `%j` = job ID), saved under `OUTDIR/logs_slurm/`. |

To add a time limit, put e.g. `-t 3-00:00:00` inside the `sbatch` template.

**Step 1: dry run**

Add `-n` to the full command above. Nothing is submitted; Snakemake only lists the jobs it would run.

**Step 2: start the run**

The controller must keep running until all jobs finish. Start it inside `tmux` (or `screen`) so it survives closing your SSH session:

```bash
conda activate /cluster/apps/envs/population_variant_calling/
snakemake \
  --jobs 5 \
  --latency-wait 60 \
  --rerun-incomplete \
  --keep-going \
  --printshellcmds \
  --cluster-cancel scancel \
  --cluster "sbatch --parsable -p main -c {threads} --mem={resources.mem_mb}M -J {rule} -o logs_slurm/%x_%j.out -e logs_slurm/%x_%j.err"
# detach: Ctrl+B then D      re-attach later: tmux attach -t pipeline
```

Alternatively, submit the controller itself as a small SLURM job (it only needs 1 CPU; it submits the real jobs):

```bash
mkdir -p logs_slurm
sbatch -p main -c 1 --mem=4G -J smk_controller -o logs_slurm/controller_%j.out --wrap '
snakemake \
  --jobs 50 \
  --latency-wait 60 \
  --rerun-incomplete \
  --keep-going \
  --printshellcmds \
  --cluster-cancel scancel \
  --cluster "sbatch --parsable -p main -c {threads} --mem={resources.mem_mb}M -J {rule} -o logs_slurm/%x_%j.out -e logs_slurm/%x_%j.err"
'
```

Light rules (`samtools_faidx`, `create_bam_list`, `split_regions`, `qualimap_summary`) run inside the controller, not as separate jobs.

**Step 3: monitor**

```bash
squeue -u $USER                          # jobs in the queue (job name = rule name)
ls <OUTDIR>/logs_slurm/                  # SLURM stdout/stderr per job
ls <OUTDIR>/logs/                        # tool logs per rule/sample (fastp, bwa_map, freebayes, ...)
tail -f <OUTDIR>/.snakemake/log/*.log    # controller progress
```

**Step 4: resume after a failure or cancellation**

Fix the cause (see `logs/` and `logs_slurm/`), then run the same full command again. Finished outputs are kept; only missing or incomplete jobs are re-run. If Snakemake reports a locked directory (e.g. after the controller was killed), run `snakemake --unlock` first, then the full command again.

#### Resources per job

| Rule | Jobs | CPUs | Memory |
|---|---|---|---|
| `bwa_index` | 1 | 1 | 80 GB |
| `fastp_trim` | 1 per FASTQ pair | 8 | 8 GB |
| `bwa_map` (map + dedup + sort) | 1 per FASTQ pair | 16 | 32 GB |
| `merge_units` | 1 per animal | 4 | 4 GB |
| `samtools_index` | 1 per animal | 4 | 2 GB |
| `qualimap_report` | 1 per animal | 8 | 18 GB |
| `freebayes_chunk` | `NUM_CHUNKS` | `FB_THREADS` | `FB_THREADS` × 4 GB |
| `gather_vcf` | 1 | 2 | 4 GB |

Change `threads:` / `resources: mem_mb` in the `Snakefile` if a job runs out of memory or your nodes are smaller. `bwa_index` is skipped when the index files already exist next to the reference.

#### Tuning FreeBayes

FreeBayes is the slowest step. The genome is split into `NUM_CHUNKS` blocks of equal size; each block is one SLURM job using `FB_THREADS` cores. More chunks = more, shorter jobs (better when the queue has many free nodes); fewer chunks = fewer, longer jobs. Values can be overridden without editing `config.yaml`. Add `--config` to the full SLURM command, e.g.:

```bash
snakemake --config NUM_CHUNKS=200 FB_THREADS=4 \
  --jobs 50 --latency-wait 60 --rerun-incomplete --keep-going --printshellcmds \
  --cluster-cancel scancel \
  --cluster "sbatch --parsable -p main -c {threads} --mem={resources.mem_mb}M -J {rule} -o logs_slurm/%x_%j.out -e logs_slurm/%x_%j.err"
```

Note: changing `NUM_CHUNKS` after FreeBayes has started re-runs all FreeBayes jobs.

## Output Structure

All results are organized within the directory specified by `OUTDIR`:

| Folder | Content |
|---|---|
| `trimmed_reads/<animal>/` | fastp HTML/JSON reports (trimmed FASTQ files are temporary) |
| `processed_reads/` | Final sorted, deduplicated and indexed BAM per animal (`<animal>.sorted.bam`) |
| `mapping_stats/` | Qualimap reports and `sample_quality_summary.tsv` |
| `results/variant_calling/` | Final population VCF (`<PREFIX>.vcf.gz`) and index |
| `regions/` | Region lists of each FreeBayes chunk |
| `logs/` | Tool logs per rule and sample |
| `logs_slurm/` | SLURM stdout/stderr per job |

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

## Revision analyses (Veterinary World, VETWORLD-2026-09-459)

The folder [`revision_analysis/`](revision_analysis/) contains the scripts of the analyses added in the revision of the
Madura cattle manuscript (filtering, population structure, kinship, diversity and Ne, F_ST, ROH, XP-EHH, annotation
and enrichment). See its README for inputs, software versions and usage.
