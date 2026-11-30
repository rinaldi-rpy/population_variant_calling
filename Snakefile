configfile: "config.yaml"
import os
import re
import sys

#############################################
# Integrated Population Mapping + Variant Calling
# Author : Rizal (based on Carolina Pita Barros, WUR)
# Mode   : Local / SLURM
# Date   : 2025
#############################################

# --- Setup ---
# Resolve input paths BEFORE `workdir:` so relative paths in config.yaml
# stay relative to the directory snakemake is launched from.
ASSEMBLY   = os.path.abspath(config["ASSEMBLY"])
PATHS      = [os.path.abspath(p) for p in config["PATHS_WITH_FILES"].values()]
PREFIX     = config["PREFIX"]
NUM_CHUNKS = int(config.get("NUM_CHUNKS", 100))   # freebayes jobs (scatter)
FB_THREADS = int(config.get("FB_THREADS", 8))     # cores per freebayes job
SCRIPTS    = os.path.join(workflow.basedir, "scripts")

workdir: config["OUTDIR"]
os.makedirs("logs_slurm", exist_ok=True)


# --- Step 1: Identify FASTQ files ---
# Layout: <group_path>/<animal>/<unit>_1.fq.gz + <unit>_2.fq.gz
# An animal may have several units (lanes/runs); each unit is trimmed and
# mapped separately, then all units of one animal are merged into one BAM.
FQ_PATTERN = re.compile(r"^(?P<unit>.+)_(?P<read>[12])\.(?:fq|fastq)(?:\.gz)?$")

UNITS = {}      # unit -> {"sample": animal, "1": path_R1, "2": path_R2}
for group_path in PATHS:
    if not os.path.isdir(group_path):
        raise ValueError(f"PATHS_WITH_FILES folder not found: {group_path}")
    for root, dirs, files in os.walk(group_path):
        dirs.sort()
        for name in sorted(files):
            m = FQ_PATTERN.match(name)
            if not m:
                continue
            sample, unit, read = os.path.basename(root), m["unit"], m["read"]
            entry = UNITS.setdefault(unit, {"sample": sample})
            if entry["sample"] != sample:
                raise ValueError(f"FASTQ unit '{unit}' found in two animals: "
                                 f"{entry['sample']} and {sample}")
            if read in entry:
                raise ValueError(f"Duplicate R{read} for unit '{unit}': "
                                 f"{entry[read]} and {os.path.join(root, name)}")
            entry[read] = os.path.join(root, name)

for unit, entry in UNITS.items():
    if "1" not in entry or "2" not in entry:
        raise ValueError(f"Unit '{unit}' ({entry['sample']}) has no R1/R2 pair: {entry}")

ALL_SAMPLES = sorted({e["sample"] for e in UNITS.values()})
SAMPLE_UNITS = {s: sorted(u for u, e in UNITS.items() if e["sample"] == s)
                for s in ALL_SAMPLES}
CHUNKS = [f"{i:04d}" for i in range(NUM_CHUNKS)]

print(f"\n[INFO] Output dir : {config['OUTDIR']}", file=sys.stderr)
print(f"[INFO] {len(ALL_SAMPLES)} animals, {len(UNITS)} FASTQ pairs\n", file=sys.stderr)

wildcard_constraints:
    sample = "[^/]+",
    unit   = "[^/]+",
    chunk  = r"\d+"

localrules: all, samtools_faidx, create_bam_list, split_regions, qualimap_summary


# --- Step 2: Workflow summary ---
rule all:
    input:
        expand("mapping_stats/qualimap/{sample}/genome_results.txt", sample=ALL_SAMPLES),
        "mapping_stats/sample_quality_summary.tsv",
        f"results/variant_calling/{PREFIX}.vcf.gz",


# ============================================================
# =============== REFERENCE INDEXING =========================
# ============================================================
rule samtools_faidx:
    input:
        ASSEMBLY
    output:
        f"{ASSEMBLY}.fai"
    shell:
        "samtools faidx {input}"

rule bwa_index:
    input:
        ref = ASSEMBLY,
        fai = rules.samtools_faidx.output
    output:
        multiext(ASSEMBLY, ".amb", ".ann", ".bwt.2bit.64", ".pac", ".0123")
    resources:
        mem_mb = 80000          # bwa-mem2 index needs ~28 x genome size
    log:
        "logs/bwa_index.log"
    shell:
        "bwa-mem2 index {input.ref} > {log} 2>&1"


# ============================================================
# =============== TRIMMING + MAPPING (per unit) ==============
# ============================================================
rule fastp_trim:
    input:
        r1 = lambda wc: UNITS[wc.unit]["1"],
        r2 = lambda wc: UNITS[wc.unit]["2"]
    output:
        r1   = temp("trimmed_reads/{sample}/{unit}_1.trimmed.fq.gz"),
        r2   = temp("trimmed_reads/{sample}/{unit}_2.trimmed.fq.gz"),
        html = "trimmed_reads/{sample}/{unit}_fastp.html",
        json = "trimmed_reads/{sample}/{unit}_fastp.json"
    threads: 8
    resources:
        mem_mb = 8000
    log:
        "logs/fastp/{sample}/{unit}.log"
    shell:
        """
        fastp \
            -i {input.r1} -I {input.r2} \
            -o {output.r1} -O {output.r2} \
            -w {threads} \
            --html {output.html} --json {output.json} \
            --cut_front --cut_tail \
            --cut_window_size 4 --cut_mean_quality 20 \
            --length_required 50 \
            --detect_adapter_for_pe > {log} 2>&1
        """

# Map -> remove duplicates -> coordinate sort in one stream (no extra
# unsorted BAM written to disk, no separate sort step).
rule bwa_map:
    input:
        assembly = ASSEMBLY,
        idx = rules.bwa_index.output,
        r1 = rules.fastp_trim.output.r1,
        r2 = rules.fastp_trim.output.r2
    output:
        temp("mapped_reads/{sample}/{unit}.sorted.bam")
    params:
        rg = r"@RG\tID:{unit}\tSM:{sample}\tLB:{sample}\tPL:ILLUMINA",
        sort_threads = 4
    threads: 16
    resources:
        mem_mb = 32000
    log:
        "logs/bwa_map/{sample}/{unit}.log"
    shell:
        r"""
        bwa-mem2 mem -t {threads} -R '{params.rg}' \
            {input.assembly} {input.r1} {input.r2} 2> {log} \
        | samblaster -r 2>> {log} \
        | samtools sort -@ {params.sort_threads} -m 2G \
            -T {output}.tmp -o {output} - 2>> {log}
        """

rule merge_units:
    input:
        lambda wc: expand("mapped_reads/{sample}/{unit}.sorted.bam",
                          sample=wc.sample, unit=SAMPLE_UNITS[wc.sample])
    output:
        "processed_reads/{sample}.sorted.bam"
    threads: 4
    resources:
        mem_mb = 4000
    log:
        "logs/merge/{sample}.log"
    shell:
        "samtools merge -f -@ {threads} -o {output} {input} > {log} 2>&1"

rule samtools_index:
    input:
        "processed_reads/{sample}.sorted.bam"
    output:
        "processed_reads/{sample}.sorted.bam.bai"
    threads: 4
    resources:
        mem_mb = 2000
    shell:
        "samtools index -@ {threads} {input}"


# ============================================================
# =============== MAPPING QC =================================
# ============================================================
rule qualimap_report:
    input:
        bam = "processed_reads/{sample}.sorted.bam",
        bai = "processed_reads/{sample}.sorted.bam.bai"
    output:
        "mapping_stats/qualimap/{sample}/genome_results.txt"
    params:
        outdir = "mapping_stats/qualimap/{sample}/"
    threads: 8
    resources:
        mem_mb = 18000
    log:
        "logs/qualimap/{sample}.log"
    shell:
        """
        unset DISPLAY
        qualimap bamqc -bam {input.bam} --java-mem-size=16G -nt {threads} \
            -outformat PDF -outdir {params.outdir} > {log} 2>&1
        """

rule qualimap_summary:
    input:
        expand("mapping_stats/qualimap/{sample}/genome_results.txt", sample=ALL_SAMPLES)
    output:
        "mapping_stats/sample_quality_summary.tsv"
    shell:
        "bash {SCRIPTS}/create_qualimap_summary.sh {output} {input}"


# ============================================================
# =============== VARIANT CALLING (FreeBayes scatter) ========
# ============================================================
rule create_bam_list:
    input:
        bam = expand("processed_reads/{sample}.sorted.bam", sample=ALL_SAMPLES),
        bai = expand("processed_reads/{sample}.sorted.bam.bai", sample=ALL_SAMPLES)
    output:
        "bam_list.txt"
    run:
        with open(output[0], "w") as fh:
            fh.writelines(os.path.abspath(b) + "\n" for b in input.bam)

# Split the genome into NUM_CHUNKS contiguous blocks of 100 kb regions.
rule split_regions:
    input:
        fai = rules.samtools_faidx.output
    output:
        expand("regions/chunk_{chunk}.txt", chunk=CHUNKS)
    params:
        region_size = 100000
    shell:
        "python {SCRIPTS}/split_regions.py {input.fai} {params.region_size} regions/chunk_ {NUM_CHUNKS}"

# One SLURM job per chunk; freebayes-parallel uses all cores of that job.
rule freebayes_chunk:
    input:
        ref = ASSEMBLY,
        fai = rules.samtools_faidx.output,
        bams = rules.create_bam_list.output,
        regions = "regions/chunk_{chunk}.txt"
    output:
        temp("results/variant_calling/chunks/{chunk}.vcf.gz")
    threads: FB_THREADS
    resources:
        mem_mb = FB_THREADS * 4000
    log:
        "logs/freebayes/{chunk}.log"
    shell:
        """
        bash {SCRIPTS}/freebayes-parallel.sh {input.regions} {threads} \
            -f {input.ref} -L {input.bams} \
            --use-best-n-alleles 4 --min-base-quality 10 --min-alternate-fraction 0.2 \
            --haplotype-length 0 --ploidy 2 --min-alternate-count 2 \
            2> {log} | bgzip -c > {output}
        """

rule gather_vcf:
    input:
        expand("results/variant_calling/chunks/{chunk}.vcf.gz", chunk=CHUNKS)
    output:
        vcf = f"results/variant_calling/{PREFIX}.vcf.gz",
        idx = f"results/variant_calling/{PREFIX}.vcf.gz.tbi"
    threads: 2
    resources:
        mem_mb = 4000
    log:
        "logs/gather_vcf.log"
    shell:
        """
        bcftools concat -Ov {input} 2> {log} \
        | vcfuniq \
        | vcffilter -f 'QUAL > 20' \
        | bgzip -c > {output.vcf}
        tabix -p vcf {output.vcf}
        """
