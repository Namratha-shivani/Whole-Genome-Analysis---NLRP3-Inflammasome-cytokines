from glob import glob

# Get individual sample names (INDIVS) and genome region splits (SPLITS)
#f = open("/wynton/group/slee/IL-1B_WGS_Ryan/missing_data.txt", "r")
#remove = set([l.strip().split("/")[-1].split("_")[0] for l in f.readlines()])
#print(remove)
INDIVS1 = sorted([f.split("/")[-1].split("_")[0] for f in glob("/wynton/group/slee/azenta_wgs/fastq/batch_1/*_R1_001.fastq.gz")])
INDIVS2 = sorted([f.split("/")[-1].split("_")[0] for f in glob("/wynton/group/slee/azenta_wgs/fastq/batch_2/*_R1_001.fastq.gz")])
#INDIVS1 = sorted([f.split("/")[-1].split("_")[0] for f in 
#                    glob("/wynton/group/slee/azenta_wgs/fastq/batch_1/*_R1_001.fastq.gz")
#                    if f.split("/")[-1].split("_")[0] not in remove
#                 ])
#BATCHINDIVS = [bi for bi in BATCHINDIVS if ("batch_2" not in bi)]
#INDIVS = [indiv for indiv in INDIVS if ("407976" not in indiv) and ("408341" not in indiv)]
BATCHES = ["batch_2"]
SPLITS = [f"{s:02}" for s in list(range(1,51))]
PAIRS = ["R1", "R2"]

print(len(INDIVS1))
print(INDIVS1)
print(SPLITS)

DATADIRS = ["/wynton/scratch/rkchung/"]
#DATADIRS = ["/wynton/group/slee/IL-1B_WGS_Ryan/"]

rule all:
    input:
        #fastqc=expand("{datadir}results/fastqc/batch_2/{indiv}_{pair}_001_fastqc.html", indiv=INDIVS1, datadir=DATADIRS, pair=PAIRS),
        #fastqctrim=expand("{datadir}results/fastqc/{batch}/{indiv}_{pair}_001.paired.trimmed_fastqc.html", indiv=INDIVS1, datadir=DATADIRS, batch=BATCHES, pair=PAIRS),
        #trim=expand("{datadir}results/fastq/finished/{batch}/{indiv}", batch=BATCHES, indiv=INDIVS1, datadir=DATADIRS),
        #bwa=expand("{datadir}results/bwa/batch_1/{indiv}.sorted.bam.bai", indiv=INDIVS1, datadir=DATADIRS),
        #dedup=expand("{datadir}results/bwa/batch_1/{indiv}.sorted.marked.bam.bai", indiv=INDIVS1, datadir=DATADIRS),
        bqsr=expand("{datadir}results/bwa/batch_1/{indiv}.sorted.marked.recal.bam.bai", indiv=INDIVS1, datadir=DATADIRS),
        bqsr2=expand("{datadir}results/bwa/batch_2/{indiv}.sorted.marked.recal.bam.bai", indiv=INDIVS2, datadir=DATADIRS),
        bqsrbam=expand("{datadir}results/bwa/batch_1/{indiv}.sorted.marked.recal.bam", indiv=INDIVS1, datadir=DATADIRS),
        bqsrbam2=expand("{datadir}results/bwa/batch_2/{indiv}.sorted.marked.recal.bam", indiv=INDIVS2, datadir=DATADIRS),
        #call=expand("{datadir}results/gvcf/batch_1/{indiv}.vcf.idx", indiv=INDIVS1, datadir=DATADIRS),
        #reblock=expand("{datadir}results/gvcf/{batch}/{indiv}.reblock.vcf.idx", indiv=INDIVS1, datadir=DATADIRS, batch=BATCHES),
        #dbi=expand("{datadir}results/vcf/finished/all/done{split}.txt", split=SPLITS, datadir=DATADIRS),
        #gvcf=expand("{datadir}results/vcf/finished/all/done_genotypegvcfs{split}.txt", split=SPLITS, datadir=DATADIRS),
        #"{datadir}vcf/indel.SNP.recalibrated_99.9.vcf.gz.tbi",
        #bwa=expand("{datadir}results/bwa/batch_3/{indiv}.sorted.bam", indiv=INDIVS2, datadir=DATADIRS),
        #checksum=expand("{datadir}results/checksum/batch_1/{indiv}_{pair}.txt", indiv=INDIVS1, datadir=DATADIRS, pair=PAIRS),

# Checksum files: fastq -> checksum verification file 
rule checksum:
    input:
        "/wynton/group/slee/azenta_wgs/fastq/{batch}/{indiv}_{pair}_001.fastq.gz"
    output:
        "{datadir}results/checksum/{batch}/{indiv}_{pair}.txt"
    threads:
        2
    resources:
        runtime_min=6000,
        mem_mb=3000
    shell:
        """
        cd /wynton/group/slee/azenta_wgs/fastq/{wildcards.batch}
        /usr/bin/md5sum -c {input}.md5 > {output} 
        """

# FASTQC: fastq -> html fastqc files
rule fastqc:
    input:
        "/wynton/group/slee/azenta_wgs/fastq/{batch}/{indiv}_{pair}_001.fastq.gz"
    output:
        "{datadir}results/fastqc/{batch}/{indiv}_{pair}_001_fastqc.html"
    threads:
        2
    resources:
        runtime_min=6000,
        mem_mb=10000
    log:
        "{datadir}logs/{batch}/fastqc_{indiv}_{pair}.log"
    shell:
        "./run_fastqc.sh {input} {wildcards.datadir}results/fastqc/{wildcards.batch} {threads} &> {log} "

# Trimming: Trimmomatic fastq -> fastq
rule trim:
    input:
        "/wynton/group/slee/azenta_wgs/fastq/{batch}/{indiv}_R1_001.fastq.gz",
        "/wynton/group/slee/azenta_wgs/fastq/{batch}/{indiv}_R2_001.fastq.gz"
    output:
        temp("{datadir}results/fastq/{batch}/{indiv}_R1_001.paired.trimmed.fastq.gz"),
        temp("{datadir}results/fastq/{batch}/{indiv}_R2_001.paired.trimmed.fastq.gz"),
        temp("{datadir}results/fastq/{batch}/{indiv}_R1_001.unpaired.trimmed.fastq.gz"),
        temp("{datadir}results/fastq/{batch}/{indiv}_R2_001.unpaired.trimmed.fastq.gz"),
        #"{datadir}results/fastq/finished/{batch}/{indiv}",
    threads:
        6
    resources:
        runtime_min=12000,
        mem_mb=30000
    log:
        "{datadir}logs/{batch}/trim_{indiv}.log"
    shell:
        "./run_trim.sh {threads} {wildcards.batch}/{wildcards.indiv} &> {log} "

# FASTQC: fastq -> html fastqc files
rule fastqctrim:
    input:
        "{datadir}results/fastq/{batch}/{indiv}_{pair}_001.paired.trimmed.fastq.gz",
    output:
        "{datadir}results/fastqc/{batch}/{indiv}_{pair}_001.paired.trimmed_fastqc.html",
    threads:
        2
    resources:
        runtime_min=6000,
        mem_mb=10000
    log:
        "{datadir}logs/{batch}/fastqctrim_{indiv}_{pair}.log"
    shell:
        "./run_fastqc.sh {input} {wildcards.datadir}results/fastqc/{wildcards.batch} {threads} &> {log} "

# 1.2 Alignment: BWA-MEM fastq -> bam
rule bwamem:
    input:
        "{datadir}results/fastq/{batch}/{indiv}_R1_001.paired.trimmed.fastq.gz",
        "{datadir}results/fastq/{batch}/{indiv}_R2_001.paired.trimmed.fastq.gz",
        "{datadir}results/fastq/{batch}/{indiv}_R1_001.unpaired.trimmed.fastq.gz",
        "{datadir}results/fastq/{batch}/{indiv}_R2_001.unpaired.trimmed.fastq.gz",
    output:
        "{datadir}results/bwa/{batch}/{indiv}.sorted.bam",
        "{datadir}results/bwa/{batch}/{indiv}.sorted.bam.bai"
    threads:
        6
    resources:
        runtime_min=12000,
        mem_mb=30000
    log:
        "{datadir}logs/{batch}/bwamem_{indiv}.log"
    shell:
        "./run_alignment.sh {threads} {wildcards.batch}/{wildcards.indiv} &> {log} "

# 1.3 Duplicate Marking: MarkDuplicates 
rule markduplicates:
    input:
        "{datadir}results/bwa/{batch}/{indiv}.sorted.bam",
        "{datadir}results/bwa/{batch}/{indiv}.sorted.bam.bai"
    output:
        temp("{datadir}results/bwa/{batch}/{indiv}.sorted.marked.bam"),
        temp("{datadir}results/bwa/{batch}/{indiv}.sorted.marked.bam.bai")
    threads:
        6
    resources:
        runtime_min=15000,
        mem_mb=10000
    log:
        "{datadir}logs/{batch}/dedup_{indiv}.log"
    shell:
        "./run_dedup.sh {threads} {wildcards.batch}/{wildcards.indiv} &> {log}"

# 1.4 & 1.5 Base Quality Score Recalibration and Base Quality Score Binning
rule bsqr:
    input:
        "{datadir}results/bwa/{batch}/{indiv}.sorted.marked.bam",
        "{datadir}results/bwa/{batch}/{indiv}.sorted.marked.bam.bai"
    output:
        "{datadir}results/bwa/{batch}/{indiv}.sorted.marked.recal.bam",
        "{datadir}results/bwa/{batch}/{indiv}.sorted.marked.recal.bam.bai"
    threads:
        2
    resources:
        runtime_min=1500,
        mem_mb=10000
    log:
        "{datadir}logs/{batch}/recal_{indiv}.log"
    shell:
        "./run_recal.sh {threads} {wildcards.batch}/{wildcards.indiv} &> {log}"

# Get statistics after applying BSQR
rule analyzebsqr:
    input:
        "{datadir}results/bwa/{batch}/{indiv}.sorted.marked.recal.bam",
        "{datadir}results/bwa/{batch}/{indiv}.sorted.marked.recal.bam.bai"
    output:
        "{datadir}logs/{batch}/{indiv}_recalplots.pdf"
    threads:
        2
    resources:
        runtime_min=1500,
        mem_mb=10000
    log:
        "{datadir}logs/{batch}/analyzebsqr_{indiv}.log"
    shell:
        "./run_analyzebsqr.sh {threads} {wildcards.batch}/{wildcards.indiv} &> {log}"

# 1.6 Haplotype Caller 
rule hap:
    input:
        "{datadir}results/bwa/{batch}/{indiv}.sorted.marked.recal.bam",
        "{datadir}results/bwa/{batch}/{indiv}.sorted.marked.recal.bam.bai"
    output:
        "{datadir}results/gvcf/{batch}/{indiv}.vcf",
        "{datadir}results/gvcf/{batch}/{indiv}.vcf.idx"
    threads:
        2
    resources:
        runtime_min=2500,
        mem_mb=10000
    log:
        "{datadir}logs/{batch}/hap_{indiv}.log"
    shell:
        "./run_caller.sh {threads} {wildcards.batch}/{wildcards.indiv} &> {log}"

# 1.7 GVCF Postprocessing 
rule post:
    input:
        "{datadir}results/gvcf/{batch}/{indiv}.vcf",
        "{datadir}results/gvcf/{batch}/{indiv}.vcf.idx"
    output:
        "{datadir}results/gvcf/{batch}/{indiv}.reblock.vcf.idx",
        "{datadir}results/gvcf/{batch}/{indiv}.reblock.vcf"
    threads:
        2
    resources:
        runtime_min=2500,
        mem_mb=10000
    log:
        "{datadir}logs/{batch}/reblock_{indiv}.log"
    shell:
        "./run_reblock.sh {threads} {wildcards.batch}/{wildcards.indiv} &> {log}"

# 1.8 Joint Variant and VSQR: Combine GVCFs with GenomicsDBImport
rule genomicsdbimport:
    input:
        expand("{datadir}results/gvcf/{batch}/{indiv}.reblock.vcf.idx", indiv=INDIVS1, datadir=DATADIRS, batch=BATCHES),
        expand("{datadir}results/gvcf/{batch}/{indiv}.reblock.vcf", indiv=INDIVS1, datadir=DATADIRS, batch=BATCHES),
        "/wynton/home/slee/rkchung/covid_seq/scattered_calling_intervals/temp_00{split}_of_50/scattered.interval_list"
    output:
        "{datadir}results/vcf/finished/all/done{split}.txt"
    threads:
        6 
    resources:
        runtime_min=9000,
        mem_mb=150000
    log:
        "{datadir}logs/all/genomicsdbi_{split}.log"
    shell:
        "./run_genomicsdbi.sh {threads} all {wildcards.split}  &> {log}"

# 1.8 Joint Variant and VSQR: Jointly call variants with GenotypeGVCFs
rule genotypegvcfs:
    input:
        "/wynton/home/slee/rkchung/covid_seq/scattered_calling_intervals/temp_00{split}_of_50/scattered.interval_list",
        "{datadir}results/vcf/finished/all/done{split}.txt"
    output:
        #"{datadir}results/vcf/finished/all/done_genotypegvcfs{split}.txt"
        "{datadir}results/vcf/scattered{split}.vcf.gz.tbi"
    threads:
        10
    resources:
        mem_mb=150000
    log:
        "{datadir}logs/all/genotypegvcfs_{split}.log"
    shell:
        "./run_genotypegvcfs.sh {threads} {wildcards.split} &> {log}"

# 1.8 Joint Variant and VSQR: Variant square quality recalibration (performs recalibration on both snps and indels separately) 
rule vsqr:
    input:
        expand("{datadir}results/vcf/scattered{split}.vcf.gz.tbi", split=SPLITS, datadir=DATADIRS)
        #expand("{datadir}results/vcf/finished/done_genotypegvcfs{split}.txt", split=SPLITS, datadir=DATADIRS)
    output:
        "{datadir}vcf/indel.SNP.recalibrated_99.9.vcf.gz",
        "{datadir}vcf/indel.SNP.recalibrated_99.9.vcf.gz.tbi"
    threads:
        2
    resources:
        runtime_min=6000,
        mem_mb=16000
    shell:
        "./run_vsqr.sh {threads} &> {log}"

