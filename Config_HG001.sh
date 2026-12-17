# shellcheck shell=bash

# 1. Рабочий каталог и дорожки
RUN_ID="grch38_baseline_2"
THREADS=12
NVC_JOBS=$THREADS
CHROMOSOMES=(chr{1..22})
LANES="NIST7035_TAAGGCGA_L001 NIST7035_TAAGGCGA_L002 NIST7086_CGTACTAG_L001 NIST7086_CGTACTAG_L002"
# Путь от HG001_Garvan. Индекс .tbi или .csi лежит рядом с VCF.
TRUTH_VCF="inputs/Real/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"

# 2. Conda-окружения и GATK
ENV_MAIN="NGS_practice"
ENV_BCF="vcf_tools"
ENV_QUALIMAP="qualimap"
ENV_NVC="ngs_nvc"
FIGURE_SCRIPT="reports/figures.py"
ENV_HAPPY="ngs_happy"
ENV_SNPEFF="snpeff"
GATK_BIN="../../gatk-4.4.0.0/gatk"

# 3. FastQC и тримминг
FASTQC_PARAMS="-t 2"
BBDUK_PARAMS="-Xmx4g threads=$THREADS ktrim=r k=23 mink=11 hdist=1 tpe=t tbo=t qtrim=r trimq=20 minlen=50 overwrite=t"
MULTIQC_PARAMS="--dirs --force"
MULTIQC_VCF_PARAMS="--force --fullnames -m bcftools"
MULTIQC_SUMMARY_PARAMS="$MULTIQC_PARAMS --fullnames"

# 4. Картирование, GATK и покрытие
GEM_INDEX_PARAMS="-t $THREADS"
GEM_PARAMS="-t $THREADS --max-template-length=10000"
SORT_PARAMS="-m 768M"
RG_PARAMS="-m overwrite_all -r SM:HG001 -r PL:ILLUMINA"
MERGE_PARAMS="-f"
BAM_INDEX_PARAMS="--write-index"
FLAGSTAT_PARAMS=""
BAM_STATS_PARAMS=""
GATK_JAVA="-Xmx8g"
MARKDUP_PARAMS="--REMOVE_DUPLICATES false --CREATE_INDEX true"
BQSR_PARAMS="--interval-padding 100"
APPLY_BQSR_PARAMS="--create-output-bam-index true"
QUALIMAP_PARAMS="-nt $THREADS --java-mem-size=4G"

# 5. Коллинг, фильтрация и сравнение
NVC_VIEW_PARAMS="-M -F 0xF04"
NVC_PARAMS="-v -p 2 -m 20 -q 15 -d 2 -t uint32 --allow_out_of_bounds_positions"
NORM_PARAMS="-c e -m -any"
VCF_SELECT='GT="alt"'
TARGET_PARAMS="--targets-overlap 1"
VCF_SORT_PARAMS=""
VCF_INDEX_PARAMS="--write-index=tbi"
VCF_STATS_PARAMS=""
VCF_FILTER='FMT/AC>=4 && FMT/AF>=0.20'
# Для ранжирования NVC используем AF, поскольку QUAL отсутствует.
HAPPY_PARAMS="--engine xcmp --threads $THREADS --roc AF --roc-delta 0.001"

# 6. Аннотация вариантов
SNPEFF_DB="GRCh38.mane.1.2.ensembl"
SNPEFF_DATA="/home/alevichek/.conda/envs/snpeff/share/snpeff-5.4.0c-0/data"
SNPEFF_JAVA="-Xmx6g"
SNPEFF_PARAMS="-nodownload"
