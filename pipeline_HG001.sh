#!/usr/bin/env bash
# Строки *_PARAMS передаются как отдельные аргументы команды.
# shellcheck disable=SC2086
set -eo pipefail
export LC_ALL=C

# 0. Конфиг и пути
# shellcheck source=Config_HG001.sh
source ./Config_HG001.sh
# shellcheck source=/dev/null
source "$(conda info --base)/etc/profile.d/conda.sh"

raw=inputs/raw
garvan=inputs/garvan
garvan_trimmed_fastq="$garvan/Trimmed"
garvan_bam="$garvan/Bam_separ/Garvan.hg38.sort.bam"
refdir=inputs/reference
ref="$refdir/hg38.fa"
truth="$TRUTH_VCF"
targets38="$refdir/targets.hg38.bed"
giab_bed="$refdir/targets.giab.hg38.bed"
snps="$refdir/dbsnp138.primary.vcf.gz"
indels="$refdir/mills.primary.vcf.gz"

run="runs/$RUN_ID"
qc="$run/qc"
trim="$run/trimmed"
bam="$run/bam"
vcf="$run/variants"
bench="$run/benchmark"
reports="$run/multiqc"
mapped="$bam/HG001.mapped.merged.bam"
marked="$bam/HG001.mapped.merged.markdup.bam"
final="$bam/HG001.mapped.merged.markdup.bqsr.bam"
raw_vcf="$vcf/HG001.nvc.normalized.targets.vcf.gz"
filtered_vcf="$vcf/HG001.nvc.normalized.targets.filtered.vcf.gz"
metrics="$qc/HG001.markdup.metrics.txt"
bqsr_table="$qc/bqsr.before.table"
parts="$vcf/chromosomes"
figures="$run/figures"
markdup_tmp="$run/tmp/markduplicates"

mkdir -p "$qc"/{raw,trimmed,garvan_trimmed,qualimap} \
    "$trim" "$bam" "$vcf" "$bench" "$reports" \
    "$parts" "$figures" "$markdup_tmp"

exec >> "$run/log.txt" 2>&1

# 1. QC сырых FASTQ
conda activate "$ENV_MAIN"
if [[ ! -s "$reports/HG001_01_raw_multiqc.html" ]]; then
    echo "[1] FastQC сырых FASTQ"
    for lane in $LANES; do
        r1="$raw/${lane}_R1_001.fastq.gz"; r2="$raw/${lane}_R2_001.fastq.gz"
        fastqc $FASTQC_PARAMS -o "$qc/raw" "$r1" "$r2"
    done
    multiqc $MULTIQC_PARAMS "$qc/raw" -o "$reports" -n HG001_01_raw_multiqc.html
fi

# 2. BBDuk и сравнение с FASTQ Garvan
for lane in $LANES; do
    if [[ ! -s "$trim/$lane.R1.fastq.gz" || ! -s "$trim/$lane.R2.fastq.gz" ]]; then
        echo "[2] BBDuk: $lane"
        bbduk.sh $BBDUK_PARAMS ref=./nextera_adapters.fa \
            in1="$raw/${lane}_R1_001.fastq.gz" in2="$raw/${lane}_R2_001.fastq.gz" \
            out1="$trim/$lane.R1.part.fastq.gz" out2="$trim/$lane.R2.part.fastq.gz"
        mv "$trim/$lane.R1.part.fastq.gz" "$trim/$lane.R1.fastq.gz"
        mv "$trim/$lane.R2.part.fastq.gz" "$trim/$lane.R2.fastq.gz"
    fi
done

if [[ ! -s "$reports/HG001_02_trimmed_vs_garvan_multiqc.html" ]]; then
    echo "[2] FastQC после тримминга"
    for lane in $LANES; do
        fastqc $FASTQC_PARAMS -o "$qc/trimmed" "$trim/$lane.R1.fastq.gz" "$trim/$lane.R2.fastq.gz"
        fastqc $FASTQC_PARAMS -o "$qc/garvan_trimmed" \
            "$garvan_trimmed_fastq/${lane}_R1_001_trimmed.fastq.gz" "$garvan_trimmed_fastq/${lane}_R2_001_trimmed.fastq.gz"
    done
    multiqc $MULTIQC_PARAMS "$qc/raw" "$qc/trimmed" "$qc/garvan_trimmed" \
        -o "$reports" -n HG001_02_trimmed_vs_garvan_multiqc.html
fi

# 3. Индексы референса. BAM Garvan подготовлен вручную.
if [[ ! -s "$refdir/hg38.gem" ]]; then
    gem-indexer $GEM_INDEX_PARAMS -i "$ref" -o "$refdir/hg38.part"
    mv "$refdir/hg38.part.gem" "$refdir/hg38.gem"
fi
if [[ ! -s "$refdir/hg38.dict" ]]; then
    "$GATK_BIN" \
        CreateSequenceDictionary -R "$ref" -O "$refdir/hg38.dict"
fi

# 4. GEM3 по дорожкам и объединение BAM
if [[ ! -s "$mapped" || ! -s "$mapped.bai" ]]; then
    lane_bams=()
    for lane in $LANES; do
        lane_bams+=("$bam/$lane.bam")
        if [[ ! -s "$bam/$lane.bam" ]]; then
            echo "[4] GEM3: $lane"
            gem-mapper $GEM_PARAMS -I "$refdir/hg38.gem" -1 "$trim/$lane.R1.fastq.gz" -2 "$trim/$lane.R2.fastq.gz" -F SAM |
                samtools sort $SORT_PARAMS -T "$bam/$lane.sort" -O BAM - |
                samtools addreplacerg $RG_PARAMS -r "ID:$lane" \
                    -r "PU:$lane" -r "LB:${lane%%_*}" -o "$bam/$lane.part.bam" -
            mv "$bam/$lane.part.bam" "$bam/$lane.bam"
        fi
    done
    samtools merge $MERGE_PARAMS $BAM_INDEX_PARAMS \
        -o "$mapped##idx##$mapped.bai" "${lane_bams[@]}"
fi
# MultiQC по начальному выравниванию GEM3
if [[ ! -s "$reports/HG001_initial_mapping_multiqc.html" ]]; then
    samtools flagstat $FLAGSTAT_PARAMS "$mapped" > "$qc/mapped.flagstat.txt"
    samtools stats $BAM_STATS_PARAMS "$mapped" > "$qc/mapped.stats.txt"

    if [[ ! -s "$qc/qualimap/mapped/genome_results.txt" ]]; then
        conda run --no-capture-output -n "$ENV_QUALIMAP" env DISPLAY= \
            qualimap bamqc $QUALIMAP_PARAMS -bam "$mapped" \
            -gff "$targets38" -outdir "$qc/qualimap/mapped"
    fi

    multiqc $MULTIQC_PARAMS \
        "$qc/mapped.flagstat.txt" "$qc/mapped.stats.txt" "$qc/qualimap/mapped" \
        -o "$reports" -n HG001_initial_mapping_multiqc.html
fi
# 5. MarkDuplicates
if [[ ! -s "$marked" || ! -s "$marked.bai" || ! -s "$metrics" ]]; then
    echo "[5] MarkDuplicates"
    "$GATK_BIN" --java-options "$GATK_JAVA" \
        MarkDuplicates $MARKDUP_PARAMS -I "$mapped" -O "$marked" -M "$metrics" --TMP_DIR "$markdup_tmp"
    mv "${marked%.bam}.bai" "$marked.bai"
fi

# 6. BQSR
if [[ ! -s "$final" || ! -s "$final.bai" || ! -s "$bqsr_table" ]]; then
    echo "[6] BaseRecalibrator и ApplyBQSR"
    "$GATK_BIN" --java-options "$GATK_JAVA" BaseRecalibrator $BQSR_PARAMS -R "$ref" -I "$marked" \
        --known-sites "$snps" --known-sites "$indels" -L "$targets38" -O "$bqsr_table"
    "$GATK_BIN" --java-options "$GATK_JAVA" ApplyBQSR $APPLY_BQSR_PARAMS -R "$ref" -I "$marked" \
        --bqsr-recal-file "$bqsr_table" -O "$final"
    mv "${final%.bam}.bai" "$final.bai"
fi

# 7. Qualimap, покрытие и сравнение с BAM Garvan
for label in mapped markdup bqsr Garvan; do
    case "$label" in
        mapped)  input="$mapped" ;;
        markdup) input="$marked" ;;
        bqsr)    input="$final" ;;
        Garvan)  input="$garvan_bam" ;;
    esac
    if [[ ! -s "$qc/qualimap/$label/genome_results.txt" ]]; then
        echo "[7] Qualimap: $label"
        samtools flagstat $FLAGSTAT_PARAMS "$input" > "$qc/$label.flagstat.txt"
        samtools stats $BAM_STATS_PARAMS "$input" > "$qc/$label.stats.txt"
        conda run --no-capture-output -n "$ENV_QUALIMAP" env DISPLAY= \
            qualimap bamqc $QUALIMAP_PARAMS -bam "$input" -gff "$targets38" -outdir "$qc/qualimap/$label"
    fi
done
bam_report=HG001_03_bam_vs_garvan_multiqc
if [[ ! -s "$reports/$bam_report.html" || ! -s "$reports/${bam_report}_data/gatk_base_recalibrator.txt" ]]; then
    multiqc $MULTIQC_PARAMS "$qc/qualimap" "$qc/"*.{flagstat,stats}.txt "$metrics" "$bqsr_table" \
        -o "$reports" -n "$bam_report.html"
fi
grep -m 1 -F 'mean coverageData =' "$qc/qualimap/bqsr/genome_results.txt"

# 8. Naive Variant Caller
native="$vcf/HG001.nvc.native.vcf"
if [[ ! -s "$native" ]]; then
    echo "[8] Naive Variant Caller"
    samtools view $NVC_VIEW_PARAMS $BAM_INDEX_PARAMS -L "$targets38" -b \
        -o "$vcf/HG001.nvc.bam##idx##$vcf/HG001.nvc.bam.bai" "$final"
    conda activate "$ENV_BCF"
    bgzip -c "$targets38" > "$parts/targets.bed.gz"
    tabix -f -p bed "$parts/targets.bed.gz"
    for chrom in "${CHROMOSOMES[@]}"; do
        tabix "$parts/targets.bed.gz" "$chrom" > "$parts/$chrom.bed"
    done

    conda activate "$ENV_NVC"
    export parts vcf ref NVC_PARAMS
    # shellcheck disable=SC2016
    printf '%s\n' "${CHROMOSOMES[@]}" | xargs -n 1 -P "$NVC_JOBS" bash -ec '
        out="$parts/HG001.nvc.$1.vcf"
        if [[ -s "$out" ]]; then exit 0; fi
        echo "[8] NVC: $1"
        naive_variant_caller.py $NVC_PARAMS -b "$vcf/HG001.nvc.bam" -i "$vcf/HG001.nvc.bam.bai" \
            -r "$ref" --regions_filename "$parts/$1.bed" > "$out.part" 2> "$out.log"
        mv "$out.part" "$out"
    ' _

    conda activate "$ENV_BCF"
    files=()
    for chrom in "${CHROMOSOMES[@]}"; do
        bcftools reheader -f "$ref.fai" -o "$parts/$chrom.header.vcf" "$parts/HG001.nvc.$chrom.vcf"
        files+=("$parts/$chrom.header.vcf")
    done
    bcftools concat -Ov -o "$native.part" "${files[@]}"
    mv "$native.part" "$native"
    rm "${files[@]}" "$vcf/HG001.nvc.bam" "$vcf/HG001.nvc.bam.bai"
fi

# 9. Нормализация VCF
conda activate "$ENV_BCF"

# AC и AF содержат по одному значению на каждый ALT.
bcftools reheader -f "$ref.fai" -h <(
    bcftools view --no-version -h "$native" |
        sed '/^##FORMAT=<ID=\(AC\|AF\),/s/Number=\./Number=A/'
) "$native" |
    bcftools norm $NORM_PARAMS -f "$ref" -Ou |
    bcftools view -i "$VCF_SELECT" -T "$targets38" $TARGET_PARAMS -Ou |
    bcftools sort $VCF_SORT_PARAMS -Oz $VCF_INDEX_PARAMS -o "$raw_vcf"

bcftools stats $VCF_STATS_PARAMS "$raw_vcf" > "$vcf/HG001.raw.stats.txt"

# 10. Фильтрация по поддержке ALT
bcftools filter -i "$VCF_FILTER" \
    -Oz $VCF_INDEX_PARAMS -o "$filtered_vcf" "$raw_vcf"

bcftools stats $VCF_STATS_PARAMS "$filtered_vcf" > "$vcf/HG001.filtered.stats.txt"

conda run --no-capture-output -n "$ENV_MAIN" multiqc $MULTIQC_VCF_PARAMS \
    "$vcf/HG001.raw.stats.txt" "$vcf/HG001.filtered.stats.txt" \
    -o "$reports" -n HG001_VCF_MultiQC.html

# 11. Сравнение с GIAB
confident="$bench/targets.giab.selected.bed"
bgzip -c "$giab_bed" > "$bench/targets.giab.bed.gz"
tabix -f -p bed "$bench/targets.giab.bed.gz"
tabix "$bench/targets.giab.bed.gz" "${CHROMOSOMES[@]}" > "$confident"

for input in "$raw_vcf" "$filtered_vcf"; do
    label=${input##*/}
    happy="$bench/${label%.vcf.gz}.af.happy"
    if [[ ! -s "$happy.summary.csv" || ! -s "$happy.roc.all.csv.gz" || ! -s "$happy.extended.csv" || ! -s "$happy.vcf.gz" ]]; then
        conda run --no-capture-output -n "$ENV_HAPPY" hap.py "$truth" "$input" \
            -r "$ref" -f "$confident" -T "$confident" $HAPPY_PARAMS -o "$happy"
    fi
    cat "$happy.summary.csv"
done

# Данные для рисунков отчёта
before="$bench/$(basename "$raw_vcf" .vcf.gz).af.happy"
after="$bench/$(basename "$filtered_vcf" .vcf.gz).af.happy"
bcftools query -f '%TYPE[\t%AC\t%AF]\n' "$raw_vcf" > "$figures/raw.tsv"
bcftools query -f '%TYPE[\t%AC\t%AF]\n' "$filtered_vcf" > "$figures/filtered.tsv"
bcftools query -s QUERY -f '[%BVT\t%BD\t%QQ\n]' "$before.vcf.gz" > "$figures/decisions.tsv"

# 12. Аннотация отфильтрованных вариантов
echo "[12] SnpEff"
conda activate "$ENV_BCF"
name=$(basename "$filtered_vcf" .vcf.gz)
prefix="$vcf/$name.snpeff.$SNPEFF_DB"
report="$reports/$name.snpeff"
conda run --no-capture-output -n "$ENV_SNPEFF" snpEff "$SNPEFF_JAVA" ann $SNPEFF_PARAMS \
    -dataDir "$SNPEFF_DATA" -stats "$report.html" -csvStats "$report.csv" "$SNPEFF_DB" "$filtered_vcf" |
    bcftools view -Oz $VCF_INDEX_PARAMS -o "$prefix.part.vcf.gz"

mv "$prefix.part.vcf.gz" "$prefix.vcf.gz"
mv "$prefix.part.vcf.gz.tbi" "$prefix.vcf.gz.tbi"

# 13. Общий отчёт
conda run --no-capture-output -n "$ENV_MAIN" multiqc $MULTIQC_SUMMARY_PARAMS \
    "$qc" "$vcf/HG001.raw.stats.txt" "$vcf/HG001.filtered.stats.txt" \
    "$before.summary.csv" "$after.summary.csv" "$report.csv" \
    -o "$reports" -n HG001_summary_multiqc.html

# 14. Графики для отчёта
conda run --no-capture-output -n "$ENV_MAIN" python "$FIGURE_SCRIPT" "$figures" "$before" "$after"
