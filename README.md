# Анализ экзомных данных HG001

Проект выполнен в рамках учебной практики по анализу данных NGS.

Цель работы — обработать парные экзомные прочтения образца HG001
(NA12878), выполнить поиск и аннотацию генетических вариантов
и оценить качество полученных результатов относительно эталона
Genome in a Bottle (GIAB).

В качестве исходных данных использованы результаты секвенирования
Garvan Institute of Medical Research на платформе Illumina HiSeq.
Картирование и поиск вариантов выполняются на сборке GRCh38.

## 1. Используемые инструменты

| Этап | Инструмент |
|---|---|
| Контроль качества FASTQ | FastQC |
| Тримминг | BBDuk |
| Картирование | GEM3 |
| Обработка BAM | SAMtools |
| Маркировка дубликатов | GATK MarkDuplicates |
| Перекалибровка качества оснований | GATK BQSR |
| Контроль качества BAM | Qualimap, SAMtools |
| Variant calling | Naive Variant Caller |
| Обработка и фильтрация VCF | BCFtools |
| Сравнение с эталоном | hap.py |
| Аннотация вариантов | SnpEff |
| Сводные отчёты | MultiQC |
| Дополнительные графики | Python, Matplotlib |

## 2. Структура репозитория

```text
HG001_Garvan/
├── envs/
│   ├── main.yml
│   ├── bcftools.yml
│   ├── qualimap.yml
│   ├── nvc.yml
│   ├── happy.yml
│   └── snpeff.yml
├── reports/
│   └── figures.py
├── Config_HG001.sh
├── pipeline_HG001.sh
├── HG001_Garvan.html
└── README.md
```

- `envs/` — описания окружений Conda.
- `reports/figures.py` — построение дополнительных графиков.
- `Config_HG001.sh` — пути, параметры инструментов и настройки запуска.
- `pipeline_HG001.sh` — основной скрипт обработки.
- `HG001_Garvan.html` — итоговый интерактивный отчёт.

Исходные данные и промежуточные результаты обработки в репозиторий
не включены из-за большого размера файлов.

Все дальнейшие команды выполняются из корневой директории проекта.

## 3. Установка программ

Для запуска требуется Linux, Bash, Conda и GNU xargs.
Для загрузки и распаковки данных потребуются wget, gzip и unzip.

### 3.1. Создание окружений Conda

```bash
source "$(conda info --base)/etc/profile.d/conda.sh"

for file in envs/*.yml; do
    conda env create -f "$file" || break
done
```

Имена окружений уже указаны внутри YAML-файлов.

| Файл | Название окружения |
|---|---|
| main.yml | NGS_practice |
| bcftools.yml | vcf_tools |
| qualimap.yml | qualimap |
| nvc.yml | ngs_nvc |
| happy.yml | ngs_happy |
| snpeff.yml | ngs_snpeff |

Проверить созданные окружения можно командой:

```bash
conda env list
```

Если часть окружений уже установлена, создай только недостающие.
Например:

```bash
conda env create -f envs/happy.yml
```

### 3.2. Инструменты для предварительной подготовки данных

Для обработки BED-файлов и переноса координат между сборками
потребуется дополнительное окружение.

```bash
conda create -y -n ngs_prep \
    -c conda-forge -c bioconda \
    samtools bcftools htslib bedtools \
    ucsc-liftover leviosam2
```

Оно используется при подготовке исходных данных.

### 3.3. Установка GATK

В работе использовался GATK 4.4.0.0.

[Страница релиза GATK](https://github.com/broadinstitute/gatk/releases/tag/4.4.0.0)

```bash
mkdir -p tools

wget -P tools \
    https://github.com/broadinstitute/gatk/releases/download/4.4.0.0/gatk-4.4.0.0.zip

unzip tools/gatk-4.4.0.0.zip -d tools

chmod +x tools/gatk-4.4.0.0/gatk
```

После установки необходимо указать путь в `Config_HG001.sh`:

```bash
GATK_BIN="./tools/gatk-4.4.0.0/gatk"
```

Если GATK уже установлен на вычислительном кластере, достаточно
указать путь к существующему исполняемому файлу.

## 4. Подготовка рабочих директорий

Основной скрипт самостоятельно создаёт директории для результатов
обработки. Директории для исходных данных необходимо подготовить
до первого запуска.

```bash
mkdir -p inputs/raw
mkdir -p inputs/garvan/{Trimmed,Bam_separ}
mkdir -p inputs/reference
mkdir -p inputs/Real
mkdir -p inputs/snpeff
mkdir -p prep
```

| Директория | Содержимое |
|---|---|
| `inputs/raw/` | Исходные FASTQ |
| `inputs/garvan/Trimmed/` | FASTQ после тримминга Garvan |
| `inputs/garvan/Bam_separ/` | Подготовленный BAM Garvan |
| `inputs/reference/` | Референс, мишени и известные варианты |
| `inputs/Real/` | Эталонные варианты и регионы GIAB |
| `inputs/snpeff/` | База аннотации SnpEff |
| `prep/` | Временные файлы предварительной подготовки |
| `runs/` | Результаты запусков основного скрипта |

Регистр символов в названиях директорий имеет значение.

## 5. Загрузка исходных данных

### 5.1. Экзомные данные Garvan

[Архив Garvan на FTP GIAB](https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/data/NA12878/Garvan_NA12878_HG001_HiSeq_Exome/)

[Описание эксперимента](https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/data/NA12878/Garvan_NA12878_HG001_HiSeq_Exome/Garvan_NA12878_HG001_HiSeq_Exome.README)

Используются две библиотеки, каждая из которых представлена
двумя дорожками секвенирования.

| Библиотека | Дорожки |
|---|---|
| NIST7035_TAAGGCGA | L001, L002 |
| NIST7086_CGTACTAG | L001, L002 |

Для каждой дорожки необходимо скачать прямые и обратные прочтения
R1 и R2.

Всего потребуется:

- 8 исходных FASTQ;
- 8 FASTQ после тримминга Garvan;
- 4 BAM с выравниваниями Garvan;
- BED-файл мишеней Nextera Rapid Capture Expanded Exome.

Загрузка FASTQ:

```bash
source ./Config_HG001.sh

GARVAN="https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/data/NA12878/Garvan_NA12878_HG001_HiSeq_Exome"

for lane in $LANES; do
    for read in R1 R2; do
        wget -c -P inputs/raw \
            "$GARVAN/${lane}_${read}_001.fastq.gz"

        wget -c -P inputs/garvan/Trimmed \
            "$GARVAN/${lane}_${read}_001_trimmed.fastq.gz"
    done
done
```

Загрузка исходных BAM Garvan:

```bash
for library in NIST7035 NIST7086; do
    if [[ "$library" == "NIST7035" ]]; then
        barcode=TAAGGCGA
    else
        barcode=CGTACTAG
    fi

    for lane in 1 2; do
        file="project.NIST_${library}_H7AP8ADXX_${barcode}_${lane}_NA12878.bwa.markDuplicates.bam"

        wget -c -P prep "$GARVAN/$file"
    done
done
```

Загрузка мишеней:

```bash
wget -c -P prep \
    "$GARVAN/nexterarapidcapture_expandedexome_targetedregions.bed.gz"
```

Исходные FASTQ используются для собственного анализа.
Обработанные FASTQ и BAM Garvan необходимы для сравнения результатов.

### 5.2. Референсный геном GRCh38

[UCSC hg38 Analysis Set](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/)

```bash
wget -c -P prep \
    https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/hg38.analysisSet.fa.gz

gzip -dc prep/hg38.analysisSet.fa.gz \
    > inputs/reference/hg38.fa
```

Создание индекса FASTA:

```bash
conda activate ngs_prep

samtools faidx inputs/reference/hg38.fa
```

В результате должны появиться:

```text
inputs/reference/
├── hg38.fa
└── hg38.fa.fai
```

Индекс GEM3 (`hg38.gem`) и словарь GATK (`hg38.dict`)
основной скрипт создаёт автоматически.

### 5.3. Эталонные варианты GIAB

[Genome in a Bottle HG001 v4.2.1, GRCh38](https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/NA12878_HG001/NISTv4.2.1/GRCh38/)

Для оценки качества variant calling используется эталон
HG001 v4.2.1 для аутосом 1–22.

```bash
GIAB="https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/NA12878_HG001/NISTv4.2.1/GRCh38"

PREFIX="HG001_GRCh38_1_22_v4.2.1_benchmark"

for ext in vcf.gz vcf.gz.tbi bed; do
    wget -c -P inputs/Real "$GIAB/$PREFIX.$ext"
done
```

Назначение файлов:

| Файл | Назначение |
|---|---|
| `*.vcf.gz` | Эталонные варианты |
| `*.vcf.gz.tbi` | Индекс эталонного VCF |
| `*.bed` | Регионы уверенного определения генотипов |

### 5.4. Известные варианты для BQSR

[Ресурсы Broad Institute для GRCh38](https://console.cloud.google.com/storage/browser/gcp-public-data--broad-references/hg38/v0)

Для перекалибровки качества оснований используются dbSNP138
и Mills and 1000G Gold Standard Indels.

```bash
BROAD="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0"

wget -c -P prep \
    "$BROAD/Homo_sapiens_assembly38.dbsnp138.vcf.gz"

wget -c -P prep \
    "$BROAD/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
```

Перед использованием необходимо согласовать набор хромосом
и заголовки VCF с референсным геномом.

```bash
conda activate vcf_tools

REF="inputs/reference/hg38.fa"

CORE=$(printf 'chr%s\n' {1..22} X Y | paste -sd, -)

bcftools view -t "$CORE" -G -Oz \
    prep/Homo_sapiens_assembly38.dbsnp138.vcf.gz |
    bcftools reheader -f "$REF.fai" \
        -o inputs/reference/dbsnp138.primary.vcf.gz -

bcftools view -t "$CORE" -G -Oz \
    prep/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz |
    bcftools reheader -f "$REF.fai" \
        -o inputs/reference/mills.primary.vcf.gz -

bcftools index -t inputs/reference/dbsnp138.primary.vcf.gz
bcftools index -t inputs/reference/mills.primary.vcf.gz
```

## 6. Перенос координат на GRCh38

Исходные мишени Nextera и готовые выравнивания Garvan относятся
к сборке hg19. Для сравнения с GIAB их координаты необходимо
перенести на GRCh38.

Собственные чтения картируются непосредственно на GRCh38.

### 6.1. Загрузка chain-файла

[UCSC hg19ToHg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz)

```bash
wget -c -P prep \
    https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz

gzip -dc prep/hg19ToHg38.over.chain.gz \
    > prep/hg19ToHg38.over.chain
```

### 6.2. Подготовка BED-файла мишеней

```bash
conda activate ngs_prep

gzip -dc prep/nexterarapidcapture_expandedexome_targetedregions.bed.gz |
    cut -f1-3 |
    grep -E '^chr([1-9]|1[0-9]|2[0-2])[[:space:]]' |
    LC_ALL=C sort -k1,1 -k2,2n |
    bedtools merge -i - \
    > prep/targets.hg19.bed
```

Перенос координат через liftOver:

```bash
liftOver -minMatch=1.0 \
    prep/targets.hg19.bed \
    prep/hg19ToHg38.over.chain.gz \
    prep/targets.lifted.bed \
    prep/targets.unmapped.bed
```

Подготовка итогового файла мишеней на GRCh38:

```bash
grep -E '^chr([1-9]|1[0-9]|2[0-2])[[:space:]]' \
    prep/targets.lifted.bed |
    LC_ALL=C sort -k1,1 -k2,2n |
    bedtools merge -i - \
    > inputs/reference/targets.hg38.bed
```

### 6.3. Пересечение мишеней с уверенными регионами GIAB

```bash
bedtools intersect \
    -a inputs/reference/targets.hg38.bed \
    -b inputs/Real/HG001_GRCh38_1_22_v4.2.1_benchmark.bed |
    LC_ALL=C sort -k1,1 -k2,2n |
    bedtools merge -i - \
    > inputs/reference/targets.giab.hg38.bed
```

В результате используются два BED-файла.

| Файл | Назначение |
|---|---|
| `targets.hg38.bed` | Оценка покрытия и поиск вариантов |
| `targets.giab.hg38.bed` | Сравнение вариантов с GIAB через hap.py |

В исходном запуске было получено 193 484 интервала мишеней
и 196 324 интервала после пересечения с GIAB.

### 6.4. Подготовка BAM Garvan

Для переноса готовых выравниваний используется LevioSAM2.

[Документация LevioSAM2](https://github.com/milkschen/leviosam2)

Сначала необходимо построить индекс chain-файла.
Последовательности целевой сборки в chain должны присутствовать
в используемом FASTA.

```bash
conda activate ngs_prep

python - <<'PY'
from pathlib import Path

contigs = {
    line.split()[0]
    for line in Path("inputs/reference/hg38.fa.fai").read_text().splitlines()
}

with open("prep/hg19ToHg38.over.chain") as source, \
     open("prep/hg19ToHg38.compatible.chain", "w") as out:
    keep = False
    for line in source:
        if line.startswith("chain "):
            keep = line.split()[7] in contigs
        if keep:
            out.write(line)
PY

leviosam2 index \
    -c prep/hg19ToHg38.compatible.chain \
    -F inputs/reference/hg38.fa.fai \
    -p prep/hg19ToHg38
```

Перенос и сортировка четырёх BAM:

```bash
mkdir -p prep/lifted

for bam in prep/project.NIST_*.bam; do
    name=$(basename "$bam" .bam)

    leviosam2 lift \
        -C prep/hg19ToHg38.clft \
        -a "$bam" \
        -p "prep/lifted/$name" \
        -O bam

    samtools sort -@ 12 \
        -o "prep/lifted/$name.sort.bam" \
        "prep/lifted/$name.bam"
done
```

Объединение дорожек и создание индекса:

```bash
GARVAN_BAM="inputs/garvan/Bam_separ/Garvan.hg38.sort.bam"

samtools merge -@ 12 \
    -o "$GARVAN_BAM" \
    prep/lifted/*.sort.bam

samtools index -@ 12 "$GARVAN_BAM"
```

Итоговые файлы:

```text
inputs/garvan/Bam_separ/
├── Garvan.hg38.sort.bam
└── Garvan.hg38.sort.bam.bai
```

Этот BAM используется только для сравнительной оценки качества
выравнивания.

Если подготовленный BAM Garvan на GRCh38 уже имеется,
повторять перенос координат не требуется.

## 7. Подготовка адаптеров Nextera

Для работы BBDuk необходим FASTA-файл с последовательностями
адаптеров. Он должен находиться в корневой директории проекта.

```bash
cat > nextera_adapters.fa <<'EOF'
>Nextera_R1
CTGTCTCTTATACACATCTCCGAGCCCACGAGAC
>Nextera_R2
CTGTCTCTTATACACATCTGACGCTGCCGACGA
EOF
```

## 8. Загрузка базы SnpEff

Для функциональной аннотации вариантов необходимо заранее
загрузить базу транскриптов, указанную в конфигурационном файле.

```bash
source ./Config_HG001.sh

mkdir -p "$SNPEFF_DATA"

conda run --no-capture-output -n "$ENV_SNPEFF" \
    snpEff download \
    -v \
    -dataDir "$SNPEFF_DATA" \
    "$SNPEFF_DB"
```

По умолчанию используется база:

```text
GRCh38.mane.1.2.ensembl
```

Ожидаемое расположение:

```text
inputs/snpeff/
└── GRCh38.mane.1.2.ensembl/
    └── snpEffectPredictor.bin
```

Загрузку необходимо выполнять на узле с доступом в интернет.
В основном скрипте автоматическая загрузка базы отключена.

## 9. Структура проекта перед запуском

После подготовки данных рабочая директория должна иметь
следующую структуру:

```text
HG001_Garvan/
├── Config_HG001.sh
├── pipeline_HG001.sh
├── nextera_adapters.fa
├── README.md
├── HG001_Garvan.html
│
├── envs/
│   └── *.yml
│
├── reports/
│   └── figures.py
│
├── tools/
│   └── gatk-4.4.0.0/
│
├── prep/
│   └── промежуточные файлы подготовки
│
└── inputs/
    ├── raw/
    │   └── 8 исходных FASTQ.gz
    │
    ├── garvan/
    │   ├── Trimmed/
    │   │   └── 8 обработанных FASTQ.gz
    │   └── Bam_separ/
    │       ├── Garvan.hg38.sort.bam
    │       └── Garvan.hg38.sort.bam.bai
    │
    ├── reference/
    │   ├── hg38.fa
    │   ├── hg38.fa.fai
    │   ├── targets.hg38.bed
    │   ├── targets.giab.hg38.bed
    │   ├── dbsnp138.primary.vcf.gz
    │   ├── dbsnp138.primary.vcf.gz.tbi
    │   ├── mills.primary.vcf.gz
    │   └── mills.primary.vcf.gz.tbi
    │
    ├── Real/
    │   ├── HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
    │   ├── HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi
    │   └── HG001_GRCh38_1_22_v4.2.1_benchmark.bed
    │
    └── snpeff/
        └── GRCh38.mane.1.2.ensembl/
            └── snpEffectPredictor.bin
```

## 10. Настройка конфигурационного файла

Все основные параметры обработки вынесены в `Config_HG001.sh`.

Перед
