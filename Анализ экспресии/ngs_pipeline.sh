#!/bin/bash
set -euo pipefail

THREADS=4

RAW="raw"
TRIM="trimmed"
KALLISTO="kallisto"
INDEX_DIR="index"
LOGS="logs"

INDEX="$INDEX_DIR/transcripts.idx"

if [ $# -lt 2 ]; then
    echo "Usage: bash ngs_pipeline_v4.sh samples.tsv transcriptome.fa"
    exit 1
fi

SAMPLES=$1
TRANSCRIPTOME=$2

mkdir -p $RAW $TRIM $KALLISTO $INDEX_DIR $LOGS

PIPELINE_START=$(date +%s)

#################################
# INDEX
#################################

if [ ! -f "$INDEX" ]; then
    echo "[INFO] Building kallisto index..."
    kallisto index -i $INDEX "$TRANSCRIPTOME"
fi

#################################
# LOOP
#################################

while read SAMPLE; do

    echo "=============================="
    echo "[INFO] Processing: $SAMPLE"
    echo "=============================="

    SAMPLE_START=$(date +%s)

    #################################
    # RESUME
    #################################

    if [ -f "$KALLISTO/$SAMPLE/abundance.tsv" ]; then
        echo "[SKIP] Already processed: $SAMPLE"
        continue
    fi

    #################################
    # DOWNLOAD
    #################################

    fasterq-dump "$SAMPLE" \
        -O $RAW \
        --split-files \
        --threads $THREADS \
        > $LOGS/${SAMPLE}_download.log 2>&1

    #################################
    # DETECT TYPE
    #################################

    R1="$RAW/${SAMPLE}_1.fastq"
    R2="$RAW/${SAMPLE}_2.fastq"
    SINGLE="$RAW/${SAMPLE}.fastq"

    if [ -f "$R1" ] && [ -f "$R2" ]; then
        TYPE="PE"
    elif [ -f "$SINGLE" ]; then
        TYPE="SE"
    else
        echo "[ERROR] No FASTQ files"
        continue
    fi

    #################################
    # FASTP (с отчётами!)
    #################################

    mkdir -p $TRIM/$SAMPLE

    if [ "$TYPE" == "PE" ]; then

        fastp \
            -i $R1 \
            -I $R2 \
            -o $TRIM/$SAMPLE/${SAMPLE}_R1.fastq.gz \
            -O $TRIM/$SAMPLE/${SAMPLE}_R2.fastq.gz \
            --thread $THREADS \
            --detect_adapter_for_pe \
            --html $KALLISTO/$SAMPLE.fastp.html \
            --json $KALLISTO/$SAMPLE.fastp.json \
            > $LOGS/${SAMPLE}_fastp.log 2>&1

    else

        fastp \
            -i $SINGLE \
            -o $TRIM/$SAMPLE/${SAMPLE}.fastq.gz \
            --thread $THREADS \
            --html $KALLISTO/$SAMPLE.fastp.html \
            --json $KALLISTO/$SAMPLE.fastp.json \
            > $LOGS/${SAMPLE}_fastp.log 2>&1

    fi

    #################################
    # KALLISTO
    #################################

    mkdir -p $KALLISTO/$SAMPLE

    if [ "$TYPE" == "PE" ]; then

        kallisto quant \
            -i $INDEX \
            -o $KALLISTO/$SAMPLE \
            -t $THREADS \
            $TRIM/$SAMPLE/${SAMPLE}_R1.fastq.gz \
            $TRIM/$SAMPLE/${SAMPLE}_R2.fastq.gz \
            > $LOGS/${SAMPLE}_kallisto.log 2>&1

    else

        kallisto quant \
            -i $INDEX \
            -o $KALLISTO/$SAMPLE \
            -t $THREADS \
            --single -l 200 -s 20 \
            $TRIM/$SAMPLE/${SAMPLE}.fastq.gz \
            > $LOGS/${SAMPLE}_kallisto.log 2>&1

    fi

    #################################
    # CLEANUP (оставляем только отчёты)
    #################################

    echo "[INFO] Cleaning..."

    rm -rf $RAW/${SAMPLE}*
    rm -rf $TRIM/$SAMPLE

    #################################
    # TIME
    #################################

    SAMPLE_END=$(date +%s)
    ELAPSED=$((SAMPLE_END - SAMPLE_START))

    echo "[TIME] $SAMPLE took ${ELAPSED} sec" | tee -a $LOGS/timing.log

    echo "[DONE] $SAMPLE"

done < "$SAMPLES"

#################################
# TOTAL TIME
#################################

PIPELINE_END=$(date +%s)
TOTAL=$((PIPELINE_END - PIPELINE_START))

echo "=============================="
echo "[TOTAL TIME] ${TOTAL} sec"
echo "==============================" | tee -a $LOGS/timing.log 