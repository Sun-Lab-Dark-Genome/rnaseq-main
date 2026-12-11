#!/bin/bash

# make input files in FX directory from the BAM/SAM file
# argument: sample name (as in the 2nd column in bam_list)

set -euo pipefail

mkdir -p FX
mkdir -p debug

NT=5

BN="$1"

exec 1>>debug/${BN}.out
exec 2>>debug/${BN}.err

# identify the BAM file name
bam_file=$(cat bam_list | awk -v BN="$BN" '$2==BN{print $1}')

# detect if the reads are SE/PE
flag=$(samtools view $bam_file | head -1 | awk '{print $2}') || true
PAIRED_END=$((flag%2))

# revert to fastq
if [ $PAIRED_END -eq 1 ]
then
  samtools sort -u -n -@ "$NT" -T "./${BN}" "$bam_file" | samtools fastq \
    -0 /dev/null -s /dev/null -1 "FX/${BN}_R1.fq" -2 "FX/${BN}_R2.fq"
elif [ $PAIRED_END -eq 0 ]
then
  samtools sort -u -n -@ "$NT" -T "./${BN}" "$bam_file" | samtools fastq \
    > "FX/${BN}_R1.fq"
else
  exit 1
fi

