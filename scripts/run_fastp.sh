#!/bin/bash

set -euo pipefail

BN="$1"
NT="$2"

if [ -e "${BN}_R2.fq" ]
then
  fastp --in1 "${BN}_R1.fq" --in2 "${BN}_R2.fq" --out1 "${BN}_pp_R1.fq" \
    --out2 "${BN}_pp_R2.fq" --json ../mapping/${BN}/fastp.json --html \
    ../mapping/${BN}/fastp.html --thread "$NT"
  mv "${BN}_pp_R1.fq" "${BN}_R1.fq"
  mv "${BN}_pp_R2.fq" "${BN}_R2.fq"
else
  fastp --in1 "${BN}_R1.fq" --out1 "${BN}_pp_R1.fq" --thread "$NT" \
    --json ../mapping/${BN}/fastp.json --html ../mapping/${BN}/fastp.html
  mv "${BN}_pp_R1.fq" "${BN}_R1.fq"
fi
