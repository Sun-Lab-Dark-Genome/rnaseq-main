#!/bin/bash

# make input files in FX directory
# from QC'ed files
# argument: sample name (as in the 
#   3rd column in raw_file_list)

mkdir -p FX
mkdir -p debug

BN="$1"

exec 1>>debug/${BN}.out
exec 2>>debug/${BN}.err

. ./config.sh

[ -e "${DATA_ROOT}/QC/${BN}_R1".f?.gz ] || exit 1

cp "${DATA_ROOT}/QC/${BN}_R1".f?.gz FX
gunzip -f -- "FX/${BN}_R1".f?.gz

# second read file for PE reads
if [ -e "${DATA_ROOT}/QC/${BN}_R2".f?.gz ]
then
  cp "${DATA_ROOT}/QC/${BN}_R2".f?.gz FX
  gunzip -f -- "FX/${BN}_R2".f?.gz
fi

exit 0

