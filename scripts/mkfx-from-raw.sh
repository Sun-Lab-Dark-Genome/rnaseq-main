#!/bin/bash

# make input files in FX directory
# from raw in files raw_file_list
# argument: sample name (as in the 
#   3rd column in raw_file_list)

set -euo pipefail

mkdir -p FX
mkdir -p debug

BN="$1"

#exec 1>>debug/${BN}.out
#exec 2>>debug/${BN}.err

. ./config.sh

# extract the list of the relevant files for our sample
sl=$(mktemp sl.XXXXXX)

cat raw_file_list | grep -v "^#" | awk -v BN="${BN}" '$3==BN' > "$sl"

# check that the list is not empty, otherwise exit
[ ! -s "$sl" ] && rm "$sl" && exit 1

# find the proper extension: fa of fq
EXT=fq
cut -f1 "$sl" | grep -i "a$" >/dev/null && EXT=fa || true
cut -f1 "$sl" | grep -i "a.gz$" >/dev/null && EXT=fa || true

# check for PE files
PAIRED_END=1
cat "$sl" | awk '{print $2}' | grep "R2" >/dev/null || PAIRED_END=0

# cat/zcat files to make input in the FX directory
zcat -f $(cat "$sl" | awk '$2=="R1" {print $1}'| sort) > "FX/${BN}_R1.${EXT}"
if [ $PAIRED_END -eq 1 ]
then
    zcat -f $(cat "$sl" | awk '$2=="R2" {print $1}'| sort) > "FX/${BN}_R2.${EXT}"
fi

# remove temporary file
rm "$sl"

