#!/bin/bash

. ./config.sh

while read sample
do
  for DB in $REF_LIST
  do
    checkpoint="mapping/${sample}/${DB}/mapping.noerror"
    [ -f "$checkpoint" ] || echo "mapping for $sample/$DB failed"
  done
done < sample_list
