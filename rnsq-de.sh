#!/bin/bash

mkdir -p GO
rm GO/*

ipath=$(get_installation_path.sh $0)

. ./config.sh

ln -s "${ipath}/share/Ontologizer.jar" Ontologizer.jar
ln -s "${ipath}/share/go.obo" go.obo
MAIN_DB=$(echo $REF_LIST | awk '{print $1}')
ln -s "${ipath}/share/${MAIN_DB}.gaf" go.gaf

Rscript $ipath/share/rnaseq/run_de_analysis.R "$@"

[ -L Ontologizer.jar ] && rm Ontologizer.jar
[ -L go.obo ] && rm go.obo
[ -L go.gaf ] && rm go.gaf
rm popset.txt GO/*

#[ "$SKIP_SPLICING" -eq 1 ] || Rscript $ipath/run_dexseq.R
# TODO: merge into the same script as differential expression

[ -n "$1" ] && [ -L targets.tsv ] && rm targets.tsv
