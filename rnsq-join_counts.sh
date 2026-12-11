#!/bin/bash

set -euo pipefail

# Set a valid temporary directory for sort/mktemp and downstream tools.
# Prefer node-local scratch during a Slurm job; otherwise use project-local storage.
if [[ -n "${SLURM_JOB_ID:-}" && -d /local_scratch && -w /local_scratch ]]; then
  TMPDIR="/local_scratch/${SLURM_JOB_ID}"
  mkdir -p "$TMPDIR"
else
  TMPDIR="$PWD/.rnaseq_tmp"
  mkdir -p "$TMPDIR"
fi

export TMPDIR
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

echo "INFO: temporary directory: $TMPDIR"

ipath=$(get_installation_path.sh $0)

mkdir -p CT

. ./config.sh
[ -n "${RUN_SQUIRE-}" ] || RUN_SQUIRE=0
export RUN_SQUIRE
export INDEX_ROOT

Rscript $ipath/share/rnaseq/join_counts.R $REF_LIST || { echo "cannot combine counts for samples, exiting"; exit 1; }

tf=$(mktemp ./annot.XXXXXX)

if [ ! -e annot.tsv ]
then 
  true > $tf
  for x in $REF_LIST
  do
    cat $INDEX_ROOT/$x/annot.tsv >> $tf || true
  done
  grep "^gene.id" $tf | sort -u > annot.tsv
  grep -v "^gene.id" $tf | sort -u >> annot.tsv
  sed -i -e 's/[)(]/_/g' annot.tsv
else 
  echo "annot.tsv exists, not overwriting"
fi

if [ ! -e annot_exon.tsv ]
then
  true > $tf
  for x in $REF_LIST
  do
    cat $INDEX_ROOT/$x/annot_exon.tsv >> $tf 2>/dev/null || true
  done
  if [ -s "$tf" ]
  then
    grep "^exon.id" $tf | sort -u > annot_exon.tsv
    grep -v "^exon.id" $tf | sort -u >> annot_exon.tsv
  fi
else
  echo "annot_exon.tsv exists, not overwriting"
fi

rm $tf

Rscript $ipath/share/rnaseq/join_counts_bydb.R $REF_LIST

# merge non-uppercase counts into uppercase 
# if the latter exist
Rscript $ipath/share/rnaseq/merge_lc_counts.R CT/counts.tsv
Rscript $ipath/share/rnaseq/merge_lc_counts.R CT/counts_pri.tsv

# Assemble various QC statistics
DB=$(echo $REF_LIST | awk '{print $1}')
grep -i 'number of input reads'  mapping/*/${DB}/Log.final.out | \
  sed -e 's|/|\t|g' | awk '{print $2 "\t" $NF/1e6}' > nr_total.tsv
grep -i 'uniquely mapped reads'  mapping/*/${DB}/Log.final.out | grep '%' | \
  sed -e 's|/|\t|g' | awk '{print $2 "\t" $NF}' > nr_um.tsv

Rscript $ipath/share/rnaseq/qc.R
rm nr_total.tsv nr_um.tsv

if compgen -G "mapping/*/strand" > /dev/null; then
  num_det_strands=$(cat mapping/*/strand | sort -u | wc -l)
  if [ "$num_det_strands" -eq 1 ]
  then
    det_strand=$(cat mapping/*/strand | sort -u)
    echo "INFO: strand autodetection was used, detection was consistent"
    echo "INFO: with strand detected as" "$det_strand"
    echo "INFO: you can set it in config.sh for the future runs"
  else
    echo "WARNING: strand autodetection was used, detection was NOT consistent"
    echo "WARNING: please check mapping/*/strand for details"
  fi
  echo
fi

echo "INFO: read numbers in the QC file are given in millions of reads"

# assessment of the library degeneracy
MAIN_DB=$(echo $REF_LIST | awk '{print $1}')

[ -e Rplots.pdf ] && rm Rplots.pdf
Rscript $ipath/share/rnaseq/dd_plot.R $MAIN_DB
[ -e Rplots.pdf ] && mv Rplots.pdf dd_plot.pdf

# neoantigen reads
DB=$(echo $REF_LIST | awk '{print $1}')
if [ -e "SNP_${DB}.txt" ]
then
  echo "Neoantigen analysis requested, summarizing the results"
  mkdir -p neoantigen_expression
  echo -e 'sample\tvariant_id\tchr\tpos\tref\talt\tgene\tgene.id\tref.all\talt.all\tother.all\tother.all.detail\tref.assigned\talt.assigned\tother.assigned\tother.assigned.detail' > neoantigen_expression/variant_reads.tsv
  for s in $(cat sample_list)
  do
    cat mapping/${s}/${DB}/variant_reads.tsv >> neoantigen_expression/variant_reads.tsv
  done
fi

echo "completed successfully"

