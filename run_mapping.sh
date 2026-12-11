#!/bin/bash

set -euo pipefail

ipath=$(get_installation_path.sh $0)

NT=${SLURM_CPUS_PER_TASK:-5} # number of threads

mkdir -p FX
mkdir -p aux
mkdir -p mapping
mkdir -p debug

BN="$1"
rm -fr "mapping/${BN}" 2>/dev/null || true
mkdir -p "mapping/${BN}"

exec 1>debug/${BN}.out
exec 2>debug/${BN}.err
exec 3>>debug/${BN}.log

function log {
  msg="$@"
  echo "($(date +'%F %T')) INFO: ${msg}"
}

echo === $(date +%D:%T) === >&3

. ./config.sh
[ -n "${STRAND-}" ] || STRAND=""
[ -n "${KEEP_READ_ASSIGNMENT-}" ] || KEEP_READ_ASSIGNMENT=0
[ -n "${KEEP_SAM-}" ] || KEEP_SAM=0
[ -n "${KEEP_ASSIGNED_SAM-}" ] || KEEP_ASSIGNED_SAM=0
[ -n "${RUN_SQUIRE-}" ] || RUN_SQUIRE=0

# extract and merge the relevant files
if [ -f bam_list ]
then
  log "Found bam_list, reverting to FASTQ" >&3
  if ! bash $ipath/share/rnaseq/mkfq-from-bam.sh "$BN"
  then
    log "Cannot revert BAM to FASTQ, exiting" >&3
    exit 1
  fi
else
  if ! bash $ipath/share/rnaseq/mkfx-from-raw.sh "$BN"
  then
    log "No FAST(Q/A) data found, exiting" >&3
    exit 1
  fi
fi

READ_LENGTH=$(python3 $ipath/share/rnaseq/detect_read_length.py FX/${BN}_R?.f?)
log "read length detected: $READ_LENGTH" >&3

# quality filtering
if [ -z "${SKIP_QC-}" ]
then
  cd FX
  if [ -e "${BN}_R1.fa" ]
  then
    log "QC step not implemented for FA input, skipping it" >&3
  else
    log "trimming using fastp" >&3
    bash $ipath/share/rnaseq/run_fastp.sh "$BN" "$NT"
  fi
  cd ..
else
  log "SKIP_QC set, skipping QC/trimming" >&3
fi

# prepare to start mapping
[ "$KEEP_SAM" -eq 1 ] && mkdir -p "${OUT_ROOT}/ALN"
[ "$KEEP_ASSIGNED_SAM" -eq 1 ] && mkdir -p "${OUT_ROOT}/ALN"

PE=0
[ -e "FX/${BN}_R2."f? ] && PE=1

cd "mapping/${BN}"

# === auxiliary functions for mapping ===
function run_squire {
  # input neededi for SQuIRE:
  # map_folder: bam, bai, log (renamed Log.final.out from STAR)
  # fetch_folder: gtf
  # clean_folder: BED and _copies.txt
  log "running SQuIRE" >&3
  WDIR=$(pwd)
  mkdir -p ../squire/bam
  cp Log.final.out ../squire/bam/aln.log
  samtools sort -@ $NT -o ../squire/bam/aln.bam aligned.bam
  samtools index -@ $NT ../squire/bam/aln.bam
  cd ../squire
  SQUIRE_STRAND=0
  if [ $STRAND -gt 0 ]
  then
    # According to the SQuIRE documentation and review in IGV,
    # SQuIRE defines strand=1 when R1 is anti-sense of mRNA,
    # strand=2 when R1 is the same strand as mRNA.
    # This is opposite of featureCounts -> here we complement the strand
    SQUIRE_STRAND=$(echo $STRAND | awk '{print 3-$1}')
  fi
  squire.sh Count -c "${INDEX_ROOT}/${DB}/squire" \
    -f "${INDEX_ROOT}/${DB}/squire_fetch" \
    -m bam -r "$READ_LENGTH" -p "$NT" -s "$SQUIRE_STRAND" \
    -o . -v 2>squire.log
  rm -fr bam/
  pigz -p $NT *.txt aln.gtf
  touch squire.noerror
  cd "$WDIR"
}

function run_star {
  log "mapping with STAR, database: $DB" >&3

  EXT="fq"
  ls "../../../FX/${BN}_R1."f? | grep ".fa$" >/dev/null && EXT="fa"
  
  FQ1=$(realpath "../../../FX/${BN}_R1.$EXT")
  FQ2=$(realpath "../../../FX/${BN}_R2.$EXT")
  
  STAR_ARGS="--runThreadN $NT --genomeLoad NoSharedMemory --winAnchorMultimapNmax 100"
  STAR_ARGS="$STAR_ARGS --outMultimapperOrder Random --outSAMtype BAM Unsorted"
  if echo "$DB" | grep -i "^REP" >/dev/null
  then
    # disable splicing for the consensus database
    STAR_ARGS="$STAR_ARGS --alignSJDBoverhangMin 999"
  else
    # otherwise do 2-pass mapping
    STAR_ARGS="$STAR_ARGS --twopassMode Basic"
  fi
  if [ "$RUN_SQUIRE" -eq 1 ] && [ -e "${INDEX_ROOT}/${DB}/squire" ]
  then
    STAR_ARGS="$STAR_ARGS --outFilterMultimapNmax 100"
    STAR_ARGS="$STAR_ARGS --outSAMattributes All --outSAMstrandField intronMotif"
    STAR_ARGS="$STAR_ARGS --outSAMattrIHstart 0"
    if [ "$PE" -eq 1 ]
    then
      STAR_ARGS="$STAR_ARGS --alignEndsType EndToEnd --alignEndsProtrude 100 DiscordantPair"
      STAR_ARGS="$STAR_ARGS --chimSegmentMin $READ_LENGTH"
      STAR_ARGS="$STAR_ARGS --outFilterScoreMinOverLread 0.4 --outFilterMatchNminOverLread 0.4"
    fi
  else
    STAR_ARGS="$STAR_ARGS --outSAMmultNmax 1"
  fi
  
  if [ "$PE" -eq 1 ]
  # add the default --outFileNamePrefix ./ option to STAR as SQuIRE looks
  # for input file names between --readFilesIn and this option to determine
  # if the data are PE
  then
  STAR --genomeDir "${INDEX_ROOT}/${DB}/STAR" --readFilesIn \
    "$FQ1" "$FQ2" --outFileNamePrefix ./ ${STAR_ARGS} \
    --outSAMunmapped Within KeepPairs 1>&3
  else
  STAR --genomeDir "${INDEX_ROOT}/${DB}/STAR" --readFilesIn \
    "$FQ1" --outFileNamePrefix ./ ${STAR_ARGS} 1>&3
  fi

  mv Aligned.out.bam aligned.bam
  rm SJ.out.tab
  rm -r _STARgenome _STARpass1 2>/dev/null || true
  log  "STAR completed" >&3
}

function check_duplication {
  log "doing deduplicatoin of select reads with picard" >&3
  samtools view -hF 256 -L "${INDEX_ROOT}/${DB}/dd.bed" aligned.bam | \
  samtools sort -o subset.bam -@ $NT -
  java -Dpicard.useLegacyParser=false -Xmx32G -jar "$ipath/share/picard.jar" \
    MarkDuplicates -I subset.bam -O rd.bam -M metric.txt --REMOVE_DUPLICATES \
    true 2>>picard.log
  featureCounts -a "${INDEX_ROOT}/${DB}/genes.gtf" $PE_DD_ARGS -T $NT \
    -o ct_dd.txt subset.bam rd.bam 2>>fc.log
  rm subset.bam rd.bam
  pigz -p $NT ct_dd.txt
}

function neoantigen_expression {
  log "profiling reads for neoantigens" >&3
  cat aligned.bam.featureCounts | awk '$2 == "Assigned" {print $1 "\t" $4}' \
    > atable.txt
  Rscript $ipath/share/rnaseq/pp_snp_tsv.R "$snp_file" $BN \
    "${INDEX_ROOT}/${DB}/annot.tsv" | python3 $ipath/share/rnaseq/pp_snp.py \
    > SNP.tsv
  cat SNP.tsv | awk '{print $3 "\t" $4-1 "\t" $4 "\t" $2}' | \
    sort -k 1,1 -k 2,2n > SNP.bed
  samtools view -h -L SNP.bed aligned.bam | samtools sort -@ $NT -o SNP.bam
  samtools index SNP.bam
  python3 $ipath/share/rnaseq/neoantigen_pileup.py $MIN_BASEQ_NA \
    > variant_reads.tsv
  rm atable.txt
}

function dsdna_qc {
  log "running QC steps for DNA contamination" >&3
  if [ $STRAND -gt 0 ]
  then
    # assigned reads with multioverlapping allowed
    featureCounts -a "${INDEX_ROOT}/${DB}/genes.gtf" -o ct.tsv -R CORE -O\
      -T $NT -s $STRAND $PE_ARGS aligned.bam 2>>fc.log
    rm ct.tsv ct.tsv.summary
    cat aligned.bam.featureCounts | awk '$2 == "Assigned" {print $1}' > \
      assigned_multioverlap.txt
    rm aligned.bam.featureCounts
    # counts on the opposite strand, only if STRAND != 0
    OPPOSITE_STRAND=$(echo $STRAND | awk '{print 3-$1}')
    samtools view -hF 256 aligned.bam | python3 $ipath/share/rnaseq/filter_sam.py \
      -n assigned_multioverlap.txt > unassigned.sam
    featureCounts -a "${INDEX_ROOT}/${DB}/genes.gtf" -o ct.tsv \
      -T $NT -s $OPPOSITE_STRAND $PE_ARGS unassigned.sam 2>>fc.log
    cat ct.tsv | awk 'NR>2{print $1 "\t" $NF}' > counts_unassigned_rev.tsv
    gzip counts_unassigned_rev.tsv
    rm ct.tsv ct.tsv.summary assigned_multioverlap.txt
    # exon-intron counts on both strands
    featureCounts -a "${INDEX_ROOT}/${DB}/exon-intron.saf" -F SAF \
      --minOverlap 20 -o ct.tsv -T $NT -s $STRAND $PE_ARGS aligned.bam 2>>fc.log
    cat ct.tsv | awk 'NR>2{print $1 "\t" $NF}' > counts_jct_fwd.tsv
    gzip counts_jct_fwd.tsv
    featureCounts -a "${INDEX_ROOT}/${DB}/exon-intron.saf" -F SAF \
      --minOverlap 20 -o ct.tsv -T $NT -s $OPPOSITE_STRAND $PE_ARGS unassigned.sam 2>>fc.log
    rm unassigned.sam
    cat ct.tsv | awk 'NR>2{print $1 "\t" $NF}' > counts_jct_rev.tsv
    gzip counts_jct_rev.tsv
    rm ct.tsv ct.tsv.summary
  else
    # exon-intron counts, strand agnostic
    featureCounts -a "${INDEX_ROOT}/${DB}/exon-intron.saf" -F SAF \
      --minOverlap 20 -o ct.tsv -T $NT -s 0 $PE_ARGS aligned.bam 2>>fc.log
    cat ct.tsv | awk 'NR>2{print $1 "\t" $NF}' > counts_jct.tsv
    gzip counts_jct.tsv
    rm ct.tsv ct.tsv.summary
  fi
}

function process_db {
  # extra arguments for PE
  PE_ARGS=""
  PE_DD_ARGS=""
  if [ "$PE" -eq 1 ]
  then
      PE_DD_ARGS="-p"
      PE_ARGS="${PE_ARGS} -p --countReadPairs"
  fi

  mkdir -p "${DB}"
  cd "${DB}"
  rm -f * 2>/dev/null || true
  
  run_star
  
  if [ -z "$STRAND" ]
  then 
    if [ ! -e ../strand ]
    then
      Rscript $ipath/share/rnaseq/autodetect_strand.R $PE_ARGS -o ../strand \
        -a "${INDEX_ROOT}/${DB}/annot.tsv" -g "${INDEX_ROOT}/${DB}/genes.gtf" \
        -n $NT -s aligned.bam
      log "strand autodetected as $(cat ../strand)" >&3
    fi
    STRAND=$(cat ../strand)
  fi
  echo "$DB" | grep -i "^REP" >/dev/null && ST=0 || ST="$STRAND"

  # check for read duplication
  if [ -e "${INDEX_ROOT}/${DB}/dd.bed" ] && [ -e "$ipath/share/picard.jar" ]
  then
    check_duplication
  fi
  
  # gene level counts
  log "counting the reads" >&3
  featureCounts -a "${INDEX_ROOT}/${DB}/genes.gtf" -o ct.tsv -R CORE\
    -T $NT -s $ST $PE_ARGS aligned.bam 2>>fc.log
  cat ct.tsv | awk 'NR>2{print $1 "\t" $NF}' > counts.tsv
  gzip counts.tsv
  rm ct.tsv
  mv ct.tsv.summary counts.log
  
  featureCounts -a "${INDEX_ROOT}/${DB}/genes.gtf" -o ct.tsv \
    -T $NT -s $ST --primary $PE_ARGS aligned.bam 2>>fc.log
  cat ct.tsv | awk 'NR>2{print $1 "\t" $NF}' > counts_pri.tsv
  gzip counts_pri.tsv
  rm ct.tsv
  mv ct.tsv.summary counts_pri.log
  
  cat aligned.bam.featureCounts | awk '$2 == "Assigned" {print $1}' > assigned.txt
  if [ "$KEEP_READ_ASSIGNMENT" -eq 1 ]
  then
    cat aligned.bam.featureCounts | awk '$2 == "Assigned" {print $1 "\t" $4}' > assignment_log.tsv
  fi
  
  # neoantigen expression -- if requested
  snp_file=$(realpath "../../../SNP_${DB}.txt")
  if [ -f "$snp_file" ] || [ -L "$snp_file" ]
  then
    neoantigen_expression
  fi
  rm aligned.bam.featureCounts
  
  if [ "$KEEP_ASSIGNED_SAM" -eq 1 ]
  then
    samtools view -h aligned.bam | python3 $ipath/share/rnaseq/filter_sam.py \
      assigned.txt | samtools view -@ $NT -o "${BN}_${DB}_assigned.bam" -
    mv "${BN}_${DB}_assigned.bam" "${OUT_ROOT}/ALN"
  fi

  # QC for dsDNA contamination
  if [ -e "${INDEX_ROOT}/${DB}/exon-intron.saf" ]
  then
    dsdna_qc
  fi
  
  # exon level counts
  if [ -e "${INDEX_ROOT}/${DB}/annot_exon.tsv" ]
  then
    featureCounts -a "${INDEX_ROOT}/${DB}/genes.gtf" -o ct.tsv \
    -T $NT -s $ST -f -O -t exon -g exon_id $PE_ARGS aligned.bam \
    2>>fc.log
    cat ct.tsv | awk 'NR>2{print $1 "." $2 "." $3 "." $4 "\t" $7}' | \
      sort -u > counts_exon.tsv
    gzip counts_exon.tsv
    rm ct.tsv
    mv ct.tsv.summary counts_exon.log
  fi
  
  # repeat element counts
  if [ -e "${INDEX_ROOT}/${DB}/rm.saf" ]
  then
    featureCounts -a "${INDEX_ROOT}/${DB}/rm.saf" -F SAF \
      -o ct.tsv -R CORE -T $NT -s 0 $PE_ARGS aligned.bam 2>>fc.log
    cat ct.tsv | awk 'NR>2{print $1 "\t" $NF}' > counts_rm.tsv
    gzip counts_rm.tsv
    rm ct.tsv
    mv ct.tsv.summary counts_rm.log

    cat aligned.bam.featureCounts | awk '$2 == "Assigned" {print $1}' >> assigned_rm.txt
    cat assigned_rm.txt >> assigned.txt
    if [ "$KEEP_READ_ASSIGNMENT" -eq 1 ]
    then
      cat aligned.bam.featureCounts | awk '$2 == "Assigned" {print $1 "\t" $4}' >> assignment_log.tsv
    fi
    rm aligned.bam.featureCounts
  
    if [ "$KEEP_ASSIGNED_SAM" -eq 1 ]
    then
      samtools view -h aligned.bam | python3 $ipath/share/rnaseq/filter_sam.py \
        assigned_rm.txt | samtools view -@ $NT -o "${BN}_${DB}_assigned_rm.bam" -
      mv "${BN}_${DB}_assigned_rm.bam" "${OUT_ROOT}/ALN"
    fi
    rm assigned_rm.txt
  
    featureCounts -a "${INDEX_ROOT}/${DB}/rm.saf" -F SAF \
      -o ct.tsv -T $NT -s 0 $PE_ARGS --primary aligned.bam 2>>fc.log
    cat ct.tsv | awk 'NR>2{print $1 "\t" $NF}' > counts_pri_rm.tsv
    gzip counts_pri_rm.tsv
      rm ct.tsv
      mv ct.tsv.summary counts_pri_rm.log
  fi
  
  if [ "$KEEP_READ_ASSIGNMENT" -eq 1 ]
  then
    pigz -p $NT assignment_log.tsv
  fi

  if [ ! "$DB" = "$FDB" ]
  then
    log "subsetting reads to unassigned only" >&3
    python3 $ipath/share/rnaseq/subset_fx.py -a assigned.txt "$FQ1" > R1
    mv R1 "$FQ1"
    if [ "$PE" -eq 1 ]
    then
      python3 $ipath/share/rnaseq/subset_fx.py -a assigned.txt "$FQ2" > R2
      mv R2 "$FQ2"
    fi
  fi
  rm assigned.txt
  
  if [ "$KEEP_SAM" -eq 1 ]
  then
    cp aligned.bam "${OUT_ROOT}/ALN/${BN}_${DB}.bam"
  fi
  
  touch mapping.noerror

  if [ "$RUN_SQUIRE" -eq 1 ] && [ -e "${INDEX_ROOT}/${DB}/squire" ]
  then
    run_squire
  fi
  rm aligned.bam
  
  log "${DB}: mapping completed successfully" >&3

  cd ..
}

# === end of auxiliary functions ===

# mapping
FDB=$(echo $REF_LIST | awk '{print $NF}')
for DB in $REF_LIST
do
  log "starting mapping/assignment using $DB database" >&3
  process_db
done

# remove FASTQ files
cd ../../FX
rm "${BN}"_R?.f?

log "mapping pipeline completed successfully" >&3

