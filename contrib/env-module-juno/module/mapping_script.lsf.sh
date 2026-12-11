#!/bin/bash
#BSUB -R "rusage[mem=10]"
#BSUB -n 5

cd $LS_SUBCWD
module load singularity/3.7.1

sample=$(awk NR==$LSB_JOBINDEX sample_list)
singularity exec --no-home --bind /juno/work/greenbaum,/juno/work/greenbaum:/work/greenbaum /juno/work/greenbaum/software/images/rnaseq-sasha/rnaseq-devel.sif run_mapping.sh $sample

