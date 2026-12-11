#!/bin/bash

#SBATCH --partition=componc_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=5
#SBATCH --mem=50G
#SBATCH --time=12:00:00

module load singularity/3.7.1

sample=$(awk NR==$SLURM_ARRAY_TASK_ID sample_list)

singularity exec --no-home --bind /data1/greenbab /data1/greenbab/software/images/rnaseq-sasha/rnaseq-devel.sif run_mapping.sh $sample
