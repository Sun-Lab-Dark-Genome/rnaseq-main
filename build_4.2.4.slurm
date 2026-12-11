#!/bin/bash
#SBATCH --job-name=rnaseq424
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=build_4.2.4.%j.out
#SBATCH --error=build_4.2.4.%j.err

set -euo pipefail

module load apptainer/1.4.1

cd /scratch/ssun41_lab/shared/software/rnaseq-stable/build_4.2.4

OUT=/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.4.sif

rm -f "$OUT"

apptainer build \
    "$OUT" \
    rnaseq-4.2.4.def
