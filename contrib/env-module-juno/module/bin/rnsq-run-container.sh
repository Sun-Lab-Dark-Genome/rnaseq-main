#!/bin/bash

# load singularity module if not loaded
module list 2>&1 | grep singularity >/dev/null || module load singularity/3.7.1

singularity run --no-home -B /juno/work/greenbaum/,/juno/work/greenbaum/:/work/greenbaum /juno/work/greenbaum/software/images/rnaseq-sasha/rnaseq-devel.sif

