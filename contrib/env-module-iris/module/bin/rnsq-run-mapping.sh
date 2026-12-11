#!/bin/bash

dn=$(realpath $(dirname $0)/..)

if [ ! -e ${dn}/mapping_script.slurm ]
then
  echo "mapping script not found, exiting"
  exit 1
else
  echo "==== mapping script found ===="
  cat ${dn}/mapping_script.slurm
  echo "==== end mapping script ===="
  echo
fi

N=$(cat sample_list | awk 'NF' | wc -l | awk '{print $1}')
echo -e "$N sample(s) found, array job for mapping will be submitted"
echo "press ENTER to submit the job, ^C to cancel"
echo "additional argument given to this command are passed to sbatch"
read

sbatch --array=1-${N}:1 "$@" ${dn}/mapping_script.slurm

