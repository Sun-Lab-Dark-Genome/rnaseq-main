#!/bin/bash

dn=$(realpath $(dirname $0)/..)

if [ ! -e ${dn}/mapping_script.lsf.sh ]
then
  echo "mapping script not found, exiting"
  exit 1
else
  echo "==== mapping script found ===="
  cat ${dn}/mapping_script.lsf.sh
  echo "==== end mapping script ===="
  echo
fi

N=$(cat sample_list | awk 'NF' | wc -l | awk '{print $1}')
echo -e "$N sample(s) found, array job for mapping will be submitted"
echo "press ENTER to submit the job, ^C to cancel"
read

job_info=$(bsub "$@" -J "mapping[1-${N}]" < ${dn}/mapping_script.lsf.sh)
echo "$job_info"

job_id=$(echo "$job_info" | awk '{print $2}' | sed 's/[><]//g')
echo "$job_id submitted on $(date +'%F at %T')" >> LSF_submission_log.txt

