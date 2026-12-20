#!/bin/bash
# famred over a family list: run_family_reduction_array.sh <list>  (array task id = line number); slice via RAT_SET, RAT_SUF in the environment
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1)
cd /u/scratch/r/rushil/detector_test/nnlo
bash run_family_reduction_stages.sh famred $F > logs_x01/famred_$F.log 2>&1
