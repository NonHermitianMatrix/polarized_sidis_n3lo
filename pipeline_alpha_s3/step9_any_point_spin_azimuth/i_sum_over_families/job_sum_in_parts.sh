#!/bin/bash
# job_sum_in_parts.sh: One job of these sums.
# job_sum_in_parts.sh <part|final> <NT> <parts dir> <Y25_SET or -> <script.wls> <args..> (2026-12-24): worker of run_sum_polarized.sh
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
export Y90_MODE=$1 Y90_NT=$2 Y90_DIR=$3 Y90_A=$SLURM_ARRAY_TASK_ID; [ "$4" = - ] || export Y25_SET=$4; W=$5; shift 5; mkdir -p $Y90_DIR
if [ $Y90_MODE = part ]; then WolframKernel -noprompt -script $W "$@" > $Y90_DIR/part_$Y90_A.log 2>&1; else WolframKernel -noprompt -script $W "$@"; fi
