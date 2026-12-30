#!/bin/bash
# y90_job.sh <part|final> <NT> <parts dir> <Y25_SET or -> <script.wls> <args..> (2026-12-24): worker of y90_asm.sh
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
export Y90_MODE=$1 Y90_NT=$2 Y90_DIR=$3 Y90_A=$SLURM_ARRAY_TASK_ID; [ "$4" = - ] || export Y25_SET=$4; W=$5; shift 5; mkdir -p $Y90_DIR
if [ $Y90_MODE = part ]; then WolframKernel -noprompt -script $W "$@" > $Y90_DIR/part_$Y90_A.log 2>&1; else WolframKernel -noprompt -script $W "$@"; fi
