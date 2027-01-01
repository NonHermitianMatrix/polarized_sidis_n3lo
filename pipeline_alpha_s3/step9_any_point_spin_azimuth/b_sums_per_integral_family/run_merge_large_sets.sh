#!/bin/bash
# run_merge_large_sets.sh: Runs the next script.
# run_merge_large_sets.sh (cut at writing) = y86_fm.sh <ch> <spin> <NT> [finish] (2026-12-24): array task a = merge task a of NT of merge_large_sets.wls; with "finish": the closing step.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; mkdir -p logs_x01/y86
if [ "$4" = finish ]; then WolframKernel -noprompt -script merge_large_sets.wls $1 $2 finish $3 > logs_x01/y86/$1_$2_finish.log 2>&1
else WolframKernel -noprompt -script merge_large_sets.wls $1 $2 $SLURM_ARRAY_TASK_ID $3 > logs_x01/y86/$1_$2_m$SLURM_ARRAY_TASK_ID.log 2>&1; fi
