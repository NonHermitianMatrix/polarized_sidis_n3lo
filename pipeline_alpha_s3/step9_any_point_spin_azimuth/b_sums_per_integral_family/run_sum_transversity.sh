#!/bin/bash
# run_sum_transversity.sh: Runs the next script.
# run_sum_transversity.sh <ch> <spin> part <nw> | <ch> <spin> merge <nw> <ng>: array task id = part or group number of sum_transversity.wls
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
WolframKernel -noprompt -script sum_transversity.wls $1 $2 $3 $SLURM_ARRAY_TASK_ID $4 $5 > logs_x01/y12_$1_$2_$3_$SLURM_ARRAY_TASK_ID.log 2>&1
