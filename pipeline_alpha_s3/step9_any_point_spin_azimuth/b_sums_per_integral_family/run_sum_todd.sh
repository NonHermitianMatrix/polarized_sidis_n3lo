#!/bin/bash
# run_sum_todd.sh: Runs the next script.
# run_sum_todd.sh <ch> <spin> <out name> <nw> (2026-12-23): part worker of sum_todd.wls (array task id = part number)
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; export TODD_OUT=$3
WolframKernel -noprompt -script sum_todd.wls $1 $2 $SLURM_ARRAY_TASK_ID $4 > logs_x01/y50_$1_$3_p$SLURM_ARRAY_TASK_ID.log 2>&1
