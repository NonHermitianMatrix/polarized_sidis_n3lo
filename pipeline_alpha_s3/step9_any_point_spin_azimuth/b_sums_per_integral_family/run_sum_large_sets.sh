#!/bin/bash
# run_sum_large_sets.sh: Runs the next script.
# run_sum_large_sets.sh <ch> <spin> <nw> (2026-12-24): part worker of sum_large_sets.wls (array task id = part number); log as run_sum_linear_gluon_helicity.sh
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
WolframKernel -noprompt -script sum_large_sets.wls $1 $2 $SLURM_ARRAY_TASK_ID $3 > logs_x01/y48b_$1_$2${FS_TAG}_p$SLURM_ARRAY_TASK_ID.log 2>&1
