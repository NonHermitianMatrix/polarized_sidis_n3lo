#!/bin/bash
# run_sum_linear_gluon_helicity.sh: Runs the next script.
# run_sum_linear_gluon_helicity.sh <ch> <spin> <nw> (2026-12-23): part worker of sum_linear_gluon_helicity.wls (array task id = part number)
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
WolframKernel -noprompt -script sum_linear_gluon_helicity.wls $1 $2 $SLURM_ARRAY_TASK_ID $3 > logs_x01/y48b_$1_$2${FS_TAG}_p$SLURM_ARRAY_TASK_ID.log 2>&1
