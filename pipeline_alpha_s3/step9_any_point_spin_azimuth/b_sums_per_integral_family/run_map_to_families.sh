#!/bin/bash
# run_map_to_families.sh: Runs the next script for all diagrams of one set.
# run_map_to_families.sh <rawdir> <n> <K> [rev] (2026-12-24): map_to_families.wls on the diagrams i, i+K, .. of 1..n (i = array task id), with rev from the
# end of that list; finished diagrams are skipped (markers of x84c/x84e), text files of x84/x84b are converted.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
WolframKernel -noprompt -script map_to_families.wls $1 1 $2 $3 $SLURM_ARRAY_TASK_ID $4 > logs_x01/x84e_$1_$3_${SLURM_ARRAY_TASK_ID}$4.log 2>&1
