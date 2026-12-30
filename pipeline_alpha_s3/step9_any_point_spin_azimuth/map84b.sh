#!/bin/bash
# map84b.sh <rawdir> <n> <K> (2026-12-23): x84b on the diagrams i, i+K, i+2K, .. of 1..n (i = array task id); finished diagrams are skipped.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
WolframKernel -noprompt -script x84b_pfmap.wls $1 1 $2 $3 $SLURM_ARRAY_TASK_ID > logs_x01/x84b_$1_$SLURM_ARRAY_TASK_ID.log 2>&1
