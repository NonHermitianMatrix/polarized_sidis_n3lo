#!/bin/bash
# x84 on chunk SLURM_ARRAY_TASK_ID of K (diagram numbers 1..n): usage sbatch --array=1-K run_map_diagrams_to_families.sh <rawdir> <n> <K>
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo
n=$2; K=$3; i=$SLURM_ARRAY_TASK_ID; a=$(( (i-1)*n/K + 1 )); b=$(( i*n/K ))
WolframKernel -noprompt -script map_diagrams_to_integral_families.wls $1 $a $b > logs_x01/x84_$1_$i.log 2>&1
