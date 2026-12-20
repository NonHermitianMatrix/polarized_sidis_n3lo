#!/bin/bash
# run_sum_integrands_gluon_channels.sh <ch> [merge] (2026-12-18, notes item 245): family sums of one gluon channel, part = array task of 16, or the merge.
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo
if [ "$2" = merge ]; then WolframKernel -noprompt -script sum_integrands_per_family_gluon_channels.wls $1 UU merge 16
else WolframKernel -noprompt -script sum_integrands_per_family_gluon_channels.wls $1 UU $SLURM_ARRAY_TASK_ID 16; fi
