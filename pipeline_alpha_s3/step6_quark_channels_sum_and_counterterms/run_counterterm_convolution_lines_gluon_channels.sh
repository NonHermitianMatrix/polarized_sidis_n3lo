#!/bin/bash
# run_counterterm_convolution_lines_gluon_channels.sh <list> (2026-12-19, notes 245(i)) = run_counterterm_convolution_lines.sh with x220k (gg K on the curves, x212k). Array over lines "line|kernel|channel|proj" of counterterm_convolution_lines_gluon_channels.wls (gluon-channel counterterms)
module load mathematica/15.0
cd /u/scratch/r/rushil/detector_test/nnlo
IFS='|' read LN KE CH PR < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $1)
WolframKernel -noprompt -script counterterm_convolution_lines_gluon_channels.wls $LN "$KE" $CH $PR > logs_x01/x220k_${LN}_${KE/<-/_}_${CH}_${PR}.log 2>&1; echo "$LN $KE $CH $PR exit $?"
