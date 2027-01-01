#!/bin/bash
# run_two_loop_integrands_linear_gluon.sh: Runs the next script for one channel (several jobs can share a channel).
# run_two_loop_integrands_linear_gluon.sh <ch> <LI|LO>: one dynamic worker of two_loop_integrand_linear_gluon.wls (claims raw diagrams through the lock directory), as run_two_loop_integrands.sh
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
E40_CH=$1 X81_SPIN=$2 WolframKernel -noprompt -script two_loop_integrand_linear_gluon.wls > logs_x01/y20/raw_$1_$2_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log 2>&1
