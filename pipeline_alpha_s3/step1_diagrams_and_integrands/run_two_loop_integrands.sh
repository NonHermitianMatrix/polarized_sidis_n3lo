#!/bin/bash
# one dynamic x81 (v3c, FORM traces) worker: claims raw diagrams of channel $1, spin $2 until XX_TSTOP; usage sbatch ... run_two_loop_integrands.sh ch spin
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo
E40_CH=$1 X81_SPIN=$2 WolframKernel -noprompt -script two_loop_integrand_per_diagram.wls > logs_x01/raw_r_$1_$2_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log 2>&1
