#!/bin/bash
# run_sum_closed_loop_axial.sh: Runs the next script.
# run_sum_closed_loop_axial.sh <ch>_<set>: 16 parts and merge of sum_closed_loop_axial.wls in one job (2026-12-28)
cd /path/to/workdir/detector_test/nnlo; module load mathematica/15.0; export C=${1%_*} S=${1#*_}
one() { WolframKernel -noprompt -script sum_closed_loop_axial.wls $C $S $1 16 > logs_x01/z/ax_${C}_${S}_p$1.log 2>&1; }; export -f one
seq 16 | xargs -P ${SLURM_CPUS_PER_TASK:-8} -I{} bash -c 'one {}'
WolframKernel -noprompt -script sum_closed_loop_axial.wls $C $S merge 16 > logs_x01/z/ax_${C}_${S}_merge.log 2>&1; [ -s allch_e/fs_${C}_${S}_sm/norm.m ]
