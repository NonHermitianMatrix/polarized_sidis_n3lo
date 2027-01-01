#!/bin/bash
# run_merge_azimuthal.sh: Runs the next script.
# run_merge_azimuthal.sh <ch> <spin> <nw>: merge_azimuthal.wls in 8 processes, then the final check (2026-12-28)
cd /path/to/workdir/detector_test/nnlo; module load mathematica/15.0; export C=$1 S=$2 W=$3; rm -f allch_e/fs_${C}_${S}_sm$FS_TAG/parts/merged_[0-9]*.m
one() { WolframKernel -noprompt -script merge_azimuthal.wls $C $S $W $1 8 > logs_x01/z/mg_${C}_${S}_$1.log 2>&1; }; export -f one
seq 8 | xargs -P 8 -I{} bash -c 'one {}'; WolframKernel -noprompt -script merge_azimuthal.wls $C $S $W final 8 > logs_x01/z/fs_${C}_${S}${FS_TAG}_merge.log 2>&1; [ -s allch_e/fs_${C}_${S}_sm$FS_TAG/norm.m ]
