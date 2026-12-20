#!/bin/bash
# run_fill_hard_region_chunk.sh <fam> <i> <n>: one chunk of the compact fill fill_hard_region_store_compact.wls with holonomic_box_values_v2.m (only specs without a file in keyval/vc), log c2_
cd /u/scratch/r/rushil/detector_test/nnlo; L=logs_x188/c2_${1}_${2}of${3}.log
grep -q '^"done ' $L 2>/dev/null && exit 0
WolframKernel -noprompt -script fill_hard_region_store_compact.wls 3 $1 $2 $3 10800 holonomic_box_values_v2.m > $L 2>&1
exit 0
