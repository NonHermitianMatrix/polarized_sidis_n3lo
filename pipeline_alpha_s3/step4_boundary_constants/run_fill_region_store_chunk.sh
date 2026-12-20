#!/bin/bash
# run_fill_region_store_chunk.sh <fam> <i> <n>: one chunk of fill_region_integral_store.wls (900 s per spec) unless its log already ends with the done line
cd /u/scratch/r/rushil/detector_test/nnlo; L=logs_x176/b_${1}_${2}of${3}.log
grep -q '^"done ' $L 2>/dev/null && exit 0
WolframKernel -noprompt -script fill_region_integral_store.wls 3 $1 $2 $3 900 > $L 2>&1
exit 0
