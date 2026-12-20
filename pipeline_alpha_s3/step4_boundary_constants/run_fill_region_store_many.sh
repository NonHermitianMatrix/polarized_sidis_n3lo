#!/bin/bash
# run_fill_region_store_many.sh <listfile> <P>: chunks of the list, P at a time on one node, time-limited specs (run_fill_region_store_chunk.sh)
cd /u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0
xargs -P $2 -L 1 bash run_fill_region_store_chunk.sh < $1
