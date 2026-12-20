#!/bin/bash
# run_threshold_data_per_family.sh <fam> (notes items 208, 211): threshold data of one family in one pass: B_t, B_s23 at s = 3 (x168, if absent), then the
# solution space of every class lambda = -1..-4 (x169f; full system if the b0 subsystem is not closed): dimension, pivots, vectors (lp).
cd /u/scratch/r/rushil/detector_test/nnlo; F=$1; module load mathematica/15.0
if [ ! -s Kfam/${F}_ds23_s3.m ] || [ ! -s Kfam/${F}_dt_s3.m ]; then bash run_derivative_matrices.sh $F || exit 1; fi
for L in 1 2 3 4; do
  WolframKernel -noprompt -script restrict_connection_to_threshold.wls $F -$L 1/7 -6 12 "-1/2" q$L lp > logs_x01/x169f_${F}_q$L.log 2>&1
  echo "lambda -$L: $(tr -d '"' < logs_x01/x169f_${F}_q$L.log | grep -E "subsystem|null space" | cut -c1-700 | tr '\n' '|')"
done
