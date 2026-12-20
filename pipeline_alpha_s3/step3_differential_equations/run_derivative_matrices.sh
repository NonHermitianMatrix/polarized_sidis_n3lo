#!/bin/bash
# run_derivative_matrices.sh <fam> (notes items 205, 206): B_t and B_s23 of one family at s = 3 with t and s23 symbolic.
cd /u/scratch/r/rushil/detector_test/nnlo; F=$1; module load mathematica/15.0
WolframKernel -noprompt -script write_derivative_equations.wls $F t > kf/$F/x168_t.out 2>&1 || { echo "x168 failed"; tail -3 kf/$F/x168_t.out; exit 1; }
cp kf/$F/der.eqns kf/$F/der_s23.eqns
for v in t s23; do
  RAT_SET="set s 3" bash run_ratracer_derivative_equations.sh $F $v d${v}_s3; cat kf/$F/rat_done_d${v}_s3.txt
  [ -s kf/$F/K_d${v}_s3.txt ] || { echo "no result for $v"; tail -5 kf/$F/rat_trace_d${v}_s3.out kf/$F/rat_rec_d${v}_s3.out; exit 1; }
  WolframKernel -noprompt -script read_derivative_matrices.wls $F $v d${v}_s3
done
