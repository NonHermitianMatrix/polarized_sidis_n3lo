#!/bin/bash
# x508_arr.sh <famlist> <s1> <t1>: array task i = masters of the i-th family at (s1,t1) from the symbolic matrices (x509_eval.wls).
# First run: real zeros on the segment passed on both sides.  If the two sides differ (difference above 1e-30: a branch surface is
# crossed), second run with both runs above = the s23 + i0 side; the log then has the line "BRANCH FAMILY".
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TAG=$(echo "${2}_${3}" | sed 's|/|o|g; s|-|m|g'); mkdir -p logs_x01/ev507; L=logs_x01/ev507/${TAG}_$F.log
WolframKernel -noprompt -script x509_eval.wls $F $2 $3 64 60 3 -1 > $L 2>&1; echo "$F exit $?" >> $L
if grep -q "and side" $L; then
  e=$(grep '^"done' $L | grep -o '\*^-[0-9]*' | tr -cd 0-9)
  if ! grep '^"done' $L | grep -q 'ScientificForm\[0`' && { [ -z "$e" ] || [ "$e" -lt 30 ]; }; then
    mv $L $L.twosided; echo "BRANCH FAMILY: two sides differ: $(grep '^"done' $L.twosided | cut -c1-120)" > $L
    WolframKernel -noprompt -script x509_eval.wls $F $2 $3 64 60 3 1 >> $L 2>&1; echo "$F exit $?" >> $L
  fi
fi
