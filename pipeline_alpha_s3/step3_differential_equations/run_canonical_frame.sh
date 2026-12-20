#!/bin/bash
# run_canonical_frame.sh <fam> <suf> (2026-12-14, notes item 242(u)): run_canonical_frame_v1.sh / run_numerator_basis_frame.sh with x152g_gframe (reduced fractions, valuations):
# raw-block step-4 frames (x152b) for failed blocks without a flag frame, then the family frame; no step 4 submitted here.
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; F=$1; suf=$2; L=logs_x01/x152g_${F}${suf}.log
for it in 1 2; do
  WolframKernel -noprompt -script canonical_frame_per_family.wls $F $suf > $L 2>&1; rc=$?
  ml=$(tr -d '"' < $L | grep "flag frames missing" | sed 's/.*failed blocks //')
  [ -z "$ml" ] && break
  [ $it = 2 ] && { echo "$F: blocks still missing after x152b: $ml"; exit 2; }
  for ix in $(echo "$ml" | grep -oE "\{[0-9, ]+\}" | tr -d '{} '); do
    WolframKernel -noprompt -script frame_for_failed_block.wls $F $suf "$ix" >> logs_x01/x152b_${F}${suf}.log 2>&1 || echo "$F block $ix: x152b exit $?"
  done
done
echo "$F: x152g exit $rc"; tr -d '"' < $L | grep -v "^$" | tail -3
exit $rc
