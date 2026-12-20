#!/bin/bash
# run_canonical_frame_v1.sh <fam>: raw-block step-4 frames (x152b) for failed blocks without a flag frame, family frame (x152e), then step 4 (x166f) as its own job.
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; F=$1
for it in 1 2; do
  WolframKernel -noprompt -script canonical_frame_per_family_v1.wls $F _sl > logs_x01/x152e_$F.log 2>&1; rc=$?
  ml=$(tr -d '"' < logs_x01/x152e_$F.log | grep "flag frames missing" | sed 's/.*failed blocks //')
  [ -z "$ml" ] && break
  [ $it = 2 ] && { echo "$F: blocks still missing after x152b: $ml"; exit 2; }
  for ix in $(echo "$ml" | grep -oE "\{[0-9, ]+\}" | tr -d '{} '); do
    WolframKernel -noprompt -script frame_for_failed_block.wls $F _sl "$ix" >> logs_x01/x152b_$F.log 2>&1 || echo "$F block $ix: x152b exit $?"
  done
done
echo "$F: x152e exit $rc"; tail -2 logs_x01/x152e_$F.log
[ $rc = 0 ] && [ -s Kfam/${F}_sl_gframe.m ] && sbatch -A pi_saltzber -J x166f -c1 --mem=32G -t 24:00:00 -o logs_x01/x166f_$F.log --wrap "module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; WolframKernel -noprompt -script boundary_constants_from_regions_v0_after_frame.wls $F 3 gen lazy=2 cons=40"
