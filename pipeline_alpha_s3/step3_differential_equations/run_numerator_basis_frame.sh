#!/bin/bash
# run_numerator_basis_frame.sh <fam>: frame of the numerator basis (notes item 239): x152e on _slnb; failed blocks without an eps-form or flag frame
# get the raw-block step-4 frame of x152b (shear + balance; only Fuchsian at 0 with nilpotent eps^0 residue is needed for steps 4-5).
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; F=$1; L=logs_x01/x152e_${F}_slnb.log
for it in 1 2; do
  WolframKernel -noprompt -script canonical_frame_per_family_v1.wls $F _slnb > $L 2>&1; rc=$?
  ml=$(tr -d '"' < $L | grep "flag frames missing" | sed 's/.*failed blocks //')
  [ -z "$ml" ] && break
  [ $it = 2 ] && { echo "$F: blocks still missing after x152b: $ml"; exit 2; }
  for ix in $(echo "$ml" | grep -oE "\{[0-9, ]+\}" | tr -d '{} '); do
    WolframKernel -noprompt -script frame_for_failed_block.wls $F _slnb "$ix" >> logs_x01/x152b_${F}_slnb.log 2>&1 || echo "$F block $ix: x152b exit $?"
  done
done
echo "$F: x152e exit $rc"; tr -d '"' < $L | grep -v "^$" | tail -3
