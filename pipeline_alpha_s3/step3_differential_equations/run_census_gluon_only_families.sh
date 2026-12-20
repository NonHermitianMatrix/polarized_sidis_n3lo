#!/bin/bash
# run_census_gluon_only_families.sh <fam1> <fam2> ... (2026-12-19, notes 245(h)): census cen6 for the gluon-only families after run_family_reduction_gluon_only_families.sh:
# x92 blocks, x93 letters per family, then x95c export allch_e/export_step3_sl_cen6.txt (input of the local region test x96b).
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo
for F in "$@"; do
  [ -s Kfam/${F}_sl_B.m ] || { echo "$F: no B"; exit 2; }
  WolframKernel -noprompt -script diagonal_blocks_per_family.wls $F _sl > logs_x01/x92_$F.log 2>&1 || { echo "$F: x92 failed"; exit 1; }
  WolframKernel -noprompt -script singular_points_per_family.wls $F _sl > logs_x01/x93_$F.log 2>&1 || { echo "$F: x93 failed"; exit 1; }
done
WolframKernel -noprompt -script export_blocks_for_region_census.wls cen6 "$@"
