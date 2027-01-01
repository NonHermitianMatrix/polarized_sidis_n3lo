#!/bin/bash
# run_one_family.sh <family> [first step]
#
# Steps 2 to 5 for one integral family at s = 3, t = -1/2: reduction, differential equation in s23, boundary constants at
# s23 = 0, transport to s23 = 1/3.  The result is Kfam/<family>_sl_tr200.m.
# Input: the family sums of step 1, allch_e/fs_<channel>_<spin>/<family>.m, and the region tables in allch_e/.
# The second argument (2, 3, 4 or 5) restarts the chain at that step.
#
# Use:  sbatch -c 12 --mem=96G -t 24:00:00 run_one_family.sh F66
#
# This is the chain for a family in its original basis.  Families that need the numerator basis (a file Kfam/<family>_sl_nb.m
# is made for them) have extra steps; see the README of pipeline_alpha_s3.
cd /path/to/workdir/detector_test/nnlo || exit 1
module load mathematica/15.0
F=$1; FROM=${2:-2}
math() { WolframKernel -noprompt -script "$@"; }
say() { echo "$(date +%T) $F: $*"; }
mkdir -p Kfam kf keyval logs_x01/x269b_tmp logs_x176

if [ $FROM -le 2 ]; then
  say "step 2, reduction with Kira and Ratracer"
  export RAT_SET="set s 3 set t -1/2" RAT_SUF=_sl
  bash run_family_reduction_stages.sh famred $F > logs_x01/famred_$F.log 2>&1
  [ -s Kfam/${F}_sl_B.m ] || { say "no differential equation, see logs_x01/famred_$F.log and kf/$F/"; exit 2; }
fi
if [ $FROM -le 3 ]; then
  say "step 3, differential equation in s23"
  P=$(cat allch_e/regions_{all1,new2,cen4}.txt | grep "^POP $F " | head -1 | cut -d' ' -f3)   # blocks that start at s23 = 0
  [ -n "$P" ] || { say "no block starts at s23 = 0: this family has no discontinuity"; exit 0; }
  math diagonal_blocks_per_family.wls $F _sl > logs_x01/x92_$F.log 2>&1 &&
  math discontinuity_subsystem.wls $F _sl $P > logs_x01/x97_$F.log 2>&1 &&
  math remove_constant_eps_denominators.wls $F _sl > logs_x01/x98_$F.log 2>&1 || { say "stopped, see logs_x01/x9[278]_$F.log"; exit 3; }
  bash run_frame_gluon_only_families.sh $F || exit 3        # block forms, frame, and the depth in eps (any family)
fi
if [ $FROM -le 4 ]; then
  say "step 4, boundary constants"
  grep "^$F " allch_e/masters_g.txt | cut -d' ' -f3 > keyval/all_$F.txt
  for i in 0 1 2 3 4 5; do echo "$F $i 6"; done > logs_x01/x269b_tmp/store_$F.txt
  bash run_fill_region_store_many.sh logs_x01/x269b_tmp/store_$F.txt 6 > logs_x176/store_$F.log 2>&1
  bash run_boundary_constants.sh $F || exit 4
fi
say "step 5, transport to s23 = 1/3"
bash run_gauge_and_transport.sh $F || exit 5
say "done"
