#!/bin/bash
# run_one_loop_any_set.sh: Map and reduction of any one-loop set (used for helicity).
# run_one_loop_any_set.sh <out> <raw1 tag> [<raw1 tag> ..] (= run_one_loop_two_linear_gluons.sh for any set: parallel map one_loop_integrals_any_set.wls, then Kira per family)
# y27_k1ll.sh (2026-12-23, class 5): one-loop chain of the two linear-linear gg blocks up to the reductions: y27_map1 (tags gg_L22, gg_L33 -> int1fc_LLgg.m, k1fc_LLgg/C*/), Kira per family on node-local disk (as run_one_loop_linear_gluon_gg.sh).
# The coefficients are formed per point by two_linear_gluons_one_loop_gg.wls (two_linear_gluons_subtraction_terms.sh).
module load mathematica/15.0
T=/path/to/tools; export FERMATPATH=$T/Ferl7/fer64
W=/path/to/workdir/detector_test/nnlo; cd $W; OUT=$1; shift
WolframKernel -noprompt -script one_loop_integrals_any_set.wls $OUT "$@" > logs_x01/y20/map1_$OUT.log 2>&1 || { echo "map failed"; tail -3 logs_x01/y20/map1_$OUT.log; exit 1; }
for d in k1fc_$OUT/C*/; do nm=$(basename $d); SRC=$W/k1fc_$OUT/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc_$OUT/$nm
  sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
  mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
  SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
done
