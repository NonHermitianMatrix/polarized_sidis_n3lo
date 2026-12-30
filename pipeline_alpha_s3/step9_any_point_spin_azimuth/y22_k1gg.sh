#!/bin/bash
# y22_k1gg.sh <set> (2026-12-23, notes 245(i), class 4): one-loop gg chain of a linear-gluon block up to the reductions:
# y22_map1 (tag gg_<set> -> int1fc_<set>gg.m, k1fc_<set>gg/C*/), Kira per family on node-local disk (as y22_k1.sh).  The coefficients are
# formed per point by y23_K1gg.wls (y23_ct.sh).
module load mathematica/15.0
T=/path/to/home/polarized_sidis_n3lo/.tools; export FERMATPATH=$T/Ferl7/fer64
W=/path/to/workdir/detector_test/nnlo; cd $W; SET=$1; OUT=${SET}gg
WolframKernel -noprompt -script y22_map1.wls $OUT gg_$SET > logs_x01/y20/map1_$OUT.log 2>&1 || { echo "map failed"; tail -3 logs_x01/y20/map1_$OUT.log; exit 1; }
for d in k1fc_$OUT/C*/; do nm=$(basename $d); SRC=$W/k1fc_$OUT/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc_$OUT/$nm
  sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
  mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
  SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
done
