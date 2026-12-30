#!/bin/bash
# y22_k1.sh <out> <set> <tag> [<tag> ..] (2026-12-23, notes 245(i), class 4): one-loop chain of the linear-gluon blocks, as y10_k1xb.sh:
# y22_map1 (cube families of raw1_<tag>), Kira per family in k1fc_<out>/C*/ on node-local disk (Q2 renamed to qq, item 158(c)),
# y22_K1 (K1fc4_<set>.m = block combined with UU), y22_born (born_fc_<set>.m).
module load mathematica/15.0
T=/path/to/home/polarized_sidis_n3lo/.tools; export FERMATPATH=$T/Ferl7/fer64
W=/path/to/workdir/detector_test/nnlo; cd $W; OUT=$1; SET=$2; shift 2
WolframKernel -noprompt -script y22_map1.wls $OUT "$@" > logs_x01/y20/map1_$OUT.log 2>&1 || { echo "map failed"; tail -3 logs_x01/y20/map1_$OUT.log; exit 1; }
for d in k1fc_$OUT/C*/; do nm=$(basename $d); SRC=$W/k1fc_$OUT/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc_$OUT/$nm
  sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
  mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
  SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
done
WolframKernel -noprompt -script y22_K1.wls $OUT $SET > logs_x01/y20/K1_$OUT.log 2>&1; echo "K1 exit $?"; tail -2 logs_x01/y20/K1_$OUT.log
WolframKernel -noprompt -script y22_born.wls $SET > logs_x01/y20/born_$SET.log 2>&1; echo "born exit $?"; cat logs_x01/y20/born_$SET.log | cut -c1-1500
