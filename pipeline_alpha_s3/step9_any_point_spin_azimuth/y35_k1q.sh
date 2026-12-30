#!/bin/bash
# y35_k1q.sh (2026-12-23, class 3): flavour-summed one-loop tables of the helicity blocks for the gluon-channel counterterm lines:
# y35_mapq (tags qq_HH qqbar_HH qq_UU qqbar_UU -> int1fc_qH.m, k1fc_qH/C*/), Kira per family on node-local disk (as y27c_k1p.sh),
# then, if sigH.m exists, y35_K1q -> K1fc_q_HH.m.  Argument "K": only the last step.
module load mathematica/15.0
T=/path/to/home/polarized_sidis_n3lo/.tools; export FERMATPATH=$T/Ferl7/fer64
W=/path/to/workdir/detector_test/nnlo; cd $W; OUT=qH
if [ "$1" != K ]; then
WolframKernel -noprompt -script y35_mapq.wls $OUT qq_HH qqbar_HH qq_UU qqbar_UU > logs_x01/y30/mapq_$OUT.log 2>&1 || { echo "map failed"; tail -3 logs_x01/y30/mapq_$OUT.log; exit 1; }
for d in k1fc_$OUT/C*/; do nm=$(basename $d); SRC=$W/k1fc_$OUT/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc_$OUT/$nm
  sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
  mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
  SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
done
fi
if [ -s sigH.m ]; then WolframKernel -noprompt -script y35_K1q.wls $OUT > logs_x01/y30/K1q_$OUT.log 2>&1; tail -2 logs_x01/y30/K1q_$OUT.log; else echo "no sigH.m yet: run y35_k1q.sh K later"; fi
