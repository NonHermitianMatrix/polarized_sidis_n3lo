#!/bin/bash
# y10_k1xb.sh (2026-12-23, notes 245(i)): one-loop transversity chain of the channel qqbar: y10_map1xb (cube families of raw1_qqbar_XX),
# Kira per family in k1fc_xb/C*/ on node-local disk (invariant Q2 renamed to qq, item 158(c)), y10_K1xb (K1fc_xb.m), then the check
# y10_w2xb (O(alphaS^2) qqbar XX/UU against the reference file).
module load mathematica/15.0
T=/path/to/home/polarized_sidis_n3lo/.tools; export FERMATPATH=$T/Ferl7/fer64
W=/path/to/workdir/detector_test/nnlo; cd $W
WolframKernel -noprompt -script y10_map1xb.wls > logs_x01/y10_map1xb.log 2>&1 || { echo "map failed"; exit 1; }
for d in k1fc_xb/C*/; do nm=$(basename $d); SRC=$W/k1fc_xb/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc_xb/$nm
  sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
  mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
  SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
done
WolframKernel -noprompt -script y10_K1xb.wls > logs_x01/y10_K1xb.log 2>&1; echo "K1 exit $?"
WolframKernel -noprompt -script y10_w2xb.wls > logs_x01/y10_w2xb.log 2>&1; echo "check exit $?"
