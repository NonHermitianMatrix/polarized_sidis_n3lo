#!/bin/bash
# run_one_loop_transversity_qq_reduction.sh: The reduction part of the script above, with the corrected name of the invariant Q^2.
# run_one_loop_transversity_qq_reduction.sh (2026-12-23) = the Kira and K1 part of run_one_loop_transversity_qq.sh after the fix of item 158(c): Kira (Fermat) rejects the capital in
# Q2, so the invariant is renamed to qq in every k1fc_xx/C*/config/kinematics.yaml (as was done by hand for k1fc4).  The map is not rerun.
module load mathematica/15.0
T=/path/to/tools; export FERMATPATH=$T/Ferl7/fer64
W=/path/to/workdir/detector_test/nnlo; cd $W
for d in k1fc_xx/C*/; do nm=$(basename $d); SRC=$W/k1fc_xx/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc_xx/$nm
  sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
  mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
  SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
done
WolframKernel -noprompt -script one_loop_coefficients_transversity_qq.wls > logs_x01/one_loop_coefficients_transversity_qq.log 2>&1; echo "K1 exit $?"
