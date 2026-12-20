#!/bin/bash
# ct_input_run_kira_one_loop_gg.sh (2026-12-19, notes 245(h)): O(alpha_s^2) forward function of the gg channel in full colour (x210g map -> Kira per cube
# family -> x212g census), as x210b/x211c/x212c did for qq, qqbar, qg, gq.  Output K1fc_gg.m.
module load mathematica/15.0
T=/u/home/r/rushil/polarized_sidis_n3lo/.tools; export FERMATPATH=$T/Ferl7/fer64
W=/u/scratch/r/rushil/detector_test/nnlo; cd $W
WolframKernel -noprompt -script ct_input_one_loop_integrands_gg.wls > logs_x01/x210g.log 2>&1 || { echo "x210g failed"; tail -5 logs_x01/x210g.log; exit 1; }
for d in k1fcg/C*/; do nm=$(basename $d); SRC=$W/k1fcg/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fcg/$nm
  sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
  rm -rf $LOC; mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
  SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
done
WolframKernel -noprompt -script ct_input_one_loop_coefficients_gg_v1.wls > logs_x01/x212g.log 2>&1; echo "x212g exit $?"
