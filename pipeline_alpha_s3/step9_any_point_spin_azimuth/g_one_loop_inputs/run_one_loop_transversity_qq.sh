#!/bin/bash
# run_one_loop_transversity_qq.sh: One-loop functions of qq, transversity: map and reduction.
# run_one_loop_transversity_qq.sh (2026-12-23, notes 245(i)) = x211_kira1fc.sh for the transversity block: one_loop_integrals_transversity_qq (cube families of the one-loop
# full-colour XX integrand of qq), Kira for every family k1fc_xx/C*/ on node-local disk, one_loop_coefficients_transversity_qq (K1fc_xx.m), born_transversity (born_fc_xx.m).
module load mathematica/15.0
T=/path/to/tools; export FERMATPATH=$T/Ferl7/fer64
W=/path/to/workdir/detector_test/nnlo; cd $W
WolframKernel -noprompt -script born_transversity.wls > logs_x01/born_transversity.log 2>&1; echo "born exit $?"
WolframKernel -noprompt -script one_loop_integrals_transversity_qq.wls > logs_x01/one_loop_integrals_transversity_qq.log 2>&1 || { echo "map failed"; exit 1; }
for d in k1fc_xx/C*/; do nm=$(basename $d); SRC=$W/k1fc_xx/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc_xx/$nm
  mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
  SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
done
WolframKernel -noprompt -script one_loop_coefficients_transversity_qq.wls > logs_x01/one_loop_coefficients_transversity_qq.log 2>&1; echo "K1 exit $?"
