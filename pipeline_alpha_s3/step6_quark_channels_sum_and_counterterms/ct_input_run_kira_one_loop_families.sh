#!/bin/bash
# ct_input_run_kira_one_loop_families.sh: Kira and x212b for the families k1fc4/C*/ of x210b (done).  x211b failed in kira2math: Fermat rejects the capital
# letter of Q2 in kinematics.yaml (the LC run m23 used qq); Q2 -> qq here (symbol_to_replace_by_one, so the results do not change).
module load mathematica/15.0
T=/u/home/r/rushil/polarized_sidis_n3lo/.tools; export FERMATPATH=$T/Ferl7/fer64
W=/u/scratch/r/rushil/detector_test/nnlo; cd $W
for d in k1fc4/C*/; do nm=$(basename $d); SRC=$W/k1fc4/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc4/$nm
  sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
  rm -rf $LOC; mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
  SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
done
WolframKernel -noprompt -script ct_input_one_loop_coefficients_v1.wls > logs_x01/x212b.log 2>&1; echo "x212b exit $?"
