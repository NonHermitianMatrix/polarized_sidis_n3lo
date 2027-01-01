#!/bin/bash
# todd_run_subtraction.sh: T-odd terms: the whole subtraction at a point.
# todd_run_subtraction.sh (= y56_job.sh with todd_one_loop_integrals.wls and todd_subtraction_terms.wls) <s> <t> <s23> [ctdig = 38] [eta = 1] (2026-12-24): counterterm of the T-odd blocks at a point; runs inside sbatch
# (submit after "source wait_for_mathematica_licence.sh").  Steps: (1) once: sides of the one-loop diagrams (todd_side_of_loop.py), weighted one-loop map of the sets
# gq_HM, qg_HM (todd_one_loop_integrals.wls -> int1fc_TMc.m, k1fc_TMc/) and Kira per family on node-local disk (as run_one_loop_any_set.sh); (2) per point: the
# coefficients at the point and on the two lines (helicity_one_loop_at_point.wls TMc -> pt_<pt>_TO/Kraw_TMc_*.m), then todd_subtraction_terms.wls -> ctst/<pt>.TO/ct9.m.
module load mathematica/15.0
T=/path/to/tools; export FERMATPATH=$T/Ferl7/fer64
W=/path/to/workdir/detector_test/nnlo; cd $W; S1=$1; T1=$2; Y1=$3; CD=${4:-38}; ETA=${5:-1}; OUT=TMc
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); P=$W/pt_${PT}_TO; O=$W/ctst/$PT.TO; mkdir -p $P/logs $O orient
if [ ! -e k1fc_$OUT/.done ]; then
  for c in gq qg; do python3 -I todd_side_of_loop.py ../as3_step0/e51_amps1_$c.m orient/side1_$c.txt || { echo "side classification failed ($c)"; exit 1; }; done
  WolframKernel -noprompt -script todd_one_loop_integrals.wls $OUT gq_HM qg_HM > logs_x01/y20/map1_$OUT.log 2>&1 || { echo "map failed"; tail -3 logs_x01/y20/map1_$OUT.log; exit 1; }
  for d in k1fc_$OUT/C*/; do nm=$(basename $d); SRC=$W/k1fc_$OUT/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc_$OUT/$nm
    sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
    mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || exit 1
    SECONDS=0; $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
    mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/ 2>/dev/null; cd $W
    [ -s $SRC/results/kira_targets.m ] || { echo "no reduction for $nm"; exit 1; }
  done
  touch k1fc_$OUT/.done
fi
for f in splitting_kernels.m helicity_signs.m born_fc.m int1fc_$OUT.m k1fc_$OUT; do [ -L $P/$f ] || [ -e $P/$f ] || ln -s $W/$f $P/$f; [ -e $P/$f ] || { echo "missing input $f"; exit 1; }; done
export CTDIR=$P/ CTOUT=$O/ CTPT="$S1,$T1,$Y1" CTDIG=$CD CTETA=$ETA
cd $P; WolframKernel -noprompt -script $W/helicity_one_loop_at_point.wls $OUT > $P/logs/K1pt_$OUT.log 2>&1 || { echo "K1pt failed"; tail -3 $P/logs/K1pt_$OUT.log; exit 1; }
WolframKernel -noprompt -script $W/todd_subtraction_terms.wls > $O/ct.log 2>&1; echo "ctT exit $?"; tail -4 $O/ct.log
