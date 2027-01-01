#!/bin/bash
# derivative_of_extra_function.sh: Derivative of the extra function in terms of the integrals of F12.
# derivative_of_extra_function.sh <s1> <t1> <y1> (2026-12-25, batch job, no Mathematica): the derivative rows of the F12 top integral in the system with
# pair 1 cut (trace kf/F12_hd/E_amp.trace.gz of y104_der.sh; AMP[0,0,1] = d/ds23, AMP[0,0,2] = d/dt, AMP[0,0,3] = d/ds), exact in d:
#   (1) at s = 3, t = -1/2 with s23 free                                   -> kf/F12_hd/K_ampE_base_y.txt
#   (2) on the segment (3, -1/2, 1/3) + lam (s1 - 3, t1 + 1/2, y1 - 1/3)   -> kf/F12_hd/K_ampE_L<pt>.txt  (variables lam, d)
D=/path/to/workdir/detector_test/nnlo; cd $D
S1=$1; T1=$2; Y1=$3; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); SRC=$D/kf/F12_hd
T=/path/to/tools; export LD_LIBRARY_PATH=$T/slurm_lib
[ -s $SRC/E_amp.trace.gz ] || { echo "no trace"; exit 1; }
DS=$(python3 -I -c "from fractions import Fraction as Fr; print(Fr('$S1')-3)"); DT=$(python3 -I -c "from fractions import Fraction as Fr; print(Fr('$T1')+Fr(1,2))")
DY=$(python3 -I -c "from fractions import Fraction as Fr; print(Fr('$Y1')-Fr(1,3))")
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/y113; mkdir -p $LOC; R=0
( cd $LOC; export TMPDIR=$LOC; cp $SRC/E_amp.trace.gz .; set -f
  for q in base seg; do
    if [ $q = base ]; then V="set s 3 set t -1/2"; OUT=$SRC/K_ampE_base_y.txt; else V="set s 3+($DS)*lam set t -1/2+($DT)*lam set s23 1/3+($DY)*lam"; OUT=$SRC/K_ampE_L$PT.txt; fi
    SECONDS=0; rm -f out.txt
    $T/ratracer/ratracer $V load-trace E_amp.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --to=out.txt > $SRC/rat_rec_y113_$q.out 2>&1; RC=$?
    [ $RC = 0 ] && [ -s out.txt ] && cp out.txt $OUT.part && mv $OUT.part $OUT
    echo "$q [$V]: reconstruct exit $RC elapsed $SECONDS s size $(stat -c %s $OUT 2> /dev/null)"; [ $RC = 0 ] || exit 1
  done ); R=$?
rm -rf $LOC; exit $R
