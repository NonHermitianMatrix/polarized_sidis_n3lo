#!/bin/bash
# coefficients_at_point.sh: From the stored trace: differential equations on the path to the point, and coefficients at the point.
# coefficients_at_point.sh <list> <fam|dir> <s1> <t1> <y1> (2026-12-23, notes 245(i)): array task i = i-th entry of <list>.  The exact pieces of the
# transport form for a general point (s1, t1, s23 = y1), from the saved generic traces (s, t, s23, d free):
#   fam: the three matrices on the STRAIGHT segment (s, t, s23) = (3, -1/2, 1/3) + lam (s1 - 3, t1 + 1/2, y1 - 1/3), exact in d
#        (variables lam, d): kf/<F>/K_dtE_L<pt>.txt, K_dsE_L<pt>.txt, K_dyE_L<pt>.txt (d/dt, d/ds, d/ds23 rows).
#        Traces E_dt, E_ds (x496) are reused; E_ds23 is made here on first use from der_s23.eqns (x168) and saved.
#   dir: amplitude coefficients K exact in d at the point: kf/<dir>/K_ampE_<pt>.txt (trace E_amp of x485 reused).
# <pt> = s1_t1_y1 with / -> o, - -> m.  If the elimination stored in a trace has a pivot that vanishes for the chosen values (NEGINV),
# variables are left free one by one and set by the reader (x517, x518).
D=/path/to/workdir/detector_test/nnlo; cd $D; module load mathematica/15.0
X=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); MODE=$2; S1=$3; T1=$4; Y1=$5; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
T=/path/to/tools; export LD_LIBRARY_PATH=$T/slurm_lib
SRC=$D/kf/$X
# rec <trace> <output> <done file> <try 1> <try 2> ...: first successful reconstruction wins
rec() {
  local TR=$1 OUT=$2 DONE=$3 LOC RC V; shift 3
  LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${X}_$(basename $OUT .txt); mkdir -p $LOC
  ( cd $LOC; export TMPDIR=$LOC; cp $SRC/$TR .; SECONDS=0; RC=1; set -f
    for V in "$@"; do rm -f out.txt
      $T/ratracer/ratracer $V load-trace $TR reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --to=out.txt > $SRC/rat_rec_$(basename $OUT .txt).out 2>&1; RC=$?
      [ $RC = 0 ] && [ -s out.txt ] && { cp out.txt $OUT.part && mv $OUT.part $OUT; echo "values: [$V]" >> $DONE; break; }; RC=1; done
    echo "reconstruct: exit $RC elapsed $SECONDS s" >> $DONE; exit $RC ); RC=$?
  rm -rf $LOC; return $RC
}
if [ "$MODE" = dir ]; then
  OUT=$SRC/K_ampE_$PT.txt; DONE=$SRC/rat_done_ampE_$PT.txt
  grep -q "reconstruct: exit 0" $DONE 2>/dev/null && [ -s $OUT ] && { echo "$X $PT: exists"; exit 0; }
  [ -s $SRC/E_amp.trace.gz ] || { echo "$X: no trace E_amp.trace.gz"; exit 1; }
  echo "trace: reused" > $DONE
  rec E_amp.trace.gz $OUT $DONE "set s $S1 set t $T1 set s23 $Y1" "set t $T1 set s23 $Y1" "set s $S1 set s23 $Y1" "set s $S1 set t $T1" "set s23 $Y1" "set s $S1" "set t $T1"; RC=$?
  echo "$X $PT: $(tr '\n' ' ' < $DONE) size $(stat -c %s $OUT 2>/dev/null)"; exit $RC
fi
F=$X
DS=$(python3 -I -c "from fractions import Fraction as Fr; print(Fr('$S1')-3)"); DT=$(python3 -I -c "from fractions import Fraction as Fr; print(Fr('$T1')+Fr(1,2))")
DY=$(python3 -I -c "from fractions import Fraction as Fr; print(Fr('$Y1')-Fr(1,3))")
LST="set s 3+($DS)*lam set t -1/2+($DT)*lam"; LY="set s23 1/3+($DY)*lam"
IDX=$(tr -d '\n' < Kfam/${F}_sl_disc.m | grep -o '"Idx" -> {[^}]*}' | tr -cd '0-9,'); [ -n "$IDX" ] || { echo "no Idx"; exit 1; }
tr -d '\n ' < Kfam/${F}_sl_disc.m | grep -o '"Masters"->{[^}]*}' | grep -o "$F\[[-0-9,]*\]" | sed 's/^/CO[*,/; s/$/]/' > $SRC/keep_dE.txt
[ -s $SRC/keep_dE.txt ] || { echo "no keep patterns"; exit 1; }
R=0
for v in t s s23; do
  case $v in t) W=$DT; N=K_dtE_L$PT;; s) W=$DS; N=K_dsE_L$PT;; s23) W=$DY; N=K_dyE_L$PT;; esac
  [ "$W" = 0 ] && { echo "$F d/d$v: weight 0, not needed"; continue; }
  OUT=$SRC/$N.txt; DONE=$SRC/rat_done_$N.txt; TR=E_d$v.trace.gz
  grep -q "reconstruct: exit 0" $DONE 2>/dev/null && [ -s $OUT ] && { echo "$F $N: exists"; continue; }
  if [ -s $SRC/$TR ]; then echo "trace: reused" > $DONE
  else
    [ -s $SRC/der_$v.eqns ] || WolframKernel -noprompt -script write_derivative_equations.wls $F $v > $SRC/x168_$v.out 2>&1 || { echo "x168 $v failed"; R=1; continue; }
    awk -v idx="$IDX" 'BEGIN{RS=""; ORS="\n\n"; n=split(idx,a,","); for(i=1;i<=n;i++) keep[a[i]+0]=1}
      { if (match($0, /^DER\[[0-9]+,[0-9]+,[0-9]+\]/)) { h=substr($0, 5, RLENGTH-5); split(h,d,","); k=100*d[1]+10*d[2]+d[3]; if (k in keep) print } }' \
      $SRC/der_$v.eqns > $SRC/der_${v}subE.eqns
    NIDX=$(head -c 400 $SRC/der_${v}subE.eqns | grep -o "^DER\[[0-9,]*\]" | head -1 | tr -cd , | wc -c); NIDX=$((NIDX+1))
    LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${F}_tr$v; mkdir -p $LOC
    ( cd $LOC; export TMPDIR=$LOC; SECONDS=0
      for f in $SRC/input_kira/$F/*.kira.gz; do zcat $f; echo; done > sys.eqns
      cp $SRC/der_${v}subE.eqns .; cp $SRC/keep_dE.txt keep.txt
      $T/ratracer/ratracer define-family $F --indices=9 define-family DER --indices=$NIDX \
        load-equations sys.eqns load-equations der_${v}subE.eqns solve-equations \
        choose-equation-outputs --family=DER keep-outputs keep.txt optimize finalize \
        list-outputs --to=$SRC/outs_dE$v.txt save-trace $TR > $SRC/rat_trace_dE$v.out 2>&1; RC=$?
      echo "trace: exit $RC elapsed $SECONDS s size $(stat -c %s $TR 2>/dev/null)" > $DONE
      [ $RC = 0 ] && [ -s $TR ] || exit 1
      cp $TR $SRC/$TR.part && mv $SRC/$TR.part $SRC/$TR ); RC=$?
    rm -rf $LOC; [ $RC = 0 ] || { echo "$F: trace $TR failed: $(tail -2 $SRC/rat_trace_dE$v.out | tr '\n' ' ')"; R=1; continue; }
  fi
  rec $TR $OUT $DONE "$LST $LY" "$LST" || R=1
  echo "$F $N: $(tr '\n' ' ' < $DONE) size $(stat -c %s $OUT 2>/dev/null)"
done
exit $R
