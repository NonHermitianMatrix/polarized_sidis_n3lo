#!/bin/bash
# coefficients_solved_at_point.sh: Solves the reduction equations directly at the point (last resort).
# coefficients_solved_at_point.sh <F> <dir> <export dir> <s1> <t1> <y1> (2026-12-27): rows K_ampE_<pt>.txt of kf/<dir> from a trace that is BUILT at the point.
# Reason: the trace of make_trace_polarized.sh is built with s, t, s23 free and can store a pivot that vanishes at the point (F27 at (3, -1/2, 1/3): pole so
# deep that 12 series terms are too few and 30 terms fill the local disk).  With the numbers set before load-equations the solver divides only
# by pivots that are nonzero at the point.  No "optimize": with numerical constants it erased an instruction in use (assertion in tr_finalize);
# finalize alone drops every instruction no output needs.  Setup files (extra.eqns, keep_E.txt) of kf/<dir>; the stored E_amp.trace.gz is not touched.
D=/path/to/workdir/detector_test/nnlo; cd $D
F=$1; DIR=$2; E=$3; S1=$4; T1=$5; Y1=$6; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
T=/path/to/tools; export LD_LIBRARY_PATH=$T/slurm_lib
SRC=$D/kf/$DIR; OUT=$SRC/K_ampE_$PT.txt; LG=$SRC/rat_ptrace_$PT.out
[ -s $SRC/extra.eqns ] && [ -s $SRC/keep_E.txt ] || { echo "$DIR: no setup"; exit 1; }
ls kf/$E/input_kira/$F/*.kira.gz > /dev/null || exit 1
NIDX=$(head -c 400 $SRC/extra.eqns | grep -o "^AMP\[[0-9,]*\]" | head -1 | tr -cd , | wc -c); NIDX=$((NIDX+1))
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/y187_$DIR; mkdir -p $LOC; cd $LOC || exit 1; export TMPDIR=$LOC; SECONDS=0
for f in $D/kf/$E/input_kira/$F/*.kira.gz; do zcat $f; echo; done |
  awk 'BEGIN { RS = ""; ORS = "\n\n" } !seen[$0]++ { print }' > sys.eqns
cp $SRC/extra.eqns .; cp $SRC/keep_E.txt keep.txt; echo "equations ready $SECONDS s"
$T/ratracer/ratracer set s $S1 set t $T1 set s23 $Y1 define-family $F --indices=9 define-family AMP --indices=$NIDX \
  load-equations sys.eqns load-equations extra.eqns solve-equations \
  show-equation-masters --family=AMP choose-equation-outputs --family=AMP keep-outputs keep.txt finalize \
  list-outputs --to=outs.txt reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --to=out.txt > $LG 2>&1; RC=$?
grep -o "$F\[[-0-9,]*\]" $LG | sort -u > m.txt; echo "masters $(wc -l < m.txt), not in the stored list: $(sort -u $SRC/masters_amp.txt | comm -23 m.txt - | tr '\n' ' '); outputs $(wc -l < outs.txt), stored $(wc -l < $SRC/outs_ampE.txt)"
[ $RC = 0 ] && [ -s out.txt ] && { cp out.txt $OUT.part && mv $OUT.part $OUT; printf 'trace: built at the point\nvalues: [set s %s set t %s set s23 %s]\nreconstruct: exit 0 elapsed %s s\n' "$S1" "$T1" "$Y1" $SECONDS > $SRC/rat_done_ampE_$PT.txt; } || RC=1
echo "$DIR $PT: exit $RC elapsed $SECONDS s size $(stat -c %s $OUT 2>/dev/null)"; [ $RC = 0 ] || tail -n 2 $LG; cd $D; rm -rf $LOC; exit $RC
