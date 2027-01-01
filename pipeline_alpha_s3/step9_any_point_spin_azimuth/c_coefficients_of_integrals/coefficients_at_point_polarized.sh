#!/bin/bash
# coefficients_at_point_polarized.sh: Coefficients of all polarized sets at a point from the stored traces.
# 2026-12-25 08:15: a directory whose trace has no outputs (outs_ampE.txt empty, e.g. F10_xs, F100_bt) is skipped, not a failure.
# 2026-12-30: t1, t2 are made as well for every family without v1, v2: the assembly reads them there (dirsOf in sum_todd_at_point.wls); the
# remark "not read any more" below was wrong, a new point lacked the one-pair families and the T-odd poles did not cancel.
# coefficients_at_point_polarized.sh (2026-12-25) = y61_recon.sh with the T-odd row directories that the valid assembly reads (sum_todd_at_point.wls): v1, v2
# (integrals valued by A), w1, w2 (both loops absorptive, usual system), hz (system with pair 1 cut), cm (cut masters that are not
# stored masters); t1, t2 are not read any more.
# y61_recon.sh <famlist> <s1> <t1> <y1> (2026-12-24): array task i = i-th family.  Amplitude rows of every polarized block at a new
# point from the saved traces (kf/<F>_<suffix>/E_amp.trace.gz, generic in s, t, s23, d): the second half of y12h_k.sh, nothing else.
# Suffixes: transversity xs (qq), bt (qqbar): of <b>v, <b>u, <b> only the first that has a trace (the choice of sum_transversity_at_point);
# l1, l2, l4 (linear gluons), h1, h2 (helicity), t1, t2 (T-odd).  Output kf/<dir>/K_ampE_<pt>.txt.
D=/path/to/workdir/detector_test/nnlo; cd $D
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); S1=$2; T1=$3; Y1=$4; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
T=/path/to/tools; export LD_LIBRARY_PATH=$T/slurm_lib
DIRS=
for b in xs bt; do for x in v u ""; do [ -s kf/${F}_$b$x/E_amp.trace.gz ] && { DIRS="$DIRS ${F}_$b$x"; break; }; done; done
for x in l1 l2 l4 h1 h2 v1 v2 w1 w2 hz cm; do [ -s kf/${F}_$x/E_amp.trace.gz ] && DIRS="$DIRS ${F}_$x"; done
for n in 1 2; do [ -d kf/${F}_v$n ] || { [ -s kf/${F}_t$n/E_amp.trace.gz ] && DIRS="$DIRS ${F}_t$n"; }; done
[ -n "$ONLY_T" ] && DIRS=$(for d in $DIRS; do case $d in *_t[12]) echo $d;; esac; done)   # env ONLY_T: these rows alone
[ -n "$DIRS" ] || { echo "$F: no trace"; exit 0; }
BAD=0
for DIR in $DIRS; do SRC=$D/kf/$DIR; OUT=$SRC/K_ampE_$PT.txt; DONE=$SRC/rat_done_ampE_$PT.txt
  grep -q "reconstruct: exit 0" $DONE 2>/dev/null && [ -s $OUT ] && { echo "$DIR $PT: exists"; continue; }
  [ -e $SRC/outs_ampE.txt ] && [ ! -s $SRC/outs_ampE.txt ] && { echo "$DIR $PT: the family has no rows of this block (no outputs in the trace)"; continue; }
  echo "trace: reused" > $DONE
  LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${DIR}_rec; mkdir -p $LOC
  ( cd $LOC; export TMPDIR=$LOC; cp $SRC/E_amp.trace.gz .; SECONDS=0; RC=1; set -f
    for V in "set s $S1 set t $T1 set s23 $Y1" "set s $S1+2*xln set t $T1+3*xln set s23 $Y1+5*xln"; do rm -f out.txt
      $T/ratracer/ratracer $V load-trace E_amp.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --to=out.txt > $SRC/rat_rec_K_ampE_$PT.out 2>&1; RC=$?
      [ $RC = 0 ] && [ -s out.txt ] && { cp out.txt $OUT.part && mv $OUT.part $OUT; echo "values: [$V]" >> $DONE; break; }; RC=1; done
    echo "reconstruct: exit $RC elapsed $SECONDS s" >> $DONE; exit $RC ); RC=$?
  rm -rf $LOC; [ $RC = 0 ] || BAD=1
  echo "$DIR $PT: $(tr '\n' ' ' < $DONE) size $(stat -c %s $OUT 2>/dev/null)"
done
exit $BAD
