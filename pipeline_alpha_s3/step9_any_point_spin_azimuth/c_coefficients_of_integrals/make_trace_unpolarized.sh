#!/bin/bash
# make_trace_unpolarized.sh: Solves the reduction equations of one unpolarized set for general s, t, s23 and stores the steps ("trace").
# make_trace_unpolarized.sh = x485b_ampE.sh with the complete fallback chain (first success wins, recorded in rat_done): all three values set; then one
# of s, t, s23 left free; then two left free.  x485b (s free) still failed for 7 dirs, so the vanishing pivot does not depend on s.
# x485b_ampE.sh = x485_ampE.sh with a fallback: if the elimination stored in the trace has a pivot that vanishes at the point (NEGINV;
# 7/2, -2/5 lies on t (s - 1) + 1 = 0, which is no pole of K), s is left free (two variables s, d) and set by the reader.
# x485_ampE.sh <dirlist> <s1> <t1> (2026-12-23, notes 245(i)): array task i = i-th dir of <dirlist>.  Amplitude coefficients K exact in d at
# the point (s1, t1, s23 = 1/3), as at the base point (run_ratracer_amplitude_reduction_quark.sh, K_amp_sl): Ratracer trace with s, t, s23, d generic and no eps series,
# saved as kf/<dir>/E_amp.trace.gz (reused for any later point), then the values set at load-trace (x464h) and a one-variable reconstruction
# -> kf/<dir>/K_ampE_<pt>.txt.  keep = production discontinuity masters of the family + the masters placed on other families by the x419 map.
D=/path/to/workdir/detector_test/nnlo; cd $D
DIR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); F=${DIR%%_*}; S1=$2; T1=$3; PT=$(echo "${S1}_${T1}" | sed 's|/|o|g; s|-|m|g')
T=/path/to/tools; export LD_LIBRARY_PATH=$T/slurm_lib
SRC=$D/kf/$DIR; EQ=extra.eqns; FAM=AMP; OUT=$SRC/K_ampE_$PT.txt
grep -q "reconstruct: exit 0" $SRC/rat_done_ampE_$PT.txt 2>/dev/null && [ -s $OUT ] && { echo "$DIR $PT: exists"; exit 0; }
tr -d '\n ' < Kfam/${F}_sl_disc.m | grep -o '"Masters"->{[^}]*}' | grep -o "$F\[[-0-9,]*\]" | sed 's/^/CO[*,/; s/$/]/' > $SRC/keep_E.txt
grep "^$F|" logs_x01/family_lists/shared_masters.txt | cut -d'|' -f2 | sort -u | sed "s/.*/CO[*,$F[&]]/" >> $SRC/keep_E.txt
sort -u -o $SRC/keep_E.txt $SRC/keep_E.txt; [ -s $SRC/keep_E.txt ] || { echo "$DIR: no keep patterns"; exit 1; }
NIDX=$(head -c 400 $SRC/$EQ | grep -o "^$FAM\[[0-9,]*\]" | head -1 | tr -cd , | wc -c); NIDX=$((NIDX+1))
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${DIR}_ampE; mkdir -p $LOC
cd $LOC; export TMPDIR=$LOC; SECONDS=0
if [ -s $SRC/E_amp.trace.gz ]; then cp $SRC/E_amp.trace.gz .; echo "trace: reused" > $SRC/rat_done_ampE_$PT.txt
else
  for f in $SRC/input_kira/$F/*.kira.gz; do zcat $f; echo; done > sys.eqns
  cp $SRC/$EQ .; cp $SRC/keep_E.txt keep.txt
  $T/ratracer/ratracer define-family $F --indices=9 define-family $FAM --indices=$NIDX \
    load-equations sys.eqns load-equations $EQ solve-equations \
    choose-equation-outputs --family=$FAM keep-outputs keep.txt optimize finalize \
    list-outputs --to=$SRC/outs_ampE.txt save-trace E_amp.trace.gz > $SRC/rat_trace_ampE.out 2>&1; RC=$?
  echo "trace: exit $RC elapsed $SECONDS s size $(stat -c %s E_amp.trace.gz 2>/dev/null)" > $SRC/rat_done_ampE_$PT.txt
  [ $RC = 0 ] && [ -s E_amp.trace.gz ] || { cat $SRC/rat_done_ampE_$PT.txt; tail -3 $SRC/rat_trace_ampE.out; cd $D; rm -rf $LOC; exit 1; }
  cp E_amp.trace.gz $SRC/E_amp.trace.gz.part && mv $SRC/E_amp.trace.gz.part $SRC/E_amp.trace.gz
fi
SECONDS=0; RC=1
for TRY in "set s $S1 set t $T1 set s23 1/3|" "set t $T1 set s23 1/3|" "set s $S1 set s23 1/3|" "set s $S1 set t $T1|" "set s23 1/3|" "set s $S1|" "set t $T1|"; do
  V=${TRY%%|*}; O=${TRY#*|}; rm -f $OUT
  $T/ratracer/ratracer $V load-trace E_amp.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem $O --to=$OUT > $SRC/rat_rec_ampE_$PT.out 2>&1; RC=$?
  [ $RC = 0 ] && [ -s $OUT ] && { echo "values: [$V] options: [$O]" >> $SRC/rat_done_ampE_$PT.txt; break; }; done
echo "reconstruct: exit $RC elapsed $SECONDS s" >> $SRC/rat_done_ampE_$PT.txt
echo "$DIR $PT: $(tr '\n' ' ' < $SRC/rat_done_ampE_$PT.txt) outputs $(wc -l < $SRC/outs_ampE.txt 2>/dev/null) size $(stat -c %s $OUT 2>/dev/null)"
cd $D; rm -rf $LOC; exit $RC
