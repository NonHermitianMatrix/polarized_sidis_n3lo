#!/bin/bash
# y12g_k.sh (2026-12-23) = y12e_k.sh (rows from the union of two exports) with the value list {point, line through the point} of y12f_k.sh.
# y12e_k.sh <famlist> <tag> <suf> <s1> <t1> <y1> (2026-12-23, notes 245(i)): rows of one spin block from the UNION of two IBP systems,
# the block's own export kf/<F>_<suf>/input_kira and the UU production export kf/<F>/input_kira, in the directory kf/<F>_<suf>u.
# Reason: the own export leaves integrals with a cut unreduced in sectors that the UU system reduces completely (y16b_guard.py: 7 dirs
# of qq, 13 of qqbar, transversity); the UU export alone lacks the equations for the block's own targets.  extra.eqns, amp_map.m and the
# keep list are those of kf/<F>_<suf> (y12c_k.sh / y12d_k.sh must have run).  Output as y12c_k.sh: E_amp.trace.gz, masters_amp.txt,
# K_ampE_<pt>.txt (with the line fallback xln).
D=/path/to/workdir/detector_test/nnlo; cd $D
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TAG=$2; SUF=$3; S1=$4; T1=$5; Y1=$6; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
T=/path/to/home/polarized_sidis_n3lo/.tools; export LD_LIBRARY_PATH=$T/slurm_lib
SRC0=$D/kf/${F}_$SUF; DIR=${F}_${SUF}u; SRC=$D/kf/$DIR; OUT=$SRC/K_ampE_$PT.txt; DONE=$SRC/rat_done_ampE_$PT.txt
[ -s $SRC0/extra.eqns ] && [ -s $SRC0/keep_E.txt ] && ls $SRC0/input_kira/$F/*.kira.gz > /dev/null 2>&1 || { echo "$DIR: no finished setup in kf/${F}_$SUF"; exit 1; }
ls $D/kf/$F/input_kira/$F/*.kira.gz > /dev/null 2>&1 || { echo "$DIR: no UU export in kf/$F"; exit 1; }
grep -q "reconstruct: exit 0" $DONE 2>/dev/null && [ -s $OUT ] && { echo "$DIR $PT: exists"; exit 0; }
mkdir -p $SRC; cp $SRC0/keep_E.txt $SRC/keep_E.txt; ln -sfn $SRC0/amp_map.m $SRC/amp_map.m
if [ ! -s $SRC/E_amp.trace.gz ]; then
  NIDX=$(head -c 400 $SRC0/extra.eqns | grep -o "^AMP\[[0-9,]*\]" | head -1 | tr -cd , | wc -c); NIDX=$((NIDX+1))
  LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${DIR}_ampE; mkdir -p $LOC
  ( cd $LOC; export TMPDIR=$LOC; SECONDS=0
    for f in $SRC0/input_kira/$F/*.kira.gz $D/kf/$F/input_kira/$F/*.kira.gz; do zcat $f; echo; done > sys.eqns
    cp $SRC0/extra.eqns .; cp $SRC/keep_E.txt keep.txt
    $T/ratracer/ratracer define-family $F --indices=9 define-family AMP --indices=$NIDX \
      load-equations sys.eqns load-equations extra.eqns solve-equations \
      show-equation-masters --family=AMP choose-equation-outputs --family=AMP keep-outputs keep.txt optimize finalize \
      list-outputs --to=$SRC/outs_ampE.txt save-trace E_amp.trace.gz > $SRC/rat_trace_ampE.out 2>&1; RC=$?
    echo "trace: exit $RC elapsed $SECONDS s size $(stat -c %s E_amp.trace.gz 2>/dev/null)" > $DONE
    [ $RC = 0 ] && [ -s E_amp.trace.gz ] || exit 1
    cp E_amp.trace.gz $SRC/E_amp.trace.gz.part && mv $SRC/E_amp.trace.gz.part $SRC/E_amp.trace.gz ); RC=$?
  rm -rf $LOC; [ $RC = 0 ] || { echo "$DIR: trace failed: $(tail -2 $SRC/rat_trace_ampE.out | tr '\n' ' ')"; exit 1; }
  grep -o "$F\[[-0-9,]*\]" $SRC/rat_trace_ampE.out | sort -u > $SRC/masters_amp.txt
else echo "trace: reused" > $DONE; fi
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${DIR}_rec; mkdir -p $LOC
( cd $LOC; export TMPDIR=$LOC; cp $SRC/E_amp.trace.gz .; SECONDS=0; RC=1; set -f
  for V in "set s $S1 set t $T1 set s23 $Y1" "set s $S1+2*xln set t $T1+3*xln set s23 $Y1+5*xln"; do rm -f out.txt
    $T/ratracer/ratracer $V load-trace E_amp.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --to=out.txt > $SRC/rat_rec_K_ampE_$PT.out 2>&1; RC=$?
    [ $RC = 0 ] && [ -s out.txt ] && { cp out.txt $OUT.part && mv $OUT.part $OUT; echo "values: [$V]" >> $DONE; break; }; RC=1; done
  echo "reconstruct: exit $RC elapsed $SECONDS s" >> $DONE; exit $RC ); RC=$?
rm -rf $LOC
echo "$DIR $PT: $(tr '\n' ' ' < $DONE) masters before keep $(wc -l < $SRC/masters_amp.txt 2>/dev/null) kept outputs $(wc -l < $SRC/outs_ampE.txt 2>/dev/null) size $(stat -c %s $OUT 2>/dev/null)"
exit $RC
