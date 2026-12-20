#!/bin/bash
# run_ratracer_reduction_at_point_no_optimize.sh (2026-12-18, notes item 246) = run_ratracer_amplitude_reduction_gluon.sh without "optimize" and without the scan options: with s, t and s23 all set
# the optimized trace aborts in finalize (ratbox.h:561, F7); checked on F7 (x254_rattest.sh): trace 63 s, reconstruction in d 2 s.
# run_ratracer_amplitude_reduction_quark.sh <fam> [der]: Ratracer on kf/<fam>: exported IBP system + AMP equations (x88) -> kf/<fam>/K_amp.txt (item 159);
#   with "der": + DER equations (x90, d/ds23 of the masters) -> kf/<fam>/K_der.txt (item 161)
#   slice (item 74(b)): RAT_SET="set s 3 set t -1/2" RAT_SUF=_sl -> s, t fixed before the equations are traced; FireFly then
#   reconstructs in s23 and d only; outputs K_<tag>_sl.txt etc.
T=/u/home/r/rushil/polarized_sidis_n3lo/.tools; export LD_LIBRARY_PATH=$T/slurm_lib
[ -n "$GF_TAG" ] || { echo "GF_TAG not set"; exit 2; }
F=$1; SRC=/u/scratch/r/rushil/detector_test/nnlo/kf/$F$GF_TAG   # run_ratFg (2026-12-18, item 245): directory with the tag, family name without
if [ "$2" = der ]; then EQ=der.eqns; FAM=DER; TAG=der; else EQ=extra.eqns; FAM=AMP; TAG=amp; fi
NIDX=$(head -c 400 $SRC/$EQ | grep -o "^$FAM\[[0-9,]*\]" | head -1 | tr -cd , | wc -c); NIDX=$((NIDX+1))   # AMP[i] or AMP[h,t,u]
SUF=${RAT_SUF:-}; TAG=$TAG$SUF
rm -f $SRC/K_$TAG.txt $SRC/rat_done_$TAG.txt   # no stale result from an earlier pass
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${F}${GF_TAG}_$TAG; mkdir -p $LOC && cd $LOC || exit 1
export TMPDIR=$LOC
for f in $SRC/input_kira/$F/*.kira.gz; do zcat $f; echo; done > sys.eqns
cp $SRC/$EQ .
SECONDS=0
$T/ratracer/ratracer ${RAT_SET:-} define-family $F --indices=9 define-family $FAM --indices=$NIDX \
   load-equations sys.eqns load-equations $EQ solve-equations \
   show-equation-masters --family=$FAM choose-equation-outputs --family=$FAM finalize stat save-trace $TAG.trace.gz \
   > $SRC/rat_trace_$TAG.out 2>&1
echo "trace: exit $? elapsed $SECONDS s" > $SRC/rat_done_$TAG.txt
SECONDS=0
$T/ratracer/ratracer load-trace $TAG.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --to=$SRC/K_$TAG.txt > $SRC/rat_rec_$TAG.out 2>&1
echo "reconstruct: exit $? elapsed $SECONDS s" >> $SRC/rat_done_$TAG.txt
rm -rf $LOC
