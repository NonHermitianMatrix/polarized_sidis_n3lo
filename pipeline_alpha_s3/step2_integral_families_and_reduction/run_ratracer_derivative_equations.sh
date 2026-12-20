#!/bin/bash
# run_ratracer_derivative_equations.sh <fam> <var> <tag>: run_ratracer_amplitude_reduction_quark.sh for kf/<fam>/der_<var>.eqns (x168) with RAT_SET from the environment
#   (e.g. RAT_SET="set s 3": FireFly reconstructs in t, s23 and d) -> kf/<fam>/K_<tag>.txt, rat_done_<tag>.txt (notes item 206)
T=/u/home/r/rushil/polarized_sidis_n3lo/.tools; export LD_LIBRARY_PATH=$T/slurm_lib
F=$1; EQ=der_$2.eqns; TAG=$3; SRC=/u/scratch/r/rushil/detector_test/nnlo/kf/$F
rm -f $SRC/K_$TAG.txt $SRC/rat_done_$TAG.txt
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${F}_$TAG; mkdir -p $LOC && cd $LOC || exit 1
export TMPDIR=$LOC
for f in $SRC/input_kira/$F/*.kira.gz; do zcat $f; echo; done > sys.eqns
cp $SRC/$EQ .
SECONDS=0
$T/ratracer/ratracer ${RAT_SET:-} define-family $F --indices=9 define-family DER --indices=3 \
   load-equations sys.eqns load-equations $EQ solve-equations \
   show-equation-masters --family=DER choose-equation-outputs --family=DER optimize finalize stat save-trace $TAG.trace.gz \
   > $SRC/rat_trace_$TAG.out 2>&1
echo "trace: exit $? elapsed $SECONDS s" > $SRC/rat_done_$TAG.txt
SECONDS=0
$T/ratracer/ratracer load-trace $TAG.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --factor-scan --shift-scan --to=$SRC/K_$TAG.txt > $SRC/rat_rec_$TAG.out 2>&1
echo "reconstruct: exit $? elapsed $SECONDS s" >> $SRC/rat_done_$TAG.txt
rm -rf $LOC
