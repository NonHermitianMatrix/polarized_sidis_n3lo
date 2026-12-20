#!/bin/bash
# run_ratracer_numerator_basis.sh <fam> (notes item 236): run_ratracer_amplitude_reduction_quark.sh for kf/<fam>/nb.eqns (candidate numerator masters, nbgen2.py) on the slice
#   RAT_SET="set s 3 set t -1/2" -> kf/<fam>/K_nb_sl.txt, rat_done_nb_sl.txt
T=/u/home/r/rushil/polarized_sidis_n3lo/.tools; export LD_LIBRARY_PATH=$T/slurm_lib
F=$1; EQ=nb.eqns; TAG=nb_sl; SRC=/u/scratch/r/rushil/detector_test/nnlo/kf/$F
rm -f $SRC/K_$TAG.txt $SRC/rat_done_$TAG.txt
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${F}_$TAG; mkdir -p $LOC && cd $LOC || exit 1
export TMPDIR=$LOC
for f in $SRC/input_kira/$F/*.kira.gz; do zcat $f; echo; done > sys.eqns
cp $SRC/$EQ .
SECONDS=0
$T/ratracer/ratracer set s 3 set t -1/2 define-family $F --indices=9 define-family NB --indices=3 \
   load-equations sys.eqns load-equations $EQ solve-equations \
   show-equation-masters --family=NB choose-equation-outputs --family=NB optimize finalize stat save-trace $TAG.trace.gz \
   > $SRC/rat_trace_$TAG.out 2>&1
echo "trace: exit $? elapsed $SECONDS s" > $SRC/rat_done_$TAG.txt
SECONDS=0
$T/ratracer/ratracer load-trace $TAG.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --factor-scan --shift-scan --to=$SRC/K_$TAG.txt > $SRC/rat_rec_$TAG.out 2>&1
echo "reconstruct: exit $? elapsed $SECONDS s" >> $SRC/rat_done_$TAG.txt
rm -rf $LOC
