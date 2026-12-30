#!/bin/bash
# y02_st4.sh <list> <fam|dir> (2026-12-23, notes 245(i)): the exact pieces with s, t AND s23 symbolic (and d), i.e. x506 without "set s23 1/3",
# reconstructed in the four variables (s, t, s23, d) from the saved generic traces (no new trace):
#   fam: kf/<F>/E_dt, E_ds, E_ds23 .trace.gz -> kf/<F>/K_dtE_st4.txt, K_dsE_st4.txt, K_dyE_st4.txt   (B_t, B_s, B_s23)
#   dir: kf/<dir>/E_amp.trace.gz            -> kf/<dir>/K_ampE_st4.txt                             (K)
# done files kf/<..>/rat_done_<output name>.txt ("reconstruct: exit 0 ...").  Finished outputs are skipped.
D=/path/to/workdir/detector_test/nnlo; cd $D
X=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); [ -n "$X" ] || exit 0; T=/path/to/home/polarized_sidis_n3lo/.tools; export LD_LIBRARY_PATH=$T/slurm_lib
SRC=$D/kf/$X; R=0
for TR in $( [ "$2" = fam ] && echo "E_dt E_ds E_ds23" || echo "E_amp" ); do
  N=$(echo $TR | sed 's/E_ds23/K_dyE_st4/; s/E_dt/K_dtE_st4/; s/E_ds/K_dsE_st4/; s/E_amp/K_ampE_st4/'); OUT=$SRC/$N.txt; DONE=$SRC/rat_done_$N.txt
  grep -q "reconstruct: exit 0" $DONE 2>/dev/null && [ -s $OUT ] && { echo "$X $N: exists"; continue; }
  [ -s $SRC/$TR.trace.gz ] || { echo "$X: no trace $TR.trace.gz"; R=1; continue; }
  LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${X}_$N; mkdir -p $LOC
  ( cd $LOC; export TMPDIR=$LOC; cp $SRC/$TR.trace.gz .; SECONDS=0
    $T/ratracer/ratracer load-trace $TR.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --to=$N.txt > $SRC/rat_rec_$N.out 2>&1; RC=$?
    [ $RC = 0 ] && [ -s $N.txt ] && cp $N.txt $OUT.part && mv $OUT.part $OUT
    echo "reconstruct: exit $RC elapsed $SECONDS s" > $DONE; exit $RC ) || R=1
  rm -rf $LOC; echo "$X $N: $(cat $DONE) size $(stat -c %s $OUT 2>/dev/null)"
done
exit $R
