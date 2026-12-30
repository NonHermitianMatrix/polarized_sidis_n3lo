#!/bin/bash
# y12f_k.sh (2026-12-23) = y12d_k.sh with the value list {point, line through the point}: when a pivot of the trace vanishes at the point
# the next try is the line (two variables xln, d: about 1500 probes, measured on F13), not the settings with two or three free
# variables (13 tasks sat 3.5 h in the three-variable reconstruction with 0 outputs done after 50000-250000 probes).
# y12d_k.sh (= y12c_k.sh; the Kira export must have written system files: an export killed for memory left an empty directory and the
# rows were then built from the AMP equations alone, F30_xs 2026-12-23)
# y12c_k.sh (= y12b_k.sh with a last value set on the line point + xln (2, 3, 5), read at xln = 0 by y11c_assemble.wls)
# y12b_k.sh (= y12_k.sh, empty contributions exit 0) (= y08_xx.sh with y12_xxsetup.wls) <famlist> <tag> <suf> <s1> <t1> <y1> (2026-12-23, notes 245(i)): array task i = i-th family of <famlist>.
# Amplitude rows K of ONE spin block (family sums allch_e/fs_<tag>/, e.g. tag = qq_XX, suf = xx) on the production masters of the
# family, exact in d at the point (s1, t1, s23 = y1), in its own directory kf/<F>_<suf>/ (nothing of the UU run is changed):
#   (1) y12_xxsetup.wls stage 1: Kira job with the integrals of this block as targets (the exported systems of the UU run contain
#       only the equations needed for the UU targets), run_kinput.sh (Kira export on local disk);
#   (2) y12_xxsetup.wls stage 2: AMP equations, amp_map.m;
#   (3) Ratracer trace with s, t, s23, d generic, saved once as E_amp.trace.gz; the master list of the AMP equations BEFORE the
#       restriction to the production masters is saved in masters_amp.txt (an integral that the system does not reduce shows up there);
#   (4) values set at load-trace, one-variable reconstruction -> K_ampE_<pt>.txt (as x516_pt3.sh dir).
D=/path/to/workdir/detector_test/nnlo; cd $D; module load mathematica/15.0
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TAG=$2; SUF=$3; S1=$4; T1=$5; Y1=$6; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
T=/path/to/home/polarized_sidis_n3lo/.tools; export LD_LIBRARY_PATH=$T/slurm_lib
DIR=${F}_$SUF; SRC=$D/kf/$DIR; OUT=$SRC/K_ampE_$PT.txt; DONE=$SRC/rat_done_ampE_$PT.txt
[ -s allch_e/fs_$TAG/$F.m ] || { echo "$F: no family sum in fs_$TAG"; exit 0; }
grep -q "reconstruct: exit 0" $DONE 2>/dev/null && [ -s $OUT ] && { echo "$DIR $PT: exists"; exit 0; }
mkdir -p $SRC
if [ ! -s $SRC/E_amp.trace.gz ]; then
  if [ ! -d $SRC/input_kira/$F ]; then
    WolframKernel -noprompt -script y12_xxsetup.wls $F 1 $TAG $SUF > $SRC/y08_1.out 2>&1; RC=$?
    [ $RC = 3 ] && { echo "$DIR: $(tail -1 $SRC/y08_1.out)"; exit 0; }; [ $RC = 0 ] || { echo "$DIR: setup 1 failed"; exit 1; }
    bash run_kinput.sh kf/$DIR 2> /dev/null; ls $SRC/input_kira/$F/*.kira.gz > /dev/null 2>&1 || { echo "$DIR: Kira export failed: $(head -1 $SRC/done.txt)"; rmdir $SRC/input_kira/$F $SRC/input_kira 2> /dev/null; exit 1; }
  fi
  WolframKernel -noprompt -script y12_xxsetup.wls $F 2 $TAG $SUF > $SRC/y08_2.out 2>&1; RC=$?
  [ $RC = 3 ] && { echo "$DIR: $(tail -1 $SRC/y08_2.out)"; exit 0; }; [ $RC = 0 ] || { echo "$DIR: setup 2 failed"; exit 1; }
  tr -d '\n ' < Kfam/${F}_sl_disc.m | grep -o '"Masters"->{[^}]*}' | grep -o "$F\[[-0-9,]*\]" | sed 's/^/CO[*,/; s/$/]/' > $SRC/keep_E.txt
  grep "^$F|" logs_x01/x269b_tmp/x419_map_all.txt | cut -d'|' -f2 | sort -u | sed "s/.*/CO[*,$F[&]]/" >> $SRC/keep_E.txt
  sort -u -o $SRC/keep_E.txt $SRC/keep_E.txt; [ -s $SRC/keep_E.txt ] || { echo "$DIR: no keep patterns"; exit 1; }
  NIDX=$(head -c 400 $SRC/extra.eqns | grep -o "^AMP\[[0-9,]*\]" | head -1 | tr -cd , | wc -c); NIDX=$((NIDX+1))
  LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${DIR}_ampE; mkdir -p $LOC
  ( cd $LOC; export TMPDIR=$LOC; SECONDS=0
    for f in $SRC/input_kira/$F/*.kira.gz; do zcat $f; echo; done > sys.eqns
    cp $SRC/extra.eqns .; cp $SRC/keep_E.txt keep.txt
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
# y12b: rows that contain no production master (only integrals without a cut) are an empty contribution, not a failure
grep -q "Will keep 0 outputs" $SRC/rat_trace_ampE.out 2>/dev/null && { echo "reconstruct: none, no production master in the rows" >> $DONE; echo "$DIR $PT: no production master in the rows (empty contribution)"; exit 0; }
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${DIR}_rec; mkdir -p $LOC
( cd $LOC; export TMPDIR=$LOC; cp $SRC/E_amp.trace.gz .; SECONDS=0; RC=1; set -f
  for V in "set s $S1 set t $T1 set s23 $Y1" "set s $S1+2*xln set t $T1+3*xln set s23 $Y1+5*xln"; do rm -f out.txt
    $T/ratracer/ratracer $V load-trace E_amp.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --to=out.txt > $SRC/rat_rec_K_ampE_$PT.out 2>&1; RC=$?
    [ $RC = 0 ] && [ -s out.txt ] && { cp out.txt $OUT.part && mv $OUT.part $OUT; echo "values: [$V]" >> $DONE; break; }; RC=1; done
  echo "reconstruct: exit $RC elapsed $SECONDS s" >> $DONE; exit $RC ); RC=$?
rm -rf $LOC
echo "$DIR $PT: $(tr '\n' ' ' < $DONE) masters before keep $(wc -l < $SRC/masters_amp.txt 2>/dev/null) kept outputs $(wc -l < $SRC/outs_ampE.txt 2>/dev/null) size $(stat -c %s $OUT 2>/dev/null)"
exit $RC
