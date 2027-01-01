#!/bin/bash
# reduce_polarized_set.sh: Kira reduction of the integrals of one polarized set, then the trace.
# reduce_polarized_set.sh (2026-12-24) = y65_rows.sh with the integrals of the keep list (production masters and discontinuity masters) added to
# the targets.  Reason: with the block's integrals alone Kira reduces to ITS masters, and where these differ from the production list
# (F100: dot on line 7 instead of line 8 in two sectors) the selected system has no equation between the two, the row keeps Kira's
# master and the restriction to the production masters drops it (guard: F100_l1 [1,1,0,1,1,1,2,1,0]).  With the production masters as
# targets their reduction to Kira's masters is in the system, and Ratracer, which eliminates in its own order, again ends on the
# production list.  Export directory kf/<F>_<tag>m (kf/<F>_<tag>k of y65 is not used).
# y65_rows.sh <famlist> <tag> <fs list> <s1> <t1> <y1> [<spec suffixes, default 0,g1,g2>] (2026-12-24) = y24b_rows.sh with the block's
# OWN IBP system instead of the union of the existing exports.  Array task i = i-th family of <famlist>.
# Why: (1) the union does not reduce every integral of the polarized blocks (y16b_guard.py l1: 11 of 35 directories lose cut integrals);
# (2) the exports were written with a target line that Kira does not read (- "targets"; its log: "length of mandatory list: 2398878"
# for F17_g2 with 19576 targets), so each export reduces every integral of its seed ranges, the union has 1 to 5 million independent
# equations and Ratracer, which solves everything it is given, needs more than 180 GB for the larger families.
# Here: Kira job with the block's integrals as targets in the form Kira reads (write_kira_job.py), export in kf/<F>_<tag>k, then make_trace_polarized.sh
# on this export alone (trace generic in s, t, s23, d saved; rows at the point).  REDO=1: results of the union run in kf/<F>_<tag>
# are moved to kf/<F>_<tag>/union first, and the new rows are compared with them.
D=/path/to/workdir/detector_test/nnlo; cd $D; module load mathematica/15.0
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TAG=$2; FS=$3; S1=$4; T1=$5; Y1=$6; SPX=${7:-0,g1,g2}; DIR=${F}_$TAG; SRC=$D/kf/$DIR; KD=${DIR}m
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
has=0; for fs in ${FS//,/ }; do [ -s allch_e/$fs/$F.m ] && has=1; done; [ $has = 1 ] || { echo "$F: no family sum in $FS"; exit 0; }
B=; for e in $F ${F}_g1 ${F}_g2 ${F}_g1s3 ${F}_g2s3 ${F}_g2q; do [ -d kf/$e/config ] && [ -d kf/$e/sectormappings ] && { B=$e; break; }; done
[ -n "$B" ] || { echo "$DIR: no configuration of the family"; exit 1; }
if ! grep -q AMP $SRC/extra.eqns 2> /dev/null; then
  mkdir -p $SRC
  [ -e $SRC/sectormappings ] || ln -s $(readlink -f kf/$B/sectormappings) $SRC/sectormappings
  GF_TAG=_$TAG GF_FS=$FS WolframKernel -noprompt -script write_ratracer_equations_gluon.wls $F > $SRC/x88.out 2>&1 || { echo "$DIR: setup failed: $(tail -2 $SRC/x88.out | tr '\n' ' ')"; exit 1; }
  grep -q AMP $SRC/extra.eqns || { echo "$DIR: no AMP equation ($(tail -3 $SRC/x88.out | head -1))"; exit 0; }
  tr -d '\n ' < Kfam/${F}_sl_disc.m | grep -o '"Masters"->{[^}]*}' | grep -o "$F\[[-0-9,]*\]" | sed 's/^/CO[*,/; s/$/]/' > $SRC/keep_E.txt
  grep "^$F|" logs_x01/family_lists/shared_masters.txt | cut -d'|' -f2 | sort -u | sed "s/.*/CO[*,$F[&]]/" >> $SRC/keep_E.txt
  sort -u -o $SRC/keep_E.txt $SRC/keep_E.txt; [ -s $SRC/keep_E.txt ] || { echo "$DIR: no keep patterns"; exit 1; }
fi
if [ "$REDO" = 1 ] && [ "$(cat $SRC/sources.txt 2> /dev/null)" != "$DIR | $KD" ]; then
  O=$SRC/union; [ -e $O ] && O=$SRC/own_k; [ -e $O ] && O=$SRC/old_$SLURM_JOB_ID; mkdir $O
  for f in E_amp.trace.gz K_ampE_$PT.txt rat_done_ampE_$PT.txt masters_amp.txt outs_ampE.txt rat_trace_ampE.out rat_rec_K_ampE_$PT.out dedup.txt sources.txt; do [ -e $SRC/$f ] && mv $SRC/$f $O/; done
fi
if ! ls kf/$KD/input_kira/$F/*.kira.gz > /dev/null 2>&1; then
  mkdir -p kf/$KD; rm -rf kf/$KD/config; cp -r kf/$B/config kf/$KD/
  JOBS=; for x in ${SPX//,/ }; do e=${F}_$x; [ $x = 0 ] && e=$F; [ -s kf/$e/job.yaml ] && JOBS="$JOBS kf/$e/job.yaml"; done
  python3 -I write_kira_job.py $F kf/$KD $SRC/extra.eqns $SRC/keep_E.txt --specs $JOBS || { echo "$KD: no Kira job"; exit 1; }
  bash run_kira_export_ibp_system.sh kf/$KD 2> /dev/null
  ls kf/$KD/input_kira/$F/*.kira.gz > /dev/null 2>&1 || { echo "$KD: Kira export failed: $(head -1 kf/$KD/done.txt)"; rmdir kf/$KD/input_kira/$F kf/$KD/input_kira 2> /dev/null; exit 1; }
fi
echo "$KD: $(head -1 kf/$KD/done.txt); $(sed 's/\x1b\[[0-9;]*m//g' kf/$KD/kira.out | grep -i 'length of mandatory\|Number of selected equations to reduce: [1-9]' | tr '\n' ';') export $(cat kf/$KD/input_kira/$F/*.kira.gz | wc -c) bytes"
bash make_trace_polarized.sh $F $DIR $DIR $S1 $T1 $Y1 $KD; RC=$?
if [ -s $SRC/union/K_ampE_$PT.txt ] && [ -s $SRC/K_ampE_$PT.txt ]; then
  a=$(tr -d ' \n' < $SRC/K_ampE_$PT.txt | tr ';' '\n' | sort | md5sum | cut -c1-12); b=$(tr -d ' \n' < $SRC/union/K_ampE_$PT.txt | tr ';' '\n' | sort | md5sum | cut -c1-12)
  echo "$DIR: rows own system $a, union $b: $([ "$a" = "$b" ] && echo EQUAL || echo DIFFERENT); integrals before the restriction: own $(wc -l < $SRC/masters_amp.txt), union $(wc -l < $SRC/union/masters_amp.txt)"
fi
exit $RC
