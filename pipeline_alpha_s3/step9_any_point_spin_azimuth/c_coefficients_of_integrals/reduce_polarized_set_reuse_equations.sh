#!/bin/bash
# reduce_polarized_set_reuse_equations.sh: The same, but reuses the equations of step 2; only missing ones are made.
# reduce_polarized_set_reuse_equations.sh (2026-12-24) = y88_rows.sh with the setup write_amplitude_equations.wls (the cut applied inside the setup, before Together and the strings).
# y88_rows.sh = y81_rows.sh with the cut imposed first (drop_integrals_without_cut.awk, as y88_presel.sh): the amplitude equations keep only the integrals
# with a cut set among their positive lines (the full file stays as extra_all.eqns), the old exports are filtered in the same way
# before the selection, the supplement goes to kf/<F>_<tag>v, an empty supplement is accepted (y81b).
# y81_rows.sh = y69_rows.sh with find_missing_equations.py (coverage and supplement seed lines without the margin), supplement in kf/<F>_<tag>y,
# selection in kf/<F>_<tag><KSUF, default s>.
# y69_rows.sh (2026-12-24) = y68_rows.sh reading only the old exports that are needed: y69_pre.py picks the smallest set of exports
# whose seed ranges cover the block integrals (kf/<F>_<tag>x/exports.txt); the supplement covers the rest.
# y68_rows.sh <famlist> <tag> <fs list> <s1> <t1> <y1> (2026-12-24) = reduce_polarized_set.sh with the block's system SELECTED from the existing
# exports instead of generated again.  Reason: Kira's time is the generation of the seeds (y65b, tag l1 on 2 cores: 2 to 20 minutes for
# small families; the gg exports took 50 minutes at the median and up to 7.5 hours on 8 cores), while the old exports already hold the
# equations of all their seed ranges and Kira reads them back at about 1500 equations per second.
#   (1) y68_pre.py: the block integrals outside the old seed ranges; if there are any, a Kira job with these as targets and seeds from
#       them alone (kf/<F>_<tag>x): the supplement;
#   (2) old exports + supplement as a user-defined system, targets = block integrals + keep list, run_initiate: input: the selected
#       system, stored as one file in kf/<F>_<tag>s/input_kira/<F>/;
#   (3) make_trace_polarized.sh on this system (trace generic, rows at the point).
# OSUF=<x>: rows go to kf/<F>_<tag><x> (nothing in kf/<F>_<tag> is touched) and are compared with the rows there.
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
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TAG=$2; FS=$3; S1=$4; T1=$5; Y1=$6; SPX=${7:-0,g1,g2}; DIR=${F}_$TAG; SRC=$D/kf/$DIR; KD=${DIR}${KSUF:-s}; ODIR=$DIR$OSUF
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
has=0; for fs in ${FS//,/ }; do [ -s allch_e/$fs/$F.m ] && has=1; done; [ $has = 1 ] || { echo "$F: no family sum in $FS"; exit 0; }
B=; for e in $F ${F}_g1 ${F}_g2 ${F}_g1s3 ${F}_g2s3 ${F}_g2q; do [ -d kf/$e/config ] && [ -d kf/$e/sectormappings ] && { B=$e; break; }; done
[ -n "$B" ] || { echo "$DIR: no configuration of the family"; exit 1; }
if ! grep -q AMP $SRC/extra.eqns 2> /dev/null; then
  mkdir -p $SRC
  [ -e $SRC/sectormappings ] || ln -s $(readlink -f kf/$B/sectormappings) $SRC/sectormappings
  GF_TAG=_$TAG GF_FS=$FS WolframKernel -noprompt -script write_amplitude_equations.wls $F > $SRC/x88.out 2>&1 || { echo "$DIR: setup failed: $(tail -2 $SRC/x88.out | tr '\n' ' ')"; exit 1; }
  grep -q AMP $SRC/extra.eqns || { echo "$DIR: no AMP equation ($(tail -3 $SRC/x88.out | head -1))"; exit 0; }
  tr -d '\n ' < Kfam/${F}_sl_disc.m | grep -o '"Masters"->{[^}]*}' | grep -o "$F\[[-0-9,]*\]" | sed 's/^/CO[*,/; s/$/]/' > $SRC/keep_E.txt
  grep "^$F|" logs_x01/family_lists/shared_masters.txt | cut -d'|' -f2 | sort -u | sed "s/.*/CO[*,$F[&]]/" >> $SRC/keep_E.txt
  sort -u -o $SRC/keep_E.txt $SRC/keep_E.txt; [ -s $SRC/keep_E.txt ] || { echo "$DIR: no keep patterns"; exit 1; }
fi
CUTS=$(grep "^$F " logs_x01/family_lists/cut_sets.txt | cut -d' ' -f4-); [ -n "$CUTS" ] || { echo "$DIR: no cut sets of the family"; exit 1; }
if [ ! -e $SRC/extra_all.eqns ]; then
  awk -v fam=$F -v cuts="$CUTS" -v stat=$SRC/cut_amp.txt -f drop_integrals_without_cut.awk $SRC/extra.eqns > $SRC/extra.cut && mv $SRC/extra.eqns $SRC/extra_all.eqns && mv $SRC/extra.cut $SRC/extra.eqns
  echo "$DIR: amplitude equations: $(cat $SRC/cut_amp.txt)"
fi
if [ "$REDO" = 1 ] && [ -z "$OSUF" ] && [ "$(cat $SRC/sources.txt 2> /dev/null)" != "$DIR | $KD" ]; then
  O=$SRC/union; [ -e $O ] && O=$SRC/own_k; [ -e $O ] && O=$SRC/old_$SLURM_JOB_ID; mkdir $O
  for f in E_amp.trace.gz K_ampE_$PT.txt rat_done_ampE_$PT.txt masters_amp.txt outs_ampE.txt rat_trace_ampE.out rat_rec_K_ampE_$PT.out dedup.txt sources.txt; do [ -e $SRC/$f ] && mv $SRC/$f $O/; done
fi
if ! ls kf/$KD/input_kira/$F/*.kira.gz > /dev/null 2>&1; then
  mkdir -p kf/$KD; EXPS=; seen=; JOBS=
  for e in $F ${F}_g1 ${F}_g2 ${F}_g1s3 ${F}_g2s3 ${F}_g2q; do
    ls kf/$e/input_kira/$F/*.kira.gz > /dev/null 2>&1 || continue
    rp=$(readlink -f kf/$e/input_kira); case " $seen " in *" $rp "*) continue;; esac; seen="$seen $rp"; EXPS="$EXPS $e"; [ -s kf/$e/job.yaml ] && JOBS="$JOBS kf/$e/job.yaml"; done
  [ -n "$EXPS" ] && [ -n "$JOBS" ] || { echo "$DIR: no old export"; exit 1; }
  # (1) supplement: Kira generates seeds only for the block integrals outside the old seed ranges
  SD=${DIR}v
  if [ ! -s kf/$SD/done_pre.txt ] || [ ! -e kf/$SD/exports.txt ]; then
    mkdir -p kf/$SD; rm -rf kf/$SD/config; cp -r kf/$B/config kf/$SD/
    python3 -I find_missing_equations.py $F kf/$SD $SRC/extra.eqns $SRC/keep_E.txt --specs $JOBS > kf/$SD/pre.out; RC=$?; cat kf/$SD/pre.out
    if [ $RC = 0 ]; then
      bash run_kira_export_ibp_system.sh kf/$SD 2> /dev/null
      if ! ls kf/$SD/input_kira/$F/*.kira.gz > /dev/null 2>&1; then
        if grep -q 'No integrals to reduce' kf/$SD/kira.out; then echo "$SD: supplement empty (its targets are masters of their seed range)"; rmdir kf/$SD/input_kira/$F kf/$SD/input_kira 2> /dev/null
        else echo "$SD: supplement export failed: $(head -1 kf/$SD/done.txt)"; rmdir kf/$SD/input_kira/$F kf/$SD/input_kira 2> /dev/null; exit 1; fi
      fi
      echo "$SD: supplement $(head -1 kf/$SD/done.txt); $(sed 's/\x1b\[[0-9;]*m//g' kf/$SD/kira.out | grep -i 'length of mandatory\|Number of selected equations to reduce: [1-9]' | tr '\n' ';')"
    elif [ $RC != 3 ]; then echo "$SD: find_missing_equations failed"; exit 1; fi
    echo "pre $RC" > kf/$SD/done_pre.txt
  fi
  EXPS=" $(tr '\n' ' ' < kf/$SD/exports.txt)"; ls kf/$SD/input_kira/$F/*.kira.gz > /dev/null 2>&1 && EXPS="$EXPS $SD"
  # (2) selection: old exports and supplement read by Kira as a user-defined system, targets = block integrals and keep list
  T=/path/to/tools; export FERMATPATH=$T/Ferl7/fer64
  LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/ksel_$DIR; mkdir -p $LOC/run
  ( cd $LOC/run || exit 1
    for e in $EXPS; do for f in $D/kf/$e/input_kira/$F/*.kira.gz; do zcat $f; echo; done; done | awk -v fam=$F -v cuts="$CUTS" -v stat=$D/kf/$KD/cut.txt -f $D/drop_integrals_without_cut.awk |
      awk 'BEGIN { RS = ""; ORS = "\n\n" } { n++ } !seen[$0]++ { u++; print } END { printf "equations %d distinct %d\n", n, u > "/dev/stderr" }' > sys.kira 2> $D/kf/$KD/dedup.txt
    cp -r $D/kf/$B/config .; cat $SRC/extra.eqns $SRC/keep_E.txt | grep -o "$F\[[-0-9,]*\]" | sort -u > targets; cp targets $D/kf/$KD/targets
    printf 'jobs:\n  - reduce_user_defined_system:\n      input_system: {files: [sys.kira], otf: true, config: true}\n      select_integrals:\n        select_mandatory_list:\n          - [%s, targets]\n      run_initiate: input\n      integral_ordering: 2\n' $F > job.yaml
    cp job.yaml $D/kf/$KD/job_sel.yaml; SECONDS=0
    $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $D/kf/$KD/kira.out 2>&1; echo "exit $? elapsed $SECONDS s (selection from$EXPS; $(cat $D/kf/$KD/dedup.txt))" > $D/kf/$KD/done.txt
    [ "$(find input_kira -name '*.kira.gz' | wc -l)" -gt 0 ] || exit 1
    find input_kira -name '*.kira.gz' | sort | while read f; do zcat $f; echo; done | gzip -1 > $D/kf/$KD/sel.part.gz
    mkdir -p $D/kf/$KD/input_kira/$F && mv $D/kf/$KD/sel.part.gz $D/kf/$KD/input_kira/$F/SYSTEM_${F}_sel.kira.gz ); RC=$?
  rm -rf $LOC
  [ $RC = 0 ] && ls kf/$KD/input_kira/$F/*.kira.gz > /dev/null 2>&1 || { echo "$KD: Kira selection failed: $(head -1 kf/$KD/done.txt)"; rmdir kf/$KD/input_kira/$F kf/$KD/input_kira 2> /dev/null; exit 1; }
fi
echo "$KD: $(head -1 kf/$KD/done.txt); $(sed 's/\x1b\[[0-9;]*m//g' kf/$KD/kira.out | grep -i 'length of mandatory\|Number of selected equations to reduce: [1-9]' | tr '\n' ';') export $(cat kf/$KD/input_kira/$F/*.kira.gz | wc -c) bytes"
bash make_trace_polarized.sh $F $DIR $ODIR $S1 $T1 $Y1 $KD; RC=$?
if [ -n "$OSUF" ] && [ -s $SRC/K_ampE_$PT.txt ] && [ -s $D/kf/$ODIR/K_ampE_$PT.txt ]; then
  a=$(tr -d ' \n' < $D/kf/$ODIR/K_ampE_$PT.txt | tr ';' '\n' | sort | md5sum | cut -c1-12); b=$(tr -d ' \n' < $SRC/K_ampE_$PT.txt | tr ';' '\n' | sort | md5sum | cut -c1-12)
  echo "$ODIR: rows from the selection $a, rows in $DIR ($(cat $SRC/sources.txt)) $b: $([ "$a" = "$b" ] && echo EQUAL || echo DIFFERENT); integrals before the restriction $(wc -l < $D/kf/$ODIR/masters_amp.txt), $(wc -l < $SRC/masters_amp.txt)"
fi
if [ -s $SRC/union/K_ampE_$PT.txt ] && [ -s $SRC/K_ampE_$PT.txt ]; then
  a=$(tr -d ' \n' < $SRC/K_ampE_$PT.txt | tr ';' '\n' | sort | md5sum | cut -c1-12); b=$(tr -d ' \n' < $SRC/union/K_ampE_$PT.txt | tr ';' '\n' | sort | md5sum | cut -c1-12)
  echo "$DIR: rows own system $a, union $b: $([ "$a" = "$b" ] && echo EQUAL || echo DIFFERENT); integrals before the restriction: own $(wc -l < $SRC/masters_amp.txt), union $(wc -l < $SRC/union/masters_amp.txt)"
fi
exit $RC
