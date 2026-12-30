#!/bin/bash
# y88_presel.sh = y81b_presel.sh with the cut imposed first (y88b_cut.awk; notes of 2026-12-24 09:00): the integrals of the set without a cut
# set among their positive lines vanish and are left out of the targets, and every term on such an integral is removed from the old
# exports before Kira reads them (F30: 91 % of the equations hold no cut integral, 8 % of the terms are on cut integrals).  Supplement in
# kf/<F>_<tag>v, selection in kf/<F>_<tag>s as before.
# y81b_presel.sh = y81_presel.sh with an empty supplement accepted (see the comment at the supplement step; F128 h1).
# y81_presel.sh = y76_presel.sh with y81_pre.py (no margin) and the supplement in kf/<F>_<tag>y (kf/<F>_<tag>x holds supplements of
# the old rule); the selection stays in kf/<F>_<tag>s, where the row task of y69_rows.sh looks for it.
# y76_presel.sh <famlist> <tag> <sets, comma separated, e.g. qq_HH,qqbar_HH> (2026-12-24): the Kira part of y69_rows.sh (supplement and
# selection, directories kf/<F>_<tag>x and kf/<F>_<tag>s) made from the integral lists of y76_keys.wls instead of the amplitude
# equations, so that it runs while the family sums run.  The targets are a superset of the integrals of the later amplitude equations
# (the sums can only remove integrals), so the row task of y69_rows.sh finds the selected system and goes straight to the trace.
# Array task i = i-th family.  The row array of the tag must wait for this array (afterany).
D=/path/to/workdir/detector_test/nnlo; cd $D; module load mathematica/15.0
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TAG=$2; SETS=$3; DIR=${F}_$TAG; SRC=$D/kf/$DIR; KD=${DIR}s
B=; for e in $F ${F}_g1 ${F}_g2 ${F}_g1s3 ${F}_g2s3 ${F}_g2q; do [ -d kf/$e/config ] && [ -d kf/$e/sectormappings ] && { B=$e; break; }; done
[ -n "$B" ] || { echo "$DIR: no configuration of the family"; exit 1; }
mkdir -p $SRC; [ -e $SRC/sectormappings ] || ln -s $(readlink -f kf/$B/sectormappings) $SRC/sectormappings
for S in ${SETS//,/ }; do [ "$(ls allch_e/keys_$S/b*.txt 2> /dev/null | wc -l)" = 16 ] || { echo "$DIR: keys of $S incomplete"; exit 1; }; done
cat $(for S in ${SETS//,/ }; do echo allch_e/keys_$S/b*.txt; done) | grep "^$F\[" | sort -u > $SRC/pre_all.txt
[ -s $SRC/pre_all.txt ] || { echo "$DIR: the family does not occur in $SETS"; exit 0; }
awk 'NF {print $1}' kf/$B/sectormappings/$F/nonTrivialSector > $SRC/nts.txt
CUTS=$(grep "^$F " logs_x01/x269b_tmp/gcuts.txt | cut -d' ' -f4-); [ -n "$CUTS" ] || { echo "$DIR: no cut sets of the family"; exit 1; }
python3 -I y76_live.py $SRC/pre_all.txt $SRC/nts.txt > $SRC/pre_live.txt
awk -v fam=$F -v cuts="$CUTS" -f y88b_cut.awk $SRC/pre_live.txt | grep . > $SRC/pre.eqns
echo "$DIR: integrals in non-trivial sectors $(wc -l < $SRC/pre_live.txt), with a cut ($CUTS) $(wc -l < $SRC/pre.eqns)"
[ -s $SRC/pre.eqns ] || { echo "$DIR: no integral in a non-trivial sector"; exit 0; }
tr -d '\n ' < Kfam/${F}_sl_disc.m | grep -o '"Masters"->{[^}]*}' | grep -o "$F\[[-0-9,]*\]" | sed 's/^/CO[*,/; s/$/]/' > $SRC/keep_E.txt
grep "^$F|" logs_x01/x269b_tmp/x419_map_all.txt | cut -d'|' -f2 | sort -u | sed "s/.*/CO[*,$F[&]]/" >> $SRC/keep_E.txt
sort -u -o $SRC/keep_E.txt $SRC/keep_E.txt; [ -s $SRC/keep_E.txt ] || { echo "$DIR: no keep patterns"; exit 1; }
echo "$DIR: integrals in the sets $(wc -l < $SRC/pre_all.txt), in non-trivial sectors $(wc -l < $SRC/pre.eqns), keep list $(wc -l < $SRC/keep_E.txt)"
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
    python3 -I y81_pre.py $F kf/$SD $SRC/pre.eqns $SRC/keep_E.txt --specs $JOBS > kf/$SD/pre.out; RC=$?; cat kf/$SD/pre.out
    if [ $RC = 0 ]; then
      bash run_kinput.sh kf/$SD 2> /dev/null
      if ! ls kf/$SD/input_kira/$F/*.kira.gz > /dev/null 2>&1; then
        # y81b: Kira writes no export when every supplement target is a master of its own seed range ("No integrals to reduce"): the
        # supplement is empty, the selection goes on with the old exports; such an integral stays as a master of the rows, and the
        # guard of the row step flags it if it is a cut integral outside the keep list.
        if grep -q 'No integrals to reduce' kf/$SD/kira.out; then echo "$SD: supplement empty (its targets are masters of their seed range): $(tr '\n' ' ' < kf/$SD/targets | cut -c1-300)"; rmdir kf/$SD/input_kira/$F kf/$SD/input_kira 2> /dev/null
        else echo "$SD: supplement export failed: $(head -1 kf/$SD/done.txt)"; rmdir kf/$SD/input_kira/$F kf/$SD/input_kira 2> /dev/null; exit 1; fi
      else
      echo "$SD: supplement $(head -1 kf/$SD/done.txt); $(sed 's/\x1b\[[0-9;]*m//g' kf/$SD/kira.out | grep -i 'length of mandatory\|Number of selected equations to reduce: [1-9]' | tr '\n' ';')"
      fi
    elif [ $RC != 3 ]; then echo "$SD: y81_pre failed"; exit 1; fi
    echo "pre $RC" > kf/$SD/done_pre.txt
  fi
  EXPS=" $(tr '\n' ' ' < kf/$SD/exports.txt)"; ls kf/$SD/input_kira/$F/*.kira.gz > /dev/null 2>&1 && EXPS="$EXPS $SD"
  # (2) selection: old exports and supplement read by Kira as a user-defined system, targets = block integrals and keep list
  T=/path/to/home/polarized_sidis_n3lo/.tools; export FERMATPATH=$T/Ferl7/fer64
  LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/ksel_$DIR; mkdir -p $LOC/run
  ( cd $LOC/run || exit 1
    for e in $EXPS; do for f in $D/kf/$e/input_kira/$F/*.kira.gz; do zcat $f; echo; done; done | awk -v fam=$F -v cuts="$CUTS" -v stat=$D/kf/$KD/cut.txt -f $D/y88b_cut.awk |
      awk 'BEGIN { RS = ""; ORS = "\n\n" } { n++ } !seen[$0]++ { u++; print } END { printf "equations %d distinct %d\n", n, u > "/dev/stderr" }' > sys.kira 2> $D/kf/$KD/dedup.txt
    cp -r $D/kf/$B/config .; cat $SRC/pre.eqns $SRC/keep_E.txt | grep -o "$F\[[-0-9,]*\]" | sort -u > targets; cp targets $D/kf/$KD/targets
    printf 'jobs:\n  - reduce_user_defined_system:\n      input_system: {files: [sys.kira], otf: true, config: true}\n      select_integrals:\n        select_mandatory_list:\n          - [%s, targets]\n      run_initiate: input\n      integral_ordering: 2\n' $F > job.yaml
    cp job.yaml $D/kf/$KD/job_sel.yaml; SECONDS=0
    $T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $D/kf/$KD/kira.out 2>&1; echo "exit $? elapsed $SECONDS s (selection from$EXPS; $(cat $D/kf/$KD/cut.txt); $(cat $D/kf/$KD/dedup.txt))" > $D/kf/$KD/done.txt
    [ "$(find input_kira -name '*.kira.gz' | wc -l)" -gt 0 ] || exit 1
    find input_kira -name '*.kira.gz' | sort | while read f; do zcat $f; echo; done | gzip -1 > $D/kf/$KD/sel.part.gz
    mkdir -p $D/kf/$KD/input_kira/$F && mv $D/kf/$KD/sel.part.gz $D/kf/$KD/input_kira/$F/SYSTEM_${F}_sel.kira.gz ); RC=$?
  rm -rf $LOC
  [ $RC = 0 ] && ls kf/$KD/input_kira/$F/*.kira.gz > /dev/null 2>&1 || { echo "$KD: Kira selection failed: $(head -1 kf/$KD/done.txt)"; rmdir kf/$KD/input_kira/$F kf/$KD/input_kira 2> /dev/null; exit 1; }
fi
echo "$KD: $(head -1 kf/$KD/done.txt); $(sed 's/\x1b\[[0-9;]*m//g' kf/$KD/kira.out | grep -i 'length of mandatory\|Number of selected equations to reduce: [1-9]' | tr '\n' ';') export $(cat kf/$KD/input_kira/$F/*.kira.gz | wc -c) bytes"
exit 0
