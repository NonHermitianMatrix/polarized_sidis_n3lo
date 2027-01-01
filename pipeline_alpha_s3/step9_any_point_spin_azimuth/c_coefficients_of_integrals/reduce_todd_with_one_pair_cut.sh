#!/bin/bash
# reduce_todd_with_one_pair_cut.sh: Reduction with one pair of lines cut (T-odd terms).
# reduce_todd_with_one_pair_cut.sh <famlist> <tag> <fs list> <s1> <t1> <y1> (2026-12-25): rows of a set of integrals in the system of the family with
# ONE PAIR CUT (Kira option cut_propagators on the first pair of the family; list line: <family> <line> <line>).
# Use: the two-pair T-odd entries in which both loops are absorptive (sets fs_<ch>_<T>h_sm of split_todd_by_cut_pairs.wls).  The function
# Y'(pair 1) = (phase space of pair 1) x (absorptive part of the other loop outside s23) is a function on the integrals of this system:
# it vanishes without the complete pair, and Kira uses only the relabellings that keep the cut lines.  The system with all symmetries
# of the uncut family exchanges the pairs and is not valid for it (notes, 2026-12-24 11:45 and 2026-12-25).
# Steps (array task i = i-th family of <famlist>):
#   (1) AMP equations from the sums (write_amplitude_equations.wls, directory kf/<F>_<tag>, sector files of the uncut family);
#   (2) Kira job with the integrals of these equations as targets (write_kira_job.py, own seeds only) in kf/<F>_<tag>k, whose configuration
#       is the family's with the line cut_propagators added; export by run_kira_export_ibp_system.sh;
#   (3) Ratracer on this export and the AMP equations, all masters kept: trace E_amp.trace.gz, masters_amp.txt, rows K_ampE_<pt>.txt.
D=/path/to/workdir/detector_test/nnlo; cd $D; module load mathematica/15.0
set -- "$@"; L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); F=$(echo $L | cut -d' ' -f1); C1=$(echo $L | cut -d' ' -f2); C2=$(echo $L | cut -d' ' -f3)
TAG=$2; FS=$3; S1=$4; T1=$5; Y1=$6; DIR=${F}_$TAG; SRC=$D/kf/$DIR; KD=${DIR}k
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
[ -n "$F" ] && [ -n "$C1" ] && [ -n "$C2" ] || { echo "task $SLURM_ARRAY_TASK_ID: no list line"; exit 1; }
has=0; for fs in ${FS//,/ }; do [ -s allch_e/$fs/$F.m ] && has=1; done; [ $has = 1 ] || { echo "$F: no family sum in $FS"; exit 0; }
B=; for e in $F ${F}_g1 ${F}_g2; do [ -d kf/$e/config ] && [ -d kf/$e/sectormappings ] && { B=$e; break; }; done
[ -n "$B" ] || { echo "$DIR: no configuration of the family"; exit 1; }
if ! grep -q AMP $SRC/extra.eqns 2> /dev/null; then
  mkdir -p $SRC; [ -e $SRC/sectormappings ] || ln -s $(readlink -f kf/$B/sectormappings) $SRC/sectormappings
  GF_TAG=_$TAG GF_FS=$FS WolframKernel -noprompt -script write_amplitude_equations.wls $F > $SRC/x88.out 2>&1 || { echo "$DIR: setup failed: $(tail -2 $SRC/x88.out | tr '\n' ' ')"; exit 1; }
  grep -q AMP $SRC/extra.eqns || { echo "$DIR: no AMP equation ($(tail -3 $SRC/x88.out | head -1))"; exit 0; }
fi
echo "$DIR: $(grep 'AMP equations' $SRC/x88.out); integrals $(grep -o "$F\[[-0-9,]*\]" $SRC/extra.eqns | sort -u | wc -l)"
if ! ls kf/$KD/input_kira/$F/*.kira.gz > /dev/null 2>&1; then
  mkdir -p kf/$KD; rm -rf kf/$KD/config; cp -r kf/$B/config kf/$KD/
  Y=kf/$KD/config/integralfamilies.yaml
  grep -q cut_propagators $Y && { echo "$KD: the configuration of kf/$B already has cut lines"; exit 1; }
  sed -i "s/^\( *\)top_level_sectors: .*/&\n\1cut_propagators: [$C1, $C2]/" $Y
  [ "$(grep -c "cut_propagators: \[$C1, $C2\]" $Y)" = 1 ] || { echo "$KD: cut line not written"; exit 1; }
  python3 -I write_kira_job.py $F kf/$KD $SRC/extra.eqns || { echo "$KD: no Kira job"; exit 1; }
  bash run_kira_export_ibp_system.sh kf/$KD 2> /dev/null
  ls kf/$KD/input_kira/$F/*.kira.gz > /dev/null 2>&1 || { echo "$KD: Kira export failed: $(head -1 kf/$KD/done.txt); $(sed 's/\x1b\[[0-9;]*m//g' kf/$KD/kira.out | tail -3 | tr '\n' ' ')"; rmdir kf/$KD/input_kira/$F kf/$KD/input_kira 2> /dev/null; exit 1; }
fi
echo "$KD: $(head -1 kf/$KD/done.txt); $(sed 's/\x1b\[[0-9;]*m//g' kf/$KD/kira.out | grep -i 'length of mandatory\|Number of selected equations to reduce: [1-9]\|cut' | head -6 | tr '\n' ';') export $(cat kf/$KD/input_kira/$F/*.kira.gz | wc -c) bytes"
T=/path/to/tools; export LD_LIBRARY_PATH=$T/slurm_lib
OUT=$SRC/K_ampE_$PT.txt; DONE=$SRC/rat_done_ampE_$PT.txt
NIDX=$(head -c 400 $SRC/extra.eqns | grep -o "^AMP\[[0-9,]*\]" | head -1 | tr -cd , | wc -c); NIDX=$((NIDX+1))
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/kf_${DIR}_cut; mkdir -p $LOC
( cd $LOC; export TMPDIR=$LOC; SECONDS=0
  for f in $D/kf/$KD/input_kira/$F/*.kira.gz; do zcat $f; echo; done > sys.eqns; cp $SRC/extra.eqns .
  $T/ratracer/ratracer define-family $F --indices=9 define-family AMP --indices=$NIDX \
    load-equations sys.eqns load-equations extra.eqns solve-equations \
    show-equation-masters --family=AMP choose-equation-outputs --family=AMP optimize finalize \
    list-outputs --to=$SRC/outs_ampE.txt save-trace E_amp.trace.gz > $SRC/rat_trace_ampE.out 2>&1; RC=$?
  echo "trace: exit $RC elapsed $SECONDS s size $(stat -c %s E_amp.trace.gz 2> /dev/null)" > $DONE
  [ $RC = 0 ] && [ -s E_amp.trace.gz ] || exit 1
  cp E_amp.trace.gz $SRC/E_amp.trace.gz.part && mv $SRC/E_amp.trace.gz.part $SRC/E_amp.trace.gz
  grep -o "$F\[[-0-9,]*\]" $SRC/rat_trace_ampE.out | sort -u > $SRC/masters_amp.txt
  SECONDS=0; rm -f out.txt
  $T/ratracer/ratracer set s $S1 set t $T1 set s23 $Y1 load-trace E_amp.trace.gz reconstruct --threads=${SLURM_CPUS_PER_TASK:-1} --inmem --to=out.txt > $SRC/rat_rec_K_ampE_$PT.out 2>&1; RC=$?
  [ $RC = 0 ] && [ -s out.txt ] && cp out.txt $OUT.part && mv $OUT.part $OUT
  echo "reconstruct: exit $RC elapsed $SECONDS s" >> $DONE; exit $RC ); RC=$?
rm -rf $LOC
echo "$DIR $PT: $(tr '\n' ' ' < $DONE) masters $(wc -l < $SRC/masters_amp.txt 2> /dev/null) outputs $(wc -l < $SRC/outs_ampE.txt 2> /dev/null) size $(stat -c %s $OUT 2> /dev/null)"
echo "$DIR masters: $(tr '\n' ' ' < $SRC/masters_amp.txt)"
exit $RC
