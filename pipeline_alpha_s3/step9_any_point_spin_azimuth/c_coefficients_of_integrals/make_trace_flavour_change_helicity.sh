#!/bin/bash
# make_trace_flavour_change_helicity.sh: The same with longitudinal polarization.
# make_trace_flavour_change_helicity.sh <"pt1" ..> (2026-12-27) = make_trace_flavour_change.sh for the helicity block of q -> q', q -> qbar': rows kf/<F>_qoh from fs_qoh_HH_sm with the
# IBP export of the helicity quark sets (kf/<F>_h1s).  Array task i = i-th family of fams_all.txt.
D=/path/to/workdir/detector_test/nnlo; cd $D; module load mathematica/15.0
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" fams_all.txt); SRC=$D/kf/${F}_qoh
[ -s allch_e/fs_qoh_HH_sm/$F.m ] || { echo "$F: no family sum"; exit 0; }
mkdir -p $SRC/sectormappings; [ -e $SRC/sectormappings/$F ] || ln -s $D/kf/$F/sectormappings/$F $SRC/sectormappings/$F
if [ ! -s $SRC/amp_map.m ]; then
  WolframKernel -noprompt -script write_amplitude_equations_transversity.wls $F 2 qoh_HH_sm qoh > $SRC/setup2.out 2>&1; RC=$?
  [ $RC = 3 ] && { echo "$F: $(tail -1 $SRC/setup2.out)"; exit 0; }; [ $RC = 0 ] || { echo "$F: setup failed"; exit 1; }; fi
tr -d '\n ' < Kfam/${F}_sl_disc.m | grep -o '"Masters"->{[^}]*}' | grep -o "$F\[[-0-9,]*\]" | sed 's/^/CO[*,/; s/$/]/' > $SRC/keep_E.txt
grep "^$F|" logs_x01/family_lists/shared_masters.txt | cut -d'|' -f2 | sort -u | sed "s/.*/CO[*,$F[&]]/" >> $SRC/keep_E.txt
sort -u -o $SRC/keep_E.txt $SRC/keep_E.txt; R=0
for P in "$@"; do bash make_trace_polarized.sh $F ${F}_qoh ${F}_qoh $P ${F}_h1s || R=1; done; exit $R
