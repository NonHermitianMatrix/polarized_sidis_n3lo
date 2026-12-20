#!/bin/bash
# rerun_boundary_box_rows.sh <fam> <sl|nb> <step-4 options...> (2026-12-17, notes item 244(af)): a family whose stored class -1 box row came from the old
# two-fold engine (G vanishing at an endpoint; the store entries are renamed *.2fe_wrong beforehand): step 4 again with x166y22 (inverted
# four-corner form), the original options; if every row is consistent the constants are installed (old files kept as *.pre_b1inv), then
# the carry to the numerator basis (nb: x202b) and the 240-digit transport with tag v240 (old file kept as .v240_pre_b1inv).
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; F=$1; mode=$2; shift 2
touch logs_x01/x335_$F.start
WolframKernel -noprompt -script boundary_constants_from_regions.wls $F "$@" > logs_x01/x166y22_$F.log 2>&1
c=$(tr -d '"' < logs_x01/x166y22_$F.log | grep -a -o "consistency of all [0-9]* rows, per order (max |residual|): {[^}]*}" | tail -1)
echo "$F: $c"
[ Kfam/${F}_sl_c166r.m -nt logs_x01/x335_$F.start ] || { echo "$F: no new c166r"; exit 3; }
bad=$(echo "$c" | sed 's/.*{//; s/}//' | tr ',' '\n' | sed 's/`[0-9.]*//g; s/\*^/e/g' | awk '{x=$1+0; if (x<0) x=-x; if (x>1e-8) print}' | wc -l)
[ -n "$c" ] && [ "$bad" = 0 ] || { echo "$F: rows not consistent, not installed"; exit 4; }
cp -n Kfam/${F}_sl_c166q.m Kfam/${F}_sl_c166q.m.pre_b1inv; cp Kfam/${F}_sl_c166r.m Kfam/${F}_sl_c166q.m && echo "$F: installed c166q"
suf=_sl
if [ "$mode" = nb ]; then suf=_slnb; cp -n Kfam/${F}_slnb_c166q.m Kfam/${F}_slnb_c166q.m.pre_b1inv
  WolframKernel -noprompt -script carry_constants_to_numerator_basis.wls $F > logs_x01/x202b_${F}_b1inv.log 2>&1 || { echo "$F: x202b exit $?"; exit 5; }
  [ Kfam/${F}_slnb_c166q.m -nt logs_x01/x335_$F.start ] || { echo "$F: no new slnb c166q"; exit 5; }; fi
mv -n Kfam/${F}${suf}_tr200.m.v240 Kfam/${F}${suf}_tr200.m.v240_pre_b1inv
WolframKernel -noprompt -script transport_quark_channels_v1.wls $F $suf "{1/3}" 96 240 40 tag=v240 > logs_x01/x200v_${F}_b1inv.log 2>&1
[ -s Kfam/${F}${suf}_tr200.m.v240 ] || { echo "$F: no transport"; tail -3 logs_x01/x200v_${F}_b1inv.log; exit 6; }
tr -d '"' < logs_x01/x200v_${F}_b1inv.log | grep -a "relative per column\|omega" | tail -5 | cut -c1-300
echo "$F: done"
