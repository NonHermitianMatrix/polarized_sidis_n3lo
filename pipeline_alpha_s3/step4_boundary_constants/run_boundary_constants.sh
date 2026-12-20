#!/bin/bash
# run_boundary_constants.sh <fam> (2026-12-17, notes item 244(ac)) = x322b_step4.sh with the driver x166y22 (x330: inverted box form). x322_step4.sh: step 4 for a family that entered late (census cen5), after its frame
# (x205p_frame.sh: gframe + depth K in logs_x01/x205_<fam>.log), x170 and the store x176d: x166y20 at the depth K with the options of
# P1-P3; the result Kfam/<fam>_sl_c166r.m is installed as production _c166q.m (cp -n) only if every row is consistent.
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; F=$1
[ -s Kfam/${F}_sl_gframe.m ] || { echo "$F: no frame"; exit 2; }
K=$(tr -d '"' < logs_x01/x205_$F.log | grep "^K = " | tail -1 | grep -o "[0-9]*")
[ -n "$K" ] || { echo "$F: no depth"; exit 2; }
echo "$F: step 4 at K = $K"
WolframKernel -noprompt -script boundary_constants_from_regions.wls $F $K gen lazy=12 cons=40 storecost factor kitecheap kiteall > logs_x01/x166y22_$F.log 2>&1
c=$(tr -d '"' < logs_x01/x166y22_$F.log | grep -a -o "consistency of all [0-9]* rows, per order (max |residual|): {[^}]*}" | tail -1)
echo "$F: $c"
[ -s Kfam/${F}_sl_c166r.m ] || { echo "$F: no c166r"; exit 3; }
bad=$(echo "$c" | sed 's/.*{//; s/}//' | tr ',' '\n' | sed 's/`[0-9.]*//g; s/\*^/e/g' | awk '{x=$1+0; if (x<0) x=-x; if (x>1e-8) print}' | wc -l)
[ "$bad" = 0 ] || { echo "$F: rows not consistent, not installed"; exit 4; }
cp -n Kfam/${F}_sl_c166r.m Kfam/${F}_sl_c166q.m && echo "$F: installed c166q"
