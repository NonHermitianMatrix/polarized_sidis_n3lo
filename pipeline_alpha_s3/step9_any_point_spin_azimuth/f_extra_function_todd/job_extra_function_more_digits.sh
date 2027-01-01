#!/bin/bash
# job_extra_function_more_digits.sh: The same as a job; takes the settings from the file of the integrals.
# job_extra_function_more_digits.sh <s1> <t1> <y1> <btag> (2026-12-26, batch job, -c4): run_extra_function_more_digits.sh with nodes and digits read from the masters file
# Kfam/F12_ev517_<pt>.<btag>.m and the base value Kfam/F12_y1top_base.hz100.m.  Output Kfam/F12_ztop_<pt>.<btag>.m.
D=/path/to/workdir/detector_test/nnlo; cd $D
PT=$(echo "$1_$2_$3" | sed 's|/|o|g; s|-|m|g'); E=Kfam/F12_ev517_$PT.$4.m
[ -s $E ] || { echo "no $E"; exit 1; }
[ -s Kfam/F12_slnb_tr200.m.$4 ] || { echo "no boundary file of F12 with the tag $4 (the transport would fall back to the old one)"; exit 1; }
NN=$(tr -d '\n' < $E | grep -o -m1 '"nodes" -> *[0-9]*' | tr -cd 0-9); DG=$(tr -d '\n' < $E | grep -o -m1 '"digits" -> *[0-9]*' | tr -cd 0-9)
[ -n "$NN" ] && [ -n "$DG" ] || { echo "nodes or digits not found in $E"; exit 1; }
echo "nodes $NN digits $DG"; [ "$5" = show ] && exit 0
exec bash run_extra_function_more_digits.sh $1 $2 $3 $NN $DG $4 Kfam/F12_y1top_base.hz100.m
