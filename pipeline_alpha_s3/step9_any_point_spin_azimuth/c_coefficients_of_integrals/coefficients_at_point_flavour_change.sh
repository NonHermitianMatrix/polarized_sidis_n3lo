#!/bin/bash
# coefficients_at_point_flavour_change.sh: Coefficients of q -> q', q -> qbar' at a point.
# coefficients_at_point_flavour_change.sh <qo|qoh> <s> <t> <s23> (2026-12-28): array task i = i-th line of flavour_change_folders_<tag>.txt; rows of q -> q', q -> qbar' at the point from the
# stored trace.  In turn: all variables set / expansion in s (y127b), expansion on a line (y127c), system solved at the point (y187b).
D=/path/to/workdir/detector_test/nnlo; cd $D; TAG=$1; S=$2; T=$3; Y=$4; L=flavour_change_folders_$TAG.txt
X=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $L); F=${X%%_*}; PT=$(echo "${S}_${T}_${Y}" | sed 's|/|o|g; s|-|m|g'); E=$F; [ $TAG = qoh ] && E=${F}_h1s
ok() { [ -s kf/$X/K_ampE_$PT.txt ] && grep -q "reconstruct: exit 0" kf/$X/rat_done_ampE_$PT.txt; }
bash coefficients_at_point_with_series.sh $L $S $T $Y "4 6 8 12"; ok && exit 0
bash coefficients_at_point_on_line.sh $L $S $T $Y "4 6 8 12"; ok && exit 0
bash coefficients_solved_at_point.sh $F $X $E $S $T $Y; ok && exit 0
echo "FAIL: no rows for $X at $PT"; exit 1
