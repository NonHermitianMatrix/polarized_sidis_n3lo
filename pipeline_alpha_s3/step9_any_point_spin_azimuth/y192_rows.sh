#!/bin/bash
# y192_rows.sh <qo|qoh> <s> <t> <s23> (2026-12-28): array task i = i-th line of y192_dirs_<tag>.txt; rows of q -> q', q -> qbar' at the point from the
# stored trace.  In turn: all variables set / expansion in s (y127b), expansion on a line (y127c), system solved at the point (y187b).
D=/path/to/workdir/detector_test/nnlo; cd $D; TAG=$1; S=$2; T=$3; Y=$4; L=y192_dirs_$TAG.txt
X=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $L); F=${X%%_*}; PT=$(echo "${S}_${T}_${Y}" | sed 's|/|o|g; s|-|m|g'); E=$F; [ $TAG = qoh ] && E=${F}_h1s
ok() { [ -s kf/$X/K_ampE_$PT.txt ] && grep -q "reconstruct: exit 0" kf/$X/rat_done_ampE_$PT.txt; }
bash y127b_ser.sh $L $S $T $Y "4 6 8 12"; ok && exit 0
bash y127c_ser.sh $L $S $T $Y "4 6 8 12"; ok && exit 0
bash y187b_ptrace.sh $F $X $E $S $T $Y; ok && exit 0
echo "FAIL: no rows for $X at $PT"; exit 1
