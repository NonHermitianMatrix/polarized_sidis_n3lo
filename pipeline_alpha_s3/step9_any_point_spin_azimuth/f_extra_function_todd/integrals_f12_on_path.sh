#!/bin/bash
# integrals_f12_on_path.sh: Integrals of F12 on the path to the point.
# integrals_f12_on_path.sh <list of lam values> <s1> <t1> <y1> (2026-12-25; use -c4): array task i = masters of F12 at the point
# (3, -1/2, 1/3) + lam_i (s1 - 3, t1 + 1/2, y1 - 1/3) of the straight segment to (s1, t1, y1), by run_solve_family.sh (2026-12-29; before: x517e_arr.sh, whose memory grows along the path).
# The point tags are written to logs_x01/y26/seg_<target tag>_<i>.txt (lam, s, t, s23, tag).
D=/path/to/workdir/detector_test/nnlo; cd $D; mkdir -p logs_x01/y26
I=$SLURM_ARRAY_TASK_ID; LAM=$(sed -n "${I}p" $1); S1=$2; T1=$3; Y1=$4; [ -n "$LAM" ] || { echo "no value for task $I"; exit 1; }
P=$(python3 -I -c "
from fractions import Fraction as Fr
l = Fr('$LAM'); b = (Fr(3), Fr(-1, 2), Fr(1, 3)); e = (Fr('$S1'), Fr('$T1'), Fr('$Y1'))
print(' '.join(str(b[k] + l*(e[k] - b[k])) for k in range(3)))")
set -- $P; SP=$1; TP=$2; YP=$3
TG=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); PT=$(echo "${SP}_${TP}_${YP}" | sed 's|/|o|g; s|-|m|g')
echo "$LAM $SP $TP $YP $PT" > logs_x01/y26/seg_${TG}_$I.txt
[ -s allch_e/f12_family.txt ] || echo F12 > allch_e/f12_family.txt
sleep $((I % 20 * 3))
SLURM_ARRAY_TASK_ID=1 bash run_solve_family.sh allch_e/f12_family.txt $SP $TP $YP 64 60; RC=$?
echo "task $I lam $LAM point $PT: exit $RC; $(tr -d '"' < logs_x01/pt3/$PT/ev_F12.log | grep -a '^done' | cut -c1-160)" >> logs_x01/y26/seg_${TG}_$I.txt
[ $RC = 0 ] && [ -s Kfam/F12_ev517_$PT.m ] || exit 1
