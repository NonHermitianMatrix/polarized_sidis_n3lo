#!/bin/bash
# x517c_arr.sh: as x517b_arr.sh with x517c_eval.wls; the matrices on the segment (x516) are made only if the symbolic ones (y02) are absent.
# x517b_arr.sh <famlist> <s1> <t1> <y1> [nn = 64] [digits = 60] [btag | none] (= x517_arr.sh with the boundary tag of x517c_eval): array task i = i-th family at the general point (s1, t1, s23 = y1):
# matrices on the segment (x516_pt3.sh fam), then the masters (x517c_eval.wls).  As x508_arr.sh: the first run passes real zeros of the
# denominators on both sides; if the two sides differ (a branch surface is crossed) the family is run again with both runs above
# (the s23 + i0 side) and the log gets the line "BRANCH FAMILY".
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); S1=$2; T1=$3; Y1=$4; NN=${5:-64}; DG=${6:-60}; BT=${7:-none}; SX=; [ $BT = none ] || SX=.$BT
TAG=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); mkdir -p logs_x01/pt3/$TAG; L=logs_x01/pt3/$TAG/ev_$F$SX.log
[ -s kf/$F/K_dtE_st4.txt ] && [ -s kf/$F/K_dsE_st4.txt ] && [ -s kf/$F/K_dyE_st4.txt ] || bash x516_pt3.sh $1 fam $S1 $T1 $Y1 > logs_x01/pt3/$TAG/mat_$F.log 2>&1 || { echo "$F: matrices failed: $(tail -2 logs_x01/pt3/$TAG/mat_$F.log | tr '\n' ' ')"; exit 1; }
THR=$((DG/2))
WolframKernel -noprompt -script x517c_eval.wls $F $S1 $T1 $Y1 $NN $DG 3 -1 $BT > $L 2>&1; RC=$?; echo "$F exit $RC" >> $L
if grep -q "and side" $L; then
  e=$(grep '^"done' $L | grep -o '\*^-[0-9]*' | tr -cd 0-9)
  if ! grep '^"done' $L | grep -q 'ScientificForm\[0`' && { [ -z "$e" ] || [ "$e" -lt $THR ]; }; then
    mv $L $L.twosided; echo "BRANCH FAMILY: two sides differ: $(grep '^"done' $L.twosided | cut -c1-120)" > $L
    WolframKernel -noprompt -script x517c_eval.wls $F $S1 $T1 $Y1 $NN $DG 3 1 $BT >> $L 2>&1; RC=$?; echo "$F exit $RC" >> $L
  fi
fi
exit $RC
