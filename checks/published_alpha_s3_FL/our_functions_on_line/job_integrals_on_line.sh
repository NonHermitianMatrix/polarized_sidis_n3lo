#!/bin/bash
# job_integrals_on_line.sh: job script for integrals_on_line.wls
# job_integrals_on_line.sh (2026-12-31) = run_solve_family.sh with integrals_on_line.wls (many points on one segment, env Y200_BASE, Y200_PTS).
# run_solve_family.sh (2026-12-25) = x517e_arr.sh with integrals_on_line.wls (node series cleared after each piece of the path: the memory no
# longer grows with the number of pieces; x517e needed more than 110 GB for F13 at a point with 84 pieces).
# x517e_arr.sh = x517c_arr.sh with x517e_eval.wls (segment matrices preferred, three transports as three processes: use -c4).
# x517c_arr.sh: as x517b_arr.sh with x517c_eval.wls; the matrices on the segment (x516) are made only if the symbolic ones (y02) are absent.
# x517b_arr.sh <famlist> <s1> <t1> <y1> [nn = 64] [digits = 60] [btag | none] (= x517_arr.sh with the boundary tag of x517c_eval): array task i = i-th family at the general point (s1, t1, s23 = y1):
# matrices on the segment (coefficients_at_point.sh fam), then the masters (x517c_eval.wls).  As x508_arr.sh: the first run passes real zeros of the
# denominators on both sides; if the two sides differ (a branch surface is crossed) the family is run again with both runs above
# (the s23 + i0 side) and the log gets the line "BRANCH FAMILY".
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); S1=$2; T1=$3; Y1=$4; NN=${5:-64}; DG=${6:-60}; BT=${7:-none}; SX=; [ $BT = none ] || SX=.$BT
TAG=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); mkdir -p logs_x01/pt3/$TAG; L=logs_x01/pt3/$TAG/ev200_$F$SX.log
# x517d: the symbolic files are used only when small (together at most 5 MB: 7-40 s to restrict); else the segment files from the traces
PTF=$TAG; SZ=0; for q in t s y; do [ -s kf/$F/K_d${q}E_st4.txt ] && SZ=$((SZ+$(stat -c %s kf/$F/K_d${q}E_st4.txt))) || SZ=999999999; done
{ [ -s kf/$F/K_dtE_L$PTF.txt ] && { [ -s kf/$F/K_dsE_L$PTF.txt ] || [ "$S1" = "$(echo ${Y200_BASE:-3} | cut -d, -f1)" ]; } && [ -s kf/$F/K_dyE_L$PTF.txt ]; } || [ $SZ -le 5000000 ] || bash matrices_on_line.sh $1 fam $S1 $T1 $Y1 > logs_x01/pt3/$TAG/mat_$F.log 2>&1 || { echo "$F: matrices failed: $(tail -2 logs_x01/pt3/$TAG/mat_$F.log | tr '\n' ' ')"; exit 1; }
THR=12   # y200b: fewer nodes than production (36: node-number difference about 10^-20); a crossed branch surface gives a difference of order 1
# x517e: the three transports as three processes, then the join (which repeats the preparation and writes the result)
ev() { for k in 1 2 3; do X517_PART=$k WolframKernel -noprompt -script integrals_on_line.wls "$@" > $L.part$k 2>&1 & done; wait
  grep -h "transport" $L.part1 $L.part2 $L.part3 | grep -v "^\"h orders\|point transport"; X517_PART=join WolframKernel -noprompt -script integrals_on_line.wls "$@"; }
ev $F $S1 $T1 $Y1 $NN $DG 3 -1 $BT > $L 2>&1; RC=$?; echo "$F exit $RC" >> $L
if grep -q "and side" $L; then
  e=$(grep '^"done' $L | grep -o '\*^-[0-9]*' | tr -cd 0-9)
  if ! grep '^"done' $L | grep -q 'ScientificForm\[0`' && { [ -z "$e" ] || [ "$e" -lt $THR ]; }; then
    mv $L $L.twosided; echo "BRANCH FAMILY: two sides differ: $(grep '^"done' $L.twosided | cut -c1-120)" > $L
    ev $F $S1 $T1 $Y1 $NN $DG 3 1 $BT >> $L 2>&1; RC=$?; echo "$F exit $RC" >> $L
  fi
fi
exit $RC
