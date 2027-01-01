#!/bin/bash
# run_extra_function_more_digits.sh: Runs the two programs above.
# run_extra_function_more_digits.sh = y114c_run.sh with extra_function_at_point_more_digits.wls; the transports are skipped when the three node files exist.
# y114c_run.sh <s1> <t1> <y1> <nn> <digits> <btag> [base file] (2026-12-26, batch job, -c4): Z of the top integral of F12 at the point
# with the masters of the boundary tag: three transports of F12 with the values at the nodes (solve_f12_on_path_more_digits.wls, parts A1, A2, R, side
# by side), then y114c_ztop.wls.  Needs the segment matrices kf/F12/K_d{t,s,y}E_L<pt>.txt, the rows kf/F12_hd/K_ampE_L<pt>.txt
# (derivative_of_extra_function.sh) and the masters Kfam/F12_ev517_<pt>.<btag>.m of the same nn and digits.
# Output Kfam/F12_ztop_<pt>.<btag>.m; logs logs_x01/pt3/<pt>/nodes_F12.<btag>.<part>.log, ztop.<btag>.log.
module load mathematica/15.0; D=/path/to/workdir/detector_test/nnlo; cd $D
S1=$1; T1=$2; Y1=$3; NN=$4; DG=$5; BT=$6; BASE=${7:-Kfam/F12_y1top_base.m}; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); L=logs_x01/pt3/$PT
[ -n "$BT" ] && [ $BT != none ] || { echo "a boundary tag is required"; exit 1; }
for f in kf/F12/K_dtE_L$PT.txt kf/F12/K_dsE_L$PT.txt kf/F12/K_dyE_L$PT.txt kf/F12_hd/K_ampE_L$PT.txt Kfam/F12_ev517_$PT.$BT.m $BASE; do [ -s $f ] || { echo "missing $f"; exit 1; }; done
SECONDS=0
HAVE=1; for k in A1 A2 R; do [ -s Kfam/F12_nodes517_$PT.$BT.$k.wxf ] || HAVE=0; done
[ $HAVE = 1 ] && echo "node files exist: no transport" || for k in A1 A2 R; do X517_PART=$k WolframKernel -noprompt -script solve_f12_on_path_more_digits.wls F12 $S1 $T1 $Y1 $NN $DG 3 -1 $BT > $L/nodes_F12.$BT.$k.log 2>&1 & done; wait
[ $HAVE = 1 ] || for k in A1 A2 R; do echo "$k: $(tr -d '"' < $L/nodes_F12.$BT.$k.log | grep -a 'values at the nodes' | cut -c1-200); messages $(grep -a -c '::' $L/nodes_F12.$BT.$k.log)"
  [ -s Kfam/F12_nodes517_$PT.$BT.$k.wxf ] || { echo "no node file for $k"; tail -3 $L/nodes_F12.$BT.$k.log | cut -c1-300; exit 1; }; done
echo "transports: $SECONDS s"
WolframKernel -noprompt -script extra_function_at_point_more_digits.wls $S1 $T1 $Y1 $BT $BASE > $L/ztop.$BT.log 2>&1; RC=$?
echo "y114c exit $RC after $SECONDS s; messages $(grep -a -c '::' $L/ztop.$BT.log)"; tr -d '"' < $L/ztop.$BT.log | cut -c1-1500
[ $RC = 0 ] && [ -s Kfam/F12_ztop_$PT.$BT.m ] || exit 1
