#!/bin/bash
# run_extra_function.sh: Runs these programs in order.
# run_extra_function.sh <mode> <s1> <t1> <y1> (2026-12-25, batch job): Z of the top integral of F12 at (s1, t1, y1).
#   mode all: extra_function_at_base_point.wls (g at the base point from the 104 node files with tag nr; skipped when Kfam/F12_y1top_base.m exists)
#             and then extra_function_at_point.wls (segment to the point; needs the integrals_f12_on_path.sh runs of this point)
#   mode seg: extra_function_at_point.wls alone
module load mathematica/15.0; D=/path/to/workdir/detector_test/nnlo; cd $D; mkdir -p logs_x01/y26
MODE=$1; S1=$2; T1=$3; Y1=$4; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
if [ $MODE = all ] && [ ! -s Kfam/F12_y1top_base.m ]; then
  SECONDS=0; WolframKernel -noprompt -script extra_function_at_base_point.wls allch_e/f12_values_of_s23.txt nr 40 1/50 > logs_x01/y26/extra_function_at_base_point.log 2>&1; RC=$?
  echo "y113b exit $RC after $SECONDS s" >> logs_x01/y26/extra_function_at_base_point.log; [ $RC = 0 ] && [ -s Kfam/F12_y1top_base.m ] || exit 1
fi
SECONDS=0; WolframKernel -noprompt -script extra_function_at_point.wls allch_e/f12_path_points.txt $S1 $T1 $Y1 4 > logs_x01/y26/y114b_ztop_$PT.$MODE.log 2>&1; RC=$?
echo "y114b exit $RC after $SECONDS s" >> logs_x01/y26/y114b_ztop_$PT.$MODE.log
[ $RC = 0 ] && [ -s Kfam/F12_ztop_$PT.m ] || exit 1
# 2026-12-25: the matrices on the segments to the 64 points (22 MB per point) were needed for the F12 masters there only
for f in logs_x01/y26/seg_${PT}_*.txt; do TG=$(awk 'NR == 1 {print $5}' $f); [ -n "$TG" ] && [ "$TG" != "$PT" ] || continue
  rm -f kf/F12/K_dsE_L$TG.txt kf/F12/K_dtE_L$TG.txt kf/F12/K_dyE_L$TG.txt kf/F12/rat_rec_K_dsE_L$TG.out kf/F12/rat_rec_K_dtE_L$TG.out kf/F12/rat_rec_K_dyE_L$TG.out; done
